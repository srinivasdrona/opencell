"""Source-derived regression contract for Karr Transcription (Tranche 3 / R14).

Authoritative primary sources (read directly from local repository fixtures):
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/Transcription.m``
  - ``:251-285`` substrate (12) and enzyme (6) vocabularies and indices
  - ``:364-370`` ``copyFromState`` / ``copyToState`` nascent TU RNA binding (``rna.nascentIndexs``)
  - ``:609-615`` ``calcResourceRequirements_Current``:
        req(ATP, CTP, GTP, UTP) = 2 * sum(metabolite.nmpComposition, 2) * nActive * elongRate
        req(H2O)                = nActive
  - ``:750-766, 978-986`` two-column ``(nTU, 2)`` chromosome-copy binding probabilities
  - ``:850-965`` sequence-driven ``polymerize(...)``, water-clipped termination
        (``H2O -= nTrmPols``, ``H += nTrmPols``, ``RNAs(tu) += 1``), and exact
        pyrophosphate release (``PPI += sum(usedNTPs)``)
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+state/Metabolite.m:208-211``
  ``nmpComposition = biomassComposition(nmpIndexs, :) / sum(biomassComposition(nmpIndexs, :), 'all')``
- ``data/karr_fixtures/per_process/Transcription_flat.mat``
- ``data/karr_fixtures/per_process/Rna_flat.mat``
- ``data/karr_fixtures/per_process/RNAProcessing_flat.mat``

Frozen independent TEST AUTHOR contract against base ``3530ac959664e9264ea4c0dda612e4ae125b9dcd``:
no production model code, helpers, schemas, or fixtures are modified by this module.
"""

from __future__ import annotations

import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pytest
from scipy.io import loadmat
from vivarium.core.engine import Engine

# Ensure pytest resolves imports from this assigned worktree.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in loaded.parents:
        for mod_name in list(sys.modules):
            if mod_name == "opencell" or mod_name.startswith("opencell."):
                del sys.modules[mod_name]

from opencell.analysis.cell_mass import AVOGADRO, load_rna_form_mw  # noqa: E402
from opencell.state.chromosome_store import ChromosomeStore, SparseTriplet  # noqa: E402
from opencell.vivarium.karr_composite import (  # noqa: E402
    CHASSIS_V6_RUNTIME_IDENTITY_EXPECTED_CLASSES,
    build_karr_chassis_v6,
)
from opencell.vivarium.karr_observability_step import KarrObservabilityStep  # noqa: E402
from opencell.vivarium.karr_transcription_v3 import KarrTranscriptionV3Process  # noqa: E402
from tests.vivarium._l2_2_design_a_runner_helpers import _transcription_process  # noqa: E402

_TX_FIXTURE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "Transcription_flat.mat"
_RNA_FIXTURE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "Rna_flat.mat"
_RP_FIXTURE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "RNAProcessing_flat.mat"
_REPLAY_NPZ_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process_replay" / "Transcription.npz"
_ENSEMBLE_ROOT = _REPO_ROOT / "data" / "m1_sources" / "karr_native" / "ensembles" / "transcription"

_NTP_WIDS: tuple[str, ...] = ("ATP", "CTP", "GTP", "UTP")
_ALLOCATION_REQUIRED_WIDS: tuple[str, ...] = ("ATP", "CTP", "GTP", "UTP", "H2O")
_BYPRODUCT_WIDS: tuple[str, ...] = ("PPI", "H2O", "H")
_M_TICKS = 100


def _parse_wids(raw: object) -> tuple[str, ...]:
    arr = np.asarray(raw, dtype=object).reshape(-1)
    out: list[str] = []
    for item in arr:
        val: object = item
        while isinstance(val, np.ndarray):
            if val.size == 0:
                val = ""
                break
            val = val.flat[0]
        out.append(str(val))
    return tuple(out)


def _decode_hdf5_chars(arr: np.ndarray) -> str:
    return "".join(chr(int(c)) for c in np.asarray(arr).ravel() if int(c) > 0)


@pytest.fixture(scope="module")
def primary_authority() -> dict[str, Any]:
    tx_fx = loadmat(str(_TX_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)["data"].fixture
    rna_fx = loadmat(str(_RNA_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)["data"].fixture
    rp_fx = loadmat(str(_RP_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)["data"].fixture

    substrate_wids = _parse_wids(tx_fx.substrateWholeCellModelIDs)
    enzyme_wids = _parse_wids(tx_fx.enzymeWholeCellModelIDs)
    elong_rate = float(np.asarray(tx_fx.rnaPolymeraseElongationRate, dtype=float).reshape(-1)[0])

    st_met = tx_fx.states[1]
    met_wids = _parse_wids(st_met.wholeCellModelIDs)
    nmp_idx0 = np.asarray(st_met.nmpIndexs, dtype=int).reshape(-1) - 1
    nmp_wids = tuple(met_wids[i] for i in nmp_idx0)
    biomass_comp = np.asarray(st_met.biomassComposition, dtype=float)
    nmp_raw = biomass_comp[nmp_idx0, :].sum(axis=1)
    nmp_composition = nmp_raw / float(nmp_raw.sum())

    st_rnap = tx_fx.states[6]
    rnap_states = np.asarray(st_rnap.states, dtype=int).reshape(-1)
    n_active_snapshot = int(np.sum(rnap_states >= 1))
    tf_fold_change_shape = tuple(np.asarray(st_rnap.transcriptionFactorBindingProbFoldChange).shape)

    st_tr = tx_fx.states[7]
    tu_wids = _parse_wids(st_tr.transcriptionUnitWholeCellModelIDs)
    tu_lengths = np.asarray(st_tr.transcriptionUnitLengths, dtype=int).reshape(-1)
    tu_binding_probs = np.asarray(tx_fx.transcriptionUnitBindingProbabilities, dtype=float).reshape(-1)
    tu_base_counts = np.asarray(tx_fx.transcriptionUnitBaseCounts, dtype=float)
    pb_weights = tu_binding_probs / float(tu_binding_probs.sum())
    weighted_nmp = np.sum(pb_weights[:, None] * tu_base_counts[:, 4:8], axis=0)
    weighted_nmp_frac = weighted_nmp / float(weighted_nmp.sum())

    rna_all_wids = _parse_wids(rna_fx.wholeCellModelIDs)
    rna_all_mw = np.asarray(rna_fx.molecularWeights, dtype=float).reshape(-1)
    nascent_rows0 = np.asarray(rna_fx.nascentIndexs, dtype=int).reshape(-1) - 1
    nascent_wids = tuple(rna_all_wids[i] for i in nascent_rows0)
    nascent_mw_by_wid = {rna_all_wids[i]: float(rna_all_mw[i]) for i in nascent_rows0}
    rp_unprocessed_wids = _parse_wids(rp_fx.unprocessedRNAWholeCellModelIDs)

    # Shortest TU with positive binding probability (and highest P_bind among ties)
    # so genuine initiation + elongation reaches termination within a few ticks.
    positive_tu = np.where((tu_binding_probs > 0.0) & (tu_lengths > 0))[0]
    min_len = int(np.min(tu_lengths[positive_tu]))
    shortest = positive_tu[tu_lengths[positive_tu] == min_len]
    short_tu_idx = int(shortest[int(np.argmax(tu_binding_probs[shortest]))])

    return {
        "substrate_wids": substrate_wids,
        "enzyme_wids": enzyme_wids,
        "elongation_rate": elong_rate,
        "nmp_wids": nmp_wids,
        "nmp_composition": nmp_composition,
        "n_active_snapshot": n_active_snapshot,
        "tf_fold_change_shape": tf_fold_change_shape,
        "tu_wids": tu_wids,
        "tu_lengths": tu_lengths,
        "tu_binding_probs": tu_binding_probs,
        "weighted_nmp_frac": weighted_nmp_frac,
        "nascent_wids": nascent_wids,
        "nascent_mw_by_wid": nascent_mw_by_wid,
        "rp_unprocessed_wids": rp_unprocessed_wids,
        "enzymes_snapshot": np.asarray(tx_fx.enzymes, dtype=float).reshape(-1),
        "bound_enzymes_snapshot": np.asarray(tx_fx.boundEnzymes, dtype=float).reshape(-1),
        "short_tu_wid": tu_wids[short_tu_idx],
        "short_tu_len": int(tu_lengths[short_tu_idx]),
    }


@pytest.fixture(scope="module")
def production_chassis() -> Any:
    return build_karr_chassis_v6(
        time_step_s=1.0,
        emit_step_s=1.0,
        enable_pool_replenishment=False,
    )


def _fresh_production_tx(production_chassis: Any, *, rng_seed: int = 0) -> KarrTranscriptionV3Process:
    registered = production_chassis["processes"]["karr_transcription"]
    params = dict(registered.parameters)
    params["rng_seed"] = int(rng_seed)
    params["use_allocator_budget"] = True
    params["write_substrate_deltas"] = True
    proc = type(registered)(params)
    proc.name = registered.name
    return proc


def _replicated_two_copy_chromosome_state() -> dict[str, Any]:
    seq_len = int(ChromosomeStore.DEFAULT_SEQUENCE_LEN)
    triplet = SparseTriplet(
        positions=np.array([0, 0, 0, 0], dtype=np.int64),
        strands=np.array([0, 1, 2, 3], dtype=np.int8),
        values=np.array([seq_len, seq_len, seq_len, seq_len], dtype=np.int64),
        shape=(seq_len, 4),
    )
    return {
        "polymerizedRegions": triplet.to_state(),
        "replication_state": "complete",
    }


def _make_active_tx_state(
    proc: KarrTranscriptionV3Process,
    authority: dict[str, Any],
    *,
    n_active_rnap: float | None = None,
    ntp_grant: float = 5000.0,
    water_grant: float = 100.0,
    ambient_ntp: float = 20000.0,
    ambient_water: float = 500000.0,
    tx_rate_fold_change: dict[str, Any] | None = None,
    two_copy_chromosome: bool = False,
) -> dict[str, Any]:
    active = float(authority["n_active_snapshot"] if n_active_rnap is None else n_active_rnap)
    rna_counts: dict[str, float] = {wid: 0.0 for wid in authority["nascent_wids"]}
    for gid in proc.gene_ids:
        rna_counts.setdefault(gid, 0.0)

    substrates = {wid: 0.0 for wid in authority["substrate_wids"]}
    for ntp in _NTP_WIDS:
        substrates[ntp] = float(ambient_ntp)
    substrates["H2O"] = float(ambient_water)

    enzymes = {
        wid: float(authority["enzymes_snapshot"][i])
        for i, wid in enumerate(authority["enzyme_wids"])
    }
    bound_enzymes = {
        wid: float(authority["bound_enzymes_snapshot"][i])
        for i, wid in enumerate(authority["enzyme_wids"])
    }

    allocated = {ntp: float(ntp_grant) for ntp in _NTP_WIDS}
    allocated["H2O"] = float(water_grant)

    state: dict[str, Any] = {
        "rna": {"counts": rna_counts},
        "substrates": substrates,
        "substrates_allocated": {proc.name: allocated},
        "complex": {
            "counts": {
                "RNA_POLYMERASE": active,
                "RNA_POLYMERASE_HOLOENZYME": float(bound_enzymes.get("RNA_POLYMERASE_HOLOENZYME", 0.0)),
            }
        },
        "protein": {
            "counts": {
                wid: enzymes[wid]
                for wid in authority["enzyme_wids"]
                if wid.endswith("_MONOMER")
            }
        },
        "enzymes": enzymes,
        "boundEnzymes": bound_enzymes,
    }
    if tx_rate_fold_change is not None:
        state["tx_rate_fold_change"] = tx_rate_fold_change
    if two_copy_chromosome:
        state["chromosome"] = _replicated_two_copy_chromosome_state()
    return state


def _apply_accumulate_deltas(state: dict[str, Any], update: dict[str, Any]) -> None:
    for wid, delta in update.get("rna", {}).get("counts", {}).items():
        state["rna"]["counts"][wid] = float(state["rna"]["counts"].get(wid, 0.0)) + float(delta)
    for wid, delta in update.get("substrates", {}).items():
        state["substrates"][wid] = float(state["substrates"].get(wid, 0.0)) + float(delta)


def _assert_integral_dict(label: str, mapping: dict[str, Any]) -> None:
    for wid, val in mapping.items():
        fval = float(val)
        assert np.isfinite(fval), f"{label}[{wid}] non-finite: {val!r}"
        assert np.rint(fval) == fval, f"{label}[{wid}] non-integral count delta: {fval}"


def _engine_rna_mass_g(production_chassis: Any, rna_state: dict[str, Any]) -> float:
    name = "karr_observability_step"
    registered = production_chassis["steps"][name]
    assert type(registered) is KarrObservabilityStep
    observer = type(registered)(dict(registered.parameters))
    engine = Engine(
        steps={name: observer},
        topology={name: deepcopy(production_chassis["topology"][name])},
        initial_state={"rna": deepcopy(rna_state)},
        display_info=False,
        emit_step=1.0,
    )
    engine.update(1.0)
    return float(engine.state.get_value()["phenotype_observables"]["rna_mass_g"])


# ---------------------------------------------------------------------------
# PASS guards: primary MATLAB fixture invariants, local oracle inventory, and
# production chassis structural identity.
# ---------------------------------------------------------------------------


def test_fixture_primary_source_invariants_hold(primary_authority: dict[str, Any]) -> None:
    assert primary_authority["substrate_wids"] == (
        "ATP",
        "CTP",
        "GTP",
        "UTP",
        "AMP",
        "CMP",
        "GMP",
        "UMP",
        "ADP",
        "PPI",
        "H2O",
        "H",
    )
    assert primary_authority["enzyme_wids"] == (
        "MG_249_MONOMER",
        "MG_282_MONOMER",
        "MG_141_MONOMER",
        "MG_027_MONOMER",
        "RNA_POLYMERASE",
        "RNA_POLYMERASE_HOLOENZYME",
    )
    assert primary_authority["elongation_rate"] == pytest.approx(50.0, rel=0.0, abs=0.0)
    assert primary_authority["nmp_wids"] == ("AMP", "CMP", "GMP", "UMP")
    nmp_comp = primary_authority["nmp_composition"]
    assert float(np.sum(nmp_comp)) == pytest.approx(1.0, rel=1e-12, abs=0.0)
    # Non-uniform M. genitalium biomass NMP composition: UMP > AMP > CMP > GMP.
    assert nmp_comp[3] > nmp_comp[0] > nmp_comp[1] > nmp_comp[2]
    assert primary_authority["tu_wids"] == primary_authority["nascent_wids"]
    assert primary_authority["nascent_wids"] == primary_authority["rp_unprocessed_wids"]
    assert len(primary_authority["tu_wids"]) == 335
    assert primary_authority["tf_fold_change_shape"] == (335, 2)


def test_local_oracle_inventory_distinguishes_isolated_replay_and_global_ensemble() -> None:
    # 1. Committed isolated single-seed replay oracle obeys exact Transcription.m stoichiometry.
    assert _REPLAY_NPZ_PATH.exists(), f"Missing committed replay oracle: {_REPLAY_NPZ_PATH}"
    with np.load(_REPLAY_NPZ_PATH, allow_pickle=False) as npz:
        sb = np.asarray(npz["state_before__substrates"], dtype=np.float64)[:, 0, :]
        sa = np.asarray(npz["states_after__substrates"], dtype=np.float64)[:, 0, :]
        rb = np.asarray(npz["state_before__RNAs"], dtype=np.float64)[:, 0, :]
        ra = np.asarray(npz["states_after__RNAs"], dtype=np.float64)[:, 0, :]

    assert sb.shape == (_M_TICKS, 12)
    assert rb.shape == (_M_TICKS, 335)
    ds = sa - sb
    dr = ra - rb
    ntp_used = -np.sum(ds[:, 0:4], axis=1)
    assert np.array_equal(ds[:, 9], ntp_used), "Isolated oracle must obey PPI == sum(usedNTPs)"
    assert np.array_equal(ds[:, 11], -ds[:, 10]), "Isolated oracle must obey H == -H2O"
    assert np.array_equal(np.sum(dr, axis=1), -ds[:, 10]), "Isolated oracle must obey sum(dRNA) == -dH2O"
    assert int(np.sum(ntp_used)) > 0
    assert int(np.sum(-ds[:, 10])) > 0
    au_frac = float((-ds[:, 0].sum() - ds[:, 3].sum()) / np.sum(ntp_used))
    assert au_frac > 0.60, f"Expected AU-rich M. genitalium elongation, got A+U={au_frac:.4f}"

    # 2. Local 50-seed ensemble records global tick boundaries, NOT isolated Transcription deltas.
    seed_files = sorted(_ENSEMBLE_ROOT.glob("seed_*/Transcription_100ticks.mat"))
    assert len(seed_files) == 50, f"Expected 50 local ensemble seeds, found {len(seed_files)}"
    with h5py.File(seed_files[0], "r") as handle:
        semantics = _decode_hdf5_chars(handle["metadata/snapshot_semantics"][()])
        assert semantics == "global_tick_boundaries_copyFromState"
        assert set(handle["states_after"].keys()) == {"RNAs", "boundEnzymes", "enzymes", "substrates"}


def test_production_chassis_registers_v3_and_observability_shared_rna_store(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    tx_proc = production_chassis["processes"]["karr_transcription"]
    assert type(tx_proc) is CHASSIS_V6_RUNTIME_IDENTITY_EXPECTED_CLASSES["karr_transcription"]
    assert type(tx_proc) is KarrTranscriptionV3Process
    assert bool(tx_proc.parameters["use_allocator_budget"]) is True
    assert production_chassis["topology"]["karr_transcription"]["rna"] == ("rna",)
    assert production_chassis["topology"]["karr_rna_processing"]["rna"] == ("rna",)
    assert production_chassis["topology"]["karr_observability_step"]["rna"] == ("rna",)
    rna_form_mw = load_rna_form_mw(tx_proc.kinetics_model)
    for wid in primary_authority["nascent_wids"]:
        assert rna_form_mw["counts"][wid] == pytest.approx(
            primary_authority["nascent_mw_by_wid"][wid], rel=1e-12, abs=0.0
        )


# ---------------------------------------------------------------------------
# RED source-derived regression contracts against unchanged 3530ac9 code.
# ---------------------------------------------------------------------------


def test_request_calculator_matches_karr_nmp_composition_and_water_demand(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """Transcription.m:609-615 + Metabolite.m:208-211 exact allocator request."""
    tx_proc = production_chassis["processes"]["karr_transcription"]
    req_calc = production_chassis["steps"]["request_calculator_transcription"]
    allocation_step = production_chassis["steps"]["karr_allocation_step"]
    consumers = dict(allocation_step.parameters["consumer_processes"])

    assert set(_ALLOCATION_REQUIRED_WIDS).issubset(set(tx_proc.allocation_substrate_wids)), (
        "Transcription.m:609-615 requests ATP, CTP, GTP, UTP, and H2O; "
        f"missing from allocation_substrate_wids: "
        f"{sorted(set(_ALLOCATION_REQUIRED_WIDS) - set(tx_proc.allocation_substrate_wids))}"
    )
    assert set(_ALLOCATION_REQUIRED_WIDS).issubset(set(consumers["karr_transcription"])), (
        "karr_allocation_step must enroll karr_transcription for ATP/CTP/GTP/UTP + H2O; "
        f"got {consumers['karr_transcription']}"
    )

    nmp_comp = primary_authority["nmp_composition"]
    elong_rate = primary_authority["elongation_rate"]
    for n_active in (10, primary_authority["n_active_snapshot"]):
        req_update = req_calc.next_update(1.0, {"complex": {"counts": {"RNA_POLYMERASE": float(n_active)}}})
        req = req_update["requests"][tx_proc.name]
        assert "H2O" in req, "RequestCalculatorTranscription omits H2O (Transcription.m:614)"
        assert float(req["H2O"]) == pytest.approx(float(n_active), rel=1e-9, abs=0.0)
        for idx, ntp in enumerate(_NTP_WIDS):
            expected_ntp = 2.0 * float(nmp_comp[idx]) * float(n_active) * elong_rate
            assert float(req[ntp]) == pytest.approx(expected_ntp, rel=1e-9, abs=0.0), (
                f"nActive={n_active} {ntp} request mismatch: got={req[ntp]}, "
                f"expected MATLAB 2*nmpComposition*nActive*elongRate={expected_ntp}"
            )
        assert float(req["UTP"]) > float(req["ATP"]) > float(req["CTP"]) > float(req["GTP"])


def test_active_elongation_ntp_consumption_is_sequence_driven_not_uniform_quarter(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """Transcription.m:850-897 consumes AU-rich sequence NTPs, not uniform total_nt/4."""
    proc = _fresh_production_tx(production_chassis, rng_seed=0)
    state = _make_active_tx_state(proc, primary_authority, ntp_grant=5000.0, water_grant=100.0)

    consumed = {ntp: 0.0 for ntp in _NTP_WIDS}
    for _ in range(_M_TICKS):
        update = proc.next_update(1.0, state)
        sub_deltas = update.get("substrates", {})
        _assert_integral_dict("substrates", sub_deltas)
        for ntp in _NTP_WIDS:
            delta = float(sub_deltas.get(ntp, 0.0))
            assert delta <= 0.0, f"NTP {ntp} delta must be nonpositive consumption, got {delta}"
            assert -delta <= 5000.0, f"NTP {ntp} consumption {-delta} exceeded grant 5000.0"
            consumed[ntp] += -delta
        _apply_accumulate_deltas(state, update)

    total_ntp = sum(consumed.values())
    assert total_ntp > 0.0, "Active RNAP run produced zero NTP consumption"
    au_fraction = (consumed["ATP"] + consumed["UTP"]) / total_ntp
    expected_au = float(primary_authority["weighted_nmp_frac"][0] + primary_authority["weighted_nmp_frac"][3])
    assert au_fraction > 0.55, (
        f"NTP consumption is uniform/composition-blind (A+U fraction={au_fraction:.4f}, "
        f"counts={consumed}); M. genitalium TU sequences are AU-rich (expected ~{expected_au:.4f})"
    )
    assert len({consumed[ntp] for ntp in _NTP_WIDS}) > 1, (
        f"All four NTP consumptions are identical ({consumed}); expected sequence-driven base usage"
    )


def test_production_transcription_emits_exact_ppi_for_consumed_ntps(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """Transcription.m:251-257, 962-964 emits PPI == +sum(usedNTPs) on polymerization."""
    proc = _fresh_production_tx(production_chassis, rng_seed=0)
    schema_subs = set(proc.ports_schema()["substrates"].keys())
    missing_subs = sorted(set(_BYPRODUCT_WIDS) - schema_subs)
    assert not missing_subs, (
        f"Production Transcription ports_schema()['substrates'] missing {missing_subs} "
        "(Transcription.m:251-257)"
    )

    state = _make_active_tx_state(proc, primary_authority, ntp_grant=5000.0, water_grant=100.0)
    update = proc.next_update(1.0, state)
    sub_deltas = update.get("substrates", {})
    _assert_integral_dict("substrates", sub_deltas)

    ntp_consumed = sum(-float(sub_deltas.get(ntp, 0.0)) for ntp in _NTP_WIDS)
    ppi_produced = float(sub_deltas.get("PPI", 0.0))
    assert ntp_consumed > 0.0, "Expected positive NTP consumption under generous grant"
    assert ppi_produced == ntp_consumed, (
        f"Transcription.m:962-964 requires exact PPI == sum(usedNTPs): "
        f"got PPI={ppi_produced}, sum(usedNTPs)={ntp_consumed}"
    )


def test_production_termination_consumes_h2o_and_emits_exact_h_and_nascent_rnas(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """Transcription.m:922-964 exact termination H2O/H/nascent-RNA stoichiometry."""
    proc = _fresh_production_tx(production_chassis, rng_seed=0)
    state = _make_active_tx_state(proc, primary_authority, ntp_grant=5000.0, water_grant=100.0)
    nascent_set = set(primary_authority["nascent_wids"])

    total_terminated = 0.0
    total_h2o_consumed = 0.0
    total_h_produced = 0.0
    total_ppi_produced = 0.0
    total_ntp_consumed = 0.0

    for tick in range(_M_TICKS):
        update = proc.next_update(1.0, state)
        sub_deltas = update.get("substrates", {})
        rna_deltas = update.get("rna", {}).get("counts", {})
        _assert_integral_dict("substrates", sub_deltas)

        ntp_used = sum(-float(sub_deltas.get(ntp, 0.0)) for ntp in _NTP_WIDS)
        ppi_delta = float(sub_deltas.get("PPI", 0.0))
        h2o_delta = float(sub_deltas.get("H2O", 0.0))
        h_delta = float(sub_deltas.get("H", 0.0))
        assert ppi_delta == ntp_used, f"tick={tick}: PPI ({ppi_delta}) != sum(usedNTPs) ({ntp_used})"
        assert h2o_delta <= 0.0, f"tick={tick}: H2O delta must be nonpositive, got {h2o_delta}"
        assert h_delta == -h2o_delta, f"tick={tick}: H ({h_delta}) != -H2O ({-h2o_delta})"

        nascent_deltas = {k: float(v) for k, v in rna_deltas.items() if k in nascent_set and float(v) != 0.0}
        _assert_integral_dict("rna.counts(nascent)", nascent_deltas)
        assert all(v > 0.0 for v in nascent_deltas.values()), (
            f"tick={tick}: nascent RNA deltas must be nonnegative synthesis counts: {nascent_deltas}"
        )
        n_terminated = sum(nascent_deltas.values())
        assert n_terminated == -h2o_delta, (
            f"tick={tick}: sum(nascent RNA delta) ({n_terminated}) != -delta(H2O) ({-h2o_delta})"
        )

        total_terminated += n_terminated
        total_h2o_consumed += -h2o_delta
        total_h_produced += h_delta
        total_ppi_produced += ppi_delta
        total_ntp_consumed += ntp_used
        _apply_accumulate_deltas(state, update)

    assert total_ntp_consumed > 0.0
    assert total_ppi_produced == total_ntp_consumed
    assert total_terminated >= 1.0, (
        f"Expected >=1 active termination across {_M_TICKS} ticks under generous grants; "
        f"got total_terminated={total_terminated}"
    )
    assert total_h2o_consumed == total_terminated
    assert total_h_produced == total_terminated


def test_water_starved_termination_blocks_release_and_hydrolysis(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """Transcription.m:926-931 clips termination count by available H2O."""
    proc = _fresh_production_tx(production_chassis, rng_seed=0)
    state = _make_active_tx_state(
        proc,
        primary_authority,
        ntp_grant=5000.0,
        water_grant=0.0,
        ambient_water=0.0,
    )

    for tick in range(_M_TICKS):
        update = proc.next_update(1.0, state)
        sub_deltas = update.get("substrates", {})
        rna_deltas = update.get("rna", {}).get("counts", {})
        assert float(sub_deltas.get("H2O", 0.0)) == 0.0, f"tick={tick}: consumed H2O under zero H2O grant"
        assert float(sub_deltas.get("H", 0.0)) == 0.0, f"tick={tick}: emitted H under zero H2O grant"
        pos_rna = {k: float(v) for k, v in rna_deltas.items() if float(v) > 0.0}
        assert not pos_rna, (
            f"tick={tick}: Transcription released RNA under zero H2O grant "
            f"(violates Transcription.m:926-931): n_keys={len(pos_rna)}, sum={sum(pos_rna.values()):.4f}"
        )
        _apply_accumulate_deltas(state, update)


def test_tu_vocabulary_matches_335_fixture_tus_not_525_synthetic_gene_slots(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """Transcription.m:281, 364-370 operates on the 335 fixture TUs, not 525 synthetic TU_001..TU_525."""
    tx_proc = production_chassis["processes"]["karr_transcription"]
    assert tuple(tx_proc.tu_wids) == primary_authority["tu_wids"], (
        f"Production tu_wids length={len(tx_proc.tu_wids)} does not match "
        f"Transcription_flat.mat 335 TUs (expected {len(primary_authority['tu_wids'])})"
    )


def test_two_column_chromosome_copy_fold_change_preserves_second_copy(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """Transcription.m:750-766, 978-986 preserves both chromosome-copy fold-change columns."""
    target_tu = primary_authority["short_tu_wid"]
    tu_wids = primary_authority["tu_wids"]

    # Copy 1 fully repressed (0.0) everywhere; copy 2 strongly activated ONLY on target_tu.
    # A primary-copy-only implementation collapses (0.0, 50.0) -> 0.0 (or raises TypeError).
    fc_copy2_only = {
        wid: ((0.0, 50.0) if wid == target_tu else (0.0, 0.0)) for wid in tu_wids
    }
    fc_all_zero = {wid: (0.0, 0.0) for wid in tu_wids}

    proc_copy2 = _fresh_production_tx(production_chassis, rng_seed=0)
    proc_zero = _fresh_production_tx(production_chassis, rng_seed=0)
    state_copy2 = _make_active_tx_state(
        proc_copy2,
        primary_authority,
        ntp_grant=5000.0,
        water_grant=100.0,
        tx_rate_fold_change=fc_copy2_only,
        two_copy_chromosome=True,
    )
    state_zero = _make_active_tx_state(
        proc_zero,
        primary_authority,
        ntp_grant=5000.0,
        water_grant=100.0,
        tx_rate_fold_change=fc_all_zero,
        two_copy_chromosome=True,
    )

    produced_copy2 = 0.0
    produced_zero = 0.0
    for _ in range(_M_TICKS):
        try:
            u_copy2 = proc_copy2.next_update(1.0, state_copy2)
            u_zero = proc_zero.next_update(1.0, state_zero)
        except (TypeError, ValueError) as exc:
            pytest.fail(
                "Production Transcription rejected two-column (copy1, copy2) "
                f"tx_rate_fold_change contract (Transcription.m:982-985): {exc!r}"
            )
        produced_copy2 += float(u_copy2.get("rna", {}).get("counts", {}).get(target_tu, 0.0))
        produced_zero += float(u_zero.get("rna", {}).get("counts", {}).get(target_tu, 0.0))
        _apply_accumulate_deltas(state_copy2, u_copy2)
        _apply_accumulate_deltas(state_zero, u_zero)

    assert produced_copy2 > produced_zero and produced_copy2 >= 1.0, (
        f"Second chromosome-copy fold-change on {target_tu} (len={primary_authority['short_tu_len']} nt) "
        f"was lost/collapsed: produced_copy2={produced_copy2}, produced_zero={produced_zero}"
    )


def test_zero_grant_anti_oracle_control_emits_zero_synthesis_and_zero_substrate_deltas(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """Grant-bounded evolution: zero NTP+H2O grant must yield zero synthesis and zero substrate deltas."""
    proc = _fresh_production_tx(production_chassis, rng_seed=0)
    state = _make_active_tx_state(
        proc,
        primary_authority,
        ntp_grant=0.0,
        water_grant=0.0,
        ambient_ntp=20000.0,
        ambient_water=500000.0,
    )

    update = proc.next_update(1.0, state)
    sub_deltas = {k: float(v) for k, v in update.get("substrates", {}).items() if float(v) != 0.0}
    assert not sub_deltas, f"Zero-grant tick emitted nonzero substrate deltas: {sub_deltas}"

    pos_rna = {
        k: float(v) for k, v in update.get("rna", {}).get("counts", {}).items() if float(v) > 0.0
    }
    assert not pos_rna, (
        "Zero-grant anti-oracle control failed: production Transcription synthesized RNA "
        f"with zero NTP/H2O grant (n_keys={len(pos_rna)}, sum={sum(pos_rna.values()):.6f})"
    )


def test_design_a_runner_and_production_chassis_share_canonical_transcription_class_without_trace_hint(
    production_chassis: Any,
    primary_authority: dict[str, Any],
) -> None:
    """GUARD DUAL_SUT_DRIFT + Rule 8: runner and chassis must execute the same class, with no trace_hint."""
    chassis_proc = production_chassis["processes"]["karr_transcription"]
    runner_proc = _transcription_process(0)
    assert type(runner_proc) is type(chassis_proc), (
        f"DUAL_SUT_DRIFT: Design-A runner instantiates {type(runner_proc).__qualname__}, "
        f"whereas production build_karr_chassis_v6 instantiates {type(chassis_proc).__qualname__}"
    )

    # Rule 8 anti-trace-cribbing guard: states["trace_hint"] must never steer emitted deltas.
    base_state = _make_active_tx_state(
        _fresh_production_tx(production_chassis, rng_seed=0),
        primary_authority,
        ntp_grant=5000.0,
        water_grant=100.0,
    )
    hinted_state = deepcopy(base_state)
    hinted_state["trace_hint"] = {
        "substrates_next": {"ATP": 999999.0, "PPI": 888888.0},
        "enzymes_next": {"RNA_POLYMERASE": 777.0},
        "boundEnzymes_next": {"RNA_POLYMERASE": 777.0},
    }
    clean_out = _fresh_production_tx(production_chassis, rng_seed=0).next_update(1.0, base_state)
    hinted_out = _fresh_production_tx(production_chassis, rng_seed=0).next_update(1.0, hinted_state)
    assert hinted_out == clean_out, "Production Transcription must ignore states['trace_hint'] (Rule 8)"


def test_production_transcription_nascent_rna_output_compatible_with_cohort1_mass_and_rp_handoff(
    production_chassis: Any,
    primary_authority: dict[str, Any],
    record_property: Any,
) -> None:
    """Transcription.m:364-370 nascent TU output matches RP input and Cohort 1 3530ac9 mass accounting."""
    proc = _fresh_production_tx(production_chassis, rng_seed=0)
    rp_proc = production_chassis["processes"]["karr_rna_processing"]
    nascent_set = set(primary_authority["nascent_wids"])
    assert set(rp_proc.unprocessed_rna_wids) == nascent_set

    state = _make_active_tx_state(proc, primary_authority, ntp_grant=5000.0, water_grant=100.0)
    accumulated_rna: dict[str, float] = {}
    for _ in range(_M_TICKS):
        update = proc.next_update(1.0, state)
        rna_deltas = update.get("rna", {}).get("counts", {})
        for wid, raw_delta in rna_deltas.items():
            delta = float(raw_delta)
            if delta == 0.0:
                continue
            assert wid in nascent_set, (
                f"Production Transcription emitted non-nascent RNA key {wid!r} "
                "(expected 335 Rna_flat.mat nascentIndexs TU_* WIDs matching RP unprocessed inputs)"
            )
            assert delta > 0.0 and np.rint(delta) == delta, (
                f"Nascent RNA delta for {wid} must be a positive integer count, got {delta}"
            )
            accumulated_rna[wid] = accumulated_rna.get(wid, 0.0) + delta
        _apply_accumulate_deltas(state, update)

    assert accumulated_rna, f"No nascent TU RNA produced across {_M_TICKS} ticks"
    expected_mass_g = (
        sum(
            count * primary_authority["nascent_mw_by_wid"][wid]
            for wid, count in accumulated_rna.items()
        )
        / AVOGADRO
    )
    actual_mass_g = _engine_rna_mass_g(production_chassis, {"counts": accumulated_rna})
    record_property("expected_nascent_mass_g", float(expected_mass_g))
    record_property("actual_observer_mass_g", float(actual_mass_g))
    assert expected_mass_g > 0.0
    assert actual_mass_g == pytest.approx(expected_mass_g, rel=1e-12, abs=0.0)
