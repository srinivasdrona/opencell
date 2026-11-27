"""Unit tests for canonical KarrTranscriptionV3Process (335-TU RNAP state machine).

Reconciled during Tranche-3 R14 independent review against preserved legacy RED
receipts in ``artifacts/tranche3/transcription_doer/combined_transcription_pytest.log``:
prior 525-gene ODE surrogate / ``_mechanism_scale`` premises were superseded by
primary-source ``Transcription.m`` + ``Transcription_flat.mat`` 335-TU
polymerization and water-clipped termination. Genuine schema, order-insensitivity,
and fold-change invariants are preserved and strengthened.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
from vivarium.core.engine import Engine

# Ensure pytest imports from this worktree even if another editable install exists.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in loaded.parents:
        for mod_name in list(sys.modules):
            if mod_name == "opencell" or mod_name.startswith("opencell."):
                del sys.modules[mod_name]

from opencell.vivarium.karr_transcription_v3 import KarrTranscriptionV3Process


def _collect_updaters(node):
    if isinstance(node, dict):
        updater = node.get("_updater")
        if updater is not None:
            yield updater
        for value in node.values():
            yield from _collect_updaters(value)


def _make_m2_state(
    process: KarrTranscriptionV3Process,
    *,
    n_active_rnap: float | None = None,
    ntp_pool: float = 5000.0,
    water_pool: float = 100.0,
):
    active = (
        float(process._fallback_n_active_rnap)
        if n_active_rnap is None
        else float(n_active_rnap)
    )
    substrates = {wid: 0.0 for wid in process.substrate_wids}
    for ntp in ("ATP", "CTP", "GTP", "UTP"):
        substrates[ntp] = float(ntp_pool)
    substrates["H2O"] = float(water_pool)
    return {
        "rna": {"counts": {tu: 0.0 for tu in process.tu_wids}},
        "substrates": substrates,
        "complex": {"counts": {"RNA_POLYMERASE": active, "RNA_POLYMERASE_HOLOENZYME": 0.0}},
        "protein": {
            "counts": {
                wid: float(process._enzyme_snapshot_by_wid.get(wid, 0.0))
                for wid in process.monomer_enzyme_wids
            }
        },
    }


def _run_ordered_m2(order: tuple[str, str]) -> tuple[np.ndarray, dict[str, float]]:
    all_processes = {
        "proc_a": KarrTranscriptionV3Process({"rng_seed": 11}),
        "proc_b": KarrTranscriptionV3Process({"rng_seed": 29}),
    }
    processes = {name: all_processes[name] for name in order}
    topology = {
        name: {
            "rna": ("rna",),
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "tx_rate_fold_change": ("tx_rate_fold_change",),
            "chromosome": ("chromosome",),
        }
        for name in order
    }
    init_state = _make_m2_state(all_processes["proc_a"], ntp_pool=20000.0, water_pool=500.0)
    engine = Engine(
        processes=processes,
        topology=topology,
        initial_state=init_state,
        emit_step=1.0,
        display_info=False,
    )
    engine.update(10.0)
    final_state = engine.state.get_value()
    rna_vec = np.array(
        [float(final_state["rna"]["counts"][tu]) for tu in all_processes["proc_a"].tu_wids]
    )
    sub_map = {wid: float(final_state["substrates"][wid]) for wid in all_processes["proc_a"].substrate_wids}
    return rna_vec, sub_map


def test_calc_resource_requirements_matches_fixture_nmp_and_water() -> None:
    v3 = KarrTranscriptionV3Process({"rng_seed": 0})
    n_active = float(v3._fallback_n_active_rnap)
    req = v3.calc_resource_requirements(n_active, dt_s=1.0)

    expected_total_ntp = 2.0 * n_active * v3.elongation_rate
    assert sum(req[ntp] for ntp in ("ATP", "CTP", "GTP", "UTP")) == pytest.approx(
        expected_total_ntp, rel=1e-12, abs=0.0
    )
    assert req["H2O"] == pytest.approx(n_active, rel=1e-12, abs=0.0)
    assert req["UTP"] > req["ATP"] > req["CTP"] > req["GTP"]


def test_schema_only_accumulate() -> None:
    schema = KarrTranscriptionV3Process({}).ports_schema()

    assert len(schema["rna"]["counts"]) == 335
    for leaf in schema["rna"]["counts"].values():
        assert leaf["_updater"] == "accumulate"

    for leaf in schema["tx_rate_fold_change"].values():
        assert leaf["_updater"] == "set"
        assert leaf["_default"] == pytest.approx(1.0)

    updaters = set(_collect_updaters(schema))
    assert "accumulate" in updaters
    assert "set" in updaters


def test_order_insensitivity() -> None:
    rna_ab, sub_ab = _run_ordered_m2(("proc_a", "proc_b"))
    rna_ba, sub_ba = _run_ordered_m2(("proc_b", "proc_a"))
    np.testing.assert_allclose(rna_ab, rna_ba, rtol=0.0, atol=1e-12)
    for wid, val in sub_ab.items():
        assert val == pytest.approx(sub_ba[wid], rel=0.0, abs=1e-12)


def test_substrate_stoichiometry_conserves_ppi_and_water_hydrolysis() -> None:
    v3 = KarrTranscriptionV3Process({"rng_seed": 0})
    state = _make_m2_state(v3, ntp_pool=20000.0, water_pool=500.0)
    total_ntp = 0.0
    total_term = 0.0
    for _ in range(50):
        upd = v3.next_update(1.0, state)
        subs = upd.get("substrates", {})
        tick_ntp = sum(-float(subs.get(ntp, 0.0)) for ntp in ("ATP", "CTP", "GTP", "UTP"))
        assert float(subs.get("PPI", 0.0)) == tick_ntp
        tick_h2o = -float(subs.get("H2O", 0.0))
        assert float(subs.get("H", 0.0)) == tick_h2o
        tick_rna = sum(float(v) for v in upd.get("rna", {}).get("counts", {}).values())
        assert tick_rna == tick_h2o
        total_ntp += tick_ntp
        total_term += tick_h2o
    assert total_ntp > 0.0
    assert total_term >= 1.0


def test_fold_change_tu_key_selects_target_tu_on_initiation() -> None:
    target_tu = "TU_140"
    v3_target = KarrTranscriptionV3Process({"rng_seed": 0})
    v3_zero = KarrTranscriptionV3Process({"rng_seed": 0})

    state_target = _make_m2_state(v3_target)
    state_target["tx_rate_fold_change"] = {
        tu: (50.0 if tu == target_tu else 0.0) for tu in v3_target.tu_wids
    }
    state_zero = _make_m2_state(v3_zero)
    state_zero["tx_rate_fold_change"] = {tu: 0.0 for tu in v3_zero.tu_wids}

    prod_target = 0.0
    prod_zero = 0.0
    for _ in range(100):
        u_t = v3_target.next_update(1.0, state_target)
        u_z = v3_zero.next_update(1.0, state_zero)
        prod_target += float(u_t.get("rna", {}).get("counts", {}).get(target_tu, 0.0))
        prod_zero += float(u_z.get("rna", {}).get("counts", {}).get(target_tu, 0.0))

    assert prod_target > prod_zero and prod_target >= 1.0


def test_unknown_fold_change_key_is_ignored() -> None:
    base_proc = KarrTranscriptionV3Process({"rng_seed": 0})
    noisy_proc = KarrTranscriptionV3Process({"rng_seed": 0})

    base_state = _make_m2_state(base_proc)
    noisy_state = _make_m2_state(noisy_proc)
    noisy_state["tx_rate_fold_change"] = {"NOT_A_TU": 99.0}

    for _ in range(25):
        assert noisy_proc.next_update(1.0, noisy_state) == base_proc.next_update(1.0, base_state)


def test_unity_fold_change_dict_matches_unwired() -> None:
    base_proc = KarrTranscriptionV3Process({"rng_seed": 0})
    ones_proc = KarrTranscriptionV3Process({"rng_seed": 0})

    base_state = _make_m2_state(base_proc)
    ones_state = _make_m2_state(ones_proc)
    ones_state["tx_rate_fold_change"] = {"TU_001": 1.0, "TU_002": 1.0}

    for _ in range(25):
        assert ones_proc.next_update(1.0, ones_state) == base_proc.next_update(1.0, base_state)
