"""Frozen primary-source regression contract for Translation (Cohort-3 R15).

Independent TEST AUTHOR contract — NOT an L2.2 statistical gate or eligibility
claim. Every quantitative assertion is derived directly from primary MATLAB
source and canonical flat fixtures:
  - Translation.m:570-596 (calcResourceRequirements_Current: GTP & H2O only)
  - Translation.m:606-611 (ribosome/polypeptide synchronization guard)
  - Translation.m:629-650, 740-767, 883-886 (atomic normal-binding lifecycle,
    row-802 bound 70S distinct from row-400 mature 70S, slot allocation & sync)
  - Translation.m:671-733, 771-860, 904-911 & polymerize.m (sequence-driven
    charged-tRNA polymerization, free-tRNA recovery, exact GTP/H2O/GDP/PI/H
    writeback, first-codon H2O, termination into 30S + 50S)
  - Simulation/evolveState.m:48-55 (tRNAAminoacylation strictly before
    Translation without double AA charging)

Port conventions match accepted cross-process contracts:
  - cohort2-trna-20261121: 37-key rna.modified_counts & rna.aminoacylated_counts
    (36 tRNAs MG471..MG523 + tmRNA MG_0004)
  - cohort2-rna-decay-20261121: complex.bound_counts.RIBOSOME_70S (row 802)
    distinct from complex.counts.RIBOSOME_70S (row 400), plus public
    ribosome.{states,boundMRNAs,mRNAPositions,tmRNAPositions} and
    polypeptide.{boundMRNAs,nascentMonomerLengths,proteolysisTagLengths,
    abortedPolypeptides} with 'set' updaters.
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from copy import deepcopy
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat
from vivarium.core.engine import Engine

# Ensure worktree-local imports take precedence over any editable install.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

_HELPER_DIR = Path(__file__).resolve().parent
if str(_HELPER_DIR) not in sys.path:
    sys.path.insert(0, str(_HELPER_DIR))

from l2_replay_common import forbid_sut_oracle_file_io  # noqa: E402

from opencell.vivarium.karr_composite import build_karr_chassis_v6  # noqa: E402
from opencell.vivarium.karr_request_calculators import RequestCalculatorTranslation  # noqa: E402
from opencell.vivarium.karr_translation_v3 import KarrTranslationV3Process  # noqa: E402
from opencell.vivarium.protein_state import MIGRATED_WIDS  # noqa: E402

_RIBOSOME_FIELDS = ("states", "boundMRNAs", "mRNAPositions", "tmRNAPositions")
_POLYPEPTIDE_FIELDS = (
    "boundMRNAs",
    "nascentMonomerLengths",
    "proteolysisTagLengths",
    "abortedPolypeptides",
)
_AA_AND_FMET_WIDS = (
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "FMET",
)
_ENERGY_AND_BYPRODUCT_WIDS = ("GTP", "GDP", "PI", "H2O", "H")
_ELONGATION_FACTOR_WIDS = (
    "MG_089_DIMER",
    "MG_026_MONOMER",
    "MG_451_DIMER",
    "MG_433_DIMER",
)


def _wids(arr: Any) -> list[str]:
    out: list[str] = []
    for raw in np.asarray(arr, dtype=object).reshape(-1):
        item: Any = raw
        while isinstance(item, np.ndarray):
            item = "" if item.size == 0 else item.flat[0]
        out.append(str(item))
    return out


def _load_flat_fixture(name: str) -> Any:
    path = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / f"{name}_flat.mat"
    return loadmat(str(path), squeeze_me=True, struct_as_record=False)["data"].fixture


@pytest.fixture(scope="module")
def source_bundle() -> dict[str, Any]:
    tl = _load_flat_fixture("Translation")
    rib = _load_flat_fixture("Ribosome")
    pol = _load_flat_fixture("Polypeptide")
    cpx = _load_flat_fixture("ProteinComplex")
    rna = _load_flat_fixture("Rna")
    m2 = json.loads(
        (_REPO_ROOT / "data" / "karr_fixtures" / "karr_native_m2.json").read_text(encoding="utf-8")
    )["ids"]

    substrate_wids = _wids(tl.substrateWholeCellModelIDs)
    enzyme_wids = _wids(tl.enzymeWholeCellModelIDs)
    trna_wids = _wids(tl.freeTRNAWholeCellModelIDs)
    tmrna_wid = str(tl.aminoacylatedTMRNAWholeCellModelID)
    trna_and_tmrna_wids = [*trna_wids, tmrna_wid]

    mon_enzyme_idxs = np.atleast_1d(tl.enzymeMonomerLocalIndexs).astype(int) - 1
    cpx_enzyme_idxs = np.atleast_1d(tl.enzymeComplexLocalIndexs).astype(int) - 1
    monomer_enzyme_wids = [enzyme_wids[i] for i in mon_enzyme_idxs]
    complex_enzyme_wids = [enzyme_wids[i] for i in cpx_enzyme_idxs]

    coding_rows = np.flatnonzero(np.asarray(m2["gene_types_525"]) == "mRNA")
    rna_wids = _wids(rna.wholeCellModelIDs)
    mature_rows = np.atleast_1d(rna.matureIndexs).astype(int) - 1
    mrna_cols = np.atleast_1d(rna.matureMRNAIndexs).astype(int) - 1
    mrna_wids = [rna_wids[mature_rows[c]] for c in mrna_cols]
    mrna_gene_comp = np.asarray(rna.matureRNAGeneComposition, dtype=np.int64)[
        np.ix_(coding_rows, mrna_cols)
    ]
    mrna_counts_fx = np.asarray(rna.counts, dtype=np.int64)[mature_rows[mrna_cols], 0]

    # Verify canonical fixture algebraic identity before any test runs.
    assert len(trna_wids) == 36
    assert len(trna_and_tmrna_wids) == 37
    assert np.array_equal(mrna_gene_comp @ mrna_counts_fx, np.asarray(tl.mRNAs, dtype=np.int64))

    monomer_trna_seqs = [
        np.asarray(seq, dtype=np.int64).reshape(-1)
        for seq in np.asarray(pol.monomerTRNASequences, dtype=object).reshape(-1)
    ]
    monomer_lengths = np.asarray(pol.monomerLengths, dtype=np.int64).reshape(-1)
    monomer_wids = _wids(pol.monomerWholeCellModelIDs)

    cpx_mat_idx = np.atleast_1d(cpx.matureIndexs).astype(int)
    cpx_bnd_idx = np.atleast_1d(cpx.boundIndexs).astype(int)
    r70_local = int(np.atleast_1d(cpx.ribosome70SIndexs)[0])
    r30_local = int(np.atleast_1d(cpx.ribosome30SIndexs)[0])
    r50_local = int(np.atleast_1d(cpx.ribosome50SIndexs)[0])

    # Identify first two monocistronic mature mRNAs from Rna.matureRNAGeneComposition.
    mono_cols = np.flatnonzero(mrna_gene_comp.sum(axis=0) == 1)
    mono_a_col, mono_b_col = int(mono_cols[0]), int(mono_cols[1])
    mono_a_gene_1based = int(np.flatnonzero(mrna_gene_comp[:, mono_a_col])[0]) + 1
    mono_b_gene_1based = int(np.flatnonzero(mrna_gene_comp[:, mono_b_col])[0]) + 1

    return {
        "tl": tl,
        "rib": rib,
        "pol": pol,
        "cpx": cpx,
        "rna": rna,
        "step_size_s": float(tl.stepSizeSec),
        "elongation_rate": int(tl.ribosomeElongationRate),
        "substrate_wids": substrate_wids,
        "enzyme_wids": enzyme_wids,
        "monomer_enzyme_wids": monomer_enzyme_wids,
        "complex_enzyme_wids": complex_enzyme_wids,
        "trna_wids": trna_wids,
        "tmrna_wid": tmrna_wid,
        "trna_and_tmrna_wids": trna_and_tmrna_wids,
        "mrna_wids": mrna_wids,
        "mrna_counts_fx": mrna_counts_fx,
        "mrna_gene_comp": mrna_gene_comp,
        "monomer_trna_seqs": monomer_trna_seqs,
        "monomer_lengths": monomer_lengths,
        "monomer_wids": monomer_wids,
        "rib_active": int(rib.activeValue),
        "rib_not_exist": int(rib.notExistValue),
        "rib_stalled": int(rib.stalledValue),
        "cpx_mature30s_row_1based": int(cpx_mat_idx[r30_local - 1]),
        "cpx_mature50s_row_1based": int(cpx_mat_idx[r50_local - 1]),
        "cpx_mature70s_row_1based": int(cpx_mat_idx[r70_local - 1]),
        "cpx_bound70s_row_1based": int(cpx_bnd_idx[r70_local - 1]),
        "mono_a": {
            "mrna_wid": mrna_wids[mono_a_col],
            "gene_1based": mono_a_gene_1based,
            "monomer_wid": monomer_wids[mono_a_gene_1based - 1],
            "length": int(monomer_lengths[mono_a_gene_1based - 1]),
            "trna_seq": monomer_trna_seqs[mono_a_gene_1based - 1],
        },
        "mono_b": {
            "mrna_wid": mrna_wids[mono_b_col],
            "gene_1based": mono_b_gene_1based,
            "monomer_wid": monomer_wids[mono_b_gene_1based - 1],
            "length": int(monomer_lengths[mono_b_gene_1based - 1]),
            "trna_seq": monomer_trna_seqs[mono_b_gene_1based - 1],
        },
    }


@pytest.fixture(scope="module")
def chassis_v6() -> Any:
    return build_karr_chassis_v6(time_step_s=1.0)


def _make_process(bundle: dict[str, Any], **overrides: Any) -> KarrTranslationV3Process:
    params: dict[str, Any] = {
        "time_step": bundle["step_size_s"],
        "use_allocator_budget": True,
        "write_substrate_deltas": True,
        "rng_seed": 7,
    }
    params.update(overrides)
    return KarrTranslationV3Process(params)


def _build_public_state(
    bundle: dict[str, Any],
    proc: KarrTranslationV3Process,
    *,
    use_fixture_snapshot: bool = False,
    free_enzymes: dict[str, int] | None = None,
    bound_enzymes: dict[str, int] | None = None,
    rib_states: list[int] | np.ndarray | None = None,
    rib_bound_mrnas: list[int] | np.ndarray | None = None,
    rib_mrna_positions: list[int] | np.ndarray | None = None,
    rib_tmrna_positions: list[int] | np.ndarray | None = None,
    mrna_modified: dict[str, int] | None = None,
    free_trnas: dict[str, int] | None = None,
    aminoacylated_trnas: dict[str, int] | None = None,
    free_tmrna: int | None = None,
    aminoacylated_tmrna: int | None = None,
    bound_tmrna: int | None = None,
    substrates_pool: dict[str, float] | None = None,
    substrates_grant: dict[str, float] | None = None,
) -> dict[str, Any]:
    tl = bundle["tl"]
    rib = bundle["rib"]
    pol = bundle["pol"]
    ewids = bundle["enzyme_wids"]
    swids = bundle["substrate_wids"]

    fx_free_enz = dict(zip(ewids, [int(x) for x in np.asarray(tl.enzymes).reshape(-1)], strict=True))
    fx_bound_enz = dict(
        zip(ewids, [int(x) for x in np.asarray(tl.boundEnzymes).reshape(-1)], strict=True)
    )
    free_e = dict(fx_free_enz) if use_fixture_snapshot else dict.fromkeys(ewids, 0)
    bound_e = dict(fx_bound_enz) if use_fixture_snapshot else dict.fromkeys(ewids, 0)
    if free_enzymes:
        free_e.update(free_enzymes)
    if bound_enzymes:
        bound_e.update(bound_enzymes)

    protein_counts = {w: float(free_e[w]) for w in bundle["monomer_enzyme_wids"]}
    protein_bound_counts = {w: float(bound_e[w]) for w in bundle["monomer_enzyme_wids"]}
    complex_counts = {w: float(free_e[w]) for w in bundle["complex_enzyme_wids"]}
    complex_bound_counts = {w: float(bound_e[w]) for w in bundle["complex_enzyme_wids"]}

    unprocessed_counts = {
        pid: 0.0 for pid in bundle["monomer_wids"] if pid not in MIGRATED_WIDS
    }
    nascent_migrated = {pid: {"c": 0.0} for pid in MIGRATED_WIDS}

    if use_fixture_snapshot:
        mrna_map = dict(
            zip(bundle["mrna_wids"], [float(x) for x in bundle["mrna_counts_fx"]], strict=True)
        )
        free_trna_map = dict(
            zip(
                bundle["trna_wids"],
                [float(x) for x in np.asarray(tl.freeTRNAs).reshape(-1)],
                strict=True,
            )
        )
        aa_trna_map = dict(
            zip(
                bundle["trna_wids"],
                [float(x) for x in np.asarray(tl.aminoacylatedTRNAs).reshape(-1)],
                strict=True,
            )
        )
        tm_free_val = float(tl.freeTMRNA)
        tm_aa_val = float(tl.aminoacylatedTMRNA)
        tm_bnd_val = float(tl.boundTMRNA)
    else:
        mrna_map = dict.fromkeys(bundle["mrna_wids"], 0.0)
        free_trna_map = dict.fromkeys(bundle["trna_wids"], 0.0)
        aa_trna_map = dict.fromkeys(bundle["trna_wids"], 0.0)
        tm_free_val = 0.0
        tm_aa_val = 0.0
        tm_bnd_val = 0.0

    if mrna_modified:
        mrna_map.update({k: float(v) for k, v in mrna_modified.items()})
    if free_trnas:
        free_trna_map.update({k: float(v) for k, v in free_trnas.items()})
    if aminoacylated_trnas:
        aa_trna_map.update({k: float(v) for k, v in aminoacylated_trnas.items()})
    if free_tmrna is not None:
        tm_free_val = float(free_tmrna)
    if aminoacylated_tmrna is not None:
        tm_aa_val = float(aminoacylated_tmrna)
    if bound_tmrna is not None:
        tm_bnd_val = float(bound_tmrna)

    modified_counts = {**mrna_map, **free_trna_map, bundle["tmrna_wid"]: tm_free_val}
    aminoacylated_counts = {**aa_trna_map, bundle["tmrna_wid"]: tm_aa_val}
    bound_counts_rna = {bundle["tmrna_wid"]: tm_bnd_val}

    if use_fixture_snapshot and rib_states is None:
        r_states = np.asarray(rib.states, dtype=np.int64).reshape(-1).copy()
        r_bmrna = np.asarray(rib.boundMRNAs, dtype=np.int64).reshape(-1).copy()
        r_mpos = np.asarray(rib.mRNAPositions, dtype=np.int64).reshape(-1).copy()
        r_tpos = np.asarray(rib.tmRNAPositions, dtype=np.int64).reshape(-1).copy()
        p_aborted = (
            np.asarray(pol.abortedPolypeptides, dtype=np.int64).reshape(-1, 3).copy()
            if np.asarray(pol.abortedPolypeptides).size
            else np.zeros((0, 3), dtype=np.int64)
        )
    else:
        r_states = np.asarray(rib_states if rib_states is not None else [], dtype=np.int64)
        r_bmrna = np.asarray(
            rib_bound_mrnas if rib_bound_mrnas is not None else np.zeros_like(r_states),
            dtype=np.int64,
        )
        r_mpos = np.asarray(
            rib_mrna_positions if rib_mrna_positions is not None else np.zeros_like(r_states),
            dtype=np.int64,
        )
        r_tpos = np.asarray(
            rib_tmrna_positions if rib_tmrna_positions is not None else np.zeros_like(r_states),
            dtype=np.int64,
        )
        p_aborted = np.zeros((0, 3), dtype=np.int64)

    fx_subs = dict(
        zip(swids, [float(x) for x in np.asarray(tl.substrates).reshape(-1)], strict=True)
    )
    subs_pool = dict(fx_subs)
    if substrates_pool is not None:
        subs_pool.update(substrates_pool)

    if substrates_grant is not None:
        grant = {w: 0.0 for w in swids}
        grant.update(substrates_grant)
    else:
        grant = {
            w: (fx_subs[w] if w in ("GTP", "H2O") else 0.0)
            for w in swids
        }

    return {
        "protein": {
            "counts": protein_counts,
            "bound_counts": protein_bound_counts,
            "unprocessed_counts": unprocessed_counts,
            "compartment_counts": {"nascent": nascent_migrated},
        },
        "complex": {
            "counts": complex_counts,
            "bound_counts": complex_bound_counts,
        },
        "rna": {
            "modified_counts": modified_counts,
            "aminoacylated_counts": aminoacylated_counts,
            "bound_counts": bound_counts_rna,
        },
        "ribosome": {
            "states": r_states,
            "boundMRNAs": r_bmrna,
            "mRNAPositions": r_mpos,
            "tmRNAPositions": r_tpos,
        },
        "polypeptide": {
            "boundMRNAs": r_bmrna.copy(),
            "nascentMonomerLengths": r_mpos.copy(),
            "proteolysisTagLengths": r_tpos.copy(),
            "abortedPolypeptides": p_aborted,
        },
        "substrates": subs_pool,
        "substrates_allocated": {proc.name: grant},
    }


def _run_declared_engine_tick(
    proc: KarrTranslationV3Process,
    initial_state: dict[str, Any],
    timestep: float,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run one tick through a real Vivarium Engine using ONLY declared ports."""
    schema = proc.ports_schema()
    topology = {port: (port,) for port in schema}
    engine = Engine(
        processes={proc.name: proc},
        topology={proc.name: topology},
        initial_state=deepcopy(initial_state),
        display_info=False,
    )
    try:
        with forbid_sut_oracle_file_io():
            engine.update(timestep)
        after = deepcopy(engine.state.get_value())
    finally:
        engine.end()
    return schema, after


def _assert_public_lifecycle_stores_present(after: dict[str, Any]) -> None:
    assert "bound_counts" in after.get("complex", {}), (
        "Translation must declare complex.bound_counts for row-802 RIBOSOME_70S"
    )
    assert "ribosome" in after and set(_RIBOSOME_FIELDS) <= set(after["ribosome"]), (
        "Translation must declare public ribosome.{states,boundMRNAs,mRNAPositions,tmRNAPositions}"
    )
    assert "polypeptide" in after and set(_POLYPEPTIDE_FIELDS) <= set(after["polypeptide"]), (
        "Translation must declare public polypeptide.{boundMRNAs,nascentMonomerLengths,"
        "proteolysisTagLengths,abortedPolypeptides}"
    )
    assert "rna" in after and {"modified_counts", "aminoacylated_counts"} <= set(after["rna"]), (
        "Translation must declare public rna.{modified_counts,aminoacylated_counts}"
    )


def _nascent_protein_delta(
    before: dict[str, Any],
    after: dict[str, Any],
    monomer_wids: list[str],
) -> dict[str, float]:
    out: dict[str, float] = {}
    b_unp = before["protein"]["unprocessed_counts"]
    a_unp = after["protein"]["unprocessed_counts"]
    b_mig = before["protein"]["compartment_counts"]["nascent"]
    a_mig = after["protein"]["compartment_counts"]["nascent"]
    for wid in monomer_wids:
        if wid in MIGRATED_WIDS:
            delta = float(a_mig[wid]["c"]) - float(b_mig[wid]["c"])
        else:
            delta = float(a_unp[wid]) - float(b_unp[wid])
        if delta != 0.0:
            out[wid] = delta
    return out


def _assert_all_integral(mapping: dict[str, Any], label: str) -> None:
    for key, val in mapping.items():
        fval = float(val)
        assert np.isfinite(fval) and fval == np.rint(fval), (
            f"Non-integral {label}[{key}] = {fval}"
        )


def _assert_no_aa_substrate_deltas(
    before: dict[str, Any],
    after: dict[str, Any],
) -> None:
    nonzero = {
        wid: float(after["substrates"][wid]) - float(before["substrates"][wid])
        for wid in _AA_AND_FMET_WIDS
        if float(after["substrates"][wid]) - float(before["substrates"][wid]) != 0.0
    }
    assert nonzero == {}, (
        "Translation.m never decrements free AA/FMET substrates directly "
        f"(polymerization consumes aminoacylated tRNAs); got AA deltas {nonzero}"
    )


def _expected_trna_usage(seq_slice: np.ndarray, trna_wids: list[str]) -> dict[str, int]:
    counts = Counter(int(idx) for idx in seq_slice if int(idx) > 0)
    return {trna_wids[idx - 1]: int(cnt) for idx, cnt in counts.items()}


# =============================================================================
# Group 1: Declared public ports, distinct particle frames, & atomic binding
# =============================================================================


def test_declared_public_ports_and_composite_topology_cover_bound70s_slots_and_trnas(
    source_bundle: dict[str, Any],
    chassis_v6: Any,
) -> None:
    """GUARD PARTICLE_FRAME_CONFLATION & RNADecay normal-binding prerequisite."""
    # Fixture particle-frame proof: mature 70S (row 400) != bound 70S (row 802).
    assert source_bundle["cpx_mature30s_row_1based"] == 397
    assert source_bundle["cpx_mature50s_row_1based"] == 399
    assert source_bundle["cpx_mature70s_row_1based"] == 400
    assert source_bundle["cpx_bound70s_row_1based"] == 802

    proc = chassis_v6.processes["karr_translation"]
    schema = proc.ports_schema()
    topo = chassis_v6.topology["karr_translation"]

    # 1. Distinct bound vs mature 70S on declared complex port (no undeclared boundEnzymes).
    assert "complex" in schema and topo.get("complex") == ("complex",)
    assert "bound_counts" in schema["complex"], (
        "Translation must declare complex.bound_counts for row-802 RIBOSOME_70S"
    )
    assert "RIBOSOME_70S" in schema["complex"]["bound_counts"]
    assert {"RIBOSOME_30S", "RIBOSOME_30S_IF3", "RIBOSOME_50S", "RIBOSOME_70S"} <= set(
        schema["complex"]["counts"]
    )

    # 2. Declared public ribosome & polypeptide slot stores with 'set' updaters.
    assert "ribosome" in schema and topo.get("ribosome") == ("ribosome",)
    assert set(_RIBOSOME_FIELDS) <= set(schema["ribosome"])
    for field in _RIBOSOME_FIELDS:
        assert schema["ribosome"][field].get("_updater") == "set"

    assert "polypeptide" in schema and topo.get("polypeptide") == ("polypeptide",)
    assert set(_POLYPEPTIDE_FIELDS) <= set(schema["polypeptide"])
    for field in _POLYPEPTIDE_FIELDS:
        assert schema["polypeptide"][field].get("_updater") == "set"

    # 3. Declared public rna port aligned with cohort2-trna-20261121 37-key naming.
    assert "rna" in schema and topo.get("rna") == ("rna",)
    for subport in ("modified_counts", "aminoacylated_counts", "bound_counts"):
        assert subport in schema["rna"], f"Translation must declare rna.{subport}"
    aa_schema_keys = set(schema["rna"]["aminoacylated_counts"])
    assert set(source_bundle["trna_and_tmrna_wids"]) <= aa_schema_keys or "*" in aa_schema_keys
    assert set(source_bundle["trna_and_tmrna_wids"]) <= (
        set(schema["rna"]["modified_counts"])
        | (set(source_bundle["trna_and_tmrna_wids"]) if "*" in schema["rna"]["modified_counts"] else set())
    )


def test_normal_initiation_atomically_binds_row802_and_synchronizes_identified_slots_in_engine(
    source_bundle: dict[str, Any],
) -> None:
    """Translation.m:629-650, 740-767, 883-886 + GUARD DUMMY_SLOT_EXPORT / PARTICLE_FRAME."""
    proc = _make_process(source_bundle)
    mono_a = source_bundle["mono_a"]
    mono_b = source_bundle["mono_b"]

    before = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=False,
        free_enzymes={
            "MG_173_MONOMER": 10,  # IF1
            "MG_142_MONOMER": 10,  # IF2
            "MG_196_MONOMER": 10,  # IF3
            "RIBOSOME_30S": 5,
            "RIBOSOME_30S_IF3": 0,
            "RIBOSOME_50S": 3,
            "RIBOSOME_70S": 0,  # free mature 70S (row 400)
        },
        bound_enzymes={"RIBOSOME_70S": 0},  # bound 70S (row 802)
        # Empty slot arrays exercise Translation.m:635-647 dynamic allocation.
        rib_states=[],
        mrna_modified={mono_a["mrna_wid"]: 2, mono_b["mrna_wid"]: 1},
        substrates_grant={"GTP": 100.0, "H2O": 100.0},
    )

    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])
    _assert_public_lifecycle_stores_present(after)

    # Exact subunit/factor transitions:
    # 30S(5) + IF3(10) -> 30S_IF3(5), 30S(0), IF3(5)
    # n_init = min(30S_IF3=5, 50S=3, IF1=10, IF2=10, min(100,100)=100, mRNAs=3) = 3
    # -> bound70S=+3, 30S_IF3=2, 50S=0, IF3=5+3=8, free mature 70S(row 400)=0 unchanged!
    assert after["complex"]["bound_counts"]["RIBOSOME_70S"] == 3.0
    assert after["complex"]["counts"]["RIBOSOME_70S"] == 0.0, (
        "Initiation binds row-802 complex.bound_counts.RIBOSOME_70S, never free mature row-400"
    )
    assert after["complex"]["counts"]["RIBOSOME_30S"] == 0.0
    assert after["complex"]["counts"]["RIBOSOME_30S_IF3"] == 2.0
    assert after["complex"]["counts"]["RIBOSOME_50S"] == 0.0
    assert after["protein"]["counts"]["MG_196_MONOMER"] == 8.0

    # Atomic identified slots (GUARD DUMMY_SLOT_EXPORT):
    r_states = np.asarray(after["ribosome"]["states"], dtype=np.int64)
    r_bmrna = np.asarray(after["ribosome"]["boundMRNAs"], dtype=np.int64)
    r_mpos = np.asarray(after["ribosome"]["mRNAPositions"], dtype=np.int64)
    r_tpos = np.asarray(after["ribosome"]["tmRNAPositions"], dtype=np.int64)

    active_mask = r_states == source_bundle["rib_active"]
    absent_mask = r_states == source_bundle["rib_not_exist"]
    assert int(np.sum(active_mask)) == 3
    assert int(np.sum(r_states == source_bundle["rib_stalled"])) == 0
    assert np.all(active_mask | absent_mask)

    # Without-replacement bndProbs decrement across total 3 mRNA copies -> exact multiset.
    assert Counter(int(x) for x in r_bmrna[active_mask]) == Counter(
        {mono_a["gene_1based"]: 2, mono_b["gene_1based"]: 1}
    ), "Newly bound slots must identify live mRNA species without default-zero/archive dummies"
    assert np.all(r_mpos[active_mask] == 0)
    assert np.all(r_tpos[active_mask] == 0)
    assert np.all(r_bmrna[absent_mask] == 0)
    assert np.all(r_mpos[absent_mask] == 0)
    assert np.all(r_tpos[absent_mask] == 0)

    # Exact Polypeptide synchronization (Translation.m:883-886).
    np.testing.assert_array_equal(after["polypeptide"]["boundMRNAs"], r_bmrna)
    np.testing.assert_array_equal(after["polypeptide"]["nascentMonomerLengths"], r_mpos)
    np.testing.assert_array_equal(after["polypeptide"]["proteolysisTagLengths"], r_tpos)
    assert np.asarray(after["polypeptide"]["abortedPolypeptides"]).shape == (0, 3)

    # Exact initiation energy writeback (1 GTP + 1 H2O -> 1 GDP + 1 PI + 1 H per initiation).
    for wid, expected_delta in (("GTP", -3.0), ("H2O", -3.0), ("GDP", 3.0), ("PI", 3.0), ("H", 3.0)):
        assert after["substrates"][wid] - before["substrates"][wid] == expected_delta
    _assert_no_aa_substrate_deltas(before, after)


def test_free_mature_70s_row400_cannot_masquerade_as_bound_active_ribosomes(
    source_bundle: dict[str, Any],
) -> None:
    """GUARD PARTICLE_FRAME_CONFLATION: free mature 70S (row 400) != bound 70S (row 802)."""
    proc = _make_process(source_bundle)
    before = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=False,
        free_enzymes={
            "MG_173_MONOMER": 20,
            "MG_142_MONOMER": 20,
            "MG_196_MONOMER": 20,
            "MG_089_DIMER": 20,
            "MG_026_MONOMER": 20,
            "MG_451_DIMER": 20,
            "MG_433_DIMER": 20,
            "MG_258_MONOMER": 20,
            "MG_435_MONOMER": 20,
            "RIBOSOME_30S": 0,
            "RIBOSOME_30S_IF3": 0,
            "RIBOSOME_50S": 0,
            "RIBOSOME_70S": 50,  # abundant free mature 70S (row 400)
        },
        bound_enzymes={"RIBOSOME_70S": 0},  # zero bound 70S (row 802)
        rib_states=[],
        mrna_modified={source_bundle["mono_a"]["mrna_wid"]: 10},
        aminoacylated_trnas=dict.fromkeys(source_bundle["trna_wids"], 50),
        substrates_grant={"GTP": 1000.0, "H2O": 1000.0},
    )

    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])
    assert _nascent_protein_delta(before, after, source_bundle["monomer_wids"]) == {}
    assert after["complex"]["bound_counts"]["RIBOSOME_70S"] == 0.0
    assert after["complex"]["counts"]["RIBOSOME_70S"] == 50.0
    for wid in (*_AA_AND_FMET_WIDS, *_ENERGY_AND_BYPRODUCT_WIDS):
        assert after["substrates"][wid] == before["substrates"][wid]
    for wid in source_bundle["trna_and_tmrna_wids"]:
        assert after["rna"]["aminoacylated_counts"][wid] == before["rna"]["aminoacylated_counts"][wid]


def test_desynchronized_ribosome_polypeptide_state_raises_loudly(
    source_bundle: dict[str, Any],
) -> None:
    """Translation.m:606-611 throws when Ribosome and Polypeptide states diverge."""
    proc = _make_process(source_bundle)
    state = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=True,
    )
    state["polypeptide"]["boundMRNAs"] = state["polypeptide"]["boundMRNAs"].copy()
    state["polypeptide"]["boundMRNAs"][0] = 0  # desync from ribosome.boundMRNAs[0]
    with pytest.raises((ValueError, RuntimeError)):
        with forbid_sut_oracle_file_io():
            proc.next_update(source_bundle["step_size_s"], state)


# =============================================================================
# Group 2: Charged-tRNA & mRNA-sequence polymerization + tRNA < TL ordering
# =============================================================================


@pytest.mark.parametrize("start_pos", [0, 1], ids=["first_codon_extra_h2o", "mid_chain"])
def test_single_ribosome_elongation_depletes_exact_charged_trnas_and_recovers_free_trnas(
    source_bundle: dict[str, Any],
    start_pos: int,
) -> None:
    """Translation.m:705-712, 771-795, 904-911 + polymerize.m exact stoichiometry."""
    proc = _make_process(source_bundle)
    mono_a = source_bundle["mono_a"]
    rate = source_bundle["elongation_rate"]
    expected_slice = mono_a["trna_seq"][start_pos : start_pos + rate]
    assert expected_slice.size == rate
    expected_usage = _expected_trna_usage(expected_slice, source_bundle["trna_wids"])

    before = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=False,
        free_enzymes={
            "MG_089_DIMER": 10,
            "MG_026_MONOMER": 10,
            "MG_451_DIMER": 10,
            "MG_433_DIMER": 10,
            "MG_258_MONOMER": 10,
            "MG_435_MONOMER": 10,
            "MG_196_MONOMER": 10,
        },
        bound_enzymes={"RIBOSOME_70S": 1},
        rib_states=[source_bundle["rib_active"]],
        rib_bound_mrnas=[mono_a["gene_1based"]],
        rib_mrna_positions=[start_pos],
        rib_tmrna_positions=[0],
        mrna_modified={mono_a["mrna_wid"]: 1},
        free_trnas=dict.fromkeys(source_bundle["trna_wids"], 10),
        aminoacylated_trnas=dict.fromkeys(source_bundle["trna_wids"], 50),
        substrates_grant={"GTP": 200.0, "H2O": 200.0},
    )

    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])
    _assert_public_lifecycle_stores_present(after)

    # Exact charged-tRNA depletion & free-tRNA recovery (36 tRNAs conserved elementwise).
    for wid in source_bundle["trna_wids"]:
        used = float(expected_usage.get(wid, 0))
        d_aa = after["rna"]["aminoacylated_counts"][wid] - before["rna"]["aminoacylated_counts"][wid]
        d_free = after["rna"]["modified_counts"][wid] - before["rna"]["modified_counts"][wid]
        assert d_aa == -used, f"Charged tRNA {wid}: expected {-used}, got {d_aa}"
        assert d_free == used, f"Free tRNA {wid} recovery: expected +{used}, got {d_free}"

    # Synchronized position advance (no termination since start_pos + 16 < length).
    assert int(after["ribosome"]["mRNAPositions"][0]) == start_pos + rate
    assert int(after["polypeptide"]["nascentMonomerLengths"][0]) == start_pos + rate
    assert _nascent_protein_delta(before, after, source_bundle["monomer_wids"]) == {}

    # Exact GTP / H2O / GDP / PI / H writeback (including first-codon extra H2O at pos==0).
    e_used = float(2 * rate)
    extra_first_codon_h2o = 1.0 if start_pos == 0 else 0.0
    assert after["substrates"]["GTP"] - before["substrates"]["GTP"] == -e_used
    assert after["substrates"]["GDP"] - before["substrates"]["GDP"] == e_used
    assert after["substrates"]["PI"] - before["substrates"]["PI"] == e_used
    assert after["substrates"]["H2O"] - before["substrates"]["H2O"] == -(
        e_used + extra_first_codon_h2o
    )
    assert after["substrates"]["H"] - before["substrates"]["H"] == e_used + float(rate)
    _assert_no_aa_substrate_deltas(before, after)


def test_missing_required_charged_trna_halts_elongation_despite_abundant_free_aas(
    source_bundle: dict[str, Any],
) -> None:
    """Zeroing the 3rd codon's charged tRNA must halt at 2 residues (not AA surrogate)."""
    proc = _make_process(source_bundle)
    mono_a = source_bundle["mono_a"]
    seq = mono_a["trna_seq"]
    # Pick the first codon index k >= 1 whose tRNA species differs from all earlier codons.
    seen = {int(seq[0])}
    stop_pos = next(k for k in range(1, 16) if int(seq[k]) not in seen)
    blocking_trna = source_bundle["trna_wids"][int(seq[stop_pos]) - 1]
    expected_usage = _expected_trna_usage(seq[:stop_pos], source_bundle["trna_wids"])

    aa_trnas = dict.fromkeys(source_bundle["trna_wids"], 50)
    aa_trnas[blocking_trna] = 0

    before = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=False,
        free_enzymes={
            "MG_089_DIMER": 10,
            "MG_026_MONOMER": 10,
            "MG_451_DIMER": 10,
            "MG_433_DIMER": 10,
        },
        bound_enzymes={"RIBOSOME_70S": 1},
        rib_states=[source_bundle["rib_active"]],
        rib_bound_mrnas=[mono_a["gene_1based"]],
        rib_mrna_positions=[0],
        rib_tmrna_positions=[0],
        mrna_modified={mono_a["mrna_wid"]: 1},
        free_trnas=dict.fromkeys(source_bundle["trna_wids"], 10),
        aminoacylated_trnas=aa_trnas,
        # Abundant free AAs in both pool and grant must NOT bypass missing charged tRNA.
        substrates_grant={
            **dict.fromkeys(_AA_AND_FMET_WIDS, 10_000.0),
            "GTP": 200.0,
            "H2O": 200.0,
        },
    )

    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])
    _assert_public_lifecycle_stores_present(after)

    assert int(after["ribosome"]["mRNAPositions"][0]) == stop_pos
    assert int(after["polypeptide"]["nascentMonomerLengths"][0]) == stop_pos
    for wid in source_bundle["trna_wids"]:
        used = float(expected_usage.get(wid, 0))
        assert (
            after["rna"]["aminoacylated_counts"][wid] - before["rna"]["aminoacylated_counts"][wid]
            == -used
        )
        assert (
            after["rna"]["modified_counts"][wid] - before["rna"]["modified_counts"][wid] == used
        )
    e_used = float(2 * stop_pos)
    assert after["substrates"]["GTP"] - before["substrates"]["GTP"] == -e_used
    assert after["substrates"]["H2O"] - before["substrates"]["H2O"] == -(e_used + 1.0)
    assert after["substrates"]["GDP"] - before["substrates"]["GDP"] == e_used
    assert after["substrates"]["PI"] - before["substrates"]["PI"] == e_used
    assert after["substrates"]["H"] - before["substrates"]["H"] == e_used + float(stop_pos)
    _assert_no_aa_substrate_deltas(before, after)


def test_sequence_completion_terminates_releases_70s_into_30s_50s_and_clears_slot(
    source_bundle: dict[str, Any],
) -> None:
    """Translation.m:798-860 exact completion, monomer +1, 70S->30S+50S, slot clear."""
    proc = _make_process(source_bundle)
    mono_a = source_bundle["mono_a"]
    rem = 5
    start_pos = mono_a["length"] - rem
    expected_usage = _expected_trna_usage(mono_a["trna_seq"][start_pos:], source_bundle["trna_wids"])

    before = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=False,
        free_enzymes={
            "MG_089_DIMER": 10,
            "MG_026_MONOMER": 10,
            "MG_451_DIMER": 10,
            "MG_433_DIMER": 10,
            "MG_258_MONOMER": 10,  # RF1
            "MG_435_MONOMER": 10,  # RRF
            "MG_196_MONOMER": 10,  # IF3
        },
        bound_enzymes={"RIBOSOME_70S": 1},
        rib_states=[source_bundle["rib_active"]],
        rib_bound_mrnas=[mono_a["gene_1based"]],
        rib_mrna_positions=[start_pos],
        rib_tmrna_positions=[0],
        mrna_modified={mono_a["mrna_wid"]: 1},
        free_trnas=dict.fromkeys(source_bundle["trna_wids"], 10),
        aminoacylated_trnas=dict.fromkeys(source_bundle["trna_wids"], 50),
        substrates_grant={"GTP": 100.0, "H2O": 100.0},
    )

    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])

    # Exact nascent monomer emission ONLY for the completing gene.
    assert _nascent_protein_delta(before, after, source_bundle["monomer_wids"]) == {
        mono_a["monomer_wid"]: 1.0
    }

    # Exact ribosome release: bound 70S -1 -> mature 30S +1, mature 50S +1; mature 70S stays 0.
    assert after["complex"]["bound_counts"]["RIBOSOME_70S"] == 0.0
    assert after["complex"]["counts"]["RIBOSOME_30S"] == 1.0
    assert after["complex"]["counts"]["RIBOSOME_50S"] == 1.0
    assert after["complex"]["counts"]["RIBOSOME_70S"] == 0.0

    # Cleared & synchronized slot.
    assert int(after["ribosome"]["states"][0]) == source_bundle["rib_not_exist"]
    assert int(after["ribosome"]["boundMRNAs"][0]) == 0
    assert int(after["ribosome"]["mRNAPositions"][0]) == 0
    assert int(after["ribosome"]["tmRNAPositions"][0]) == 0
    np.testing.assert_array_equal(after["polypeptide"]["boundMRNAs"], after["ribosome"]["boundMRNAs"])
    np.testing.assert_array_equal(
        after["polypeptide"]["nascentMonomerLengths"], after["ribosome"]["mRNAPositions"]
    )
    np.testing.assert_array_equal(
        after["polypeptide"]["proteolysisTagLengths"], after["ribosome"]["tmRNAPositions"]
    )

    # Exact tRNA & energy/byproduct stoichiometry: 2*5 (elong) + 2 (term) = 12 GTP/H2O.
    for wid in source_bundle["trna_wids"]:
        used = float(expected_usage.get(wid, 0))
        assert (
            after["rna"]["aminoacylated_counts"][wid] - before["rna"]["aminoacylated_counts"][wid]
            == -used
        )
        assert (
            after["rna"]["modified_counts"][wid] - before["rna"]["modified_counts"][wid] == used
        )
    e_used = float(2 * rem + 2)
    assert after["substrates"]["GTP"] - before["substrates"]["GTP"] == -e_used
    assert after["substrates"]["H2O"] - before["substrates"]["H2O"] == -e_used
    assert after["substrates"]["GDP"] - before["substrates"]["GDP"] == e_used
    assert after["substrates"]["PI"] - before["substrates"]["PI"] == e_used
    assert after["substrates"]["H"] - before["substrates"]["H"] == e_used + float(rem)
    _assert_no_aa_substrate_deltas(before, after)


def test_no_hardcoded_replay_schedule_fires_when_no_ribosome_reaches_end(
    source_bundle: dict[str, Any],
) -> None:
    """Rejects _L21_REPLAY_TERMINATION_SCHEDULE / archive-seeded phantom terminations."""
    proc = _make_process(source_bundle)
    mono_a = source_bundle["mono_a"]
    before = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=False,
        free_enzymes={
            "MG_089_DIMER": 10,
            "MG_026_MONOMER": 10,
            "MG_451_DIMER": 10,
            "MG_433_DIMER": 10,
            "MG_258_MONOMER": 10,
            "MG_435_MONOMER": 10,
            "MG_196_MONOMER": 10,
        },
        bound_enzymes={"RIBOSOME_70S": 1},
        rib_states=[source_bundle["rib_active"]],
        rib_bound_mrnas=[mono_a["gene_1based"]],
        rib_mrna_positions=[10],  # 208 aa remaining; cannot terminate in 1s at 16 aa/s
        rib_tmrna_positions=[0],
        mrna_modified={mono_a["mrna_wid"]: 1},
        aminoacylated_trnas=dict.fromkeys(source_bundle["trna_wids"], 50),
        substrates_grant={"GTP": 200.0, "H2O": 200.0},
    )
    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])
    _assert_public_lifecycle_stores_present(after)
    assert int(after["ribosome"]["mRNAPositions"][0]) == 10 + source_bundle["elongation_rate"]
    assert after["substrates"]["GTP"] - before["substrates"]["GTP"] == -float(
        2 * source_bundle["elongation_rate"]
    )
    assert _nascent_protein_delta(before, after, source_bundle["monomer_wids"]) == {}


def test_composite_enforces_trna_aminoacylation_strictly_before_translation_without_double_aa_charging(
    chassis_v6: Any,
) -> None:
    """Simulation/evolveState.m:48-55 ordering + no AA double-allocation on Translation."""
    proc = chassis_v6.processes.get("karr_translation") or chassis_v6.steps.get("karr_translation")
    assert proc is not None

    # 1. Translation must only request/allocate GTP and H2O (never the 20 free AAs).
    assert set(proc.allocation_substrate_wids) == {"GTP", "H2O"}, (
        f"Translation must allocate only GTP and H2O (tRNAAminoacylation owns AA charging); "
        f"got {proc.allocation_substrate_wids}"
    )
    alloc_step = chassis_v6.steps["karr_allocation_step"]
    consumer_map = {
        str(name): set(wids) for name, wids in alloc_step.parameters["consumer_processes"]
    }
    assert consumer_map.get("karr_translation") == {"GTP", "H2O"}, (
        f"Allocator consumer map for karr_translation must be {{'GTP', 'H2O'}}, "
        f"got {consumer_map.get('karr_translation')}"
    )

    # 2. Explicit deterministic execution-order constraint: tRNAAminoacylation < Translation.
    # In Vivarium, independent entries in `processes` run in parallel without intra-tick ordering;
    # ordering must be encoded in `flow` (direct or transitive step dependency).
    flow: dict[str, list[tuple[str, ...]]] = chassis_v6.flow

    def _ancestors(node: str) -> set[str]:
        visited: set[str] = set()
        stack = [dep[0] for dep in flow.get(node, []) if dep]
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            stack.extend(dep[0] for dep in flow.get(cur, []) if dep)
        return visited

    tl_flow_nodes = [
        name for name in flow if "translation" in name and "request" not in name
    ]
    trna_ordered_before_tl = any(
        any("trna_aminoacylation" in anc for anc in _ancestors(node))
        for node in tl_flow_nodes
    )
    assert trna_ordered_before_tl, (
        "Simulation/evolveState.m:48-55 requires an explicit execution-order dependency "
        "guaranteeing karr_trna_aminoacylation executes strictly before karr_translation; "
        f"found no such flow ancestry (tl_flow_nodes={tl_flow_nodes})"
    )


# =============================================================================
# Group 3: Exact GTP/H2O requests, energy-limited & zero-grant anti-oracle controls
# =============================================================================


@pytest.mark.parametrize(
    "intervention",
    ["fixture_snapshot", "zero_charged_trnas", "zero_ribosomes"],
)
def test_request_calculator_matches_exact_matlab_gtp_and_h2o_formulas(
    source_bundle: dict[str, Any],
    intervention: str,
) -> None:
    """Translation.m:570-596 calcResourceRequirements_Current exact GTP/H2O formulas."""
    proc = _make_process(source_bundle)
    state = _build_public_state(source_bundle, proc, use_fixture_snapshot=True)
    if intervention == "zero_charged_trnas":
        state["rna"]["aminoacylated_counts"] = dict.fromkeys(
            source_bundle["trna_and_tmrna_wids"], 0.0
        )
    elif intervention == "zero_ribosomes":
        for wid in ("RIBOSOME_30S", "RIBOSOME_30S_IF3", "RIBOSOME_50S", "RIBOSOME_70S"):
            state["complex"]["counts"][wid] = 0.0
        state["complex"]["bound_counts"]["RIBOSOME_70S"] = 0.0

    # Derive expected demand directly from Translation.m:570-596.
    if3 = int(state["protein"]["counts"]["MG_196_MONOMER"])
    r30 = int(state["complex"]["counts"]["RIBOSOME_30S"])
    r30_if3 = int(state["complex"]["counts"]["RIBOSOME_30S_IF3"])
    r50 = int(state["complex"]["counts"]["RIBOSOME_50S"])
    free70 = int(state["complex"]["counts"]["RIBOSOME_70S"])
    bound70 = int(state["complex"]["bound_counts"]["RIBOSOME_70S"])
    n_ribosomes = free70 + bound70 + min(r30_if3 + min(r30, if3), r50)
    charged_total = int(
        sum(state["rna"]["aminoacylated_counts"][w] for w in source_bundle["trna_and_tmrna_wids"])
    )
    n_elong = min(charged_total, n_ribosomes * source_bundle["elongation_rate"])
    expected_gtp = float(n_ribosomes + 2 * n_elong + 3 * n_ribosomes)
    expected_h2o = float(n_elong)  # Exact MATLAB line-595 overwrite

    calc = RequestCalculatorTranslation({"translation_proc": proc})
    with forbid_sut_oracle_file_io():
        update = calc.next_update(source_bundle["step_size_s"], state)
    req = update["requests"][proc.name]

    assert req.get("GTP", 0.0) == expected_gtp
    assert req.get("H2O", 0.0) == expected_h2o
    for wid in (*_AA_AND_FMET_WIDS, "GDP", "PI", "H"):
        assert req.get(wid, 0.0) == 0.0, (
            f"Translation.m:570-596 requests only GTP and H2O; unexpected request {wid}={req.get(wid)}"
        )


def test_energy_limited_grant_caps_elongation_and_blocks_global_pool_rescue(
    source_bundle: dict[str, Any],
) -> None:
    """Allocated GTP=6 must cap elongation at exactly 3 residues despite abundant pool."""
    proc = _make_process(source_bundle)
    mono_a = source_bundle["mono_a"]
    start_pos = 1
    expected_steps = 3  # floor(min(6, 100) / 2)
    expected_usage = _expected_trna_usage(
        mono_a["trna_seq"][start_pos : start_pos + expected_steps],
        source_bundle["trna_wids"],
    )

    before = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=False,
        free_enzymes={
            "MG_089_DIMER": 10,
            "MG_026_MONOMER": 10,
            "MG_451_DIMER": 10,
            "MG_433_DIMER": 10,
        },
        bound_enzymes={"RIBOSOME_70S": 1},
        rib_states=[source_bundle["rib_active"]],
        rib_bound_mrnas=[mono_a["gene_1based"]],
        rib_mrna_positions=[start_pos],
        rib_tmrna_positions=[0],
        mrna_modified={mono_a["mrna_wid"]: 1},
        free_trnas=dict.fromkeys(source_bundle["trna_wids"], 10),
        aminoacylated_trnas=dict.fromkeys(source_bundle["trna_wids"], 50),
        substrates_pool={"GTP": 100_000.0, "H2O": 100_000_000.0},
        substrates_grant={"GTP": 6.0, "H2O": 100.0},
    )

    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])
    _assert_public_lifecycle_stores_present(after)

    assert int(after["ribosome"]["mRNAPositions"][0]) == start_pos + expected_steps
    assert int(after["polypeptide"]["nascentMonomerLengths"][0]) == start_pos + expected_steps
    for wid in source_bundle["trna_wids"]:
        used = float(expected_usage.get(wid, 0))
        assert (
            after["rna"]["aminoacylated_counts"][wid] - before["rna"]["aminoacylated_counts"][wid]
            == -used
        )
    assert after["substrates"]["GTP"] - before["substrates"]["GTP"] == -6.0
    assert after["substrates"]["H2O"] - before["substrates"]["H2O"] == -6.0
    assert after["substrates"]["GDP"] - before["substrates"]["GDP"] == 6.0
    assert after["substrates"]["PI"] - before["substrates"]["PI"] == 6.0
    assert after["substrates"]["H"] - before["substrates"]["H"] == 9.0
    _assert_no_aa_substrate_deltas(before, after)


def test_zero_grant_anti_oracle_control_produces_zero_translation_activity(
    source_bundle: dict[str, Any],
) -> None:
    """Zero GTP/H2O allocation must yield zero initiation, elongation, termination, or writeback."""
    proc = _make_process(source_bundle)
    before = _build_public_state(
        source_bundle,
        proc,
        use_fixture_snapshot=True,
        substrates_grant={"GTP": 0.0, "H2O": 0.0},
    )

    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])
    _assert_public_lifecycle_stores_present(after)

    assert _nascent_protein_delta(before, after, source_bundle["monomer_wids"]) == {}
    assert after["complex"]["bound_counts"]["RIBOSOME_70S"] == before["complex"]["bound_counts"]["RIBOSOME_70S"]
    np.testing.assert_array_equal(after["ribosome"]["states"], before["ribosome"]["states"])
    np.testing.assert_array_equal(after["ribosome"]["mRNAPositions"], before["ribosome"]["mRNAPositions"])
    for wid in source_bundle["trna_and_tmrna_wids"]:
        assert after["rna"]["aminoacylated_counts"][wid] == before["rna"]["aminoacylated_counts"][wid]
    for wid in source_bundle["substrate_wids"]:
        assert after["substrates"][wid] == before["substrates"][wid]


# =============================================================================
# Group 4: Full synchronized unit-fixture atomic conservation
# =============================================================================


def test_full_fixture_single_tick_atomic_conservation_across_slots_trnas_and_energy(
    source_bundle: dict[str, Any],
) -> None:
    """Full synchronized fixture tick obeys exact cross-channel source invariants."""
    proc = _make_process(source_bundle)
    before = _build_public_state(source_bundle, proc, use_fixture_snapshot=True)
    before_copy = deepcopy(before)

    _, after = _run_declared_engine_tick(proc, before, source_bundle["step_size_s"])
    _assert_public_lifecycle_stores_present(after)

    # 1. Caller state untouched.
    assert before["substrates"] == before_copy["substrates"]
    np.testing.assert_array_equal(before["ribosome"]["states"], before_copy["ribosome"]["states"])

    # 2. Bound 70S (row 802) equals live slot count; mature 70S (row 400) stays 0.
    r_states = np.asarray(after["ribosome"]["states"], dtype=np.int64)
    live_slots = int(np.sum(r_states != source_bundle["rib_not_exist"]))
    assert after["complex"]["bound_counts"]["RIBOSOME_70S"] == float(live_slots)
    assert after["complex"]["counts"]["RIBOSOME_70S"] == 0.0
    assert live_slots > 56, "Fixture tick must initiate additional ribosomes into live slots"

    # 3. Exact Ribosome <-> Polypeptide synchronization.
    np.testing.assert_array_equal(after["polypeptide"]["boundMRNAs"], after["ribosome"]["boundMRNAs"])
    np.testing.assert_array_equal(
        after["polypeptide"]["nascentMonomerLengths"], after["ribosome"]["mRNAPositions"]
    )
    np.testing.assert_array_equal(
        after["polypeptide"]["proteolysisTagLengths"], after["ribosome"]["tmRNAPositions"]
    )

    # 4. Real charged-tRNA depletion & exact free-tRNA conservation; zero AA substrate deltas.
    total_trna_used = 0
    for wid in source_bundle["trna_wids"]:
        d_aa = after["rna"]["aminoacylated_counts"][wid] - before["rna"]["aminoacylated_counts"][wid]
        d_free = after["rna"]["modified_counts"][wid] - before["rna"]["modified_counts"][wid]
        assert d_aa == np.rint(d_aa) and d_aa <= 0.0
        assert d_free == -d_aa
        total_trna_used += int(-d_aa)
    assert total_trna_used > 0, "Fixture tick must polymerize active sequences via charged tRNAs"
    _assert_no_aa_substrate_deltas(before, after)

    # 5. Exact energy/water/byproduct conservation (Translation.m:907-911).
    _assert_all_integral(after["substrates"], "substrates")
    d_gtp = after["substrates"]["GTP"] - before["substrates"]["GTP"]
    d_gdp = after["substrates"]["GDP"] - before["substrates"]["GDP"]
    d_pi = after["substrates"]["PI"] - before["substrates"]["PI"]
    d_h2o = after["substrates"]["H2O"] - before["substrates"]["H2O"]
    d_h = after["substrates"]["H"] - before["substrates"]["H"]

    assert d_gtp < 0.0
    assert d_gdp == -d_gtp
    assert d_pi == -d_gtp
    assert d_h == -d_gtp + float(total_trna_used)
    assert -d_h2o >= -d_gtp
