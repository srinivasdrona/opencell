"""Source-derived regression contract for Karr DNARepair (Cohort-4 Tranche 4).

Independent TEST AUTHOR freeze only. Every assertion is derived directly from
primary MATLAB sources and tracked fixtures:
  - data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/DNARepair.m
  - data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+state/Chromosome.m
  - data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/ChromosomeProcessAspect.m
  - data/karr_fixtures/per_process/DNARepair_flat.mat
  - data/karr_fixtures/per_process/Chromosome_flat.mat
  - data/karr_fixtures/per_process/Chromosome_positive_strand.txt
  - opencell/analysis/cell_mass.py (Cohort-1 CellMassProjection)

Reconciles open DNA-REP-DEVIATIONS items:
  1. Source-complete chemistry, products, and sequence-specific dNTP/dNMP/ATP/NAD/SAM/H2O
     stoichiometry across BER, NER, HR, direct repair (ligation), polymerization, and RM.
  2. Stochastic subfunction execution order per MATLAB `randperm` + zero global np.random
     mutation + shared ChromosomeStore RNG coherence.
  3. Allocator-mediated methylation and repair (`calcResourceRequirements_Current` +
     strict `substrates_allocated` grant bounding + zero-grant anti-oracle guards).
  4. Shared `ChromosomeStore` lesion clearing AND enzyme footprint updates (DisA 35 bp
     footprint from Chromosome_flat.mat, RecA monomerBoundSites, repair-triggered DisA
     unbinding) + Cohort-1 `CellMassProjection` conservation.
"""

from __future__ import annotations

import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat

# Ensure imports resolve from the assigned worktree, not another editable install.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

from opencell.analysis.cell_mass import AVOGADRO, CellMassProjection
from opencell.m1 import karr_metabolism as km
from opencell.m2 import transcription as tx
from opencell.m3 import translation as tl
from opencell.state.chromosome_store import (
    CHROMOSOME_FIELDS,
    CHROMOSOME_RAND_STREAM_KEY,
    ChromosomeStore,
    SparseTriplet,
)
from opencell.vivarium.karr_dna_repair import KarrDNARepairProcess

assert Path(KarrDNARepairProcess.__module__.replace(".", "/")).name == "karr_dna_repair"
assert _REPO_ROOT in Path(sys.modules[KarrDNARepairProcess.__module__].__file__).resolve().parents

_DNAREPAIR_FIXTURE = _REPO_ROOT / "data/karr_fixtures/per_process/DNARepair_flat.mat"
_CHROMOSOME_FIXTURE = _REPO_ROOT / "data/karr_fixtures/per_process/Chromosome_flat.mat"
_CHROMOSOME_SEQ_FILE = _REPO_ROOT / "data/karr_fixtures/per_process/Chromosome_positive_strand.txt"

# Real genomic 12-bp windows verified against Chromosome_positive_strand.txt,
# both clear of MunI sites and carrying 'TT' at offsets +7,+8 (lesion pos = start + 7).
_AT_WINDOW_START = 1002
_AT_LESION_POS = _AT_WINDOW_START + 7  # 1009; seq[1002:1014] == "TATTAATTTAAA"
_GC_WINDOW_START = 6428
_GC_LESION_POS = _GC_WINDOW_START + 7  # 6435; seq[6428:6440] == "GGTGGAGTTGGG"

_BASE_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
_BASE_TO_DNTP = {"A": "DATP", "C": "DCTP", "G": "DGTP", "T": "DTTP"}
_BASE_TO_DNMP = {"A": "DAMP", "C": "DCMP", "G": "DGMP", "T": "DTMP"}


def _str_arr(raw: Any) -> list[str]:
    arr = np.asarray(raw, dtype=object).ravel()
    out: list[str] = []
    for item in arr:
        while isinstance(item, np.ndarray) and item.size > 0:
            item = item.flat[0]
        out.append(str(item))
    return out


def _triplet_from_points(
    points: list[tuple[int, int, int]],
    *,
    shape: tuple[int, int],
) -> dict[str, Any]:
    if points:
        positions = np.asarray([p for p, _, _ in points], dtype=np.int64)
        strands = np.asarray([s for _, s, _ in points], dtype=np.int64)
        values = np.asarray([v for _, _, v in points], dtype=np.int64)
    else:
        positions = np.asarray([], dtype=np.int64)
        strands = np.asarray([], dtype=np.int64)
        values = np.asarray([], dtype=np.int64)
    return SparseTriplet(
        positions=positions,
        strands=strands,
        values=values,
        shape=shape,
    ).to_state()


def _triplet_map(chrom_state: dict[str, Any], field: str, shape: tuple[int, int]) -> dict[tuple[int, int], int]:
    raw = chrom_state.get(field)
    if not isinstance(raw, dict):
        return {}
    t = SparseTriplet.from_state(raw, shape=shape)
    return {
        (int(p), int(s)): int(v)
        for p, s, v in zip(t.positions.tolist(), t.strands.tolist(), t.values.tolist(), strict=True)
        if int(v) != 0
    }


def _count_bases(subseq: str) -> dict[str, int]:
    return {b: subseq.count(b) for b in ("A", "C", "G", "T")}


def _revcomp_counts(pos_subseq: str) -> dict[str, int]:
    comp = "".join(_BASE_COMPLEMENT[b] for b in pos_subseq)
    return _count_bases(comp)


@pytest.fixture(scope="module")
def source_truth() -> dict[str, Any]:
    dmat = loadmat(str(_DNAREPAIR_FIXTURE), squeeze_me=True, struct_as_record=False)
    fx = dmat["data"].fixture
    cmat = loadmat(str(_CHROMOSOME_FIXTURE), squeeze_me=True, struct_as_record=False)
    cfx = cmat["data"].fixture

    subs = _str_arr(fx.substrateWholeCellModelIDs)
    enzs = _str_arr(fx.enzymeWholeCellModelIDs)
    rxns = _str_arr(fx.reactionWholeCellModelIDs)
    S_small = np.asarray(fx.reactionSmallMoleculeStoichiometryMatrix, dtype=np.float64)
    C = np.asarray(fx.reactionCatalysisMatrix, dtype=np.float64)
    eb = np.asarray(fx.enzymeBounds, dtype=np.float64)
    sub_global = np.asarray(fx.substrateGlobalIndexs, dtype=np.int64).ravel()
    sub_mw = np.asarray(fx.substrateMolecularWeights, dtype=np.float64).ravel()

    consumed_wids = sorted({subs[i] for i in range(len(subs)) if np.any(S_small[i, :] < 0)})
    produced_wids = sorted({subs[i] for i in range(len(subs)) if np.any(S_small[i, :] > 0)})
    active_wids = sorted(set(consumed_wids) | set(produced_wids))

    seq = "".join(_CHROMOSOME_SEQ_FILE.read_text(encoding="ascii").split())
    seq_len = int(cfx.sequenceLen)
    assert len(seq) == seq_len
    assert seq[_AT_WINDOW_START : _AT_WINDOW_START + 12] == "TATTAATTTAAA"
    assert seq[_GC_WINDOW_START : _GC_WINDOW_START + 12] == "GGTGGAGTTGGG"

    muni_sites_0 = (np.asarray(fx.RM_MunI_RecognitionSites, dtype=np.int64) - 1) % seq_len
    muni_methyl_cols = np.asarray(fx.RM_MunI_MethylatedPositions, dtype=np.int64).ravel() - 1
    muni_restrict_cols = np.asarray(fx.RM_MunI_RestrictionPositions, dtype=np.int64).ravel() - 1

    disa_complex_gbl = int(cfx.complexIndexs_DisA)
    disa_footprint = int(np.asarray(cfx.complexDNAFootprints, dtype=np.int64).ravel()[disa_complex_gbl - 1])
    assert disa_complex_gbl == 54
    assert disa_footprint == 35

    reca_loc = enzs.index("MG_339_MONOMER")
    reca_gbl = int(np.asarray(fx.enzymeGlobalIndexs, dtype=np.int64).ravel()[reca_loc])
    assert reca_gbl == 351

    return {
        "fx": fx,
        "cfx": cfx,
        "subs": subs,
        "enzs": enzs,
        "rxns": rxns,
        "S_small": S_small,
        "C": C,
        "eb": eb,
        "sub_global": {subs[i]: int(sub_global[i]) for i in range(len(subs))},
        "sub_mw": {subs[i]: float(sub_mw[i]) for i in range(len(subs))},
        "consumed_wids": consumed_wids,
        "produced_wids": produced_wids,
        "active_wids": active_wids,
        "seq": seq,
        "seq_len": seq_len,
        "shape": (seq_len, ChromosomeStore.DEFAULT_N_COMPARTMENTS),
        "muni_sites_0": muni_sites_0,
        "muni_methyl_cols": muni_methyl_cols,
        "muni_restrict_cols": muni_restrict_cols,
        "disa_complex_gbl": disa_complex_gbl,
        "disa_footprint": disa_footprint,
        "reca_gbl": reca_gbl,
    }


@pytest.fixture(scope="module")
def mass_projection() -> CellMassProjection:
    return CellMassProjection.build(km.load_default(), tx.load_default(), tl.load_default())


def _build_state(
    process: KarrDNARepairProcess,
    truth: dict[str, Any],
    *,
    chrom_points: dict[str, list[tuple[int, int, int]]] | None = None,
    enzyme_overrides: dict[str, float] | None = None,
    bound_enzyme_overrides: dict[str, float] | None = None,
    global_substrates: dict[str, float] | float = 1.0e5,
    allocated_substrates: dict[str, float] | float = 1.0e5,
    polymerized_strands: tuple[int, ...] = (0, 1),
    methylate_all_muni: bool = True,
    hemiunmethylated_muni_count: int = 0,
    shared_rand_seed: int | None = None,
) -> dict[str, Any]:
    """Construct a valid shared-ChromosomeStore state for isolated DNARepair ticks."""
    shape = truth["shape"]
    seq_len = truth["seq_len"]
    points: dict[str, list[tuple[int, int, int]]] = {f: [] for f in CHROMOSOME_FIELDS}
    points["polymerizedRegions"] = [(0, s, seq_len) for s in polymerized_strands]

    if methylate_all_muni or hemiunmethylated_muni_count > 0:
        m6_gbl = truth["sub_global"]["m6AD"]
        col_a, col_b = int(truth["muni_methyl_cols"][0]), int(truth["muni_methyl_cols"][1])
        muni_sites = truth["muni_sites_0"]
        muni_pts: list[tuple[int, int, int]] = []
        for s_even in (0, 2):
            if s_even in polymerized_strands and (s_even + 1) in polymerized_strands:
                for site_idx, row in enumerate(muni_sites):
                    muni_pts.append((int(row[col_a]), s_even, m6_gbl))
                    # Leave first hemiunmethylated_muni_count sites on chrom 1 (strands 0/1)
                    # unmethylated on strand 1 so they are strictly hemiunmethylated (no unmethylated sites).
                    if not (s_even == 0 and site_idx < hemiunmethylated_muni_count):
                        muni_pts.append((int(row[col_b]), s_even + 1, m6_gbl))
        points["damagedBases"].extend(muni_pts)

    if chrom_points:
        for field, entries in chrom_points.items():
            points[field].extend(entries)

    chrom_state: dict[str, Any] = {
        field: _triplet_from_points(points[field], shape=shape) for field in CHROMOSOME_FIELDS
    }
    chrom_state.update(
        {
            "damage_events_cumulative": [],
            "repair_events_cumulative": [],
            "repair_count": 0.0,
            "repair_count_by_pathway": {p: 0.0 for p in ("ber", "ner", "hr", "nhej_like")},
        }
    )
    if shared_rand_seed is not None:
        chrom_state[CHROMOSOME_RAND_STREAM_KEY] = np.array(
            [int(shared_rand_seed), int(shared_rand_seed)], dtype=np.int64
        )

    enz_counts = {wid: float(process.enzyme_defaults.get(wid, 0.0)) for wid in process.enzyme_wids}
    if enzyme_overrides:
        for wid, val in enzyme_overrides.items():
            enz_counts[wid] = float(val)

    bound_counts = {wid: 0.0 for wid in process.enzyme_wids}
    if bound_enzyme_overrides:
        for wid, val in bound_enzyme_overrides.items():
            bound_counts[wid] = float(val)

    protein_counts = {wid: enz_counts[wid] for wid in process.protein_enzyme_wids}
    complex_counts = {wid: enz_counts[wid] for wid in process.complex_enzyme_wids}

    all_wids = sorted(set(truth["active_wids"]) | set(process.tracked_substrates))
    if isinstance(global_substrates, (int, float)):
        sub_state = {wid: float(global_substrates) for wid in all_wids}
    else:
        sub_state = {wid: float(global_substrates.get(wid, 0.0)) for wid in all_wids}

    alloc_wids = sorted(set(truth["consumed_wids"]) | set(process.tracked_substrates))
    if isinstance(allocated_substrates, (int, float)):
        alloc_state = {wid: float(allocated_substrates) for wid in alloc_wids}
    else:
        alloc_state = {wid: float(allocated_substrates.get(wid, 0.0)) for wid in alloc_wids}

    return {
        "chromosome": chrom_state,
        "protein": {"counts": protein_counts},
        "complex": {"counts": complex_counts},
        "enzymes": dict(enz_counts),
        "boundEnzymes": dict(bound_counts),
        "substrates": sub_state,
        "requests": {process.name: {wid: 0.0 for wid in alloc_wids}},
        "substrates_allocated": {process.name: alloc_state},
    }


def _apply_full_update(state: dict[str, Any], update: dict[str, Any]) -> dict[str, Any]:
    out = deepcopy(state)
    chrom_upd = update.get("chromosome", {})
    if isinstance(chrom_upd, dict):
        for k, v in chrom_upd.items():
            if k in CHROMOSOME_FIELDS and isinstance(v, dict):
                out["chromosome"][k] = deepcopy(v)
            elif k == CHROMOSOME_RAND_STREAM_KEY:
                out["chromosome"][k] = np.asarray(v, dtype=np.int64).copy()
    for wid, delta in (update.get("substrates") or {}).items():
        out["substrates"][wid] = float(out["substrates"].get(wid, 0.0)) + float(delta)
    for wid, delta in (update.get("enzymes") or {}).items():
        out["enzymes"][wid] = float(out["enzymes"].get(wid, 0.0)) + float(delta)
    for wid, delta in (update.get("boundEnzymes") or {}).items():
        out["boundEnzymes"][wid] = float(out["boundEnzymes"].get(wid, 0.0)) + float(delta)
    return out


# ---------------------------------------------------------------------------
# 1. Source-complete chemistry, products, and sequence-specific costs
# ---------------------------------------------------------------------------


def test_source_complete_substrate_and_allocation_ports(source_truth: dict[str, Any]) -> None:
    """DNARepair.m:510-665, 829-891 + DNARepair_flat.mat: 8 consumed, 26 active species."""
    process = KarrDNARepairProcess({"rng_seed": 0})
    schema = process.ports_schema()

    expected_consumed = set(source_truth["consumed_wids"])
    expected_active = set(source_truth["active_wids"])
    assert expected_consumed == {"AMET", "ATP", "DATP", "DCTP", "DGTP", "DTTP", "H2O", "NAD"}
    assert len(expected_active) == 26

    declared_substrates = set(schema["substrates"].keys())
    declared_requests = set(schema["requests"][process.name].keys())
    declared_allocated = set(schema["substrates_allocated"][process.name].keys())

    missing_sub = sorted(expected_active - declared_substrates)
    missing_req = sorted(expected_consumed - declared_requests)
    missing_alloc = sorted(expected_consumed - declared_allocated)

    assert not missing_sub, f"ports_schema['substrates'] missing source-active species: {missing_sub}"
    assert not missing_req, f"ports_schema['requests'] missing source-consumed species: {missing_req}"
    assert not missing_alloc, (
        f"ports_schema['substrates_allocated'] missing source-consumed species: {missing_alloc}"
    )


def test_direct_repair_ligation_uses_nad_and_emits_amp_nmn_h(source_truth: dict[str, Any]) -> None:
    """DNARepair.m:1456-1484: DNA_ligation_repair consumes 1 NAD -> 1 AMP + 1 NMN + 1 H (0 ATP/dNTP)."""
    process = KarrDNARepairProcess({"rng_seed": 1})
    enz_zero = {wid: 0.0 for wid in process.enzyme_wids}
    enz_zero["MG_254_MONOMER"] = 200.0  # ub=0.04 -> expected=8.0 >= 1 guarantees ligation

    state = _build_state(
        process,
        source_truth,
        chrom_points={"strandBreaks": [(_AT_LESION_POS, 0, 1)]},
        enzyme_overrides=enz_zero,
    )
    update = process.next_update(1.0, state)
    after = _apply_full_update(state, update)

    sb_after = _triplet_map(after["chromosome"], "strandBreaks", source_truth["shape"])
    assert (_AT_LESION_POS, 0) not in sb_after, "Isolated SSB was not sealed by evolveState_Ligate"

    sub_delta = update.get("substrates", {})
    assert float(sub_delta.get("NAD", 0.0)) == pytest.approx(-1.0, abs=0.0)
    assert float(sub_delta.get("AMP", 0.0)) == pytest.approx(1.0, abs=0.0)
    assert float(sub_delta.get("NMN", 0.0)) == pytest.approx(1.0, abs=0.0)
    assert float(sub_delta.get("H", 0.0)) == pytest.approx(1.0, abs=0.0)
    for wid in ("ATP", "DATP", "DCTP", "DGTP", "DTTP"):
        assert float(sub_delta.get(wid, 0.0)) == pytest.approx(0.0, abs=0.0), (
            f"Ligation must not consume/emit {wid}"
        )


def test_ber_base_excision_and_sugar_excision_chemistry_and_intermediates(
    source_truth: dict[str, Any],
) -> None:
    """DNARepair.m:925-1085: Ung base excision (H2O->URA + abasicSite) & Nfo/dnaN sugar excision (2 H2O->DR5P+2 H + gapSite)."""
    # Sub-case A: isolated Ung_URA base excision (DUMP -> abasicSite + URA, -H2O)
    proc_a = KarrDNARepairProcess({"rng_seed": 2})
    enz_a = {wid: 0.0 for wid in proc_a.enzyme_wids}
    enz_a["MG_097_MONOMER"] = 12.0  # Ung, ub=42 -> expected=504 >= 1
    dump_gbl = source_truth["sub_global"]["DUMP"]

    state_a = _build_state(
        proc_a,
        source_truth,
        chrom_points={"damagedBases": [(_AT_LESION_POS, 0, dump_gbl)]},
        enzyme_overrides=enz_a,
    )
    upd_a = proc_a.next_update(1.0, state_a)
    after_a = _apply_full_update(state_a, upd_a)

    db_after_a = _triplet_map(after_a["chromosome"], "damagedBases", source_truth["shape"])
    ab_after_a = _triplet_map(after_a["chromosome"], "abasicSites", source_truth["shape"])
    assert (_AT_LESION_POS, 0) not in db_after_a, "BER Ung must excise DUMP from damagedBases"
    assert ab_after_a.get((_AT_LESION_POS, 0), 0) == 1, "BER Ung must create abasicSites intermediate"

    sd_a = upd_a.get("substrates", {})
    assert float(sd_a.get("H2O", 0.0)) == pytest.approx(-1.0, abs=0.0)
    assert float(sd_a.get("URA", 0.0)) == pytest.approx(1.0, abs=0.0)
    for wid in ("ATP", "DATP", "DCTP", "DGTP", "DTTP"):
        assert float(sd_a.get(wid, 0.0)) == pytest.approx(0.0, abs=0.0)

    # Sub-case B: isolated AP_endonuclease (Nfo) -> dRiboseP_lyase (dnaN) with zero dNTPs
    proc_b = KarrDNARepairProcess({"rng_seed": 3})
    enz_b = {wid: 0.0 for wid in proc_b.enzyme_wids}
    enz_b["MG_235_MONOMER"] = 210.0  # Nfo, AP_endonuclease ub=3.08
    enz_b["MG_001_MONOMER"] = 200.0  # dnaN, dRiboseP_lyase ub=0.075 -> expected=15 >= 1
    alloc_b = {wid: 1.0e4 for wid in source_truth["consumed_wids"]}
    for dntp in ("DATP", "DCTP", "DGTP", "DTTP"):
        alloc_b[dntp] = 0.0  # block polymerization to isolate BER sugar excision

    state_b = _build_state(
        proc_b,
        source_truth,
        chrom_points={"abasicSites": [(_AT_LESION_POS, 0, 1)]},
        enzyme_overrides=enz_b,
        allocated_substrates=alloc_b,
    )
    upd_b = proc_b.next_update(1.0, state_b)
    after_b = _apply_full_update(state_b, upd_b)

    gaps_b = _triplet_map(after_b["chromosome"], "gapSites", source_truth["shape"])
    breaks_b = _triplet_map(after_b["chromosome"], "strandBreaks", source_truth["shape"])
    assert gaps_b.get((_AT_LESION_POS, 0), 0) == 1, "BER sugar excision must set gapSites"
    assert (_AT_LESION_POS - 1, 0) in breaks_b and (_AT_LESION_POS, 0) in breaks_b, (
        "BER AP_endonuclease + dRiboseP_lyase must create 5' and 3' flanking strandBreaks"
    )
    sd_b = upd_b.get("substrates", {})
    assert float(sd_b.get("H2O", 0.0)) == pytest.approx(-2.0, abs=0.0)
    assert float(sd_b.get("DR5P", 0.0)) == pytest.approx(1.0, abs=0.0)
    assert float(sd_b.get("H", 0.0)) == pytest.approx(2.0, abs=0.0)
    for wid in ("ATP", "DATP", "DCTP", "DGTP", "DTTP"):
        assert float(sd_b.get(wid, 0.0)) == pytest.approx(0.0, abs=0.0)


def test_ner_incision_excision_cleavage_and_sequence_specific_dnmps(
    source_truth: dict[str, Any],
) -> None:
    """DNARepair.m:1098-1219: NER consumes 13 ATP + 26 H2O -> 13 ADP + 13 PI + 26 H + sequence-specific dNMPs + crosslink product."""
    cpd_wid = "cyclobutane_dTMPdTMP"
    cpd_gbl = source_truth["sub_global"][cpd_wid]
    seq = source_truth["seq"]

    dnmps_by_window: dict[str, dict[str, float]] = {}
    for label, win_start, lesion_pos in (
        ("at_rich", _AT_WINDOW_START, _AT_LESION_POS),
        ("gc_rich", _GC_WINDOW_START, _GC_LESION_POS),
    ):
        proc = KarrDNARepairProcess({"rng_seed": 4})
        enz = {wid: 0.0 for wid in proc.enzyme_wids}
        enz["MG_073_206_421_TETRAMER"] = 500.0  # UvrABC, ub=0.008333 -> expected=4.17 >= 1
        enz["MG_244_DIMER"] = 10.0              # PcrA, ub=193
        enz["MG_190_MONOMER"] = 500.0           # MgpA, ub=0.074 -> expected=37 >= 12

        state = _build_state(
            proc,
            source_truth,
            chrom_points={"intrastrandCrossLinks": [(lesion_pos, 0, cpd_gbl)]},
            enzyme_overrides=enz,
        )
        upd = proc.next_update(1.0, state)
        after = _apply_full_update(state, upd)

        xlinks = _triplet_map(after["chromosome"], "intrastrandCrossLinks", source_truth["shape"])
        gaps = _triplet_map(after["chromosome"], "gapSites", source_truth["shape"])
        abasics = _triplet_map(after["chromosome"], "abasicSites", source_truth["shape"])
        breaks = _triplet_map(after["chromosome"], "strandBreaks", source_truth["shape"])

        assert (lesion_pos, 0) not in xlinks, f"NER ({label}) must clear intrastrandCrossLinks"
        expected_excised = {(p, 0) for p in range(win_start, win_start + 12)}
        assert expected_excised.issubset(gaps.keys()), f"NER ({label}) must set 12 excised gapSites"
        assert expected_excised.issubset(abasics.keys()), f"NER ({label}) must set 12 excised abasicSites"
        assert (win_start - 1, 0) in breaks and (win_start + 11, 0) in breaks, (
            f"NER ({label}) must incise 5' and 3' flanking bonds"
        )

        sd = upd.get("substrates", {})
        assert float(sd.get("ATP", 0.0)) == pytest.approx(-13.0, abs=0.0)
        assert float(sd.get("ADP", 0.0)) == pytest.approx(13.0, abs=0.0)
        assert float(sd.get("PI", 0.0)) == pytest.approx(13.0, abs=0.0)
        assert float(sd.get("H2O", 0.0)) == pytest.approx(-26.0, abs=0.0)
        assert float(sd.get("H", 0.0)) == pytest.approx(26.0, abs=0.0)
        assert float(sd.get(cpd_wid, 0.0)) == pytest.approx(1.0, abs=0.0)

        # Exact undamaged dNMP counts = 12-bp excised window minus 2-bp TT crosslink
        win_counts = _count_bases(seq[win_start : win_start + 12])
        xl_counts = _count_bases(seq[lesion_pos : lesion_pos + 2])
        dnmps_by_window[label] = {}
        for base, dnmp_wid in _BASE_TO_DNMP.items():
            expected_dnmp = float(win_counts[base] - xl_counts[base])
            actual_dnmp = float(sd.get(dnmp_wid, 0.0))
            assert actual_dnmp == pytest.approx(expected_dnmp, abs=0.0), (
                f"NER ({label}) sequence-specific {dnmp_wid} mismatch: got {actual_dnmp}, expected {expected_dnmp}"
            )
            dnmps_by_window[label][dnmp_wid] = actual_dnmp

    assert dnmps_by_window["at_rich"]["DGMP"] == 0.0
    assert dnmps_by_window["gc_rich"]["DGMP"] >= 8.0


def test_polymerization_consumes_sequence_specific_dntps_and_emits_ppi(
    source_truth: dict[str, Any],
) -> None:
    """DNARepair.m:1371-1454: evolveState_Polymerize consumes sequence-exact dNTPs, emits PPI, shifts break 5'->3'."""
    seq = source_truth["seq"]
    for label, win_start in (("at_rich", _AT_WINDOW_START), ("gc_rich", _GC_WINDOW_START)):
        proc = KarrDNARepairProcess({"rng_seed": 5})
        enz = {wid: 0.0 for wid in proc.enzyme_wids}
        enz["MG_001_MONOMER"] = 100.0  # ub=0.45 -> expected=45 >= 12 nt

        gap_pts = [(p, 0, 1) for p in range(win_start, win_start + 12)]
        state = _build_state(
            proc,
            source_truth,
            chrom_points={
                "gapSites": gap_pts,
                "abasicSites": list(gap_pts),
                "strandBreaks": [(win_start - 1, 0, 1)],
            },
            enzyme_overrides=enz,
        )
        upd = proc.next_update(1.0, state)
        after = _apply_full_update(state, upd)

        assert not _triplet_map(after["chromosome"], "gapSites", source_truth["shape"])
        assert not _triplet_map(after["chromosome"], "abasicSites", source_truth["shape"])
        breaks = _triplet_map(after["chromosome"], "strandBreaks", source_truth["shape"])
        assert (win_start - 1, 0) not in breaks, f"Polymerize ({label}) must clear 5' break"
        assert breaks.get((win_start + 11, 0), 0) == 1, f"Polymerize ({label}) must leave 3' nick for ligase"

        sd = upd.get("substrates", {})
        expected_counts = _count_bases(seq[win_start : win_start + 12])
        for base, dntp_wid in _BASE_TO_DNTP.items():
            assert float(sd.get(dntp_wid, 0.0)) == pytest.approx(-float(expected_counts[base]), abs=0.0), (
                f"Polymerize ({label}) {dntp_wid} must match genome sequence {seq[win_start:win_start+12]}"
            )
        assert float(sd.get("PPI", 0.0)) == pytest.approx(12.0, abs=0.0)
        assert float(sd.get("ATP", 0.0)) == pytest.approx(0.0, abs=0.0)


def test_hr_dsb_resection_strand_exchange_sequence_dnmps_and_reca_binding(
    source_truth: dict[str, Any],
) -> None:
    """DNARepair.m:1221-1305: HR resection+strandExchange consumes 2 ATP+18 H2O, emits 2 ADP+2 PI+18 H+16 sequence dNMPs, sets HJs, binds 6 RecA."""
    proc = KarrDNARepairProcess({"rng_seed": 6})
    enz = {wid: 0.0 for wid in proc.enzyme_wids}
    enz["MG_262_MONOMER"] = 200.0  # PolA-like 5'-3' exo, ub=0.11
    enz["MG_339_MONOMER"] = 100.0  # RecA, ub=0.06

    dsb_pos = _AT_LESION_POS
    state = _build_state(
        proc,
        source_truth,
        chrom_points={"strandBreaks": [(dsb_pos, 0, 1), (dsb_pos, 1, 1)]},
        enzyme_overrides=enz,
    )
    upd = proc.next_update(1.0, state)
    after = _apply_full_update(state, upd)

    hjs = _triplet_map(after["chromosome"], "hollidayJunctions", source_truth["shape"])
    gaps = _triplet_map(after["chromosome"], "gapSites", source_truth["shape"])
    mon_bound = _triplet_map(after["chromosome"], "monomerBoundSites", source_truth["shape"])

    assert hjs.get((dsb_pos + 8, 0), 0) == 1 and hjs.get((dsb_pos - 8, 1), 0) == 1, (
        "HR resection must place Holliday junctions at pos+8 (strand 0) and pos-8 (strand 1)"
    )
    assert len(gaps) == 16, f"HR resection must create 16 resected gapSites, got {len(gaps)}"

    reca_bound_entries = [v for v in mon_bound.values() if v == source_truth["reca_gbl"]]
    assert len(reca_bound_entries) == 6, (
        f"HR strand exchange must bind 2*ceil(8/3)=6 RecA (gbl={source_truth['reca_gbl']}) to monomerBoundSites, got {len(reca_bound_entries)}"
    )
    assert float(upd.get("enzymes", {}).get("MG_339_MONOMER", 0.0)) == pytest.approx(-6.0, abs=0.0)
    assert float(upd.get("boundEnzymes", {}).get("MG_339_MONOMER", 0.0)) == pytest.approx(6.0, abs=0.0)

    sd = upd.get("substrates", {})
    assert float(sd.get("ATP", 0.0)) == pytest.approx(-2.0, abs=0.0)
    assert float(sd.get("ADP", 0.0)) == pytest.approx(2.0, abs=0.0)
    assert float(sd.get("PI", 0.0)) == pytest.approx(2.0, abs=0.0)
    assert float(sd.get("H2O", 0.0)) == pytest.approx(-18.0, abs=0.0)
    assert float(sd.get("H", 0.0)) == pytest.approx(18.0, abs=0.0)

    seq = source_truth["seq"]
    c_pos = _count_bases(seq[dsb_pos + 1 : dsb_pos + 9])
    c_neg = _revcomp_counts(seq[dsb_pos - 7 : dsb_pos + 1])
    for base, dnmp_wid in _BASE_TO_DNMP.items():
        expected = float(c_pos[base] + c_neg[base])
        assert float(sd.get(dnmp_wid, 0.0)) == pytest.approx(expected, abs=0.0), (
            f"HR resection {dnmp_wid} mismatch: expected {expected}"
        )


# ---------------------------------------------------------------------------
# 2. Randomized subfunction execution order & RNG discipline
# ---------------------------------------------------------------------------


def test_subfunction_order_is_stochastically_permuted_across_seeds(
    source_truth: dict[str, Any],
) -> None:
    """GUARD FIXED_SUBFUNCTION_ORDER (DNARepair.m:895-920): Polymerize vs Ligate order must permute across seeds."""
    same_tick_ligated = 0
    unligated_remaining = 0
    n_seeds = 24

    for seed in range(n_seeds):
        proc = KarrDNARepairProcess({"rng_seed": seed})
        enz = {wid: 0.0 for wid in proc.enzyme_wids}
        enz["MG_001_MONOMER"] = 100.0  # Polymerize guaranteed to fill 1-nt gap
        enz["MG_254_MONOMER"] = 200.0  # Ligate guaranteed if break is ready when Ligate runs

        state = _build_state(
            proc,
            source_truth,
            chrom_points={
                "gapSites": [(_AT_WINDOW_START, 0, 1)],
                "abasicSites": [(_AT_WINDOW_START, 0, 1)],
                "strandBreaks": [(_AT_WINDOW_START - 1, 0, 1)],
            },
            enzyme_overrides=enz,
        )
        upd = proc.next_update(1.0, state)
        after = _apply_full_update(state, upd)

        sd = upd.get("substrates", {})
        assert float(sd.get("PPI", 0.0)) == pytest.approx(1.0, abs=0.0), (
            f"seed={seed}: 1-nt polymerization must emit PPI=+1"
        )
        assert not _triplet_map(after["chromosome"], "gapSites", source_truth["shape"])

        breaks_after = _triplet_map(after["chromosome"], "strandBreaks", source_truth["shape"])
        nad_delta = float(sd.get("NAD", 0.0))
        if nad_delta == -1.0 and len(breaks_after) == 0:
            same_tick_ligated += 1
        elif nad_delta == 0.0 and breaks_after == {(_AT_WINDOW_START, 0): 1}:
            unligated_remaining += 1
        else:
            pytest.fail(
                f"seed={seed}: unexpected Polymerize/Ligate outcome: NAD={nad_delta}, breaks={breaks_after}"
            )

    assert same_tick_ligated >= 1 and unligated_remaining >= 1, (
        "Subfunction execution order appears hardcoded/deterministic across 24 seeds "
        f"(same_tick_ligated={same_tick_ligated}, unligated_remaining={unligated_remaining}); "
        "DNARepair.m:915 requires randperm over subfunctions."
    )


def test_no_global_numpy_rng_mutation_and_shared_chromosome_rng_coherence(
    source_truth: dict[str, Any],
) -> None:
    """Explicit RNG discipline: zero global np.random mutation + shared ChromosomeStore RNG propagation."""
    col_b = int(source_truth["muni_methyl_cols"][1])
    m6_gbl = source_truth["sub_global"]["m6AD"]
    muni_sites = source_truth["muni_sites_0"]

    # Create 10 hemiunmethylated MunI sites (remaining 370 fully methylated, 0 unmethylated)
    enz = {"MG_184_DIMER": 5000.0}  # enzyme_cap >= 5
    alloc = {wid: 1.0e4 for wid in source_truth["consumed_wids"]}
    alloc["AMET"] = 2.0  # force stochastic selection of 2 of 10 sites

    np_state_before = np.random.get_state()
    p1 = KarrDNARepairProcess({"rng_seed": 42})
    p2 = KarrDNARepairProcess({"rng_seed": 42})
    s1 = _build_state(
        p1,
        source_truth,
        enzyme_overrides=enz,
        allocated_substrates=alloc,
        methylate_all_muni=True,
        hemiunmethylated_muni_count=10,
        shared_rand_seed=17,
    )
    s2 = deepcopy(s1)

    u1 = p1.next_update(1.0, s1)
    u2 = p2.next_update(1.0, s2)
    np_state_after = np.random.get_state()

    assert np_state_before[0] == np_state_after[0]
    assert np.array_equal(np_state_before[1], np_state_after[1])
    assert np_state_before[2:] == np_state_after[2:]

    # Exact seed determinism across identical inputs
    assert u1.get("substrates", {}) == u2.get("substrates", {})
    db1 = _triplet_map(u1.get("chromosome", {}), "damagedBases", source_truth["shape"])
    db2 = _triplet_map(u2.get("chromosome", {}), "damagedBases", source_truth["shape"])
    assert db1 == db2

    # Shared ChromosomeStore RNG state must be declared/propagated and advanced
    assert CHROMOSOME_RAND_STREAM_KEY in u1.get("chromosome", {}), (
        f"DNARepair must propagate shared chromosome RNG leaf {CHROMOSOME_RAND_STREAM_KEY}"
    )
    next_rand = u1["chromosome"][CHROMOSOME_RAND_STREAM_KEY]
    assert isinstance(next_rand, np.ndarray) and next_rand.dtype == np.int64 and next_rand.shape == (2,)
    assert not np.array_equal(next_rand, s1["chromosome"][CHROMOSOME_RAND_STREAM_KEY]), (
        "Shared chromosome RNG leaf was not advanced during stochastic chromosome site binding"
    )
    # Sanity: ensure 2 of the 10 hemiunmethylated strand-1 targets were methylated
    target_coords = {(int(muni_sites[i, col_b]), 1) for i in range(10)}
    newly_methylated = [c for c in target_coords if db1.get(c, 0) == m6_gbl]
    assert len(newly_methylated) == 2


# ---------------------------------------------------------------------------
# 3. Allocator-mediated methylation & repair + zero-grant anti-oracle controls
# ---------------------------------------------------------------------------


def test_allocator_mediated_rm_methylation_and_zero_grant_guard(
    source_truth: dict[str, Any],
) -> None:
    """GUARD UNALLOCATED_METHYLATION (DNARepair.m:885-891, 1500-1531): RM methylation MUST respect AMET grant."""
    enz = {"MG_184_DIMER": 5000.0}

    # Sub-case A: global AMET = 1e6, allocated AMET = 0.0 -> MUST request AMET > 0 and methylate ZERO
    proc_zero = KarrDNARepairProcess({"rng_seed": 7})
    alloc_zero = {wid: 1.0e4 for wid in source_truth["consumed_wids"]}
    alloc_zero["AMET"] = 0.0
    state_zero = _build_state(
        proc_zero,
        source_truth,
        enzyme_overrides=enz,
        global_substrates=1.0e6,
        allocated_substrates=alloc_zero,
        methylate_all_muni=True,
        hemiunmethylated_muni_count=10,
    )
    upd_zero = proc_zero.next_update(1.0, state_zero)
    after_zero = _apply_full_update(state_zero, upd_zero)

    req_zero = upd_zero.get("requests", {}).get(proc_zero.name, {})
    assert float(req_zero.get("AMET", 0.0)) == pytest.approx(10.0, abs=0.0), (
        "DNARepair must emit AMET allocation request equal to min(ceil(C*E*dt), n_hemi)=10"
    )
    sd_zero = upd_zero.get("substrates", {})
    assert float(sd_zero.get("AMET", 0.0)) == pytest.approx(0.0, abs=0.0), (
        "UNALLOCATED_METHYLATION: consumed AMET despite zero substrates_allocated['AMET']"
    )
    assert float(sd_zero.get("AHCYS", 0.0)) == pytest.approx(0.0, abs=0.0)
    assert float(sd_zero.get("H", 0.0)) == pytest.approx(0.0, abs=0.0)
    db_before = _triplet_map(state_zero["chromosome"], "damagedBases", source_truth["shape"])
    db_after_zero = _triplet_map(after_zero["chromosome"], "damagedBases", source_truth["shape"])
    assert db_after_zero == db_before, "Zero AMET grant must produce zero new m6AD marks"

    # Sub-case B: allocated AMET = 2.0 -> methylates exactly 2 sites (strict grant bound)
    proc_two = KarrDNARepairProcess({"rng_seed": 7})
    alloc_two = dict(alloc_zero)
    alloc_two["AMET"] = 2.0
    state_two = _build_state(
        proc_two,
        source_truth,
        enzyme_overrides=enz,
        global_substrates=1.0e6,
        allocated_substrates=alloc_two,
        methylate_all_muni=True,
        hemiunmethylated_muni_count=10,
    )
    upd_two = proc_two.next_update(1.0, state_two)
    after_two = _apply_full_update(state_two, upd_two)
    sd_two = upd_two.get("substrates", {})
    assert float(sd_two.get("AMET", 0.0)) == pytest.approx(-2.0, abs=0.0)
    assert float(sd_two.get("AHCYS", 0.0)) == pytest.approx(2.0, abs=0.0)
    assert float(sd_two.get("H", 0.0)) == pytest.approx(2.0, abs=0.0)
    db_after_two = _triplet_map(after_two["chromosome"], "damagedBases", source_truth["shape"])
    assert len(db_after_two) == len(db_before) + 2


def test_rm_restriction_cleaves_unmethylated_muni_with_h2o_allocation(
    source_truth: dict[str, Any],
) -> None:
    """DNARepair.m:1533-1564: MunI restriction consumes 2 H2O -> 2 H per cleavage and MUST respect substrates_allocated['H2O']."""
    m6_gbl = source_truth["sub_global"]["m6AD"]
    col_a, col_b = int(source_truth["muni_methyl_cols"][0]), int(source_truth["muni_methyl_cols"][1])
    muni_sites = source_truth["muni_sites_0"]

    # Methylate all MunI sites EXCEPT site 0 (so site 0 is unmethylated & restrictable on strands 0 & 1)
    methylated_except_0: list[tuple[int, int, int]] = []
    for idx in range(1, muni_sites.shape[0]):
        methylated_except_0.append((int(muni_sites[idx, col_a]), 0, m6_gbl))
        methylated_except_0.append((int(muni_sites[idx, col_b]), 1, m6_gbl))

    enz = {wid: 0.0 for wid in KarrDNARepairProcess({"rng_seed": 8}).enzyme_wids}
    enz["MG_184_DIMER"] = 29.0

    # Zero H2O grant despite global H2O = 1e6 -> ZERO cleavage
    proc_zero = KarrDNARepairProcess({"rng_seed": 8})
    alloc_zero = {wid: 1.0e4 for wid in source_truth["consumed_wids"]}
    alloc_zero["H2O"] = 0.0
    state_zero = _build_state(
        proc_zero,
        source_truth,
        chrom_points={"damagedBases": methylated_except_0},
        enzyme_overrides=enz,
        global_substrates=1.0e6,
        allocated_substrates=alloc_zero,
        methylate_all_muni=False,
    )
    upd_zero = proc_zero.next_update(1.0, state_zero)
    after_zero = _apply_full_update(state_zero, upd_zero)
    sb_zero = _triplet_map(after_zero["chromosome"], "strandBreaks", source_truth["shape"])
    assert not sb_zero, "Zero H2O grant must prevent unallocated MunI restriction cleavage"
    assert float(upd_zero.get("substrates", {}).get("H2O", 0.0)) == pytest.approx(0.0, abs=0.0)
    assert float(upd_zero.get("substrates", {}).get("H", 0.0)) == pytest.approx(0.0, abs=0.0)

    # Bounded H2O grant = 2.0 -> cleaves exactly 1 restrictable strand (2 H2O -> 2 H)
    proc_two = KarrDNARepairProcess({"rng_seed": 8})
    alloc_two = dict(alloc_zero)
    alloc_two["H2O"] = 2.0
    state_two = _build_state(
        proc_two,
        source_truth,
        chrom_points={"damagedBases": methylated_except_0},
        enzyme_overrides=enz,
        global_substrates=1.0e6,
        allocated_substrates=alloc_two,
        methylate_all_muni=False,
    )
    upd_two = proc_two.next_update(1.0, state_two)
    after_two = _apply_full_update(state_two, upd_two)
    sb_two = _triplet_map(after_two["chromosome"], "strandBreaks", source_truth["shape"])
    assert len(sb_two) == 1, f"H2O grant=2.0 should allow exactly 1 restriction cleavage, got {len(sb_two)}"
    assert float(upd_two.get("substrates", {}).get("H2O", 0.0)) == pytest.approx(-2.0, abs=0.0)
    assert float(upd_two.get("substrates", {}).get("H", 0.0)) == pytest.approx(2.0, abs=0.0)


def test_calc_resource_requirements_matches_matlab_and_strict_zero_grant_all_substrates(
    source_truth: dict[str, Any],
) -> None:
    """DNARepair.m:829-891: exact max(0,-S)*min(ceil(C*E*dt), rates) request + zero-grant anti-oracle across all 8 consumed substrates."""
    proc = KarrDNARepairProcess({"rng_seed": 9})
    dump_gbl = source_truth["sub_global"]["DUMP"]
    cpd_gbl = source_truth["sub_global"]["cyclobutane_dTMPdTMP"]

    # Construct exact known lesion counts:
    # - 4 hemiunmethylated MunI sites (remaining 376 fully methylated, 0 unmethylated)
    # - 2 non-m6AD damagedBases (DUMP)
    # - 2 abasicSites (1 also in gapSites -> nnz(gap & abasic) == 1)
    # - 1 intrastrandCrossLink
    # - 3 single-strand breaks (no DSBs, no HJs)
    chrom_pts = {
        "damagedBases": [(1005, 0, dump_gbl), (1055, 0, dump_gbl)],
        "abasicSites": [(1105, 0, 1), (1155, 0, 1)],
        "gapSites": [(1105, 0, 1)],
        "intrastrandCrossLinks": [(1205, 0, cpd_gbl)],
        "strandBreaks": [(1305, 0, 1), (1355, 0, 1), (1405, 0, 1)],
    }

    state = _build_state(
        proc,
        source_truth,
        chrom_points=chrom_pts,
        global_substrates=1.0e6,
        allocated_substrates=0.0,  # strict zero grant across ALL consumed substrates
        methylate_all_muni=True,
        hemiunmethylated_muni_count=4,
    )
    upd = proc.next_update(1.0, state)

    # Compute exact MATLAB calcResourceRequirements_Current (DNARepair.m:853-891)
    fx = source_truth["fx"]
    S_small = source_truth["S_small"]
    C = source_truth["C"]
    subs = source_truth["subs"]
    E = np.asarray([proc.enzyme_defaults[w] for w in proc.enzyme_wids], dtype=np.float64)

    rates = np.zeros(S_small.shape[1], dtype=np.float64)
    n_damaged_bases = 2.0
    n_abasic = 2.0
    n_xlinks = 1.0
    n_sb = 3.0
    n_gap_and_abasic = 1.0
    n_hemi = 4.0

    def _idx(arr: Any) -> np.ndarray:
        return np.asarray(arr, dtype=np.int64).reshape(-1) - 1

    rates[_idx(fx.reactionIndexs_BER_baseexcision)] = n_damaged_bases
    rates[_idx(fx.reactionIndexs_BER_apendonuclease)] = 0.5 * n_abasic
    rates[_idx(fx.reactionIndexs_BER_aplyase)] = 0.5 * n_abasic
    rates[_idx(fx.reactionIndexs_BER_drpesterase)] = 0.5 * n_abasic
    rates[_idx(fx.reactionIndexs_BER_dr5plyase)] = 0.5 * n_abasic

    n_ner = n_damaged_bases + n_xlinks
    n_exc = float(int(fx.NER_UvrABC_IncisionMargin5) + int(fx.NER_UvrABC_IncisionMargin3) + 1)
    rates[_idx(fx.reactionIndexs_NER_incision)] = n_ner
    rates[_idx(fx.reactionIndexs_NER_excision)] = n_ner * n_exc
    rates[_idx(fx.reactionIndexs_DNACleavage)] = n_ner * n_exc / 4.0

    rates[_idx(fx.reactionIndexs_polymerization)] = n_gap_and_abasic
    rates[_idx(fx.reactionIndexs_ligation)] = n_sb
    rates[_idx(fx.reactionIndexs_RM_MunI_Methylation)] = n_hemi

    expected_vec = np.maximum(0.0, -S_small) @ np.minimum(np.ceil(C @ E * 1.0), rates)
    req = upd.get("requests", {}).get(proc.name, {})
    for wid in source_truth["consumed_wids"]:
        exp_val = float(expected_vec[subs.index(wid)])
        assert float(req.get(wid, -1.0)) == pytest.approx(exp_val, abs=1e-9), (
            f"calcResourceRequirements_Current mismatch for {wid}: got {req.get(wid)}, expected {exp_val}"
        )

    # Zero-grant anti-oracle control: ZERO substrate deltas across all 26 active species
    sd = upd.get("substrates", {})
    nonzero_deltas = {w: float(v) for w, v in sd.items() if abs(float(v)) > 0.0}
    assert not nonzero_deltas, f"Zero-grant violation: emitted non-zero substrate deltas {nonzero_deltas}"


# ---------------------------------------------------------------------------
# 4. Shared ChromosomeStore footprints + Cohort-1 CellMassProjection conservation
# ---------------------------------------------------------------------------


def test_shared_chromosome_store_footprints_disa_and_displacement(
    source_truth: dict[str, Any],
) -> None:
    """DNARepair.m:286, 1487-1497 + Chromosome_flat.mat: DisA footprint=35 bp, writes/clears complexBoundSites on shared store."""
    disa_gbl = source_truth["disa_complex_gbl"]  # 54
    assert source_truth["disa_footprint"] == 35
    dump_gbl = source_truth["sub_global"]["DUMP"]

    # Sub-case A: 2 damaged bases 15 bp apart -> only 1 DisA can bind (35 bp footprint, NOT 7 bp)
    proc_a = KarrDNARepairProcess({"rng_seed": 11})
    enz_a = {wid: 0.0 for wid in proc_a.enzyme_wids}
    enz_a["MG_105_OCTAMER"] = 5.0
    state_a = _build_state(
        proc_a,
        source_truth,
        chrom_points={"damagedBases": [(1005, 0, dump_gbl), (1020, 0, dump_gbl)]},
        enzyme_overrides=enz_a,
    )
    upd_a = proc_a.next_update(1.0, state_a)
    after_a = _apply_full_update(state_a, upd_a)

    cbound_a = _triplet_map(after_a["chromosome"], "complexBoundSites", source_truth["shape"])
    disa_sites = [coord for coord, val in cbound_a.items() if val == disa_gbl]
    assert len(disa_sites) == 1, (
        f"DisA has 35 bp footprint (Chromosome_flat.mat) so 2 lesions 15 bp apart allow exactly 1 bound DisA "
        f"in chromosome.complexBoundSites; got {len(disa_sites)} (sites={disa_sites})"
    )
    assert float(upd_a.get("enzymes", {}).get("MG_105_OCTAMER", 0.0)) == pytest.approx(-1.0, abs=0.0)
    assert float(upd_a.get("boundEnzymes", {}).get("MG_105_OCTAMER", 0.0)) == pytest.approx(1.0, abs=0.0)

    # Sub-case B: Repairing an SSB releases overlapping bound DisA from the SAME ChromosomeStore
    proc_b = KarrDNARepairProcess({"rng_seed": 12})
    enz_b = {wid: 0.0 for wid in proc_b.enzyme_wids}
    enz_b["MG_254_MONOMER"] = 200.0
    enz_b["MG_105_OCTAMER"] = 0.0
    state_b = _build_state(
        proc_b,
        source_truth,
        chrom_points={
            "strandBreaks": [(_AT_LESION_POS, 0, 1)],
            # Seat DisA centered over _AT_LESION_POS (footprint 35 -> start = pos - 17)
            "complexBoundSites": [(_AT_LESION_POS - 17, 0, disa_gbl)],
        },
        enzyme_overrides=enz_b,
        bound_enzyme_overrides={"MG_105_OCTAMER": 1.0},
    )
    upd_b = proc_b.next_update(1.0, state_b)
    after_b = _apply_full_update(state_b, upd_b)

    sb_after_b = _triplet_map(after_b["chromosome"], "strandBreaks", source_truth["shape"])
    cbound_b = _triplet_map(after_b["chromosome"], "complexBoundSites", source_truth["shape"])
    assert (_AT_LESION_POS, 0) not in sb_after_b, "SSB should be ligated"
    assert not any(v == disa_gbl for v in cbound_b.values()), (
        "Repairing lesion on shared ChromosomeStore must unbind overlapping DisA from complexBoundSites"
    )
    assert float(upd_b.get("enzymes", {}).get("MG_105_OCTAMER", 0.0)) == pytest.approx(1.0, abs=0.0)
    assert float(upd_b.get("boundEnzymes", {}).get("MG_105_OCTAMER", 0.0)) == pytest.approx(-1.0, abs=0.0)


def test_cohort1_cell_mass_projection_conservation_across_repair_pathways(
    source_truth: dict[str, Any],
    mass_projection: CellMassProjection,
) -> None:
    """Cohort-1 CellMassProjection: substrate mass delta must equal exact stoichiometric DNA-mass exchange (zero missing ADP/PI/PPI/AMP/NMN)."""
    mw = mass_projection.substrate_mw

    # Pathway A: Ligation (NAD -> AMP + NMN + H; exact DNA condensation release = +17.0073 Da)
    proc_lig = KarrDNARepairProcess({"rng_seed": 13})
    enz_lig = {wid: 0.0 for wid in proc_lig.enzyme_wids}
    enz_lig["MG_254_MONOMER"] = 200.0
    state_lig = _build_state(
        proc_lig,
        source_truth,
        chrom_points={"strandBreaks": [(_AT_LESION_POS, 0, 1)]},
        enzyme_overrides=enz_lig,
    )
    m_before_lig = mass_projection.compute(state_lig).substrate_mass_g
    upd_lig = proc_lig.next_update(1.0, state_lig)
    after_lig = _apply_full_update(state_lig, upd_lig)
    m_after_lig = mass_projection.compute(after_lig).substrate_mass_g

    expected_lig_da = mw["AMP"] + mw["NMN"] + mw["H"] - mw["NAD"]
    actual_lig_da = (m_after_lig - m_before_lig) * AVOGADRO
    assert actual_lig_da == pytest.approx(expected_lig_da, abs=1e-3), (
        f"CellMassProjection ligation mass mismatch: got {actual_lig_da:+.4f} Da, expected {expected_lig_da:+.4f} Da"
    )

    # Pathway B: 12-nt AT-rich Polymerization (6 DATP + 6 DTTP -> 12 PPI; preserves PPI mass!)
    proc_pol = KarrDNARepairProcess({"rng_seed": 14})
    enz_pol = {wid: 0.0 for wid in proc_pol.enzyme_wids}
    enz_pol["MG_001_MONOMER"] = 100.0
    gap_pts = [(p, 0, 1) for p in range(_AT_WINDOW_START, _AT_WINDOW_START + 12)]
    state_pol = _build_state(
        proc_pol,
        source_truth,
        chrom_points={
            "gapSites": gap_pts,
            "abasicSites": list(gap_pts),
            "strandBreaks": [(_AT_WINDOW_START - 1, 0, 1)],
        },
        enzyme_overrides=enz_pol,
    )
    m_before_pol = mass_projection.compute(state_pol).substrate_mass_g
    upd_pol = proc_pol.next_update(1.0, state_pol)
    after_pol = _apply_full_update(state_pol, upd_pol)
    m_after_pol = mass_projection.compute(after_pol).substrate_mass_g

    expected_pol_da = 12.0 * mw["PPI"] - 6.0 * mw["DATP"] - 6.0 * mw["DTTP"]
    actual_pol_da = (m_after_pol - m_before_pol) * AVOGADRO
    assert actual_pol_da == pytest.approx(expected_pol_da, abs=1e-2), (
        f"CellMassProjection polymerization mass mismatch: got {actual_pol_da:+.4f} Da, expected {expected_pol_da:+.4f} Da"
    )

    # Pathway C: HR DSB resection + strand exchange (2 ATP hydrolysis = 0 Da + 16 dNMPs released from DNA)
    proc_hr = KarrDNARepairProcess({"rng_seed": 15})
    enz_hr = {wid: 0.0 for wid in proc_hr.enzyme_wids}
    enz_hr["MG_262_MONOMER"] = 200.0
    enz_hr["MG_339_MONOMER"] = 100.0
    state_hr = _build_state(
        proc_hr,
        source_truth,
        chrom_points={"strandBreaks": [(_AT_LESION_POS, 0, 1), (_AT_LESION_POS, 1, 1)]},
        enzyme_overrides=enz_hr,
    )
    m_before_hr = mass_projection.compute(state_hr).substrate_mass_g
    upd_hr = proc_hr.next_update(1.0, state_hr)
    after_hr = _apply_full_update(state_hr, upd_hr)
    m_after_hr = mass_projection.compute(after_hr).substrate_mass_g

    seq = source_truth["seq"]
    c_pos = _count_bases(seq[_AT_LESION_POS + 1 : _AT_LESION_POS + 9])
    c_neg = _revcomp_counts(seq[_AT_LESION_POS - 7 : _AT_LESION_POS + 1])
    expected_hr_da = (
        2.0 * (mw["ADP"] + mw["PI"] + mw["H"] - mw["ATP"] - mw["H2O"])
        + sum(
            (c_pos[b] + c_neg[b]) * (mw[_BASE_TO_DNMP[b]] + mw["H"] - mw["H2O"])
            for b in ("A", "C", "G", "T")
        )
    )
    actual_hr_da = (m_after_hr - m_before_hr) * AVOGADRO
    assert actual_hr_da == pytest.approx(expected_hr_da, abs=1e-2), (
        f"CellMassProjection HR mass mismatch: got {actual_hr_da:+.4f} Da, expected {expected_hr_da:+.4f} Da"
    )
