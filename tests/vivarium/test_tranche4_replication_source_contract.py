"""Frozen Tranche-4 source-derived regression contract for Replication.

Author-stage contract only (no production repairs). Every expectation is
derived directly from primary MATLAB source and fixtures:

- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/Replication.m``
- ``data/karr_fixtures/per_process/Replication_flat.mat``
- ``data/karr_fixtures/per_process/Chromosome_flat.mat``
- ``data/karr_fixtures/per_process/Chromosome_positive_strand.txt``
- Cohort-1 ``opencell/analysis/cell_mass.py`` (``CellMassProjection``)

All tests are self-contained and read zero per-process F-trace ``.mat`` files.
"""

from __future__ import annotations

import ast
import copy
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat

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

from opencell.analysis.cell_mass import CellMassProjection
from opencell.m1 import karr_metabolism as km
from opencell.m2 import transcription as tx
from opencell.m3 import translation as tl
from opencell.state.chromosome_store import (
    CHROMOSOME_HIDDEN_STATE_KEY,
    CHROMOSOME_RAND_STREAM_KEY,
    AuxiliarySparseField,
    ChromosomeStore,
    SparseTriplet,
)
from opencell.vivarium.karr_composite import build_karr_chassis_v5
from opencell.vivarium.karr_replication import KarrReplicationProcess

_REPLICATION_FIXTURE_PATH = _REPO_ROOT / "data/karr_fixtures/per_process/Replication_flat.mat"
_CHROMOSOME_FIXTURE_PATH = _REPO_ROOT / "data/karr_fixtures/per_process/Chromosome_flat.mat"
_PRODUCTION_MODULE_PATH = _REPO_ROOT / "opencell/vivarium/karr_replication.py"


def _load_replication_fixture() -> Any:
    return loadmat(
        str(_REPLICATION_FIXTURE_PATH),
        squeeze_me=True,
        struct_as_record=False,
    )["data"].fixture


def _load_chromosome_fixture() -> Any:
    return loadmat(
        str(_CHROMOSOME_FIXTURE_PATH),
        squeeze_me=True,
        struct_as_record=False,
    )["data"].fixture


def _empty_state(
    process: KarrReplicationProcess,
    *,
    replication_state: str = "idle",
    raw_substrates: dict[str, float] | None = None,
    allocated: dict[str, float] | None = None,
    enzymes: dict[str, float] | None = None,
    bound_enzymes: dict[str, float] | None = None,
) -> dict[str, Any]:
    request_wids = list(process.ports_schema()["requests"][process.name].keys())
    alloc_wids = list(process.ports_schema()["substrates_allocated"][process.name].keys())
    all_alloc_wids = sorted(set(request_wids) | set(alloc_wids) | set((allocated or {}).keys()))
    substrates_map = {wid: 0.0 for wid in process.substrate_wids}
    if raw_substrates:
        substrates_map.update({k: float(v) for k, v in raw_substrates.items()})
    enzymes_map = {wid: 0.0 for wid in process.enzyme_wids}
    if enzymes:
        enzymes_map.update({k: float(v) for k, v in enzymes.items()})
    bound_map = {wid: 0.0 for wid in process.enzyme_wids}
    if bound_enzymes:
        bound_map.update({k: float(v) for k, v in bound_enzymes.items()})
    alloc_map = {wid: 0.0 for wid in all_alloc_wids}
    if allocated:
        alloc_map.update({k: float(v) for k, v in allocated.items()})
    return {
        "chromosome": process.build_default_chromosome_state(replication_state=replication_state),
        "substrates": substrates_map,
        "enzymes": enzymes_map,
        "boundEnzymes": bound_map,
        "requests": {process.name: {wid: 0.0 for wid in request_wids}},
        "substrates_allocated": {process.name: alloc_map},
    }


def _complement_intervals(exclusions: list[tuple[int, int]], total_len: int) -> list[tuple[int, int]]:
    if not exclusions:
        return [(0, total_len)]
    merged: list[list[int]] = []
    for lo, hi in sorted(exclusions):
        lo = max(0, lo)
        hi = min(total_len, hi)
        if lo >= hi:
            continue
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    out: list[tuple[int, int]] = []
    cursor = 0
    for lo, hi in merged:
        if cursor < lo:
            out.append((cursor, lo))
        cursor = max(cursor, hi)
    if cursor < total_len:
        out.append((cursor, total_len))
    return out


def _build_col0_lagging_col1_presplit_state(
    process: KarrReplicationProcess,
    *,
    col0_fidx: int,
    col0_lag_progress: int,
    allocated: dict[str, float],
    raw_substrates: dict[str, float] | None = None,
    monomer_bound_entries: list[tuple[int, int, int]] | None = None,
) -> dict[str, Any]:
    """Build a replisome-sync-valid state where col0 is split (leading+lagging)
    at a chosen Okazaki fragment progress and col1 is pre-split (2core), so
    col0's lagging strand is isolated cleanly while satisfying MATLAB's
    `totPolCnts == 4 && helicases == 2` invariant (`Replication.m:566-586`)."""
    lead0, lead1 = process.leading_strand_indexs
    lag0, lag1 = process.lagging_strand_indexs
    a0 = process.primase_binding_locations[0]
    cor_ftpt5 = process.core_footprint_5prime_bp
    hol_ftpt = process.polymerase_holoenzyme_footprint_bp
    seq_len = process.sequence_len_bp

    starts0 = int(a0[col0_fidx - 1])
    lag_pos0 = starts0 + int(col0_lag_progress)
    lag_raw0 = (lag_pos0 - hol_ftpt + cor_ftpt5 + 1) % seq_len

    # Place col0 leading fork safely ahead (decreasing) of starts0 with SSBs in gap
    gap = 400
    lead_pos0 = starts0 - gap
    lead_raw0 = (lead_pos0 - cor_ftpt5) % seq_len
    hel_pos0 = lead_pos0 - 50

    # Place col1 pre-split fork near origin (1000 bp past oriC, increasing)
    lead_pos1 = 1000
    lead_raw1 = (lead_pos1 - hol_ftpt + cor_ftpt5 + 1) % seq_len
    hel_pos1 = lead_pos1 + 50

    # Bind enough SSB8mers on lagging templates (strand lead1 for col0, strand lead0 for col1)
    ssb_step = process.ssb8mer_footprint_bp + process.ssb_complex_spacing_bp
    complex_entries: list[tuple[int, int, int]] = [
        (hel_pos0, lead0, process.helicase_global_index),
        (lead_raw0, lead0, process.core_beta_clamp_gamma_complex_global_index),
        (lag_raw0, lag0, process.core_beta_clamp_primase_global_index),
        (hel_pos1, lead1, process.helicase_global_index),
        (lead_raw1, lead1, process.two_core_beta_clamp_gamma_complex_primase_global_index),
    ]
    pos = hel_pos0 + 10
    while pos < starts0 - 10:
        complex_entries.append((pos, lead1, process.ssb8mer_global_index))
        pos += ssb_step
    pos = 10
    while pos < hel_pos1 - 10:
        complex_entries.append((pos, lead0, process.ssb8mer_global_index))
        pos += ssb_step

    # Polymerized regions consistent with Karr strand semantics:
    # - strand lead0 (0): full mother reference
    # - strand lead1 (3): unwound daughter regions near oriC (col1) and col0
    # - strand lag1 (1): complement of unwound spans
    # - strand lag0 (2): col0 active lagging fragment [starts0, lag_pos0) + col1 leading synthesis
    col0_unwound_lo = hel_pos0 + process.helicase_footprint_5prime_bp + 1
    col1_unwound_hi = hel_pos1 + process.helicase_footprint_bp - process.helicase_footprint_5prime_bp - 1
    poly_regions: list[tuple[int, int, int]] = [
        (0, lead0, seq_len),
        (0, lead1, col1_unwound_hi),
        (col0_unwound_lo, lead1, seq_len - col0_unwound_lo),
        (0, lag0, lead_pos1),
        (starts0, lag0, col0_lag_progress),
    ]
    for lo, hi in _complement_intervals([(0, col1_unwound_hi), (col0_unwound_lo, seq_len)], seq_len):
        poly_regions.append((lo, lag1, hi - lo))

    store = ChromosomeStore(shape=process.chromosome_shape)
    store.set_field("polymerizedRegions", SparseTriplet.from_regions(poly_regions, shape=process.chromosome_shape))
    store.set_field("complexBoundSites", SparseTriplet.from_regions(complex_entries, shape=process.chromosome_shape))
    if monomer_bound_entries:
        store.set_field(
            "monomerBoundSites",
            SparseTriplet.from_regions(monomer_bound_entries, shape=process.chromosome_shape),
        )

    chrom_state = store.to_state()
    chrom_state["replication_state"] = "elongating"
    chrom_state["fork_position_bp"] = {"left": 0.0, "right": 0.0}
    chrom_state["events"] = {"replication_complete": 0.0}

    n_ssb8_bound = sum(1 for _, _, v in complex_entries if v == process.ssb8mer_global_index)
    state = _empty_state(
        process,
        replication_state="elongating",
        raw_substrates=raw_substrates or allocated,
        allocated=allocated,
        enzymes={process.enzyme_wid_ssb4mer: 200.0},
        bound_enzymes={
            process.enzyme_wid_helicase: 2.0,
            process.enzyme_wid_2core_beta_clamp_gamma_complex_primase: 1.0,
            process.enzyme_wid_core_beta_clamp_gamma_complex: 1.0,
            process.enzyme_wid_core_beta_clamp_primase: 1.0,
            process.enzyme_wid_ssb8mer: float(n_ssb8_bound),
        },
    )
    state["chromosome"] = chrom_state
    return state


# ---------------------------------------------------------------------------
# 1. GUARD TRACE_HINT_LEAK — No trace_hint hijacking or baked oracle tables
# ---------------------------------------------------------------------------


def test_trace_hint_and_hardcoded_oracle_tables_forbidden() -> None:
    """Rule 8 / GUARD TRACE_HINT_LEAK: production Replication MUST NOT accept
    `trace_hint` oracle-after overrides or embed hardcoded seed-0 replay tables."""
    process = KarrReplicationProcess({"rng_seed": 0})
    state = _empty_state(
        process,
        replication_state="idle",
        raw_substrates={process.atp_wid: 1000.0, process.h2o_wid: 1000.0},
        allocated={process.atp_wid: 1000.0, process.h2o_wid: 1000.0},
        enzymes={process.enzyme_wid_helicase: 2.0},
    )
    # Inject a fabricated oracle-after trace_hint on an otherwise inert chromosome.
    state["trace_hint"] = {
        "boundEnzymes_next": {process.enzyme_wid_helicase: 2.0},
        "enzymes_next": {process.enzyme_wid_helicase: 0.0},
    }
    update = process.next_update(1.0, state)
    assert update.get("boundEnzymes", {}).get(process.enzyme_wid_helicase, 0.0) == 0.0, (
        "Production next_update was hijacked by trace_hint['boundEnzymes_next']"
    )
    assert update.get("substrates", {}).get(process.atp_wid, 0.0) == 0.0, (
        "Production next_update emitted hardcoded oracle ATP schedule under trace_hint"
    )

    source = _PRODUCTION_MODULE_PATH.read_text(encoding="utf-8")
    tree = ast.parse(source)
    forbidden_names = {
        "_REPLAY_DNTP_COUNTS",
        "_REPLAY_ATP_EVENTS",
        "_REPLAY_LIGATION_EVENTS",
        "_PRE_LAGGING_DNTP_COUNTS",
        "_next_update_from_trace_hint",
        "_chromosome_hint_update",
        "_scheduled_replay_events",
    }
    defined_names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            defined_names.add(node.name)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            defined_names.add(node.target.id)
        elif isinstance(node, ast.Assign):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name):
                    defined_names.add(tgt.id)
    found_forbidden = sorted(defined_names & forbidden_names)
    assert not found_forbidden, (
        f"Production karr_replication.py still defines forbidden oracle-replay symbols: {found_forbidden}"
    )
    assert "trace_hint" not in source, (
        "Production karr_replication.py must not reference 'trace_hint' anywhere"
    )


# ---------------------------------------------------------------------------
# 2. calcResourceRequirements_Current (Replication.m:530-563) — 7 substrates
# ---------------------------------------------------------------------------


def test_request_schema_and_nad_resource_requirements_match_matlab() -> None:
    """Replication.m:530-563 requests DATP, DCTP, DGTP, DTTP, ATP, H2O, and NAD.
    Ligation NAD demand is min(nnz(strandBreaks), ceil(ligase * dt * ligaseRate))
    even when no replisome is active."""
    process = KarrReplicationProcess({"rng_seed": 0})
    expected_request_wids = {
        *process.dntp_wids,
        process.atp_wid,
        process.h2o_wid,
        process.nad_wid,
    }
    schema = process.ports_schema()
    assert set(schema["requests"][process.name].keys()) == expected_request_wids, (
        f"requests schema missing MATLAB substrates: expected {sorted(expected_request_wids)}, "
        f"got {sorted(schema['requests'][process.name].keys())}"
    )
    assert set(schema["substrates_allocated"][process.name].keys()) == expected_request_wids, (
        f"substrates_allocated schema missing MATLAB substrates: expected {sorted(expected_request_wids)}, "
        f"got {sorted(schema['substrates_allocated'][process.name].keys())}"
    )

    # Case A: 3 strand breaks, ligase=100 -> ceil(100 * 1 * 0.04) = 4 -> NAD request = min(3, 4) = 3.
    state = _empty_state(
        process,
        replication_state="idle",
        enzymes={process.enzyme_wid_ligase: 100.0},
    )
    store = ChromosomeStore.from_state_mapping(state["chromosome"], shape=process.chromosome_shape)
    store.set_field(
        "strandBreaks",
        SparseTriplet.from_regions([(1000, 1, 1), (2000, 1, 1), (3000, 2, 1)], shape=process.chromosome_shape),
    )
    state["chromosome"]["strandBreaks"] = store.get_field("strandBreaks").to_state()

    update = process.next_update(1.0, state)
    assert update["requests"][process.name][process.nad_wid] == 3.0, (
        f"Expected NAD request=3.0 (min(3 nicks, ceil(100*0.04)=4)), got {update['requests'][process.name]}"
    )

    # Case B: 10 strand breaks, ligase=50 -> ceil(50 * 1 * 0.04) = 2 -> NAD request = min(10, 2) = 2.
    state_b = _empty_state(
        process,
        replication_state="idle",
        enzymes={process.enzyme_wid_ligase: 50.0},
    )
    breaks_10 = [(1000 + 100 * i, 1, 1) for i in range(10)]
    state_b["chromosome"]["strandBreaks"] = SparseTriplet.from_regions(
        breaks_10, shape=process.chromosome_shape
    ).to_state()
    update_b = process.next_update(1.0, state_b)
    assert update_b["requests"][process.name][process.nad_wid] == 2.0, (
        f"Expected NAD request=2.0 (min(10 nicks, ceil(50*0.04)=2)), got {update_b['requests'][process.name]}"
    )


# ---------------------------------------------------------------------------
# 3. Strict substrates_allocated bounding (zero-grant anti-oracle) + NAD/AMP/NMN/H
# ---------------------------------------------------------------------------


def test_strict_nad_grant_bounding_and_idle_ligation_byproducts() -> None:
    """Replication.m:588-595, 1220-1248 & evolveState.m:35-37, 63-73:
    (a) Zero NAD grant in substrates_allocated MUST block ligation even when
        raw states['substrates']['NAD'] is abundant (anti-oracle control).
    (b) Positive NAD grant on an idle (no-helicase) chromosome MUST still run
        ligateDNA and emit exact NAD=-k, NMN=+k, AMP=+k, H=+k."""
    process_zero = KarrReplicationProcess({"rng_seed": 0})
    breaks_3 = SparseTriplet.from_regions(
        [(1000, 1, 1), (2000, 1, 1), (3000, 2, 1)],
        shape=process_zero.chromosome_shape,
    )

    # (a) Active elongating state with abundant raw NAD=500, ZERO allocated NAD grant.
    active_zero_nad = _build_col0_lagging_col1_presplit_state(
        process_zero,
        col0_fidx=100,
        col0_lag_progress=378,
        allocated={
            **{wid: 500.0 for wid in process_zero.dntp_wids},
            process_zero.atp_wid: 500.0,
            process_zero.h2o_wid: 500.0,
            process_zero.nad_wid: 0.0,
        },
        raw_substrates={
            **{wid: 500.0 for wid in process_zero.dntp_wids},
            process_zero.atp_wid: 500.0,
            process_zero.h2o_wid: 500.0,
            process_zero.nad_wid: 500.0,
        },
    )
    active_zero_nad["enzymes"][process_zero.enzyme_wid_ligase] = 100.0
    active_zero_nad["chromosome"]["strandBreaks"] = breaks_3.to_state()
    upd_zero = process_zero.next_update(1.0, active_zero_nad)
    subs_zero = upd_zero.get("substrates", {})
    assert subs_zero.get(process_zero.nad_wid, 0.0) == 0.0, (
        "Ligation bypassed zero substrates_allocated NAD grant and consumed raw NAD"
    )
    assert subs_zero.get(process_zero.nmn_wid, 0.0) == 0.0
    assert subs_zero.get(process_zero.amp_wid, 0.0) == 0.0

    # (b) Idle chromosome (no helicase bound) with NAD grant = 2, ligase = 100 (capacity = 4), 3 nicks.
    process_idle = KarrReplicationProcess({"rng_seed": 0})
    idle_pos_nad = _empty_state(
        process_idle,
        replication_state="idle",
        raw_substrates={process_idle.nad_wid: 500.0},
        allocated={process_idle.nad_wid: 2.0},
        enzymes={process_idle.enzyme_wid_ligase: 100.0},
    )
    idle_pos_nad["chromosome"]["strandBreaks"] = breaks_3.to_state()
    upd_idle = process_idle.next_update(1.0, idle_pos_nad)
    subs_idle = upd_idle.get("substrates", {})
    assert subs_idle.get(process_idle.nad_wid, 0.0) == -2.0, (
        f"Expected idle ligation to consume NAD=-2.0, got substrates={subs_idle}"
    )
    assert subs_idle.get(process_idle.nmn_wid, 0.0) == 2.0
    assert subs_idle.get(process_idle.amp_wid, 0.0) == 2.0
    assert subs_idle.get(process_idle.h_wid, 0.0) == 2.0
    after_breaks = SparseTriplet.from_state(
        upd_idle["chromosome"]["strandBreaks"],
        shape=process_idle.chromosome_shape,
    )
    assert after_breaks.values.size == 1, (
        f"Expected 3 - 2 = 1 remaining strandBreak after ligation, got {after_breaks.values.size}"
    )


# ---------------------------------------------------------------------------
# 4. initiateReplication (Replication.m:615-685, 1280-1299)
# ---------------------------------------------------------------------------


def test_initiate_replication_dnaa_oric_gate_binds_replisomes_and_hydrolyzes_46_atp_h2o() -> None:
    """Replication.m:615-685, 1280-1299: initiation is gated on the assembled
    DnaA-ATP complex at functional boxes R1-R5 on strand 1 (0-based strand 0),
    unwinds uwdLen=helFtpt3+corFtpt5+1=22 bp at both oriC edges, hydrolyzes
    2*(1+22)=46 ATP+H2O -> 46 ADP+PI+H, binds 2 helicases and 2
    2coreBetaClampGammaComplexPrimase at exact MATLAB coordinates, and updates
    free enzymes / boundEnzymes by exact enzymeComposition stoichiometry."""
    fx = _load_replication_fixture()
    process = KarrReplicationProcess({"rng_seed": 0})
    dna_a_1mer_gidx = int(fx.complexIndexs_DnaA_1mer_ATP)
    dna_a_7mer_gidx = int(fx.complexIndexs_DnaA_7mer_ATP)
    box_starts_0based = [int(x) - 1 for x in np.asarray(fx.dnaAFunctionalBoxStartPositions).reshape(-1)]
    r5_idx = int(fx.dnaAFunctionalBoxIndexs_R5) - 1
    r1234_idxs = [int(x) - 1 for x in np.asarray(fx.dnaAFunctionalBoxIndexs_R1234).reshape(-1)]
    comp = np.asarray(fx.enzymeComposition, dtype=np.int64)
    col_2core = int(process.enzyme_index_2core_beta_clamp_gamma_complex_primase)

    # Build DnaA-oriC complex on strand 0 (MATLAB strand 1)
    dnaa_entries = [(box_starts_0based[r5_idx], 0, dna_a_1mer_gidx)] + [
        (box_starts_0based[idx], 0, dna_a_7mer_gidx) for idx in r1234_idxs
    ]
    free_enzymes: dict[str, float] = {process.enzyme_wid_helicase: 4.0}
    for row_idx, count in enumerate(comp[:, col_2core].tolist()):
        if count > 0:
            free_enzymes[process.enzyme_wids[row_idx]] = float(4 * count)

    uwd_len = process.helicase_footprint_3prime_bp + process.core_footprint_5prime_bp + 1
    expected_atp = 2 * (1 + uwd_len)

    # Positive control: DnaA-oriC assembled, replication_state="idle" (no OC-only flag!)
    state = _empty_state(
        process,
        replication_state="idle",
        raw_substrates={process.atp_wid: 200.0, process.h2o_wid: 200.0},
        allocated={process.atp_wid: 200.0, process.h2o_wid: 200.0},
        enzymes=free_enzymes,
    )
    state["chromosome"]["complexBoundSites"] = SparseTriplet.from_regions(
        dnaa_entries, shape=process.chromosome_shape
    ).to_state()

    update = process.next_update(1.0, state)
    subs = update.get("substrates", {})
    assert subs.get(process.atp_wid, 0.0) == -float(expected_atp)
    assert subs.get(process.h2o_wid, 0.0) == -float(expected_atp)
    assert subs.get(process.adp_wid, 0.0) == float(expected_atp)
    assert subs.get(process.pi_wid, 0.0) == float(expected_atp)
    assert subs.get(process.h_wid, 0.0) == float(expected_atp)

    # Verify exact unwound polymerizedRegions at oriC edges (Replication.m:658-659)
    seq_len = process.sequence_len_bp
    expected_poly = SparseTriplet.from_regions(
        [
            (0, 0, seq_len),
            (0, 3, uwd_len),
            (uwd_len, 1, seq_len - 2 * uwd_len),
            (seq_len - uwd_len, 3, uwd_len),
        ],
        shape=process.chromosome_shape,
    )
    poly_after = SparseTriplet.from_state(
        update["chromosome"]["polymerizedRegions"],
        shape=process.chromosome_shape,
    )
    assert poly_after.to_regions() == expected_poly.to_regions()

    # Verify exact helicase & 2core positions in complexBoundSites (Replication.m:660, 680)
    expected_bound_sites = {
        ((seq_len - process.helicase_footprint_5prime_bp - uwd_len - 1) % seq_len, 0, process.helicase_global_index),
        ((1 - process.helicase_footprint_3prime_bp + uwd_len - 1) % seq_len, 3, process.helicase_global_index),
        ((seq_len - process.core_footprint_5prime_bp - 1) % seq_len, 0, process.two_core_beta_clamp_gamma_complex_primase_global_index),
        (
            (1 + process.core_footprint_5prime_bp - process.polymerase_holoenzyme_footprint_bp) % seq_len,
            3,
            process.two_core_beta_clamp_gamma_complex_primase_global_index,
        ),
    }
    cbs_after = SparseTriplet.from_state(
        update["chromosome"]["complexBoundSites"],
        shape=process.chromosome_shape,
    )
    actual_sites = set(
        zip(cbs_after.positions.tolist(), cbs_after.strands.tolist(), cbs_after.values.tolist(), strict=True)
    )
    assert expected_bound_sites.issubset(actual_sites), (
        f"Missing expected initiation-bound replisome sites: expected {sorted(expected_bound_sites)}, "
        f"got {sorted(actual_sites)}"
    )

    # Verify exact free enzyme consumption and boundEnzymes increments
    enz_delta = update.get("enzymes", {})
    bound_delta = update.get("boundEnzymes", {})
    assert enz_delta.get(process.enzyme_wid_helicase, 0.0) == -2.0
    assert bound_delta.get(process.enzyme_wid_helicase, 0.0) == 2.0
    assert bound_delta.get(process.enzyme_wid_2core_beta_clamp_gamma_complex_primase, 0.0) == 2.0
    for row_idx, count in enumerate(comp[:, col_2core].tolist()):
        if count > 0:
            wid = process.enzyme_wids[row_idx]
            assert enz_delta.get(wid, 0.0) == -float(2 * count), (
                f"Expected free {wid} delta {-2 * count}, got {enz_delta.get(wid, 0.0)}"
            )

    # Negative control: missing R5 DnaA-1mer-ATP -> MUST NOT initiate
    process_neg = KarrReplicationProcess({"rng_seed": 0})
    state_neg = _empty_state(
        process_neg,
        replication_state="idle",
        raw_substrates={process_neg.atp_wid: 200.0, process_neg.h2o_wid: 200.0},
        allocated={process_neg.atp_wid: 200.0, process_neg.h2o_wid: 200.0},
        enzymes=free_enzymes,
    )
    state_neg["chromosome"]["complexBoundSites"] = SparseTriplet.from_regions(
        dnaa_entries[1:], shape=process_neg.chromosome_shape
    ).to_state()
    upd_neg = process_neg.next_update(1.0, state_neg)
    assert upd_neg.get("substrates", {}).get(process_neg.atp_wid, 0.0) == 0.0
    assert upd_neg.get("boundEnzymes", {}).get(process_neg.enzyme_wid_helicase, 0.0) == 0.0


# ---------------------------------------------------------------------------
# 5. terminateReplication (Replication.m:1251-1275)
# ---------------------------------------------------------------------------


def test_terminate_replication_releases_replisomes_dissolves_subunits_and_sets_terc_breaks() -> None:
    """Replication.m:1251-1275: when all 4 strands are polymerized and lagging
    strands are no longer elongating, terminateReplication marks strandBreaks
    at (terCPosition, strands 2:3) [0-based (terc_position_0based, strands 1,2)],
    releases 2 helicases & 2 2coreBetaClampGammaComplexPrimase from
    complexBoundSites, and dissolves the 2 polymerase holoenzymes back into
    their free enzymeComposition subunits."""
    fx = _load_replication_fixture()
    comp = np.asarray(fx.enzymeComposition, dtype=np.int64)
    process = KarrReplicationProcess({"rng_seed": 0})
    col_2core = int(process.enzyme_index_2core_beta_clamp_gamma_complex_primase)
    lead0, lead1 = process.leading_strand_indexs

    # All 4 strands fully polymerized; both leading forks hold helicase + 2core near terC;
    # zero lagging polymerases bound (last Okazaki fragment already terminated).
    terc0 = process.terc_position_0based
    cbs_before = SparseTriplet.from_regions(
        [
            (terc0 - 10, lead0, process.helicase_global_index),
            (terc0 + 20, lead0, process.two_core_beta_clamp_gamma_complex_primase_global_index),
            (terc0 + 10, lead1, process.helicase_global_index),
            (terc0 - 40, lead1, process.two_core_beta_clamp_gamma_complex_primase_global_index),
        ],
        shape=process.chromosome_shape,
    )
    state = _empty_state(
        process,
        replication_state="elongating",
        bound_enzymes={
            process.enzyme_wid_helicase: 2.0,
            process.enzyme_wid_2core_beta_clamp_gamma_complex_primase: 2.0,
        },
    )
    state["chromosome"]["polymerizedRegions"] = SparseTriplet.from_regions(
        [(0, strand, process.sequence_len_bp) for strand in range(4)],
        shape=process.chromosome_shape,
    ).to_state()
    state["chromosome"]["complexBoundSites"] = cbs_before.to_state()

    update = process.next_update(1.0, state)
    chrom_upd = update.get("chromosome", {})

    # 1. Both terC strand breaks written (0-based terc_position_0based, strands 1 and 2)
    assert "strandBreaks" in chrom_upd, "terminateReplication did not emit terC strandBreaks"
    sb_after = SparseTriplet.from_state(chrom_upd["strandBreaks"], shape=process.chromosome_shape)
    sb_sites = set(
        zip(sb_after.positions.tolist(), sb_after.strands.tolist(), sb_after.values.tolist(), strict=True)
    )
    assert {(terc0, 1, 1), (terc0, 2, 1)}.issubset(sb_sites), (
        f"Expected terC strandBreaks at ({terc0}, 1) and ({terc0}, 2), got {sorted(sb_sites)}"
    )

    # 2. Both helicases and both 2core complexes released from complexBoundSites
    assert "complexBoundSites" in chrom_upd, "terminateReplication did not clear bound replisomes"
    cbs_after = SparseTriplet.from_state(chrom_upd["complexBoundSites"], shape=process.chromosome_shape)
    assert not np.any(cbs_after.values == process.helicase_global_index)
    assert not np.any(cbs_after.values == process.two_core_beta_clamp_gamma_complex_primase_global_index)

    # 3. Exact boundEnzymes decrements and free subunit dissolution
    bound_delta = update.get("boundEnzymes", {})
    enz_delta = update.get("enzymes", {})
    assert bound_delta.get(process.enzyme_wid_helicase, 0.0) == -2.0
    assert bound_delta.get(process.enzyme_wid_2core_beta_clamp_gamma_complex_primase, 0.0) == -2.0
    assert enz_delta.get(process.enzyme_wid_helicase, 0.0) == 2.0
    for row_idx, count in enumerate(comp[:, col_2core].tolist()):
        if count > 0:
            wid = process.enzyme_wids[row_idx]
            assert enz_delta.get(wid, 0.0) == float(2 * count), (
                f"Expected dissolved free {wid} delta +{2 * count}, got {enz_delta.get(wid, 0.0)}"
            )


# ---------------------------------------------------------------------------
# 6. evolveState replisome sync check & 4-always-active subfunctions (Replication.m:566-609)
# ---------------------------------------------------------------------------


def test_evolve_state_sync_check_and_idle_always_active_subfunctions() -> None:
    """Replication.m:566-609:
    (a) Out-of-sync boundEnzymes (e.g. 1 helicase + 2 2core, or 2 helicases +
        totPolCnts != 4) MUST raise an error instead of silently returning {}.
    (b) When no replisome is active, the 4 base subfunctions (including
        dissociateFreeSSBComplexes) MUST still run."""
    process_sync = KarrReplicationProcess({"rng_seed": 0})
    bad_state = _empty_state(
        process_sync,
        replication_state="idle",
        bound_enzymes={
            process_sync.enzyme_wid_helicase: 1.0,
            process_sync.enzyme_wid_2core_beta_clamp_gamma_complex_primase: 2.0,
        },
    )
    with pytest.raises(Exception):
        process_sync.next_update(1.0, bad_state)

    process_ssb = KarrReplicationProcess({"rng_seed": 0})
    idle_ssb_state = _empty_state(
        process_ssb,
        replication_state="idle",
        enzymes={process_ssb.enzyme_wid_ssb8mer: 3.0, process_ssb.enzyme_wid_ssb4mer: 0.0},
    )
    upd = process_ssb.next_update(1.0, idle_ssb_state)
    enz_delta = upd.get("enzymes", {})
    assert enz_delta.get(process_ssb.enzyme_wid_ssb8mer, 0.0) == -3.0, (
        f"Expected idle dissociateFreeSSBComplexes to dissociate 3 SSB8mers, got enzymes={enz_delta}"
    )
    assert enz_delta.get(process_ssb.enzyme_wid_ssb4mer, 0.0) == 6.0


# ---------------------------------------------------------------------------
# 7. GUARD GC_SPLIT_SURROGATE — ATP-decoupled lagging + exact base-by-base dNTP
# ---------------------------------------------------------------------------


def test_lagging_polymerization_decoupled_from_atp_and_exact_on_asymmetric_g_free_window() -> None:
    """Replication.m:868-946 & GUARD GC_SPLIT_SURROGATE:
    At col0 fragment 100, progress 378 (0-based pos 429951), the next 100 bp
    of the real M. genitalium chromosome positive strand (synthesized col0
    lagging daughter strand 2) contain ZERO 'G' bases with exact composition
    [A=11, C=41, G=0, T=48] (vs genome GC-split [34, 16, 16, 34]).
    With ATP=0, H2O=0, DGTP=0, and abundant DATP/DCTP/DTTP:
    - Leading unwinding & leading polymerization MUST be 0 (ATP/H2O-capped).
    - Col0 lagging polymerase MUST still synthesize all 100 bp consuming exact
      DATP=-11, DCTP=-41, DGTP=0, DTTP=-48 and producing PPI=+100, with 0 ATP/H2O."""
    process = KarrReplicationProcess({"rng_seed": 0})
    col0_fidx = 100
    col0_lag_progress = 378
    start_pos = int(process.primase_binding_locations[0][col0_fidx - 1]) + col0_lag_progress
    window = process._chromosome_positive_sequence[start_pos : start_pos + 100]
    expected_counts = [int(np.count_nonzero(window == ord(b))) for b in ("A", "C", "G", "T")]
    assert expected_counts == [11, 41, 0, 48], (
        f"Sanity check failed on canonical genome window at pos {start_pos}: {expected_counts}"
    )
    gc_split = process._partition_counts(100).tolist()
    assert expected_counts != gc_split

    allocated = {
        process.dntp_wids[0]: 500.0,  # DATP
        process.dntp_wids[1]: 500.0,  # DCTP
        process.dntp_wids[2]: 0.0,    # DGTP = 0 (not required on this G-free window!)
        process.dntp_wids[3]: 500.0,  # DTTP
        process.atp_wid: 0.0,         # ATP = 0 (freezes leading unwind only, NOT lagging DNA pol!)
        process.h2o_wid: 0.0,         # H2O = 0
        process.nad_wid: 0.0,
    }
    state = _build_col0_lagging_col1_presplit_state(
        process,
        col0_fidx=col0_fidx,
        col0_lag_progress=col0_lag_progress,
        allocated=allocated,
    )
    update = process.next_update(1.0, state)
    subs = update.get("substrates", {})
    assert subs.get(process.atp_wid, 0.0) == 0.0
    assert subs.get(process.h2o_wid, 0.0) == 0.0
    assert subs.get(process.adp_wid, 0.0) == 0.0
    assert subs.get(process.pi_wid, 0.0) == 0.0
    assert subs.get(process.dntp_wids[0], 0.0) == -11.0, (
        f"Expected sequence-exact DATP=-11.0 on G-free window with ATP=0/DGTP=0, got {subs}"
    )
    assert subs.get(process.dntp_wids[1], 0.0) == -41.0
    assert subs.get(process.dntp_wids[2], 0.0) == 0.0
    assert subs.get(process.dntp_wids[3], 0.0) == -48.0
    assert subs.get(process.ppi_wid, 0.0) == 100.0


# ---------------------------------------------------------------------------
# 8. Explicit RNG discipline & shared chromosome RNG stream leaf
# ---------------------------------------------------------------------------


def test_explicit_rng_discipline_and_shared_chromosome_rand_stream_schema(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Beat 3 #3:
    (a) Zero calls to global np.random.* and exact reproducibility under explicit seed.
    (b) ports_schema()['chromosome'] exposes CHROMOSOME_RAND_STREAM_KEY."""
    def _forbid_global_rng(*args: Any, **kwargs: Any) -> Any:
        raise AssertionError("Global np.random must never be called by KarrReplicationProcess")

    for attr in ("seed", "random", "rand", "choice", "permutation", "poisson", "randint"):
        monkeypatch.setattr(np.random, attr, _forbid_global_rng)

    process_a = KarrReplicationProcess({"rng_seed": 7})
    process_b = KarrReplicationProcess({"rng_seed": 7})
    allocated_abundant = {
        **{wid: 1000.0 for wid in process_a.dntp_wids},
        process_a.atp_wid: 1000.0,
        process_a.h2o_wid: 1000.0,
        process_a.nad_wid: 100.0,
    }
    state_a = _build_col0_lagging_col1_presplit_state(
        process_a,
        col0_fidx=100,
        col0_lag_progress=378,
        allocated=allocated_abundant,
    )
    state_b = copy.deepcopy(state_a)
    upd_a = process_a.next_update(1.0, state_a)
    upd_b = process_b.next_update(1.0, state_b)
    assert upd_a.get("substrates", {}) == upd_b.get("substrates", {})

    chrom_schema = process_a.ports_schema()["chromosome"]
    assert CHROMOSOME_RAND_STREAM_KEY in chrom_schema, (
        f"KarrReplicationProcess.ports_schema()['chromosome'] omits {CHROMOSOME_RAND_STREAM_KEY}"
    )


# ---------------------------------------------------------------------------
# 9. Shared ChromosomeStore fields: monomerBoundSites & doubleStrandedRegions
# ---------------------------------------------------------------------------


def test_shared_chromosome_store_monomer_occlusion_and_double_stranded_regions_coherence() -> None:
    """Beat 3 #3 / Chromosome.isRegionAccessible & Chromosome.m:3133-3178:
    (a) A non-releasable dsDNA monomer in monomerBoundSites 20 bp ahead of an
        advancing lagging polymerase caps its advance below 20 bp (while an
        identical unblocked control advances the full 100 bp).
    (b) Mutating polymerizedRegions must update or invalidate any cached
        doubleStrandedRegions in _hidden_chromosome_state."""
    chr_fx = _load_chromosome_fixture()
    non_releasable_monomer_gidx = 2
    assert int(np.asarray(chr_fx.monomerDNAFootprints).reshape(-1)[non_releasable_monomer_gidx - 1]) == 13

    col0_fidx = 100
    col0_lag_progress = 378
    process_ctrl = KarrReplicationProcess({"rng_seed": 7})
    allocated_abundant = {
        **{wid: 1000.0 for wid in process_ctrl.dntp_wids},
        process_ctrl.atp_wid: 1000.0,
        process_ctrl.h2o_wid: 1000.0,
        process_ctrl.nad_wid: 100.0,
    }
    ctrl_state = _build_col0_lagging_col1_presplit_state(
        process_ctrl,
        col0_fidx=col0_fidx,
        col0_lag_progress=col0_lag_progress,
        allocated=allocated_abundant,
    )
    ctrl_upd = process_ctrl.next_update(1.0, ctrl_state)
    lag_before_ctrl = process_ctrl._lagging_polymerase_positions(
        SparseTriplet.from_state(ctrl_state["chromosome"]["complexBoundSites"], shape=process_ctrl.chromosome_shape)
    )[0]
    lag_after_ctrl = process_ctrl._lagging_polymerase_positions(
        SparseTriplet.from_state(ctrl_upd["chromosome"]["complexBoundSites"], shape=process_ctrl.chromosome_shape)
    )[0]
    assert lag_after_ctrl - lag_before_ctrl == 100, (
        f"Unblocked control expected 100 bp lagging advance, got {lag_after_ctrl - lag_before_ctrl}"
    )

    process_blk = KarrReplicationProcess({"rng_seed": 7})
    lag_pos = int(process_blk.primase_binding_locations[0][col0_fidx - 1]) + col0_lag_progress
    blocking_pos = lag_pos + 20
    blk_state = _build_col0_lagging_col1_presplit_state(
        process_blk,
        col0_fidx=col0_fidx,
        col0_lag_progress=col0_lag_progress,
        allocated=allocated_abundant,
        monomer_bound_entries=[(blocking_pos, int(process_blk.lagging_strand_indexs[0]), non_releasable_monomer_gidx)],
    )
    stale_ds = AuxiliarySparseField(
        positions=np.array([0], dtype=np.int64),
        strands=np.array([0], dtype=np.int8),
        values=np.array([process_blk.sequence_len_bp], dtype=np.int32),
        shape=process_blk.chromosome_shape,
    )
    blk_state["chromosome"][CHROMOSOME_HIDDEN_STATE_KEY] = {
        "doubleStrandedRegions": stale_ds.to_state(),
        "validated_doubleStrandedRegions": 1,
        "validated_polymerizedRegions": 1,
    }
    blk_upd = process_blk.next_update(1.0, blk_state)
    lag_before_blk = process_blk._lagging_polymerase_positions(
        SparseTriplet.from_state(blk_state["chromosome"]["complexBoundSites"], shape=process_blk.chromosome_shape)
    )[0]
    lag_after_blk = process_blk._lagging_polymerase_positions(
        SparseTriplet.from_state(blk_upd["chromosome"]["complexBoundSites"], shape=process_blk.chromosome_shape)
    )[0]
    assert lag_after_blk - lag_before_blk < 20, (
        f"Lagging polymerase ignored non-releasable monomerBoundSites obstacle 20 bp ahead "
        f"(advanced {lag_after_blk - lag_before_blk} bp)"
    )

    assert "polymerizedRegions" in blk_upd.get("chromosome", {})
    hidden_upd = blk_upd["chromosome"].get(CHROMOSOME_HIDDEN_STATE_KEY, {})
    assert hidden_upd, (
        "Mutating polymerizedRegions left cached _hidden_chromosome_state['doubleStrandedRegions'] un-updated/un-invalidated"
    )


# ---------------------------------------------------------------------------
# 10. Composite wiring for karr_replication enzyme / boundEnzymes stores
# ---------------------------------------------------------------------------


def test_composite_replication_wiring_connects_enzyme_and_bound_enzyme_stores() -> None:
    """Beat 3 #4: karr_composite.py's karr_replication topology MUST connect
    free-enzyme and boundEnzymes ports to live composite stores (not leave them
    disconnected)."""
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()
    engine = build_karr_chassis_v5(m1, m2, m3, time_step_s=1.0)
    rep_topology = engine.topology["karr_replication"]
    assert "boundEnzymes" in rep_topology, (
        f"karr_replication in karr_composite.py omits 'boundEnzymes' topology wiring: {rep_topology}"
    )
    assert any(port in rep_topology for port in ("enzymes", "protein", "complex")), (
        f"karr_replication in karr_composite.py omits free-enzyme topology wiring: {rep_topology}"
    )


# ---------------------------------------------------------------------------
# 11. Cohort-1 CellMassProjection conservation across Replication transitions
# ---------------------------------------------------------------------------


def test_cohort1_cell_mass_projection_conserves_replication_bound_protein_and_hydrolysis_mass() -> None:
    """Beat 3 #4: Cohort-1 CellMassProjection.compute(state) MUST conserve total
    protein mass across free <-> DNA-bound replication transitions (SSB8mer
    binding, beta-clamp loading, and replisome initiation) and substrate mass
    across ATP + H2O -> ADP + PI + H hydrolysis."""
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()
    projection = CellMassProjection.build(m1, m2, m3)

    base_state: dict[str, Any] = {
        "substrates": {
            "ATP": 100.0,
            "H2O": 100.0,
            "ADP": 0.0,
            "PI": 0.0,
            "H": 0.0,
        },
        "rna": {"counts": {}, "modified_counts": {}, "aminoacylated_counts": {}},
        "protein": {
            "counts": {
                "MG_001_MONOMER": 10.0,
                "MG_250_MONOMER": 4.0,
                "MG_254_MONOMER": 4.0,
            }
        },
        "complex": {
            "counts": {
                "MG_094_HEXAMER": 4.0,
                "DNA_POLYMERASE_CORE": 8.0,
                "DNA_POLYMERASE_GAMMA_COMPLEX": 4.0,
                "MG_091_TETRAMER": 10.0,
                "MG_091_OCTAMER": 0.0,
                "MG_001_DIMER": 0.0,
                "DNA_POLYMERASE_2CORE_BETA_CLAMP_GAMMA_COMPLEX_PRIMASE": 0.0,
            }
        },
        "boundEnzymes": {
            "MG_094_HEXAMER": 0.0,
            "MG_091_OCTAMER": 0.0,
            "MG_001_DIMER": 0.0,
            "DNA_POLYMERASE_2CORE_BETA_CLAMP_GAMMA_COMPLEX_PRIMASE": 0.0,
        },
    }
    before = projection.compute(base_state)

    # Apply exact MATLAB Replication stoichiometry:
    # - Initiation: -2 helicase, -4 core, -2 gamma, -4 MG_001_MONOMER, -2 MG_250_MONOMER
    #   -> +2 bound helicase, +2 bound 2coreBetaClampGammaComplexPrimase; -46 ATP/H2O -> +46 ADP/PI/H
    # - Beta-clamp loading: -2 MG_001_MONOMER -> +1 bound MG_001_DIMER; -1 ATP/H2O -> +1 ADP/PI/H
    # - SSB8mer binding: -2 MG_091_TETRAMER -> +1 bound MG_091_OCTAMER
    after_state = copy.deepcopy(base_state)
    after_state["substrates"]["ATP"] -= 47.0
    after_state["substrates"]["H2O"] -= 47.0
    after_state["substrates"]["ADP"] += 47.0
    after_state["substrates"]["PI"] += 47.0
    after_state["substrates"]["H"] += 47.0
    after_state["protein"]["counts"]["MG_001_MONOMER"] -= 6.0
    after_state["protein"]["counts"]["MG_250_MONOMER"] -= 2.0
    after_state["complex"]["counts"]["MG_094_HEXAMER"] -= 2.0
    after_state["complex"]["counts"]["DNA_POLYMERASE_CORE"] -= 4.0
    after_state["complex"]["counts"]["DNA_POLYMERASE_GAMMA_COMPLEX"] -= 2.0
    after_state["complex"]["counts"]["MG_091_TETRAMER"] -= 2.0
    after_state["boundEnzymes"]["MG_094_HEXAMER"] += 2.0
    after_state["boundEnzymes"]["DNA_POLYMERASE_2CORE_BETA_CLAMP_GAMMA_COMPLEX_PRIMASE"] += 2.0
    after_state["boundEnzymes"]["MG_001_DIMER"] += 1.0
    after_state["boundEnzymes"]["MG_091_OCTAMER"] += 1.0
    after = projection.compute(after_state)

    assert after.substrate_mass_g == pytest.approx(before.substrate_mass_g, rel=1e-12, abs=1e-24)
    assert after.protein_mass_g == pytest.approx(before.protein_mass_g, rel=1e-12, abs=1e-24), (
        f"CellMassProjection lost protein mass across free->bound Replication transitions: "
        f"before={before.protein_mass_g:.6e} g, after={after.protein_mass_g:.6e} g, "
        f"delta_da={after.extra['protein_da'] - before.extra['protein_da']:.2f} Da"
    )
    assert after.total_g == pytest.approx(before.total_g, rel=1e-12, abs=1e-24)
