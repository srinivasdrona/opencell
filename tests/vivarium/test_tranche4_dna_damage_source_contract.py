"""Frozen Tranche-4 source-derived regression contract for Karr DNADamage.

Primary MATLAB & fixture sources (read directly, never inferred from derived summaries):
- data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/DNADamage.m
- data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+state/Chromosome.m
- data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/@Simulation/evolveState.m
- data/karr_fixtures/per_process/DNADamage_flat.mat
- docs/phase_f/audits/DNADamage_semantic_audit.md
- docs/phase_f/pre_l25/PRE_L25_HONESTY_BASELINE.yaml (DNA-DMG-DEVIATIONS)

Author-stage discipline:
- Zero skips, zero xfails, zero external oracle-trace file dependencies.
- Uses nontrivial source-backed stimulus / spontaneous regimes (never vacuous 0==0).
- Protects already-working reaction kinetics / byproduct writeback / RNG hygiene via
  PASS guards while freezing concrete RED falsifiers for every remaining MATLAB /
  shared-ChromosomeStore / allocator / CellMassProjection / verifier gap.
"""

from __future__ import annotations

import ast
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

from opencell.analysis.cell_mass import AVOGADRO, CellMassProjection  # noqa: E402
from opencell.m1 import karr_metabolism as km  # noqa: E402
from opencell.m2 import transcription as tx  # noqa: E402
from opencell.m3 import translation as tl  # noqa: E402
from opencell.state.chromosome_store import (  # noqa: E402
    CHROMOSOME_RAND_STREAM_KEY,
    SparseTriplet,
)
from opencell.util.chromosome_state_rand import ChromosomeStateRandStream  # noqa: E402
from opencell.vivarium.karr_composite import build_karr_chassis_v6  # noqa: E402
from opencell.vivarium.karr_dna_damage import KarrDNADamageProcess  # noqa: E402
from opencell.vivarium.karr_dna_damage_rng import KarrLedgerReplayStream  # noqa: E402
from scripts.l22_evidence import dna_damage_event_verifier as verifier  # noqa: E402
from scripts.l22_evidence import generator as evidence_gen  # noqa: E402
from scripts.l22_evidence import schema as evidence_schema  # noqa: E402

_FIXTURE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "DNADamage_flat.mat"
_ALL_SEVEN_DAMAGE_FIELDS = (
    "gapSites",
    "abasicSites",
    "damagedSugarPhosphates",
    "damagedBases",
    "intrastrandCrossLinks",
    "strandBreaks",
    "hollidayJunctions",
)
_EIGHT_SMALL_MOL_WIDS = ("AD", "CO2", "CSN", "GN", "H", "H2O", "NH3", "THY")
_LOGICAL_DAMAGE_FIELDS = frozenset({"gapSites", "abasicSites", "strandBreaks", "hollidayJunctions"})


def _load_fixture_payload() -> dict[str, Any]:
    mat = loadmat(str(_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)
    fx = mat["data"].fixture
    substrate_wids = [str(x) for x in np.asarray(fx.substrateWholeCellModelIDs, dtype=object).ravel()]
    reaction_ids = [str(x) for x in np.asarray(fx.reactionWholeCellModelIDs, dtype=object).ravel()]
    stoich_small = np.asarray(fx.reactionSmallMoleculeStoichiometryMatrix, dtype=np.float64)
    bounds = np.asarray(fx.reactionBounds, dtype=np.float64)
    radiation = np.asarray(fx.reactionRadiation, dtype=np.int64).reshape(-1)
    dna_product = np.asarray(fx.reactionDNAProduct, dtype=np.int64).reshape(-1)
    substrate_mw = np.asarray(fx.substrateMolecularWeights, dtype=np.float64).reshape(-1)

    m6ad_index = 0
    sequence_len = 0
    gc_content = 0.0
    for state in np.asarray(fx.states, dtype=object).ravel():
        cls_name = str(getattr(state, "x_class_", ""))
        if cls_name.endswith("Metabolite"):
            m6ad_index = int(getattr(state, "m6ADIndexs", 0))
        elif cls_name.endswith("Chromosome"):
            sequence_len = int(getattr(state, "sequenceLen", 0))
            gc_content = float(getattr(state, "sequenceGCContent", 0.0))

    return {
        "substrate_wids": substrate_wids,
        "reaction_ids": reaction_ids,
        "stoich_small": stoich_small,
        "bounds": bounds,
        "radiation": radiation,
        "dna_product": dna_product,
        "substrate_mw": dict(zip(substrate_wids, substrate_mw.tolist(), strict=True)),
        "m6ad_index": m6ad_index,
        "sequence_len": sequence_len,
        "gc_content": gc_content,
    }


def _seeded_rand_state(seed: int) -> np.ndarray:
    stream = ChromosomeStateRandStream(int(seed))
    st = stream.get_state()
    return np.array([int(st["seed"]), int(st["mcg_state"])], dtype=np.int64)


def _fresh_state(
    process: KarrDNADamageProcess,
    *,
    h2o_pool: float = 1.0e9,
    h2o_grant: float | None = 1.0e9,
    uvb: float = 0.0,
    gamma: float = 0.0,
    replicated: bool = False,
    shared_rng_seed: int | None = None,
) -> dict[str, Any]:
    shape = process.chromosome_shape
    length = process.sequence_length_nt
    if replicated:
        pol_pos = np.array([0, 0, 0, 0], dtype=np.int64)
        pol_strands = np.array([0, 1, 2, 3], dtype=np.int64)
        pol_vals = np.array([length, length, length, length], dtype=np.int64)
    else:
        pol_pos = np.array([0, 0], dtype=np.int64)
        pol_strands = np.array([0, 1], dtype=np.int64)
        pol_vals = np.array([length, length], dtype=np.int64)

    chrom: dict[str, Any] = {
        "polymerizedRegions": SparseTriplet(pol_pos, pol_strands, pol_vals, shape).to_state(),
        **{field: SparseTriplet.empty(*shape).to_state() for field in _ALL_SEVEN_DAMAGE_FIELDS},
        "monomerBoundSites": SparseTriplet.empty(*shape).to_state(),
        "complexBoundSites": SparseTriplet.empty(*shape).to_state(),
        "damage_events_cumulative": [],
        "repair_events_cumulative": [],
        "fork_position_bp": {"left": None, "right": None},
        "replication_stall_flag": 0.0,
        "replication_state": "idle",
    }
    if shared_rng_seed is not None:
        chrom[CHROMOSOME_RAND_STREAM_KEY] = _seeded_rand_state(shared_rng_seed)

    alloc_entry: dict[str, float] = {}
    if h2o_grant is not None:
        alloc_entry["H2O"] = float(h2o_grant)

    return {
        "chromosome": chrom,
        "substrates": {
            "H2O": float(h2o_pool),
            "UVB_radiation": float(uvb),
            "gamma_radiation": float(gamma),
        },
        "substrates_allocated": {
            process.name: alloc_entry,
        },
    }


def _apply_chromosome_and_substrate_update(
    state: dict[str, Any],
    update: dict[str, Any],
    process: KarrDNADamageProcess,
) -> None:
    for wid, delta in update.get("substrates", {}).items():
        state["substrates"][wid] = float(state["substrates"].get(wid, 0.0)) + float(delta)
    chrom_upd = update.get("chromosome", {})
    for field in _ALL_SEVEN_DAMAGE_FIELDS:
        if field in chrom_upd:
            state["chromosome"][field] = SparseTriplet.from_state(
                chrom_upd[field], shape=process.chromosome_shape
            ).to_state()
    if CHROMOSOME_RAND_STREAM_KEY in chrom_upd:
        state["chromosome"][CHROMOSOME_RAND_STREAM_KEY] = chrom_upd[CHROMOSOME_RAND_STREAM_KEY]


# ---------------------------------------------------------------------------
# PASS guards: protect already-verified primary-source kinetics, stoichiometry,
# and RNG/Rule-8 discipline from regression.
# ---------------------------------------------------------------------------


def test_fixture_reaction_stoichiometry_and_request_formula_match_matlab() -> None:
    """DNADamage.m:350-405, 469-488 + DNADamage_flat.mat: exact 32 reactions,
    8 active small-molecule stoichiometry species, non-consumptive radiation gates,
    and exact calcResourceRequirements_Current under nontrivial gamma + UVB."""
    fx = _load_fixture_payload()
    process = KarrDNADamageProcess({"rng_seed": 2000})

    assert len(process.reaction_ids) == 32
    assert len(process.substrate_wids) == 48
    assert process.reaction_ids == fx["reaction_ids"]
    assert process.substrate_wids == fx["substrate_wids"]

    sm = fx["stoich_small"]
    active_wids = tuple(
        fx["substrate_wids"][i]
        for i in range(len(fx["substrate_wids"]))
        if np.any(sm[i, :] != 0.0)
    )
    assert active_wids == _EIGHT_SMALL_MOL_WIDS
    # Consumed small molecule is H2O only; UVB/gamma/DR5P/hydroxyl_radical are 0.
    consumed_wids = [
        fx["substrate_wids"][i]
        for i in range(len(fx["substrate_wids"]))
        if np.any(sm[i, :] < 0.0)
    ]
    assert consumed_wids == ["H2O"]
    for non_sm_wid in ("UVB_radiation", "gamma_radiation", "DR5P", "hydroxyl_radical"):
        row = fx["substrate_wids"].index(non_sm_wid)
        assert not np.any(sm[row, :] != 0.0), f"{non_sm_wid} must have zero small-mol stoich"

    # UVB-only stimulus creates zero H2O request; gamma stimulus creates exact positive H2O request.
    uvb_only_state = _fresh_state(process, uvb=50.0, gamma=0.0)
    req_uvb = process.calcResourceRequirements_Current(uvb_only_state)
    h2o_idx = process.substrate_wids.index("H2O")
    assert req_uvb[h2o_idx] > 0.0  # spontaneous base loss/deamination baseline
    gamma_state = _fresh_state(process, uvb=50.0, gamma=100.0)
    req_gamma = process.calcResourceRequirements_Current(gamma_state)
    expected_gamma = np.maximum(0.0, -sm @ process.calcExpectedReactionRates(gamma_state))
    assert np.allclose(req_gamma, expected_gamma, rtol=0.0, atol=1e-15)
    assert req_gamma[h2o_idx] > req_uvb[h2o_idx] * 100.0


def test_gamma_stimulus_produces_damaged_bases_and_exact_small_molecule_deltas() -> None:
    """DNADamage.m:540-570: nontrivial gamma stimulus fires real base-oxidation
    events, consumes H2O, produces H, leaves gamma_radiation unconsumed, and emits
    exact integer substrate deltas matching sum_j count_j * S_small[:, j]."""
    process = KarrDNADamageProcess({"rng_seed": 2001})
    state = _fresh_state(process, h2o_pool=1.0e9, h2o_grant=1.0e9, uvb=0.0, gamma=5.0e3)
    update = process.next_update(1.0, state)

    events = update.get("chromosome", {}).get("damage_events_cumulative", [])
    assert len(events) > 0, "Nontrivial gamma stimulus must produce real damage events"
    sub_deltas = update.get("substrates", {})
    assert sub_deltas.get("H2O", 0.0) < 0.0, "Gamma oxidation must consume H2O"
    assert sub_deltas.get("H", 0.0) > 0.0, "Gamma oxidation must produce H"
    assert "gamma_radiation" not in sub_deltas, "gamma_radiation is a non-consumptive gate"
    assert "UVB_radiation" not in sub_deltas

    expected_deltas: dict[str, float] = {}
    for ev in events:
        rxn_idx = int(ev["reaction_index"])
        col = process.reaction_small_molecule_stoich[:, rxn_idx]
        for sub_idx, coeff in enumerate(col.tolist()):
            if coeff != 0.0:
                wid = process.substrate_wids[sub_idx]
                expected_deltas[wid] = expected_deltas.get(wid, 0.0) + float(coeff)
    expected_nonzero = {k: v for k, v in expected_deltas.items() if v != 0.0}
    assert set(sub_deltas) == set(expected_nonzero)
    for wid, exp_val in expected_nonzero.items():
        assert sub_deltas[wid] == float(int(exp_val))


def test_no_global_numpy_rng_or_production_oracle_reads() -> None:
    """Stochastic RNG discipline + FIX_TEMPLATE Rule 8: zero global np.random /
    stdlib random calls and zero oracle-trace reads in production DNADamage code."""
    forbidden_rng_attrs = {
        "seed",
        "rand",
        "randn",
        "randint",
        "random",
        "poisson",
        "choice",
        "permutation",
        "default_rng",
    }
    forbidden_oracle_tokens = (
        "h5py",
        "_100ticks",
        "_20ticks",
        "per_process_traces",
        "genuine_signedzero",
    )
    for rel_path in (
        "opencell/vivarium/karr_dna_damage.py",
        "opencell/vivarium/karr_dna_damage_rng.py",
    ):
        src = (_REPO_ROOT / rel_path).read_text(encoding="utf-8")
        for token in forbidden_oracle_tokens:
            assert token not in src, f"Forbidden Rule-8 token {token!r} found in {rel_path}"
        tree = ast.parse(src, filename=rel_path)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert alias.name != "random", f"stdlib random imported in {rel_path}"
            if (
                isinstance(node, ast.Attribute)
                and node.attr in forbidden_rng_attrs
                and isinstance(node.value, ast.Attribute)
                and node.value.attr == "random"
            ):
                pytest.fail(f"Forbidden np.random.{node.attr} reference in {rel_path}")


# ---------------------------------------------------------------------------
# RED source-derived regression falsifiers: each pins a real MATLAB-vs-OC or
# integration/conservation gap verified against primary sources on 3530ac9.
# ---------------------------------------------------------------------------


def test_abasic_and_strand_break_fields_coerce_to_logical_one_and_enable_cascade() -> None:
    """Chromosome.m:455-461, 2526 & DNADamage.m:125-133, 408-409:
    gapSites, abasicSites, strandBreaks, and hollidayJunctions are logical
    CircularSparseMat arrays (values coerced to 1/true, NOT raw metabolite
    indices 196/376/680). Storing 196/376/680 in abasicSites breaks both
    strand-break reactions whose vulnerable motif is logical `true` (1)."""
    process = KarrDNADamageProcess({"rng_seed": 2002})
    state = _fresh_state(process, h2o_pool=1.0e9, h2o_grant=1.0e9, uvb=0.0, gamma=0.0)

    # Nontrivial spontaneous base-loss window (no radiation; dt keeps p << 1 while
    # yielding multiple real abasicSites events via public next_update).
    update_1 = process.next_update(5.0e5, state)
    assert "chromosome" in update_1 and "abasicSites" in update_1["chromosome"], (
        "Spontaneous base loss must write abasicSites"
    )
    abasic_triplet = SparseTriplet.from_state(
        update_1["chromosome"]["abasicSites"], shape=process.chromosome_shape
    )
    assert abasic_triplet.values.size > 0
    assert set(int(v) for v in abasic_triplet.values.tolist()) == {1}, (
        "Chromosome.m:456 defines abasicSites as logical (true==1), "
        f"got non-boolean values {sorted(set(abasic_triplet.values.tolist()))}"
    )

    # Resulting abasicSites must be recognized as vulnerable by both strand-break reactions
    # and convert into logical-1 strandBreaks under high gamma stimulus.
    _apply_chromosome_and_substrate_update(state, update_1, process)
    rxn_spont_sb = process.reaction_ids.index("DNADamage_SpontaneousAbasicSiteStrandBreak")
    rxn_gamma_sb = process.reaction_ids.index("DNADamage_GammaRadiationInducedStrandBreak")
    vuln = process.calcNumberVulnerableSites(state)
    n_abasic = int(abasic_triplet.values.size)
    assert vuln[rxn_spont_sb] == float(n_abasic)
    assert vuln[rxn_gamma_sb] == float(n_abasic)

    state["substrates"]["gamma_radiation"] = 1.0e8
    update_2 = process.next_update(1.0, state)
    assert "strandBreaks" in update_2.get("chromosome", {}), (
        "Gamma radiation on OC-produced abasicSites must produce strandBreaks"
    )
    sb_triplet = SparseTriplet.from_state(
        update_2["chromosome"]["strandBreaks"], shape=process.chromosome_shape
    )
    assert sb_triplet.values.size > 0
    assert set(int(v) for v in sb_triplet.values.tolist()) == {1}, (
        "Chromosome.m:460 defines strandBreaks as logical (true==1), "
        f"got non-boolean values {sorted(set(sb_triplet.values.tolist()))}"
    )


def test_canonical_m6ad_methylation_excluded_from_damaged_sites_and_accessibility() -> None:
    """Chromosome.m:1716-1725, 552-556 & DNADamage.m:505:
    Canonical MunI R/M methylation stored directly in `damagedBases` with value
    `metabolite.m6ADIndexs` (481 in DNADamage_flat.mat; 760 sites in Karr seed2000)
    must NOT be counted as DNA damage in `nAccessibleSites` and must NOT block
    DNA damage at those positions."""
    fx = _load_fixture_payload()
    m6ad_idx = fx["m6ad_index"]
    assert m6ad_idx == 481

    process = KarrDNADamageProcess({"rng_seed": 2003})
    base_state = _fresh_state(process, replicated=False)
    base_store = process._resolve_chromosome_store(base_state["chromosome"])
    baseline_accessible = process._n_accessible_sites(base_store, base_state["chromosome"])
    assert baseline_accessible == float(2 * fx["sequence_len"])

    # Seed 760 canonical m6AD entries directly in damagedBases (no custom side key).
    m6ad_state = _fresh_state(process, replicated=False)
    pos = np.arange(100, 100 + 380 * 100, 100, dtype=np.int64)
    m6ad_positions = np.concatenate([pos, pos])
    m6ad_strands = np.concatenate([np.zeros(380, dtype=np.int64), np.ones(380, dtype=np.int64)])
    m6ad_values = np.full(760, m6ad_idx, dtype=np.int64)
    m6ad_state["chromosome"]["damagedBases"] = SparseTriplet(
        m6ad_positions, m6ad_strands, m6ad_values, process.chromosome_shape
    ).to_state()

    m6ad_store = process._resolve_chromosome_store(m6ad_state["chromosome"])
    accessible_with_m6ad = process._n_accessible_sites(m6ad_store, m6ad_state["chromosome"])
    assert accessible_with_m6ad == baseline_accessible, (
        f"Canonical m6AD (value={m6ad_idx}) in damagedBases must be excluded from "
        f"nAccessibleSites; baseline={baseline_accessible}, got={accessible_with_m6ad}"
    )


def test_same_tick_sequential_damage_cascade_visible_to_later_reactions() -> None:
    """DNADamage.m:537-573 & Chromosome.m:2526:
    `evolveState` mutates `this.chromosome` in place after each reaction in
    `randomOrder`. Under high UVB (500.0), 6-4 photoproducts (112, 681, 683)
    created earlier in a tick are immediately vulnerable to Dewar isomerization
    reactions (rate bound 1000.0 -> p = 5e5 >> 1) visited later in the SAME tick,
    yielding Dewar products (113, 682, 684) within a single tick."""
    dewar_product_codes = {113, 682, 684}
    saw_same_tick_dewar = False

    # Over 12 independent seeds with 3 (6-4 -> Dewar) pairs, probability that no
    # 6-4 reaction ever precedes its Dewar reaction in a tick is < 1e-10.
    for seed in range(2010, 2022):
        process = KarrDNADamageProcess({"rng_seed": seed})
        state = _fresh_state(process, uvb=250.0, gamma=0.0, replicated=False)
        update = process.next_update(1.0, state)
        chrom_upd = update.get("chromosome", {})
        if "intrastrandCrossLinks" not in chrom_upd:
            continue
        icl = SparseTriplet.from_state(
            chrom_upd["intrastrandCrossLinks"], shape=process.chromosome_shape
        )
        if any(int(v) in dewar_product_codes for v in icl.values.tolist()):
            saw_same_tick_dewar = True
            break

    assert saw_same_tick_dewar, (
        "Single-tick high-UVB evolution never produced any Dewar isomerization "
        "product (113/682/684) from same-tick 6-4 photoproducts; chromosome state "
        "must update sequentially across reactions inside evolveState"
    )


def test_unreplicated_chromosome_uses_polymerized_strand_count_and_strand_aware_exclusion() -> None:
    """Chromosome.m:545-546 & 592:
    (1) `sampleAccessibleSites` computes `nStrands = max(posStrnds(:, 2))` from
        `polymerizedRegions` (2 for an unreplicated cell, NOT hardcoded 4).
    (2) Existing damage at `(pos, strand=0)` excludes `(pos, strand=0)` only — it
        must NOT block damage at `(pos, strand=1)` (opposite strand)."""
    process = KarrDNADamageProcess({"rng_seed": 2004})
    state = _fresh_state(process, replicated=False)
    dna_length = process.sequence_length_nt

    # Find a genomic index where positive strand has 'T' (so reverse strand 1 has 'A').
    target_pos = int(np.flatnonzero(process._chromosome_positive_sequence == ord("T"))[0])
    # Mark strand 0 damaged at target_pos; strand 1 at target_pos is undamaged 'A'.
    state["chromosome"]["damagedBases"] = SparseTriplet(
        np.array([target_pos], dtype=np.int64),
        np.array([0], dtype=np.int64),
        np.array([286], dtype=np.int64),
        process.chromosome_shape,
    ).to_state()
    store = process._resolve_chromosome_store(state["chromosome"])

    # With nStrands=2 (unreplicated), strand draw 0.6 -> ceil(2 * 0.6) = 2 -> 0-based strand 1.
    # With buggy hardcoded nStrands=4, strand draw 0.6 -> ceil(4 * 0.6) = 3 -> unpolymerized strand 2!
    pos_draw = (target_pos + 0.5) / dna_length
    strand_draw = 0.6
    n_more = 11  # deficit=1 -> max(2*1, 1+10) = 11
    draws = [pos_draw] * n_more + [strand_draw] * n_more + [0.5]
    ledger = KarrLedgerReplayStream(draws, tick_label="unreplicated-strand1")
    process._site_sampling_rng = ledger

    occupied = process._occupied_positions_from_sparse(state["chromosome"])
    try:
        result = process._sample_literal_motif_sites(
            motif="A",
            n_sites=1,
            chromosome_store=store,
            chromosome_state=state["chromosome"],
            occupied_positions=occupied,
        )
    except RuntimeError as exc:
        pytest.fail(
            "Unreplicated chromosome failed to accept (pos, strand=1) in round 1 "
            "(either hardcoded nStrands=4 mapped draw 0.6 to unpolymerized strand 2 "
            f"or strand-agnostic occupied_positions blocked strand 1): {exc}"
        )
    assert result == [(target_pos, 1)], (
        "Unreplicated chromosome must sample from nStrands=2 and allow undamaged "
        f"(pos={target_pos}, strand=1) even when (pos={target_pos}, strand=0) is damaged; "
        f"got {result!r}"
    )
    ledger.assert_fully_consumed()


def test_allocator_present_missing_grant_strictly_blocks_h2o_consuming_reactions() -> None:
    """DNADamage.m:542-545 & @Simulation/evolveState.m:63-70:
    When `substrates_allocated` is wired, H2O-consuming reactions MUST be strictly
    bounded by the allocated H2O grant (both explicit 0.0 AND omitted/missing grant
    in `substrates_allocated['karr_dna_damage']` MUST block H2O consumption rather
    than falling back to raw cytosolic `states['substrates']['H2O']`), while
    non-consumptive UVB dimerization remains unaffected by zero H2O grant."""
    process = KarrDNADamageProcess({"rng_seed": 2005})

    # 1. Explicit zero H2O grant -> zero gamma oxidation events despite huge raw pool.
    state_zero = _fresh_state(process, h2o_pool=1.0e9, h2o_grant=0.0, uvb=0.0, gamma=2.0e3)
    upd_zero = process.next_update(1.0, state_zero)
    assert upd_zero.get("chromosome", {}).get("damage_events_cumulative", []) == []
    assert upd_zero.get("substrates", {}) == {}

    # 2. Allocator dict present for process, H2O grant omitted -> MUST NOT bypass allocator.
    state_missing = _fresh_state(process, h2o_pool=1.0e9, h2o_grant=None, uvb=0.0, gamma=2.0e3)
    upd_missing = process.next_update(1.0, state_missing)
    assert upd_missing.get("chromosome", {}).get("damage_events_cumulative", []) == [], (
        "Allocator-wired state with omitted H2O grant bypassed allocator and read "
        "raw cytosolic H2O pool"
    )
    assert upd_missing.get("substrates", {}) == {}

    # 3. Finite H2O grant = 3 molecules under high gamma -> H2O consumption <= 3.
    state_cap = _fresh_state(process, h2o_pool=1.0e9, h2o_grant=3.0, uvb=0.0, gamma=5.0e3)
    upd_cap = process.next_update(1.0, state_cap)
    h2o_delta = float(upd_cap.get("substrates", {}).get("H2O", 0.0))
    assert -3.0 <= h2o_delta < 0.0

    # 4. Zero H2O grant does NOT block non-consumptive UVB dimerization.
    state_uvb = _fresh_state(process, h2o_pool=1.0e9, h2o_grant=0.0, uvb=200.0, gamma=0.0)
    upd_uvb = process.next_update(1.0, state_uvb)
    assert len(upd_uvb.get("chromosome", {}).get("damage_events_cumulative", [])) > 0
    assert upd_uvb.get("substrates", {}) == {}


def test_shared_serialized_chromosome_rng_port_consumed_and_advanced() -> None:
    """Chromosome.m:539, 2490 & opencell/state/chromosome_store.py (DC-2/dec-007):
    KarrDNADamageProcess must declare `chromosome._shared_rand_stream_state` in
    `ports_schema()['chromosome']`, draw site-sampling randomness from the shared
    serialized `ChromosomeStore.rand_stream()` when validly seeded, and emit the
    advanced int64 shape-(2,) state back in `update['chromosome']`."""
    process = KarrDNADamageProcess({"rng_seed": 2006})
    chrom_schema = process.ports_schema()["chromosome"]
    assert CHROMOSOME_RAND_STREAM_KEY in chrom_schema, (
        f"ports_schema()['chromosome'] must declare {CHROMOSOME_RAND_STREAM_KEY!r}"
    )

    state = _fresh_state(process, uvb=7.474096569667582, gamma=0.0, shared_rng_seed=2000)
    before_rng = state["chromosome"][CHROMOSOME_RAND_STREAM_KEY].copy()
    update = process.next_update(1.0, state)

    chrom_upd = update.get("chromosome", {})
    assert CHROMOSOME_RAND_STREAM_KEY in chrom_upd, (
        f"next_update must write back advanced {CHROMOSOME_RAND_STREAM_KEY!r}"
    )
    after_rng = chrom_upd[CHROMOSOME_RAND_STREAM_KEY]
    assert isinstance(after_rng, np.ndarray)
    assert after_rng.dtype == np.int64 and after_rng.shape == (2,)
    assert int(after_rng[0]) == int(before_rng[0])
    assert int(after_rng[1]) != int(before_rng[1]), (
        "Shared serialized chromosome RNG mcg_state did not advance during active UVB tick"
    )

    # Identical serialized seed produces identical post-tick state; distinct seed diverges.
    process_same = KarrDNADamageProcess({"rng_seed": 2006})
    upd_same = process_same.next_update(
        1.0, _fresh_state(process_same, uvb=7.474096569667582, gamma=0.0, shared_rng_seed=2000)
    )
    assert np.array_equal(upd_same["chromosome"][CHROMOSOME_RAND_STREAM_KEY], after_rng)

    process_diff = KarrDNADamageProcess({"rng_seed": 2006})
    upd_diff = process_diff.next_update(
        1.0, _fresh_state(process_diff, uvb=7.474096569667582, gamma=0.0, shared_rng_seed=4001)
    )
    assert not np.array_equal(upd_diff["chromosome"][CHROMOSOME_RAND_STREAM_KEY], after_rng)


def test_holliday_junctions_and_5p3p_bond_shifts_reflected_in_damaged_sites_accessibility() -> None:
    """DNADamage.m:125-133 & Chromosome.m:1707-1758 (`getDamagedSites` +
    `calcHollidayJunctions3/5`, `calcStrandBreaks3/5`, `calcIntrastrandCrossLinks5`):
    All 7 chromosome damage channels (explicitly including `hollidayJunctions`) are
    wired in `ports_schema()['chromosome']`. Under MATLAB `c.damagedSites =
    getDamagedSites(true, true, true, true, false, true, false)`:
    - 1 `hollidayJunctions` at (p, s) occupies 2 coordinates: (p, s) and (p-1, s).
    - 1 `strandBreaks` at (p, s) occupies 2 coordinates: (p, s) and (p+1, s).
    - 1 `intrastrandCrossLinks` at (p, s=0) occupies 2 coordinates: (p, 0) and (p+1, 0)."""
    process = KarrDNADamageProcess({"rng_seed": 2007})
    chrom_schema = process.ports_schema()["chromosome"]
    for field in _ALL_SEVEN_DAMAGE_FIELDS:
        assert field in chrom_schema, f"Missing chromosome port field {field!r}"

    base_state = _fresh_state(process, replicated=False)
    baseline = process._n_accessible_sites(
        process._resolve_chromosome_store(base_state["chromosome"]),
        base_state["chromosome"],
    )

    # 1. hollidayJunctions at (1000, 0) -> reduces nAccessibleSites by 2 ((1000,0) and (999,0)).
    hj_state = _fresh_state(process, replicated=False)
    hj_state["chromosome"]["hollidayJunctions"] = SparseTriplet(
        np.array([1000], dtype=np.int64),
        np.array([0], dtype=np.int64),
        np.array([1], dtype=np.int64),
        process.chromosome_shape,
    ).to_state()
    hj_accessible = process._n_accessible_sites(
        process._resolve_chromosome_store(hj_state["chromosome"]),
        hj_state["chromosome"],
    )
    assert hj_accessible == pytest.approx(baseline - 2.0, abs=0.0), (
        "Chromosome.m:1749-1755: one hollidayJunctions entry occupies (p, s) and "
        f"(p-1, s) in damagedSites (delta=-2), got delta={hj_accessible - baseline}"
    )

    # 2. strandBreaks at (2000, 0) -> reduces nAccessibleSites by 2 ((2000,0) and (2001,0)).
    sb_state = _fresh_state(process, replicated=False)
    sb_state["chromosome"]["strandBreaks"] = SparseTriplet(
        np.array([2000], dtype=np.int64),
        np.array([0], dtype=np.int64),
        np.array([1], dtype=np.int64),
        process.chromosome_shape,
    ).to_state()
    sb_accessible = process._n_accessible_sites(
        process._resolve_chromosome_store(sb_state["chromosome"]),
        sb_state["chromosome"],
    )
    assert sb_accessible == pytest.approx(baseline - 2.0, abs=0.0), (
        "Chromosome.m:1742-1748: one strandBreaks entry occupies (p, s) and "
        f"(p+1, s) in damagedSites (delta=-2), got delta={sb_accessible - baseline}"
    )

    # 3. intrastrandCrossLinks at (3000, 0) -> reduces nAccessibleSites by 2 ((3000,0) and (3001,0)).
    icl_state = _fresh_state(process, replicated=False)
    icl_state["chromosome"]["intrastrandCrossLinks"] = SparseTriplet(
        np.array([3000], dtype=np.int64),
        np.array([0], dtype=np.int64),
        np.array([128], dtype=np.int64),
        process.chromosome_shape,
    ).to_state()
    icl_accessible = process._n_accessible_sites(
        process._resolve_chromosome_store(icl_state["chromosome"]),
        icl_state["chromosome"],
    )
    assert icl_accessible == pytest.approx(baseline - 2.0, abs=0.0), (
        "Chromosome.m:1734-1740: one intrastrandCrossLinks entry occupies (p, 0) and "
        f"(p+1, 0) in damagedSites (delta=-2), got delta={icl_accessible - baseline}"
    )


def test_composite_wires_pre_allocation_dna_damage_request_step_and_stimulus_substrates() -> None:
    """@Simulation/evolveState.m:28-38, 63-70 & DNADamage_semantic_audit.md
    (DNADAMAGE-S4-02, S5-02, S6-01):
    In `build_karr_chassis_v6`:
    (1) `karr_allocation_step` must depend on a pre-allocation DNADamage request
        step in `flow['karr_allocation_step']` so tick-1 H2O requests are populated
        BEFORE allocation runs (not deferred until after allocation in Process.next_update).
    (2) Initial composite substrates must initialize `UVB_radiation`, `gamma_radiation`,
        and all 8 small-molecule stoichiometry WIDs (including `CSN`)."""
    m1, m2, m3 = km.load_default(), tx.load_default(), tl.load_default()
    engine = build_karr_chassis_v6(m1, m2, m3)

    alloc_deps = {
        path[0] for path in engine.flow.get("karr_allocation_step", []) if path
    }
    dna_damage_req_steps = [
        name for name in alloc_deps if "dna_damage" in name
    ]
    assert dna_damage_req_steps, (
        "build_karr_chassis_v6 has no pre-allocation DNADamage request step in "
        f"flow['karr_allocation_step'] (deps={sorted(alloc_deps)}); tick-1 H2O "
        "allocation for karr_dna_damage is therefore starved at 0.0"
    )

    init_substrates = engine.state.get("substrates", {})
    required_wids = (*_EIGHT_SMALL_MOL_WIDS, "UVB_radiation", "gamma_radiation")
    missing_wids = [wid for wid in required_wids if wid not in init_substrates]
    assert not missing_wids, (
        f"build_karr_chassis_v6 initial substrates missing DNADamage WIDs: {missing_wids}"
    )


def test_cell_mass_projection_conserves_all_eight_dna_damage_small_molecule_species() -> None:
    """Cohort-1 CellMassProjection conservation + DNADamage_flat.mat:
    Every small-molecule reactant/byproduct emitted by DNADamage
    (AD, CO2, CSN, GN, H, H2O, NH3, THY) must have a finite positive molecular weight
    in `CellMassProjection.substrate_mw` matching `DNADamage_flat.mat`, so applying
    any reaction stoichiometry delta (specifically cytosine base loss: -H2O + CSN)
    produces the exact gram substrate mass delta `(MW_CSN - MW_H2O) / N_A`."""
    fx = _load_fixture_payload()
    m1, m2, m3 = km.load_default(), tx.load_default(), tl.load_default()
    proj = CellMassProjection.build(m1, m2, m3)

    missing_mw = [
        wid for wid in _EIGHT_SMALL_MOL_WIDS if proj.substrate_mw.get(wid) is None
    ]
    assert not missing_mw, (
        f"CellMassProjection.substrate_mw is missing DNADamage small-molecule WID(s): "
        f"{missing_mw} (fixture MW[CSN]={fx['substrate_mw']['CSN']})"
    )
    for wid in _EIGHT_SMALL_MOL_WIDS:
        assert proj.substrate_mw[wid] == pytest.approx(fx["substrate_mw"][wid], rel=1e-6)

    # Exact gram-mass delta check for cytosine base loss (-1 H2O, +1 CSN).
    before = {"substrates": {"H2O": 1000.0, "CSN": 0.0}}
    after = {"substrates": {"H2O": 999.0, "CSN": 1.0}}
    delta_g = proj.compute(after).substrate_mass_g - proj.compute(before).substrate_mass_g
    expected_g = (fx["substrate_mw"]["CSN"] - fx["substrate_mw"]["H2O"]) / AVOGADRO
    assert delta_g == pytest.approx(expected_g, rel=1e-9, abs=0.0)


def test_tracked_l22_dna_damage_event_verifier_bundle_provenance_current() -> None:
    """scripts/l22_evidence/dna_damage_event_verifier.py + PROCESS_CATALOG.yaml:
    Verifier contract covers all 8 primary_projection channels (including
    `hollidayJunctions.delta_nnz`) and all 4 overlay-hash provenance fields, AND
    the tracked `DNADamage/latest_event/sweep_provenance.json` must bind current
    source hashes (including Cohort-1 `cell_mass_module`, `karr_observability_step_module`,
    `chromosome_store_module`, and `l2_replay_common_module`) so the mechanical
    evidence row scores PASS with zero STALE_SWEEP_PROVENANCE reasons."""
    assert "hollidayJunctions.delta_nnz" in verifier.PRIMARY_PROJECTION
    assert len(verifier.PRIMARY_PROJECTION) == 8
    assert len(verifier.REQUIRED_OVERLAY_HASH_FIELDS) == 4

    row = evidence_gen.build_process_row(
        evidence_gen.cat.in_scope_processes()["DNADamage"],
        evidence_schema.BUNDLE_ROOT,
    )
    assert row["mechanical_verdict"] == evidence_schema.STATUS_PASS, (
        f"DNADamage tracked L2.2 event bundle is not PASS: {row['reasons']}"
    )
    assert row["green"] is True
    assert row["reasons"] == []
