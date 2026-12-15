"""Tranche-5 RNADecay source-derived RED regression contract.

Independent primary-source contract derived directly from MATLAB sources and
canonical fixtures (never from derived summaries or L2 oracle traces):

- MATLAB process:
    ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/RNADecay.m``
    - ``calcResourceRequirements_Current`` (lines 282-294)
    - ``evolveState`` (lines 297-382)
- MATLAB state & KB helpers:
    - ``MoleculeCountState.m`` (line 75: ``decayRates = log(2) ./ halfLives``)
    - ``FitConstants.m`` (lines 1516, 1520: ``intergenicIndexs`` & ``damagedIndexs``
      have ``decayRates = realmax``, i.e. ``halfLives = log(2) / realmax``)
    - ``Rna.m`` (lines 149-163, 211-225: 8 RNA form blocks totaling 2,428 rows)
    - ``Transcript.m`` (lines 157-166: ``abortedTranscripts`` -> ``abortedSequences``)
    - ``ssRNA.m`` (lines 196-209: ``computeBaseCount`` & ``computeDecayReaction``)
- Primary fixture:
    ``data/karr_fixtures/per_process/RNADecay_flat.mat``
- Audit & baseline references:
    ``docs/phase_f/audits/RNADecay_semantic_audit.md``
    ``docs/phase_f/pre_l25/PRE_L25_HONESTY_BASELINE.yaml`` (``RDECAY-DEVIATIONS``)

Covers:
1. Exact MATLAB ``calcResourceRequirements_Current`` (``RNADecay.m:282-294``):
   deterministic ``max(0, -decayReactions' * (min(1, decayRates) .* RNAs))``
   plus aborted-transcript water term, ribonuclease R zero-gate, zero-RNA
   no-fixture-fallback, and instant-decay intergenic/damaged half-lives.
2. Dedicated pre-allocation ``RequestCalculatorRNADecay`` + same-tick
   request -> allocation -> ``KarrRNADecayEvolutionStep`` ordering in both
   ``build_karr_chassis_v5`` and ``build_karr_chassis_v6`` (``RNADECAY-S6-02``,
   ``RNADECAY-S6-03``), eliminating the 1-tick request lag.
3. Full stoichiometry & gating (``RNADecay.m:303-380``): ribonuclease R gating,
   aborted-transcript sequential hydrolysis, Poisson ``min(1e6, decayRates*dt)*RNAs``
   clipped to counts, stochastic-rounded peptidyl-tRNA hydrolase capacity +
   aminoacylated-tRNA weighted gating, allocated-H2O strict water gating,
   full 36-product ``decayReactions`` emission, and Design-A class parity.
4. Live Vivarium ``Engine`` accumulate updaters (no ``"set"`` clobbering and no
   duplicate-WID cross-form overwrites), no protein dual-writer regressions,
   Cohort-1 ``CellMassProjection`` 0.0 Da conservation, and 35-path PM capture
   + ``scripts/l22_evidence/schema.py`` immutability relative to ``61a975ae``.
"""

from __future__ import annotations

import copy
import hashlib
import inspect
import json
import math
import sys
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat
from vivarium.core.engine import Engine
from vivarium.core.process import Step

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

import opencell  # noqa: E402
import opencell.vivarium.karr_request_calculators as req_calc_mod  # noqa: E402
import opencell.vivarium.karr_rna_decay as rna_decay_mod  # noqa: E402
from opencell.analysis.cell_mass import AVOGADRO, CellMassProjection  # noqa: E402
from opencell.m1 import karr_metabolism as km  # noqa: E402
from opencell.m2 import transcription as tx  # noqa: E402
from opencell.m3 import translation as tl  # noqa: E402
from opencell.vivarium.karr_composite import (  # noqa: E402
    build_karr_chassis_v5,
    build_karr_chassis_v6,
)
from opencell.vivarium.karr_rna_decay import RnaDecayLightProcess  # noqa: E402
from opencell.vivarium.protein_state import MIGRATED_WIDS  # noqa: E402

for _mod in (
    opencell,
    rna_decay_mod,
    req_calc_mod,
    sys.modules[build_karr_chassis_v6.__module__],
    sys.modules[CellMassProjection.__module__],
):
    assert Path(_mod.__file__).resolve().is_relative_to(_REPO_ROOT), (
        f"wrong worktree import: {_mod.__file__} is outside {_REPO_ROOT}"
    )

_PROC_KEY = RnaDecayLightProcess.name
_FIXTURE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "RNADecay_flat.mat"
_LN2 = math.log(2.0)

# Frozen SHA256 of scripts/l22_evidence/schema.py at base commit 61a975ae.
_SCHEMA_PY_SHA256_AT_61A975AE = (
    "b89cc2e25cf690498967d973a0650f1eb219fa4f225fc654dabf08326029ba18"
)

# Exact 35-path ProteinModification capture contract (Cohort-1 / PM codec + mass).
_PM_REQUIRED_35_PATHS = (
    "tests/vivarium/l2_2_design_a_runner.py",
    "tests/vivarium/_l2_2_design_a_runner_helpers.py",
    "tests/vivarium/_l2_2_design_a_projections.py",
    "opencell/vivarium/__init__.py",
    "tests/vivarium/l2_replay_common.py",
    "scripts/l22_evidence/schema.py",
    "opencell/vivarium/protein_state.py",
    "opencell/util/mcg16807_state_codec.py",
    "opencell/vivarium/karr_protein_modification.py",
    "data/karr_fixtures/per_process/ProteinModification_flat.mat",
    "data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat",
    "data/karr_fixtures/per_process/ProteinTranslocation_flat.mat",
    "data/karr_fixtures/per_process/TerminalOrganelleAssembly_flat.mat",
    "opencell/analysis/cell_mass.py",
    "opencell/vivarium/karr_observability_step.py",
    "opencell/vivarium/karr_protein_activation.py",
    "opencell/m1/karr_metabolism.py",
    "opencell/m2/transcription.py",
    "opencell/m3/translation.py",
    "opencell/data/__init__.py",
    "opencell/data/substrate_mass_classes.py",
    "data/karr_fixtures/parameters.json",
    "data/karr_fixtures/karr_native_m3_vocab.json",
    *(
        f"data/karr_fixtures/karr_native_m{model}.{suffix}"
        for model in (1, 2, 3)
        for suffix in ("json", "npz")
    ),
    *(
        f"data/karr_fixtures/per_process/{name}_flat.mat"
        for name in (
            "Rna",
            "ProteinMonomer",
            "ProteinComplex",
            "ProteinActivation",
            "ProteinProcessingI",
            "ProteinProcessingII",
        )
    ),
)
assert len(_PM_REQUIRED_35_PATHS) == 35


def _str_tuple(raw: Any) -> tuple[str, ...]:
    out: list[str] = []
    for item in np.asarray(raw, dtype=object).ravel():
        val: Any = item
        while isinstance(val, np.ndarray):
            if val.size == 0:
                val = ""
                break
            val = val.flat[0]
        out.append(str(val))
    return tuple(out)


def _int_vec(raw: Any) -> np.ndarray:
    return np.asarray(raw, dtype=np.int64).reshape(-1)


@dataclass(frozen=True)
class _RNADecayFixtureSpec:
    rna_wids: tuple[str, ...]
    substrate_wids: tuple[str, ...]
    enzyme_wids: tuple[str, ...]
    decay_reactions: np.ndarray  # shape (2428, 39)
    half_lives: np.ndarray  # shape (2428,)
    decay_rates: np.ndarray  # MATLAB MoleculeCountState.m:75 -> log(2) / halfLives
    rna_mw: np.ndarray  # shape (2428,)
    initial_rnas: np.ndarray  # shape (2428,)
    initial_enzymes: np.ndarray  # shape (2,)
    form_indices: dict[str, np.ndarray]  # 0-based indices per Rna.m form
    idx_water: int
    idx_hydrogen: int
    idx_nmps: np.ndarray  # [AMP, CMP, GMP, UMP] 0-based
    idx_rnase_r: int
    idx_peptidyl_hydrolase: int
    peptidyl_specific_rate: float
    step_size_sec: float
    tu_sequences: tuple[str, ...]
    tu_lengths: np.ndarray
    produced_substrate_indices: tuple[int, ...]
    zero_substrate_indices: tuple[int, ...]


@cache
def _fixture_spec() -> _RNADecayFixtureSpec:
    fx = loadmat(str(_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)["data"].fixture
    states = {
        getattr(st, "x_class_", ""): st for st in np.asarray(fx.states, dtype=object).ravel()
    }
    rna_st = states["edu.stanford.covert.cell.sim.state.Rna"]
    tr_st = states["edu.stanford.covert.cell.sim.state.Transcript"]

    rna_wids = _str_tuple(rna_st.wholeCellModelIDs)
    substrate_wids = _str_tuple(fx.substrateWholeCellModelIDs)
    enzyme_wids = _str_tuple(fx.enzymeWholeCellModelIDs)
    decay_reactions = np.asarray(fx.decayReactions, dtype=np.int64)
    if decay_reactions.shape == (len(substrate_wids), len(rna_wids)):
        decay_reactions = decay_reactions.T
    assert decay_reactions.shape == (len(rna_wids), len(substrate_wids))

    half_lives = np.asarray(rna_st.halfLives, dtype=np.float64).reshape(-1)
    # MoleculeCountState.m:75: decayRates = log(2) ./ halfLives
    with np.errstate(divide="ignore", invalid="ignore"):
        decay_rates = np.where(half_lives == 0.0, np.inf, _LN2 / half_lives)
    decay_rates = np.where(np.isinf(half_lives), 0.0, decay_rates)

    form_indices = {
        "nascent": _int_vec(rna_st.nascentIndexs) - 1,
        "processed": _int_vec(rna_st.processedIndexs) - 1,
        "intergenic": _int_vec(rna_st.intergenicIndexs) - 1,
        "mature": _int_vec(rna_st.matureIndexs) - 1,
        "bound": _int_vec(rna_st.boundIndexs) - 1,
        "misfolded": _int_vec(rna_st.misfoldedIndexs) - 1,
        "damaged": _int_vec(rna_st.damagedIndexs) - 1,
        "aminoacylated": _int_vec(rna_st.aminoacylatedIndexs) - 1,
    }

    produced = tuple(
        int(j) for j in range(len(substrate_wids)) if np.any(decay_reactions[:, j] > 0)
    )
    zeros = tuple(
        int(j) for j in range(len(substrate_wids)) if np.all(decay_reactions[:, j] == 0)
    )

    return _RNADecayFixtureSpec(
        rna_wids=rna_wids,
        substrate_wids=substrate_wids,
        enzyme_wids=enzyme_wids,
        decay_reactions=decay_reactions,
        half_lives=half_lives,
        decay_rates=decay_rates,
        rna_mw=np.asarray(rna_st.molecularWeights, dtype=np.float64).reshape(-1),
        initial_rnas=np.asarray(fx.RNAs, dtype=np.int64).reshape(-1),
        initial_enzymes=np.asarray(fx.enzymes, dtype=np.int64).reshape(-1),
        form_indices=form_indices,
        idx_water=int(fx.substrateIndexs_water) - 1,
        idx_hydrogen=int(fx.substrateIndexs_hydrogen) - 1,
        idx_nmps=_int_vec(fx.substrateIndexs_nmps) - 1,
        idx_rnase_r=int(fx.enzymeIndexs_ribonucleaseR) - 1,
        idx_peptidyl_hydrolase=int(fx.enzymeIndexs_peptidylTRNAHydrolase) - 1,
        peptidyl_specific_rate=float(fx.peptidylTRNAHydrolaseSpecificRate),
        step_size_sec=float(fx.stepSizeSec),
        tu_sequences=_str_tuple(tr_st.transcriptionUnitSequences),
        tu_lengths=_int_vec(tr_st.transcriptionUnitLengths),
        produced_substrate_indices=produced,
        zero_substrate_indices=zeros,
    )


def _matlab_calc_resource_requirements(
    spec: _RNADecayFixtureSpec,
    *,
    rnas: np.ndarray,
    rnase_r: float,
    aborted_transcripts: list[list[int]] | None = None,
) -> np.ndarray:
    """Exact MATLAB RNADecay.m:282-294 calcResourceRequirements_Current."""
    if float(rnase_r) == 0.0:
        return np.zeros(len(spec.substrate_wids), dtype=np.float64)
    rate_capped = np.minimum(1.0, spec.decay_rates)
    result = np.maximum(
        0.0,
        -(spec.decay_reactions.T.astype(np.float64) @ (rate_capped * rnas.astype(np.float64))),
    )
    if aborted_transcripts:
        extra_water = sum(int(row[1]) - 1 for row in aborted_transcripts)
        result[spec.idx_water] += float(extra_water)
    return result


def _matlab_aborted_substrate_cost(
    spec: _RNADecayFixtureSpec,
    tu_idx_1based: int,
    length: int,
) -> np.ndarray:
    """Exact MATLAB ssRNA.computeDecayReaction(computeBaseCount(...)) (ssRNA.m:196-209)."""
    seq = spec.tu_sequences[int(tu_idx_1based) - 1][: int(length)]
    cost = np.zeros(len(spec.substrate_wids), dtype=np.int64)
    cost[spec.idx_nmps[0]] = seq.count("A")
    cost[spec.idx_nmps[1]] = seq.count("C")
    cost[spec.idx_nmps[2]] = seq.count("G")
    cost[spec.idx_nmps[3]] = seq.count("U")
    hydro = max(0, len(seq) - 1)
    cost[spec.idx_water] -= hydro
    cost[spec.idx_hydrogen] += hydro
    return cost


def _build_slot_state(
    spec: _RNADecayFixtureSpec,
    *,
    rnas: np.ndarray,
    rnase_r: float = 15.0,
    peptidyl_hydrolase: float = 15.0,
    water_allocated: float = 10_000_000.0,
    global_water: float = 10_000_000.0,
    aborted_transcripts: list[list[int]] | None = None,
) -> dict[str, Any]:
    """Build a complete 2,428-row slot-vector + enzyme/substrate/transcript state."""
    rnase_wid = spec.enzyme_wids[spec.idx_rnase_r]
    pth_wid = spec.enzyme_wids[spec.idx_peptidyl_hydrolase]
    water_wid = spec.substrate_wids[spec.idx_water]

    subs_global = {wid: 0.0 for wid in spec.substrate_wids}
    subs_global[water_wid] = float(global_water)

    return {
        "_l2_rna_slot_counts": np.asarray(rnas, dtype=np.float64).copy(),
        "_l2_rna_slot_wids": tuple(spec.rna_wids),
        "rna": {
            "counts": {},
            "modified_counts": {},
            "aminoacylated_counts": {},
            "bound_counts": {},
            "misfolded_counts": {},
            "damaged_counts": {},
        },
        "enzymes": {rnase_wid: float(rnase_r), pth_wid: float(peptidyl_hydrolase)},
        "protein": {"counts": {rnase_wid: float(rnase_r), pth_wid: float(peptidyl_hydrolase)}},
        "boundEnzymes": {rnase_wid: 0.0, pth_wid: 0.0},
        "substrates": subs_global,
        "substrates_allocated": {_PROC_KEY: {water_wid: float(water_allocated)}},
        "requests": {_PROC_KEY: {water_wid: 0.0}},
        "transcripts": {
            "abortedTranscripts": [] if aborted_transcripts is None else copy.deepcopy(aborted_transcripts),
        },
    }


def _substrate_delta_vec(spec: _RNADecayFixtureSpec, update: dict[str, Any]) -> np.ndarray:
    deltas = update.get("substrates", {})
    return np.asarray([float(deltas.get(wid, 0.0)) for wid in spec.substrate_wids], dtype=np.float64)


def _extract_req_h2o(req_out: Any, spec: _RNADecayFixtureSpec) -> float:
    """Normalize dict/array output from calc_resource_requirements_current."""
    water_wid = spec.substrate_wids[spec.idx_water]
    if isinstance(req_out, dict):
        if _PROC_KEY in req_out and isinstance(req_out[_PROC_KEY], dict):
            return float(req_out[_PROC_KEY].get(water_wid, 0.0))
        return float(req_out.get(water_wid, 0.0))
    arr = np.asarray(req_out, dtype=np.float64).reshape(-1)
    assert arr.size == len(spec.substrate_wids)
    return float(arr[spec.idx_water])


def _extract_req_vec(req_out: Any, spec: _RNADecayFixtureSpec) -> np.ndarray:
    if isinstance(req_out, dict):
        mapping = req_out.get(_PROC_KEY, req_out)
        return np.asarray(
            [float(mapping.get(wid, 0.0)) for wid in spec.substrate_wids], dtype=np.float64
        )
    arr = np.asarray(req_out, dtype=np.float64).reshape(-1)
    assert arr.size == len(spec.substrate_wids)
    return arr


@pytest.fixture(scope="module")
def mass_and_chassis_bundle() -> dict[str, Any]:
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()
    proj = CellMassProjection.build(m1, m2, m3)
    v5 = build_karr_chassis_v5(m1, m2, m3, time_step_s=1.0, emit_step_s=1.0)
    v6 = build_karr_chassis_v6(m1, m2, m3, time_step_s=1.0, emit_step_s=1.0)
    return {"m1": m1, "m2": m2, "m3": m3, "proj": proj, "v5": v5, "v6": v6}


# ===========================================================================
# 1. Exact MATLAB calcResourceRequirements_Current (RNADecay.m:282-294)
# ===========================================================================


def test_calc_resource_requirements_exact_deterministic_formula() -> None:
    """RNADecay.m:282-294: exact deterministic H2O demand across all RNA forms,
    including instant-decay intergenic/damaged RNAs (halfLives = log(2)/realmax)
    and infinite-half-life bound RNAs (zero demand), with zero RNG consumption."""
    spec = _fixture_spec()
    proc_a = RnaDecayLightProcess({"rng_seed": 0})
    proc_b = RnaDecayLightProcess({"rng_seed": 42})

    assert hasattr(proc_a, "calc_resource_requirements_current"), (
        "RNADECAY-S4-03 / S6-02: RnaDecayLightProcess must expose deterministic "
        "calc_resource_requirements_current(states) implementing RNADecay.m:282-294"
    )

    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    # Mix finite-half-life mature & aminoacylated, instant-decay intergenic & damaged,
    # and infinite-half-life bound RNAs.
    rnas[spec.form_indices["mature"][0]] = 5
    rnas[spec.form_indices["aminoacylated"][6]] = 7
    rnas[spec.form_indices["intergenic"][0]] = 3
    rnas[spec.form_indices["intergenic"][1]] = 2
    rnas[spec.form_indices["damaged"][0]] = 4
    rnas[spec.form_indices["bound"][0]] = 100  # halfLife=Inf -> must contribute 0.0

    state = _build_slot_state(spec, rnas=rnas, rnase_r=15.0, peptidyl_hydrolase=15.0)
    expected_vec = _matlab_calc_resource_requirements(spec, rnas=rnas, rnase_r=15.0)

    # Confirm intergenic + damaged actually dominate the deterministic request (not zeroed).
    intergenic_h2o = float(
        -spec.decay_reactions[spec.form_indices["intergenic"][0], spec.idx_water] * 3
        - spec.decay_reactions[spec.form_indices["intergenic"][1], spec.idx_water] * 2
    )
    damaged_h2o = float(
        -spec.decay_reactions[spec.form_indices["damaged"][0], spec.idx_water] * 4
    )
    assert expected_vec[spec.idx_water] > intergenic_h2o + damaged_h2o > 0.0

    rng_state_before = copy.deepcopy(proc_a._rng.get_state()) if hasattr(proc_a._rng, "get_state") else None
    req_a1 = _extract_req_vec(proc_a.calc_resource_requirements_current(state), spec)
    req_a2 = _extract_req_vec(proc_a.calc_resource_requirements_current(state), spec)
    req_b = _extract_req_vec(proc_b.calc_resource_requirements_current(state), spec)

    np.testing.assert_allclose(req_a1, expected_vec, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(req_a1, req_a2)
    np.testing.assert_array_equal(req_a1, req_b)

    # Non-water substrate requests must be strictly 0.0.
    non_water = np.delete(req_a1, spec.idx_water)
    np.testing.assert_array_equal(non_water, np.zeros_like(non_water))

    # Deterministic request calculation must NOT advance RNG state.
    if rng_state_before is not None and hasattr(proc_a._rng, "get_state"):
        rng_state_after = proc_a._rng.get_state()
        if isinstance(rng_state_before, tuple):
            assert rng_state_before[0] == rng_state_after[0]
            assert np.array_equal(rng_state_before[1], rng_state_after[1])
            assert rng_state_before[2:] == rng_state_after[2:]
        else:
            assert rng_state_before == rng_state_after


def test_calc_resource_requirements_zero_when_ribonuclease_r_absent_or_rna_empty() -> None:
    """RNADecay.m:283-286: MG_104_MONOMER == 0 returns zeros(size(substrates));
    empty live RNA pool returns 0 (never falls back to fixture counts)."""
    spec = _fixture_spec()
    proc = RnaDecayLightProcess({"rng_seed": 0})
    assert hasattr(proc, "calc_resource_requirements_current")

    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas[spec.form_indices["intergenic"][1]] = 5
    rnas[spec.form_indices["damaged"][0]] = 5

    # Subcase A: ribonuclease R == 0 -> strictly 0 even with RNAs + abortedTranscripts + MG_083 > 0.
    state_no_rnase = _build_slot_state(
        spec,
        rnas=rnas,
        rnase_r=0.0,
        peptidyl_hydrolase=15.0,
        aborted_transcripts=[[1, 50], [2, 80]],
    )
    req_no_rnase = _extract_req_vec(proc.calc_resource_requirements_current(state_no_rnase), spec)
    np.testing.assert_array_equal(req_no_rnase, np.zeros(len(spec.substrate_wids)))

    # Subcase B: live RNAs == 0 and no abortedTranscripts -> strictly 0 (no fixture fallback).
    state_empty = _build_slot_state(
        spec,
        rnas=np.zeros(len(spec.rna_wids), dtype=np.int64),
        rnase_r=15.0,
        peptidyl_hydrolase=15.0,
        aborted_transcripts=[],
    )
    req_empty = _extract_req_vec(proc.calc_resource_requirements_current(state_empty), spec)
    np.testing.assert_array_equal(req_empty, np.zeros(len(spec.substrate_wids)))


def test_calc_resource_requirements_includes_aborted_transcripts_water_term() -> None:
    """RNADecay.m:289-293: abortedTranscripts adds sum(abortedTranscripts(:, 2) - 1) to H2O."""
    spec = _fixture_spec()
    proc = RnaDecayLightProcess({"rng_seed": 0})
    assert hasattr(proc, "calc_resource_requirements_current")

    aborted = [[1, 50], [2, 120]]
    expected_aborted_water = float((50 - 1) + (120 - 1))

    # Aborted transcripts alone (zero free RNAs).
    state_aborted_only = _build_slot_state(
        spec,
        rnas=np.zeros(len(spec.rna_wids), dtype=np.int64),
        rnase_r=15.0,
        aborted_transcripts=aborted,
    )
    h2o_only = _extract_req_h2o(proc.calc_resource_requirements_current(state_aborted_only), spec)
    assert h2o_only == pytest.approx(expected_aborted_water, rel=1e-12, abs=1e-12)

    # Combined with live free RNAs.
    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas[spec.form_indices["intergenic"][1]] = 2
    rnas[spec.form_indices["mature"][0]] = 10
    state_combined = _build_slot_state(
        spec,
        rnas=rnas,
        rnase_r=15.0,
        aborted_transcripts=aborted,
    )
    expected_combined = _matlab_calc_resource_requirements(
        spec, rnas=rnas, rnase_r=15.0, aborted_transcripts=aborted
    )
    actual_combined = _extract_req_vec(proc.calc_resource_requirements_current(state_combined), spec)
    np.testing.assert_allclose(actual_combined, expected_combined, rtol=1e-12, atol=1e-12)


# ===========================================================================
# 2. Dedicated RequestCalculatorRNADecay + Same-Tick Ordering (S6-02, S6-03)
# ===========================================================================


def test_request_calculator_rna_decay_exists_and_matches_matlab_formula() -> None:
    """RNADECAY-S6-02: RequestCalculatorRNADecay must live in karr_request_calculators.py,
    subclass Step, survive Vivarium's timestep=0.0 Step invocation, and emit exact
    MATLAB calcResourceRequirements_Current into requests['karr_rna_decay']['H2O']."""
    spec = _fixture_spec()
    assert hasattr(req_calc_mod, "RequestCalculatorRNADecay"), (
        "RNADECAY-S6-02: opencell.vivarium.karr_request_calculators must export "
        "RequestCalculatorRNADecay"
    )
    calc_cls = req_calc_mod.RequestCalculatorRNADecay
    assert issubclass(calc_cls, Step)

    proc = RnaDecayLightProcess({"rng_seed": 7})
    calc = calc_cls({"rna_decay_proc": proc})

    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas[spec.form_indices["intergenic"][1]] = 3
    rnas[spec.form_indices["mature"][0]] = 8
    aborted = [[1, 30]]
    state = _build_slot_state(
        spec, rnas=rnas, rnase_r=15.0, aborted_transcripts=aborted
    )
    expected_h2o = float(
        _matlab_calc_resource_requirements(
            spec, rnas=rnas, rnase_r=15.0, aborted_transcripts=aborted
        )[spec.idx_water]
    )

    # Vivarium calls Steps with timestep=0.0 between process cycles -> must not collapse to 0.
    upd_dt0 = calc.next_update(0.0, state)
    upd_dt1 = calc.next_update(1.0, state)
    assert set(upd_dt0.keys()) == {"requests"}
    assert set(upd_dt1.keys()) == {"requests"}
    assert upd_dt0["requests"][_PROC_KEY]["H2O"] == pytest.approx(expected_h2o, rel=1e-12, abs=1e-12)
    assert upd_dt1["requests"][_PROC_KEY]["H2O"] == pytest.approx(expected_h2o, rel=1e-12, abs=1e-12)

    # Zero ribonuclease R -> 0.0 request.
    state_no_rnase = _build_slot_state(spec, rnas=rnas, rnase_r=0.0, aborted_transcripts=aborted)
    upd_zero = calc.next_update(0.0, state_no_rnase)
    assert upd_zero["requests"][_PROC_KEY]["H2O"] == 0.0


def test_evolution_step_exists_and_executes_post_allocation_without_inline_requests() -> None:
    """RNADECAY-S6-02 / S6-03: KarrRNADecayEvolutionStep must exist in karr_rna_decay.py,
    subclass Step, and execute post-allocation decay without inline stochastic request emission."""
    spec = _fixture_spec()
    assert hasattr(rna_decay_mod, "KarrRNADecayEvolutionStep"), (
        "RNADECAY-S6-03: opencell.vivarium.karr_rna_decay must export KarrRNADecayEvolutionStep"
    )
    evo_cls = rna_decay_mod.KarrRNADecayEvolutionStep
    assert issubclass(evo_cls, Step)

    # Instantiate either standalone or wrapping a process depending on constructor contract.
    sig = inspect.signature(evo_cls.__init__)
    params = getattr(evo_cls, "defaults", {}) or {}
    if "rna_decay_process" in params:
        evo = evo_cls({"rna_decay_process": RnaDecayLightProcess({"rng_seed": 3})})
    elif "rna_decay_proc" in params:
        evo = evo_cls({"rna_decay_proc": RnaDecayLightProcess({"rng_seed": 3})})
    else:
        del sig
        evo = evo_cls({"rng_seed": 3})

    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    inter_row = int(spec.form_indices["intergenic"][1])
    rnas[inter_row] = 2
    water_need = float(-spec.decay_reactions[inter_row, spec.idx_water] * 2)
    state = _build_slot_state(spec, rnas=rnas, rnase_r=15.0, water_allocated=water_need + 100.0)
    if "phase" in evo.ports_schema():
        state["phase"] = {"request_ready": True}

    upd = evo.next_update(1.0, state)
    assert "requests" not in upd, (
        "Post-allocation KarrRNADecayEvolutionStep must not emit inline stochastic requests"
    )
    assert upd.get("substrates", {}).get("H2O", 0.0) == pytest.approx(-water_need)


@pytest.mark.parametrize("chassis_version", ["v5", "v6"])
def test_chassis_v5_and_v6_wire_request_calculator_before_allocation_and_evolution_after(
    chassis_version: str,
    mass_and_chassis_bundle: dict[str, Any],
) -> None:
    """RNADECAY-S6-02 / S6-03: Both chassis_v5 and chassis_v6 MUST wire
    RequestCalculatorRNADecay BEFORE karr_allocation_step -> KarrRNADecayEvolutionStep
    AFTER karr_allocation_step, with live enzyme/RNA/substrate/allocated topologies."""
    assert hasattr(req_calc_mod, "RequestCalculatorRNADecay"), (
        "Missing RequestCalculatorRNADecay in karr_request_calculators.py"
    )
    assert hasattr(rna_decay_mod, "KarrRNADecayEvolutionStep"), (
        "Missing KarrRNADecayEvolutionStep in karr_rna_decay.py"
    )
    calc_cls = req_calc_mod.RequestCalculatorRNADecay
    evo_cls = rna_decay_mod.KarrRNADecayEvolutionStep

    obj = mass_and_chassis_bundle[chassis_version]
    steps = obj.steps if hasattr(obj, "steps") else obj["steps"]
    processes = obj.processes if hasattr(obj, "processes") else obj["processes"]
    flow = obj.flow if hasattr(obj, "flow") else obj["flow"]
    topology = obj.topology if hasattr(obj, "topology") else obj["topology"]

    # 1. Allocator enrolls karr_rna_decay for H2O.
    alloc_step = steps["karr_allocation_step"]
    consumers = dict(alloc_step.parameters["consumer_processes"])
    assert consumers.get(_PROC_KEY) == ["H2O"], (
        f"{chassis_version}: karr_allocation_step must enroll {_PROC_KEY!r} for ['H2O'], "
        f"got {consumers.get(_PROC_KEY)!r}"
    )

    # 2. RequestCalculatorRNADecay exists in steps and precedes karr_allocation_step in flow.
    req_keys = [k for k, v in steps.items() if isinstance(v, calc_cls)]
    assert len(req_keys) == 1, (
        f"{chassis_version}: expected exactly 1 RequestCalculatorRNADecay step, found {req_keys}"
    )
    req_key = req_keys[0]
    alloc_deps = {tuple(dep) for dep in flow.get("karr_allocation_step", [])}
    assert (req_key,) in alloc_deps, (
        f"{chassis_version}: flow['karr_allocation_step'] must depend on ({req_key!r},)"
    )

    # 3. KarrRNADecayEvolutionStep runs AFTER karr_allocation_step in flow.
    evo_keys = [
        k for k, v in {**steps, **processes}.items() if isinstance(v, evo_cls)
    ]
    assert len(evo_keys) == 1, (
        f"{chassis_version}: expected exactly 1 KarrRNADecayEvolutionStep, found {evo_keys}"
    )
    evo_key = evo_keys[0]
    evo_deps = {tuple(dep) for dep in flow.get(evo_key, [])}
    assert ("karr_allocation_step",) in evo_deps, (
        f"{chassis_version}: flow[{evo_key!r}] must depend on ('karr_allocation_step',)"
    )

    # 4. Live topologies: enzyme access + rna + substrates + substrates_allocated wired live,
    #    and evolution step does NOT write inline requests into live ('requests',).
    req_topo = topology[req_key]
    evo_topo = topology[evo_key]
    assert req_topo.get("requests") == ("requests",)
    assert req_topo.get("rna") == ("rna",)
    assert (
        req_topo.get("protein") == ("protein",)
        or req_topo.get("enzymes") in {("protein", "counts"), ("enzymes",)}
    ), f"{chassis_version}: {req_key} must read live ribonuclease R from protein/enzymes store"

    assert evo_topo.get("rna") == ("rna",)
    assert evo_topo.get("substrates") == ("substrates",)
    assert evo_topo.get("substrates_allocated") == ("substrates_allocated",)
    assert evo_topo.get("requests") != ("requests",), (
        f"{chassis_version}: evolution step {evo_key} must not emit inline requests to ('requests',)"
    )
    assert (
        evo_topo.get("protein") == ("protein",)
        or evo_topo.get("enzymes") in {("protein", "counts"), ("enzymes",)}
    ), f"{chassis_version}: {evo_key} must read live enzymes from protein/enzymes store"


def test_live_engine_same_tick_request_allocation_evolution_no_1tick_lag(
    mass_and_chassis_bundle: dict[str, Any],
) -> None:
    """RNADECAY-S6-03: Real Vivarium Engine slice from chassis_v6 MUST complete
    request -> allocation -> decay on TICK 1 (zero 1-tick lag), and obey
    strict zero-grant H2O gating on the same slice."""
    spec = _fixture_spec()
    assert hasattr(req_calc_mod, "RequestCalculatorRNADecay")
    assert hasattr(rna_decay_mod, "KarrRNADecayEvolutionStep")
    calc_cls = req_calc_mod.RequestCalculatorRNADecay
    evo_cls = rna_decay_mod.KarrRNADecayEvolutionStep

    v6 = mass_and_chassis_bundle["v6"]
    steps = v6["steps"]
    processes = v6["processes"]
    flow = v6["flow"]
    topology = v6["topology"]

    req_key = next(k for k, v in steps.items() if isinstance(v, calc_cls))
    evo_key = next(k for k, v in {**steps, **processes}.items() if isinstance(v, evo_cls))

    from opencell.vivarium.karr_allocation_step import KarrAllocationStep

    alloc_slice = KarrAllocationStep(
        {
            "consumer_processes": [(_PROC_KEY, ["H2O"])],
            "substrate_wids": ["H2O"],
        }
    )

    slice_processes: dict[str, Any] = {}
    slice_steps: dict[str, Any] = {
        req_key: steps[req_key],
        "karr_allocation_step": alloc_slice,
    }
    slice_flow: dict[str, list[tuple[str, ...]]] = {
        req_key: [],
        "karr_allocation_step": [(req_key,)],
        evo_key: [("karr_allocation_step",)],
    }
    slice_topo: dict[str, Any] = {
        req_key: copy.deepcopy(topology[req_key]),
        "karr_allocation_step": copy.deepcopy(topology["karr_allocation_step"]),
        evo_key: copy.deepcopy(topology[evo_key]),
    }

    if evo_key in steps:
        slice_steps[evo_key] = steps[evo_key]
    else:
        slice_processes[evo_key] = processes[evo_key]

    # Include any RNADecay phase-arming request Process registered in chassis_v6.
    for pname, proc in processes.items():
        if "rna_decay" in pname and pname != evo_key:
            slice_processes[pname] = proc
            slice_topo[pname] = copy.deepcopy(topology[pname])
            if pname in flow:
                slice_flow[pname] = []

    inter_row = int(spec.form_indices["intergenic"][1])  # 1-based row 684 -> H2O need = 201
    inter_key = f"intergenic::{inter_row + 1}"
    water_per_decay = float(-spec.decay_reactions[inter_row, spec.idx_water])
    assert water_per_decay > 0.0
    rnase_wid = spec.enzyme_wids[spec.idx_rnase_r]
    pth_wid = spec.enzyme_wids[spec.idx_peptidyl_hydrolase]

    def _run_one_tick(initial_h2o: float) -> dict[str, Any]:
        init_state: dict[str, Any] = {
            "rna": {
                "counts": {inter_key: 2.0},
                "modified_counts": {},
                "aminoacylated_counts": {},
            },
            "protein": {"counts": {rnase_wid: 15.0, pth_wid: 15.0}},
            "substrates": {wid: 0.0 for wid in spec.substrate_wids},
            "requests": {_PROC_KEY: {"H2O": 0.0}},
            "substrates_allocated": {_PROC_KEY: {"H2O": 0.0}},
        }
        init_state["substrates"]["H2O"] = float(initial_h2o)
        engine = Engine(
            processes=slice_processes,
            steps=slice_steps,
            flow=slice_flow,
            topology=slice_topo,
            initial_state=init_state,
            display_info=False,
        )
        try:
            engine.update(1.0)
            return copy.deepcopy(engine.state.get_value())
        finally:
            engine.end()

    # Case A: abundant H2O -> tick 1 MUST request, allocate, AND decay (no 1-tick lag!).
    after_ok = _run_one_tick(initial_h2o=50_000.0)
    expected_req = 2.0 * water_per_decay
    assert after_ok["requests"][_PROC_KEY]["H2O"] == pytest.approx(expected_req, rel=1e-12)
    assert after_ok["substrates_allocated"][_PROC_KEY]["H2O"] >= expected_req
    assert after_ok["rna"]["counts"][inter_key] == pytest.approx(0.0), (
        "Same-tick ordering violation (1-tick lag): intergenic RNA did not decay on tick 1"
    )
    assert after_ok["substrates"]["H2O"] == pytest.approx(50_000.0 - expected_req)

    # Case B: zero global H2O -> tick 1 requests > 0, receives 0 grant, decays ZERO RNAs.
    after_zero = _run_one_tick(initial_h2o=0.0)
    assert after_zero["requests"][_PROC_KEY]["H2O"] == pytest.approx(expected_req, rel=1e-12)
    assert after_zero["substrates_allocated"][_PROC_KEY]["H2O"] == 0.0
    assert after_zero["rna"]["counts"][inter_key] == pytest.approx(2.0)


# ===========================================================================
# 3. Full Stoichiometry & Gating (RNADecay.m:303-380) + Design-A Parity
# ===========================================================================


def test_ribonuclease_r_zero_halts_all_decay_no_fixture_fallback() -> None:
    """RNADecay.m:302, 310-312: ribonucleaseR == 0 terminates evolveState immediately
    (zero free-RNA decay, zero aborted-transcript decay, zero substrate changes);
    empty live RNA pool also yields zero decay (no fixture-RNA fallback)."""
    spec = _fixture_spec()
    proc = RnaDecayLightProcess({"rng_seed": 0})

    # Subcase A: MG_104_MONOMER == 0 with instant-decay RNAs + abortedTranscripts + MG_083 > 0.
    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas[spec.form_indices["intergenic"][1]] = 5
    rnas[spec.form_indices["damaged"][0]] = 5
    rnas[spec.form_indices["mature"][0]] = 50
    aborted = [[1, 40]]
    state_no_rnase = _build_slot_state(
        spec,
        rnas=rnas,
        rnase_r=0.0,
        peptidyl_hydrolase=15.0,
        water_allocated=10_000_000.0,
        aborted_transcripts=aborted,
    )
    upd = proc.next_update(1.0e6, state_no_rnase)
    np.testing.assert_array_equal(_substrate_delta_vec(spec, upd), np.zeros(len(spec.substrate_wids)))
    np.testing.assert_array_equal(
        proc._last_rna_delta_vector, np.zeros(len(spec.rna_wids), dtype=np.float64)
    )
    if "transcripts" in upd and "abortedTranscripts" in upd["transcripts"]:
        assert upd["transcripts"]["abortedTranscripts"] == aborted

    # Subcase B: all live RNAs == 0 -> must NOT silently substitute _fixture_rna_counts.
    state_empty = _build_slot_state(
        spec,
        rnas=np.zeros(len(spec.rna_wids), dtype=np.int64),
        rnase_r=15.0,
        peptidyl_hydrolase=15.0,
        water_allocated=10_000_000.0,
        aborted_transcripts=[],
    )
    upd_empty = proc.next_update(1.0e6, state_empty)
    np.testing.assert_array_equal(
        _substrate_delta_vec(spec, upd_empty), np.zeros(len(spec.substrate_wids))
    )
    np.testing.assert_array_equal(
        proc._last_rna_delta_vector, np.zeros(len(spec.rna_wids), dtype=np.float64)
    )


def test_poisson_decay_rates_cover_intergenic_damaged_bound_and_finite_mature() -> None:
    """RNADecay.m:330-333, FitConstants.m:1516,1520, MoleculeCountState.m:75:
    - intergenicIndexs (11 rows) and damagedIndexs (347 rows) have decayRates=realmax
      -> min(1e6, decayRates*dt)=1e6 -> complete decay in 1 s when H2O & RNase R available.
    - boundIndexs (347 rows) have halfLives=Inf -> decayRates=0 -> zero decay.
    - finite-half-life mature mRNAs follow Poisson(RNAs * decayRates * dt) clipped to RNAs."""
    spec = _fixture_spec()
    proc = RnaDecayLightProcess({"rng_seed": 11})

    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    inter_row = int(spec.form_indices["intergenic"][1])
    damaged_row = int(spec.form_indices["damaged"][0])
    bound_row = int(spec.form_indices["bound"][0])
    rnas[inter_row] = 4
    rnas[damaged_row] = 3
    rnas[bound_row] = 500

    state = _build_slot_state(spec, rnas=rnas, rnase_r=15.0, water_allocated=10_000_000.0)
    upd = proc.next_update(1.0, state)
    delta = proc._last_rna_delta_vector

    assert delta[inter_row] == -4.0, (
        "intergenicIndexs (halfLives=log(2)/realmax) must decay completely in 1 s, "
        f"got delta={delta[inter_row]}"
    )
    assert delta[damaged_row] == -3.0, (
        "damagedIndexs (halfLives=log(2)/realmax) must decay completely in 1 s, "
        f"got delta={delta[damaged_row]}"
    )
    assert delta[bound_row] == 0.0, "boundIndexs (halfLives=Inf) must never decay"

    expected_sub_delta = (-delta) @ spec.decay_reactions.astype(np.float64)
    np.testing.assert_allclose(_substrate_delta_vec(spec, upd), expected_sub_delta, atol=1e-12)

    # Ensemble Poisson mean check on fastest finite mature mRNA (halfLife = 48 s).
    mature_rows = spec.form_indices["mature"]
    fastest_local = int(np.argmin(spec.half_lives[mature_rows]))
    fast_row = int(mature_rows[fastest_local])
    lam_expected = 500.0 * float(spec.decay_rates[fast_row]) * 1.0  # ~7.22 / tick

    samples: list[float] = []
    for seed in range(200):
        p_seed = RnaDecayLightProcess({"rng_seed": seed})
        r_vec = np.zeros(len(spec.rna_wids), dtype=np.int64)
        r_vec[fast_row] = 500
        st = _build_slot_state(spec, rnas=r_vec, rnase_r=15.0, water_allocated=10_000_000.0)
        p_seed.next_update(1.0, st)
        decayed = -float(p_seed._last_rna_delta_vector[fast_row])
        assert 0.0 <= decayed <= 500.0
        samples.append(decayed)

    mean_decayed = float(np.mean(samples))
    se = math.sqrt(lam_expected / len(samples))
    assert abs(mean_decayed - lam_expected) < 4.0 * se, (
        f"Mature RNA Poisson decay mean {mean_decayed:.3f} deviates from expected {lam_expected:.3f}"
    )


def test_peptidyl_trna_hydrolase_stochastic_round_and_aminoacylated_gating() -> None:
    """RNADecay.m:303-307, 337-350:
    - MG_083_MONOMER == 0 blocks all aminoacylated decay while non-aminoacylated still decays.
    - MG_083_MONOMER == 1 (expected capacity 0.7) uses stochastic rounding -> {0, 1} with p~0.7.
    - Weighted gating over aminoacylated RNAs never exceeds hydrolase capacity."""
    spec = _fixture_spec()
    amino_rows = spec.form_indices["aminoacylated"]
    # Pick two aminoacylated rows with finite half-lives.
    fast_amino = int(amino_rows[int(np.argmin(spec.half_lives[amino_rows]))])
    other_amino = int(amino_rows[int(np.argsort(spec.half_lives[amino_rows])[1])])
    inter_row = int(spec.form_indices["intergenic"][1])

    # Subcase A: MG_083 == 0 blocks aminoacylated decay, allows non-aminoacylated decay.
    rnas_a = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas_a[fast_amino] = 500
    rnas_a[inter_row] = 3
    p0 = RnaDecayLightProcess({"rng_seed": 5})
    st_a = _build_slot_state(
        spec, rnas=rnas_a, rnase_r=15.0, peptidyl_hydrolase=0.0, water_allocated=10_000_000.0
    )
    p0.next_update(1.0e4, st_a)
    assert p0._last_rna_delta_vector[fast_amino] == 0.0, (
        "MG_083_MONOMER == 0 must block all aminoacylated RNA decay (no fixture enzyme fallback)"
    )
    assert p0._last_rna_delta_vector[inter_row] == -3.0, (
        "MG_083_MONOMER == 0 must not block non-aminoacylated RNA decay"
    )

    # Subcase B: MG_083 == 1, dt=1.0 -> expected capacity = 0.7 -> stochasticRound in {0, 1}.
    rnas_b = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas_b[fast_amino] = 2000  # lambda >> 1 so proposed decays >= 2 with P > 0.99999
    counts_b: list[int] = []
    for seed in range(200):
        ps = RnaDecayLightProcess({"rng_seed": seed})
        st_b = _build_slot_state(
            spec, rnas=rnas_b, rnase_r=15.0, peptidyl_hydrolase=1.0, water_allocated=10_000_000.0
        )
        ps.next_update(1.0, st_b)
        dec = int(round(-float(ps._last_rna_delta_vector[fast_amino])))
        assert dec in (0, 1), f"stochasticRound(0.7) must yield capacity in {{0, 1}}, got {dec}"
        counts_b.append(dec)

    frac_ones = float(np.mean(counts_b))
    assert 0.55 <= frac_ones <= 0.85, (
        f"stochasticRound(0.7) empirical P(1)={frac_ones:.3f} outside [0.55, 0.85]"
    )

    # Subcase C: weighted gating across two aminoacylated species with MG_083=3 (cap <= 3).
    rnas_c = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas_c[fast_amino] = 10_000
    rnas_c[other_amino] = 100
    tot_fast = 0
    tot_other = 0
    for seed in range(60):
        ps = RnaDecayLightProcess({"rng_seed": seed})
        st_c = _build_slot_state(
            spec, rnas=rnas_c, rnase_r=15.0, peptidyl_hydrolase=3.0, water_allocated=10_000_000.0
        )
        ps.next_update(1.0, st_c)
        d_fast = int(round(-float(ps._last_rna_delta_vector[fast_amino])))
        d_other = int(round(-float(ps._last_rna_delta_vector[other_amino])))
        assert d_fast + d_other <= math.ceil(3.0 * spec.peptidyl_specific_rate)
        tot_fast += d_fast
        tot_other += d_other
    assert tot_fast > tot_other


def test_aborted_transcripts_decay_stoichiometry_and_water_gating() -> None:
    """RNADecay.m:314-327 & ssRNA.m:196-209: sequential aborted-transcript hydrolysis
    consumes L-1 H2O, emits L-1 H + exact A/C/G/U NMPs, breaks on water shortage,
    and deducts water before free-RNA gating."""
    spec = _fixture_spec()
    proc = RnaDecayLightProcess({"rng_seed": 0})

    aborted = [[1, 30], [2, 50]]
    cost_1 = _matlab_aborted_substrate_cost(spec, 1, 30)
    cost_2 = _matlab_aborted_substrate_cost(spec, 2, 50)
    h2o_1 = float(-cost_1[spec.idx_water])  # 29
    h2o_2 = float(-cost_2[spec.idx_water])  # 49

    # Subcase A: abundant allocated H2O -> both aborted transcripts decay completely.
    st_all = _build_slot_state(
        spec,
        rnas=np.zeros(len(spec.rna_wids), dtype=np.int64),
        rnase_r=15.0,
        water_allocated=h2o_1 + h2o_2 + 100.0,
        aborted_transcripts=aborted,
    )
    upd_all = proc.next_update(1.0, st_all)
    np.testing.assert_allclose(
        _substrate_delta_vec(spec, upd_all),
        (cost_1 + cost_2).astype(np.float64),
        atol=1e-12,
    )
    assert upd_all.get("transcripts", {}).get("abortedTranscripts") == []

    # Subcase B: water sufficient for transcript 1 only -> breaks at transcript 2.
    st_part = _build_slot_state(
        spec,
        rnas=np.zeros(len(spec.rna_wids), dtype=np.int64),
        rnase_r=15.0,
        water_allocated=h2o_1 + h2o_2 - 1.0,
        aborted_transcripts=aborted,
    )
    upd_part = proc.next_update(1.0, st_part)
    np.testing.assert_allclose(
        _substrate_delta_vec(spec, upd_part),
        cost_1.astype(np.float64),
        atol=1e-12,
    )
    assert upd_part.get("transcripts", {}).get("abortedTranscripts") == [[2, 50]]

    # Subcase C: aborted-transcript water consumption reduces water left for free RNAs.
    inter_row = int(spec.form_indices["intergenic"][1])  # H2O need = 201
    inter_h2o = float(-spec.decay_reactions[inter_row, spec.idx_water])
    rnas_c = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas_c[inter_row] = 1
    # Enough for aborted[0] (29) + less than inter_h2o (201) -> aborted decays, free RNA blocked.
    st_shared = _build_slot_state(
        spec,
        rnas=rnas_c,
        rnase_r=15.0,
        water_allocated=h2o_1 + inter_h2o - 1.0,
        aborted_transcripts=[[1, 30]],
    )
    upd_shared = proc.next_update(1.0, st_shared)
    assert proc._last_rna_delta_vector[inter_row] == 0.0
    np.testing.assert_allclose(
        _substrate_delta_vec(spec, upd_shared),
        cost_1.astype(np.float64),
        atol=1e-12,
    )


def test_water_gating_strictly_bounded_by_allocated_h2o_anti_oracle() -> None:
    """RNADecay.m:354-365: zero-grant anti-oracle blocks all decay even when global
    substrates['H2O'] == 1e9; partial grant caps consumed H2O <= allocated H2O."""
    spec = _fixture_spec()
    proc = RnaDecayLightProcess({"rng_seed": 17})

    inter_row = int(spec.form_indices["intergenic"][1])  # H2O need = 201
    unit_h2o = float(-spec.decay_reactions[inter_row, spec.idx_water])
    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas[inter_row] = 5

    # Anti-oracle: allocated H2O == 0.0 while global H2O == 1e9.
    st_zero = _build_slot_state(
        spec, rnas=rnas, rnase_r=15.0, water_allocated=0.0, global_water=1.0e9
    )
    upd_zero = proc.next_update(1.0, st_zero)
    assert proc._last_rna_delta_vector[inter_row] == 0.0
    np.testing.assert_array_equal(
        _substrate_delta_vec(spec, upd_zero), np.zeros(len(spec.substrate_wids))
    )

    # Partial grant: enough for exactly 2 of the 5 intergenic RNAs.
    grant = 2.0 * unit_h2o + (unit_h2o - 1.0)
    st_part = _build_slot_state(
        spec, rnas=rnas, rnase_r=15.0, water_allocated=grant, global_water=1.0e9
    )
    upd_part = proc.next_update(1.0, st_part)
    assert proc._last_rna_delta_vector[inter_row] == -2.0
    assert -upd_part["substrates"]["H2O"] == pytest.approx(2.0 * unit_h2o)
    assert -upd_part["substrates"]["H2O"] <= grant


def test_full_36_product_decay_reactions_stoichiometry_and_design_a_parity() -> None:
    """RNADecay.m:373 + RNADecay_flat.mat:
    - All 36 produced substrate WIDs (and 1 consumed WID: H2O) emit exact integer
      stoichiometry decay_events @ decayReactions, with 0 emission on FOR/NH3.
    - Exact Dalton mass balance against Rna.molecularWeights (< 1e-6 Da).
    - Design-A runner uses the exact same RNADecay module (no shadow light fork)."""
    spec = _fixture_spec()
    assert len(spec.produced_substrate_indices) == 36
    assert {spec.substrate_wids[j] for j in spec.zero_substrate_indices} == {"FOR", "NH3"}

    # Greedily select aminoacylated rows covering all 36 produced columns.
    amino_rows = spec.form_indices["aminoacylated"]
    uncovered = set(spec.produced_substrate_indices)
    chosen_rows: list[int] = []
    while uncovered:
        best_row = max(
            amino_rows.tolist(),
            key=lambda r: sum(1 for j in uncovered if spec.decay_reactions[r, j] > 0),
        )
        chosen_rows.append(int(best_row))
        uncovered -= {j for j in list(uncovered) if spec.decay_reactions[best_row, j] > 0}

    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    for row in chosen_rows:
        rnas[row] = 1

    proc = RnaDecayLightProcess({"rng_seed": 0})
    state = _build_slot_state(
        spec,
        rnas=rnas,
        rnase_r=15.0,
        peptidyl_hydrolase=10_000.0,
        water_allocated=1.0e9,
    )
    # Large dt drives min(1e6, decayRates * dt) == 1e6 -> every chosen row decays exactly once.
    upd = proc.next_update(1.0e8, state)
    decay_events = -proc._last_rna_delta_vector
    np.testing.assert_array_equal(decay_events, rnas.astype(np.float64))

    expected_sub_delta = decay_events @ spec.decay_reactions.astype(np.float64)
    actual_sub_delta = _substrate_delta_vec(spec, upd)
    np.testing.assert_array_equal(actual_sub_delta, expected_sub_delta)

    # Every one of the 36 produced WIDs must be strictly positive; H2O strictly negative; FOR/NH3 zero.
    for j in spec.produced_substrate_indices:
        assert actual_sub_delta[j] > 0.0, f"Missing produced WID {spec.substrate_wids[j]}"
    assert actual_sub_delta[spec.idx_water] < 0.0
    for j in spec.zero_substrate_indices:
        assert spec.substrate_wids[j] not in upd.get("substrates", {})

    # Exact Dalton mass balance across all 36 produced substrates + H2O (< 1e-6 Da).
    m1_json = json.loads(
        (_REPO_ROOT / "data" / "karr_fixtures" / "karr_native_m1.json").read_text(encoding="utf-8")
    )
    m1_subs = list(m1_json["ids"]["substrate_wcm_585"])
    with np.load(_REPO_ROOT / "data" / "karr_fixtures" / "karr_native_m1.npz") as m1_npz:
        sub_mw_map = dict(
            zip(
                m1_subs,
                np.asarray(m1_npz["substrate_molecular_weight"], dtype=np.float64).ravel().tolist(),
                strict=True,
            )
        )
    sub_mw_vec = np.asarray([sub_mw_map[wid] for wid in spec.substrate_wids], dtype=np.float64)
    rna_mass_lost_da = float(np.dot(decay_events, spec.rna_mw))
    sub_mass_gained_da = float(np.dot(actual_sub_delta, sub_mw_vec))
    assert abs(sub_mass_gained_da - rna_mass_lost_da) < 1.0e-6, (
        f"RNADecay stoichiometry mass imbalance: sub_gained={sub_mass_gained_da:.6f} Da "
        f"vs rna_lost={rna_mass_lost_da:.6f} Da"
    )

    # Design-A uses the single canonical karr_rna_decay module (no divergent karr_rna_decay_light.py).
    assert not (_REPO_ROOT / "opencell" / "vivarium" / "karr_rna_decay_light.py").exists()
    import _l2_2_design_a_runner_helpers as design_a_helpers

    da_proc = design_a_helpers._rna_decay_process(0)
    assert type(da_proc) is RnaDecayLightProcess


# ===========================================================================
# 4. Live Engine Updaters, No Dual-Writer, CellMassProjection, PM 35-Path & schema.py
# ===========================================================================


def test_live_engine_accumulate_updaters_no_set_clobbering_or_cross_form_collision() -> None:
    """Vivarium Engine safety:
    - RNA and substrate count schemas MUST declare '_updater': 'accumulate' (never 'set').
    - Real Engine.update accumulates deltas onto pre-existing non-zero pools.
    - Decaying two forms sharing a biological WID (e.g. mature + aminoacylated MG471)
      must preserve distinct form stores without overwriting one with the other."""
    spec = _fixture_spec()
    proc = RnaDecayLightProcess({"rng_seed": 21})
    schema = proc.ports_schema()

    for wid, leaf in schema["substrates"].items():
        assert leaf.get("_updater") == "accumulate", (
            f"substrates[{wid!r}] must use _updater='accumulate', got {leaf.get('_updater')!r}"
        )
    for store_name, store_schema in schema["rna"].items():
        if isinstance(store_schema, dict):
            for wid, leaf in store_schema.items():
                if isinstance(leaf, dict) and "_updater" in leaf:
                    assert leaf["_updater"] == "accumulate", (
                        f"rna.{store_name}[{wid!r}] must use _updater='accumulate', "
                        f"got {leaf['_updater']!r}"
                    )

    # Pick a tRNA WID present in BOTH matureIndexs and aminoacylatedIndexs (e.g. MG471).
    mature_wids = {spec.rna_wids[i]: int(i) for i in spec.form_indices["mature"]}
    amino_wids = {spec.rna_wids[i]: int(i) for i in spec.form_indices["aminoacylated"]}
    shared_wid = "MG471"
    assert shared_wid in mature_wids and shared_wid in amino_wids

    inter_row = int(spec.form_indices["intergenic"][1])  # row 684 -> key 'intergenic::684'
    inter_key = f"intergenic::{inter_row + 1}"
    rnase_wid = spec.enzyme_wids[spec.idx_rnase_r]
    pth_wid = spec.enzyme_wids[spec.idx_peptidyl_hydrolase]

    # Pre-existing non-zero counts in every store so any 'set' updater would clobber them!
    init_state: dict[str, Any] = {
        "rna": {
            "counts": {inter_key: 3.0},
            "modified_counts": {shared_wid: 5.0},
            "aminoacylated_counts": {shared_wid: 4.0},
        },
        "enzymes": {rnase_wid: 15.0, pth_wid: 1000.0},
        "protein": {"counts": {rnase_wid: 15.0, pth_wid: 1000.0}},
        "substrates": {wid: 500.0 for wid in spec.substrate_wids},
        "substrates_allocated": {_PROC_KEY: {"H2O": 1_000_000.0}},
        "requests": {_PROC_KEY: {"H2O": 0.0}},
    }
    init_state["substrates"]["H2O"] = 500_000.0

    # Use a large process time_step so all 3 seeded species decay deterministically in 1 tick.
    proc_fast = RnaDecayLightProcess({"rng_seed": 21, "time_step": 1.0e8})
    topo = {port: (port,) for port in proc_fast.ports_schema()}
    if "protein" in proc_fast.ports_schema():
        topo["protein"] = ("protein",)

    engine = Engine(
        processes={"rd": proc_fast},
        topology={"rd": topo},
        initial_state=init_state,
        display_info=False,
    )
    try:
        engine.update(1.0e8)
        after = engine.state.get_value()
    finally:
        engine.end()

    # Every seeded species decayed completely without clobbering sibling stores or substrates.
    assert inter_key in after["rna"]["counts"], (
        f"ports_schema()['rna']['counts'] must declare intergenic key {inter_key!r}"
    )
    assert after["rna"]["counts"][inter_key] == pytest.approx(0.0)
    assert shared_wid in after["rna"].get("modified_counts", {}), (
        f"ports_schema()['rna']['modified_counts'] must declare mature WID {shared_wid!r}"
    )
    assert after["rna"]["modified_counts"][shared_wid] == pytest.approx(0.0)
    assert shared_wid in after["rna"].get("aminoacylated_counts", {}), (
        f"ports_schema()['rna']['aminoacylated_counts'] must declare aminoacylated WID {shared_wid!r}"
    )
    assert after["rna"]["aminoacylated_counts"][shared_wid] == pytest.approx(0.0)

    expected_events = np.zeros(len(spec.rna_wids), dtype=np.float64)
    expected_events[inter_row] = 3.0
    expected_events[mature_wids[shared_wid]] = 5.0
    expected_events[amino_wids[shared_wid]] = 4.0
    expected_sub_delta = expected_events @ spec.decay_reactions.astype(np.float64)

    for j, wid in enumerate(spec.substrate_wids):
        before_val = 500_000.0 if wid == "H2O" else 500.0
        assert after["substrates"][wid] == pytest.approx(before_val + expected_sub_delta[j]), (
            f"substrates[{wid!r}] expected {before_val + expected_sub_delta[j]}, "
            f"got {after['substrates'][wid]}"
        )


def test_cohort1_cell_mass_projection_conservation_across_rna_decay(
    mass_and_chassis_bundle: dict[str, Any],
) -> None:
    """Cohort-1 CellMassProjection MUST conserve total dry mass (0.000000 Da drift)
    when RNADecay decays nascent/intergenic (rna.counts), mature (rna.modified_counts),
    and aminoacylated (rna.aminoacylated_counts) RNAs into cytosolic substrates."""
    spec = _fixture_spec()
    proj: CellMassProjection = mass_and_chassis_bundle["proj"]

    missing_mw = [wid for wid in spec.substrate_wids if wid not in proj.substrate_mw]
    assert missing_mw == [], f"CellMassProjection missing RNADecay substrates: {missing_mw}"

    inter_row = int(spec.form_indices["intergenic"][1])  # intergenic::684
    inter_key = f"intergenic::{inter_row + 1}"
    mature_row = int(spec.form_indices["mature"][0])
    mature_wid = spec.rna_wids[mature_row]
    # Aminoacylated tRNA (MG471) with amino acid byproduct (ALA).
    amino_row = next(
        int(i)
        for i in spec.form_indices["aminoacylated"]
        if spec.rna_wids[i] == "MG471"
    )
    amino_wid = spec.rna_wids[amino_row]
    rnase_wid = spec.enzyme_wids[spec.idx_rnase_r]
    pth_wid = spec.enzyme_wids[spec.idx_peptidyl_hydrolase]

    state: dict[str, Any] = {
        "rna": {
            "counts": {inter_key: 2.0},
            "modified_counts": {mature_wid: 3.0},
            "aminoacylated_counts": {amino_wid: 4.0},
        },
        "enzymes": {rnase_wid: 15.0, pth_wid: 1000.0},
        "protein": {"counts": {rnase_wid: 15.0, pth_wid: 1000.0}},
        "substrates": {wid: 0.0 for wid in spec.substrate_wids},
        "substrates_allocated": {_PROC_KEY: {"H2O": 1_000_000.0}},
        "requests": {_PROC_KEY: {"H2O": 0.0}},
    }
    state["substrates"]["H2O"] = 1_000_000.0

    mass_before = proj.compute(state)
    assert mass_before.rna_mass_g > 0.0

    proc = RnaDecayLightProcess({"rng_seed": 0})
    upd = proc.next_update(1.0e8, state)

    # Apply emitted accumulate deltas strictly to canonical CellMassProjection stores.
    for store_name, deltas in upd.get("rna", {}).items():
        if isinstance(deltas, dict):
            target = state["rna"].setdefault(store_name, {})
            for wid, delta in deltas.items():
                target[wid] = float(target.get(wid, 0.0)) + float(delta)
    for wid, delta in upd.get("substrates", {}).items():
        state["substrates"][wid] = float(state["substrates"].get(wid, 0.0)) + float(delta)

    mass_after = proj.compute(state)
    assert mass_after.rna_mass_g == pytest.approx(0.0, abs=1e-30), (
        "All three seeded canonical RNA form pools must have decayed to 0.0"
    )
    assert (mass_after.substrate_mass_g - mass_before.substrate_mass_g) == pytest.approx(
        mass_before.rna_mass_g, rel=1e-12, abs=0.0
    )
    drift_da = (mass_after.total_g - mass_before.total_g) * AVOGADRO
    assert mass_after.total_g == pytest.approx(mass_before.total_g, rel=1e-12, abs=0.0), (
        f"Cohort-1 CellMassProjection leaked {drift_da:+.6f} Da across RNADecay"
    )


def test_no_dual_writer_protein_state_regressions() -> None:
    """RNADecay process, evolution step, and request calculator are read-only enzyme
    consumers and MUST NOT write to protein legacy branches or MIGRATED_WIDS."""
    spec = _fixture_spec()
    assert not (set(spec.enzyme_wids) & set(MIGRATED_WIDS)), (
        "Unexpected overlap between RNADecay enzymes and MIGRATED_WIDS"
    )

    proc = RnaDecayLightProcess({"rng_seed": 0})
    rnas = np.zeros(len(spec.rna_wids), dtype=np.int64)
    rnas[spec.form_indices["intergenic"][1]] = 2
    state = _build_slot_state(spec, rnas=rnas, rnase_r=15.0, water_allocated=10_000.0)
    upd = proc.next_update(1.0, state)
    assert "protein" not in upd, "RNADecay must never write to protein store"
    assert "enzymes" not in upd, "RNADecay must never mutate enzyme counts"

    # Also check schemas of RequestCalculatorRNADecay and KarrRNADecayEvolutionStep when present.
    for mod, cls_name in (
        (req_calc_mod, "RequestCalculatorRNADecay"),
        (rna_decay_mod, "KarrRNADecayEvolutionStep"),
    ):
        cls = getattr(mod, cls_name, None)
        if cls is None:
            continue
        defaults = getattr(cls, "defaults", {}) or {}
        if "rna_decay_proc" in defaults:
            inst = cls({"rna_decay_proc": proc})
        elif "rna_decay_process" in defaults:
            inst = cls({"rna_decay_process": proc})
        else:
            inst = cls({})
        protein_schema = inst.ports_schema().get("protein", {})
        if isinstance(protein_schema, dict):
            for branch in ("unprocessed_counts", "processed_counts", "unfolded_counts", "location"):
                assert not (set(protein_schema.get(branch, {})) & set(MIGRATED_WIDS))


def test_pm_35_path_capture_and_schema_py_immutability_relative_to_61a975ae() -> None:
    """scripts/l22_evidence/schema.py MUST remain byte-identical to 61a975ae, and
    ProteinModification's 35-path runtime capture contract MUST remain intact."""
    schema_path = _REPO_ROOT / "scripts" / "l22_evidence" / "schema.py"
    actual_sha256 = hashlib.sha256(schema_path.read_bytes()).hexdigest()
    assert actual_sha256 == _SCHEMA_PY_SHA256_AT_61A975AE, (
        f"scripts/l22_evidence/schema.py drifted from 61a975ae: "
        f"{actual_sha256} != {_SCHEMA_PY_SHA256_AT_61A975AE}"
    )

    import _l2_2_design_a_runner_helpers as design_a_helpers

    sources = design_a_helpers.capture_runtime_inputs("ProteinModification")
    captured_paths = [Path(row["path"]).resolve() for row in sources]
    expected_paths = {(_REPO_ROOT / rel).resolve() for rel in _PM_REQUIRED_35_PATHS}
    assert len(captured_paths) == 35, f"Expected 35 PM capture paths, got {len(captured_paths)}"
    assert set(captured_paths) == expected_paths, (
        "ProteinModification 35-path capture membership drifted"
    )
    design_a_helpers.verify_input_sources(sources)
