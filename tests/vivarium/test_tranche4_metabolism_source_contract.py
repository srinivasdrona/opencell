"""Frozen primary-source regression contract for Metabolism (Tranche 4, R18).

AUTHOR STAGE ONLY — deliberately RED against unchanged production code at
``3530ac959664e9264ea4c0dda612e4ae125b9dcd`` (0 errors, 0 skips).

Primary MATLAB & fixture sources (no naked biology numbers):
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/Metabolism.m``
  - Lines 142-150: ``linearProgrammingOptions.solver = 'glpk'``
  - Lines 298-300: compartments ``cytosol=1 ('c')``, ``extracellular=2 ('e')``, ``membrane=3 ('m')``
  - Lines 1188-1196: ``calcResourceRequirements_Current`` (pre-allocation demand formula)
  - Lines 1200-1258: ``evolveState`` (dynamic ``calcFluxBounds`` + 4-step stochastic-round writeback + clip)
  - Lines 1289-1293: ``calcGrowthRate`` LP error fail-closed (``fbaReactionFluxs = zeros(...)``)
  - Lines 1318-1387: ``calcFluxBounds`` (enzyme kinetics/presence + allocated external/internal bounds)
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/@Simulation/evolveState.m``
  - Lines 24-37: pre-allocation requirements + proportional ``fix(...)`` allocation
  - Lines 48-57: seeded ``randperm(nProcesses)`` order preserving ``tRNAAminoacylation < Translation``
  - Lines 63-70: ``mod.substrates = allocation`` before ``mod.evolveState()``
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+state/CellMass.m`` (lines 142-151)
  and ``Metabolite.m`` (lines 224-237): cellular compartments ``('c','d','m','tc','tm')`` vs
  extracellular media ``('e')`` excluded from cell mass.
- ``data/karr_fixtures/per_process/Metabolism_flat.mat``, ``karr_native_m1.{json,npz}``,
  ``parameters.json``.

Covers:
- ``MET-EVIDENCE-CONFIG``: exact runtime config identity between ``build_karr_chassis_v6`` and
  L2.2 Design-A ``_metabolism_process`` (dynamic bounds, Karr 4-step writeback, GLPK solver).
- ``MET-CODE-DEVIATIONS``:
  - A1: pre-allocation ``calcResourceRequirements_Current`` timing and quantitative formula.
  - A2: source-equivalent process execution order (request->allocate->evolve; seeded ``randperm``
    preserving ``tRNAAminoacylation < Translation``).
  - A3: allocation-derived LP bounds from live ``substrates_allocated`` (and live ``enzymes``),
    zero-grant fail-closed without non-source post-LP stoichiometric mass creation, and
    infeasible-LP fail-closed.
  - A4: compartment-preserving metabolite writeback over ``('c','d','e','m','tc','tm')`` without
    flattening compartments into cytosol-only keys, and Cohort-1 ``CellMassProjection``
    substrate-mass consistency.

Anti-pattern guard (``INBOX.md`` 2026-05-26): NEVER asserts raw per-tick variance (``std > 1e-6``)
on LP substrates; tests perturbation response, stoichiometric conservation, and exact source rules.
"""

from __future__ import annotations

import copy
import inspect
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.constants import Avogadro
from scipy.io import loadmat

# Enforce worktree-local imports even when another editable install exists in .venv-wsl.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

_VIVARIUM_TEST_DIR = Path(__file__).resolve().parent
if str(_VIVARIUM_TEST_DIR) not in sys.path:
    sys.path.insert(0, str(_VIVARIUM_TEST_DIR))

import _l2_2_design_a_runner_helpers as design_a_helpers  # noqa: E402
from vivarium.core.engine import Engine  # noqa: E402

import opencell  # noqa: E402
from opencell.analysis.cell_mass import CellMassProjection  # noqa: E402
from opencell.m1 import calc_flux_bounds as cfb  # noqa: E402
from opencell.m1 import karr_metabolism as km  # noqa: E402
from opencell.m1.karr_metabolism_writeback import (  # noqa: E402
    CYTOSOL,
    EXTRACELLULAR,
    MEMBRANE,
    KarrWritebackFixture,
)
from opencell.m2 import transcription as tx  # noqa: E402
from opencell.m3 import translation as tl  # noqa: E402
from opencell.vivarium.karr_composite import build_karr_chassis_v6  # noqa: E402
from opencell.vivarium.karr_metabolism import KarrMetabolismProcess  # noqa: E402
from opencell.vivarium.karr_observability_step import KarrObservabilityStep  # noqa: E402
from opencell.vivarium.protein_state import COMPARTMENTS as KB_COMPARTMENTS  # noqa: E402

assert Path(opencell.__file__).resolve().is_relative_to(_REPO_ROOT), (
    f"Imported opencell from outside assigned worktree: {opencell.__file__}"
)

_METAB_MAT_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "Metabolism_flat.mat"
_PARAMS_JSON_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "parameters.json"
_CELLULAR_COMPARTMENTS: tuple[str, ...] = ("c", "d", "m", "tc", "tm")
_EXTRACELLULAR_COMP = "e"
_LOCAL_COMP_CODES: tuple[str, str, str] = ("c", "e", "m")


@pytest.fixture(scope="module")
def primary_source() -> dict[str, Any]:
    """Load primary MATLAB fixture constants and model arrays from Metabolism_flat.mat."""
    mat = loadmat(str(_METAB_MAT_PATH), squeeze_me=True, struct_as_record=False)
    fix = mat["data"].fixture
    params = json.loads(_PARAMS_JSON_PATH.read_text(encoding="utf-8"))
    model = km.load_default()
    dyn = cfb.load_default_dynamics()
    wb_fixture = KarrWritebackFixture.from_mat(_METAB_MAT_PATH)

    sub_wids = [str(w) for w in np.atleast_1d(fix.substrateWholeCellModelIDs)]
    ext_sub_idx = np.asarray(fix.substrateIndexs_externalExchangedMetabolites, dtype=np.int64) - 1
    int_sub_idx = np.asarray(fix.substrateIndexs_internalExchangedMetabolites, dtype=np.int64) - 1
    int_lim_idx = (
        np.asarray(fix.substrateIndexs_internalExchangedLimitedMetabolites, dtype=np.int64) - 1
    )
    fba_ext_idx = (
        np.asarray(fix.fbaReactionIndexs_metaboliteExternalExchange, dtype=np.int64) - 1
    )
    fba_rxn_bounds = np.asarray(fix.fbaReactionBounds, dtype=np.float64)
    rec_prod = np.asarray(fix.metabolismRecyclingProduction, dtype=np.float64)
    new_prod = np.asarray(fix.metabolismNewProduction, dtype=np.float64)
    substrates_snap = np.asarray(fix.substrates, dtype=np.float64)
    enzymes_snap = np.asarray(fix.enzymes, dtype=np.float64)

    return {
        "model": model,
        "dyn": dyn,
        "wb_fixture": wb_fixture,
        "sub_wids": sub_wids,
        "sub_idx": {w: i for i, w in enumerate(sub_wids)},
        "ext_sub_idx": ext_sub_idx,
        "int_sub_idx": int_sub_idx,
        "int_lim_idx": int_lim_idx,
        "fba_ext_idx": fba_ext_idx,
        "fba_rxn_bounds": fba_rxn_bounds,
        "rec_prod": rec_prod,
        "new_prod": new_prod,
        "substrates_snap": substrates_snap,
        "enzymes_snap": enzymes_snap,
        "cell_cycle_length_s": float(fix.cellCycleLength),
        "step_size_sec": float(fix.stepSizeSec),
        "cell_initial_dry_weight_g": float(params["states"]["Mass"]["cellInitialDryWeight"]),
        "cell_dry_mass_g": float(model.stored_runtime["cell_dry_total_mass_g"]),
        "growth_init_per_s": float(model.stored_runtime["growth_per_s"]),
    }


@pytest.fixture(scope="module")
def v6_composite() -> Any:
    """Build canonical production v6 chassis once for read-only inspection."""
    return build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)


def _karr_expected_resource_requirements_585x3(
    src: dict[str, Any],
    *,
    cell_dry_mass_g: float | None = None,
    growth_per_s: float | None = None,
    step_size_sec: float = 1.0,
) -> np.ndarray:
    """Exact MATLAB ``Metabolism.calcResourceRequirements_Current`` (lines 1188-1196)
    followed by ``Simulation.evolveState`` line 35 non-negative clamp ``max(0, req)``.
    """
    dry = src["cell_dry_mass_g"] if cell_dry_mass_g is None else float(cell_dry_mass_g)
    growth = src["growth_init_per_s"] if growth_per_s is None else float(growth_per_s)
    req = np.zeros((len(src["sub_wids"]), 3), dtype=np.float64)
    req[src["ext_sub_idx"], EXTRACELLULAR] = (
        src["fba_rxn_bounds"][src["fba_ext_idx"], 1] * dry * float(step_size_sec)
    )
    growth_factor = max(
        dry / src["cell_initial_dry_weight_g"] * math.log(2.0) / src["cell_cycle_length_s"],
        growth,
    )
    req = req - src["rec_prod"] * 2.0 * growth_factor
    return np.maximum(0.0, req)


def _lookup_request_amount(req_map: dict[str, Any], wid: str, comp: str) -> float:
    """Read a requested count for ``(wid, comp)`` from either a compartment-preserving
    request mapping (``{wid: {comp: val}}``, ``{comp: {wid: val}}``, or ``{f'{wid}[{comp}]': val}``)
    or a flat ``{wid: val}`` request mapping.
    """
    if comp in req_map and isinstance(req_map[comp], dict) and wid in req_map[comp]:
        return float(req_map[comp][wid])
    bracket_key = f"{wid}[{comp}]"
    if bracket_key in req_map and not isinstance(req_map[bracket_key], dict):
        return float(req_map[bracket_key])
    colon_key = f"{wid}:{comp}"
    if colon_key in req_map and not isinstance(req_map[colon_key], dict):
        return float(req_map[colon_key])
    val = req_map.get(wid)
    if isinstance(val, dict):
        return float(val.get(comp, 0.0))
    if val is not None:
        return float(val)
    return 0.0


def _extract_compartmented_substrate_deltas(
    update: dict[str, Any],
) -> dict[str, dict[str, float]] | None:
    """Return canonical ``{wid: {comp: delta}}`` if ``update`` emits compartment-preserving
    substrate updates (over Karr's KB compartment codes), else ``None`` when only flat
    cytosol-collapsed ``{wid: scalar}`` deltas are emitted.
    """
    kb_set = set(KB_COMPARTMENTS)

    # Pattern 1: dedicated compartmented store (mirrors Cohort-1 protein.compartment_counts)
    for key in ("substrate_compartment_counts", "substrates_compartment_counts", "substrates_by_compartment"):
        raw = update.get(key)
        if isinstance(raw, dict) and raw:
            # Either {wid: {comp: val}} or {comp: {wid: val}}
            if set(raw.keys()) <= kb_set and all(isinstance(v, dict) for v in raw.values()):
                out: dict[str, dict[str, float]] = {}
                for comp, by_wid in raw.items():
                    for wid, val in by_wid.items():
                        out.setdefault(str(wid), {})[str(comp)] = float(val)
                return out
            if any(isinstance(v, dict) and (set(v.keys()) & kb_set) for v in raw.values()):
                return {
                    str(wid): {str(c): float(v) for c, v in by_comp.items() if c in kb_set}
                    for wid, by_comp in raw.items()
                    if isinstance(by_comp, dict)
                }

    # Pattern 2: nested compartment dicts inside update["substrates"]
    subs = update.get("substrates")
    if isinstance(subs, dict) and subs:
        if "compartment_counts" in subs and isinstance(subs["compartment_counts"], dict):
            cc = subs["compartment_counts"]
            if set(cc.keys()) <= kb_set and all(isinstance(v, dict) for v in cc.values()):
                out = {}
                for comp, by_wid in cc.items():
                    for wid, val in by_wid.items():
                        out.setdefault(str(wid), {})[str(comp)] = float(val)
                return out
            if any(isinstance(v, dict) and (set(v.keys()) & kb_set) for v in cc.values()):
                return {
                    str(wid): {str(c): float(v) for c, v in by_comp.items() if c in kb_set}
                    for wid, by_comp in cc.items()
                    if isinstance(by_comp, dict)
                }
        if set(subs.keys()) <= kb_set and all(isinstance(v, dict) for v in subs.values()):
            out = {}
            for comp, by_wid in subs.items():
                for wid, val in by_wid.items():
                    out.setdefault(str(wid), {})[str(comp)] = float(val)
            return out
        if any(isinstance(v, dict) and (set(v.keys()) & kb_set) for v in subs.values()):
            return {
                str(wid): {str(c): float(v) for c, v in by_comp.items() if c in kb_set}
                for wid, by_comp in subs.items()
                if isinstance(by_comp, dict)
            }
    return None


def _build_allocated_state(
    proc: KarrMetabolismProcess,
    src: dict[str, Any],
    *,
    pool_585x3: np.ndarray,
    alloc_585x3: np.ndarray,
    enzymes_104: np.ndarray,
) -> dict[str, Any]:
    """Build an explicit state dict providing both flat and compartmented views of the
    unallocated pool and per-process ``substrates_allocated`` grants, plus live ``enzymes``.
    """
    sub_wids = src["sub_wids"]
    enz_wids = list(proc.enzyme_wids)

    flat_pool = {w: float(pool_585x3[i, CYTOSOL]) for i, w in enumerate(sub_wids)}
    comp_pool = {
        w: {
            "c": float(pool_585x3[i, CYTOSOL]),
            "d": 0.0,
            "e": float(pool_585x3[i, EXTRACELLULAR]),
            "m": float(pool_585x3[i, MEMBRANE]),
            "tc": 0.0,
            "tm": 0.0,
        }
        for i, w in enumerate(sub_wids)
    }

    # Include both flat WID grants (for legacy callers) and compartment-tagged grants
    # (for compartment-preserving allocator grants).
    alloc_flat: dict[str, float] = {}
    for i, w in enumerate(sub_wids):
        # For extracellular-only nutrients (e.g. GLC, O2) expose extracellular grant on flat key
        # when cytosol is zero; for dual-compartment WIDs expose cytosol + extracellular cleanly.
        c_val = float(alloc_585x3[i, CYTOSOL])
        e_val = float(alloc_585x3[i, EXTRACELLULAR])
        alloc_flat[w] = e_val if (c_val == 0.0 and e_val > 0.0) else c_val

    alloc_comp = {
        w: {
            "c": float(alloc_585x3[i, CYTOSOL]),
            "d": 0.0,
            "e": float(alloc_585x3[i, EXTRACELLULAR]),
            "m": float(alloc_585x3[i, MEMBRANE]),
            "tc": 0.0,
            "tm": 0.0,
        }
        for i, w in enumerate(sub_wids)
    }

    return {
        "substrates": flat_pool,
        "substrate_compartment_counts": comp_pool,
        "enzymes": {w: float(enzymes_104[i]) for i, w in enumerate(enz_wids)},
        "boundEnzymes": {w: 0.0 for w in enz_wids},
        "substrates_allocated": {proc.name: alloc_flat},
        "substrates_allocated_compartments": {proc.name: alloc_comp},
    }


# ---------------------------------------------------------------------------
# 1. MET-EVIDENCE-CONFIG — Validation (L2.2 Design-A) vs Production (v6) parity
# ---------------------------------------------------------------------------


def test_met_evidence_config_v6_chassis_matches_design_a_solver_bounds_and_writeback(
    v6_composite: Any,
) -> None:
    """MET-EVIDENCE-CONFIG (Metabolism.m:142-150, 1200-1258; PRE_L25_HONESTY_BASELINE.yaml).

    L2.2 Design-A and production ``build_karr_chassis_v6`` MUST execute the SAME
    Metabolism LP solver, dynamic-bounds mode, Karr 4-step writeback mode, objective,
    and pFBA setting. Production v6 must additionally enable allocator budgeting.
    """
    v6_proc: KarrMetabolismProcess = v6_composite["processes"]["karr_metabolism"]
    design_a_proc: KarrMetabolismProcess = design_a_helpers._metabolism_process(0)

    shared_keys = (
        "dynamic_bounds",
        "enable_karr_substrate_writeback",
        "solver",
        "pfba",
        "use_full_objective",
        "big",
    )
    v6_cfg = {k: v6_proc.parameters.get(k) for k in shared_keys}
    da_cfg = {k: design_a_proc.parameters.get(k) for k in shared_keys}

    assert v6_cfg == da_cfg, (
        "MET-EVIDENCE-CONFIG split between production build_karr_chassis_v6 and "
        f"L2.2 Design-A _metabolism_process: v6={v6_cfg} vs design_a={da_cfg}"
    )
    assert v6_proc.dynamic_bounds is True, "Production v6 Metabolism must use dynamic_bounds=True"
    assert v6_proc.enable_karr_substrate_writeback is True, (
        "Production v6 Metabolism must enable Karr's 4-step substrate writeback "
        "(Metabolism.m:1200-1258), not legacy S@v writeback"
    )
    assert v6_proc.parameters.get("solver") == "glpk", (
        "Production v6 Metabolism must match Karr's GLPK solver (Metabolism.m:142-150) "
        "and L2.2 Design-A"
    )
    assert v6_proc.parameters.get("pfba") is False
    assert v6_proc.use_allocator_budget is True, (
        "Production v6 Metabolism must keep allocator budgeting enabled"
    )


# ---------------------------------------------------------------------------
# 2. MET-CODE-DEVIATIONS (A1) — Pre-allocation demand timing & Karr formula
# ---------------------------------------------------------------------------


def test_met_a1_tick0_resource_requirements_match_karr_formula_before_allocation(
    primary_source: dict[str, Any],
    v6_composite: Any,
) -> None:
    """MET-S6-A1 (Metabolism.m:1188-1196; Simulation/evolveState.m:24-37).

    ``calcResourceRequirements_Current`` runs BEFORE allocation on tick 0 directly
    from live mass/growth/bounds—never lagged by one tick from ``_last_allocation_demand``
    and never all-zeros on tick 0.
    """
    req_calc = v6_composite["steps"]["request_calculator_metabolism"]
    m1_proc = v6_composite["processes"]["karr_metabolism"]
    init_state = copy.deepcopy(v6_composite.initial_state)

    expected_t1 = _karr_expected_resource_requirements_585x3(
        primary_source,
        cell_dry_mass_g=primary_source["cell_dry_mass_g"],
        growth_per_s=primary_source["growth_init_per_s"],
        step_size_sec=1.0,
    )

    update_t1 = req_calc.next_update(1.0, init_state)
    req_map = update_t1.get("requests", {}).get(m1_proc.name, {})
    assert isinstance(req_map, dict) and req_map, "Tick-0 Metabolism request dict is empty"

    sub_idx = primary_source["sub_idx"]
    # 1. Core extracellular nutrients (GLC, O2) + all 124 positive external exchange WIDs
    glc_expected = float(expected_t1[sub_idx["GLC"], EXTRACELLULAR])
    o2_expected = float(expected_t1[sub_idx["O2"], EXTRACELLULAR])
    assert glc_expected > 1000.0 and o2_expected > 1000.0  # primary-fixture sanity

    glc_req = _lookup_request_amount(req_map, "GLC", "e")
    o2_req = _lookup_request_amount(req_map, "O2", "e")
    assert glc_req == pytest.approx(glc_expected, rel=1e-3), (
        f"Tick-0 GLC external request {glc_req} != Karr calcResourceRequirements_Current "
        f"{glc_expected:.4f} (Metabolism.m:1190-1191)"
    )
    assert o2_req == pytest.approx(o2_expected, rel=1e-3), (
        f"Tick-0 O2 external request {o2_req} != Karr calcResourceRequirements_Current "
        f"{o2_expected:.4f} (Metabolism.m:1190-1191)"
    )

    # 2. Cytosolic recycling demands (metabolismRecyclingProduction[:, c] < 0 -> 35 WIDs)
    amp_expected = float(expected_t1[sub_idx["AMP"], CYTOSOL])
    gmp_expected = float(expected_t1[sub_idx["GMP"], CYTOSOL])
    assert amp_expected > 100.0 and gmp_expected > 50.0
    amp_req = _lookup_request_amount(req_map, "AMP", "c")
    gmp_req = _lookup_request_amount(req_map, "GMP", "c")
    assert amp_req == pytest.approx(amp_expected, rel=1e-3), (
        f"Tick-0 AMP recycling request {amp_req} != Karr {amp_expected:.4f} (Metabolism.m:1192-1195)"
    )
    assert gmp_req == pytest.approx(gmp_expected, rel=1e-3), (
        f"Tick-0 GMP recycling request {gmp_req} != Karr {gmp_expected:.4f} (Metabolism.m:1192-1195)"
    )

    # 3. Perturbation response: doubling dt scales external uptake demand 2x;
    # raising live growth_per_s 5x scales cytosolic recycling demand proportionally.
    update_t2 = req_calc.next_update(2.0, init_state)
    req_map_t2 = update_t2.get("requests", {}).get(m1_proc.name, {})
    glc_req_t2 = _lookup_request_amount(req_map_t2, "GLC", "e")
    assert glc_req_t2 == pytest.approx(2.0 * glc_expected, rel=1e-3), (
        "External exchange request must scale linearly with stepSizeSec (Metabolism.m:1191)"
    )

    high_growth = 5.0 * primary_source["growth_init_per_s"]
    high_growth_state = copy.deepcopy(init_state)
    high_growth_state.setdefault("metabolic_reaction", {})["growth_per_s"] = high_growth
    expected_hg = _karr_expected_resource_requirements_585x3(
        primary_source,
        cell_dry_mass_g=primary_source["cell_dry_mass_g"],
        growth_per_s=high_growth,
        step_size_sec=1.0,
    )
    update_hg = req_calc.next_update(1.0, high_growth_state)
    req_map_hg = update_hg.get("requests", {}).get(m1_proc.name, {})
    amp_req_hg = _lookup_request_amount(req_map_hg, "AMP", "c")
    assert amp_req_hg == pytest.approx(float(expected_hg[sub_idx["AMP"], CYTOSOL]), rel=1e-3), (
        "Cytosolic recycling request must respond to live metabolic_reaction.growth_per_s "
        "(Metabolism.m:1192-1195)"
    )


def test_met_a1_v6_tick0_allocator_grants_reach_metabolism_before_first_evolve() -> None:
    """MET-S6-A1 + A2 timing (Simulation/evolveState.m:24-37, 63-70).

    In ``build_karr_chassis_v6``, tick-0 request calculation and allocation MUST
    execute before ``karr_metabolism.next_update`` and deliver strictly positive
    grants (including GLC and O2) to Metabolism on tick 0—not all zeros.
    """
    comp = build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)
    m1_proc = comp["processes"]["karr_metabolism"]
    req_calc = comp["steps"]["request_calculator_metabolism"]
    alloc_step = comp["steps"]["karr_allocation_step"]

    call_log: list[str] = []
    seen_tick0_alloc: list[dict[str, Any]] = []

    orig_req = req_calc.next_update
    orig_alloc = alloc_step.next_update
    orig_m1 = m1_proc.next_update

    def _wrap_req(dt: float, states: dict[str, Any]) -> dict[str, Any]:
        call_log.append("request_calculator_metabolism")
        return orig_req(dt, states)

    def _wrap_alloc(dt: float, states: dict[str, Any]) -> dict[str, Any]:
        call_log.append("karr_allocation_step")
        return orig_alloc(dt, states)

    def _wrap_m1(dt: float, states: dict[str, Any]) -> dict[str, Any]:
        call_log.append("karr_metabolism")
        if not seen_tick0_alloc:
            raw_alloc = copy.deepcopy(states.get("substrates_allocated", {}).get(m1_proc.name, {}))
            raw_comp = copy.deepcopy(
                states.get("substrates_allocated_compartments", {}).get(m1_proc.name, {})
            )
            seen_tick0_alloc.append({"flat": raw_alloc, "comp": raw_comp})
        return orig_m1(dt, states)

    req_calc.next_update = _wrap_req
    alloc_step.next_update = _wrap_alloc
    m1_proc.next_update = _wrap_m1

    engine = Engine(composite=comp, emit_step=1.0, display_info=False)
    engine.update(1.0)

    assert "karr_metabolism" in call_log
    m1_pos = call_log.index("karr_metabolism")
    assert "request_calculator_metabolism" in call_log[:m1_pos], (
        "request_calculator_metabolism must run before karr_metabolism on tick 0"
    )
    assert "karr_allocation_step" in call_log[:m1_pos], (
        "karr_allocation_step must run before karr_metabolism on tick 0"
    )
    assert call_log.index("request_calculator_metabolism") < call_log.index("karr_allocation_step")

    tick0 = seen_tick0_alloc[0]
    alloc_map = tick0["comp"] if tick0["comp"] else tick0["flat"]
    glc_grant = _lookup_request_amount(alloc_map, "GLC", "e")
    o2_grant = _lookup_request_amount(alloc_map, "O2", "e")
    assert glc_grant > 0.0 and o2_grant > 0.0, (
        f"Tick-0 Metabolism received starved/zero allocator grants in v6 chassis: "
        f"GLC={glc_grant}, O2={o2_grant}"
    )


# ---------------------------------------------------------------------------
# 3. MET-CODE-DEVIATIONS (A3) — Allocation-derived LP bounds, live enzymes,
#    zero-grant fail-closed, no mass-creating post-LP clip, infeasible-LP fail-closed
# ---------------------------------------------------------------------------


def test_met_a3_lp_bounds_follow_live_substrates_allocated_and_live_enzymes(
    primary_source: dict[str, Any],
) -> None:
    """MET-S6-A3 (Simulation/evolveState.m:63-70; Metabolism.m:1200-1204, 1318-1387).

    With ``use_allocator_budget=True``, LP flux bounds MUST derive from live
    ``substrates_allocated`` (NOT the unallocated shared ``substrates`` pool or
    stale internal snapshot) and live ``states['enzymes']`` (Rule 1/2).
    """
    sub_idx = primary_source["sub_idx"]
    glc_i = sub_idx["GLC"]
    snap_sub = primary_source["substrates_snap"]
    snap_enz = primary_source["enzymes_snap"]

    # Run A: abundant allocation + snapshot enzymes
    proc_a = KarrMetabolismProcess(
        {
            "model": primary_source["model"],
            "dynamics_inputs": primary_source["dyn"],
            "dynamic_bounds": True,
            "use_allocator_budget": True,
            "enable_karr_substrate_writeback": True,
            "solver": "glpk",
            "rng_seed": 0,
        }
    )
    state_a = _build_allocated_state(
        proc_a, primary_source, pool_585x3=snap_sub, alloc_585x3=snap_sub, enzymes_104=snap_enz
    )
    upd_a = proc_a.next_update(1.0, state_a)
    growth_a = float(upd_a["metabolic_reaction"]["growth_per_s"])
    assert growth_a > 1e-6, f"Baseline abundant-grant growth unexpectedly zero: {growth_a}"

    # Run B: SAME abundant unallocated pool, but GLC extracellular grant cut to 0.0
    alloc_no_glc = snap_sub.copy()
    alloc_no_glc[glc_i, EXTRACELLULAR] = 0.0
    proc_b = KarrMetabolismProcess(
        {
            "model": primary_source["model"],
            "dynamics_inputs": primary_source["dyn"],
            "dynamic_bounds": True,
            "use_allocator_budget": True,
            "enable_karr_substrate_writeback": True,
            "solver": "glpk",
            "rng_seed": 0,
        }
    )
    state_b = _build_allocated_state(
        proc_b, primary_source, pool_585x3=snap_sub, alloc_585x3=alloc_no_glc, enzymes_104=snap_enz
    )
    upd_b = proc_b.next_update(1.0, state_b)
    growth_b = float(upd_b["metabolic_reaction"]["growth_per_s"])
    assert growth_b < 1e-12, (
        "Cutting GLC grant in substrates_allocated to 0 (with abundant unallocated pool) "
        f"must collapse LP growth per Metabolism.m:1365-1368; got growth_b={growth_b:.6e} "
        f"vs baseline growth_a={growth_a:.6e}"
    )

    # Run C: abundant grants, but live states['enzymes'] zeroed -> Rule 2 zeros catalyzed rxns
    proc_c = KarrMetabolismProcess(
        {
            "model": primary_source["model"],
            "dynamics_inputs": primary_source["dyn"],
            "dynamic_bounds": True,
            "use_allocator_budget": True,
            "enable_karr_substrate_writeback": True,
            "solver": "glpk",
            "rng_seed": 0,
        }
    )
    state_c = _build_allocated_state(
        proc_c,
        primary_source,
        pool_585x3=snap_sub,
        alloc_585x3=snap_sub,
        enzymes_104=np.zeros_like(snap_enz),
    )
    upd_c = proc_c.next_update(1.0, state_c)
    growth_c = float(upd_c["metabolic_reaction"]["growth_per_s"])
    assert growth_c == pytest.approx(0.0, abs=1e-12), (
        "Zeroing live states['enzymes'] must zero enzyme-catalyzed flux and growth "
        f"(Metabolism.m:1202, 1343-1346); got growth_c={growth_c:.6e}"
    )


def test_met_a3_zero_grant_fails_closed_without_stoichiometric_mass_creation(
    primary_source: dict[str, Any],
) -> None:
    """MET-S6-A3 zero-grant fail-closed + elimination of non-source post-LP clip.

    When ``substrates_allocated`` is all zeros (even while unallocated ``substrates`` is
    abundant), Karr's ``calcFluxBounds(zeros, enzymes)`` gives ``growth_per_s == 0`` and
    zero emitted substrate deltas. Post-LP clipping negative deltas while keeping positive
    biomass production violates stoichiometric mass balance (creating matter from nothing).
    """
    proc = KarrMetabolismProcess(
        {
            "model": primary_source["model"],
            "dynamics_inputs": primary_source["dyn"],
            "dynamic_bounds": True,
            "use_allocator_budget": True,
            "enable_karr_substrate_writeback": True,
            "solver": "glpk",
            "rng_seed": 0,
        }
    )
    state = _build_allocated_state(
        proc,
        primary_source,
        pool_585x3=primary_source["substrates_snap"],
        alloc_585x3=np.zeros_like(primary_source["substrates_snap"]),
        enzymes_104=primary_source["enzymes_snap"],
    )
    upd = proc.next_update(1.0, state)

    growth = float(upd["metabolic_reaction"]["growth_per_s"])
    assert growth == pytest.approx(0.0, abs=1e-12), (
        f"Zero allocator grant must produce zero growth; got {growth:.6e}"
    )

    # Check both compartmented (if present) and flat substrate deltas for mass creation
    comp_deltas = _extract_compartmented_substrate_deltas(upd)
    if comp_deltas is not None:
        pos_total = sum(
            v for by_comp in comp_deltas.values() for v in by_comp.values() if v > 0.0
        )
        neg_total = sum(
            v for by_comp in comp_deltas.values() for v in by_comp.values() if v < 0.0
        )
    else:
        flat_deltas = upd.get("substrates", {})
        pos_total = sum(float(v) for v in flat_deltas.values() if float(v) > 0.0)
        neg_total = sum(float(v) for v in flat_deltas.values() if float(v) < 0.0)

    assert pos_total == 0.0 and neg_total == 0.0, (
        "Zero-grant tick must not create metabolites out of thin air via post-LP negative-only "
        f"clipping: pos_total={pos_total}, neg_total={neg_total}"
    )


def test_met_infeasible_lp_fails_closed_like_karr_calc_growth_rate(
    primary_source: dict[str, Any],
) -> None:
    """Metabolism.m:1289-1293: on LP error (``errFlag``), Karr emits a warning and falls back
    to ``fbaReactionFluxs = zeros(size(loFluxBounds))`` -> zero growth, zero reaction fluxes,
    and zero substrate synthesis (never an unhandled crash or phantom midpoint-clamped growth).
    """
    infeasible_model = copy.deepcopy(primary_source["model"])
    infeasible_model.S = infeasible_model.S.copy()
    infeasible_model.RHS = infeasible_model.RHS.copy()
    # Row 0: 0 * v == 1.0 — provably infeasible in 0 simplex iterations (<10ms in GLPK/HiGHS).
    infeasible_model.S[0, :] = 0.0
    infeasible_model.RHS[0] = 1.0

    proc = KarrMetabolismProcess(
        {
            "model": infeasible_model,
            "dynamics_inputs": primary_source["dyn"],
            "dynamic_bounds": True,
            "use_allocator_budget": True,
            "enable_karr_substrate_writeback": True,
            "solver": "glpk",
            "rng_seed": 0,
        }
    )
    state = _build_allocated_state(
        proc,
        primary_source,
        pool_585x3=primary_source["substrates_snap"],
        alloc_585x3=primary_source["substrates_snap"],
        enzymes_104=primary_source["enzymes_snap"],
    )

    try:
        upd = proc.next_update(1.0, state)
    except RuntimeError as exc:
        pytest.fail(
            "Infeasible LP raised unhandled RuntimeError instead of failing closed to "
            f"zero flux/growth per Metabolism.m:1289-1293: {exc}"
        )

    assert float(upd["metabolic_reaction"]["growth_per_s"]) == 0.0
    fluxs = upd["metabolic_reaction"]["fluxs"]
    assert all(float(v) == 0.0 for v in fluxs.values()), (
        "Infeasible LP fail-closed must return zero flux for all 645 reactions"
    )
    comp_deltas = _extract_compartmented_substrate_deltas(upd)
    if comp_deltas is not None:
        assert all(v == 0.0 for by_c in comp_deltas.values() for v in by_c.values())
    else:
        assert all(float(v) == 0.0 for v in upd.get("substrates", {}).values())


# ---------------------------------------------------------------------------
# 4. MET-CODE-DEVIATIONS (A4) — Compartment-preserving writeback + CellMassProjection
# ---------------------------------------------------------------------------


def test_met_a4_compartment_preserving_writeback_preserves_c_e_m_without_flattening(
    primary_source: dict[str, Any],
) -> None:
    """MET-S5-A4 (Metabolism.m:298-300, 1213-1253; Compartment.m; Metabolism_flat.mat).

    Metabolism writeback acts on distinct compartments (``c``, ``e``, ``m`` within Karr's
    6-compartment space ``c/d/e/m/tc/tm``):
    - Step 1 subtracts external nutrient uptake (e.g. ``GLC``, ``O2``) in ``e`` only.
    - Dual-compartment species (e.g. ``H2O``, ``K``) have separate ``c`` and ``e`` deltas
      that MUST NOT be algebraically summed/cancelled (``K: [+2 in c, -2 in e] -> 0 flat``).
    - Step 3 produces the 11 membrane lipids (e.g. ``STEROL``, ``PGP160``) in ``m`` only.
    """
    proc = KarrMetabolismProcess(
        {
            "model": primary_source["model"],
            "dynamics_inputs": primary_source["dyn"],
            "dynamic_bounds": True,
            "use_allocator_budget": True,
            "enable_karr_substrate_writeback": True,
            "solver": "glpk",
            "rng_seed": 0,
        }
    )
    state = _build_allocated_state(
        proc,
        primary_source,
        pool_585x3=primary_source["substrates_snap"],
        alloc_585x3=primary_source["substrates_snap"],
        enzymes_104=primary_source["enzymes_snap"],
    )
    # Use dt=10.0s so membrane lipids (STEROL: 69542 * growth * 10 > 3.8) are
    # deterministically >= 1 across all RNG seeds while staying well within snapshot pools.
    upd = proc.next_update(10.0, state)
    comp_deltas = _extract_compartmented_substrate_deltas(upd)
    assert comp_deltas is not None, (
        "MET-S5-A4: KarrMetabolismProcess.next_update flattened substrates into scalar "
        "cytosol-only keys instead of preserving compartmented (c/d/e/m/tc/tm) deltas"
    )

    # 1. Exact integer deltas across all emitted compartment entries
    for wid, by_comp in comp_deltas.items():
        assert set(by_comp) <= set(KB_COMPARTMENTS), (
            f"Unexpected compartment keys for {wid}: {set(by_comp)}"
        )
        for comp, val in by_comp.items():
            assert float(val).is_integer(), f"Non-integer writeback delta {wid}[{comp}]={val}"

    # 2. External uptake (GLC, O2) lands in extracellular 'e' (negative), NOT cytosol 'c' or 'm'
    glc_d = comp_deltas.get("GLC", {})
    o2_d = comp_deltas.get("O2", {})
    assert glc_d.get("e", 0.0) < 0.0 and glc_d.get("c", 0.0) == 0.0 and glc_d.get("m", 0.0) == 0.0, (
        f"GLC uptake must occur strictly in extracellular 'e'; got {glc_d}"
    )
    assert o2_d.get("e", 0.0) < 0.0 and o2_d.get("c", 0.0) == 0.0 and o2_d.get("m", 0.0) == 0.0, (
        f"O2 uptake must occur strictly in extracellular 'e'; got {o2_d}"
    )

    # 3. Dual-compartment H2O (cytosolic production + extracellular uptake) preserved separately
    h2o_d = comp_deltas.get("H2O", {})
    assert h2o_d.get("c", 0.0) > 0.0 and h2o_d.get("e", 0.0) < 0.0, (
        f"H2O must preserve distinct cytosol ('c' > 0) and extracellular ('e' < 0) deltas "
        f"without merging; got {h2o_d}"
    )

    # 4. Dual-compartment ion transport (K: +c, -e) NOT erased to zero by flat summation
    k_d = comp_deltas.get("K", {})
    assert k_d.get("c", 0.0) > 0.0 and k_d.get("e", 0.0) < 0.0, (
        f"K transport (e -> c) must remain visible in both 'c' and 'e' (not cancelled to 0); "
        f"got {k_d}"
    )

    # 5. Membrane lipid writeback (Metabolism.m:1213-1225; Metabolism_flat.mat):
    # - STEROL (row 515) is a sterol-auxotroph essential import present in BOTH
    #   substrateIndexs_externalExchangedMetabolites (Step 1: e < 0) and
    #   metabolismNewProduction[:, m] (Step 3: m > 0), conserving e -> m 1:1
    #   (within +/-1 stochastic rounding) with c == 0.
    # - PGP160 (row 466) is synthesized de novo into membrane 'm' only (m > 0, c == 0, e == 0).
    sterol_d = comp_deltas.get("STEROL", {})
    pgp160_d = comp_deltas.get("PGP160", {})
    assert (
        sterol_d.get("m", 0.0) > 0.0
        and sterol_d.get("e", 0.0) < 0.0
        and sterol_d.get("c", 0.0) == 0.0
        and abs(sterol_d["m"] + sterol_d["e"]) <= 1.0
    ), (
        "STEROL auxotroph uptake must conserve e -> m (m > 0, e < 0, c == 0, |m + e| <= 1) "
        f"per Metabolism.m:1213-1225; got {sterol_d}"
    )
    assert (
        pgp160_d.get("m", 0.0) > 0.0
        and pgp160_d.get("c", 0.0) == 0.0
        and pgp160_d.get("e", 0.0) == 0.0
    ), f"PGP160 biomass production must land strictly in membrane 'm'; got {pgp160_d}"


def test_met_a4_cell_mass_projection_consistent_with_compartmented_substrates(
    primary_source: dict[str, Any],
) -> None:
    """Cohort-1 ``CellMassProjection`` substrate-mass consistency with compartmented substrates
    (CellMass.m:142-151; Metabolite.m:224-237; Compartment.m).

    When canonical compartmented substrate counts over ``('c','d','e','m','tc','tm')`` are
    present:
    - Cellular compartments (``c``, ``d``, ``m``, ``tc``, ``tm``) MUST contribute exact
      ``count * MW / Avogadro`` (e.g. membrane lipids in ``m`` and metabolites in ``c``),
      with zero double-counting of any derived flat ``substrates`` view.
    - Extracellular media (``e``) MUST be excluded from cellular ``substrate_mass_g`` and
      ``cell_dry_mass_g`` (``CellMass.m:143``: ``this.cell(:, extracellularIndexs, :) = 0``).
    - Legacy flat-only states (no compartmented substrate store) retain Cohort-1 behavior.
    """
    m1 = primary_source["model"]
    m2 = tx.load_default()
    m3 = tl.load_default()
    projection = CellMassProjection.build(m1, m2, m3)

    mw_atp = float(projection.substrate_mw["ATP"])
    mw_pg160 = float(projection.substrate_mw["PG160"])
    mw_glc = float(projection.substrate_mw["GLC"])
    assert mw_atp > 0.0 and mw_pg160 > 0.0 and mw_glc > 0.0

    # Base compartmented state: 2000 ATP in 'c', 500 PG160 in 'm', 1e12 GLC in extracellular 'e'
    state_comp: dict[str, Any] = {
        "substrates": {
            "ATP": 2000.0,
            "PG160": 500.0,
            "GLC": 1e12,  # flat sum including extracellular media must NOT inflate cell mass
        },
        "substrate_compartment_counts": {
            "ATP": {"c": 2000.0, "d": 0.0, "e": 0.0, "m": 0.0, "tc": 0.0, "tm": 0.0},
            "PG160": {"c": 0.0, "d": 0.0, "e": 0.0, "m": 500.0, "tc": 0.0, "tm": 0.0},
            "GLC": {"c": 0.0, "d": 0.0, "e": 1e12, "m": 0.0, "tc": 0.0, "tm": 0.0},
        },
    }
    expected_cellular_g = (2000.0 * mw_atp + 500.0 * mw_pg160) / Avogadro

    mass_comp = projection.compute(state_comp)
    assert mass_comp.substrate_mass_g == pytest.approx(expected_cellular_g, rel=1e-12, abs=0.0), (
        "CellMassProjection must sum cellular compartments (c,d,m,tc,tm) without double-counting "
        f"flat views and MUST exclude extracellular 'e' media (CellMass.m:142-145): "
        f"got {mass_comp.substrate_mass_g:.6e} g vs expected {expected_cellular_g:.6e} g"
    )

    # Perturbation: adding 1e13 extracellular GLC in 'e' must NOT change cellular substrate mass;
    # adding 300 PG160 in membrane 'm' MUST increase cellular substrate mass by exact 300*MW/N_A.
    state_media_perturbed = copy.deepcopy(state_comp)
    state_media_perturbed["substrate_compartment_counts"]["GLC"]["e"] += 1e13
    state_media_perturbed["substrates"]["GLC"] += 1e13
    mass_media = projection.compute(state_media_perturbed)
    assert mass_media.substrate_mass_g == pytest.approx(expected_cellular_g, rel=1e-12, abs=0.0), (
        "Extracellular 'e' metabolite perturbation must not alter cellular substrate_mass_g"
    )

    state_mem_perturbed = copy.deepcopy(state_comp)
    state_mem_perturbed["substrate_compartment_counts"]["PG160"]["m"] += 300.0
    state_mem_perturbed["substrates"]["PG160"] = 0.0  # stale flat key must not mask canonical 'm'
    mass_mem = projection.compute(state_mem_perturbed)
    expected_mem_g = expected_cellular_g + (300.0 * mw_pg160) / Avogadro
    assert mass_mem.substrate_mass_g == pytest.approx(expected_mem_g, rel=1e-12, abs=0.0), (
        "Membrane 'm' lipid update in canonical compartmented store must reflect in "
        "CellMassProjection.substrate_mass_g regardless of flat view"
    )

    # Observer parity: KarrObservabilityStep must declare and read the compartmented substrate
    # store through Vivarium's Engine port projection so cell_dry_mass_g agrees with helper.
    observer = KarrObservabilityStep({"m1_model": m1, "m2_model": m2, "m3_model": m3})
    obs_schema = observer.ports_schema()
    has_comp_port = (
        "substrate_compartment_counts" in obs_schema
        or isinstance(obs_schema.get("substrates", {}).get("compartment_counts"), (dict, str))
    )
    assert has_comp_port, (
        "KarrObservabilityStep.ports_schema() must declare compartmented substrate port for "
        "Cohort-1 CellMassProjection consistency"
    )


# ---------------------------------------------------------------------------
# 5. MET-CODE-DEVIATIONS (A2) — Source-equivalent process execution order
# ---------------------------------------------------------------------------


def test_met_a2_source_equivalent_process_execution_order_randperm_and_trna_before_tl() -> None:
    """MET-S6-A2 (Simulation/evolveState.m:48-57; Metabolism_semantic_audit.md).

    Karr randomizes process evaluation order per tick via seeded ``randperm(nProcesses)``
    subject to the hard constraint ``idx(tRNAAminoacylation) < idx(Translation)``.
    Production ``build_karr_chassis_v6`` must provide source-equivalent seeded randomized
    process evaluation order (not a single static hard-coded dict order) while preserving
    ``karr_trna_aminoacylation`` strictly before ``karr_translation`` on every tick.
    """
    tracked = (
        "karr_metabolism",
        "karr_trna_aminoacylation",
        "karr_translation",
        "karr_transcription",
        "karr_protein_folding",
    )

    sig = inspect.signature(build_karr_chassis_v6)
    seed_param = (
        "rng_seed"
        if "rng_seed" in sig.parameters
        else ("seed" if "seed" in sig.parameters else None)
    )

    def _observe_orders(seed_val: int | None, n_ticks: int) -> list[tuple[str, ...]]:
        kwargs: dict[str, Any] = {"time_step_s": 1.0, "emit_step_s": 1.0}
        if seed_param is not None and seed_val is not None:
            kwargs[seed_param] = seed_val
        comp = build_karr_chassis_v6(**kwargs)
        processes = comp["processes"]
        for pname in tracked:
            assert pname in processes

        current_tick_order: list[str] = []
        for pname in tracked:
            proc = processes[pname]
            orig = proc.next_update

            def _make_wrapper(fn: Any, label: str) -> Any:
                def _wrapped(dt: float, states: dict[str, Any]) -> dict[str, Any]:
                    current_tick_order.append(label)
                    return fn(dt, states)

                return _wrapped

            proc.next_update = _make_wrapper(orig, pname)

        engine = Engine(composite=comp, emit_step=1.0, display_info=False)
        orders: list[tuple[str, ...]] = []
        for _ in range(n_ticks):
            current_tick_order.clear()
            engine.update(1.0)
            assert set(current_tick_order) == set(tracked), (
                f"Expected all tracked processes to run once per tick; saw {current_tick_order}"
            )
            assert current_tick_order.index("karr_trna_aminoacylation") < current_tick_order.index(
                "karr_translation"
            ), (
                "Hard Karr constraint violated (tRNAAminoacylation < Translation): "
                f"{current_tick_order}"
            )
            orders.append(tuple(current_tick_order))
        return orders

    observed_orders: list[tuple[str, ...]] = []
    if seed_param is not None:
        # Distinct seeds must produce reproducible, constraint-preserving permutations
        # (and at least two distinct valid orders across seeds 0..3).
        for s in (0, 1, 2, 3):
            observed_orders.extend(_observe_orders(s, n_ticks=1))
        # Determinism check: repeating seed 0 reproduces seed 0's exact order.
        assert _observe_orders(0, n_ticks=1) == [observed_orders[0]], (
            "Seeded Karr randperm order must be deterministic for a fixed seed"
        )
    else:
        observed_orders.extend(_observe_orders(None, n_ticks=4))

    unique_orders = set(observed_orders)
    assert len(unique_orders) >= 2, (
        "MET-S6-A2: build_karr_chassis_v6 executed in a single static fixed process order "
        f"{observed_orders[0]} (seed_param={seed_param!r}) instead of Karr's seeded randperm "
        "execution order (Simulation/evolveState.m:48-57)"
    )
