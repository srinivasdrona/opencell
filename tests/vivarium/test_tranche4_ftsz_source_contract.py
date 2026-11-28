"""Frozen source-derived regression contract for Cohort-4 R23 FtsZPolymerization.

Primary sources (read directly, never inferred from derived summaries):
- data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/FtsZPolymerization.m
  - calcResourceRequirements_Current (lines 189-193)
  - evolveState (lines 196-207)
  - discretizeEnzymes (lines 375-401)
  - applySubstrateLimits (lines 403-434)
  - diff / jacobian (lines 459-546)
- data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/@Simulation/evolveState.m
  - pre-allocation request gathering + fair allocation (lines 28-37)
  - process-local substrate overwrite from allocation before evolveState (lines 63-69)
- data/karr_fixtures/per_process/FtsZPolymerization_flat.mat
  - 9 fixed kinetic/polymer constants, 5 cytosolic substrates, 11 FtsZ species:
    1 monomer (MG_224_MONOMER -> protein.counts) + 10 complexes
    (MG_224_MONOMER_GDP..MG_224_9MER_GTP -> complex.counts)
- data/karr_fixtures/per_process/Cytokinesis_flat.mat
  - Shared FtsZ complexes (MG_224_9MER_GTP, MG_224_9MER_GDP, MG_224_MONOMER_GDP,
    MG_224_MONOMER_GTP) owned in canonical complex.counts (R24 handoff)

This module is authored independently BEFORE production fixes. Against unchanged
main (3530ac95), real source-contract gaps MUST fail RED honestly (0 errors,
0 skips), while verified baseline mathematical invariants and the formal
FTSZ-S4-03 clamp-guard unreachability disposition PASS.
"""

from __future__ import annotations

import ast
import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat

# Enforce worktree-local opencell imports regardless of editable installs.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

import opencell  # noqa: E402
from opencell.analysis.cell_mass import CellMassProjection  # noqa: E402
from opencell.m1 import karr_metabolism as km  # noqa: E402
from opencell.m2 import transcription as tx  # noqa: E402
from opencell.m3 import translation as tl  # noqa: E402
from opencell.vivarium.karr_composite import (  # noqa: E402
    build_karr_chassis_v5,
    build_karr_chassis_v6,
)
from opencell.vivarium.karr_ftsz_polymerization import (  # noqa: E402
    KarrFtsZPolymerizationProcess,
)

assert Path(opencell.__file__).resolve().is_relative_to(_REPO_ROOT), (
    f"Imported opencell from outside assigned worktree: {opencell.__file__}"
)

_FTSZ_FIXTURE_PATH = _REPO_ROOT / "data/karr_fixtures/per_process/FtsZPolymerization_flat.mat"
_CYT_FIXTURE_PATH = _REPO_ROOT / "data/karr_fixtures/per_process/Cytokinesis_flat.mat"
_FTSZ_MODULE_PATH = _REPO_ROOT / "opencell/vivarium/karr_ftsz_polymerization.py"

_FORBIDDEN_GLOBAL_NP_RANDOM_CALLS = frozenset(
    {
        "seed",
        "rand",
        "randn",
        "randint",
        "random",
        "random_sample",
        "choice",
        "uniform",
        "normal",
        "poisson",
        "binomial",
        "multinomial",
        "permutation",
        "shuffle",
    }
)


def _load_fixture_dict(path: Path) -> dict[str, Any]:
    return loadmat(str(path), simplify_cells=True)["data"]["fixture"]


def _flat_state(
    process: KarrFtsZPolymerizationProcess,
    *,
    enzyme_counts: np.ndarray,
    global_substrates: dict[str, float],
    allocated_substrates: dict[str, float] | None,
) -> dict[str, Any]:
    counts = np.asarray(enzyme_counts, dtype=np.int64).copy()
    state: dict[str, Any] = {
        "cell": {
            "ftsz_ring_count": float(process._ring_count_from_counts(counts)),
            "ftsz_ring_complete": bool(
                process._ring_count_from_counts(counts)
                >= int(process.parameters["ring_complete_threshold"])
            ),
        },
        "geometry": {"volume": float(process._geometry_volume)},
        "substrates": {wid: float(global_substrates.get(wid, 0.0)) for wid in process.substrate_wids},
        "enzymes": {wid: float(counts[i]) for i, wid in enumerate(process.enzyme_wids)},
        "requests": {process.name: {process.gtp_wid: 0.0}},
    }
    if allocated_substrates is None:
        state["substrates_allocated"] = {}
    else:
        state["substrates_allocated"] = {
            process.name: {wid: float(val) for wid, val in allocated_substrates.items()}
        }
    return state


def _canonical_state(
    process: KarrFtsZPolymerizationProcess,
    *,
    enzyme_counts: np.ndarray,
    global_substrates: dict[str, float],
    allocated_substrates: dict[str, float],
) -> dict[str, Any]:
    counts = np.asarray(enzyme_counts, dtype=np.int64).copy()
    monomer_wid = process.enzyme_wids[0]  # MG_224_MONOMER
    complex_wids = process.enzyme_wids[1:]  # MG_224_MONOMER_GDP .. MG_224_9MER_GTP
    return {
        "cell": {
            "ftsz_ring_count": float(process._ring_count_from_counts(counts)),
            "ftsz_ring_complete": bool(
                process._ring_count_from_counts(counts)
                >= int(process.parameters["ring_complete_threshold"])
            ),
        },
        "geometry": {"volume": float(process._geometry_volume)},
        "substrates": {wid: float(global_substrates.get(wid, 0.0)) for wid in process.substrate_wids},
        "rna": {"counts": {}, "modified_counts": {}, "aminoacylated_counts": {}},
        "protein": {"counts": {monomer_wid: float(counts[0])}},
        "complex": {
            "counts": {
                wid: float(counts[i + 1]) for i, wid in enumerate(complex_wids)
            }
        },
        "requests": {process.name: {process.gtp_wid: 0.0}},
        "substrates_allocated": {
            process.name: {wid: float(val) for wid, val in allocated_substrates.items()}
        },
    }


def _apply_flat_enzyme_delta(
    process: KarrFtsZPolymerizationProcess,
    before: np.ndarray,
    update: dict[str, Any],
) -> np.ndarray:
    after = np.asarray(before, dtype=np.int64).copy()
    deltas = update.get("enzymes", {})
    for idx, wid in enumerate(process.enzyme_wids):
        after[idx] += int(np.rint(float(deltas.get(wid, 0.0))))
    return after


def _literal_matlab_apply_substrate_limits(
    *,
    enzymes: np.ndarray,
    substrates: np.ndarray,
    current_counts: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Literal transcription of FtsZPolymerization.m:403-434 (NO defensive breaks)."""
    e = np.asarray(enzymes, dtype=np.int64).copy()
    e0 = np.asarray(current_counts, dtype=np.int64)
    s = np.asarray(substrates, dtype=np.float64).copy()
    n_gtp = np.asarray([0, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9], dtype=np.int64)
    n_gdp = np.asarray([0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64)
    # idx_gdp=0, idx_gtp=1, idx_pi=2, idx_h2o=3, idx_h=4

    while int(np.dot(n_gtp, e - e0)) > s[1]:
        # MATLAB: idx = find(enzymes(3:11), 1, 'first')  (1-based within activated)
        nz = np.flatnonzero(e[2:] > 0)
        assert nz.size > 0, "MATLAB Loop 1 invariant violated on nonnegative inputs"
        k = int(nz[0]) + 1  # polymer length 1..9
        e[2 + int(nz[0])] -= 1
        e[0] += k

    while int(np.dot(n_gdp, e - e0)) > s[0] + min(s[3], s[1] - int(np.dot(n_gtp, e - e0))):
        assert e[1] > 0, "MATLAB Loop 2 invariant violated on nonnegative inputs"
        e[1] -= 1
        e[0] += 1

    s[1] = s[1] - float(np.dot(n_gtp, e - e0))
    s[0] = s[0] - float(np.dot(n_gdp, e - e0))
    s = s + np.asarray([1.0, -1.0, 1.0, -1.0, 1.0], dtype=np.float64) * max(0.0, -s[0])
    return e, s


def _flow_ancestors(flow: dict[str, list[tuple[str, ...]]], node: str) -> set[str]:
    visited: set[str] = set()
    stack = [dep[0] for dep in flow.get(node, []) if dep]
    while stack:
        cur = stack.pop()
        if cur in visited:
            continue
        visited.add(cur)
        for dep in flow.get(cur, []):
            if dep:
                stack.append(dep[0])
    return visited


# ---------------------------------------------------------------------------
# 1. Request from CURRENT state before allocation (same-tick request->grant->evolve)
# ---------------------------------------------------------------------------


def test_calc_resource_requirements_uses_current_state_not_next_counts() -> None:
    """FtsZPolymerization.m:189-193 + GUARD NEXT_STATE_PEEK.

    MATLAB computes:
        result = zeros(size(this.substrates));
        result(substrateIndexs_gtp) = enzymes(FtsZ) + enzymes(FtsZ_GDP);
    strictly from CURRENT (pre-update) counts, never post-update next_counts.
    Changing allocated GTP (which alters next_counts) must NOT change the
    current-state GTP request.
    """
    current_counts = np.zeros(11, dtype=np.int64)
    current_counts[0] = 20  # MG_224_MONOMER
    current_counts[1] = 10  # MG_224_MONOMER_GDP
    expected_gtp_request = 30.0  # 20 + 10

    proc_abundant = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    state_abundant = _flat_state(
        proc_abundant,
        enzyme_counts=current_counts,
        global_substrates={"GDP": 0.0, "GTP": 50_000.0, "PI": 0.0, "H2O": 300_000_000.0, "H": 0.0},
        allocated_substrates={"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
    )
    update_abundant = proc_abundant.next_update(1.0, state_abundant)
    next_abundant = _apply_flat_enzyme_delta(proc_abundant, current_counts, update_abundant)

    # Non-vacuity: ODE+discretize actually consumed monomers so next_counts[0]+next_counts[1] != 30.
    assert int(next_abundant[0] + next_abundant[1]) < int(expected_gtp_request), (
        "Non-vacuity guard failed: monomers did not activate during abundant-GTP tick"
    )

    req_abundant = update_abundant["requests"][proc_abundant.name]
    assert req_abundant["GTP"] == pytest.approx(expected_gtp_request, abs=0.0), (
        f"GUARD NEXT_STATE_PEEK: MATLAB FtsZPolymerization.m:189-193 requests "
        f"current FtsZ+FtsZ_GDP={expected_gtp_request}, got {req_abundant['GTP']} "
        f"(post-update FtsZ+FtsZ_GDP={int(next_abundant[0] + next_abundant[1])})"
    )

    # Request must be invariant to the allocated grant (cannot peek at post-evolution state).
    proc_zero = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    state_zero = _flat_state(
        proc_zero,
        enzyme_counts=current_counts,
        global_substrates={"GDP": 0.0, "GTP": 50_000.0, "PI": 0.0, "H2O": 300_000_000.0, "H": 0.0},
        allocated_substrates={"GTP": 0.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
    )
    update_zero = proc_zero.next_update(1.0, state_zero)
    assert update_zero["requests"][proc_zero.name]["GTP"] == pytest.approx(
        expected_gtp_request, abs=0.0
    )


def test_chassis_v5_and_v6_execute_same_tick_ftsz_request_grant_evolve() -> None:
    """Simulation/evolveState.m:28-37, 63-69: same-tick request -> grant -> evolve.

    In both v5 and v6 chassis:
    1. FtsZ's request producer must be ordered BEFORE `karr_allocation_step` in `flow`
       (or be a Process emitting requests before the allocation Step).
    2. FtsZ's evolution must be ordered AFTER `karr_allocation_step` in `flow` so it
       consumes the same tick's grant on tick 1 rather than a stale tick-0 zero grant.
    3. Starting tick 1 with MG_224_MONOMER=20, MG_224_MONOMER_GDP=10 and zero initial
       requests/allocations, tick 1 must issue GTP request == 30.0, allocate > 0 GTP
       in tick 1, and evolve FtsZ species in tick 1.
    """
    from vivarium.core.engine import Engine

    v5_engine = build_karr_chassis_v5(time_step_s=1.0, emit_step_s=1.0)
    v6_composite = build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)

    for label, flow, steps, processes in (
        ("v5", v5_engine.flow, v5_engine.steps, v5_engine.processes),
        ("v6", v6_composite.flow, v6_composite.steps, v6_composite.processes),
    ):
        # Find any evolution step downstream of karr_allocation_step for FtsZ.
        ftsz_evolution_nodes = [
            name
            for name in (*steps.keys(), *processes.keys())
            if "ftsz" in name.lower()
            and "karr_allocation_step" in _flow_ancestors(flow, name)
        ]
        assert ftsz_evolution_nodes, (
            f"{label}: no FtsZ evolution step executes after karr_allocation_step in flow "
            "(same-tick request -> grant -> evolve is missing)"
        )

    # Execute 1 tick on v6 with seeded monomers and zero pre-existing requests/grants.
    init_state = deepcopy(dict(v6_composite.initial_state))
    init_state["protein"]["counts"]["MG_224_MONOMER"] = 20.0
    init_state.setdefault("complex", {}).setdefault("counts", {})["MG_224_MONOMER_GDP"] = 10.0
    init_state["substrates"]["GTP"] = max(float(init_state["substrates"].get("GTP", 0.0)), 50_000.0)
    init_state.setdefault("requests", {})["karr_ftsz_polymerization"] = {"GTP": 0.0}
    init_state.setdefault("substrates_allocated", {})["karr_ftsz_polymerization"] = {"GTP": 0.0}

    before_monomer = float(init_state["protein"]["counts"]["MG_224_MONOMER"])
    before_gdp = float(init_state["complex"]["counts"]["MG_224_MONOMER_GDP"])

    engine = Engine(
        processes=v6_composite.processes,
        steps=v6_composite.steps,
        flow=v6_composite.flow,
        topology=v6_composite.topology,
        initial_state=init_state,
        emit_step=1.0,
    )
    engine.update(1.0)
    after = engine.state.get_value()

    req_gtp = float(after.get("requests", {}).get("karr_ftsz_polymerization", {}).get("GTP", 0.0))
    alloc_gtp = float(
        after.get("substrates_allocated", {}).get("karr_ftsz_polymerization", {}).get("GTP", 0.0)
    )
    assert req_gtp == pytest.approx(before_monomer + before_gdp, abs=0.0), (
        f"v6 tick-1 FtsZ request must equal current FtsZ+FtsZ_GDP={before_monomer + before_gdp}, "
        f"got {req_gtp}"
    )
    assert alloc_gtp > 0.0, (
        f"v6 tick-1 FtsZ GTP allocation remained {alloc_gtp} despite request={req_gtp} "
        "and abundant cytosol GTP"
    )


# ---------------------------------------------------------------------------
# 2. Elimination of non-GTP global-pool bypass & strict allocator controls
# ---------------------------------------------------------------------------


def test_h2o_allocation_bypass_is_blocked_with_abundant_global_h2o() -> None:
    """GUARD H2O_BYPASS (FTSZ-S6-02 / D-ALLOC-01; evolveState.m:63-69).

    With GTP_allocated > 0, H2O_allocated == 0, GDP_allocated == 0, and
    abundant global H2O = 300,000,000:
    - FtsZ MUST NOT read global H2O to bypass allocation.
    - delta_H2O, delta_PI, delta_H MUST all be 0.0.
    - n_gdp . d_enzyme MUST be <= 0 (no net FtsZ_GDP creation funded by unallocated H2O).
    Positive control: when H2O_allocated > 0 IS explicitly granted, consumption
    remains bounded by -delta_H2O <= H2O_allocated and PI == H == -H2O.
    """
    # Witness state (rng_seed=0) where discretize_enzymes proposes d(FtsZ_GDP) > 0,
    # triggering the hydrolysis branch if global H2O leaks past allocation.
    counts = np.asarray([0, 0, 10, 1, 1, 2, 3, 5, 8, 12, 20], dtype=np.int64)
    global_subs = {
        "GDP": 0.0,
        "GTP": 50_000.0,
        "PI": 0.0,
        "H2O": 300_000_000.0,
        "H": 0.0,
    }

    proc_zero_h2o = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    state_zero_h2o = _flat_state(
        proc_zero_h2o,
        enzyme_counts=counts,
        global_substrates=global_subs,
        allocated_substrates={"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
    )
    update_zero_h2o = proc_zero_h2o.next_update(1.0, state_zero_h2o)
    subs_delta = update_zero_h2o.get("substrates", {})
    next_counts = _apply_flat_enzyme_delta(proc_zero_h2o, counts, update_zero_h2o)

    assert float(subs_delta.get("H2O", 0.0)) == 0.0, (
        f"GUARD H2O_BYPASS violated: consumed unallocated global H2O "
        f"(delta_H2O={subs_delta.get('H2O')}) when H2O_allocated == 0.0"
    )
    assert float(subs_delta.get("PI", 0.0)) == 0.0, (
        f"GUARD H2O_BYPASS violated: emitted hydrolysis PI={subs_delta.get('PI')} with H2O_allocated == 0.0"
    )
    assert float(subs_delta.get("H", 0.0)) == 0.0, (
        f"GUARD H2O_BYPASS violated: emitted hydrolysis H={subs_delta.get('H')} with H2O_allocated == 0.0"
    )
    assert int(np.dot(proc_zero_h2o.n_gdp, next_counts - counts)) <= 0, (
        "Net FtsZ_GDP increased despite GDP_allocated == 0 and H2O_allocated == 0"
    )

    # Positive control: explicit H2O_allocated=10.0 allows bounded hydrolysis with exact stoichiometry.
    proc_granted_h2o = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    state_granted_h2o = _flat_state(
        proc_granted_h2o,
        enzyme_counts=counts,
        global_substrates=global_subs,
        allocated_substrates={"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 10.0, "H": 0.0},
    )
    update_granted = proc_granted_h2o.next_update(1.0, state_granted_h2o)
    g_subs = update_granted.get("substrates", {})
    h2o_used = -float(g_subs.get("H2O", 0.0))
    assert 0.0 <= h2o_used <= 10.0
    assert float(g_subs.get("PI", 0.0)) == pytest.approx(h2o_used, abs=0.0)
    assert float(g_subs.get("H", 0.0)) == pytest.approx(h2o_used, abs=0.0)


def test_global_gdp_pool_cannot_bypass_allocation_in_ode_or_limits() -> None:
    """Simulation/evolveState.m:67 overwrites mod.substrates = allocation.

    Changing unallocated global substrates (GDP, PI, H2O, H) when
    substrates_allocated grants only GTP must have ZERO effect on the ODE
    trajectory or emitted substrate/enzyme deltas.
    """
    counts = np.asarray([0, 0, 50, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64)
    alloc = {"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0}

    proc_a = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    state_a = _flat_state(
        proc_a,
        enzyme_counts=counts,
        global_substrates={"GDP": 0.0, "GTP": 50_000.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
        allocated_substrates=alloc,
    )
    update_a = proc_a.next_update(1.0, state_a)

    proc_b = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    state_b = _flat_state(
        proc_b,
        enzyme_counts=counts,
        global_substrates={
            "GDP": 50_000.0,
            "GTP": 50_000.0,
            "PI": 7_000.0,
            "H2O": 300_000_000.0,
            "H": 13_000.0,
        },
        allocated_substrates=alloc,
    )
    update_b = proc_b.next_update(1.0, state_b)

    assert float(update_b.get("substrates", {}).get("GDP", 0.0)) >= 0.0, (
        f"Unallocated global GDP was consumed: delta_GDP={update_b.get('substrates', {}).get('GDP')}"
    )
    assert float(update_b.get("substrates", {}).get("H2O", 0.0)) == 0.0
    assert update_b == update_a, (
        "Global non-GTP substrate pool leaked into FtsZPolymerization evolution: "
        f"zero-global={update_a.get('substrates')}, abundant-global={update_b.get('substrates')}"
    )


def test_zero_and_missing_gtp_allocation_strictly_bounds_consumption() -> None:
    """Zero-grant and missing-grant anti-oracle controls for GTP and H2O.

    Under the strict-zero allocator contract (matching MATLAB evolveState.m:67
    and accepted Cohort-1 processes), both an explicit zero grant AND a missing
    substrates_allocated entry mean 0.0 available — never fall back to the
    global cytosol substrate pool.
    """
    counts = np.zeros(11, dtype=np.int64)
    counts[0] = 20  # MG_224_MONOMER
    counts[1] = 10  # MG_224_MONOMER_GDP
    abundant_global = {
        "GDP": 5_000.0,
        "GTP": 1_000_000.0,
        "PI": 7_000.0,
        "H2O": 300_000_000.0,
        "H": 13_000.0,
    }

    for label, alloc in (
        ("explicit_zero_grant", {"GTP": 0.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0}),
        ("missing_allocation_entry", None),
    ):
        proc = KarrFtsZPolymerizationProcess({"rng_seed": 0})
        state = _flat_state(
            proc,
            enzyme_counts=counts,
            global_substrates=abundant_global,
            allocated_substrates=alloc,
        )
        update = proc.next_update(1.0, state)
        next_counts = _apply_flat_enzyme_delta(proc, counts, update)
        subs_delta = update.get("substrates", {})

        assert float(subs_delta.get("GTP", 0.0)) >= 0.0, (
            f"{label}: consumed GTP ({subs_delta.get('GTP')}) despite zero/missing grant"
        )
        assert float(subs_delta.get("H2O", 0.0)) == 0.0, (
            f"{label}: consumed H2O ({subs_delta.get('H2O')}) despite zero/missing grant"
        )
        assert float(subs_delta.get("GDP", 0.0)) >= 0.0, (
            f"{label}: consumed GDP ({subs_delta.get('GDP')}) despite zero/missing grant"
        )
        assert int(np.dot(proc.n_gtp, next_counts - counts)) <= 0, (
            f"{label}: net bound GTP increased despite zero/missing GTP grant"
        )


# ---------------------------------------------------------------------------
# 3. MATLAB constants, ODE/Jacobian exactness, and FTSZ-S4-03 clamp disposition
# ---------------------------------------------------------------------------


def test_matlab_fixture_constants_and_exact_ode_jacobian_conservation() -> None:
    """Verify exact fixture constants, WIDs, monomer conservation, and ODE Jacobian."""
    fx = _load_fixture_dict(_FTSZ_FIXTURE_PATH)
    proc = KarrFtsZPolymerizationProcess({"rng_seed": 0})

    assert proc.substrate_wids == ["GDP", "GTP", "PI", "H2O", "H"]
    assert proc.enzyme_wids == [str(w) for w in fx["enzymeWholeCellModelIDs"]]
    assert proc.max_polymer_length == int(fx["maxPolymerLength"]) == 9
    assert proc.activation_fwd == pytest.approx(float(fx["activationFwd"]), abs=0.0)
    assert proc.activation_rev == pytest.approx(float(fx["activationRev"]), abs=0.0)
    assert proc.exchange_fwd == pytest.approx(float(fx["exchangeFwd"]), abs=0.0)
    assert proc.exchange_rev == pytest.approx(float(fx["exchangeRev"]), abs=0.0)
    assert proc.nucleation_fwd == pytest.approx(float(fx["nucleationFwd"]), abs=0.0)
    assert proc.nucleation_rev == pytest.approx(float(fx["nucleationRev"]), abs=0.0)
    assert proc.elongation_fwd == pytest.approx(float(fx["elongationFwd"]), abs=0.0)
    assert proc.elongation_rev == pytest.approx(float(fx["elongationRev"]), abs=0.0)

    params = np.asarray(
        [
            proc.activation_fwd,
            proc.activation_rev,
            proc.exchange_fwd,
            proc.exchange_rev,
            proc.nucleation_fwd,
            proc.nucleation_rev,
            proc.elongation_fwd,
            proc.elongation_rev,
            1.2e-4,  # [GDP]
            3.5e-3,  # [GTP]
        ],
        dtype=np.float64,
    )
    rng = np.random.default_rng(20261128)
    for _ in range(5):
        y = rng.uniform(1.0e-7, 1.0e-4, size=11)
        dydt = proc.ode_diff(y, params)
        # Exact FtsZ subunit conservation: sum_i n_monomers[i] * dy_i/dt == 0.
        assert abs(float(np.dot(proc.n_monomers, dydt))) <= 1.0e-12 * float(
            np.dot(proc.n_monomers, np.abs(dydt)) + 1.0
        )

        # Analytic Jacobian matches central finite differences of ode_diff.
        jac = proc.ode_jacobian(y, params)
        fd_jac = np.zeros_like(jac)
        for col in range(11):
            eps = 1.0e-7 * max(1.0, abs(float(y[col])))
            y_plus = y.copy()
            y_minus = y.copy()
            y_plus[col] += eps
            y_minus[col] -= eps
            fd_jac[:, col] = (proc.ode_diff(y_plus, params) - proc.ode_diff(y_minus, params)) / (
                2.0 * eps
            )
        np.testing.assert_allclose(jac, fd_jac, rtol=1.0e-5, atol=1.0e-8)


def test_apply_substrate_limits_clamp_guard_reachability_and_exact_matlab_parity() -> None:
    """Source-backed disposition of FTSZ-S4-03 (applySubstrateLimits clamp guards).

    Algebraic unreachability on the physical nonnegative domain (e >= 0, e0 >= 0, s >= 0):
    - Loop 1: if e[2:] == 0, then n_gtp . (e - e0) = -n_gtp . e0 <= 0 <= s[gtp],
      so the while condition is FALSE; OC's `positive.size <= 0` break is unreachable.
    - Loop 2: after Loop 1, s[gtp] - n_gtp . (e - e0) >= 0, so RHS >= 0; if e[1] == 0,
      then n_gdp . (e - e0) = -e0[1] <= 0 <= RHS, so OC's `e[1] <= 0` break is unreachable.

    This test verifies bit-for-bit parity between OC's `apply_substrate_limits` and
    the literal guard-free MATLAB algorithm (FtsZPolymerization.m:403-434), plus
    exact byproduct stoichiometry (GDP, PI, H) and monomer conservation across
    extreme nonnegative boundary cases.
    """
    proc = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    cases: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = [
        # (current_counts, proposed_enzymes, substrates[GDP, GTP, PI, H2O, H])
        # 1. Zero GTP budget with multi-polymer proposed state (2mer..9mer breakdown; sum(1..9)=45).
        (
            np.asarray([45, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64),
            np.asarray([0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1], dtype=np.int64),
            np.asarray([0.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64),
        ),
        # 2. Partial GTP budget clipping lowest activated indices first (MATLAB find(...,'first'); 2+2*1+2*2+3+9=20).
        (
            np.asarray([20, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64),
            np.asarray([2, 0, 2, 2, 1, 0, 0, 0, 0, 0, 1], dtype=np.int64),
            np.asarray([0.0, 7.0, 0.0, 0.0, 0.0], dtype=np.float64),
        ),
        # 3. GDP shortfall funded by GTP + H2O hydrolysis -> exact [+1,-1,+1,-1,+1]*shortfall.
        (
            np.asarray([10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64),
            np.asarray([4, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64),
            np.asarray([1.0, 4.0, 0.0, 3.0, 0.0], dtype=np.float64),
        ),
        # 4. GDP shortfall capped by H2O == 0 even when GTP is abundant.
        (
            np.asarray([10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64),
            np.asarray([4, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64),
            np.asarray([2.0, 100.0, 0.0, 0.0, 0.0], dtype=np.float64),
        ),
        # 5. Depolymerization releases GTP (n_gtp . de < 0) which then funds hydrolysis with H2O.
        (
            np.asarray([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], dtype=np.int64),
            np.asarray([4, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64),
            np.asarray([0.0, 0.0, 0.0, 5.0, 0.0], dtype=np.float64),
        ),
        # 6. All-zero proposed activated & GDP-bound counts (boundary of both guards).
        (
            np.asarray([0, 5, 4, 0, 0, 0, 0, 0, 0, 0, 1], dtype=np.int64),
            np.asarray([18, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int64),
            np.asarray([0.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64),
        ),
    ]

    for idx, (e0, proposed, s0) in enumerate(cases):
        oc_e, oc_s = proc.apply_substrate_limits(
            enzymes=proposed, substrates=s0, current_counts=e0
        )
        ref_e, ref_s = _literal_matlab_apply_substrate_limits(
            enzymes=proposed, substrates=s0, current_counts=e0
        )
        np.testing.assert_array_equal(oc_e, ref_e, err_msg=f"case {idx}: enzyme mismatch vs MATLAB")
        np.testing.assert_allclose(oc_s, ref_s, rtol=0.0, atol=0.0, err_msg=f"case {idx}: substrate mismatch vs MATLAB")
        assert np.all(oc_e >= 0) and np.all(oc_s >= 0.0)
        assert int(np.dot(proc.n_monomers, oc_e - e0)) == 0

        # Exact byproduct algebra: PI == H == -H2O == shortfall >= 0.
        ds = oc_s - s0
        shortfall = float(ds[2])  # PI
        assert shortfall >= 0.0
        assert float(ds[4]) == pytest.approx(shortfall, abs=0.0)  # H
        assert float(ds[3]) == pytest.approx(-shortfall, abs=0.0)  # H2O
        assert float(ds[0]) == pytest.approx(-float(np.dot(proc.n_gdp, oc_e - e0)) + shortfall, abs=0.0)
        assert float(ds[1]) == pytest.approx(-float(np.dot(proc.n_gtp, oc_e - e0)) - shortfall, abs=0.0)


# ---------------------------------------------------------------------------
# 4. RNG discipline, Cytokinesis R24 shared polymer contract, and CellMassProjection
# ---------------------------------------------------------------------------


def test_explicit_rng_discipline_no_global_numpy_random() -> None:
    """Verify no global np.random calls in module AST and bit-identical global RNG isolation."""
    tree = ast.parse(_FTSZ_MODULE_PATH.read_text(encoding="utf-8"))
    forbidden_hits: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            attr = node.func.attr
            val = node.func.value
            if (
                attr in _FORBIDDEN_GLOBAL_NP_RANDOM_CALLS
                and isinstance(val, ast.Attribute)
                and val.attr == "random"
            ):
                forbidden_hits.append(f"line {node.lineno}: random.{attr}")
    assert not forbidden_hits, f"Forbidden global np.random calls found: {forbidden_hits}"

    # Runtime isolation: global np.random state untouched + seeded determinism.
    global_before = np.random.get_state()
    p1 = KarrFtsZPolymerizationProcess({"rng_seed": 17})
    p2 = KarrFtsZPolymerizationProcess({"rng_seed": 17})
    counts = p1._initial_enzyme_counts.copy()
    state = _flat_state(
        p1,
        enzyme_counts=counts,
        global_substrates={"GDP": 0.0, "GTP": 50_000.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
        allocated_substrates={"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
    )
    u1 = p1.next_update(1.0, deepcopy(state))
    u2 = p2.next_update(1.0, deepcopy(state))
    global_after = np.random.get_state()

    assert global_before[0] == global_after[0]
    assert np.array_equal(global_before[1], global_after[1])
    assert global_before[2:] == global_after[2:]
    assert u1 == u2


def test_canonical_protein_and_complex_state_handoff_for_cytokinesis_and_chassis() -> None:
    """Canonical FtsZ monomer/complex ownership (FtsZPolymerization_flat.mat & Cytokinesis_flat.mat).

    - MG_224_MONOMER (enzymeMonomerLocalIndexs = [1]) lives in `protein.counts`.
    - MG_224_MONOMER_GDP .. MG_224_9MER_GTP (enzymeComplexLocalIndexs = [2..11])
      live in `complex.counts`, directly supplying Cytokinesis (R24) with
      MG_224_9MER_GTP, MG_224_MONOMER_GTP, and MG_224_MONOMER_GDP.
    - Chassis v5 and v6 must wire FtsZ to `protein` and `complex` and seed
      `complex.counts["MG_224_*"]` from the canonical fixture.
    """
    ftsz_fx = _load_fixture_dict(_FTSZ_FIXTURE_PATH)
    cyt_fx = _load_fixture_dict(_CYT_FIXTURE_PATH)
    ftsz_wids = [str(w) for w in ftsz_fx["enzymeWholeCellModelIDs"]]
    cyt_wids = [str(w) for w in cyt_fx["enzymeWholeCellModelIDs"]]
    monomer_wid = ftsz_wids[0]
    complex_wids = ftsz_wids[1:]
    shared_with_cytokinesis = sorted(set(complex_wids) & set(cyt_wids))
    assert shared_with_cytokinesis == [
        "MG_224_9MER_GTP",
        "MG_224_MONOMER_GDP",
        "MG_224_MONOMER_GTP",
    ]

    # 1. Direct process call with canonical protein/complex stores must read & emit into them.
    proc = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    counts = np.asarray([20, 10, 6, 1, 1, 2, 3, 5, 8, 12, 20], dtype=np.int64)
    state = _canonical_state(
        proc,
        enzyme_counts=counts,
        global_substrates={"GDP": 0.0, "GTP": 50_000.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
        allocated_substrates={"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
    )
    update = proc.next_update(1.0, state)
    assert "protein" in update and "counts" in update["protein"], (
        "FtsZPolymerization must write MG_224_MONOMER delta into canonical protein.counts"
    )
    assert "complex" in update and "counts" in update["complex"], (
        "FtsZPolymerization must write MG_224_* polymer/nucleotide-bound deltas into "
        "canonical complex.counts for Cytokinesis (R24) and CellMassProjection"
    )
    assert set(update["protein"]["counts"]).issubset({monomer_wid})
    assert set(update["complex"]["counts"]).issubset(set(complex_wids))

    # 2. Chassis v5 & v6 must wire FtsZ to canonical protein/complex stores and seed MG_224_*.
    v5 = build_karr_chassis_v5(time_step_s=1.0, emit_step_s=1.0)
    v6 = build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)
    for label, topo, init_state in (
        ("v5", v5.topology, v5.initial_state),
        ("v6", v6.topology, dict(v6.initial_state)),
    ):
        ftsz_nodes = [k for k in topo if "ftsz" in k.lower()]
        assert ftsz_nodes, f"{label}: missing FtsZ topology entry"
        mapped_ports = set()
        for node in ftsz_nodes:
            node_topo = topo[node]
            if isinstance(node_topo, dict):
                mapped_ports.update(node_topo.keys())
        assert {"protein", "complex"}.issubset(mapped_ports), (
            f"{label}: FtsZ topology ports {sorted(mapped_ports)} omit canonical protein/complex"
        )
        complex_init = init_state.get("complex", {}).get("counts", {})
        missing_wids = [w for w in complex_wids if w not in complex_init]
        assert not missing_wids, (
            f"{label}: initial_state['complex']['counts'] missing canonical FtsZ complex WIDs: "
            f"{missing_wids}"
        )


def test_cohort1_cell_mass_projection_conservation_across_ftsz_update() -> None:
    """Cohort-1 CellMassProjection must conserve exact physical mass (Da & g) across FtsZ updates.

    Because MG_224_MONOMER_GDP == MG_224_MONOMER + GDP, MG_224_kMER_GTP == k*(MG_224_MONOMER + GTP),
    and GTP + H2O == GDP + PI + H in Karr's molecular-weight tables, updating canonical
    substrates + protein.counts + complex.counts must preserve CellMassProjection.compute(state)
    to machine precision (< 1e-6 Da).
    """
    m1, m2, m3 = km.load_default(), tx.load_default(), tl.load_default()
    projection = CellMassProjection.build(m1, m2, m3)

    proc = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    counts = np.asarray([20, 10, 6, 1, 1, 2, 3, 5, 8, 12, 20], dtype=np.int64)
    state = _canonical_state(
        proc,
        enzyme_counts=counts,
        global_substrates={"GDP": 100.0, "GTP": 5_000.0, "PI": 100.0, "H2O": 10_000.0, "H": 100.0},
        allocated_substrates={"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0},
    )

    mass_before = projection.compute(state)
    update = proc.next_update(1.0, state)

    # Apply ONLY the canonical physical stores that CellMassProjection reads.
    state_after = deepcopy(state)
    for wid, delta in update.get("substrates", {}).items():
        state_after["substrates"][wid] = float(state_after["substrates"].get(wid, 0.0)) + float(delta)
    for wid, delta in update.get("protein", {}).get("counts", {}).items():
        state_after["protein"]["counts"][wid] = (
            float(state_after["protein"]["counts"].get(wid, 0.0)) + float(delta)
        )
    for wid, delta in update.get("complex", {}).get("counts", {}).items():
        state_after["complex"]["counts"][wid] = (
            float(state_after["complex"]["counts"].get(wid, 0.0)) + float(delta)
        )

    # Non-vacuity: substrates actually changed so conservation is genuinely tested.
    sub_deltas = update.get("substrates", {})
    assert any(abs(float(v)) > 0.0 for v in sub_deltas.values()), (
        "Non-vacuity guard failed: no substrates changed during FtsZ update"
    )

    mass_after = projection.compute(state_after)
    before_da = float(mass_before.extra["substrate_da"] + mass_before.extra["protein_da"])
    after_da = float(mass_after.extra["substrate_da"] + mass_after.extra["protein_da"])
    assert abs(after_da - before_da) < 1.0e-6, (
        f"Cohort-1 CellMassProjection leaked {after_da - before_da:.6f} Da across FtsZ update "
        f"(sub_da delta={mass_after.extra['substrate_da'] - mass_before.extra['substrate_da']:.6f}, "
        f"prot_da delta={mass_after.extra['protein_da'] - mass_before.extra['protein_da']:.6f})"
    )
    assert abs(mass_after.total_g - mass_before.total_g) < 1.0e-24
