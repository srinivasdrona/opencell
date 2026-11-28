"""Tranche-3 ReplicationInitiation independent source-derived regression contract.

Frozen AUTHOR-stage contract derived directly from primary Karr 2012 sources:
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/ReplicationInitiation.m``
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/@Simulation/evolveState.m``
- ``data/karr_fixtures/per_process/ReplicationInitiation_flat.mat``
- ``data/karr_fixtures/per_process/ProteinComplex_flat.mat``
- ``data/karr_fixtures/per_process/ProteinMonomer_flat.mat``

Scope:
1. Exact polymer-based ATP/H2O ``calcResourceRequirements_Current`` formulas
   executing BEFORE allocation in the same tick (no 1-tick lag) plus zero-grant
   anti-oracle control.
2. Exact DnaA activation, polymer hydrolysis (water-clipped, PI/H byproducts,
   no ADP), fixture-derived membrane-lipid reactivation (``ATP -> ADP``),
   shared single allocated ATP budget across step 1 and step 9, and ADP-capped
   polymer stoichiometry on same-tick release.
3. Complete M. genitalium origin complex (R1-R5 + 7mer/8mer/9mer boxes;
   Karr M. genitalium models R1-R5 rather than E. coli I1-I3), shared
   ``ChromosomeStore`` (``complexBoundSites``, ``polymerizedRegions``,
   supercoiling gate, initiation trigger), canonical ``complex.counts`` port
   ownership, and explicit RNG discipline (zero global ``np.random``).
4. Cohort-1 ``CellMassProjection`` conservation (0.0 Da mass balance across
   activation, hydrolysis, and reactivation), M200 catalog/entrypoint contract
   alignment (``M_ticks == 200``, rejecting M=100 substitution), and
   reconciliation of ``data/schemas/per_process_wiring/ReplicationInitiation.yaml``
   against every open item in ``REPLINIT-DEVIATIONS``.
"""

from __future__ import annotations

import ast
import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import yaml
from scipy.io import loadmat
from vivarium.core.engine import Engine

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod in list(sys.modules):
            if _mod == "opencell" or _mod.startswith("opencell."):
                del sys.modules[_mod]

_HELPER_DIR = Path(__file__).resolve().parent
if str(_HELPER_DIR) not in sys.path:
    sys.path.insert(0, str(_HELPER_DIR))

import _l2_2_repinit_runner_entrypoint as repinit_entrypoint  # noqa: E402
import _l2_2_repinit_runner_helpers as repinit_helpers  # noqa: E402

import opencell  # noqa: E402
from opencell.analysis.cell_mass import CellMassProjection  # noqa: E402
from opencell.m1 import karr_metabolism as km  # noqa: E402
from opencell.m2 import transcription as tx  # noqa: E402
from opencell.m3 import translation as tl  # noqa: E402
from opencell.state.chromosome_store import SparseTriplet  # noqa: E402
from opencell.vivarium.karr_allocation_step import KarrAllocationStep  # noqa: E402
from opencell.vivarium.karr_composite import build_karr_chassis_v6  # noqa: E402
from opencell.vivarium.karr_replication_initiation import (  # noqa: E402
    KarrReplicationInitiationProcess,
)

for _module in (opencell, sys.modules[KarrReplicationInitiationProcess.__module__]):
    assert Path(_module.__file__).resolve().is_relative_to(_REPO_ROOT), (
        f"Imported {_module.__name__} outside assigned worktree {_REPO_ROOT}: {_module.__file__}"
    )

_FIXTURE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "ReplicationInitiation_flat.mat"
_WIRING_YAML_PATH = _REPO_ROOT / "data" / "schemas" / "per_process_wiring" / "ReplicationInitiation.yaml"
_CATALOG_PATH = _REPO_ROOT / "docs" / "phase_f" / "l2_2_design_a" / "PROCESS_CATALOG.yaml"
_PROCESS_SOURCE_PATH = _REPO_ROOT / "opencell" / "vivarium" / "karr_replication_initiation.py"


class _GuardedSubstrates(dict[str, float]):
    """Raise if production code reads blocked global substrate keys instead of allocated grants."""

    def __init__(self, values: dict[str, float], blocked_wids: tuple[str, ...]) -> None:
        super().__init__(values)
        self._blocked_wids = frozenset(blocked_wids)

    def get(self, key: str, default: Any = None) -> Any:
        if key in self._blocked_wids:
            raise AssertionError(f"Zero-grant anti-oracle violation: global substrates.get({key!r})")
        return super().get(key, default)

    def __getitem__(self, key: str) -> float:
        if key in self._blocked_wids:
            raise AssertionError(f"Zero-grant anti-oracle violation: global substrates[{key!r}]")
        return super().__getitem__(key)


def _load_fixture_truth() -> dict[str, Any]:
    fx = loadmat(str(_FIXTURE_PATH), simplify_cells=True)["data"]["fixture"]
    states = fx["states"]
    mass_state = next(s for s in states if s.get("x_class_", "").endswith(".CellMass"))
    geom_state = next(s for s in states if s.get("x_class_", "").endswith(".CellGeometry"))
    # Compartment.membraneIndexs == 4 (1-based) -> index 3 (0-based) in metaboliteWt.
    membrane_wt_g = float(np.asarray(mass_state["metaboliteWt"], dtype=np.float64).reshape(-1)[3])
    volume_l = float(geom_state["volume"])
    r12345_0based = (np.asarray(fx["dnaABoxIndexs_R12345"], dtype=np.int64).reshape(-1) - 1).tolist()
    box_positions_0based = np.asarray(fx["dnaABoxStartPositions"], dtype=np.int64).reshape(-1) - 1
    return {
        "substrate_wids": [str(w) for w in np.atleast_1d(fx["substrateWholeCellModelIDs"])],
        "enzyme_wids": [str(w) for w in np.atleast_1d(fx["enzymeWholeCellModelIDs"])],
        "enzyme_global_indexs": np.asarray(fx["enzymeGlobalIndexs"], dtype=np.int64).reshape(-1),
        "kb1ATP": float(fx["kb1ATP"]),
        "kb2ATP": float(fx["kb2ATP"]),
        "kb1ADP": float(fx["kb1ADP"]),
        "kb2ADP": float(fx["kb2ADP"]),
        "kd1ATP": float(fx["kd1ATP"]),
        "kd1ADP": float(fx["kd1ADP"]),
        "k_Regen": float(fx["k_Regen"]),
        "K_Regen_P4": float(fx["K_Regen_P4"]),
        "membrane_wt_g": membrane_wt_g,
        "volume_l": volume_l,
        "membrane_conc_g_per_l": membrane_wt_g / volume_l,
        "n_boxes": int(box_positions_0based.size),
        "n_7mer": int(np.atleast_1d(fx["dnaABoxIndexs_7mer"]).size),
        "n_8mer": int(np.atleast_1d(fx["dnaABoxIndexs_8mer"]).size),
        "n_9mer": int(np.atleast_1d(fx["dnaABoxIndexs_9mer"]).size),
        "r12345_indices": r12345_0based,
        "r12345_positions": [int(box_positions_0based[idx]) for idx in r12345_0based],
    }


def _complex_enzyme_wids(process: KarrReplicationInitiationProcess) -> list[str]:
    return [wid for wid in process.enzyme_wids if wid != process.dnaa_wid]


def _make_bound_triplet(
    process: KarrReplicationInitiationProcess,
    entries: list[tuple[int, int, int]],
) -> dict[str, Any]:
    if not entries:
        return SparseTriplet.empty(*process.chromosome_shape).to_state()
    positions = np.asarray([pos for pos, _, _ in entries], dtype=np.int64)
    strands = np.asarray([strand for _, strand, _ in entries], dtype=np.int8)
    values = np.asarray([val for _, _, val in entries], dtype=np.int32)
    return SparseTriplet(
        positions=positions,
        strands=strands,
        values=values,
        shape=process.chromosome_shape,
    ).to_state()


def _explicit_state(
    process: KarrReplicationInitiationProcess,
    *,
    free_enzymes: dict[str, float] | None = None,
    bound_entries: list[tuple[int, int, int]] | None = None,
    allocated_atp: float = 0.0,
    allocated_water: float = 0.0,
    global_substrates: dict[str, float] | None = None,
    supercoiled: bool = False,
    replication_state: str = "idle",
) -> dict[str, Any]:
    chrom = process.build_default_chromosome_state(
        replication_state=replication_state,
        supercoiled=supercoiled,
    )
    if bound_entries:
        chrom["complexBoundSites"] = _make_bound_triplet(process, bound_entries)

    enzymes = {wid: 0.0 for wid in process.enzyme_wids}
    if free_enzymes:
        for wid, count in free_enzymes.items():
            enzymes[wid] = float(count)

    bound_enzymes = {wid: 0.0 for wid in process.enzyme_wids}
    global_to_wid = {
        int(process.enzyme_global_indexs[idx]): wid
        for idx, wid in enumerate(process.enzyme_wids)
        if wid != process.dnaa_wid
    }
    for _, _, gidx in bound_entries or ():
        wid = global_to_wid.get(int(gidx))
        if wid is not None:
            bound_enzymes[wid] += 1.0

    substrates: dict[str, float] = {wid: 0.0 for wid in process.substrate_wids}
    if global_substrates is not None:
        if isinstance(global_substrates, _GuardedSubstrates):
            substrates = global_substrates
        else:
            for wid, val in global_substrates.items():
                substrates[wid] = float(val)

    return {
        "chromosome": chrom,
        "protein": {"counts": {process.dnaa_wid: float(enzymes[process.dnaa_wid])}},
        "complex": {"counts": {wid: float(enzymes[wid]) for wid in _complex_enzyme_wids(process)}},
        "enzymes": enzymes,
        "boundEnzymes": bound_enzymes,
        "substrates": substrates,
        "requests": {process.name: {process.atp_wid: 0.0, process.water_wid: 0.0}},
        "substrates_allocated": {
            process.name: {
                process.atp_wid: float(allocated_atp),
                process.water_wid: float(allocated_water),
            }
        },
    }


def _apply_mass_state_update(state: dict[str, Any], update: dict[str, Any]) -> None:
    for wid, delta in update.get("substrates", {}).items():
        state["substrates"][wid] = float(state["substrates"].get(wid, 0.0)) + float(delta)
    for wid, delta in update.get("protein", {}).get("counts", {}).items():
        state["protein"]["counts"][wid] = float(state["protein"]["counts"].get(wid, 0.0)) + float(delta)
    for wid, delta in update.get("complex", {}).get("counts", {}).items():
        state["complex"]["counts"][wid] = float(state["complex"]["counts"].get(wid, 0.0)) + float(delta)


@pytest.fixture(scope="module")
def chassis_and_mass_bundle() -> dict[str, Any]:
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()
    mass_proj = CellMassProjection.build(m1, m2, m3)
    chassis = build_karr_chassis_v6(
        m1_model=m1,
        m2_model=m2,
        m3_model=m3,
        time_step_s=1.0,
        emit_step_s=1.0,
        enable_pool_replenishment=False,
    )
    return {
        "m1": m1,
        "m2": m2,
        "m3": m3,
        "mass_proj": mass_proj,
        "chassis": chassis,
    }


# ---------------------------------------------------------------------------
# 1. calcResourceRequirements_Current, same-tick allocation, zero-grant control
# ---------------------------------------------------------------------------


def test_calc_resource_requirements_exact_matlab_formula_atp_and_polymer_h2o() -> None:
    """ReplicationInitiation.m:495-503:
      req(ATP) = enzymes(DnaA) + enzymes(1mer_ADP) + boundEnzymes(1mer_ADP)
      req(H2O) = (2:7) * enzymes(DnaA_polymer_ATP)
    """
    process = KarrReplicationInitiationProcess({"rng_seed": 1})
    g_1adp = int(process.enzyme_global_indexs[process.enzyme_index_dnaa_1mer_adp])
    # Place 4 bound DnaA-ADP 1mers on distinct non-OriC DnaA boxes.
    non_oric_indices = [idx for idx in range(process.n_sites) if idx not in set(process.r12345_indices)]
    bound_entries = [
        (int(process._dnaa_box_positions[non_oric_indices[i]]), 0, g_1adp)
        for i in range(4)
    ]

    state = _explicit_state(
        process,
        free_enzymes={
            "MG_469_MONOMER": 7.0,
            "MG_469_1MER_ADP": 3.0,
            "MG_469_1MER_ATP": 11.0,  # Monomer ATP MUST NOT contribute to H2O request.
            "MG_469_2MER_ATP": 1.0,
            "MG_469_4MER_ATP": 2.0,
            "MG_469_7MER_ATP": 3.0,
        },
        bound_entries=bound_entries,
        allocated_atp=0.0,
        allocated_water=0.0,
        supercoiled=False,
    )
    # Zero allocation + supercoiled=False + high seed keeps counts fixed while testing requests.
    process.kd_atp = 0.0
    update = process.next_update(1.0, state)
    req = update["requests"][process.name]

    expected_atp = 7.0 + 3.0 + 4.0  # free DnaA + free 1mer_ADP + bound 1mer_ADP
    expected_h2o = 2.0 * 1.0 + 4.0 * 2.0 + 7.0 * 3.0  # (2:7) * polymer_ATP = 31

    assert float(req[process.atp_wid]) == pytest.approx(expected_atp, abs=0.0), (
        f"ATP request must match ReplicationInitiation.m:498-501 "
        f"(free DnaA + free 1mer_ADP + bound 1mer_ADP = {expected_atp}), got {req[process.atp_wid]}"
    )
    assert float(req[process.water_wid]) == pytest.approx(expected_h2o, abs=0.0), (
        f"H2O request must match ReplicationInitiation.m:502 "
        f"((2:7)*polymer_ATP = {expected_h2o}, excluding 1mer_ATP=11), got {req[process.water_wid]}"
    )

    # Second probe: free 1mer_ATP > 0 with ZERO free polymers MUST request H2O == 0.
    state_no_pol = _explicit_state(
        process,
        free_enzymes={"MG_469_1MER_ATP": 15.0, "MG_469_MONOMER": 0.0, "MG_469_1MER_ADP": 0.0},
        bound_entries=bound_entries[:1],
        allocated_atp=0.0,
        allocated_water=0.0,
        supercoiled=False,
    )
    req_no_pol = process.next_update(1.0, state_no_pol)["requests"][process.name]
    assert float(req_no_pol[process.atp_wid]) == pytest.approx(1.0, abs=0.0)
    assert float(req_no_pol[process.water_wid]) == pytest.approx(0.0, abs=0.0)


def test_chassis_same_tick_request_allocation_evolve_no_one_tick_lag(
    chassis_and_mass_bundle: dict[str, Any],
) -> None:
    """@Simulation/evolveState.m:24-73 + RI-S6-02:
    In the live chassis, ReplicationInitiation MUST emit calcResourceRequirements_Current
    BEFORE karr_allocation_step and evolve AFTER allocation in the SAME tick (tick 1),
    rather than lagging by 1 tick behind embedded next_update request emission.
    """
    chassis = chassis_and_mass_bundle["chassis"]

    rep_proc_keys = [k for k in chassis.processes if "replication_initiation" in k or "rep_init" in k]
    rep_step_keys = [k for k in chassis.steps if "replication_initiation" in k or "rep_init" in k]
    assert rep_proc_keys, "Chassis must register karr_replication_initiation process"

    # Must have an evolution step (after karr_allocation_step) or a request calculator step
    # (before karr_allocation_step) wired into the chassis flow so request -> alloc -> evolve
    # executes in the same tick.
    assert rep_step_keys, (
        "Chassis has no ReplicationInitiation request-calculator or post-allocation evolution "
        f"Step in chassis.steps (only plain process {rep_proc_keys}); allocation lags by 1 tick."
    )

    mini_processes = {k: deepcopy(chassis.processes[k]) for k in rep_proc_keys}
    mini_steps: dict[str, Any] = {}
    for k in rep_step_keys:
        step_obj = deepcopy(chassis.steps[k])
        # Rebind any shared process reference when the step wraps a RequestProcess.
        for attr_name, attr_val in list(vars(step_obj).items()):
            if (
                isinstance(attr_val, KarrReplicationInitiationProcess)
                and getattr(attr_val, "name", None) in mini_processes
            ):
                setattr(step_obj, attr_name, mini_processes[attr_val.name])
        mini_steps[k] = step_obj

    alloc_step = KarrAllocationStep(
        {
            "consumer_processes": [("karr_replication_initiation", ["ATP", "H2O"])],
            "substrate_wids": ["ATP", "ADP", "PI", "H2O", "H"],
        }
    )
    mini_steps["karr_allocation_step"] = alloc_step

    mini_topology: dict[str, Any] = {
        k: deepcopy(chassis.topology[k]) for k in (*rep_proc_keys, *rep_step_keys)
    }
    mini_topology["karr_allocation_step"] = {
        "substrates": ("substrates",),
        "requests": ("requests",),
        "substrates_allocated": ("substrates_allocated",),
    }

    active_step_names = set(mini_steps)
    mini_flow: dict[str, list[tuple[str, ...]]] = {}
    for step_name in active_step_names:
        deps = [
            dep
            for dep in chassis.flow.get(step_name, [])
            if dep and dep[0] in active_step_names
        ]
        mini_flow[step_name] = deps

    base_proc = KarrReplicationInitiationProcess({"rng_seed": 1})
    chrom_init = base_proc.build_default_chromosome_state(replication_state="idle", supercoiled=False)
    initial_state: dict[str, Any] = {
        "chromosome": chrom_init,
        "protein": {"counts": {base_proc.dnaa_wid: 6.0}},
        "complex": {
            "counts": {
                wid: (2.0 if wid == "MG_469_7MER_ATP" else 0.0)
                for wid in _complex_enzyme_wids(base_proc)
            }
        },
        "enzymes": {
            wid: (6.0 if wid == base_proc.dnaa_wid else (2.0 if wid == "MG_469_7MER_ATP" else 0.0))
            for wid in base_proc.enzyme_wids
        },
        "boundEnzymes": {wid: 0.0 for wid in base_proc.enzyme_wids},
        "substrates": {"ATP": 500.0, "ADP": 0.0, "PI": 0.0, "H2O": 500.0, "H": 0.0},
        "requests": {"karr_replication_initiation": {"ATP": 0.0, "H2O": 0.0}},
        "substrates_allocated": {"karr_replication_initiation": {"ATP": 0.0, "H2O": 0.0}},
    }
    # Preserve any phase store key initialized by the chassis.
    for key, val in chassis.state.get_value().items():
        if "replication_initiation" in str(key) or "rep_init" in str(key):
            initial_state.setdefault(key, deepcopy(val))

    mini_engine = Engine(
        processes=mini_processes,
        steps=mini_steps,
        flow=mini_flow,
        topology=mini_topology,
        initial_state=initial_state,
        display_info=False,
    )
    mini_engine.update(1.0)
    after = mini_engine.state.get_value()

    # Exact tick-1 contract under MATLAB @Simulation/evolveState.m:35-37 (A1 uncapped
    # proportional share for sole consumer against oversupplied pool=500.0):
    #   req(ATP)=6, req(H2O)=14 -> alloc(ATP)=500, alloc(H2O)=500 ->
    #   step 1 activates 6 MG_469_MONOMER (-6 ATP),
    #   step 2 hydrolyzes 2x7mer (-14 H2O, +14 PI, +14 H, +14 1mer_ADP),
    #   step 9 reactivates n_regen = stochasticRound(14 * regen_rate) in {0, 1}
    #   using remaining_atp = 494 (-n_regen ATP, +n_regen ADP).
    assert float(after["requests"]["karr_replication_initiation"]["ATP"]) == pytest.approx(6.0, abs=0.0)
    assert float(after["requests"]["karr_replication_initiation"]["H2O"]) == pytest.approx(14.0, abs=0.0)
    assert float(after["substrates_allocated"]["karr_replication_initiation"]["ATP"]) == pytest.approx(500.0, abs=0.0)
    assert float(after["substrates_allocated"]["karr_replication_initiation"]["H2O"]) == pytest.approx(500.0, abs=0.0)
    n_regen = int(np.rint(float(after["substrates"]["ADP"])))
    assert n_regen in (0, 1), f"Expected step-9 stochasticRound(~0.486) in {{0, 1}}, got ADP={after['substrates']['ADP']}"
    assert float(after["substrates"]["ATP"]) == pytest.approx(494.0 - n_regen, abs=0.0)
    assert float(after["substrates"]["H2O"]) == pytest.approx(486.0, abs=0.0)
    assert float(after["substrates"]["PI"]) == pytest.approx(14.0, abs=0.0)
    assert float(after["substrates"]["H"]) == pytest.approx(14.0, abs=0.0)
    assert float(after["substrates"]["ADP"]) == pytest.approx(float(n_regen), abs=0.0)
    assert float(after["protein"]["counts"][base_proc.dnaa_wid]) == pytest.approx(0.0, abs=0.0)
    assert float(after["complex"]["counts"]["MG_469_7MER_ATP"]) == pytest.approx(0.0, abs=0.0)
    assert float(after["complex"]["counts"]["MG_469_1MER_ATP"]) == pytest.approx(6.0 + n_regen, abs=0.0)
    assert float(after["complex"]["counts"]["MG_469_1MER_ADP"]) == pytest.approx(14.0 - n_regen, abs=0.0)


def test_zero_grant_anti_oracle_control_no_spontaneous_activation_hydrolysis_or_init() -> None:
    """Zero-grant anti-oracle control (ReplicationInitiation.m:506-581, 865-883):
    With substrates_allocated == {ATP: 0, H2O: 0} and supercoiled=False (even when
    global substrates holds 10,000 ATP/H2O), evolveState MUST NOT:
      - read global substrates[ATP/H2O]
      - invoke initializeStateBasedOnFinalConditions during evolveState
      - convert MG_469_MONOMER -> MG_469_1MER_ATP or bind sites without ATP/supercoiling
      - hydrolyze MG_469_7MER_ATP or reactivate MG_469_1MER_ADP.
    """
    for case_name, with_bound_site in (("empty_chromosome", False), ("prebound_chromosome", True)):
        process = KarrReplicationInitiationProcess({"rng_seed": 17})
        process.kd_atp = 0.0  # isolate zero-grant substrate/init behavior from stochastic release
        guarded_subs = _GuardedSubstrates(
            {"ATP": 10_000.0, "ADP": 0.0, "PI": 0.0, "H2O": 10_000.0, "H": 0.0},
            blocked_wids=(process.atp_wid, process.water_wid),
        )
        g_1atp = int(process.enzyme_global_indexs[process.enzyme_index_dnaa_1mer_atp])
        bound_entries = [(int(process._dnaa_box_positions[0]), 0, g_1atp)] if with_bound_site else []
        state = _explicit_state(
            process,
            free_enzymes={
                "MG_469_MONOMER": 10.0,
                "MG_469_7MER_ATP": 2.0,
                "MG_469_1MER_ADP": 5.0,
            },
            bound_entries=bound_entries,
            allocated_atp=0.0,
            allocated_water=0.0,
            global_substrates=guarded_subs,
            supercoiled=False,
        )

        update = process.next_update(1.0, state)

        assert update.get("substrates", {}) == {}, (
            f"[{case_name}] zero-grant tick must emit no substrate deltas, got {update.get('substrates')}"
        )
        assert update.get("enzymes", {}) == {}, (
            f"[{case_name}] zero-grant tick must not mutate free enzyme pools "
            f"(no spontaneous init/activation/hydrolysis/reactivation), got {update.get('enzymes')}"
        )
        assert update.get("boundEnzymes", {}) == {}, (
            f"[{case_name}] zero-grant supercoiled=False tick must not bind/mutate boundEnzymes, "
            f"got {update.get('boundEnzymes')}"
        )
        assert "complexBoundSites" not in update.get("chromosome", {}), (
            f"[{case_name}] zero-grant supercoiled=False tick must not mutate chromosome.complexBoundSites"
        )


# ---------------------------------------------------------------------------
# 2. Exact DnaA chemistry: shared ATP budget, hydrolysis, membrane reactivation,
#    ADP-capped polymer stoichiometry
# ---------------------------------------------------------------------------


def test_activation_and_reactivation_share_single_allocated_atp_budget() -> None:
    """ReplicationInitiation.m:547 -> 868:
    activateFreeDnaA decrements substrates(ATP) BEFORE reactivateFreeDnaAADP runs.
    With free_DnaA=5, free_1mer_ADP=200, and allocated_atp=5, step 1 exhausts all
    5 ATP, leaving 0 ATP for step 9 so total ATP consumption MUST NOT exceed 5
    and ADP production MUST be 0.
    """
    process = KarrReplicationInitiationProcess({"rng_seed": 3})
    process.kd_atp = 0.0
    g_1atp = int(process.enzyme_global_indexs[process.enzyme_index_dnaa_1mer_atp])
    state = _explicit_state(
        process,
        free_enzymes={
            "MG_469_MONOMER": 5.0,
            "MG_469_1MER_ADP": 200.0,
        },
        bound_entries=[(int(process._dnaa_box_positions[0]), 0, g_1atp)],
        allocated_atp=5.0,
        allocated_water=0.0,
        supercoiled=False,
    )

    update = process.next_update(1.0, state)
    subs = update.get("substrates", {})

    assert float(subs.get("ATP", 0.0)) == pytest.approx(-5.0, abs=0.0), (
        f"ATP double-spend: allocated_atp=5.0 but total ATP delta was {subs.get('ATP', 0.0)}"
    )
    assert float(subs.get("ADP", 0.0)) == pytest.approx(0.0, abs=0.0), (
        f"Step 9 reactivated with exhausted ATP budget: ADP delta={subs.get('ADP', 0.0)}"
    )


def test_polymer_hydrolysis_exact_stoichiometry_no_adp_and_water_clipping() -> None:
    """ReplicationInitiation.m:560-581:
    Free ATP polymers (2..7mer) hydrolyze as:
      k-mer_ATP + k H2O -> k 1mer_ADP + k PI + k H   (ZERO substrate ADP!)
    and scarce H2O clips whole polymer molecules iteratively without partial splitting.
    """
    # Subcase A: abundant water -> 1*2mer + 2*7mer = 16 monomers hydrolyzed
    p_full = KarrReplicationInitiationProcess({"rng_seed": 5})
    p_full.kd_atp = 0.0
    g_1atp = int(p_full.enzyme_global_indexs[p_full.enzyme_index_dnaa_1mer_atp])
    state_full = _explicit_state(
        p_full,
        free_enzymes={"MG_469_2MER_ATP": 1.0, "MG_469_7MER_ATP": 2.0},
        bound_entries=[(int(p_full._dnaa_box_positions[0]), 0, g_1atp)],
        allocated_atp=0.0,
        allocated_water=100.0,
        supercoiled=False,
    )
    upd_full = p_full.next_update(1.0, state_full)
    subs_full = upd_full.get("substrates", {})
    assert float(subs_full.get("H2O", 0.0)) == pytest.approx(-16.0, abs=0.0)
    assert float(subs_full.get("PI", 0.0)) == pytest.approx(16.0, abs=0.0)
    assert float(subs_full.get("H", 0.0)) == pytest.approx(16.0, abs=0.0)
    assert float(subs_full.get("ADP", 0.0)) == pytest.approx(0.0, abs=0.0)
    assert float(subs_full.get("ATP", 0.0)) == pytest.approx(0.0, abs=0.0)
    assert float(upd_full["enzymes"].get("MG_469_2MER_ATP", 0.0)) == pytest.approx(-1.0, abs=0.0)
    assert float(upd_full["enzymes"].get("MG_469_7MER_ATP", 0.0)) == pytest.approx(-2.0, abs=0.0)
    assert float(upd_full["enzymes"].get("MG_469_1MER_ADP", 0.0)) == pytest.approx(16.0, abs=0.0)

    # Subcase B: scarce water (9 H2O for two 7mers requiring 14 H2O) -> exactly one whole 7mer
    p_clip = KarrReplicationInitiationProcess({"rng_seed": 5})
    p_clip.kd_atp = 0.0
    state_clip = _explicit_state(
        p_clip,
        free_enzymes={"MG_469_7MER_ATP": 2.0},
        bound_entries=[(int(p_clip._dnaa_box_positions[0]), 0, g_1atp)],
        allocated_atp=0.0,
        allocated_water=9.0,
        supercoiled=False,
    )
    upd_clip = p_clip.next_update(1.0, state_clip)
    subs_clip = upd_clip.get("substrates", {})
    assert float(subs_clip.get("H2O", 0.0)) == pytest.approx(-7.0, abs=0.0)
    assert float(subs_clip.get("PI", 0.0)) == pytest.approx(7.0, abs=0.0)
    assert float(subs_clip.get("H", 0.0)) == pytest.approx(7.0, abs=0.0)
    assert float(subs_clip.get("ADP", 0.0)) == pytest.approx(0.0, abs=0.0)
    assert float(upd_clip["enzymes"].get("MG_469_7MER_ATP", 0.0)) == pytest.approx(-1.0, abs=0.0)
    assert float(upd_clip["enzymes"].get("MG_469_1MER_ADP", 0.0)) == pytest.approx(7.0, abs=0.0)


def test_reactivation_uses_fixture_membrane_concentration_and_emits_atp_to_adp() -> None:
    """ReplicationInitiation.m:866-883 + ReplicationInitiation_flat.mat:
    membraneConc = mass.metaboliteWt(1, membraneIndexs) / geometry.volume (~18.783 g/L),
    NOT a hardcoded 0.03 g/L naked literal.
    Reactivation consumes ATP and produces ADP 1:1 with zero PI/H2O/H deltas.
    """
    truth = _load_fixture_truth()
    membrane_conc = truth["membrane_conc_g_per_l"]
    expected_rate = (truth["k_Regen"] / 3600.0 * membrane_conc) / (
        truth["K_Regen_P4"] + membrane_conc
    )
    n_free_adp = 1_000
    expected_target = float(n_free_adp) * expected_rate * 1.0  # ~34.689
    lo = int(np.floor(expected_target))
    hi = int(np.ceil(expected_target))

    process = KarrReplicationInitiationProcess({"rng_seed": 7})
    process.kd_atp = 0.0
    g_1atp = int(process.enzyme_global_indexs[process.enzyme_index_dnaa_1mer_atp])
    state = _explicit_state(
        process,
        free_enzymes={"MG_469_1MER_ADP": float(n_free_adp)},
        bound_entries=[(int(process._dnaa_box_positions[0]), 0, g_1atp)],
        allocated_atp=1_000.0,
        allocated_water=0.0,
        supercoiled=False,
    )

    update = process.next_update(1.0, state)
    subs = update.get("substrates", {})
    n_atp_consumed = -int(np.rint(float(subs.get("ATP", 0.0))))
    n_adp_produced = int(np.rint(float(subs.get("ADP", 0.0))))

    assert n_atp_consumed == n_adp_produced, (
        f"Reactivation must satisfy 1:1 ATP->ADP stoichiometry; got ATP={-n_atp_consumed}, ADP={n_adp_produced}"
    )
    assert lo <= n_atp_consumed <= hi, (
        f"Reactivation count {n_atp_consumed} disagrees with MATLAB fixture membraneConc={membrane_conc:.4f} g/L "
        f"(expected stochasticRound({expected_target:.3f}) in [{lo}, {hi}]; hardcoded 0.03 g/L yields ~21-22)"
    )
    assert float(subs.get("PI", 0.0)) == pytest.approx(0.0, abs=0.0)
    assert float(subs.get("H2O", 0.0)) == pytest.approx(0.0, abs=0.0)
    assert float(subs.get("H", 0.0)) == pytest.approx(0.0, abs=0.0)


def test_adp_polymerization_preserves_atp_count_on_same_tick_release() -> None:
    """ReplicationInitiation.m:289-307, 743-763, 792-855:
    Polymerizing 1mer_ADP onto a bound 3mer_ATP yields 4mer_3ATP_ADP (3 ATP + 1 ADP).
    Releasing 1 unit from 4mer_3ATP_ADP in the same tick MUST release 1mer_ADP and
    leave 3mer_ATP (global index 185) on complexBoundSites — NEVER 3mer_2ATP_ADP (184).
    """
    process = KarrReplicationInitiationProcess({"rng_seed": 7})
    process.kd_atp = 3600.0  # release_p == 1.0 on unprotected sites
    process.kb_adp = 1.0e6   # force ADP polymerization onto an R1-4 3mer_ATP site

    g_3atp = int(process.enzyme_global_indexs[process.enzyme_indexs_dnaa_nmer_atp[2]])  # 185
    g_3adp = int(process.enzyme_global_indexs[process.enzyme_indexs_dnaa_nmer_adp[2]])  # 184
    r1234_entries = [
        (int(process._dnaa_box_positions[idx]), 0, g_3atp)
        for idx in process.r1234_indices
    ]
    state = _explicit_state(
        process,
        free_enzymes={"MG_469_1MER_ADP": 1.0},
        bound_entries=r1234_entries,
        allocated_atp=0.0,
        allocated_water=0.0,
        supercoiled=True,
    )

    update = process.next_update(1.0, state)
    cbs_after = update.get("chromosome", {}).get("complexBoundSites", state["chromosome"]["complexBoundSites"])
    values_after = [int(v) for v in np.asarray(cbs_after["values"], dtype=np.int64).tolist()]

    assert g_3adp not in values_after, (
        f"ATP->ADP stoichiometry corruption: 4mer_3ATP_ADP same-tick release left 3mer_2ATP_ADP "
        f"(global index {g_3adp}) on chromosome instead of 3mer_ATP ({g_3atp}); values={values_after}"
    )
    assert values_after == [g_3atp] * 4, (
        f"Expected all four R1-4 sites to hold 3mer_ATP ({g_3atp}) after 3mer_ATP + 1mer_ADP -> "
        f"4mer_3ATP_ADP -> 3mer_ATP + 1mer_ADP cycle; got {values_after}"
    )
    assert update.get("boundEnzymes", {}) == {}, (
        f"Net boundEnzymes delta across polymerize+release cycle must be empty, got {update.get('boundEnzymes')}"
    )


# ---------------------------------------------------------------------------
# 3. Origin complex, shared ChromosomeStore, supercoiling gate, RNG discipline
# ---------------------------------------------------------------------------


def test_non_supercoiled_chromosome_blocks_all_binding_and_polymerization() -> None:
    """ReplicationInitiation.m:516-523:
    `if collapse(this.chromosome.supercoiled)` gates BOTH bindDnaAAxP AND
    polymerizeDnaAAxP. When supercoiled=False, zero DnaA binding may occur
    in BOTH explicit-pool mode AND monomer-only (protein.counts) mode.
    """
    # Mode A: monomer-only state (historically routed to _legacy_bind_dnaa_atp outside `if supercoiled:`)
    p_mono = KarrReplicationInitiationProcess({"rng_seed": 21})
    state_mono = {
        "chromosome": p_mono.build_default_chromosome_state(replication_state="idle", supercoiled=False),
        "protein": {"counts": {p_mono.dnaa_wid: 240.0}},
        "substrates": {wid: 0.0 for wid in p_mono.substrate_wids},
        "requests": {p_mono.name: {p_mono.atp_wid: 0.0, p_mono.water_wid: 0.0}},
        "substrates_allocated": {p_mono.name: {p_mono.atp_wid: 5_000.0, p_mono.water_wid: 5_000.0}},
    }
    for tick in range(10):
        upd = p_mono.next_update(1.0, state_mono)
        chrom_upd = upd.get("chromosome", {})
        assert chrom_upd.get("dnaa_complex_count", {}) == {}, (
            f"Tick {tick}: supercoiled=False MUST block binding in monomer-seeded mode, "
            f"got dnaa_complex_count delta {chrom_upd.get('dnaa_complex_count')}"
        )
        assert "complexBoundSites" not in chrom_upd, (
            f"Tick {tick}: supercoiled=False MUST NOT write bound complexes to chromosome.complexBoundSites"
        )
        for wid, delta in upd.get("protein", {}).get("counts", {}).items():
            state_mono["protein"]["counts"][wid] = float(state_mono["protein"]["counts"].get(wid, 0.0)) + float(delta)

    # Mode B: explicit pool state with free 1mer_ATP
    p_exp = KarrReplicationInitiationProcess({"rng_seed": 21})
    p_exp.kd_atp = 0.0
    g_1atp = int(p_exp.enzyme_global_indexs[p_exp.enzyme_index_dnaa_1mer_atp])
    state_exp = _explicit_state(
        p_exp,
        free_enzymes={"MG_469_1MER_ATP": 80.0, "MG_469_1MER_ADP": 20.0},
        bound_entries=[(int(p_exp._dnaa_box_positions[0]), 0, g_1atp)],
        allocated_atp=0.0,
        allocated_water=0.0,
        supercoiled=False,
    )
    upd_exp = p_exp.next_update(1.0, state_exp)
    assert upd_exp.get("boundEnzymes", {}) == {}
    assert "complexBoundSites" not in upd_exp.get("chromosome", {})


def test_origin_complex_writes_shared_chromosome_store_and_canonical_complex_pools(
    chassis_and_mass_bundle: dict[str, Any],
) -> None:
    """GUARD PRIVATE_ORIGIN_ONLY (ReplicationInitiation.m:28-58, 269-281, 1089-1122):
    1. Fixture geometry matches M. genitalium primary source (2283 boxes: 1 7mer,
       2133 8mer, 149 9mer; functional OriC boxes R1-R5 at exact fixture coordinates).
    2. Initiation trigger reads shared chromosome.complexBoundSites (4x 7mer_ATP at
       R1-R4 + 1mer_ATP at R5) and respects hemimethylation gating.
    3. Canonical `complex` port (for all 14 MG_469_*MER_* complexes) is declared in
       ports_schema() AND wired to ("complex",) in build_karr_chassis_v6().
    """
    truth = _load_fixture_truth()
    process = KarrReplicationInitiationProcess({"rng_seed": 11})
    process.kd_atp = 0.0

    # 1. Exact M. genitalium fixture box geometry
    assert process.n_sites == truth["n_boxes"] == 2283
    assert int(process.dnaABoxIndexs_7mer.size) == truth["n_7mer"] == 1
    assert int(process.dnaABoxIndexs_8mer.size) == truth["n_8mer"] == 2133
    assert int(process.dnaABoxIndexs_9mer.size) == truth["n_9mer"] == 149
    assert [int(process._dnaa_box_positions[idx]) for idx in process.r12345_indices] == truth["r12345_positions"]

    # 2. Shared ChromosomeStore initiation trigger (R1-4 = 7mer_ATP, R5 = 1mer_ATP)
    g_7atp = int(process.enzyme_global_indexs[process.enzyme_indexs_dnaa_nmer_atp[-1]])  # 193
    g_1atp = int(process.enzyme_global_indexs[process.enzyme_index_dnaa_1mer_atp])       # 181
    r1234_only = [(int(process._dnaa_box_positions[idx]), 0, g_7atp) for idx in process.r1234_indices]
    full_oric = [*r1234_only, (int(process._dnaa_box_positions[process.r5_index]), 0, g_1atp)]

    # Without R5: MUST NOT initiate
    upd_no_r5 = process.next_update(
        1.0,
        _explicit_state(process, bound_entries=r1234_only, supercoiled=False),
    )
    assert upd_no_r5.get("chromosome", {}).get("replication_state") != "initiating"

    # With full R1-R5 on shared complexBoundSites: MUST initiate
    upd_full = process.next_update(
        1.0,
        _explicit_state(process, bound_entries=full_oric, supercoiled=False),
    )
    assert upd_full.get("chromosome", {}).get("replication_state") == "initiating"

    # Hemimethylated OriC MUST suppress initiation
    hemi_state = _explicit_state(process, bound_entries=full_oric, supercoiled=False)
    hemi_state["chromosome"]["damagedBases"] = SparseTriplet(
        positions=np.asarray([int(process._dnaa_box_positions[process.r1234_indices[0]])], dtype=np.int64),
        strands=np.asarray([0], dtype=np.int8),
        values=np.asarray([1], dtype=np.int32),
        shape=process.chromosome_shape,
    ).to_state()
    upd_hemi = process.next_update(1.0, hemi_state)
    assert upd_hemi.get("chromosome", {}).get("replication_state") != "initiating"

    # 3. Canonical complex port in ports_schema() AND live chassis topology
    schema = process.ports_schema()
    assert "complex" in schema and "counts" in schema["complex"], (
        "KarrReplicationInitiationProcess.ports_schema() must declare canonical complex.counts port "
        "for the 14 MG_469_*MER_* DnaA complexes (not private dict / protein.counts-only fallback)"
    )
    missing_complex_wids = [
        wid for wid in _complex_enzyme_wids(process) if wid not in schema["complex"]["counts"]
    ]
    assert missing_complex_wids == [], f"Missing DnaA complexes from ports_schema()['complex']['counts']: {missing_complex_wids}"

    chassis = chassis_and_mass_bundle["chassis"]
    rep_topo_keys = [
        k for k in chassis.topology if "replication_initiation" in k or "rep_init" in k
    ]
    wired_complex = any(
        chassis.topology[k].get("complex") == ("complex",)
        for k in rep_topo_keys
    )
    observed_topologies = {k: chassis.topology[k] for k in rep_topo_keys}
    assert wired_complex, (
        "build_karr_chassis_v6() must wire ('complex',) into ReplicationInitiation topology "
        f"(observed topologies: {observed_topologies})"
    )


def test_explicit_rng_discipline_zero_global_numpy_random() -> None:
    """Repo Stochastic RNG Discipline:
    Zero np.random global state calls in karr_replication_initiation.py, zero
    mutation of np.random.get_state() at runtime, exact reproducibility under
    explicit rng_seed, and divergence under distinct seeds.
    """
    tree = ast.parse(_PROCESS_SOURCE_PATH.read_text(encoding="utf-8"))
    forbidden_calls: list[str] = []
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Attribute)
            and isinstance(node.value, ast.Attribute)
            and isinstance(node.value.value, ast.Name)
            and node.value.value.id in {"np", "numpy"}
            and node.value.attr == "random"
        ):
            forbidden_calls.append(f"{node.value.value.id}.random.{node.attr} (line {node.lineno})")
    assert forbidden_calls == [], f"Forbidden np.random usage found: {forbidden_calls}"

    global_before = np.random.get_state()

    p1 = KarrReplicationInitiationProcess({"rng_seed": 19})
    p2 = KarrReplicationInitiationProcess({"rng_seed": 19})
    p3 = KarrReplicationInitiationProcess({"rng_seed": 999})
    g_1atp = int(p1.enzyme_global_indexs[p1.enzyme_index_dnaa_1mer_atp])
    s_base = _explicit_state(
        p1,
        free_enzymes={"MG_469_1MER_ATP": 40.0, "MG_469_1MER_ADP": 40.0},
        bound_entries=[(int(p1._dnaa_box_positions[0]), 0, g_1atp)],
        allocated_atp=100.0,
        allocated_water=100.0,
        supercoiled=True,
    )
    u1 = p1.next_update(1.0, deepcopy(s_base))
    u2 = p2.next_update(1.0, deepcopy(s_base))
    _ = p3.next_update(1.0, deepcopy(s_base))

    global_after = np.random.get_state()
    assert global_before[0] == global_after[0]
    assert np.array_equal(global_before[1], global_after[1])
    assert global_before[2:] == global_after[2:]
    assert u1.get("substrates") == u2.get("substrates")
    assert u1.get("enzymes") == u2.get("enzymes")
    assert u1.get("boundEnzymes") == u2.get("boundEnzymes")
    assert p1._rng._state == p2._rng._state
    assert p1._rng._state != p3._rng._state


# ---------------------------------------------------------------------------
# 4. Cohort-1 CellMassProjection conservation & M200 / wiring reconciliation
# ---------------------------------------------------------------------------


def test_cell_mass_projection_conserved_across_activation_hydrolysis_reactivation(
    chassis_and_mass_bundle: dict[str, Any],
) -> None:
    """Cohort-1 CellMassProjection conservation:
    All three free-pool chemical reactions in ReplicationInitiation have exact 0.0 Da
    stoichiometric mass balance in Karr's ProteinMonomer/ProteinComplex/Metabolite fixtures:
      - MG_469_MONOMER + ATP -> MG_469_1MER_ATP
      - MG_469_7MER_ATP + 7 H2O -> 7 MG_469_1MER_ADP + 7 PI + 7 H
      - MG_469_1MER_ADP + ATP -> MG_469_1MER_ATP + ADP
    Applying next_update() to a live state (protein.counts + complex.counts + substrates)
    MUST conserve CellMassProjection.compute(state).total_g while all three reactions fire.
    """
    mass_proj: CellMassProjection = chassis_and_mass_bundle["mass_proj"]
    process = KarrReplicationInitiationProcess({"rng_seed": 7})
    process.kd_atp = 0.0
    g_1atp = int(process.enzyme_global_indexs[process.enzyme_index_dnaa_1mer_atp])

    state = _explicit_state(
        process,
        free_enzymes={
            "MG_469_MONOMER": 5.0,
            "MG_469_7MER_ATP": 2.0,
            "MG_469_1MER_ADP": 100.0,
        },
        bound_entries=[(int(process._dnaa_box_positions[0]), 0, g_1atp)],
        allocated_atp=500.0,
        allocated_water=500.0,
        global_substrates={"ATP": 500.0, "ADP": 10.0, "PI": 10.0, "H2O": 500.0, "H": 10.0},
        supercoiled=False,
    )
    mass_before_g = mass_proj.compute(state).total_g

    update = process.next_update(1.0, state)
    subs = update.get("substrates", {})
    # Non-vacuous check: all three chemical reactions actually fired.
    assert float(subs.get("ATP", 0.0)) < -5.0, f"Expected activation+reactivation ATP consumption, got {subs}"
    assert float(subs.get("H2O", 0.0)) == pytest.approx(-14.0, abs=0.0)
    assert float(subs.get("PI", 0.0)) == pytest.approx(14.0, abs=0.0)
    assert float(subs.get("H", 0.0)) == pytest.approx(14.0, abs=0.0)
    assert float(subs.get("ADP", 0.0)) > 0.0, f"Expected reactivation ADP production, got {subs}"

    state_after = deepcopy(state)
    _apply_mass_state_update(state_after, update)
    mass_after_g = mass_proj.compute(state_after).total_g

    assert mass_after_g == pytest.approx(mass_before_g, rel=1.0e-12, abs=0.0), (
        f"CellMassProjection mass leak across ReplicationInitiation chemistry: "
        f"before={mass_before_g:.15e} g, after={mass_after_g:.15e} g, "
        f"delta={(mass_after_g - mass_before_g):.6e} g"
    )


def test_m200_catalog_entrypoint_and_wiring_yaml_reconciliation() -> None:
    """GUARD M100_SUBSTITUTION + REPLINIT-DEVIATIONS reconciliation:
    1. Live PROCESS_CATALOG.yaml specifies M_ticks=200, N_seeds=50, primary_channel=complexs,
       event_channels=[chromosome], bucket=ALGORITHMIC_DEEP, in_scope_L2_2=true.
    2. _l2_2_repinit_runner_entrypoint.validate_requested_m rejects --ticks 100 and accepts --ticks 200.
    3. data/schemas/per_process_wiring/ReplicationInitiation.yaml reconciles every open
       item in REPLINIT-DEVIATIONS (RI-S3-02, RI-S4-01, RI-S4-02, RI-S4-03, RI-S6-02).
    """
    catalog = yaml.safe_load(_CATALOG_PATH.read_text(encoding="utf-8"))
    entry = next(p for p in catalog["processes"] if p.get("name") == "ReplicationInitiation")
    assert entry["M_ticks"] == 200
    assert entry["N_seeds"] == 50
    assert entry["bucket"] == "ALGORITHMIC_DEEP"
    assert entry["primary_channel"] == "complexs"
    assert entry["event_channels"] == ["chromosome"]
    assert entry["in_scope_L2_2"] is True
    assert repinit_helpers._catalog_m_ticks() == 200
    assert repinit_helpers._catalog_n_seeds() == 50

    # GUARD M100_SUBSTITUTION: official entrypoint refuses M=100 and accepts M=200.
    with pytest.raises(repinit_entrypoint.RepInitEntrypointError):
        repinit_entrypoint.validate_requested_m(["--process", "ReplicationInitiation", "--ticks", "100"])
    repinit_entrypoint.validate_requested_m(["--process", "ReplicationInitiation", "--ticks", "200"])

    # Reconcile ReplicationInitiation.yaml against primary MATLAB and closed REPLINIT-DEVIATIONS.
    wiring = yaml.safe_load(_WIRING_YAML_PATH.read_text(encoding="utf-8"))
    req_formula_oc = str(wiring["allocator"]["request_formula"]["oc"])
    assert "free_dnaa_atp" not in req_formula_oc and "max(0, free_dnaa_adp)" not in req_formula_oc, (
        f"ReplicationInitiation.yaml still documents obsolete OC request_formula: {req_formula_oc!r}"
    )

    adp_bypass = next(b for b in wiring["allocator"]["bypasses"] if b["wid"] == "ADP")
    assert "hydrolysis" not in str(adp_bypass.get("note", "")).lower(), (
        f"RI-S3-02: ADP bypass note still misattributes ADP to hydrolysis: {adp_bypass}"
    )

    adp_routing = next(r for r in wiring["compartment_routing"] if r["wid"] == "ADP")
    assert "hydrolysis" not in str(adp_routing.get("note", "")).lower(), (
        f"RI-S3-02: ADP compartment_routing note still misattributes ADP to hydrolysis: {adp_routing}"
    )

    adp_produce = next(p for p in wiring["produce_stoichiometry"] if p["wid"] == "ADP")
    assert "hydrolysis" not in str(adp_produce.get("formula_or_constant", "")).lower(), (
        f"RI-S3-02/RI-S4-03: ADP produce_stoichiometry still reports hydrolysis divergence: {adp_produce}"
    )

    h2o_consume = next(c for c in wiring["consume_stoichiometry"] if c["wid"] == "H2O")
    assert "binomial" not in str(h2o_consume.get("oc_anchor", {}).get("note", "")).lower(), (
        f"RI-S4-02: H2O consume_stoichiometry still reports obsolete binomial hydrolysis divergence: {h2o_consume}"
    )

    atp_react = [
        c for c in wiring["consume_stoichiometry"]
        if c["wid"] == "ATP" and "reactivat" in str(c.get("formula_or_constant", "")).lower()
    ]
    assert atp_react, "RI-S4-03: ReplicationInitiation.yaml must include ATP reactivation consume entry"
    assert "does not emit" not in str(atp_react[0].get("oc_anchor", {}).get("note", "")).lower(), (
        f"RI-S4-03: ATP reactivation entry still reports missing OC ATP decrement: {atp_react[0]}"
    )
