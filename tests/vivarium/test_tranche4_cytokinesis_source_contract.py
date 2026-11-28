"""Tranche-4 Cytokinesis source-derived regression test contract (R24).

Author-stage frozen contract derived directly from primary MATLAB sources and
canonical fixtures (never from derived summaries or L2 oracle traces):

- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/Cytokinesis.m``
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+state/FtsZRing.m``
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+state/CellGeometry.m``
- ``data/karr_fixtures/per_process/Cytokinesis_flat.mat``
- ``data/karr_fixtures/per_process/FtsZRing.json``
- ``data/karr_fixtures/per_process/CellGeometry.json``
- ``docs/phase_f/audits/Cytokinesis_semantic_audit.md`` (``CYT-DEVIATIONS``)

Covers:
1. Exact polymer-pool H2O demand (``calcResourceRequirements_Current``),
   removal of the non-MATLAB zero-GTP compatibility surface (``CYT-DEVIATIONS``
   KD2 / ``CYTOKINESIS-S6-04``), lifecycle resource accounting
   (``calcResourceRequirements_LifeCycle``, KD3 / ``CYTOKINESIS-S6-02``), and
   same-tick request -> allocation -> evolve execution (KD1 / audit Risk R1)
   plus a strict zero-grant H2O anti-oracle control.
2. Exact integer hydrolysis and depolymerization stoichiometry (``PI``/``H2O``/
   ``H`` only; zero ``GTP``/``GDP`` substrate leakage) and FtsZ subunit
   conservation across all four ordered ``evolveState`` phases.
3. Shared chassis wiring for ``geometry``, ``ftsZRing``, ``complex.counts``
   (matching R23 ``FtsZPolymerization``'s ``ProteinComplex`` pool), and
   ``boundEnzymes``, plus exact 147-cycle ``pinchedDiameter`` / ``pinched``
   progression through division completion and post-pinch residual dissociation.
4. Process-private MCG16807 RNG discipline (zero global ``np.random``) and
   Cohort-1 ``CellMassProjection`` mass conservation (0.000000 Da drift).
"""

from __future__ import annotations

import ast
import copy
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat
from vivarium.core.engine import Engine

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
from opencell.analysis.cell_mass import AVOGADRO, CellMassProjection  # noqa: E402
from opencell.m1 import karr_metabolism as km  # noqa: E402
from opencell.m2 import transcription as tx  # noqa: E402
from opencell.m3 import translation as tl  # noqa: E402
from opencell.vivarium.karr_composite import build_karr_chassis_v6  # noqa: E402
from opencell.vivarium.karr_cytokinesis import (  # noqa: E402
    KarrCytokinesisProcess,
    _MatlabCytokinesisRNG,
)

for _mod in (
    opencell,
    sys.modules[KarrCytokinesisProcess.__module__],
    sys.modules[build_karr_chassis_v6.__module__],
    sys.modules[CellMassProjection.__module__],
):
    assert Path(_mod.__file__).resolve().is_relative_to(_REPO_ROOT), (
        f"wrong worktree import: {_mod.__file__} is outside {_REPO_ROOT}"
    )


def _matlab_calc_num_edges(pinched_diameter: float, filament_length_nm: float) -> int:
    """Exact MATLAB ``FtsZRing.calcNumEdges`` (FtsZRing.m:112-114)."""
    if pinched_diameter <= 0.0:
        return 0
    return int(math.floor(math.pi / math.asin((filament_length_nm * 1.0e-9) / pinched_diameter)))


def _matlab_calc_next_pinched_diameter(pinched_diameter: float, filament_length_nm: float) -> float:
    """Exact MATLAB ``Cytokinesis.calcNextPinchedDiameter`` (Cytokinesis.m:266-283)."""
    num_edges = _matlab_calc_num_edges(pinched_diameter, filament_length_nm)
    filament_m = filament_length_nm * 1.0e-9
    floored_diameter = filament_m / math.sin(math.pi / num_edges)
    new_diameter = filament_m * num_edges / math.pi
    result = new_diameter + (pinched_diameter - floored_diameter)
    if result <= filament_m:
        return 0.0
    return float(result)


def _matlab_calc_required_pinching_cycles(
    diameter: float,
    num_subunits_per_filament: int,
    filament_length_nm: float,
) -> tuple[int, int]:
    """Exact MATLAB ``Cytokinesis.calcRequiredPinchingCycles`` (Cytokinesis.m:288-300)."""
    n_cycles = 0
    n_gtp = 0
    current = float(diameter)
    while current > 0.0:
        n_cycles += 1
        n_gtp += 2 * num_subunits_per_filament * _matlab_calc_num_edges(current, filament_length_nm)
        current = _matlab_calc_next_pinched_diameter(current, filament_length_nm)
    return n_cycles, n_gtp


class _GuardedSubstrates(dict[str, float]):
    """Dict that hard-fails if production code reads blocked global substrates."""

    def __init__(self, values: dict[str, float], blocked_wids: set[str]) -> None:
        super().__init__(values)
        self._blocked_wids = set(blocked_wids)

    def __getitem__(self, key: str) -> float:
        if key in self._blocked_wids:
            raise AssertionError(f"strict-zero violation: global substrate __getitem__({key!r})")
        return super().__getitem__(key)

    def get(self, key: str, default: Any = None) -> Any:
        if key in self._blocked_wids:
            raise AssertionError(f"strict-zero violation: global substrate get({key!r})")
        return super().get(key, default)


@pytest.fixture(scope="module")
def primary_fixture() -> dict[str, Any]:
    """Load canonical Cytokinesis + FtsZRing + CellGeometry fixtures directly."""
    cyt_mat = loadmat(
        str(_REPO_ROOT / "data/karr_fixtures/per_process/Cytokinesis_flat.mat"),
        simplify_cells=True,
    )["data"]["fixture"]
    ring_json = json.loads(
        (_REPO_ROOT / "data/karr_fixtures/per_process/FtsZRing.json").read_text(encoding="utf-8")
    )["scalars"]
    geom_json = json.loads(
        (_REPO_ROOT / "data/karr_fixtures/per_process/CellGeometry.json").read_text(encoding="utf-8")
    )["scalars"]

    substrate_wids = [str(w) for w in np.atleast_1d(cyt_mat["substrateWholeCellModelIDs"]).reshape(-1)]
    enzyme_wids = [str(w) for w in np.atleast_1d(cyt_mat["enzymeWholeCellModelIDs"]).reshape(-1)]
    initial_enzymes = [int(v) for v in np.atleast_1d(cyt_mat["enzymes"]).reshape(-1)]
    initial_bound = [int(v) for v in np.atleast_1d(cyt_mat["boundEnzymes"]).reshape(-1)]
    initial_substrates = [int(v) for v in np.atleast_1d(cyt_mat["substrates"]).reshape(-1)]

    return {
        "substrate_wids": substrate_wids,
        "enzyme_wids": enzyme_wids,
        "initial_enzymes": dict(zip(enzyme_wids, initial_enzymes, strict=True)),
        "initial_bound": dict(zip(enzyme_wids, initial_bound, strict=True)),
        "initial_substrates": dict(zip(substrate_wids, initial_substrates, strict=True)),
        "rate_bind": float(cyt_mat["rateFilamentBindingMembrane"]),
        "rate_dissociate": float(cyt_mat["rateFilamentDissociation"]),
        "rate_hydrolyze": float(cyt_mat["rateFtsZGtpHydrolysis"]),
        "num_subunits_per_filament": int(ring_json["fixture/numFtsZSubunitsPerFilament"]),
        "num_subunits_per_nm": float(ring_json["fixture/numFtsZSubunitsPerNm"]),
        "filament_length_nm": float(ring_json["fixture/filamentLengthInNm"]),
        "width": float(geom_json["fixture/width"]),
        "pinched_diameter": float(geom_json["fixture/pinchedDiameter"]),
    }


@pytest.fixture(scope="module")
def chassis_v6_bundle() -> dict[str, Any]:
    """Build M1/M2/M3 models, CellMassProjection, and chassis_v6 once."""
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()
    mass_projection = CellMassProjection.build(m1, m2, m3)
    composite = build_karr_chassis_v6(m1, m2, m3)
    return {
        "m1": m1,
        "m2": m2,
        "m3": m3,
        "mass_projection": mass_projection,
        "composite": composite,
    }


def _isolated_state(
    process: KarrCytokinesisProcess,
    *,
    segregated: bool = True,
    pinched_diameter: float | None = None,
    width: float | None = None,
    num_edges_one_straight: int = 0,
    num_edges_two_straight: int = 0,
    num_edges_two_bent: int = 0,
    num_residual_bent: int = 0,
    enzymes: dict[str, float] | None = None,
    bound_enzymes: dict[str, float] | None = None,
    substrates: dict[str, float] | None = None,
    water_allocated: float = 0.0,
) -> dict[str, Any]:
    w = float(process.initial_width if width is None else width)
    d = float(process.initial_pinched_diameter if pinched_diameter is None else pinched_diameter)
    flen = float(process.default_filament_length_nm)
    n_edges = 0 if d <= 0.0 else _matlab_calc_num_edges(d, flen)
    enz = {wid: 0.0 for wid in process.fixture_enzyme_wids}
    if enzymes:
        enz.update({wid: float(v) for wid, v in enzymes.items()})
    bnd = {wid: 0.0 for wid in process.fixture_enzyme_wids}
    if bound_enzymes:
        bnd.update({wid: float(v) for wid, v in bound_enzymes.items()})
    sub = {wid: 0.0 for wid in process.fixture_substrate_wids}
    if substrates:
        sub.update({wid: float(v) for wid, v in substrates.items()})
    return {
        "cell": {
            "ftsz_ring_complete": True,
            "division_progress": 0.0 if d > 0.0 else 1.0,
            "division_complete": d <= 0.0,
        },
        "chromosome": {
            "segregation_progress": 1.0 if segregated else 0.0,
            "segregated": bool(segregated),
        },
        "geometry": {
            "width": w,
            "pinchedDiameter": d,
            "pinched": bool(d <= 0.0),
        },
        "ftsZRing": {
            "numEdges": int(n_edges),
            "numEdgesOneStraight": int(num_edges_one_straight),
            "numEdgesTwoStraight": int(num_edges_two_straight),
            "numEdgesTwoBent": int(num_edges_two_bent),
            "numResidualBent": int(num_residual_bent),
            "numFtsZSubunitsPerFilament": int(process.num_ftsz_subunits_per_filament),
            "filamentLengthInNm": flen,
        },
        "substrates": sub,
        "enzymes": enz,
        "boundEnzymes": bnd,
        "requests": {process.name: {process.water_wid: 0.0}},
        "substrates_allocated": {process.name: {process.water_wid: float(water_allocated)}},
    }


def _apply_isolated_update(state: dict[str, Any], update: dict[str, Any]) -> None:
    if "cell" in update:
        if "division_progress" in update["cell"]:
            state["cell"]["division_progress"] = float(
                state["cell"].get("division_progress", 0.0)
                + float(update["cell"]["division_progress"])
            )
        if "division_complete" in update["cell"]:
            state["cell"]["division_complete"] = bool(update["cell"]["division_complete"])
    if "geometry" in update:
        state["geometry"].update(update["geometry"])
    if "ftsZRing" in update:
        state["ftsZRing"].update(update["ftsZRing"])
    for port in ("substrates", "enzymes", "boundEnzymes"):
        for wid, delta in update.get(port, {}).items():
            state[port][wid] = float(state[port].get(wid, 0.0) + float(delta))


def _total_ftsz_subunits(process: KarrCytokinesisProcess, state: dict[str, Any]) -> int:
    n_sub = int(process.num_ftsz_subunits_per_filament)
    poly_wids = (
        process.fixture_enzyme_wids[process.enzyme_index_ftsz_gtp_polymer],
        process.fixture_enzyme_wids[process.enzyme_index_ftsz_gdp_polymer],
    )
    mono_wids = (
        process.fixture_enzyme_wids[process.enzyme_index_ftsz_gdp],
        process.fixture_enzyme_wids[process.enzyme_index_ftsz_gtp],
    )
    total = 0
    for wid in poly_wids:
        total += n_sub * (
            int(round(state["enzymes"].get(wid, 0.0)))
            + int(round(state["boundEnzymes"].get(wid, 0.0)))
        )
    for wid in mono_wids:
        total += int(round(state["enzymes"].get(wid, 0.0))) + int(
            round(state["boundEnzymes"].get(wid, 0.0))
        )
    return total


def _cytokinesis_units_from_composite(composite: Any) -> tuple[dict[str, Any], dict[str, Any]]:
    """Collect all Cytokinesis-owned processes and steps registered in chassis_v6."""
    cyt_procs = {k: v for k, v in composite.processes.items() if "cytokinesis" in k}
    cyt_steps = {k: v for k, v in composite.steps.items() if "cytokinesis" in k}
    return cyt_procs, cyt_steps


def _set_cytokinesis_rates(
    units: dict[str, Any],
    *,
    bind: float,
    dissociate: float,
    hydrolyze: float,
) -> None:
    """Apply deterministic rate overrides to extracted Cytokinesis unit(s) and wrapped procs."""
    visited: set[int] = set()
    queue = list(units.values())
    while queue:
        obj = queue.pop()
        if obj is None or id(obj) in visited:
            continue
        visited.add(id(obj))
        if hasattr(obj, "rate_filament_binding_membrane"):
            obj.rate_filament_binding_membrane = float(bind)
        if hasattr(obj, "rate_filament_dissociation"):
            obj.rate_filament_dissociation = float(dissociate)
        if hasattr(obj, "rate_ftsz_gtp_hydrolysis"):
            obj.rate_ftsz_gtp_hydrolysis = float(hydrolyze)
        for attr_name in (
            "_cytokinesis_process",
            "_cytokinesis_proc",
            "_proc",
            "cytokinesis_process",
        ):
            inner = getattr(obj, attr_name, None)
            if inner is not None:
                queue.append(inner)
        params = getattr(obj, "parameters", None)
        if isinstance(params, dict):
            for val in params.values():
                if hasattr(val, "rate_ftsz_gtp_hydrolysis"):
                    queue.append(val)


def _build_extracted_cytokinesis_engine(
    composite: Any,
    *,
    initial_state: dict[str, Any],
    bind_rate: float,
    dissociate_rate: float,
    hydrolyze_rate: float,
) -> Engine:
    """Extract only Cytokinesis units + karr_allocation_step from chassis_v6.

    Preserves exact production topology and flow edges while keeping execution
    single-process-focused and deterministic.
    """
    cyt_procs, cyt_steps = _cytokinesis_units_from_composite(composite)
    assert cyt_procs or cyt_steps, "chassis_v6 must register Cytokinesis units"

    alloc_orig = composite.steps["karr_allocation_step"]
    cyt_consumer = [
        (proc_name, list(wids))
        for proc_name, wids in alloc_orig.parameters["consumer_processes"]
        if proc_name == KarrCytokinesisProcess.name
    ]
    assert cyt_consumer, "karr_allocation_step missing karr_cytokinesis consumer entry"

    sub_wids = sorted(
        set(cyt_consumer[0][1]) | {"PI", "H2O", "H"}
    )
    alloc_cls = type(alloc_orig)
    alloc_step = alloc_cls(
        {
            "consumer_processes": cyt_consumer,
            "substrate_wids": sub_wids,
        }
    )

    processes = {k: copy.deepcopy(v) for k, v in cyt_procs.items()}
    steps = {k: copy.deepcopy(v) for k, v in cyt_steps.items()}
    steps["karr_allocation_step"] = alloc_step

    _set_cytokinesis_rates(
        {**processes, **steps},
        bind=bind_rate,
        dissociate=dissociate_rate,
        hydrolyze=hydrolyze_rate,
    )

    active_keys = set(processes) | set(steps)
    topology = {
        k: copy.deepcopy(composite.topology[k])
        for k in active_keys
        if k in composite.topology
    }
    flow: dict[str, list[tuple[str, ...]]] = {}
    for step_key in steps:
        raw_deps = composite.flow.get(step_key, [])
        flow[step_key] = [
            dep for dep in raw_deps if dep and dep[0] in active_keys
        ]

    return Engine(
        processes=processes,
        steps=steps,
        flow=flow,
        topology=topology,
        initial_state=copy.deepcopy(initial_state),
        emit_step=1.0,
        display_info=False,
    )


# ---------------------------------------------------------------------------
# 1. Exact H2O demand, zero-GTP compat removal, lifecycle accounting, and
#    same-tick request -> grant -> evolve (+ zero-grant H2O anti-oracle)
# ---------------------------------------------------------------------------


def test_current_water_request_formula_and_zero_gtp_compat_removed(
    primary_fixture: dict[str, Any],
) -> None:
    """CYT-DEVIATIONS KD1/KD2 (Cytokinesis.m:77-81, 166-170; GUARD ZERO_GTP_COMPAT).

    MATLAB declares ONLY ``{'PI', 'H2O', 'H'}`` substrates and requests ONLY
    ``H2O = numFtsZSubunitsPerFilament * enzymes(ftsZ_GTP_polymer)``
    unconditionally. The retained zero-GTP compatibility slot must be removed
    from ``ports_schema()`` and emitted requests.
    """
    process = KarrCytokinesisProcess({})
    schema = process.ports_schema()

    assert process.fixture_substrate_wids == primary_fixture["substrate_wids"] == [
        "PI",
        "H2O",
        "H",
    ]
    assert "GTP" not in process.fixture_substrate_wids
    assert "GDP" not in process.fixture_substrate_wids

    # GUARD ZERO_GTP_COMPAT: no legacy GTP slot on requests or allocations.
    assert set(schema["requests"][process.name]) == {process.water_wid}, (
        f"Non-MATLAB request keys retained: {sorted(schema['requests'][process.name])}"
    )
    assert set(schema["substrates_allocated"][process.name]) == {process.water_wid}, (
        "Non-MATLAB allocation keys retained: "
        f"{sorted(schema['substrates_allocated'][process.name])}"
    )

    gtp_poly_wid = primary_fixture["enzyme_wids"][0]
    n_sub = primary_fixture["num_subunits_per_filament"]
    for segregated in (False, True):
        for diameter in (primary_fixture["pinched_diameter"], 0.0):
            for n_poly in (0, 1, 20, 44):
                state = _isolated_state(
                    process,
                    segregated=segregated,
                    pinched_diameter=diameter,
                    enzymes={gtp_poly_wid: float(n_poly)},
                    water_allocated=0.0,
                )
                update = process.next_update(1.0, state)
                req = update["requests"][process.name]
                assert set(req) == {process.water_wid}, (
                    f"Legacy non-MATLAB request key emitted: {req!r}"
                )
                assert req[process.water_wid] == pytest.approx(float(n_sub * n_poly), abs=0.0)


def test_lifecycle_resource_requirements_match_matlab_source(
    primary_fixture: dict[str, Any],
) -> None:
    """CYT-DEVIATIONS KD3 (Cytokinesis.m:138-159, 286-300; CYTOKINESIS-S6-02).

    ``KarrCytokinesisProcess`` must expose ``calc_resource_requirements_lifecycle``
    matching MATLAB ``calcResourceRequirements_LifeCycle`` on both default
    fixture geometry and a second distinct diameter.
    """
    process = KarrCytokinesisProcess({})
    assert hasattr(process, "calc_resource_requirements_lifecycle"), (
        "CYT-DEVIATIONS KD3: KarrCytokinesisProcess lacks calc_resource_requirements_lifecycle()"
    )

    n_sub = primary_fixture["num_subunits_per_filament"]
    flen = primary_fixture["filament_length_nm"]

    for test_width in (primary_fixture["width"], 1.0e-7):
        expected_cycles, expected_gtp_cost = _matlab_calc_required_pinching_cycles(
            test_width,
            n_sub,
            flen,
        )
        expected_min_gtp_poly = 4 * _matlab_calc_num_edges(test_width, flen)

        result = (
            process.calc_resource_requirements_lifecycle()
            if test_width == primary_fixture["width"]
            else process.calc_resource_requirements_lifecycle(width=test_width)
        )
        assert isinstance(result, dict), (
            "calc_resource_requirements_lifecycle must return a dict with "
            "bm_prod, by_prod, min_enz_exp, max_enz_exp, n_cycles, gtp_cost"
        )
        assert result["n_cycles"] == expected_cycles
        assert result["gtp_cost"] == expected_gtp_cost
        assert result["bm_prod"] == {
            "PI": 0.0,
            "H2O": float(expected_gtp_cost),
            "H": 0.0,
        }
        assert result["by_prod"] == {
            "PI": float(expected_gtp_cost),
            "H2O": 0.0,
            "H": float(expected_gtp_cost),
        }
        assert result["min_enz_exp"] == {
            "MG_224_9MER_GTP": float(expected_min_gtp_poly),
            "MG_224_9MER_GDP": 0.0,
            "MG_224_MONOMER_GDP": 0.0,
            "MG_224_MONOMER_GTP": 0.0,
        }
        for wid in primary_fixture["enzyme_wids"]:
            assert math.isinf(result["max_enz_exp"][wid]) and result["max_enz_exp"][wid] > 0.0

    # Cross-check exact primary fixture numeric identity (no hardcoded magic in helper).
    default_res = process.calc_resource_requirements_lifecycle()
    assert default_res["n_cycles"] == 147
    assert default_res["gtp_cost"] == 39834
    assert default_res["min_enz_exp"]["MG_224_9MER_GTP"] == 88.0


def test_chassis_allocates_h2o_not_gtp_and_runs_same_tick_request_grant_evolve(
    primary_fixture: dict[str, Any],
    chassis_v6_bundle: dict[str, Any],
) -> None:
    """CYT-DEVIATIONS KD1/KD2 + Audit Risk R1 (@Simulation/evolveState.m:31-37, 69-73).

    In ``build_karr_chassis_v6()``:
    1. ``karr_allocation_step`` must allocate ``['H2O']`` (NOT ``['GTP']``) to
       ``karr_cytokinesis``.
    2. A single 1.0 s tick from an initially zero-allocated segregated state
       must execute request(H2O) -> allocate(H2O) -> evolveState(hydrolyze) on
       the SAME tick, consuming ``2 * 9 * 22 = 396`` H2O and producing ``396``
       PI + ``396`` H while advancing ``pinchedDiameter``.
    """
    composite = chassis_v6_bundle["composite"]
    alloc_consumers = dict(composite.steps["karr_allocation_step"].parameters["consumer_processes"])
    assert KarrCytokinesisProcess.name in alloc_consumers
    assert alloc_consumers[KarrCytokinesisProcess.name] == ["H2O"], (
        "karr_allocation_step must allocate ['H2O'] (not ['GTP']) for karr_cytokinesis; "
        f"got {alloc_consumers[KarrCytokinesisProcess.name]!r}"
    )

    d0 = primary_fixture["pinched_diameter"]
    flen = primary_fixture["filament_length_nm"]
    n_sub = primary_fixture["num_subunits_per_filament"]
    n_edges = _matlab_calc_num_edges(d0, flen)
    n_free_polymers = 2 * n_edges  # 44 free polymers => request H2O = 9 * 44 = 396
    expected_req_h2o = float(n_sub * n_free_polymers)
    expected_hydrolysis_h2o = float(2 * n_sub * n_edges)
    expected_next_d = _matlab_calc_next_pinched_diameter(d0, flen)

    initial_state = {
        "cell": {
            "ftsz_ring_complete": True,
            "division_progress": 0.0,
            "division_complete": False,
        },
        "chromosome": {
            "segregation_progress": 1.0,
            "segregated": True,
        },
        "geometry": {
            "width": primary_fixture["width"],
            "pinchedDiameter": d0,
            "pinched": False,
            "volume": float(composite.initial_state.get("geometry", {}).get("volume", 1.2e-17)),
        },
        "ftsZRing": {
            "numEdges": n_edges,
            "numEdgesOneStraight": 0,
            "numEdgesTwoStraight": n_edges,
            "numEdgesTwoBent": 0,
            "numResidualBent": 0,
            "numFtsZSubunitsPerFilament": n_sub,
            "filamentLengthInNm": flen,
        },
        "complex": {
            "counts": {
                "MG_224_9MER_GTP": float(n_free_polymers),
                "MG_224_9MER_GDP": 0.0,
                "MG_224_MONOMER_GDP": 0.0,
                "MG_224_MONOMER_GTP": 0.0,
            }
        },
        "boundEnzymes": {
            "MG_224_9MER_GTP": float(2 * n_edges),
            "MG_224_9MER_GDP": 0.0,
            "MG_224_MONOMER_GDP": 0.0,
            "MG_224_MONOMER_GTP": 0.0,
        },
        "substrates": {
            "PI": 0.0,
            "H2O": 1000.0,
            "H": 0.0,
        },
        "requests": {KarrCytokinesisProcess.name: {"H2O": 0.0}},
        "substrates_allocated": {KarrCytokinesisProcess.name: {"H2O": 0.0}},
    }

    engine = _build_extracted_cytokinesis_engine(
        composite,
        initial_state=initial_state,
        bind_rate=0.0,
        dissociate_rate=0.0,
        hydrolyze_rate=1.0,
    )
    engine.update(1.0)
    after = engine.state.get_value()

    # MATLAB @Simulation/evolveState.m:35-37 (and A1-uncapped KarrAllocationStep):
    # allocations = fix(requirements * (pool / max(1, total_demand))).
    # Sole demander requesting 396 against a 1000 pool receives floor(396*(1000/396))=999,
    # while consuming only its exact hydrolysis stoichiometry (396 H2O -> 604 remaining).
    expected_alloc_h2o = float(
        math.floor(expected_req_h2o * (1000.0 / max(1.0, expected_req_h2o)))
    )
    assert after["requests"][KarrCytokinesisProcess.name] == {"H2O": expected_req_h2o}
    assert after["substrates_allocated"][KarrCytokinesisProcess.name] == {"H2O": expected_alloc_h2o}
    assert after["substrates"]["H2O"] == pytest.approx(1000.0 - expected_hydrolysis_h2o, abs=0.0)
    assert after["substrates"]["PI"] == pytest.approx(expected_hydrolysis_h2o, abs=0.0)
    assert after["substrates"]["H"] == pytest.approx(expected_hydrolysis_h2o, abs=0.0)
    assert after["ftsZRing"]["numEdgesTwoStraight"] == 0
    assert after["ftsZRing"]["numEdgesTwoBent"] == n_edges
    assert after["geometry"]["pinchedDiameter"] == pytest.approx(expected_next_d, rel=0.0, abs=1e-18)
    assert after["boundEnzymes"]["MG_224_9MER_GTP"] == pytest.approx(0.0, abs=0.0)
    assert after["boundEnzymes"]["MG_224_9MER_GDP"] == pytest.approx(float(2 * n_edges), abs=0.0)


def test_zero_grant_h2o_anti_oracle_and_subquantum_boundary(
    primary_fixture: dict[str, Any],
) -> None:
    """Anti-oracle control (Cytokinesis.m:223-231): zero-grant H2O MUST block hydrolysis.

    Even when cytosolic ``substrates['H2O']`` holds Karr's full fixture count
    (309,737,899), zero allocated H2O must never fall back to the global pool.
    Furthermore, ``2 * numFtsZSubunitsPerFilament - 1 = 17`` H2O bends 0 edges,
    while ``18`` H2O bends exactly 1 edge.
    """
    process = KarrCytokinesisProcess(
        {
            "rate_filament_binding_membrane": 0.0,
            "rate_filament_dissociation": 0.0,
            "rate_ftsz_gtp_hydrolysis": 1.0,
        }
    )
    n_edges = _matlab_calc_num_edges(
        primary_fixture["pinched_diameter"], primary_fixture["filament_length_nm"]
    )
    per_edge_cost = 2 * primary_fixture["num_subunits_per_filament"]
    full_cytosol_h2o = float(primary_fixture["initial_substrates"]["H2O"])

    # 1) Zero grant + guarded global H2O dict that fails loudly if read.
    state_zero = _isolated_state(
        process,
        segregated=True,
        num_edges_two_straight=n_edges,
        bound_enzymes={"MG_224_9MER_GTP": float(2 * n_edges)},
        substrates={"PI": 0.0, "H2O": full_cytosol_h2o, "H": 0.0},
        water_allocated=0.0,
    )
    state_zero["substrates"] = _GuardedSubstrates(state_zero["substrates"], {"H2O"})
    upd_zero = process.next_update(1.0, state_zero)
    assert upd_zero["ftsZRing"]["numEdgesTwoStraight"] == n_edges
    assert upd_zero["ftsZRing"]["numEdgesTwoBent"] == 0
    assert upd_zero["geometry"]["pinchedDiameter"] == pytest.approx(
        primary_fixture["pinched_diameter"], rel=0.0, abs=0.0
    )
    assert "substrates" not in upd_zero
    assert "boundEnzymes" not in upd_zero

    # 2) Sub-quantum grant (17 < 18): zero edges bend.
    state_sub = _isolated_state(
        process,
        segregated=True,
        num_edges_two_straight=n_edges,
        bound_enzymes={"MG_224_9MER_GTP": float(2 * n_edges)},
        substrates={"PI": 0.0, "H2O": full_cytosol_h2o, "H": 0.0},
        water_allocated=float(per_edge_cost - 1),
    )
    upd_sub = process.next_update(1.0, state_sub)
    assert upd_sub["ftsZRing"]["numEdgesTwoStraight"] == n_edges
    assert upd_sub["ftsZRing"]["numEdgesTwoBent"] == 0
    assert "substrates" not in upd_sub

    # 3) Exact single-edge quantum (18): exactly 1 edge bends, exact stoichiometry.
    state_one = _isolated_state(
        process,
        segregated=True,
        num_edges_two_straight=n_edges,
        bound_enzymes={"MG_224_9MER_GTP": float(2 * n_edges)},
        substrates={"PI": 0.0, "H2O": full_cytosol_h2o, "H": 0.0},
        water_allocated=float(per_edge_cost),
    )
    upd_one = process.next_update(1.0, state_one)
    assert upd_one["ftsZRing"]["numEdgesTwoStraight"] == n_edges - 1
    assert upd_one["ftsZRing"]["numEdgesTwoBent"] == 1
    assert upd_one["substrates"] == {
        "H2O": -float(per_edge_cost),
        "PI": float(per_edge_cost),
        "H": float(per_edge_cost),
    }
    assert "GTP" not in upd_one["substrates"]
    assert "GDP" not in upd_one["substrates"]
    assert upd_one["boundEnzymes"] == {
        "MG_224_9MER_GTP": -2.0,
        "MG_224_9MER_GDP": 2.0,
    }


# ---------------------------------------------------------------------------
# 2. Exact stoichiometry & subunit conservation across all four phases
# ---------------------------------------------------------------------------


def test_phase_isolated_exact_integer_stoichiometry_and_subunit_conservation(
    primary_fixture: dict[str, Any],
) -> None:
    """Verify each ordered MATLAB evolveState phase (Cytokinesis.m:180-257) in isolation."""
    n_edges = _matlab_calc_num_edges(
        primary_fixture["pinched_diameter"], primary_fixture["filament_length_nm"]
    )
    n_sub = primary_fixture["num_subunits_per_filament"]

    # Phase 1 (bind straight filaments): 2*n_edges free 9MER_GTP -> bound 9MER_GTP.
    p_bind = KarrCytokinesisProcess(
        {
            "rate_filament_binding_membrane": 1.0,
            "rate_filament_dissociation": 0.0,
            "rate_ftsz_gtp_hydrolysis": 0.0,
        }
    )
    st = _isolated_state(
        p_bind,
        segregated=True,
        enzymes={"MG_224_9MER_GTP": float(2 * n_edges + 5)},
    )
    subunits_0 = _total_ftsz_subunits(p_bind, st)
    upd = p_bind.next_update(1.0, st)
    _apply_isolated_update(st, upd)
    assert st["ftsZRing"]["numEdgesOneStraight"] == 0
    assert st["ftsZRing"]["numEdgesTwoStraight"] == n_edges
    assert upd["enzymes"] == {"MG_224_9MER_GTP": -float(2 * n_edges)}
    assert upd["boundEnzymes"] == {"MG_224_9MER_GTP": float(2 * n_edges)}
    assert "substrates" not in upd
    assert _total_ftsz_subunits(p_bind, st) == subunits_0

    # Phase 3 (hydrolyze & bend): -2*9*n_edges H2O, +2*9*n_edges PI & H; bound 9MER_GTP -> GDP.
    p_hyd = KarrCytokinesisProcess(
        {
            "rate_filament_binding_membrane": 0.0,
            "rate_filament_dissociation": 0.0,
            "rate_ftsz_gtp_hydrolysis": 1.0,
        }
    )
    cost = 2 * n_sub * n_edges
    st["substrates"]["H2O"] = float(cost)
    st["substrates_allocated"][p_hyd.name][p_hyd.water_wid] = float(cost)
    upd = p_hyd.next_update(1.0, st)
    for port in ("substrates", "enzymes", "boundEnzymes"):
        for val in upd.get(port, {}).values():
            assert np.rint(val) == val, f"Non-integer delta in {port}: {val!r}"
    assert set(upd["substrates"]) == {"PI", "H2O", "H"}
    assert upd["substrates"] == {"H2O": -float(cost), "PI": float(cost), "H": float(cost)}
    _apply_isolated_update(st, upd)
    assert st["ftsZRing"]["numEdgesTwoStraight"] == 0
    assert st["ftsZRing"]["numEdgesTwoBent"] == n_edges
    assert _total_ftsz_subunits(p_hyd, st) == subunits_0

    # Phase 4 (first bent ring dissociates into 9 monomers each): bound 9MER_GDP -> 9 MONOMER_GDP.
    p_diss = KarrCytokinesisProcess(
        {
            "rate_filament_binding_membrane": 0.0,
            "rate_filament_dissociation": 1.0,
            "rate_ftsz_gtp_hydrolysis": 0.0,
        }
    )
    upd = p_diss.next_update(1.0, st)
    _apply_isolated_update(st, upd)
    assert st["ftsZRing"]["numEdgesTwoBent"] == 0
    assert st["ftsZRing"]["numResidualBent"] == n_edges
    assert upd["boundEnzymes"] == {"MG_224_9MER_GDP": -float(n_edges)}
    assert upd["enzymes"] == {"MG_224_MONOMER_GDP": float(n_edges * n_sub)}
    assert "substrates" not in upd
    assert _total_ftsz_subunits(p_diss, st) == subunits_0


# ---------------------------------------------------------------------------
# 3. Chassis shared-store wiring (R23 state contract) & 147-cycle geometry
# ---------------------------------------------------------------------------


def test_chassis_wires_cytokinesis_shared_complex_bound_geometry_and_ftszring(
    primary_fixture: dict[str, Any],
    chassis_v6_bundle: dict[str, Any],
) -> None:
    """Shared-store contract (Cytokinesis.m:82-89, 120-124; Cytokinesis_flat.mat; R23).

    In ``build_karr_chassis_v6()``, Cytokinesis must wire into the shared
    ``geometry``, ``ftsZRing``, ``complex.counts``, and ``boundEnzymes`` stores
    and seed canonical fixture counts (matching R23 ``FtsZPolymerization`` and
    ``ProteinComplex_flat.mat``).
    """
    composite = chassis_v6_bundle["composite"]
    cyt_procs, cyt_steps = _cytokinesis_units_from_composite(composite)
    cyt_keys = set(cyt_procs) | set(cyt_steps)
    assert cyt_keys

    # Collect port -> store wiring across all Cytokinesis units in chassis_v6.
    wired_ports: dict[str, set[tuple[str, ...]]] = {}
    for key in cyt_keys:
        topo = composite.topology.get(key, {})
        if isinstance(topo, dict):
            for port_name, path in topo.items():
                wired_ports.setdefault(port_name, set()).add(tuple(path))

    assert ("geometry",) in wired_ports.get("geometry", set()), (
        f"Cytokinesis missing shared ('geometry',) wiring; got {wired_ports!r}"
    )
    assert ("ftsZRing",) in wired_ports.get("ftsZRing", set()), (
        f"Cytokinesis missing shared ('ftsZRing',) wiring; got {wired_ports!r}"
    )
    assert ("complex", "counts") in wired_ports.get("enzymes", set()), (
        f"Cytokinesis enzymes must wire to shared ('complex', 'counts'); got {wired_ports!r}"
    )
    assert ("boundEnzymes",) in wired_ports.get("boundEnzymes", set()), (
        f"Cytokinesis boundEnzymes must wire to shared ('boundEnzymes',); got {wired_ports!r}"
    )

    init = composite.initial_state
    assert "geometry" in init
    assert init["geometry"].get("width") == pytest.approx(primary_fixture["width"], abs=1e-18)
    assert init["geometry"].get("pinchedDiameter") == pytest.approx(
        primary_fixture["pinched_diameter"], abs=1e-18
    )
    assert init["geometry"].get("pinched") is False
    assert float(init["geometry"].get("volume", 0.0)) > 0.0

    assert "ftsZRing" in init, "chassis_v6 initial_state missing shared 'ftsZRing' store"
    ring_init = init["ftsZRing"]
    assert ring_init["numEdges"] == _matlab_calc_num_edges(
        primary_fixture["pinched_diameter"], primary_fixture["filament_length_nm"]
    )
    assert ring_init["numEdgesOneStraight"] == 0
    assert ring_init["numEdgesTwoStraight"] == 0
    assert ring_init["numEdgesTwoBent"] == 0
    assert ring_init["numResidualBent"] == 0
    assert ring_init["numFtsZSubunitsPerFilament"] == primary_fixture["num_subunits_per_filament"]
    assert ring_init["filamentLengthInNm"] == pytest.approx(
        primary_fixture["filament_length_nm"], abs=1e-12
    )

    complex_counts = init["complex"]["counts"]
    bound_enzymes = init["boundEnzymes"]
    for wid, expected_count in primary_fixture["initial_enzymes"].items():
        assert wid in complex_counts, f"chassis_v6 complex.counts missing Cytokinesis WID {wid}"
        assert complex_counts[wid] == pytest.approx(float(expected_count), abs=0.0)
        assert wid in bound_enzymes, f"chassis_v6 boundEnzymes missing Cytokinesis WID {wid}"
        assert bound_enzymes[wid] == pytest.approx(
            float(primary_fixture["initial_bound"][wid]), abs=0.0
        )


def test_full_147_cycle_geometry_pinched_diameter_and_post_pinch_dissociation(
    primary_fixture: dict[str, Any],
) -> None:
    """Exact MATLAB 147-cycle pinchedDiameter trajectory and post-pinch unbinding."""
    process = KarrCytokinesisProcess(
        {
            "rate_filament_binding_membrane": 1.0,
            "rate_filament_dissociation": 1.0,
            "rate_ftsz_gtp_hydrolysis": 1.0,
        }
    )
    d_expected = primary_fixture["pinched_diameter"]
    flen = primary_fixture["filament_length_nm"]
    n_sub = primary_fixture["num_subunits_per_filament"]
    expected_cycles, expected_total_h2o = _matlab_calc_required_pinching_cycles(
        d_expected, n_sub, flen
    )

    state = _isolated_state(
        process,
        segregated=True,
        enzymes={"MG_224_9MER_GTP": float(expected_total_h2o // n_sub)},
        substrates={"H2O": float(expected_total_h2o)},
        water_allocated=float(expected_total_h2o),
    )

    total_h2o_consumed = 0.0
    total_pi_produced = 0.0
    total_h_produced = 0.0
    for cycle in range(1, expected_cycles + 1):
        d_expected = _matlab_calc_next_pinched_diameter(d_expected, flen)
        upd = process.next_update(1.0, state)
        sub_d = upd.get("substrates", {})
        total_h2o_consumed += -float(sub_d.get("H2O", 0.0))
        total_pi_produced += float(sub_d.get("PI", 0.0))
        total_h_produced += float(sub_d.get("H", 0.0))
        _apply_isolated_update(state, upd)
        assert state["geometry"]["pinchedDiameter"] == pytest.approx(
            d_expected, rel=0.0, abs=1e-18
        ), f"pinchedDiameter mismatch at cycle {cycle}"

    assert state["geometry"]["pinchedDiameter"] == 0.0
    assert state["geometry"]["pinched"] is True
    assert state["ftsZRing"]["numEdges"] == 0
    assert state["cell"]["division_complete"] is True
    assert total_h2o_consumed == pytest.approx(float(expected_total_h2o), abs=0.0)
    assert total_pi_produced == pytest.approx(float(expected_total_h2o), abs=0.0)
    assert total_h_produced == pytest.approx(float(expected_total_h2o), abs=0.0)
    assert state["ftsZRing"]["numResidualBent"] > 0

    # Cytokinesis.m:203: `|| this.geometry.pinched` unbinds remaining residual filaments.
    upd_post = process.next_update(1.0, state)
    _apply_isolated_update(state, upd_post)
    assert state["ftsZRing"]["numResidualBent"] == 0
    assert all(v == 0.0 for v in state["boundEnzymes"].values())
    assert state["enzymes"]["MG_224_9MER_GTP"] == 0.0
    assert state["enzymes"]["MG_224_MONOMER_GDP"] == pytest.approx(
        float(expected_total_h2o), abs=0.0
    )


# ---------------------------------------------------------------------------
# 4. Process-private MCG16807 RNG discipline & Cohort-1 CellMassProjection
# ---------------------------------------------------------------------------


def test_process_private_mcg16807_rng_discipline_zero_global_numpy(
    primary_fixture: dict[str, Any],
) -> None:
    """Process-private MCG16807 stream (Process.m:283); zero global np.random."""
    source_path = _REPO_ROOT / "opencell/vivarium/karr_cytokinesis.py"
    tree = ast.parse(source_path.read_text(encoding="utf-8"), filename=str(source_path))
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Attribute)
            and node.attr == "random"
            and isinstance(node.value, ast.Name)
            and node.value.id in {"np", "numpy"}
        ):
            pytest.fail("Forbidden np.random usage in karr_cytokinesis.py")
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name != "random", "Forbidden stdlib random import"
        if isinstance(node, ast.ImportFrom):
            assert node.module not in {"random", "numpy.random"}

    # Zero RNG draws when chromosome is not segregated (Cytokinesis.m:174-176).
    p_idle = KarrCytokinesisProcess({"rng_seed": 7})
    state_before_idle = p_idle._rng.get_state()
    p_idle.next_update(
        1.0,
        _isolated_state(
            p_idle,
            segregated=False,
            enzymes={"MG_224_9MER_GTP": 50.0},
            water_allocated=1000.0,
        ),
    )
    assert p_idle._rng.get_state() == state_before_idle
    assert p_idle._rng.draw_count == 0

    # Global np.random state untouched + deterministic replay + MCG state restore.
    np_state_before = np.random.get_state()
    p1 = KarrCytokinesisProcess({"rng_seed": 36})
    p2 = KarrCytokinesisProcess({"rng_seed": 36})
    p3 = KarrCytokinesisProcess({"rng_seed": 99})
    assert isinstance(p1._rng, _MatlabCytokinesisRNG)

    st1 = _isolated_state(
        p1,
        segregated=True,
        enzymes={"MG_224_9MER_GTP": 500.0},
        substrates={"H2O": 100_000.0},
        water_allocated=100_000.0,
    )
    st2 = copy.deepcopy(st1)
    st3 = copy.deepcopy(st1)

    saved_states: list[tuple[int, dict[str, Any], dict[str, Any]]] = []
    for _ in range(25):
        rng_pre = p1._rng.get_state()
        st_pre = copy.deepcopy(st1)
        u1 = p1.next_update(1.0, st1)
        u2 = p2.next_update(1.0, st2)
        u3 = p3.next_update(1.0, st3)
        assert u1 == u2
        assert p1._rng.get_state() == p2._rng.get_state()
        saved_states.append((rng_pre, st_pre, u1))
        _apply_isolated_update(st1, u1)
        _apply_isolated_update(st2, u2)
        _apply_isolated_update(st3, u3)

    assert p1._rng.draw_count > 0
    assert p1._rng.get_state() != p3._rng.get_state()

    # Restoring a mid-run captured MCG16807 state reproduces that exact tick.
    mid_rng, mid_state, mid_expected = saved_states[10]
    p_restore = KarrCytokinesisProcess({"rng_seed": 0})
    p_restore._rng.set_state(mid_rng)
    assert p_restore.next_update(1.0, copy.deepcopy(mid_state)) == mid_expected

    np_state_after = np.random.get_state()
    assert np_state_before[0] == np_state_after[0]
    assert np.array_equal(np_state_before[1], np_state_after[1])
    assert np_state_before[2:] == np_state_after[2:]


def test_isolated_cohort1_cell_mass_projection_exact_mass_conservation(
    primary_fixture: dict[str, Any],
    chassis_v6_bundle: dict[str, Any],
) -> None:
    """Cohort-1 CellMassProjection conserves total dry mass (0.000000 Da drift)."""
    proj: CellMassProjection = chassis_v6_bundle["mass_projection"]
    process = KarrCytokinesisProcess(
        {
            "rate_filament_binding_membrane": 1.0,
            "rate_filament_dissociation": 1.0,
            "rate_ftsz_gtp_hydrolysis": 1.0,
        }
    )
    n_sub = primary_fixture["num_subunits_per_filament"]
    expected_cycles, total_h2o = _matlab_calc_required_pinching_cycles(
        primary_fixture["pinched_diameter"], n_sub, primary_fixture["filament_length_nm"]
    )
    n_polymers = total_h2o // n_sub

    sim_state = _isolated_state(
        process,
        segregated=True,
        enzymes={"MG_224_9MER_GTP": float(n_polymers)},
        substrates={"PI": 0.0, "H2O": float(total_h2o + 10_000), "H": 0.0},
        water_allocated=float(total_h2o + 10_000),
    )

    def _mass_view(st: dict[str, Any]) -> dict[str, Any]:
        return {
            "substrates": dict(st["substrates"]),
            "rna": {},
            "protein": {},
            "complex": {"counts": dict(st["enzymes"])},
        }

    mass_before = proj.compute(_mass_view(sim_state))

    for _ in range(expected_cycles + 1):
        upd = process.next_update(1.0, sim_state)
        _apply_isolated_update(sim_state, upd)

    assert sim_state["geometry"]["pinched"] is True
    assert all(v == 0.0 for v in sim_state["boundEnzymes"].values())

    mass_after = proj.compute(_mass_view(sim_state))
    expected_sub_delta_g = (
        float(total_h2o)
        * (proj.substrate_mw["PI"] + proj.substrate_mw["H"] - proj.substrate_mw["H2O"])
        / AVOGADRO
    )
    assert (mass_after.substrate_mass_g - mass_before.substrate_mass_g) == pytest.approx(
        expected_sub_delta_g, rel=1e-12, abs=0.0
    )
    assert (mass_after.protein_mass_g - mass_before.protein_mass_g) == pytest.approx(
        -expected_sub_delta_g, rel=1e-12, abs=0.0
    )
    assert mass_after.total_g == pytest.approx(mass_before.total_g, rel=1e-12, abs=0.0)


def test_chassis_cytokinesis_preserves_cohort1_cell_mass_projection(
    primary_fixture: dict[str, Any],
    chassis_v6_bundle: dict[str, Any],
) -> None:
    """Chassis-wired Cytokinesis mutates physical complex.counts + substrates seen by CellMassProjection."""
    composite = chassis_v6_bundle["composite"]
    proj: CellMassProjection = chassis_v6_bundle["mass_projection"]

    flen = primary_fixture["filament_length_nm"]
    n_sub = primary_fixture["num_subunits_per_filament"]
    # Pick a diameter in the final pinching cycle (result <= filament_m -> 0.0 in 1 cycle).
    d_final = flen * 1.0e-9 * 1.15
    assert _matlab_calc_next_pinched_diameter(d_final, flen) == 0.0
    n_edges = _matlab_calc_num_edges(d_final, flen)
    n_polymers = 2 * n_edges
    hydrolysis_cost = float(2 * n_sub * n_edges)

    initial_state = {
        "cell": {
            "ftsz_ring_complete": True,
            "division_progress": 0.0,
            "division_complete": False,
        },
        "chromosome": {
            "segregation_progress": 1.0,
            "segregated": True,
        },
        "geometry": {
            "width": primary_fixture["width"],
            "pinchedDiameter": d_final,
            "pinched": False,
            "volume": float(composite.initial_state.get("geometry", {}).get("volume", 1.2e-17)),
        },
        "ftsZRing": {
            "numEdges": n_edges,
            "numEdgesOneStraight": 0,
            "numEdgesTwoStraight": 0,
            "numEdgesTwoBent": 0,
            "numResidualBent": 0,
            "numFtsZSubunitsPerFilament": n_sub,
            "filamentLengthInNm": flen,
        },
        "complex": {
            "counts": {
                "MG_224_9MER_GTP": float(n_polymers),
                "MG_224_9MER_GDP": 0.0,
                "MG_224_MONOMER_GDP": 0.0,
                "MG_224_MONOMER_GTP": 0.0,
            }
        },
        "boundEnzymes": {
            "MG_224_9MER_GTP": 0.0,
            "MG_224_9MER_GDP": 0.0,
            "MG_224_MONOMER_GDP": 0.0,
            "MG_224_MONOMER_GTP": 0.0,
        },
        "substrates": {
            "PI": 0.0,
            "H2O": hydrolysis_cost + 500.0,
            "H": 0.0,
        },
        "requests": {KarrCytokinesisProcess.name: {"H2O": 0.0}},
        "substrates_allocated": {KarrCytokinesisProcess.name: {"H2O": 0.0}},
    }

    mass_before = proj.compute(initial_state)

    engine = _build_extracted_cytokinesis_engine(
        composite,
        initial_state=initial_state,
        bind_rate=1.0,
        dissociate_rate=1.0,
        hydrolyze_rate=1.0,
    )
    # Tick 1: bind -> hydrolyze -> pinch to 0 -> first bent ring dissociates.
    engine.update(1.0)
    # Tick 2: residual bent ring dissociates (pinched==True), returning boundEnzymes to 0.
    engine.update(1.0)
    after = engine.state.get_value()

    assert after["geometry"]["pinched"] is True
    assert after["geometry"]["pinchedDiameter"] == 0.0
    assert after["complex"]["counts"]["MG_224_9MER_GTP"] == pytest.approx(0.0, abs=0.0)
    assert after["complex"]["counts"]["MG_224_MONOMER_GDP"] == pytest.approx(
        hydrolysis_cost, abs=0.0
    )
    assert after["substrates"]["PI"] == pytest.approx(hydrolysis_cost, abs=0.0)
    assert after["substrates"]["H"] == pytest.approx(hydrolysis_cost, abs=0.0)
    assert after["substrates"]["H2O"] == pytest.approx(500.0, abs=0.0)
    assert all(v == 0.0 for v in after["boundEnzymes"].values())

    mass_after = proj.compute(after)
    assert mass_after.total_g == pytest.approx(mass_before.total_g, rel=1e-12, abs=0.0)
