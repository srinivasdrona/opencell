"""Frozen source contracts, not an L2 stochastic-parity or eligibility gate.

Authority: tRNAAminoacylation.m 281-314, 380-464; Simulation/evolveState.m
25-80; RandStream.m 236-239. All pool interventions below are UNIT controls
derived from the real flat fixture, never synthetic trajectory observations.
Legacy count/vector projections remain supported; in a full RNA-form state,
RNAModification's modified_counts owns mature/free RNA, not nascent counts.
"""

from __future__ import annotations

import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat
from vivarium.core.engine import Engine

_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_ROOT))

from opencell.vivarium.karr_composite import build_karr_chassis_v6
from opencell.vivarium.karr_request_calculators import RequestCalculatorTRNA
from opencell.vivarium.karr_trna_aminoacylation import KarrTRNAAminoacylationProcess


@pytest.fixture(scope="module")
def source() -> Any:
    return loadmat(
        _ROOT / "data/karr_fixtures/per_process/tRNAAminoacylation_flat.mat",
        squeeze_me=True,
        struct_as_record=False,
    )["data"].fixture


def _process(source: Any, **parameters: Any) -> KarrTRNAAminoacylationProcess:
    return KarrTRNAAminoacylationProcess(
        {"time_step": float(source.stepSizeSec), "rng_seed": int(source.seed), **parameters}
    )


def _state(source: Any, process: KarrTRNAAminoacylationProcess) -> dict[str, Any]:
    def counts(wids: list[str], values: Any) -> dict[str, float]:
        return dict(zip(wids, map(float, np.asarray(values).ravel()), strict=True))

    enzymes = counts(process.enzyme_wids, source.enzymes)
    substrates = counts(process.substrate_wids, source.substrates)
    return {
        "substrates": substrates,
        "substrates_allocated": {process.name: dict(substrates)},
        "rna": {
            "counts": counts(process.free_rna_wids, source.freeRNAs),
            "aminoacylated_counts": counts(
                process.aminoacylated_rna_wids, source.aminoacylatedRNAs
            ),
        },
        "protein": {"counts": {w: enzymes[w] for w in process.monomer_enzyme_wids}},
        "complex": {"counts": {w: enzymes[w] for w in process.complex_enzyme_wids}},
    }


def _single_rna(state: dict[str, Any], wid: str) -> None:
    state["rna"]["counts"] = {
        key: value if key == wid else 0.0 for key, value in state["rna"]["counts"].items()
    }


def _flux(process: KarrTRNAAminoacylationProcess, update: dict[str, Any]) -> np.ndarray:
    charged = update.get("rna", {}).get("aminoacylated_counts", {})
    return np.asarray([charged.get(w, 0.0) for w in process.aminoacylated_rna_wids])


def _assert_writeback(
    source: Any, process: KarrTRNAAminoacylationProcess, update: dict[str, Any]
) -> np.ndarray:
    flux = _flux(process, update)
    np.testing.assert_array_equal(flux, np.floor(flux))
    assert np.all(flux >= 0)
    expected = source.reactionStoichiometryMatrix @ source.reactionModificationMatrix @ flux
    actual = [update.get("substrates", {}).get(w, 0.0) for w in process.substrate_wids]
    np.testing.assert_array_equal(actual, expected)
    rna_update = update.get("rna", {})
    free_update = rna_update.get("modified_counts", rna_update.get("counts", {}))
    np.testing.assert_array_equal([free_update.get(w, 0.0) for w in process.free_rna_wids], -flux)
    return flux


@pytest.mark.parametrize("intervention", ["snapshot", "empty_pool", "charged_only", "no_enzyme"])
def test_current_request_is_source_demand_not_availability(source: Any, intervention: str) -> None:
    """Current demand has a +1 RNA term, charged RNA and live enzymes, but no pool term."""
    process = _process(source)
    state = _state(source, process)
    if intervention == "empty_pool":
        state["substrates"] = dict.fromkeys(process.substrate_wids, 0.0)
    elif intervention == "charged_only":
        state["rna"]["counts"] = dict.fromkeys(process.free_rna_wids, 0.0)
    elif intervention == "no_enzyme":
        for port in ("protein", "complex"):
            state[port]["counts"] = dict.fromkeys(state[port]["counts"], 0.0)
    free = np.asarray([state["rna"]["counts"][w] for w in process.free_rna_wids])
    charged = np.asarray(
        [state["rna"]["aminoacylated_counts"][w] for w in process.aminoacylated_rna_wids]
    )
    enzymes = np.asarray([
        state["complex"]["counts"][w] if w in process.complex_enzyme_wids
        else state["protein"]["counts"][w]
        for w in process.catalytic_enzyme_wids
    ])
    expected = np.maximum(0, -source.reactionStoichiometryMatrix) @ np.minimum(
        source.reactionModificationMatrix @ (free + charged + 1),
        source.reactionCatalysisMatrix @ enzymes * float(source.stepSizeSec),
    )
    update = RequestCalculatorTRNA({"trna_proc": process}).next_update(
        float(source.stepSizeSec), state
    )
    np.testing.assert_array_equal(
        [update["requests"][process.name][w] for w in process.substrate_wids], expected
    )


def test_request_engine_projects_all_live_source_inputs(source: Any) -> None:
    process = _process(source)
    state = _state(source, process)
    state["rna"]["modified_counts"] = state["rna"]["counts"]
    state["rna"]["counts"] = dict.fromkeys(process.free_rna_wids, 0.0)
    expected = np.maximum(0, -source.reactionStoichiometryMatrix) @ np.minimum(
        source.reactionModificationMatrix
        @ (np.asarray(source.freeRNAs) + np.asarray(source.aminoacylatedRNAs) + 1),
        source.reactionCatalysisMatrix
        @ np.asarray(source.enzymes)[:len(process.catalytic_enzyme_wids)]
        * float(source.stepSizeSec),
    )
    calculator = RequestCalculatorTRNA({"trna_proc": process})
    engine = Engine(
        steps={calculator.name: calculator},
        topology={calculator.name: {
            port: (port,) for port in ("substrates", "rna", "protein", "complex", "requests")
        }},
        initial_state=state, display_info=False,
    )
    engine.update(float(source.stepSizeSec))
    actual = engine.state.get_value()["requests"][process.name]
    engine.end()
    np.testing.assert_array_equal([actual[w] for w in process.substrate_wids], expected)


def test_full_fixture_matrix_and_charge_conservation_on_public_path(source: Any) -> None:
    process = _process(source)
    state = _state(source, process)
    before = deepcopy(state)
    update = process.next_update(float(source.stepSizeSec), state)
    flux = _assert_writeback(source, process, update)
    assert flux.sum() > 0
    assert np.all(flux <= np.asarray(source.freeRNAs))
    assert set(update["rna"]["aminoacylated_counts"]) <= set(
        np.asarray(source.aminoacylatedRNAWholeCellModelIDs).tolist()
    )
    np.testing.assert_array_equal(
        np.asarray(process.aminoacylated_rna_wids), source.aminoacylatedRNAWholeCellModelIDs
    )
    assert state == before, "next_update must not mutate the supplied before-state"


@pytest.mark.parametrize(
    ("wid", "donor"), [("MG471", "ALA"), ("MG488", "FTHF10"), ("MG502", "GLN"), ("MG_0004", "ALA")]
)
def test_limited_donor_full_matrix_and_water_exception(source: Any, wid: str, donor: str) -> None:
    """One fixture-stoichiometric donor grant; transfer rows must not charge twice."""
    process = _process(source)
    state = _state(source, process)
    _single_rna(state, wid)
    idx = process.free_rna_wids.index(wid)
    row = np.asarray(source.speciesReactantByproductMatrix)[idx]
    state["substrates_allocated"][process.name][donor] = float(
        row[process.substrate_wids.index(donor)]
    )
    if wid == "MG502":
        state["substrates_allocated"][process.name]["H2O"] = 0.0
    update = process.next_update(float(source.stepSizeSec), state)
    expected_flux = np.zeros_like(np.asarray(source.freeRNAs))
    expected_flux[idx] = 1
    np.testing.assert_array_equal(_assert_writeback(source, process, update), expected_flux)


def test_initial_reactant_mask_blocks_net_zero_glutamate_bootstrap(source: Any) -> None:
    process = _process(source)
    state = _state(source, process)
    _single_rna(state, "MG502")
    state["substrates_allocated"][process.name]["GLU"] = 0.0
    assert process.next_update(float(source.stepSizeSec), state) == {}, (
        "Initial GLU reactant requirement remains active even when transfer net GLU cancels"
    )


@pytest.mark.parametrize("intervention", ["zero_grant", "zero_live_enzymes"])
def test_no_global_pool_or_cached_enzyme_rescue(source: Any, intervention: str) -> None:
    process = _process(source)
    state = _state(source, process)
    assert process.next_update(float(source.stepSizeSec), state), "positive fixture control"
    if intervention == "zero_grant":
        state["substrates_allocated"][process.name] = dict.fromkeys(process.substrate_wids, 0.0)
    else:
        for port in ("protein", "complex"):
            state[port]["counts"] = dict.fromkeys(state[port]["counts"], 0.0)
    assert process.next_update(float(source.stepSizeSec), state) == {}


def test_engine_live_split_enzymes_are_not_shadowed_by_zero_legacy_port(source: Any) -> None:
    """Real declared Engine projection must not replace live catalytic proteins with zeros."""
    process = _process(source)
    state = _state(source, process)
    _single_rna(state, "MG471")
    donor = process.substrate_wids.index("ALA")
    state["substrates_allocated"][process.name]["ALA"] = float(
        source.speciesReactantByproductMatrix[process.free_rna_wids.index("MG471"), donor]
    )
    engine = Engine(
        processes={process.name: process},
        topology={process.name: {
            port: (port,) for port in
            ("substrates", "rna", "protein", "complex", "substrates_allocated")
        }},
        initial_state=state, display_info=False,
    )
    engine.update(float(source.stepSizeSec))
    actual = engine.state.get_value()["rna"]["aminoacylated_counts"]["MG471"]
    before = state["rna"]["aminoacylated_counts"]["MG471"]
    engine.end()
    assert actual == before + 1, (
        "Engine's schema-default enzymes port must not shadow the live split catalytic pool"
    )


@pytest.mark.parametrize("mature_available", [False, True], ids=["nascent_only", "mature_only"])
def test_full_rna_forms_only_mature_free_rna_can_be_charged(source: Any, mature_available: bool) -> None:
    process = _process(source)
    rna = loadmat(
        _ROOT / "data/karr_fixtures/per_process/Rna_flat.mat",
        squeeze_me=True, struct_as_record=False,
    )["data"].fixture
    global_rna = np.asarray(source.aminoacylatedRNAGlobalIndexs).astype(int) - 1
    for indices, wids in (
        (rna.matureIndexs, process.free_rna_wids),
        (rna.aminoacylatedIndexs, process.aminoacylated_rna_wids),
    ):
        rows = np.asarray(indices).astype(int)[global_rna] - 1
        np.testing.assert_array_equal(np.asarray(rna.wholeCellModelIDs)[rows], wids)
    state = _state(source, process)
    _single_rna(state, "MG471")
    mature = deepcopy(state["rna"]["counts"])
    state["rna"]["modified_counts"] = (
        mature if mature_available else dict.fromkeys(mature, 0.0)
    )
    if mature_available:
        state["rna"]["counts"] = dict.fromkeys(mature, 0.0)
    update = process.next_update(float(source.stepSizeSec), state)
    assert bool(_flux(process, update).sum()) == mature_available, (
        "Full RNA forms: modified_counts is mature/free authority; counts is not mature RNA."
    )
    if mature_available:
        _assert_writeback(source, process, update)
        assert not update["rna"].get("counts"), "Never consume the nascent/processed authority"
        assert update["rna"]["modified_counts"]["MG471"] < 0


def test_legacy_rna_vectors_still_use_public_charging_path(source: Any) -> None:
    process = _process(source)
    state = _state(source, process)
    expected = process.next_update(float(source.stepSizeSec), deepcopy(state))
    legacy_process = _process(source)
    state["freeRNAs"] = np.asarray(source.freeRNAs).copy()
    state["aminoacylatedRNAs"] = np.asarray(source.aminoacylatedRNAs).copy()
    del state["rna"]
    assert legacy_process.next_update(float(source.stepSizeSec), state) == expected


class _BoundaryUniforms(np.random.Generator):
    """UNIT uniforms at valid interval endpoints, not a fitted stream or parity claim."""

    def __init__(self, seed: int, upper: bool) -> None:
        super().__init__(np.random.PCG64(seed))
        self.upper = upper
        self.shapes: list[tuple[int, ...]] = []

    def random(self, size=None, dtype=np.float64, out=None):
        shape = np.shape(np.empty(size)) if size is not None else ()
        self.shapes.append(shape)
        values = np.full(shape, np.nextafter(1.0, 0.0) if self.upper else 0.0, dtype=dtype)
        if out is not None:
            out[...] = values
            return out
        return values if size is not None else float(values)


@pytest.mark.parametrize("upper", [False, True], ids=["round_up", "round_down"])
def test_fractional_catalysis_uses_uniform_stochastic_rounding(source: Any, upper: bool) -> None:
    process = _process(source)
    state = _state(source, process)
    wid = "MG471"
    _single_rna(state, wid)
    state["rna"]["counts"][wid] = 1.0
    row = process.free_rna_wids.index(wid)
    columns = np.asarray(source.speciesIndexs_enzymes).ravel().astype(int) - 1
    coefficients = np.asarray(source.speciesReactantByproductMatrix)[row, columns]
    fraction = 1 / (1 + 1)
    for enzyme, coefficient in zip(process.catalytic_enzyme_wids, coefficients, strict=True):
        if coefficient > 0:
            port = "complex" if enzyme in process.complex_enzyme_wids else "protein"
            state[port]["counts"][enzyme] = float(coefficient * fraction)
    uniforms = _BoundaryUniforms(int(source.seed), upper)
    process._rng = uniforms
    update = process.next_update(float(source.stepSizeSec), state)
    expected = np.zeros_like(np.asarray(source.freeRNAs))
    expected[row] = int(not upper)
    np.testing.assert_array_equal(_assert_writeback(source, process, update), expected)
    assert uniforms.shapes[0] == np.shape(source.freeRNAs)
    if not upper:
        assert () in uniforms.shapes, "Single reaction selection uses one additional uniform"


@pytest.mark.parametrize("bounded", [False, True], ids=["default_exhaustion", "unit_one_iteration_cap"])
def test_solver_does_not_return_with_guaranteed_feasible_reactions(source: Any, bounded: bool) -> None:
    """A source-case UNIT cap is not a claim that the default cap is reached naturally."""
    process = _process(source, **({"max_stochastic_iterations": 1} if bounded else {}))
    state = _state(source, process)
    update = process.next_update(float(source.stepSizeSec), state)
    flux = _assert_writeback(source, process, update)
    assert flux.sum() > 0
    initial = np.concatenate([source.substrates, np.asarray(source.enzymes)[:len(
        np.asarray(source.speciesIndexs_enzymes).ravel()
    )], source.freeRNAs])
    residual = initial - flux @ source.speciesReactantByproductMatrix
    matrix = np.maximum(0, source.speciesReactantByproductMatrix)
    with np.errstate(divide="ignore", invalid="ignore"):
        limits = residual[np.newaxis, :] / matrix
    limits[:, int(source.substrateIndexs_water) - 1] = np.nan
    limits[:, int(source.substrateIndexs_hydrogen) - 1] = np.nan
    enzyme_cols = np.asarray(source.speciesIndexs_enzymes).ravel().astype(int) - 1
    other_cols = np.setdiff1d(np.arange(matrix.shape[1]), enzyme_cols)
    guaranteed = np.minimum(
        np.floor(np.nanmin(limits[:, enzyme_cols], axis=1)),
        np.nanmin(limits[:, other_cols], axis=1),
    )
    assert not np.any(guaranteed >= 1), (
        "MATLAB terminates only when reaction limits are empty; feasible RNA WIDs: "
        f"{np.asarray(process.free_rna_wids)[guaranteed >= 1].tolist()}"
    )


@pytest.fixture(scope="module")
def consumer_boundary(source: Any) -> dict[str, Any]:
    """Actual v6 pair topology/timing; captured fixture UNIT, not autonomous parity."""
    chassis = build_karr_chassis_v6()
    target_names = {"karr_trna_aminoacylation", "karr_translation"}
    processes = {k: v for k, v in chassis["processes"].items() if k in target_names}
    steps = {k: v for k, v in chassis["steps"].items() if k in target_names}
    names = set(processes) | set(steps)
    topology = {k: v for k, v in chassis["topology"].items() if k in names}
    flow = {
        k: [p for p in deps if p[0] in names]
        for k, deps in chassis["flow"].items() if k in names
    }
    trna = (processes | steps)["karr_trna_aminoacylation"]
    translation = (processes | steps)["karr_translation"]
    # A separate assertion covers the default zero-legacy-enzyme shadow.
    # This complete captured local enzyme vector makes scheduling measurable.
    initial = _state(source, trna)
    initial["enzymes"] = dict(zip(
        trna.enzyme_wids, map(float, np.asarray(source.enzymes)), strict=True
    ))
    request = chassis["steps"]["request_calculator_trna"].next_update(
        float(trna.parameters["time_step"]), initial
    )
    allocated = chassis["steps"]["karr_allocation_step"].next_update(
        float(trna.parameters["time_step"]),
        {"substrates": initial["substrates"], "requests": request["requests"]},
    )
    initial.setdefault("substrates_allocated", {})[trna.name] = allocated[
        "substrates_allocated"
    ][trna.name]
    observations: dict[str, Any] = {}
    original = trna.next_update
    engine: Engine

    def observe_trna(timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        update = original(timestep, states)
        observations.setdefault("trna", (deepcopy(states["rna"]), deepcopy(update)))
        return update

    def observe_translation(timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        observations.setdefault("consumer", {
            "ports": deepcopy(states), "committed_rna": deepcopy(engine.state.get_value()["rna"]),
        })
        return {}  # Read-only boundary control: no Translation biology.

    trna.next_update = observe_trna
    translation.next_update = observe_translation
    engine = Engine(
        processes=processes, steps=steps, topology=topology, flow=flow,
        initial_state=initial, display_info=False,
    )
    engine.update(float(trna.parameters["time_step"]))
    before, update = observations["trna"]
    flux = _flux(trna, update)
    assert flux.sum() > 0, "Captured fixture before-state must actually charge"
    observations["expected_charged"] = {
        wid: before["aminoacylated_counts"][wid] + delta
        for wid, delta in zip(trna.aminoacylated_rna_wids, flux, strict=True)
    }
    engine.end()
    return observations


def test_actual_translation_boundary_has_charged_rna_port(consumer_boundary: dict[str, Any]) -> None:
    ports = consumer_boundary["consumer"]["ports"]
    actual = ports.get("rna", {}).get("aminoacylated_counts", {})
    assert actual == consumer_boundary["expected_charged"], (
        "Actual Translation input projection must expose all charged RNA, without a test-added port"
    )


def test_trna_is_committed_before_actual_translation_evaluation(consumer_boundary: dict[str, Any]) -> None:
    actual = consumer_boundary["consumer"]["committed_rna"]["aminoacylated_counts"]
    expected = consumer_boundary["expected_charged"]
    assert {wid: actual[wid] for wid in expected} == expected, (
        "Source hard-before means visible committed charging, not process dictionary order"
    )
