"""Frozen PP1 UNIT counterexamples, not a replay or eligibility verdict.

Authority: ProteinProcessingI.m copyFromState/copyToState (152-164),
calcResourceRequirements_Current (218-233), evolveState (239-322);
RandStream.m stochasticRound (237-241); Simulation/evolveState.m (24-73).
Fixture parameters/IDs come directly from ProteinProcessingI_flat.mat.
UNIT interventions set named precursor molecules/resources, not oracle outputs.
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

_REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
if "opencell" in sys.modules:
    loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in loaded.parents:
        for name in list(sys.modules):
            if name == "opencell" or name.startswith("opencell."):
                del sys.modules[name]

from test_karr_protein_processing_i import _blank_state
from test_karr_request_calculators import _base_state, _build_calc

import opencell
from opencell.vivarium.karr_composite import build_karr_chassis_v6
from opencell.vivarium.karr_protein_processing_i import KarrProteinProcessingIProcess
from opencell.vivarium.protein_state import MIGRATED_WIDS

assert _REPO_ROOT in Path(opencell.__file__).resolve().parents

_SCRATCH_RESET = {"_rng": "karr-persistent: no per-tick reset or fitted burns"}


@pytest.fixture(scope="module")
def source() -> Any:
    return loadmat(
        _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "ProteinProcessingI_flat.mat",
        squeeze_me=True,
        struct_as_record=False,
    )["data"].fixture


def _ids(source: Any) -> list[str]:
    return [str(wid) for wid in np.asarray(source.unprocessedMonomerWholeCellModelIDs).reshape(-1)]


def _indices(source: Any, *, cleavage: bool, migrated: bool = False) -> np.ndarray:
    mask = np.asarray(source.nascentMonomerNTerminalMethionineCleavages).reshape(-1).astype(bool)
    return np.asarray(
        [
            i
            for i, wid in enumerate(_ids(source))
            if bool(mask[i]) == cleavage and (wid in MIGRATED_WIDS) == migrated
        ],
        dtype=np.int64,
    )


def _process(source: Any) -> KarrProteinProcessingIProcess:
    return KarrProteinProcessingIProcess(
        {"time_step": float(source.stepSizeSec), "rng_seed": int(source.seed)}
    )


def _state(process: KarrProteinProcessingIProcess, source: Any) -> dict[str, Any]:
    state = _blank_state(process)
    state["substrates"] = dict(
        zip(process.substrate_wids, np.asarray(source.substrates).reshape(-1), strict=True)
    )
    for wid, count in zip(
        process.enzyme_wids, np.asarray(source.enzymes).reshape(-1), strict=True
    ):
        branch = (
            state["complex"]["counts"]
            if wid in process.complex_enzyme_wids
            else state["protein"]["enzyme_counts"]
        )
        branch[wid] = float(count)
    state["protein"]["compartment_counts"] = {"nascent": {}, "processed_i": {}}
    return state


def _calc_state(calc: Any, source: Any) -> dict[str, Any]:
    state = _base_state(calc)
    target = _state(calc._pp1_proc, source)
    state["substrates"] = target["substrates"]
    for owner in ("protein", "complex"):
        for branch, values in target[owner].items():
            state[owner].setdefault(branch, {}).update(values)
    state["substrates_allocated"] = target["substrates_allocated"]
    return state


def _water(process: KarrProteinProcessingIProcess) -> str:
    return process.substrate_wids[process.substrate_idx_water]


def _grant(state: dict[str, Any], process: KarrProteinProcessingIProcess, count: float) -> None:
    state["substrates_allocated"][process.name][_water(process)] = count


def _put_nascent(state: dict[str, Any], wid: str, count: float) -> None:
    if wid in MIGRATED_WIDS:
        state["protein"]["compartment_counts"]["nascent"][wid] = {"c": count}
    else:
        state["protein"]["unprocessed_counts"][wid] = count


def _source_demand(source: Any, nascent: np.ndarray, enzymes: np.ndarray) -> float:
    """Direct Current-method upper bound, before water availability/grant."""
    deformylase = int(source.enzymeIndexs_deformylase) - 1
    aminopeptidase = int(source.enzymeIndexs_methionineAminoPeptidase) - 1
    enzymes = np.asarray(enzymes, dtype=np.float64)
    mask = np.asarray(source.nascentMonomerNTerminalMethionineCleavages).reshape(-1).astype(bool)
    return float(
        min(
            np.ceil(enzymes[deformylase] * float(source.deformylaseSpecificRate) * source.stepSizeSec),
            nascent.sum(),
        )
        + min(
            np.ceil(
                enzymes[aminopeptidase]
                * float(source.methionineAminoPeptidaseSpecificRate)
                * source.stepSizeSec
            ),
            nascent[mask].sum(),
        )
    )


def _assert_transition(
    process: KarrProteinProcessingIProcess,
    source: Any,
    state: dict[str, Any],
    expected: np.ndarray,
) -> dict[str, Any]:
    """Check every count delta, both protein owners and all four substrates."""
    before = deepcopy(state)
    update = process.next_update(float(source.stepSizeSec), state)
    assert state == before, "next_update must not mutate its live-before input"
    protein = update.get("protein", {})
    actual = np.asarray(
        [
            protein.get("compartment_counts", {}).get("processed_i", {}).get(wid, {}).get("c", 0)
            if wid in MIGRATED_WIDS
            else protein.get("processed_counts", {}).get(wid, 0)
            for wid in _ids(source)
        ]
    )
    consumed = np.asarray(
        [
            protein.get("compartment_counts", {}).get("nascent", {}).get(wid, {}).get("c", 0)
            if wid in MIGRATED_WIDS
            else protein.get("unprocessed_counts", {}).get(wid, 0)
            for wid in _ids(source)
        ]
    )
    assert np.array_equal(actual, np.rint(actual)), "fractional processed delta"
    assert np.array_equal(consumed, np.rint(consumed)), "fractional nascent delta"
    assert np.array_equal(actual, expected), (
        f"source processed vector: actual={[(wid, n) for wid, n in zip(_ids(source), actual, strict=True) if n]} "
        f"expected={[(wid, n) for wid, n in zip(_ids(source), expected, strict=True) if n]}"
    )
    assert np.array_equal(consumed, -expected), "nascent ownership must be consumed exactly once"
    for branch, sign in (("unprocessed_counts", -1), ("processed_counts", 1)):
        assert protein.get(branch, {}) == {
            wid: sign * expected[i]
            for i, wid in enumerate(_ids(source))
            if expected[i] and wid not in MIGRATED_WIDS
        }, "unexpected form/WID write"
    expected_authority = {
        form: {
            wid: {"c": sign * expected[i]}
            for i, wid in enumerate(_ids(source))
            if expected[i] and wid in MIGRATED_WIDS
        }
        for form, sign in (("nascent", -1), ("processed_i", 1))
    }
    if any(expected_authority.values()):
        assert protein.get("compartment_counts", {}) == expected_authority
    else:
        assert not protein.get("compartment_counts"), "unexpected compartment/form write"
    for branch in ("unprocessed_counts", "processed_counts", "counts"):
        assert not (set(protein.get(branch, {})) & set(MIGRATED_WIDS)), "legacy migrated write"
    assert not protein.get("counts"), "mature counts are not a nascent/processed-I owner"
    mask = np.asarray(source.nascentMonomerNTerminalMethionineCleavages).reshape(-1).astype(bool)
    total = expected.sum()
    cleaved = expected[mask].sum()
    expected_substrates = np.zeros(len(process.substrate_wids))
    expected_substrates[int(source.substrateIndexs_water) - 1] = -(total + cleaved)
    expected_substrates[int(source.substrateIndexs_hydrogen) - 1] = total
    expected_substrates[int(source.substrateIndexs_formate) - 1] = total
    expected_substrates[int(source.substrateIndexs_methionine) - 1] = cleaved
    actual_substrates = np.asarray(
        [update.get("substrates", {}).get(wid, 0) for wid in process.substrate_wids]
    )
    assert np.array_equal(actual_substrates, np.rint(actual_substrates))
    assert np.array_equal(actual_substrates, expected_substrates)
    assert not (set(update.get("substrates", {})) - set(process.substrate_wids))
    assert total + cleaved <= state["substrates_allocated"][process.name][_water(process)]
    assert not (set(update) - {"protein", "substrates"}), "unexpected public write"
    return update


class _SourceDraws(np.random.Generator):
    """UNIT legal draw realizations, NOT fitted MATLAB/NumPy seed equivalence.

    Uniform endpoints expose stochasticRound rather than floor; concentrated
    multinomial draws expose source min-clipping (with replacement). The
    inherited hypergeometric remains a real without-replacement sampler.
    """

    def __init__(self, seed: int, *, round_up: bool = False) -> None:
        super().__init__(np.random.PCG64(np.random.SeedSequence(seed)))
        self.round_up = round_up
        self.draws: list[tuple[str, Any]] = []

    def random(self, size=None, dtype=np.float64, out=None) -> Any:
        value = 0.0 if self.round_up else np.nextafter(1.0, 0.0)
        self.draws.append(("uniform", size))
        result = np.full(size, value, dtype=dtype) if size is not None else value
        if out is not None:
            out[...] = result
            return out
        return result

    def uniform(self, low=0.0, high=1.0, size=None) -> Any:
        return low + (high - low) * self.random(size)

    def multinomial(self, n, pvals, size=None) -> np.ndarray:
        assert size is None, "source PP1 makes one multinomial realization per stage"
        probs = np.asarray(pvals)
        self.draws.append(("multinomial", (int(n), tuple(probs))))
        counts = np.zeros(probs.size, dtype=np.int64)
        if n:
            counts[int(np.flatnonzero(probs > 0)[0])] = int(n)
        return counts


@pytest.mark.parametrize("availability", ["zero", "one", "fixture"])
def test_current_h2o_demand_is_source_upper_bound_not_available_pool(source, availability) -> None:
    """UNIT one cleavable and one plain nascent; demand stays constant."""
    calc = _build_calc()
    process = calc._pp1_proc
    state = _calc_state(calc, source)
    nascent = np.zeros(len(_ids(source)))
    for idx in (_indices(source, cleavage=True)[0], _indices(source, cleavage=False)[0]):
        nascent[idx] = 1
        _put_nascent(state, _ids(source)[idx], 1)
    state["substrates"][_water(process)] = {
        "zero": 0, "one": 1, "fixture": source.substrates[int(source.substrateIndexs_water) - 1]
    }[availability]
    expected = dict.fromkeys(process.substrate_wids, 0.0)
    expected[_water(process)] = _source_demand(source, nascent, np.asarray(source.enzymes))
    assert calc.next_update(float(source.stepSizeSec), state)["requests"][process.name] == expected


def test_current_demand_uses_ceil_enzyme_capacity_and_cleavage_subset(source) -> None:
    """UNIT fractional deformylase capacity; absent MAP has zero cleavage demand."""
    calc = _build_calc()
    process = calc._pp1_proc
    state = _calc_state(calc, source)
    nascent = np.zeros(len(_ids(source)))
    for idx in (_indices(source, cleavage=True)[0], _indices(source, cleavage=False)[0]):
        nascent[idx] = 1
        _put_nascent(state, _ids(source)[idx], 1)
    enzymes = np.zeros_like(np.asarray(source.enzymes), dtype=np.float64)
    enzymes[int(source.enzymeIndexs_deformylase) - 1] = (
        1 / source.deformylaseSpecificRate / (1 + 1)
    )
    state["complex"]["counts"][process.enzyme_wids[process.enzyme_idx_deformylase]] = (
        enzymes[int(source.enzymeIndexs_deformylase) - 1]
    )
    state["protein"]["enzyme_counts"][process.enzyme_wids[process.enzyme_idx_methionine_aminopeptidase]] = 0
    state["substrates"][_water(process)] = 0
    request = calc.next_update(float(source.stepSizeSec), state)["requests"][process.name]
    assert request[_water(process)] == _source_demand(source, nascent, enzymes) == 1
    assert all(value == 0 for wid, value in request.items() if wid != _water(process))


@pytest.mark.parametrize("live", [True, False], ids=["live-cytosol", "legacy-poison-only"])
def test_migrated_current_request_obeys_nascent_cytosol_authority(source, live) -> None:
    """UNIT migrated plain precursor, contradictory legacy nascent queue."""
    calc = _build_calc()
    process = calc._pp1_proc
    state = _calc_state(calc, source)
    idx = _indices(source, cleavage=False, migrated=True)[0]
    wid = _ids(source)[idx]
    _put_nascent(state, wid, float(live))
    state["protein"]["unprocessed_counts"][wid] = float(not live)
    state["substrates"][_water(process)] = 1
    request = calc.next_update(float(source.stepSizeSec), state)["requests"][process.name]
    assert request[_water(process)] == float(live)


def test_empty_nonmigrated_nascent_is_not_rebuilt_from_mature_counts(source) -> None:
    """UNIT mature legacy poison cannot resurrect a source-zero nascent pool."""
    process = _process(source)
    state = _state(process, source)
    wid = _ids(source)[_indices(source, cleavage=False)[0]]
    state["protein"]["counts"][wid] = 1
    _grant(state, process, 1)
    assert process.next_update(float(source.stepSizeSec), state) == {}


def test_water_limited_joint_stage_uses_stochastic_water_split_not_cleavage_priority(source) -> None:
    """UNIT U just below one: floor(4/3) water to cleavage, leaving one plain event."""
    process = _process(source)
    process._rng = _SourceDraws(int(source.seed))
    state = _state(process, source)
    cleavage = _indices(source, cleavage=True)[0]
    plain = _indices(source, cleavage=False)[0]
    for idx in (cleavage, plain):
        _put_nascent(state, _ids(source)[idx], 1)
    water = 1 + 1
    _grant(state, process, water)
    # Source: demand=2 deformylations+1 cleavage; stochasticRound(2*2*1/3)=1.
    water_cleavage = np.floor(water * (1 + 1) / ((1 + 1) + 1))
    assert np.floor(water_cleavage / (1 + 1)) == 0
    expected = np.zeros(len(_ids(source)))
    expected[plain] = water - water_cleavage
    _assert_transition(process, source, state, expected)


def test_water_limited_deformylation_multinomial_clips_instead_of_refilling(source) -> None:
    """UNIT three plain species; mnrnd may draw one species twice, then min clips."""
    process = _process(source)
    process._rng = _SourceDraws(int(source.seed))
    state = _state(process, source)
    indices = _indices(source, cleavage=False)[:3]
    for idx in indices:
        _put_nascent(state, _ids(source)[idx], 1)
    water = len(indices) - 1
    _grant(state, process, water)
    expected = np.zeros(len(_ids(source)))
    expected[indices[0]] = min(1, water)
    _assert_transition(process, source, state, expected)


def test_fractional_deformylase_activity_stochastically_rounds_before_commit(source) -> None:
    """UNIT half-reaction enzyme activity, legal U=0 selects one source event."""
    process = _process(source)
    process._rng = _SourceDraws(int(source.seed), round_up=True)
    state = _state(process, source)
    idx = _indices(source, cleavage=False)[0]
    _put_nascent(state, _ids(source)[idx], 1)
    state["complex"]["counts"][process.enzyme_wids[process.enzyme_idx_deformylase]] = (
        1 / source.deformylaseSpecificRate / source.stepSizeSec / (1 + 1)
    )
    _grant(state, process, 1)
    expected = np.zeros(len(_ids(source)))
    expected[idx] = 1
    _assert_transition(process, source, state, expected)


@pytest.mark.parametrize("cleavage", [True, False])
def test_full_water_and_source_enzymes_commit_all_products_once(source, cleavage) -> None:
    """Positive UNIT guard: full signal/consume/byproduct matrices on public path."""
    process = _process(source)
    state = _state(process, source)
    idx = _indices(source, cleavage=cleavage)[0]
    _put_nascent(state, _ids(source)[idx], 1)
    _grant(state, process, 1 + int(cleavage))
    expected = np.zeros(len(_ids(source)))
    expected[idx] = 1
    _assert_transition(process, source, state, expected)


@pytest.mark.parametrize("grant", ["zero", "missing"])
def test_zero_or_missing_grant_never_reads_global_water(source, grant) -> None:
    """Positive UNIT guard: abundant fixture pool is not an implicit grant."""
    process = _process(source)
    state = _state(process, source)
    idx = _indices(source, cleavage=False)[0]
    _put_nascent(state, _ids(source)[idx], 1)
    if grant == "missing":
        state.pop("substrates_allocated")

    class NoGlobalRead(dict):
        def get(self, key, default=None):
            raise AssertionError(f"global substrate read bypassed allocation: {key}")

    state["substrates"] = NoGlobalRead(state["substrates"])
    assert process.next_update(float(source.stepSizeSec), state) == {}


@pytest.mark.parametrize("live", [True, False], ids=["live-cytosol", "wrong-compartment-and-legacy"])
def test_migrated_public_evolution_already_uses_only_cytosolic_authority(source, live) -> None:
    """Positive UNIT guard: migrated nascent->processed-I stays cytosolic."""
    process = _process(source)
    state = _state(process, source)
    idx = _indices(source, cleavage=False, migrated=True)[0]
    wid = _ids(source)[idx]
    _put_nascent(state, wid, float(live))
    state["protein"]["compartment_counts"]["nascent"][wid]["m"] = 1
    state["protein"]["unprocessed_counts"][wid] = float(not live)
    state["protein"]["counts"][wid] = 1
    _grant(state, process, 1)
    expected = np.zeros(len(_ids(source)))
    expected[idx] = float(live)
    _assert_transition(process, source, state, expected)


def test_actual_chassis_pp1_uses_current_round_grant_and_live_before_exactly_once(source, monkeypatch) -> None:
    """UNIT public Engine boundary input after eager initialization, no answer injection.

    Keep actual target objects/topologies/flow, prune unrelated evolution only.
    This is a same-round interface counterexample, not autonomous full-cell parity
    or a new mandatory Translation->PP1 ordering edge.
    """
    composite = build_karr_chassis_v6(
        time_step_s=float(source.stepSizeSec), emit_step_s=float(source.stepSizeSec)
    )
    calc = composite["steps"]["request_calculator_protein_pathway"]
    process = calc._pp1_proc
    selected = {
        "request_calculator_protein_pathway", "karr_allocation_step",
        "protein_flat_projection_pre",
    }
    selected.update(
        key
        for key in set(composite["processes"]) | set(composite["steps"])
        if key == process.name or key.startswith(process.name + "_")
    )
    topology = {key: composite["topology"][key] for key in selected}
    flow = {
        key: [dep for dep in deps if dep[0] in selected]
        for key, deps in composite["flow"].items()
        if key in selected
    }
    state = _state(process, source)
    state["substrates"][_water(process)] = 1
    calls = []
    public_next_update = process.next_update

    def observe(timestep, states):
        calls.append(deepcopy(states))
        return public_next_update(timestep, states)

    monkeypatch.setattr(process, "next_update", observe)
    engine = Engine(
        processes={key: obj for key, obj in composite["processes"].items() if key in selected},
        steps={key: obj for key, obj in composite["steps"].items() if key in selected},
        topology=topology,
        flow=flow,
        initial_state=state,
        display_info=False,
        progress_bar=False,
    )
    idx = _indices(source, cleavage=False)[0]
    wid = _ids(source)[idx]
    assert engine.state.get_value()["substrates_allocated"][process.name][_water(process)] == 0
    # An input intervention at a public tick boundary, not an expected output.
    engine.apply_update({"protein": {"unprocessed_counts": {wid: 1}}}, engine.state)
    calls.clear()
    engine.update(float(source.stepSizeSec))
    after = engine.state.get_value()
    assert after["requests"][process.name][_water(process)] == 1
    assert after["substrates_allocated"][process.name][_water(process)] == 1
    assert len(calls) == 1, "each request/grant round must evolve PP1 exactly once"
    assert calls[0]["protein"]["unprocessed_counts"][wid] == 1, "read live-before precursor"
    assert calls[0]["substrates_allocated"][process.name][_water(process)] == 1, (
        "PP1 evolved on the stale zero grant before the current request/allocation round"
    )
    assert after["protein"]["unprocessed_counts"][wid] == 0
    assert after["protein"]["processed_counts"][wid] == 1
    assert after["substrates"][_water(process)] == 0
    assert after["substrates"][process.substrate_wids[process.substrate_idx_hydrogen]] == (
        state["substrates"][process.substrate_wids[process.substrate_idx_hydrogen]] + 1
    )
    assert after["substrates"][process.substrate_wids[process.substrate_idx_formate]] == (
        state["substrates"][process.substrate_wids[process.substrate_idx_formate]] + 1
    )
