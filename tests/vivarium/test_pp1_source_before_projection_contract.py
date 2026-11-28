"""PP1 BEFORE ownership/projection contracts; no oracle-after inputs or gate.

ProteinProcessingI.m:153-165 maps nascent/processed-I to cytosol.
Process.m:635-645 maps monomer/complex enzymes to their fixture homes.
Canonical trace BEFORE vectors are inputs only; UNIT projection perturbations
and malformed inputs are labeled below. Shared adapters remain unchanged.
"""

from __future__ import annotations

import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pytest
from scipy.io import loadmat

_ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(_ROOT), str(Path(__file__).resolve().parent)]
if "opencell" in sys.modules:
    loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _ROOT not in loaded.parents:
        for name in list(sys.modules):
            if name == "opencell" or name.startswith("opencell."):
                del sys.modules[name]

import _l2_2_design_a_runner_helpers as adapters
from l2_replay_common import (
    cell_vector,
    forbid_sut_oracle_file_io,
    project_observable_from_state,
    resolve_trace_path,
)
from test_cohort2_pp1_source_contract import _source_demand
from test_karr_protein_processing_i_l2_replay import (
    _OBSERVABLE_TO_WIDS_ATTR,
    _OBSERVABLES,
    _build_source_before_state,
)

import opencell
from opencell.vivarium.karr_protein_processing_i import KarrProteinProcessingIProcess
from opencell.vivarium.protein_state import MIGRATED_WIDS

assert _ROOT in Path(opencell.__file__).resolve().parents


@pytest.fixture(scope="module")
def canonical_before() -> tuple[Any, dict[str, np.ndarray]]:
    source = loadmat(
        _ROOT / "data" / "karr_fixtures" / "per_process" / "ProteinProcessingI_flat.mat",
        squeeze_me=True,
        struct_as_record=False,
    )["data"].fixture
    with h5py.File(resolve_trace_path("ProteinProcessingI"), "r") as trace:
        before = {observable: cell_vector(trace, "states_before", observable, 1)
                  for observable in _OBSERVABLES}
    return source, before


def _wid_map(process: KarrProteinProcessingIProcess) -> dict[str, list[str]]:
    return {observable: list(getattr(process, attr))
            for observable, attr in _OBSERVABLE_TO_WIDS_ATTR.items()}


def _owner_vector(process: KarrProteinProcessingIProcess, state: dict, form: str) -> np.ndarray:
    queue = "unprocessed_counts" if form == "nascent" else "processed_counts"
    return np.asarray([
        state["protein"]["compartment_counts"][form][wid]["c"]
        if wid in MIGRATED_WIDS else state["protein"][queue][wid]
        for wid in process.unprocessed_monomer_wids
    ])


def _adapter_before(process, before) -> dict:
    return {
        "substrate_wids": list(process.substrate_wids),
        "enzyme_wids": list(process.enzyme_wids),
        "monomer_wids": list(process.unprocessed_monomer_wids),
        "oracle_before_substrates": before["substrates"].copy(),
        "oracle_before_enzymes": before["enzymes"].copy(),
        "oracle_before_monomers": before["unprocessedMonomers"].copy(),
    }


def test_exact_full_before_roundtrip_live_enzyme_homes_and_grants(canonical_before) -> None:
    source, before = canonical_before
    process = KarrProteinProcessingIProcess({})
    rng_before = deepcopy(process._rng.bit_generator.state)
    state = _build_source_before_state(process, before, _wid_map(process))
    assert process._rng.bit_generator.state == rng_before, "BEFORE construction consumed RNG"
    assert np.array_equal(_owner_vector(process, state, "nascent"), before["unprocessedMonomers"])
    assert np.array_equal(_owner_vector(process, state, "processed_i"), before["processedMonomers"])
    assert not (set(state["protein"]["unprocessed_counts"]) & set(MIGRATED_WIDS))
    assert not (set(state["protein"]["processed_counts"]) & set(MIGRATED_WIDS))
    for local, compartment in zip(
        np.asarray(source.enzymeMonomerLocalIndexs).reshape(-1),
        np.asarray(source.enzymeMonomerCompartmentIndexs).reshape(-1),
        strict=True,
    ):
        index = int(local) - 1
        wid = process.enzyme_wids[index]
        home = ("c", "d", "e", "m", "tc", "tm")[int(compartment) - 1]
        assert state["protein"]["compartment_counts"]["mature"][wid][home] == before["enzymes"][index]
    for local in np.asarray(source.enzymeComplexLocalIndexs).reshape(-1):
        index = int(local) - 1
        assert state["complex"]["counts"][process.enzyme_wids[index]] == before["enzymes"][index]
    assert np.array_equal(
        [state["substrates_allocated"][process.name][wid] for wid in process.substrate_wids],
        before["substrates"],
    )
    expected = dict.fromkeys(process.substrate_wids, 0.0)
    water = process.substrate_wids[int(source.substrateIndexs_water) - 1]
    expected[water] = _source_demand(source, before["unprocessedMonomers"], before["enzymes"])
    assert process.calculate_request(state) == state["requests"][process.name] == expected


def test_migrated_legacy_alias_poison_cannot_change_public_before_demand(canonical_before) -> None:
    """UNIT poison at an actual nonzero source nascent row, never an output hint."""
    _, before = canonical_before
    process = KarrProteinProcessingIProcess({})
    state = _build_source_before_state(process, before, _wid_map(process))
    wid = next(wid for i, wid in enumerate(process.unprocessed_monomer_wids)
               if wid in MIGRATED_WIDS and before["unprocessedMonomers"][i] > 0)
    expected = process.calculate_request(state)
    state["protein"]["unprocessed_counts"][wid] = 0
    state["protein"]["processed_counts"][wid] = 1
    state["protein"]["counts"][wid] = 1
    assert np.array_equal(_owner_vector(process, state, "nascent"), before["unprocessedMonomers"])
    assert process.calculate_request(state) == expected


def test_all_canonical_before_frames_roundtrip_without_advancing_private_rng() -> None:
    process = KarrProteinProcessingIProcess({})
    rng_before = deepcopy(process._rng.bit_generator.state)
    wids = _wid_map(process)
    active_frames = 0
    with h5py.File(resolve_trace_path("ProteinProcessingI"), "r") as trace:
        n_ticks = int(np.asarray(trace["metadata/n_ticks"][()]).reshape(-1)[0])
        for tick in range(n_ticks):
            before = {observable: cell_vector(trace, "states_before", observable, tick)
                      for observable in _OBSERVABLES}
            state = _build_source_before_state(process, before, wids)
            for observable, form in (("unprocessedMonomers", "nascent"),
                                     ("processedMonomers", "processed_i")):
                assert np.array_equal(_owner_vector(process, state, form), before[observable])
            active_frames += int(before["unprocessedMonomers"].sum() > 0)
    assert active_frames > 0, "do not classify historical no-op inputs as positive evidence"
    assert process._rng.bit_generator.state == rng_before, "input construction advanced persistent RNG"


@pytest.mark.parametrize("observable,form", [
    ("unprocessedMonomers", "nascent"), ("processedMonomers", "processed_i"),
])
def test_shared_before_projection_reads_full_source_form_not_legacy_alias(
    canonical_before, observable, form
) -> None:
    """UNIT source-form input perturbation exposes the unchanged shared projection."""
    _, before = canonical_before
    process = KarrProteinProcessingIProcess({})
    state = _build_source_before_state(process, before, _wid_map(process))
    index = next(i for i, wid in enumerate(process.unprocessed_monomer_wids)
                 if wid in MIGRATED_WIDS and before["unprocessedMonomers"][i] > 0)
    wid = process.unprocessed_monomer_wids[index]
    expected = before[observable].copy()
    expected[index] = 1
    state["protein"]["compartment_counts"][form][wid]["c"] = 1
    queue = "unprocessed_counts" if form == "nascent" else "processed_counts"
    state["protein"][queue][wid] = 0
    projected = project_observable_from_state(
        process=process, state=state, observable=observable,
        wids=list(process.unprocessed_monomer_wids), bound_enzymes_before=None,
    )
    assert projected.shape == expected.shape
    assert np.array_equal(projected, expected), f"{wid}: source cytosol input lost by shared projection"


def test_design_a_public_tick_receives_active_source_before_and_home_enzymes(
    canonical_before, monkeypatch
) -> None:
    source, before = canonical_before
    factory = adapters._protein_processing_i_process
    captured = []

    def observe_factory(seed):
        process = factory(seed)
        public_update = process.next_update

        def observe_update(timestep, states):
            captured.append((process, deepcopy(states)))
            return public_update(timestep, states)

        monkeypatch.setattr(process, "next_update", observe_update)
        return process

    monkeypatch.setattr(adapters, "_protein_processing_i_process", observe_factory)
    sample = factory(int(source.seed))
    inputs = _adapter_before(sample, before)
    with forbid_sut_oracle_file_io():
        adapters.run_oc_tick("ProteinProcessingI", seed=int(source.seed), tick=0, state=inputs)
    assert len(captured) == 1
    process, state = captured[0]
    assert np.array_equal(_owner_vector(process, state, "nascent"), before["unprocessedMonomers"]), (
        "Design-A passed a no-op/mature/processed-I alias instead of active source nascent"
    )
    for index, wid in enumerate(process.enzyme_wids):
        home = (state["complex"]["counts"] if wid in process.complex_enzyme_wids
                else state["protein"]["compartment_counts"]["mature"][wid])
        count = home[wid] if wid in process.complex_enzyme_wids else home[process.enzyme_compartment_by_wid[wid]]
        assert count == before["enzymes"][index]


def test_design_a_no_hint_positive_requires_real_processing_and_local_monomer_shape(
    canonical_before,
) -> None:
    source, before = canonical_before
    process = KarrProteinProcessingIProcess({})
    inputs = _adapter_before(process, before)
    nascent = before["unprocessedMonomers"]
    assert nascent.sum() > 0, "positive source input, not a historical no-op"
    mask = np.asarray(source.nascentMonomerNTerminalMethionineCleavages).reshape(-1).astype(bool)
    enzymes = before["enzymes"]
    assert enzymes[int(source.enzymeIndexs_deformylase) - 1] * float(source.deformylaseSpecificRate) >= nascent.sum()
    assert enzymes[int(source.enzymeIndexs_methionineAminoPeptidase) - 1] * float(source.methionineAminoPeptidaseSpecificRate) >= nascent[mask].sum()
    water_index = int(source.substrateIndexs_water) - 1
    water_demand = nascent.sum() + nascent[mask].sum()
    assert before["substrates"][water_index] >= water_demand
    with forbid_sut_oracle_file_io():
        actual = adapters.run_oc_tick("ProteinProcessingI", seed=int(source.seed), tick=0, state=inputs)
    assert actual["substrates"][water_index] == before["substrates"][water_index] - water_demand, (
        "after-hint independence alone is not evidence of processing"
    )
    assert actual["monomers"].shape == nascent.shape, "source local vector, not six-compartment cube"
    assert np.array_equal(actual["monomers"], np.zeros_like(nascent))


@pytest.mark.parametrize("channel", ["substrates", "enzymes", "monomers"])
@pytest.mark.parametrize("fault", ["short-vector", "wid-order"])
def test_design_a_before_rejects_wrong_full_shape_or_fixture_identity(
    canonical_before, channel, fault
) -> None:
    """UNIT malformed canonical BEFORE inputs must not be silently truncated/remapped."""
    source, before = canonical_before
    process = KarrProteinProcessingIProcess({})
    inputs = _adapter_before(process, before)
    if fault == "short-vector":
        inputs[f"oracle_before_{channel}"] = inputs[f"oracle_before_{channel}"][:-1]
    else:
        wid_key = {"substrates": "substrate_wids", "enzymes": "enzyme_wids",
                   "monomers": "monomer_wids"}[channel]
        inputs[wid_key] = list(reversed(inputs[wid_key]))
    with pytest.raises(ValueError, match=r"(?i)wid|shape|length|fixture"):
        adapters.run_oc_tick("ProteinProcessingI", seed=int(source.seed), tick=0, state=inputs)
