from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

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

_HELPER_DIR = Path(__file__).resolve().parent
if str(_HELPER_DIR) not in sys.path:
    sys.path.insert(0, str(_HELPER_DIR))

from l2_replay_common import (
    apply_count_update,
    build_state_template,
    cell_vector,
    collect_count_delta_dicts,
    infer_wids_for_observable,
    overlay_observable_into_state,
    project_observable_from_state,
    refresh_allocator_views,
    resolve_trace_path,
)
from l2_replay_common import (
    assert_delta_integral as _assert_delta_integral_shared,
)
from l2_replay_common import (
    assert_identity_or_tolerance as _assert_identity_or_tolerance_shared,
)
from l2_replay_common import (
    audit_trace_mutated_ticks as _audit_trace_mutated_ticks_shared,
)

from opencell.vivarium.karr_protein_processing_i import KarrProteinProcessingIProcess
from opencell.vivarium.protein_state import MIGRATED_WIDS

_TRACE_PROCESS_NAME = "ProteinProcessingI"
_OBSERVABLES = ('substrates', 'enzymes', 'boundEnzymes', 'processedMonomers', 'unprocessedMonomers')

# Observables Karr records but `next_update` does not write into. Their
# `oc_after` MUST be rebuilt from `states_before` (Rule 7 pass-through
# provenance).
_PASS_THROUGH = frozenset({'boundEnzymes', 'enzymes'})

# Rule 4b manifest (declared for mechanical lint coverage).
_SCRATCH_RESET = {}

# Optional explicit observable->WID attribute mapping. Any missing or unknown
# attr falls back to heuristic inference from process attrs / state schema.
_OBSERVABLE_TO_WIDS_ATTR = {'substrates': 'substrate_wids', 'enzymes': 'enzyme_wids', 'boundEnzymes': 'enzyme_wids', 'processedMonomers': 'processed_monomer_wids', 'unprocessedMonomers': 'unprocessed_monomer_wids'}


def _assert_delta_integral(label: str, deltas: dict[str, float]) -> None:
    _assert_delta_integral_shared(label, deltas)


def _apply_update(
    state: dict[str, object],
    update: dict[str, object],
    process: KarrProteinProcessingIProcess,
) -> None:
    del process  # state is rebuilt per tick; only delta application is needed here.
    for label, deltas in collect_count_delta_dicts(update):
        _assert_delta_integral(label, deltas)
    apply_count_update(state, update)


def _audit_trace_mutated_ticks(
    trace: h5py.File,
    observables: tuple[str, ...],
    n_ticks: int,
) -> dict[str, int]:
    return _audit_trace_mutated_ticks_shared(trace, observables, n_ticks)


def _assert_identity_or_tolerance(
    *,
    tick: int,
    observable: str,
    oc_after: np.ndarray,
    karr_after: np.ndarray,
) -> None:
    _assert_identity_or_tolerance_shared(
        tick=tick,
        observable=observable,
        oc_after=oc_after,
        karr_after=karr_after,
    )


def _build_source_before_state(
    process: KarrProteinProcessingIProcess,
    before_vectors: dict[str, np.ndarray],
    wids_by_observable: dict[str, list[str]],
) -> dict[str, object]:
    """PP1.m:153-165/Process.m:635-645: exact local BEFORE form/compartment owners."""
    state = build_state_template(process)
    for observable in _OBSERVABLES:
        wids = wids_by_observable[observable]
        expected = list(getattr(process, _OBSERVABLE_TO_WIDS_ATTR[observable]))
        vector = np.asarray(before_vectors[observable], dtype=np.float64)
        if wids != expected or vector.shape != (len(expected),):
            raise ValueError(f"PP1 BEFORE {observable} fixture WID-order/length mismatch")
        if not np.array_equal(np.rint(vector), vector):
            raise ValueError(f"PP1 BEFORE {observable} non-integral counts")
        if observable in {"unprocessedMonomers", "processedMonomers"}:
            form = "nascent" if observable == "unprocessedMonomers" else "processed_i"
            queue = "unprocessed_counts" if observable == "unprocessedMonomers" else "processed_counts"
            for wid, count in zip(wids, vector, strict=True):
                if wid in MIGRATED_WIDS:
                    state["protein"]["compartment_counts"][form][wid]["c"] = float(count)
                else:
                    state["protein"][queue][wid] = float(count)
        else:
            overlay_observable_into_state(
                process=process, state=state, observable=observable, vector=vector, wids=wids
            )
            if observable == "enzymes":
                mature = state["protein"]["compartment_counts"].setdefault("mature", {})
                for wid, count in zip(wids, vector, strict=True):
                    if wid in process.protein_enzyme_wids:
                        mature[wid] = {process.enzyme_compartment_by_wid[wid]: float(count)}
                        state["protein"]["counts"][wid] = float(count)
    refresh_allocator_views(process, state)
    state["requests"][process.name] = process.calculate_request(state)
    return state


@pytest.mark.parametrize("rng_seed", [0], ids=["rng_seed_0"])
def test_karr_protein_processing_i_l2_replay_identity_per_tick(rng_seed: int) -> None:
    trace_path = resolve_trace_path(_TRACE_PROCESS_NAME)
    with h5py.File(trace_path, "r") as trace:
        n_ticks = int(np.asarray(trace["metadata/n_ticks"][()]).reshape(-1)[0])
        assert n_ticks == 100

        if "metadata" in trace and "rng_seed" in trace["metadata"]:
            recorded_seed = int(np.asarray(trace["metadata/rng_seed"][()]).reshape(-1)[0])
            assert int(rng_seed) == recorded_seed

        mutated_obs = tuple(o for o in _OBSERVABLES if o not in _PASS_THROUGH)
        mutated_tick_counts = _audit_trace_mutated_ticks(trace, mutated_obs, n_ticks)
        if sum(mutated_tick_counts.values()) == 0:
            pytest.skip(
                "L2.1 N/A: no-op trace. Every mutated observable "
                f"({list(mutated_obs)}) is identical between states_before and "
                f"states_after across all {n_ticks} ticks. Per-observable "
                f"nonzero-delta counts: {mutated_tick_counts}."
            )

        process = KarrProteinProcessingIProcess({"rng_seed": int(rng_seed)})
        state_template = build_state_template(process)

        wids_by_observable: dict[str, list[str]] = {}
        for observable in _OBSERVABLES:
            karr_before = cell_vector(trace, "states_before", observable, 0)
            explicit_attr = _OBSERVABLE_TO_WIDS_ATTR.get(observable)
            wids_by_observable[observable] = infer_wids_for_observable(
                process,
                state_template,
                observable,
                karr_len=int(karr_before.shape[0]),
                explicit_attr=explicit_attr,
            )

        for tick in range(n_ticks):
            before_vectors = {
                observable: cell_vector(trace, "states_before", observable, tick)
                for observable in _OBSERVABLES
            }

            state = _build_source_before_state(process, before_vectors, wids_by_observable)

            update = process.next_update(1.0, state)
            _apply_update(state, update, process)

            for observable in _OBSERVABLES:
                karr_after = cell_vector(trace, "states_after", observable, tick)
                expected_len = len(wids_by_observable[observable])
                if karr_after.shape[0] != expected_len:
                    mapped_attr = _OBSERVABLE_TO_WIDS_ATTR.get(observable, "<heuristic>")
                    pytest.fail(
                        "L2a wid-length drift: "
                        f"tick={tick}, observable={observable}, "
                        f"karr_len={karr_after.shape[0]}, "
                        f"mapped_len={expected_len}, mapped_attr={mapped_attr}"
                    )

                if observable in _PASS_THROUGH:
                    # Rule 7: Karr records this observable but OC's next_update
                    # does not write into it. oc_after == karr_before by
                    # construction; if Karr mutates the observable within the
                    # tick the assertion will surface the discrepancy.
                    oc_after = before_vectors[observable].astype(np.float64).reshape(-1)
                else:
                    oc_after = project_observable_from_state(
                        process=process,
                        state=state,
                        observable=observable,
                        wids=wids_by_observable[observable],
                        bound_enzymes_before=before_vectors.get("boundEnzymes"),
                    )
                _assert_identity_or_tolerance(
                    tick=tick,
                    observable=observable,
                    oc_after=oc_after,
                    karr_after=karr_after,
                )
