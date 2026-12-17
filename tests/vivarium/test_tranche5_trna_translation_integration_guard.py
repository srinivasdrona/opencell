"""Integration guard for tRNAAminoacylation x Translation combined chassis.

Primary-source authority:
- tRNAAminoacylation.m:302-313 (copyFromState/copyToState on rna.counts mature
  and aminoacylated rows)
- Translation.m:330-348 (copyFromState/copyToState on rna.counts mature mRNA,
  mature/free tRNA+tmRNA, and aminoacylated tRNA+tmRNA rows)
- Simulation/evolveState.m:48-55 (tRNAAminoacylation commits before Translation)

Reproduces the post-merge defect where KarrTranslationV3Process.ports_schema()
contained a duplicate "rna" dict key whose surviving branch declared 341
explicit `_default: 0.0` leaves on `rna.modified_counts`. When co-hosted with
KarrTRNAAminoacylationProcess in an Engine whose caller supplies legacy
`rna.counts` (without `rna.modified_counts`), Vivarium materialized 341 zero
entries in `rna.modified_counts`, flipping tRNAAminoacylation's mature-store
detection (`has_mature`) and causing it to charge zero tRNAs.
"""

from __future__ import annotations

import ast
import inspect
import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat
from vivarium.core.engine import Engine

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from opencell.vivarium.karr_composite import build_karr_chassis_v6
from opencell.vivarium.karr_translation_v3 import KarrTranslationV3Process
from opencell.vivarium.karr_trna_aminoacylation import KarrTRNAAminoacylationProcess


@pytest.fixture(scope="module")
def trna_fixture() -> Any:
    return loadmat(
        _ROOT / "data/karr_fixtures/per_process/tRNAAminoacylation_flat.mat",
        squeeze_me=True,
        struct_as_record=False,
    )["data"].fixture


def test_translation_ports_schema_has_no_duplicate_rna_key_and_uses_wildcard_modified_counts() -> None:
    """ports_schema() must have a single 'rna' key using wildcard modified_counts."""
    source = inspect.getsource(KarrTranslationV3Process.ports_schema)
    tree = ast.parse(source.lstrip())
    duplicate_keys: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Dict):
            seen: set[str] = set()
            for key in node.keys:
                if isinstance(key, ast.Constant) and isinstance(key.value, str):
                    if key.value in seen:
                        duplicate_keys.append(key.value)
                    seen.add(key.value)
    assert not duplicate_keys, (
        f"KarrTranslationV3Process.ports_schema() has duplicate dict keys: {duplicate_keys}"
    )

    proc = KarrTranslationV3Process({})
    rna_schema = proc.ports_schema()["rna"]
    assert set(rna_schema["modified_counts"]) == {"*"}, (
        "Translation rna.modified_counts must use '*' wildcard so it exposes existing "
        "mature RNAs without materializing 0.0 defaults that shadow legacy rna.counts callers"
    )
    assert set(proc.trna_and_tmrna_wids) <= set(rna_schema["aminoacylated_counts"])
    assert proc.tmrna_wid in rna_schema["bound_counts"]


def test_combined_pair_trna_charges_and_translation_observes_charged_trnas(
    trna_fixture: Any,
) -> None:
    """Co-hosted tRNA + Translation must charge free tRNAs and expose them to Translation."""
    chassis = build_karr_chassis_v6()
    target_names = {"karr_trna_aminoacylation", "karr_translation"}
    processes = {k: v for k, v in chassis["processes"].items() if k in target_names}
    steps = {k: v for k, v in chassis["steps"].items() if k in target_names}
    names = set(processes) | set(steps)
    topology = {k: v for k, v in chassis["topology"].items() if k in names}
    flow = {
        k: [p for p in deps if p[0] in names]
        for k, deps in chassis["flow"].items()
        if k in names
    }
    trna: KarrTRNAAminoacylationProcess = (processes | steps)["karr_trna_aminoacylation"]
    translation: KarrTranslationV3Process = (processes | steps)["karr_translation"]

    def _counts(wids: list[str], values: Any) -> dict[str, float]:
        return dict(zip(wids, map(float, np.asarray(values).ravel()), strict=True))

    enzymes = _counts(trna.enzyme_wids, trna_fixture.enzymes)
    substrates = _counts(trna.substrate_wids, trna_fixture.substrates)
    initial: dict[str, Any] = {
        "substrates": substrates,
        "substrates_allocated": {trna.name: dict(substrates)},
        "rna": {
            "counts": _counts(trna.free_rna_wids, trna_fixture.freeRNAs),
            "aminoacylated_counts": _counts(
                trna.aminoacylated_rna_wids, trna_fixture.aminoacylatedRNAs
            ),
        },
        "protein": {"counts": {w: enzymes[w] for w in trna.monomer_enzyme_wids}},
        "complex": {"counts": {w: enzymes[w] for w in trna.complex_enzyme_wids}},
        "enzymes": dict(enzymes),
    }

    observed: dict[str, Any] = {}
    orig_trna = trna.next_update

    def _observe_trna(timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        upd = orig_trna(timestep, states)
        observed["trna_before"] = deepcopy(states["rna"])
        observed["trna_update"] = deepcopy(upd)
        return upd

    def _observe_translation(timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        observed["translation_aa"] = deepcopy(
            states.get("rna", {}).get("aminoacylated_counts", {})
        )
        return {}

    trna.next_update = _observe_trna
    translation.next_update = _observe_translation

    engine = Engine(
        processes=processes,
        steps=steps,
        topology=topology,
        flow=flow,
        initial_state=initial,
        display_info=False,
    )
    try:
        # Must NOT have materialized 341 zero-valued defaults in rna.modified_counts.
        assert engine.state.get_value()["rna"].get("modified_counts", {}) == {}
        engine.update(float(trna.parameters["time_step"]))
    finally:
        engine.end()

    aa_deltas = observed["trna_update"].get("rna", {}).get("aminoacylated_counts", {})
    total_charged = sum(float(v) for v in aa_deltas.values())
    assert total_charged > 0.0, (
        "tRNAAminoacylation must charge free tRNAs when co-hosted with Translation"
    )
    expected_aa = {
        wid: float(observed["trna_before"]["aminoacylated_counts"][wid])
        + float(aa_deltas.get(wid, 0.0))
        for wid in trna.aminoacylated_rna_wids
    }
    assert observed["translation_aa"] == expected_aa, (
        "Translation must observe the exact tRNA counts charged by tRNAAminoacylation"
    )


def test_v6_full_chassis_trna_charges_and_translation_consumes_in_same_tick() -> None:
    """In full v6 mature-RNA chassis, tRNA charges before Translation consumes them."""
    chassis = build_karr_chassis_v6(time_step_s=1.0)
    trna: KarrTRNAAminoacylationProcess = chassis.processes["karr_trna_aminoacylation"]
    translation: KarrTranslationV3Process = chassis.processes["karr_translation"]

    events: list[tuple[str, dict[str, Any]]] = []
    orig_trna_evolve = trna._evolve_state
    orig_tl_evolve = translation._evolve_state

    def _wrap_trna(timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        before_aa = deepcopy(states["rna"]["aminoacylated_counts"])
        upd = orig_trna_evolve(timestep, states)
        events.append(("trna", {"before_aa": before_aa, "update": deepcopy(upd)}))
        return upd

    def _wrap_tl(timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        seen_aa = deepcopy(states["rna"]["aminoacylated_counts"])
        upd = orig_tl_evolve(timestep, states)
        events.append(("translation", {"seen_aa": seen_aa, "update": deepcopy(upd)}))
        return upd

    trna._evolve_state = _wrap_trna
    translation._evolve_state = _wrap_tl

    engine = Engine(
        processes=chassis.processes,
        steps=chassis.steps,
        topology=chassis.topology,
        flow=chassis.flow,
        initial_state=deepcopy(chassis.initial_state),
        display_info=False,
    )
    try:
        engine.update(1.0)
    finally:
        engine.end()

    assert [name for name, _ in events] == ["trna", "translation"], (
        f"Expected tRNAAminoacylation strictly before Translation, got {[n for n, _ in events]}"
    )
    trna_info = events[0][1]
    tl_info = events[1][1]

    charged_deltas = trna_info["update"].get("rna", {}).get("aminoacylated_counts", {})
    assert sum(float(v) for v in charged_deltas.values()) > 0.0, (
        "tRNAAminoacylation must charge mature free tRNAs in full v6 chassis"
    )
    for wid, delta in charged_deltas.items():
        if float(delta) > 0.0:
            expected = float(trna_info["before_aa"][wid]) + float(delta)
            assert float(tl_info["seen_aa"][wid]) == pytest.approx(expected), (
                f"Translation did not see tRNAAminoacylation's committed charging for {wid}: "
                f"expected {expected}, saw {tl_info['seen_aa'][wid]}"
            )

    tl_aa_deltas = tl_info["update"].get("rna", {}).get("aminoacylated_counts", {})
    tl_mod_deltas = tl_info["update"].get("rna", {}).get("modified_counts", {})
    consumed = sum(-float(v) for v in tl_aa_deltas.values() if float(v) < 0.0)
    assert consumed > 0.0, "Translation must consume charged tRNAs in full v6 chassis"
    for wid in translation.trna_wids:
        assert float(tl_aa_deltas.get(wid, 0.0)) + float(tl_mod_deltas.get(wid, 0.0)) == 0.0, (
            f"Translation must conserve free + charged tRNA for {wid}"
        )
