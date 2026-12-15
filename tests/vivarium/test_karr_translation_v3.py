from __future__ import annotations

import sys
from dataclasses import replace
from pathlib import Path
from typing import Any

# Ensure pytest imports from this worktree even if another editable install exists.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

import numpy as np
import pytest
from vivarium.core.engine import Engine

from opencell.m3 import translation as tl
from opencell.m3 import translation_v2 as tl_v2
from opencell.vivarium.karr_translation_v3 import KarrTranslationV3Process
from opencell.vivarium.protein_state import MIGRATED_WIDS


def _collect_updaters(node):
    if isinstance(node, dict):
        updater = node.get("_updater")
        if updater is not None:
            yield updater
        for value in node.values():
            yield from _collect_updaters(value)


def _make_primary_source_state(
    process: KarrTranslationV3Process,
    *,
    substrate_level: float = 1.0e9,
) -> dict[str, Any]:
    seed = process.fixture_initial_state()
    return {
        "protein": {
            "counts": dict(seed["protein_counts"]),
            "bound_counts": dict(seed["protein_bound_counts"]),
            "unprocessed_counts": {p: 0.0 for p in process.protein_ids if p not in MIGRATED_WIDS},
            "compartment_counts": {"nascent": {p: {"c": 0.0} for p in MIGRATED_WIDS}},
        },
        "complex": {
            "counts": dict(seed["complex_counts"]),
            "bound_counts": dict(seed["complex_bound_counts"]),
        },
        "rna": {
            "modified_counts": dict(seed["rna_modified_counts"]),
            "aminoacylated_counts": dict(seed["rna_aminoacylated_counts"]),
            "bound_counts": dict(seed["rna_bound_counts"]),
        },
        "ribosome": {k: v.copy() for k, v in seed["ribosome"].items()},
        "polypeptide": {k: v.copy() for k, v in seed["polypeptide"].items()},
        "substrates": {wid: float(substrate_level) for wid in process.substrate_wids},
        "substrates_allocated": {
            process.name: {"GTP": float(substrate_level), "H2O": float(substrate_level)}
        },
    }


def _run_ordered_m3(order: tuple[str, str]) -> np.ndarray:
    kinetics = tl.load_default()
    base_inputs = tl_v2.load_default()
    shifted_mrna = base_inputs.mrna_counts.copy()
    shifted_mrna[0] *= 1.5
    shifted_inputs = replace(base_inputs, mrna_counts=shifted_mrna)

    all_processes = {
        "proc_a": KarrTranslationV3Process(
            {"kinetics_model": kinetics, "mechanism_inputs": base_inputs}
        ),
        "proc_b": KarrTranslationV3Process(
            {"kinetics_model": kinetics, "mechanism_inputs": shifted_inputs}
        ),
    }

    processes = {name: all_processes[name] for name in order}
    topology = {
        name: {
            "protein": ("protein",),
            "substrates": ("substrates",),
            "complex": ("complex",),
        }
        for name in order
    }

    engine = Engine(
        processes=processes,
        topology=topology,
        emit_step=1.0,
        display_info=False,
    )
    engine.update(1.0)
    ts = engine.emitter.get_timeseries()
    deltas = []
    unproc = ts.get("protein", {}).get("unprocessed_counts", {})
    nascent = ts.get("protein", {}).get("compartment_counts", {}).get("nascent", {})
    for pid in kinetics.protein_wcm_ids:
        if pid in unproc and len(unproc[pid]) > 0:
            deltas.append(float(unproc[pid][-1]))
        elif pid in nascent and "c" in nascent[pid] and len(nascent[pid]["c"]) > 0:
            deltas.append(float(nascent[pid]["c"][-1]))
        else:
            deltas.append(0.0)
    return np.array(deltas)


def test_primary_source_fixture_terminations_emit_integral_nascent_deltas() -> None:
    """Reconciled from obsolete V2 AA-surrogate parity test: V3 runs primary-source Translation.m."""
    v3 = KarrTranslationV3Process({"rng_seed": 0})
    state = _make_primary_source_state(v3)
    update_v3 = v3.next_update(1.0, state)

    prot = update_v3.get("protein", {})
    unproc = prot.get("unprocessed_counts", {})
    nascent = prot.get("compartment_counts", {}).get("nascent", {})
    total_produced = sum(float(v) for v in unproc.values()) + sum(
        float(v.get("c", 0.0)) for v in nascent.values()
    )
    assert total_produced >= 1.0
    for val in unproc.values():
        assert float(val) == np.rint(float(val)) and float(val) > 0.0
    for rec in nascent.values():
        assert float(rec["c"]) == np.rint(float(rec["c"])) and float(rec["c"]) > 0.0

    # Mature-only row-400 RIBOSOME_70S without bound slots must not synthesize proteins.
    mature_only_state = {
        "protein": {"counts": {}},
        "complex": {"counts": {"RIBOSOME_70S": 56.0}, "bound_counts": {"RIBOSOME_70S": 0.0}},
        "substrates": {wid: 1.0e9 for wid in v3.substrate_wids},
    }
    mature_update = v3.next_update(1.0, mature_only_state)
    assert "protein" not in mature_update


def test_schema_count_stores_accumulate_and_lifecycle_slots_use_set() -> None:
    """Count/substrate stores accumulate; public ribosome/polypeptide slot arrays use set."""
    process = KarrTranslationV3Process({})
    schema = process.ports_schema()

    for leaf in schema["protein"]["unprocessed_counts"].values():
        assert leaf["_updater"] == "accumulate"
    for port in ("protein", "complex", "rna", "substrates"):
        assert set(_collect_updaters(schema[port])) == {"accumulate"}
    for port in ("ribosome", "polypeptide"):
        assert set(_collect_updaters(schema[port])) == {"set"}

    assert len(process.aa_ids) == 20
    assert process.substrate_wids == (
        "ALA",
        "ARG",
        "ASN",
        "ASP",
        "CYS",
        "GLN",
        "GLU",
        "GLY",
        "HIS",
        "ILE",
        "LEU",
        "LYS",
        "MET",
        "PHE",
        "PRO",
        "SER",
        "THR",
        "TRP",
        "TYR",
        "VAL",
        "FMET",
        "GTP",
        "GDP",
        "PI",
        "H2O",
        "H",
    )
    assert process.allocation_substrate_wids == ("GTP", "H2O")
    assert len(schema["substrates"]) == 26
    assert tuple(schema["substrates"]) == process.substrate_wids


def test_order_insensitivity() -> None:
    ab = _run_ordered_m3(("proc_a", "proc_b"))
    ba = _run_ordered_m3(("proc_b", "proc_a"))
    np.testing.assert_allclose(ab, ba, rtol=0.0, atol=1e-9)


def test_substrate_deltas_emit_faithful_energy_cycle() -> None:
    """Reconciled to primary-source Translation.m:904-911 (charged tRNAs + GTP/H2O/GDP/PI/H)."""
    v3 = KarrTranslationV3Process({"rng_seed": 0})
    state = _make_primary_source_state(v3, substrate_level=1.0e9)
    update_v3 = v3.next_update(1.0, state)

    substrate_update = update_v3["substrates"]
    rna_update = update_v3["rna"]
    trna_consumed = sum(
        int(-rna_update["aminoacylated_counts"].get(w, 0.0)) for w in v3.trna_wids
    )
    trna_recovered = sum(
        int(rna_update["modified_counts"].get(w, 0.0)) for w in v3.trna_wids
    )
    assert trna_consumed > 0
    assert trna_recovered == trna_consumed

    for aa in (*v3.aa_ids, "FMET"):
        assert aa not in substrate_update

    energy_used = -float(substrate_update["GTP"])
    assert energy_used > 0.0
    assert substrate_update["GDP"] == pytest.approx(energy_used)
    assert substrate_update["PI"] == pytest.approx(energy_used)
    assert -float(substrate_update["H2O"]) >= energy_used
    assert substrate_update["H"] == pytest.approx(energy_used + float(trna_consumed))
