from __future__ import annotations

import sys
from pathlib import Path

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

from l2_replay_common import build_state_template

from opencell.vivarium.karr_translation_v3 import KarrTranslationV3Process
from opencell.vivarium.protein_state import MIGRATED_WIDS


def _build_fixture_public_state(process: KarrTranslationV3Process) -> dict:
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
        "substrates": {wid: 1.0e8 for wid in process.substrate_wids},
        "substrates_allocated": {process.name: {"GTP": 1.0e8, "H2O": 1.0e8}},
    }


def test_public_tick0_enzyme_transitions_match_karr_fixture_signature() -> None:
    """Reconciled from obsolete private-helper/undeclared-enzymes test to public primary-source ports."""
    process = KarrTranslationV3Process({"rng_seed": 0})
    state = _build_fixture_public_state(process)
    update = process.next_update(1.0, state)

    assert "enzymes" not in update
    assert "boundEnzymes" not in update

    cpx_counts = update["complex"]["counts"]
    cpx_bound = update["complex"]["bound_counts"]
    prot_counts = update["protein"]["counts"]
    unproc = update.get("protein", {}).get("unprocessed_counts", {})
    migrated = update.get("protein", {}).get("compartment_counts", {}).get("nascent", {})
    n_term = sum(int(v) for v in unproc.values()) + sum(int(v["c"]) for v in migrated.values())

    # Fixture tick-0: 30S(25)+IF3(206)->30S_IF3(25); 12 initiate -> 30S_IF3(+13), IF3(-13),
    # bound70S(+12 - n_term), 30S(-25 + n_term), 50S(-12 + n_term); mature row-400 70S stays 0.
    assert n_term in (1, 2)
    assert cpx_bound["RIBOSOME_70S"] == float(12 - n_term)
    assert cpx_counts.get("RIBOSOME_70S", 0.0) == 0.0
    assert cpx_counts["RIBOSOME_30S"] == float(-25 + n_term)
    assert cpx_counts["RIBOSOME_30S_IF3"] == 13.0
    assert cpx_counts["RIBOSOME_50S"] == float(-12 + n_term)
    assert prot_counts["MG_196_MONOMER"] == -13.0


def test_next_update_ignores_forbidden_trace_hint() -> None:
    """Reconciled from Rule-8-illegal trace_hint preference test: trace_hint must be ignored."""
    process = KarrTranslationV3Process({"rng_seed": 0})
    state = build_state_template(process)
    state["protein"]["counts"]["MG_196_MONOMER"] = 10.0
    state["complex"]["bound_counts"]["MG_089_DIMER"] = 4.0
    state["trace_hint"] = {
        "enzymes_next": {"MG_196_MONOMER": 6.0},
        "boundEnzymes_next": {"MG_089_DIMER": 1.0},
        "substrates_next": {"GTP": -9999.0},
    }

    update = process.next_update(1.0, state)
    assert "enzymes" not in update
    assert "boundEnzymes" not in update
    assert update.get("protein", {}).get("counts", {}).get("MG_196_MONOMER", 0.0) == 0.0
    assert "substrates" not in update
