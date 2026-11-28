from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.io import loadmat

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

from vivarium.core import process as vivarium_process_module

if not hasattr(vivarium_process_module, "Step"):
    class Step(vivarium_process_module.Process):
        pass

    vivarium_process_module.Step = Step

from opencell.vivarium.karr_request_calculators import RequestCalculatorTRNA
from opencell.vivarium.karr_trna_aminoacylation import KarrTRNAAminoacylationProcess


def test_request_calculator_trna_atp_request_scales_with_availability() -> None:
    """Retained selector: UNIT availability does not replace source current demand."""
    trna_proc = KarrTRNAAminoacylationProcess({"time_step": 1.0})
    calc = RequestCalculatorTRNA({"trna_proc": trna_proc})
    fixture = loadmat(
        _REPO_ROOT / "data/karr_fixtures/per_process/tRNAAminoacylation_flat.mat",
        squeeze_me=True, struct_as_record=False,
    )["data"].fixture

    substrate_state = {wid: 0.0 for wid in trna_proc.substrate_wids}
    substrate_state["ATP"] = 0.2
    non_atp_consumed = next((wid for wid in calc._consumed_substrate_wids if wid != "ATP"), None)
    if non_atp_consumed is not None:
        substrate_state[non_atp_consumed] = 7.0

    free = np.asarray(fixture.freeRNAs)
    charged = np.asarray(fixture.aminoacylatedRNAs)
    enzymes = dict(zip(trna_proc.enzyme_wids, map(float, fixture.enzymes), strict=True))
    expected = np.maximum(0, -fixture.reactionStoichiometryMatrix) @ np.minimum(
        fixture.reactionModificationMatrix @ (free + charged + 1),
        fixture.reactionCatalysisMatrix
        @ np.asarray(fixture.enzymes)[:trna_proc.n_species_enzymes]
        * float(fixture.stepSizeSec),
    )
    expected_requests = dict(zip(trna_proc.substrate_wids, map(float, expected), strict=True))

    update = calc.next_update(
        1.0,
        {
            "substrates": substrate_state,
            "rna": {
                "modified_counts": dict(zip(trna_proc.free_rna_wids, map(float, free), strict=True)),
                "aminoacylated_counts": dict(zip(
                    trna_proc.aminoacylated_rna_wids, map(float, charged), strict=True
                )),
            },
            "protein": {"counts": {w: enzymes[w] for w in trna_proc.monomer_enzyme_wids}},
            "complex": {"counts": {w: enzymes[w] for w in trna_proc.complex_enzyme_wids}},
        },
    )
    requests = update["requests"][trna_proc.name]

    assert requests["ATP"] == pytest.approx(expected_requests["ATP"], rel=0.0, abs=1e-12)
    if non_atp_consumed is not None:
        assert requests[non_atp_consumed] == pytest.approx(
            expected_requests[non_atp_consumed], rel=0.0, abs=1e-12
        )
    np.testing.assert_array_equal([requests[w] for w in trna_proc.substrate_wids], expected)
