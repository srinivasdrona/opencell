"""Tranche-5 ProteinFolding source-derived RED regression contract.

Independent TEST AUTHOR freeze derived strictly from primary MATLAB sources
and canonical fixtures (never from derived summaries or L2 oracle outcomes):

- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/ProteinFolding.m``
  (``initializeConstants`` L262-355, ``initializeSpeciesNetwork`` L357-376,
  ``copyFromState``/``copyToState`` L378-449, ``calcResourceRequirements_Current``
  L507-515, ``evolveState`` L519-586)
- ``data/karr_fixtures/per_process/ProteinFolding_flat.mat``
- ``data/karr_fixtures/per_process/ProteinMonomer_flat.mat``
- ``data/karr_fixtures/per_process/ProteinComplex_flat.mat``
- ``data/karr_fixtures/per_process/RibosomeAssembly_flat.mat``
- ``docs/phase_f/audits/ProteinFolding_semantic_audit.md``
- ``docs/phase_f/pre_l25/PRE_L25_HONESTY_BASELINE.yaml`` (``PFOLD-DEVIATIONS``)

Pins every open ``PFOLD-DEVIATIONS`` item:
1. Prosthetic-group-only substrate semantics (zero non-Karr ATP consumption or
   ATP-only gating; row-specific catalytic chaperone presence ``enzymes * Inf``;
   no premature ion consumption when chaperones are absent; strict-zero grant
   discipline without global substrate fallback).
2. Full active prosthetic-ion request & consume surface derived from
   ``proteinProstheticGroupMatrix`` (all 6 active ions ``FE2, K, MG, MN, NA, ZN``,
   zero ``ATP``, reading migrated authority + unfolded complexes + MATLAB enzyme
   gate including the all-zero ``0/0 -> NaN`` edge).
3. Full monomer + complex folding (``unfoldedMonomers``/``foldedMonomers`` and
   ``unfoldedComplexs``/``foldedComplexs``), including all 5 active prosthetic
   complexes and resource-free ``complexIndexs_notFolding`` complexes, without
   losing form ownership or dual-writing ``MIGRATED_WIDS``.
4. Live Vivarium ``Engine`` & ``chassis_v5``/``v6`` wiring: ``accumulate``
   updaters (no ``"set"`` clobbering), pre-alloc request -> ``karr_allocation_step``
   -> post-alloc evolve ordering, no dual-writer regressions, Cohort-1
   ``CellMassProjection`` Dalton conservation, 35-path PM capture & ``schema.py``
   immutability relative to ``61a975aea8be77079d31b4058f0026018353378a``.
5. Design-A adapter compatibility with the 7-channel ``ProteinFolding_100ticks.mat``
   schema (``boundEnzymes``, ``enzymes``, ``foldedComplexs``, ``foldedMonomers``,
   ``substrates``, ``unfoldedComplexs``, ``unfoldedMonomers``).
"""

from __future__ import annotations

import hashlib
import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pytest
from scipy.io import loadmat
from vivarium.core.engine import Engine

_REPO_ROOT = Path(__file__).resolve().parents[2]
_TEST_DIR = Path(__file__).resolve().parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if str(_TEST_DIR) not in sys.path:
    sys.path.insert(0, str(_TEST_DIR))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

import _l2_2_design_a_runner_helpers as runner  # noqa: E402

import opencell  # noqa: E402
from opencell.analysis.cell_mass import AVOGADRO, CellMassProjection  # noqa: E402
from opencell.m1 import karr_metabolism as km  # noqa: E402
from opencell.m2 import transcription as tx  # noqa: E402
from opencell.m3 import translation as tl  # noqa: E402
from opencell.vivarium.karr_composite import (  # noqa: E402
    build_karr_chassis_v5,
    build_karr_chassis_v6,
)
from opencell.vivarium.karr_protein_folding import KarrProteinFoldingProcess  # noqa: E402
from opencell.vivarium.karr_protein_modification import (  # noqa: E402
    KarrProteinModificationProcess,
)
from opencell.vivarium.karr_protein_processing_i import (  # noqa: E402
    KarrProteinProcessingIProcess,
)
from opencell.vivarium.karr_protein_processing_ii import (  # noqa: E402
    KarrProteinProcessingIIProcess,
)
from opencell.vivarium.karr_protein_translocation import (  # noqa: E402
    KarrProteinTranslocationProcess,
)
from opencell.vivarium.karr_request_calculators import (  # noqa: E402
    RequestCalculatorProteinPathway,
)
from opencell.vivarium.protein_state import COMPARTMENTS, FORMS, MIGRATED_WIDS  # noqa: E402

for _mod in (
    opencell,
    runner,
    sys.modules[KarrProteinFoldingProcess.__module__],
    sys.modules[RequestCalculatorProteinPathway.__module__],
    sys.modules[build_karr_chassis_v6.__module__],
    sys.modules[CellMassProjection.__module__],
):
    assert Path(_mod.__file__).resolve().is_relative_to(_REPO_ROOT), (
        f"wrong worktree import: {_mod.__file__} is outside {_REPO_ROOT}"
    )

_SCHEMA_SHA256_AT_61A975AE = (
    "b89cc2e25cf690498967d973a0650f1eb219fa4f225fc654dabf08326029ba18"
)
_MAIN_INTEGRATE_TRACES_ROOT = Path(
    "/mnt/e/opencell-worktrees/main-integrate/data/m1_sources/karr_native"
)

_PF_FX = loadmat(
    str(_REPO_ROOT / "data/karr_fixtures/per_process/ProteinFolding_flat.mat"),
    simplify_cells=True,
)["data"]["fixture"]
_RIBO_FX = loadmat(
    str(_REPO_ROOT / "data/karr_fixtures/per_process/RibosomeAssembly_flat.mat"),
    simplify_cells=True,
)["data"]["fixture"]

_SUBSTRATES: tuple[str, ...] = tuple(str(w) for w in _PF_FX["substrateWholeCellModelIDs"])
_ENZYMES: tuple[str, ...] = tuple(str(w) for w in _PF_FX["enzymeWholeCellModelIDs"])
_MONOMERS: tuple[str, ...] = tuple(str(w) for w in _PF_FX["unfoldedMonomerWholeCellModelIDs"])
_FOLDED_MONOMERS: tuple[str, ...] = tuple(str(w) for w in _PF_FX["foldedMonomerWholeCellModelIDs"])
_COMPLEXES: tuple[str, ...] = tuple(str(w) for w in _PF_FX["unfoldedComplexWholeCellModelIDs"])
_FOLDED_COMPLEXES: tuple[str, ...] = tuple(
    str(w) for w in _PF_FX["foldedComplexWholeCellModelIDs"]
)
_PROSTHETIC = np.asarray(_PF_FX["proteinProstheticGroupMatrix"], dtype=np.int64)
_CHAPERONES = np.asarray(_PF_FX["proteinChaperoneMatrix"], dtype=np.int64)
_ENZYME_INIT = dict(zip(_ENZYMES, np.asarray(_PF_FX["enzymes"], dtype=np.int64).tolist(), strict=True))
_SUBSTRATE_INIT = dict(
    zip(_SUBSTRATES, np.asarray(_PF_FX["substrates"], dtype=np.int64).tolist(), strict=True)
)
_MONOMER_COMPARTMENTS = tuple(
    COMPARTMENTS[int(idx) - 1]
    for idx in np.asarray(_PF_FX["monomerCompartments"], dtype=np.int64).reshape(-1)
)
_ATP_IDX = int(_PF_FX["substrateIndexs_atp"]) - 1
_ATP_WID = _SUBSTRATES[_ATP_IDX]
_TRIGGER_IDX = int(_PF_FX["enzymeIndexs_triggerFactor"]) - 1
_DNAK_IDX = int(_PF_FX["enzymeIndexs_dnaK"]) - 1
_GRO_IDX = int(_PF_FX["enzymeIndexs_groELES"]) - 1
_TRIGGER_WID = _ENZYMES[_TRIGGER_IDX]
_DNAK_WID = _ENZYMES[_DNAK_IDX]
_GRO_WID = _ENZYMES[_GRO_IDX]

_ACTIVE_PROSTHETIC_WIDS: tuple[str, ...] = tuple(
    sorted(_SUBSTRATES[int(c)] for c in np.flatnonzero(_PROSTHETIC.sum(axis=0) > 0))
)
_ACTIVE_COMPLEX_INDICES: tuple[int, ...] = tuple(
    int(i) - 1 for i in np.atleast_1d(_PF_FX["complexIndexs_folding"]).reshape(-1)
)
_ACTIVE_COMPLEX_WIDS: tuple[str, ...] = tuple(_COMPLEXES[i] for i in _ACTIVE_COMPLEX_INDICES)
_NOT_FOLDING_COMPLEX_INDICES: tuple[int, ...] = tuple(
    int(i) - 1 for i in np.atleast_1d(_PF_FX["complexIndexs_notFolding"]).reshape(-1)
)
_FORMS_7CH = ("unfoldedMonomers", "unfoldedComplexs", "foldedMonomers", "foldedComplexs")
_BEFORE_7CH = ("substrates", "enzymes", "boundEnzymes", *_FORMS_7CH)
_AFTER_7CH = ("substrates", *_FORMS_7CH)

# Cohort-1 35-path PM capture contract (preserved verbatim from test_pm_rng_codec_input_binding.py).
_PM_35_PATHS = frozenset(
    {
        "tests/vivarium/l2_2_design_a_runner.py",
        "tests/vivarium/_l2_2_design_a_runner_helpers.py",
        "tests/vivarium/_l2_2_design_a_projections.py",
        "opencell/vivarium/__init__.py",
        "tests/vivarium/l2_replay_common.py",
        "scripts/l22_evidence/schema.py",
        "opencell/vivarium/protein_state.py",
        "opencell/util/mcg16807_state_codec.py",
        "opencell/vivarium/karr_protein_modification.py",
        "data/karr_fixtures/per_process/ProteinModification_flat.mat",
        "data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat",
        "data/karr_fixtures/per_process/ProteinTranslocation_flat.mat",
        "data/karr_fixtures/per_process/TerminalOrganelleAssembly_flat.mat",
        "opencell/analysis/cell_mass.py",
        "opencell/vivarium/karr_observability_step.py",
        "opencell/vivarium/karr_protein_activation.py",
        "opencell/m1/karr_metabolism.py",
        "opencell/m2/transcription.py",
        "opencell/m3/translation.py",
        "opencell/data/__init__.py",
        "opencell/data/substrate_mass_classes.py",
        "data/karr_fixtures/parameters.json",
        "data/karr_fixtures/karr_native_m3_vocab.json",
        *(
            f"data/karr_fixtures/karr_native_m{model}.{suffix}"
            for model in (1, 2, 3)
            for suffix in ("json", "npz")
        ),
        *(
            f"data/karr_fixtures/per_process/{name}_flat.mat"
            for name in (
                "Rna",
                "ProteinMonomer",
                "ProteinComplex",
                "ProteinActivation",
                "ProteinProcessingI",
                "ProteinProcessingII",
            )
        ),
    }
)


class _GuardedSubstrates(dict[str, float]):
    """Dict that hard-fails if evolve reads global substrates instead of grants."""

    def __init__(self, values: dict[str, float], blocked_wids: set[str]) -> None:
        super().__init__(values)
        self._blocked_wids = set(blocked_wids)

    def __getitem__(self, key: str) -> float:
        if key in self._blocked_wids:
            raise AssertionError(
                f"strict-zero violation: global substrate __getitem__({key!r})"
            )
        return super().__getitem__(key)

    def get(self, key: str, default: Any = None) -> Any:
        if key in self._blocked_wids:
            raise AssertionError(f"strict-zero violation: global substrate get({key!r})")
        return super().get(key, default)


@pytest.fixture
def folding_proc() -> KarrProteinFoldingProcess:
    return KarrProteinFoldingProcess({"rng_seed": 0})


@pytest.fixture(scope="module")
def pathway_calc() -> RequestCalculatorProteinPathway:
    return RequestCalculatorProteinPathway(
        {
            "protein_processing_i_proc": KarrProteinProcessingIProcess(),
            "protein_processing_ii_proc": KarrProteinProcessingIIProcess(),
            "protein_modification_proc": KarrProteinModificationProcess(),
            "protein_folding_proc": KarrProteinFoldingProcess(),
            "protein_translocation_proc": KarrProteinTranslocationProcess(),
        }
    )


@pytest.fixture(scope="module")
def chassis_bundle() -> dict[str, Any]:
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()
    mass_proj = CellMassProjection.build(m1, m2, m3)
    v5 = build_karr_chassis_v5(m1, m2, m3, time_step_s=1.0, emit_step_s=1.0)
    v6 = build_karr_chassis_v6(m1, m2, m3, time_step_s=1.0, emit_step_s=1.0)
    return {
        "m1": m1,
        "m2": m2,
        "m3": m3,
        "mass_projection": mass_proj,
        "v5": v5,
        "v6": v6,
    }


def _matlab_calc_resource_requirements_current(
    enzymes: np.ndarray,
    unfolded_monomers: np.ndarray,
    unfolded_complexs: np.ndarray,
) -> np.ndarray:
    """Exact MATLAB ProteinFolding.m:507-514 calcResourceRequirements_Current."""
    unfolded = np.concatenate([unfolded_monomers, unfolded_complexs]).astype(np.float64)
    enz = np.asarray(enzymes, dtype=np.float64).reshape(-1)
    if np.all(enz > 0):
        return _PROSTHETIC.T @ unfolded
    with np.errstate(divide="ignore", invalid="ignore"):
        ratios = enz[None, :] / _CHAPERONES.astype(np.float64)
    # MATLAB min(..., [], 2) ignores NaNs unless the entire row is NaN.
    row_mins = np.full(ratios.shape[0], np.nan, dtype=np.float64)
    for r in range(ratios.shape[0]):
        finite_or_inf = ratios[r][~np.isnan(ratios[r])]
        if finite_or_inf.size > 0:
            row_mins[r] = np.min(finite_or_inf)
    gate = (row_mins > 0.0).astype(np.float64)
    return _PROSTHETIC.T @ (gate * unfolded)


def _base_state(proc: KarrProteinFoldingProcess) -> dict[str, Any]:
    return {
        "substrates": {w: float(_SUBSTRATE_INIT[w]) for w in _SUBSTRATES},
        "substrates_allocated": {proc.name: {w: 0.0 for w in _SUBSTRATES}},
        "enzymes": {w: float(_ENZYME_INIT[w]) for w in _ENZYMES},
        "boundEnzymes": {w: 0.0 for w in _ENZYMES},
        "unfoldedMonomers": {w: 0.0 for w in _MONOMERS},
        "foldedMonomers": {w: 0.0 for w in _FOLDED_MONOMERS},
        "unfoldedComplexs": {w: 0.0 for w in _COMPLEXES},
        "foldedComplexs": {w: 0.0 for w in _FOLDED_COMPLEXES},
        "protein": {
            "counts": {w: float(_ENZYME_INIT[w]) for w in proc.protein_enzyme_wids},
            "unfolded_counts": {w: 0.0 for w in _MONOMERS if w not in MIGRATED_WIDS},
            "compartment_counts": {
                form: {w: {c: 0.0 for c in COMPARTMENTS} for w in MIGRATED_WIDS}
                for form in FORMS
            },
        },
        "complex": {
            "counts": {
                w: float(_ENZYME_INIT[w]) if w in _ENZYME_INIT else 0.0
                for w in dict.fromkeys([*proc.complex_enzyme_wids, *_COMPLEXES])
            }
        },
    }


def _pathway_state(
    proc: KarrProteinFoldingProcess,
    calc: RequestCalculatorProteinPathway,
) -> dict[str, Any]:
    state = _base_state(proc)
    schema = calc.ports_schema()
    for store in ("protein", "complex"):
        for wid, leaf in schema.get(store, {}).get("counts", {}).items():
            state[store]["counts"].setdefault(wid, float(leaf.get("_default", 0.0)))
    return state


def _queue_monomer(state: dict[str, Any], wid: str, count: int = 1) -> None:
    if wid in MIGRATED_WIDS:
        comp = _MONOMER_COMPARTMENTS[_MONOMERS.index(wid)]
        state["protein"]["compartment_counts"]["processed_ii"][wid][comp] = float(count)
    else:
        state["protein"]["unfolded_counts"][wid] = float(count)


def _monomer_deltas(update: dict[str, Any], wid: str) -> tuple[float, float]:
    protein = update.get("protein", {})
    if wid in MIGRATED_WIDS:
        comp = _MONOMER_COMPARTMENTS[_MONOMERS.index(wid)]
        cc = protein.get("compartment_counts", {})
        return (
            float(cc.get("processed_ii", {}).get(wid, {}).get(comp, 0.0)),
            float(cc.get("folded", {}).get(wid, {}).get(comp, 0.0)),
        )
    return (
        float(protein.get("unfolded_counts", {}).get(wid, 0.0)),
        float(protein.get("counts", {}).get(wid, 0.0)),
    )


def _assert_substrate_delta(update: dict[str, Any], expected: np.ndarray) -> None:
    actual = np.asarray(
        [float(update.get("substrates", {}).get(w, 0.0)) for w in _SUBSTRATES],
        dtype=np.float64,
    )
    assert np.array_equal(actual, np.rint(actual)), f"non-integral substrate delta: {actual}"
    np.testing.assert_array_equal(actual, np.asarray(expected, dtype=np.float64))


# ---------------------------------------------------------------------------
# 1. Prosthetic-group-only substrate semantics (ProteinFolding.m:507-514, 533-570)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("grant_atp", [False, True], ids=["zero-atp", "abundant-atp"])
def test_atp_is_neither_a_gate_nor_consumed_substrate(
    folding_proc: KarrProteinFoldingProcess,
    grant_atp: bool,
) -> None:
    """ProteinFolding.m:533-570 consumes ONLY proteinProstheticGroupMatrix; zero ATP."""
    assert not np.any(_PROSTHETIC[:, _ATP_IDX]), "MATLAB fixture has zero ATP prosthetic demand"
    wid = next(
        _MONOMERS[r]
        for r in range(len(_MONOMERS))
        if _MONOMERS[r] not in MIGRATED_WIDS
        and not _PROSTHETIC[r].any()
        and _CHAPERONES[r, _DNAK_IDX] > 0
        and _CHAPERONES[r, _GRO_IDX] == 0
    )
    row = _MONOMERS.index(wid)
    state = _base_state(folding_proc)
    _queue_monomer(state, wid, 1)
    if grant_atp:
        state["substrates_allocated"][folding_proc.name][_ATP_WID] = float(
            _SUBSTRATE_INIT[_ATP_WID]
        )

    update = folding_proc.next_update(1.0, state)
    assert _monomer_deltas(update, wid) == (-1.0, 1.0)
    _assert_substrate_delta(update, -_PROSTHETIC[row])


def test_row_specific_chaperone_gates_and_infinite_catalytic_capacity(
    folding_proc: KarrProteinFoldingProcess,
) -> None:
    """ProteinFolding.m:536 uses row-specific proteinChaperoneMatrix and enzymes * Inf."""
    # (a) DnaK-dependent monomer that does NOT require GroELES must fold when GroELES == 0.
    dnak_only = next(
        _MONOMERS[r]
        for r in range(len(_MONOMERS))
        if _MONOMERS[r] not in MIGRATED_WIDS
        and not _PROSTHETIC[r].any()
        and _CHAPERONES[r, _DNAK_IDX] > 0
        and _CHAPERONES[r, _GRO_IDX] == 0
    )
    state_dnak = _base_state(folding_proc)
    _queue_monomer(state_dnak, dnak_only, 1)
    state_dnak["complex"]["counts"][_GRO_WID] = 0.0
    upd_dnak = folding_proc.next_update(1.0, state_dnak)
    assert _monomer_deltas(upd_dnak, dnak_only) == (-1.0, 1.0)
    _assert_substrate_delta(upd_dnak, np.zeros(len(_SUBSTRATES)))

    # (b) GroELES-dependent monomer that does NOT require DnaK must fold when DnaK == 0.
    gro_only = next(
        _MONOMERS[r]
        for r in range(len(_MONOMERS))
        if _MONOMERS[r] not in MIGRATED_WIDS
        and not _PROSTHETIC[r].any()
        and _CHAPERONES[r, _GRO_IDX] > 0
        and _CHAPERONES[r, _DNAK_IDX] == 0
    )
    state_gro = _base_state(folding_proc)
    _queue_monomer(state_gro, gro_only, 1)
    state_gro["protein"]["counts"][_DNAK_WID] = 0.0
    upd_gro = folding_proc.next_update(1.0, state_gro)
    assert _monomer_deltas(upd_gro, gro_only) == (-1.0, 1.0)
    _assert_substrate_delta(upd_gro, np.zeros(len(_SUBSTRATES)))

    # (c) Positive chaperone presence gives enzymes * Inf catalytic capacity (not 1/tick).
    trig_only = next(
        _MONOMERS[r]
        for r in range(len(_MONOMERS))
        if _MONOMERS[r] not in MIGRATED_WIDS
        and not _PROSTHETIC[r].any()
        and _CHAPERONES[r].sum() == _CHAPERONES[r, _TRIGGER_IDX] == 1
    )
    queued = int(_ENZYME_INIT[_TRIGGER_WID]) + 5
    state_cap = _base_state(folding_proc)
    _queue_monomer(state_cap, trig_only, queued)
    upd_cap = folding_proc.next_update(1.0, state_cap)
    assert _monomer_deltas(upd_cap, trig_only) == (-float(queued), float(queued))
    _assert_substrate_delta(upd_cap, np.zeros(len(_SUBSTRATES)))


def test_missing_chaperone_does_not_preconsume_prosthetic_ions(
    folding_proc: KarrProteinFoldingProcess,
) -> None:
    """When a required chaperone is 0, zero folding occurs and zero prosthetic ions are consumed."""
    wid = "MG_012_MONOMER"
    row = _MONOMERS.index(wid)
    required = _PROSTHETIC[row]
    assert required.sum() > 0

    state = _base_state(folding_proc)
    _queue_monomer(state, wid, 1)
    state["protein"]["counts"][_TRIGGER_WID] = 0.0
    state["substrates_allocated"][folding_proc.name] = dict(
        zip(_SUBSTRATES, required.astype(float).tolist(), strict=True)
    )
    update = folding_proc.next_update(1.0, state)
    assert _monomer_deltas(update, wid) == (0.0, 0.0)
    _assert_substrate_delta(update, np.zeros(len(_SUBSTRATES)))


@pytest.mark.parametrize("grant_mode", ["full", "below-stoichiometry", "zero"])
def test_strict_zero_grant_and_limiting_ion_stoichiometry_without_global_fallback(
    folding_proc: KarrProteinFoldingProcess,
    grant_mode: str,
) -> None:
    """evolveState MUST obey substrates_allocated strictly and never fall back to global substrates."""
    wid = "MG_012_MONOMER"
    row = _MONOMERS.index(wid)
    required = _PROSTHETIC[row]
    assert int(required.max()) >= 2

    state = _base_state(folding_proc)
    _queue_monomer(state, wid, 1)
    state["substrates"] = _GuardedSubstrates(state["substrates"], set(_SUBSTRATES))
    if grant_mode == "full":
        grant = required
    elif grant_mode == "below-stoichiometry":
        grant = np.maximum(0, required - 1)
    else:
        grant = np.zeros_like(required)
    state["substrates_allocated"][folding_proc.name] = dict(
        zip(_SUBSTRATES, grant.astype(float).tolist(), strict=True)
    )

    before_alloc = deepcopy(state["substrates_allocated"])
    before_protein = deepcopy(state["protein"])
    update = folding_proc.next_update(1.0, state)

    completed = 1.0 if grant_mode == "full" else 0.0
    assert _monomer_deltas(update, wid) == (-completed, completed)
    _assert_substrate_delta(update, -required * completed)
    assert state["substrates_allocated"] == before_alloc
    assert state["protein"] == before_protein


def test_private_rng_does_not_mutate_global_numpy_rng(
    folding_proc: KarrProteinFoldingProcess,
    pathway_calc: RequestCalculatorProteinPathway,
) -> None:
    """Guardrail: ProteinFolding and its request calculator must not touch global np.random."""
    np.random.seed(20261207)
    before = np.random.get_state()

    state = _pathway_state(folding_proc, pathway_calc)
    _queue_monomer(state, "MG_001_MONOMER", 2)
    _ = pathway_calc.next_update(1.0, deepcopy(state))
    _ = folding_proc.next_update(1.0, deepcopy(state))

    after = np.random.get_state()
    assert before[0] == after[0]
    np.testing.assert_array_equal(before[1], after[1])
    assert before[2:] == after[2:]


# ---------------------------------------------------------------------------
# 2. Full active prosthetic-ion request & consume surface
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("available", ["zero", "fixture"])
def test_request_calculator_covers_all_six_active_prosthetic_ions_and_excludes_atp(
    folding_proc: KarrProteinFoldingProcess,
    pathway_calc: RequestCalculatorProteinPathway,
    available: str,
) -> None:
    """RequestCalculatorProteinPathway must emit exact MATLAB prosthetic demand for all 6 active ions."""
    assert _ACTIVE_PROSTHETIC_WIDS == ("FE2", "K", "MG", "MN", "NA", "ZN")

    state = _pathway_state(folding_proc, pathway_calc)
    unfolded_m = np.zeros(len(_MONOMERS), dtype=np.int64)
    unfolded_c = np.zeros(len(_COMPLEXES), dtype=np.int64)

    for ion_wid in _ACTIVE_PROSTHETIC_WIDS:
        sidx = _SUBSTRATES.index(ion_wid)
        row = next(
            r
            for r in range(len(_MONOMERS))
            if _MONOMERS[r] not in MIGRATED_WIDS and _PROSTHETIC[r, sidx] > 0
        )
        unfolded_m[row] += 1
        _queue_monomer(state, _MONOMERS[row], int(unfolded_m[row]))

    if available == "zero":
        state["substrates"] = {w: 0.0 for w in _SUBSTRATES}

    before = deepcopy(state)
    update = pathway_calc.next_update(1.0, state)
    actual = update["requests"][folding_proc.name]
    expected = _matlab_calc_resource_requirements_current(
        np.asarray([_ENZYME_INIT[w] for w in _ENZYMES]),
        unfolded_m,
        unfolded_c,
    )

    assert set(actual) == set(_SUBSTRATES)
    assert float(actual[_ATP_WID]) == 0.0, "MATLAB ProteinFolding never requests ATP"
    for ion_wid in _ACTIVE_PROSTHETIC_WIDS:
        assert float(actual[ion_wid]) > 0.0, f"missing active prosthetic ion request: {ion_wid}"
    np.testing.assert_array_equal(
        [float(actual[w]) for w in _SUBSTRATES],
        expected,
    )
    assert state == before


@pytest.mark.parametrize("family", ["migrated", "complex"])
def test_request_calculator_reads_migrated_authority_and_unfolded_complexes(
    folding_proc: KarrProteinFoldingProcess,
    pathway_calc: RequestCalculatorProteinPathway,
    family: str,
) -> None:
    """Request calculator must observe migrated processed_ii authority AND unfoldedComplexs."""
    state = _pathway_state(folding_proc, pathway_calc)
    unfolded_m = np.zeros(len(_MONOMERS), dtype=np.int64)
    unfolded_c = np.zeros(len(_COMPLEXES), dtype=np.int64)

    if family == "migrated":
        row = next(
            r
            for r in range(len(_MONOMERS))
            if _MONOMERS[r] in MIGRATED_WIDS and _PROSTHETIC[r].any()
        )
        unfolded_m[row] = 1
        _queue_monomer(state, _MONOMERS[row], 1)
    else:
        for cidx in _ACTIVE_COMPLEX_INDICES:
            unfolded_c[cidx] = 1
            state["unfoldedComplexs"][_COMPLEXES[cidx]] = 1.0

    expected = _matlab_calc_resource_requirements_current(
        np.asarray([_ENZYME_INIT[w] for w in _ENZYMES]),
        unfolded_m,
        unfolded_c,
    )
    assert expected.sum() > 0

    actual = pathway_calc.next_update(1.0, state)["requests"][folding_proc.name]
    np.testing.assert_array_equal([float(actual[w]) for w in _SUBSTRATES], expected)


def test_request_calculator_applies_matlab_enzyme_gate_including_all_zero_edge(
    folding_proc: KarrProteinFoldingProcess,
    pathway_calc: RequestCalculatorProteinPathway,
) -> None:
    """Exact MATLAB ProteinFolding.m:507-514 enzyme gate including all-zero 0/0 -> NaN edge."""
    # (a) triggerFactor == 0 blocks monomer demand but keeps no-chaperone complex demand.
    state_no_trig = _pathway_state(folding_proc, pathway_calc)
    _queue_monomer(state_no_trig, "MG_012_MONOMER", 1)
    state_no_trig["unfoldedComplexs"]["MG_038_TETRAMER"] = 1.0
    state_no_trig["protein"]["counts"][_TRIGGER_WID] = 0.0

    enz_no_trig = np.asarray(
        [0 if w == _TRIGGER_WID else _ENZYME_INIT[w] for w in _ENZYMES], dtype=np.float64
    )
    um_a = np.zeros(len(_MONOMERS), dtype=np.int64)
    um_a[_MONOMERS.index("MG_012_MONOMER")] = 1
    uc_a = np.zeros(len(_COMPLEXES), dtype=np.int64)
    uc_a[_COMPLEXES.index("MG_038_TETRAMER")] = 1
    expected_no_trig = _matlab_calc_resource_requirements_current(enz_no_trig, um_a, uc_a)
    assert expected_no_trig[_SUBSTRATES.index("MN")] == 0.0
    assert expected_no_trig[_SUBSTRATES.index("ZN")] == 2.0

    actual_no_trig = pathway_calc.next_update(1.0, state_no_trig)["requests"][folding_proc.name]
    np.testing.assert_array_equal(
        [float(actual_no_trig[w]) for w in _SUBSTRATES], expected_no_trig
    )

    # (b) GroELES == 0 blocks GroELES-requiring ion monomer but keeps trigger-only ion monomer.
    gro_ion_wid = next(
        _MONOMERS[r]
        for r in range(len(_MONOMERS))
        if _MONOMERS[r] not in MIGRATED_WIDS
        and _CHAPERONES[r, _GRO_IDX] > 0
        and _CHAPERONES[r, _DNAK_IDX] == 0
        and _PROSTHETIC[r].any()
    )
    state_no_gro = _pathway_state(folding_proc, pathway_calc)
    _queue_monomer(state_no_gro, gro_ion_wid, 1)
    _queue_monomer(state_no_gro, "MG_012_MONOMER", 1)
    state_no_gro["complex"]["counts"][_GRO_WID] = 0.0

    enz_no_gro = np.asarray(
        [0 if w == _GRO_WID else _ENZYME_INIT[w] for w in _ENZYMES], dtype=np.float64
    )
    um_b = np.zeros(len(_MONOMERS), dtype=np.int64)
    um_b[_MONOMERS.index(gro_ion_wid)] = 1
    um_b[_MONOMERS.index("MG_012_MONOMER")] = 1
    expected_no_gro = _matlab_calc_resource_requirements_current(
        enz_no_gro, um_b, np.zeros(len(_COMPLEXES), dtype=np.int64)
    )
    actual_no_gro = pathway_calc.next_update(1.0, state_no_gro)["requests"][folding_proc.name]
    np.testing.assert_array_equal(
        [float(actual_no_gro[w]) for w in _SUBSTRATES], expected_no_gro
    )

    # (c) All 5 enzymes == 0: 0/0 -> NaN -> min(NaN) > 0 is false even for no-chaperone complex.
    state_zero_enz = _pathway_state(folding_proc, pathway_calc)
    state_zero_enz["unfoldedComplexs"]["MG_038_TETRAMER"] = 1.0
    for wid in folding_proc.protein_enzyme_wids:
        state_zero_enz["protein"]["counts"][wid] = 0.0
    for wid in folding_proc.complex_enzyme_wids:
        state_zero_enz["complex"]["counts"][wid] = 0.0
    expected_zero = _matlab_calc_resource_requirements_current(
        np.zeros(len(_ENZYMES)), np.zeros(len(_MONOMERS)), uc_a
    )
    assert np.all(expected_zero == 0.0)
    actual_zero = pathway_calc.next_update(1.0, state_zero_enz)["requests"][folding_proc.name]
    np.testing.assert_array_equal([float(actual_zero[w]) for w in _SUBSTRATES], expected_zero)


# ---------------------------------------------------------------------------
# 3. Full monomer + complex folding & form ownership / MIGRATED_WIDS
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("complex_wid", _ACTIVE_COMPLEX_WIDS)
def test_active_prosthetic_complex_folding_consumes_ions_and_updates_complex_counts(
    folding_proc: KarrProteinFoldingProcess,
    complex_wid: str,
) -> None:
    """All 5 active folding complexes consume exact prosthetic ions and update complex counts."""
    cidx = _COMPLEXES.index(complex_wid)
    row = len(_MONOMERS) + cidx
    required = _PROSTHETIC[row]
    assert required.sum() > 0
    assert not _CHAPERONES[row].any()

    # Granted case: folds 1 complex, consumes exact prosthetic ions, never writes protein.counts.
    state = _base_state(folding_proc)
    state["unfoldedComplexs"][complex_wid] = 1.0
    state["substrates_allocated"][folding_proc.name] = dict(
        zip(_SUBSTRATES, required.astype(float).tolist(), strict=True)
    )
    before = deepcopy(state)
    update = folding_proc.next_update(1.0, state)
    folded_wid = _FOLDED_COMPLEXES[cidx]
    assert float(update.get("unfoldedComplexs", {}).get(complex_wid, 0.0)) == -1.0
    assert float(update.get("complex", {}).get("counts", {}).get(folded_wid, 0.0)) == 1.0
    assert not update.get("protein", {}).get("counts", {})
    _assert_substrate_delta(update, -required)
    assert state == before

    # Zero-grant anti-oracle control: abundant global substrates must NOT fold complex.
    state_zero = _base_state(folding_proc)
    state_zero["unfoldedComplexs"][complex_wid] = 1.0
    state_zero["substrates"] = _GuardedSubstrates(state_zero["substrates"], set(_SUBSTRATES))
    update_zero = folding_proc.next_update(1.0, state_zero)
    assert float(update_zero.get("unfoldedComplexs", {}).get(complex_wid, 0.0)) == 0.0
    assert float(update_zero.get("complex", {}).get("counts", {}).get(folded_wid, 0.0)) == 0.0
    _assert_substrate_delta(update_zero, np.zeros(len(_SUBSTRATES)))


@pytest.mark.parametrize(
    "complex_wid",
    [_COMPLEXES[_NOT_FOLDING_COMPLEX_INDICES[0]], "RIBOSOME_30S", "RIBOSOME_50S"],
)
def test_resource_free_complexes_fold_unconditionally_without_enzymes_or_grants(
    folding_proc: KarrProteinFoldingProcess,
    complex_wid: str,
) -> None:
    """ProteinFolding.m:521-524 folds complexIndexs_notFolding with zero enzymes/grants."""
    cidx = _COMPLEXES.index(complex_wid)
    assert cidx in _NOT_FOLDING_COMPLEX_INDICES
    assert not _PROSTHETIC[len(_MONOMERS) + cidx].any()
    assert not _CHAPERONES[len(_MONOMERS) + cidx].any()

    if complex_wid in ("RIBOSOME_30S", "RIBOSOME_50S"):
        ridx = [str(w) for w in _RIBO_FX["complexWholeCellModelIDs"]].index(complex_wid)
        nascent_global = int(np.atleast_1d(_RIBO_FX["complexGlobalIndexs"])[ridx])
        assert int(_PF_FX["unfoldedComplexCompartmentIndexs"][cidx]) == nascent_global
        assert (
            int(_PF_FX["foldedComplexCompartmentIndexs"][cidx])
            == nascent_global + len(_COMPLEXES)
        )

    state = _base_state(folding_proc)
    state["protein"]["counts"] = {w: 0.0 for w in folding_proc.protein_enzyme_wids}
    state["complex"]["counts"] = {w: 0.0 for w in state["complex"]["counts"]}
    state["unfoldedComplexs"][complex_wid] = 1.0

    update = folding_proc.next_update(1.0, state)
    assert float(update.get("unfoldedComplexs", {}).get(complex_wid, 0.0)) == -1.0
    assert float(update.get("complex", {}).get("counts", {}).get(complex_wid, 0.0)) == 1.0
    _assert_substrate_delta(update, np.zeros(len(_SUBSTRATES)))


def test_mature_complex_counts_never_treated_as_unfolded_complex_queue(
    folding_proc: KarrProteinFoldingProcess,
) -> None:
    """Guardrail: mature complex.counts must never be misread as unfoldedComplexs."""
    state = _base_state(folding_proc)
    state["complex"]["counts"]["RIBOSOME_30S"] = 5.0
    state["complex"]["counts"]["MG_038_TETRAMER"] = 5.0
    before = deepcopy(state)
    assert folding_proc.next_update(1.0, state) == {}
    assert state == before


def test_migrated_monomers_route_exclusively_through_compartment_authority_no_dual_write(
    folding_proc: KarrProteinFoldingProcess,
) -> None:
    """MIGRATED_WIDS must never appear in flat protein.counts/unfolded_counts schema or updates."""
    schema = folding_proc.ports_schema()
    assert not (set(schema["protein"]["counts"]) & set(MIGRATED_WIDS))
    assert not (set(schema["protein"]["unfolded_counts"]) & set(MIGRATED_WIDS))

    mig_wid = "MG_437_MONOMER"
    assert mig_wid in MIGRATED_WIDS
    mig_row = _MONOMERS.index(mig_wid)
    mig_home = _MONOMER_COMPARTMENTS[mig_row]
    wrong_comp = next(c for c in COMPARTMENTS if c != mig_home)

    nonmig_wid = "MG_012_MONOMER"
    assert nonmig_wid not in MIGRATED_WIDS
    nonmig_row = _MONOMERS.index(nonmig_wid)

    required = _PROSTHETIC[mig_row] + _PROSTHETIC[nonmig_row]
    state = _base_state(folding_proc)
    _queue_monomer(state, mig_wid, 1)
    _queue_monomer(state, nonmig_wid, 1)
    # Poison wrong compartment to confirm only biological home compartment is read/updated.
    state["protein"]["compartment_counts"]["processed_ii"][mig_wid][wrong_comp] = 3.0
    state["substrates_allocated"][folding_proc.name] = dict(
        zip(_SUBSTRATES, required.astype(float).tolist(), strict=True)
    )

    update = folding_proc.next_update(1.0, state)
    assert _monomer_deltas(update, mig_wid) == (-1.0, 1.0)
    assert _monomer_deltas(update, nonmig_wid) == (-1.0, 1.0)
    assert mig_wid not in update.get("protein", {}).get("counts", {})
    assert mig_wid not in update.get("protein", {}).get("unfolded_counts", {})
    cc = update["protein"]["compartment_counts"]
    assert wrong_comp not in cc.get("processed_ii", {}).get(mig_wid, {})
    assert wrong_comp not in cc.get("folded", {}).get(mig_wid, {})
    _assert_substrate_delta(update, -required)


# ---------------------------------------------------------------------------
# 4. Live Vivarium Engine, chassis_v5/v6 wiring, Cohort-1 mass & immutability
# ---------------------------------------------------------------------------


def _collect_schema_updaters(tree: dict[str, Any], prefix: tuple[str, ...] = ()) -> dict[tuple[str, ...], Any]:
    out: dict[tuple[str, ...], Any] = {}
    if "_default" in tree or "_updater" in tree:
        out[prefix] = tree.get("_updater", "set")
        return out
    for key, val in tree.items():
        if isinstance(val, dict):
            out.update(_collect_schema_updaters(val, (*prefix, key)))
    return out


def test_ports_schema_uses_accumulate_updaters_and_live_engine_preserves_counts() -> None:
    """Count ports must use 'accumulate' (no 'set' clobbering) and include complex queues."""
    proc = KarrProteinFoldingProcess({"rng_seed": 0})
    schema = proc.ports_schema()
    assert "unfoldedComplexs" in schema, "ports_schema missing unfoldedComplexs"
    assert "foldedComplexs" in schema, "ports_schema missing foldedComplexs"

    for port_name in (
        "substrates",
        "protein",
        "complex",
        "unfoldedMonomers",
        "foldedMonomers",
        "unfoldedComplexs",
        "foldedComplexs",
    ):
        assert port_name in schema, f"missing port {port_name}"
        updaters = _collect_schema_updaters(schema[port_name], (port_name,))
        assert updaters
        bad = {p: u for p, u in updaters.items() if u != "accumulate"}
        assert not bad, f"non-accumulate updaters in {port_name}: {list(bad.items())[:5]}"

    # Run a real 2-tick Vivarium Engine with pre-existing positive stocks and partial grants.
    mono_wid = "MG_012_MONOMER"
    cmplx_wid = "MG_038_TETRAMER"
    mono_req = _PROSTHETIC[_MONOMERS.index(mono_wid)]
    cmplx_req = _PROSTHETIC[len(_MONOMERS) + _COMPLEXES.index(cmplx_wid)]
    per_tick_grant = mono_req + cmplx_req  # allows exactly 1 monomer + 1 complex per tick

    init = _base_state(proc)
    init["protein"]["unfolded_counts"][mono_wid] = 3.0
    init["protein"]["counts"][mono_wid] = 10.0
    init["unfoldedComplexs"][cmplx_wid] = 2.0
    init["complex"]["counts"][cmplx_wid] = 7.0
    init["substrates"] = {w: 100.0 for w in _SUBSTRATES}
    init["substrates_allocated"][proc.name] = dict(
        zip(_SUBSTRATES, per_tick_grant.astype(float).tolist(), strict=True)
    )

    topo = {
        "substrates": ("substrates",),
        "protein": ("protein",),
        "complex": ("complex",),
        "unfoldedComplexs": ("unfoldedComplexs",),
        "foldedComplexs": ("foldedComplexs",),
        "substrates_allocated": ("substrates_allocated",),
    }
    engine = Engine(
        processes={proc.name: proc},
        topology={proc.name: topo},
        initial_state=init,
        display_info=False,
        progress_bar=False,
    )
    try:
        engine.update(1.0)
        st1 = engine.state.get_value()
        assert st1["protein"]["unfolded_counts"][mono_wid] == 2.0
        assert st1["protein"]["counts"][mono_wid] == 11.0
        assert st1["unfoldedComplexs"][cmplx_wid] == 1.0
        assert st1["complex"]["counts"][cmplx_wid] == 8.0
        assert st1["substrates"]["MN"] == 100.0 - float(mono_req[_SUBSTRATES.index("MN")])
        assert st1["substrates"]["ZN"] == 100.0 - float(cmplx_req[_SUBSTRATES.index("ZN")])
        assert st1["substrates"]["ATP"] == 100.0

        engine.update(1.0)
        st2 = engine.state.get_value()
        assert st2["protein"]["unfolded_counts"][mono_wid] == 1.0
        assert st2["protein"]["counts"][mono_wid] == 12.0
        assert st2["unfoldedComplexs"][cmplx_wid] == 0.0
        assert st2["complex"]["counts"][cmplx_wid] == 9.0
    finally:
        engine.end()


@pytest.mark.parametrize("chassis_key", ["v5", "v6"])
def test_chassis_v5_and_v6_enroll_all_six_prosthetic_ions_and_same_tick_post_alloc_order(
    chassis_bundle: dict[str, Any],
    chassis_key: str,
) -> None:
    """Both chassis_v5 and chassis_v6 must enroll all 6 prosthetic ions (no ATP) and run same-tick post-alloc."""
    chassis = chassis_bundle[chassis_key]
    alloc_step = chassis.steps["karr_allocation_step"]
    consumer_map = {
        str(name): set(str(w) for w in wids)
        for name, wids in alloc_step.parameters["consumer_processes"]
    }
    assert "karr_protein_folding" in consumer_map
    enrolled = consumer_map["karr_protein_folding"]
    assert set(_ACTIVE_PROSTHETIC_WIDS).issubset(enrolled), (
        f"{chassis_key} karr_allocation_step missing active prosthetic ions for karr_protein_folding: "
        f"{sorted(set(_ACTIVE_PROSTHETIC_WIDS) - enrolled)}"
    )
    assert _ATP_WID not in enrolled, (
        f"{chassis_key} karr_allocation_step must not enroll non-Karr ATP for karr_protein_folding"
    )

    alloc_deps = {dep[0] for dep in chassis.flow.get("karr_allocation_step", []) if dep}
    assert "request_calculator_protein_pathway" in alloc_deps or any(
        "folding" in dep for dep in alloc_deps
    ), f"{chassis_key} missing pre-alloc request step for folding in flow: {sorted(alloc_deps)}"

    post_alloc_folding_steps = [
        step_name
        for step_name in chassis.steps
        if "folding" in step_name
        and ("karr_allocation_step",) in chassis.flow.get(step_name, [])
    ]
    assert post_alloc_folding_steps, (
        f"{chassis_key} has NO post-allocation folding evolution step downstream of "
        f"karr_allocation_step (1-tick allocation lag). steps={sorted(chassis.steps)}"
    )


def test_live_v6_subengine_same_tick_mn_request_alloc_and_evolve_once(
    chassis_bundle: dict[str, Any],
) -> None:
    """Tick-0 live v6 sub-engine must request MN, allocate MN, and fold MG_012_MONOMER in the same tick."""
    chassis = chassis_bundle["v6"]
    calc = chassis.steps["request_calculator_protein_pathway"]
    proc = calc.parameters["protein_folding_proc"]

    wid = "MG_012_MONOMER"
    row = _MONOMERS.index(wid)
    required = _PROSTHETIC[row]
    assert int(required[_SUBSTRATES.index("MN")]) == 2

    state = _pathway_state(proc, calc)
    state["substrates"] = {
        w: float(_SUBSTRATE_INIT[w]) if w == _ATP_WID else float(required[i])
        for i, w in enumerate(_SUBSTRATES)
    }

    keep_steps = {
        "protein_flat_projection_pre",
        "request_calculator_protein_pathway",
        "karr_allocation_step",
        "protein_flat_projection_post",
    }
    processes = {
        name: p for name, p in chassis.processes.items() if "protein_folding" in name
    }
    steps = {
        name: s
        for name, s in chassis.steps.items()
        if name in keep_steps or "protein_folding" in name
    }
    selected = set(processes) | set(steps)
    engine = Engine(
        processes=processes,
        steps=steps,
        topology={name: chassis.topology[name] for name in selected},
        flow={
            name: [dep for dep in chassis.flow.get(name, []) if dep[0] in selected]
            for name in steps
        },
        initial_state=state,
        display_info=False,
        progress_bar=False,
    )
    try:
        engine.state.apply_update({"protein": {"unfolded_counts": {wid: 1.0}}})
        before = deepcopy(engine.state.get_value())
        assert before["substrates_allocated"][proc.name]["MN"] == 0.0

        engine.update(1.0)
        after = engine.state.get_value()

        assert float(after["requests"][proc.name]["MN"]) == 2.0
        assert float(after["requests"][proc.name][_ATP_WID]) == 0.0
        assert after["protein"]["unfolded_counts"][wid] == 0.0
        assert after["protein"]["counts"][wid] == before["protein"]["counts"][wid] + 1.0
        for sidx, sub_wid in enumerate(_SUBSTRATES):
            assert (
                after["substrates"][sub_wid]
                == before["substrates"][sub_wid] - float(required[sidx])
            ), f"substrate mismatch for {sub_wid}"

        # Second tick must be idempotent (no dual-writer or double-firing).
        after_snap = deepcopy(after)
        engine.update(1.0)
        st2 = engine.state.get_value()
        assert st2["protein"]["unfolded_counts"][wid] == after_snap["protein"]["unfolded_counts"][wid]
        assert st2["protein"]["counts"][wid] == after_snap["protein"]["counts"][wid]
        assert st2["substrates"] == after_snap["substrates"]
    finally:
        engine.end()


def test_cohort1_cell_mass_projection_conservation_across_monomer_and_complex_folding(
    chassis_bundle: dict[str, Any],
    folding_proc: KarrProteinFoldingProcess,
) -> None:
    """Cohort-1 CellMassProjection must conserve total dry mass to 0.000000 Da across folding."""
    mass_proj: CellMassProjection = chassis_bundle["mass_projection"]

    # Simultaneous folding of:
    # - MG_012_MONOMER (non-migrated, MN: 2, trigger-only)
    # - MG_437_MONOMER (MIGRATED_WIDS, K: 1, compartment 'm')
    # - MG_005_MONOMER (non-migrated, chaperone-dependent DnaK/DnaJ/GrpE, 0 ions)
    # With abundant ATP granted -> non-Karr ATP consumption destroys ~2029 Da on 61a975ae!
    mono_nonmig = "MG_012_MONOMER"
    mono_mig = "MG_437_MONOMER"
    mono_chap = "MG_005_MONOMER"
    req_total = _PROSTHETIC[_MONOMERS.index(mono_nonmig)] + _PROSTHETIC[_MONOMERS.index(mono_mig)]

    state = _base_state(folding_proc)
    state["rna"] = {"counts": {}, "modified_counts": {}, "aminoacylated_counts": {}}
    _queue_monomer(state, mono_nonmig, 1)
    _queue_monomer(state, mono_mig, 1)
    _queue_monomer(state, mono_chap, 1)
    alloc = dict(zip(_SUBSTRATES, req_total.astype(float).tolist(), strict=True))
    alloc[_ATP_WID] = float(_SUBSTRATE_INIT[_ATP_WID])
    state["substrates_allocated"][folding_proc.name] = alloc

    mass_before_da = mass_proj.compute(state).total_g * AVOGADRO
    update = folding_proc.next_update(1.0, deepcopy(state))

    # Apply returned deltas additively.
    for wid, delta in update.get("substrates", {}).items():
        state["substrates"][wid] = float(state["substrates"].get(wid, 0.0)) + float(delta)
    for branch in ("counts", "unfolded_counts"):
        for wid, delta in update.get("protein", {}).get(branch, {}).items():
            state["protein"][branch][wid] = float(state["protein"][branch].get(wid, 0.0)) + float(
                delta
            )
    for form, by_wid in update.get("protein", {}).get("compartment_counts", {}).items():
        for wid, by_comp in by_wid.items():
            for comp, delta in by_comp.items():
                state["protein"]["compartment_counts"][form][wid][comp] = float(
                    state["protein"]["compartment_counts"][form][wid].get(comp, 0.0)
                ) + float(delta)

    assert state["protein"]["unfolded_counts"][mono_nonmig] == 0.0
    assert state["protein"]["unfolded_counts"][mono_chap] == 0.0
    mig_comp = _MONOMER_COMPARTMENTS[_MONOMERS.index(mono_mig)]
    assert state["protein"]["compartment_counts"]["processed_ii"][mono_mig][mig_comp] == 0.0
    assert state["protein"]["compartment_counts"]["folded"][mono_mig][mig_comp] == 1.0

    mass_after_da = mass_proj.compute(state).total_g * AVOGADRO
    drift_da = abs(mass_after_da - mass_before_da)
    assert drift_da < 1e-6, (
        f"Cohort-1 CellMassProjection drift across ProteinFolding = {drift_da:.6f} Da "
        f"(before={mass_before_da:.6f}, after={mass_after_da:.6f})"
    )

    # Also verify exact Dalton balance for all 5 active folding complexes directly from fixtures.
    pc_fx = loadmat(
        str(_REPO_ROOT / "data/karr_fixtures/per_process/ProteinComplex_flat.mat"),
        simplify_cells=True,
    )["data"]["fixture"]
    pc_mw = np.asarray(pc_fx["molecularWeights"], dtype=np.float64).reshape(-1)
    pc_nascent = np.asarray(pc_fx["nascentIndexs"], dtype=np.int64).reshape(-1) - 1
    pc_mature = np.asarray(pc_fx["matureIndexs"], dtype=np.int64).reshape(-1) - 1
    sub_mw = np.asarray(_PF_FX["substrateMolecularWeights"], dtype=np.float64).reshape(-1)
    for cidx in _ACTIVE_COMPLEX_INDICES:
        delta_mw = float(pc_mw[pc_mature[cidx]] - pc_mw[pc_nascent[cidx]])
        ion_mw = float(_PROSTHETIC[len(_MONOMERS) + cidx] @ sub_mw)
        assert abs(delta_mw - ion_mw) < 1e-6


def test_pm_35_path_capture_and_schema_immutability_relative_to_61a975ae() -> None:
    """Guardrail: schema.py SHA256 and Cohort-1 35-path PM capture must stay untouched."""
    schema_path = _REPO_ROOT / "scripts/l22_evidence/schema.py"
    actual_sha = hashlib.sha256(schema_path.read_bytes()).hexdigest()
    assert actual_sha == _SCHEMA_SHA256_AT_61A975AE, (
        f"scripts/l22_evidence/schema.py drifted from 61a975ae: {actual_sha}"
    )

    pm_sources = runner.capture_runtime_inputs("ProteinModification")
    pm_rel_paths = {
        Path(row["path"]).resolve().relative_to(_REPO_ROOT.resolve()).as_posix()
        for row in pm_sources
    }
    assert len(pm_sources) == 35
    assert pm_rel_paths == _PM_35_PATHS
    runner.verify_input_sources(pm_sources)

    pf_sources = runner.capture_runtime_inputs("ProteinFolding")
    pf_rel_paths = {
        Path(row["path"]).resolve().relative_to(_REPO_ROOT.resolve()).as_posix()
        for row in pf_sources
    }
    for required_rel in (
        "opencell/vivarium/karr_protein_folding.py",
        "opencell/vivarium/protein_state.py",
        "data/karr_fixtures/per_process/ProteinFolding_flat.mat",
        "data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat",
        "data/karr_fixtures/per_process/RibosomeAssembly_flat.mat",
        "data/karr_fixtures/per_process/ProteinTranslocation_flat.mat",
        "data/karr_fixtures/per_process/TerminalOrganelleAssembly_flat.mat",
    ):
        assert required_rel in pf_rel_paths, f"ProteinFolding capture missing {required_rel}"
    runner.verify_input_sources(pf_sources)


# ---------------------------------------------------------------------------
# 5. Design-A adapter compatibility with 7-channel ProteinFolding_100ticks.mat
# ---------------------------------------------------------------------------


def _unit_7ch_before() -> dict[str, np.ndarray]:
    before = {
        "substrates": np.zeros(len(_SUBSTRATES), dtype=np.float64),
        "enzymes": np.ones(len(_ENZYMES), dtype=np.float64),
        "boundEnzymes": np.zeros(len(_ENZYMES), dtype=np.float64),
        "unfoldedMonomers": np.zeros(len(_MONOMERS), dtype=np.float64),
        "unfoldedComplexs": np.zeros(len(_COMPLEXES), dtype=np.float64),
        "foldedMonomers": np.zeros(len(_FOLDED_MONOMERS), dtype=np.float64),
        "foldedComplexs": np.zeros(len(_FOLDED_COMPLEXES), dtype=np.float64),
    }
    for wid in _ENZYMES:
        if wid in _COMPLEXES:
            before["foldedComplexs"][_COMPLEXES.index(wid)] = 1.0
    return before


def _concat_4_forms(before: dict[str, np.ndarray]) -> np.ndarray:
    return np.concatenate([before[name] for name in _FORMS_7CH])


def test_design_a_required_keys_and_7_channel_formatter_contract() -> None:
    """Design-A adapter must require all 7 source channels and aggregate 1366-width form blocks."""
    before_keys, after_keys = runner._required_ensemble_keys("ProteinFolding")
    assert set(_BEFORE_7CH) <= set(before_keys), (
        f"_required_ensemble_keys before missing complex channels: "
        f"{sorted(set(_BEFORE_7CH) - set(before_keys))}"
    )
    assert set(_AFTER_7CH) <= set(after_keys), (
        f"_required_ensemble_keys after missing complex channels: "
        f"{sorted(set(_AFTER_7CH) - set(after_keys))}"
    )

    # Missing complex channel must fail closed (never backfill zeros).
    for missing_channel in ("unfoldedComplexs", "foldedComplexs"):
        incomplete = _unit_7ch_before()
        del incomplete[missing_channel]
        before_cube = {k: v[None, None, :] for k, v in incomplete.items()}
        after_cube = {k: np.zeros_like(v)[None, None, :] for k, v in incomplete.items()}
        with pytest.raises(ValueError, match=rf"ProteinFolding.*{missing_channel}"):
            runner._format_ensemble_channels(
                process_name="ProteinFolding",
                oracle_path=Path("UNIT-missing-complex"),
                seed_paths=[Path("UNIT-missing-complex")],
                before_channels=before_cube,
                after_channels=after_cube,
            )

    # Complete 7-channel bundle aggregates to [unfoldedMonomers; unfoldedComplexs; foldedMonomers; foldedComplexs].
    full = _unit_7ch_before()
    full["unfoldedMonomers"][_MONOMERS.index("MG_001_MONOMER")] = 1.0
    full["unfoldedComplexs"][_COMPLEXES.index("RIBOSOME_30S")] = 1.0
    formatted = runner._format_ensemble_channels(
        process_name="ProteinFolding",
        oracle_path=Path("UNIT-7ch"),
        seed_paths=[Path("UNIT-7ch")],
        before_channels={k: v[None, None, :] for k, v in full.items()},
        after_channels={k: np.zeros_like(v)[None, None, :] for k, v in full.items()},
    )
    expected_width = len(_MONOMERS) * 2 + len(_COMPLEXES) * 2
    assert expected_width == 1366
    assert formatted["before_monomers"].shape == (1, 1, expected_width)
    np.testing.assert_array_equal(formatted["before_monomers"][0, 0], _concat_4_forms(full))


def test_design_a_run_protein_folding_tick_7_channel_monomer_and_complex_projection() -> None:
    """_run_protein_folding_tick must fold monomers + complexes on 7-channel schema with zero ATP."""
    # Verify main-integrate 50-seed trace HDF5 schema when present on this host.
    if _MAIN_INTEGRATE_TRACES_ROOT.is_dir():
        trace_paths = sorted(
            _MAIN_INTEGRATE_TRACES_ROOT.glob("per_process_traces_v2*/ProteinFolding_100ticks.mat")
        )
        assert len(trace_paths) == 50, (
            f"expected 50 main-integrate ProteinFolding traces, got {len(trace_paths)}"
        )
        with h5py.File(trace_paths[0], "r") as handle:
            assert set(handle["states_before"].keys()) == set(_BEFORE_7CH)
            assert set(handle["states_after"].keys()) == set(_BEFORE_7CH)
            expected_widths = {
                "substrates": len(_SUBSTRATES),
                "enzymes": len(_ENZYMES),
                "boundEnzymes": len(_ENZYMES),
                "unfoldedMonomers": len(_MONOMERS),
                "foldedMonomers": len(_FOLDED_MONOMERS),
                "unfoldedComplexs": len(_COMPLEXES),
                "foldedComplexs": len(_FOLDED_COMPLEXES),
            }
            for chan, width in expected_widths.items():
                ds = handle["states_before"][chan]
                ref = ds[0, 0] if ds.ndim == 2 else ds[0]
                assert int(np.asarray(handle[ref]).size) == width

    before = _unit_7ch_before()
    mono_wid = "MG_005_MONOMER"  # chaperone-dependent -> also guards zero ATP consumption!
    ion_cmplx = "MG_038_TETRAMER"
    before["unfoldedMonomers"][_MONOMERS.index(mono_wid)] = 1.0
    before["foldedMonomers"][_MONOMERS.index(mono_wid)] = 1.0
    for cwid in ("RIBOSOME_30S", "RIBOSOME_50S", ion_cmplx):
        before["unfoldedComplexs"][_COMPLEXES.index(cwid)] = 1.0
        before["foldedComplexs"][_COMPLEXES.index(cwid)] = 1.0
    before["substrates"] = _PROSTHETIC[len(_MONOMERS) + _COMPLEXES.index(ion_cmplx)].astype(
        np.float64
    )
    before["substrates"][_ATP_IDX] = float(_SUBSTRATE_INIT[_ATP_WID])

    state = {
        "substrate_wids": list(_SUBSTRATES),
        "enzyme_wids": list(_ENZYMES),
        "monomer_wids": [*_MONOMERS, *_COMPLEXES, *_FOLDED_MONOMERS, *_FOLDED_COMPLEXES],
        "oracle_before_substrates": before["substrates"].copy(),
        "oracle_before_enzymes": before["enzymes"].copy(),
        "oracle_before_bound_enzymes": before["boundEnzymes"].copy(),
        "oracle_before_monomers": _concat_4_forms(before),
        "oracle_before_unfolded_complexs": before["unfoldedComplexs"].copy(),
        "oracle_before_folded_complexs": before["foldedComplexs"].copy(),
    }
    result = runner._run_protein_folding_tick(0, 0, state)
    actual_monomers = np.asarray(result["monomers"], dtype=np.float64)
    assert actual_monomers.shape == (len(_MONOMERS) * 2 + len(_COMPLEXES) * 2,)

    expected = deepcopy(before)
    expected["unfoldedMonomers"][_MONOMERS.index(mono_wid)] -= 1.0
    expected["foldedMonomers"][_MONOMERS.index(mono_wid)] += 1.0
    for cwid in ("RIBOSOME_30S", "RIBOSOME_50S", ion_cmplx):
        expected["unfoldedComplexs"][_COMPLEXES.index(cwid)] -= 1.0
        expected["foldedComplexs"][_COMPLEXES.index(cwid)] += 1.0
    np.testing.assert_array_equal(actual_monomers, _concat_4_forms(expected))

    expected_subs = np.zeros(len(_SUBSTRATES), dtype=np.float64)
    expected_subs[_ATP_IDX] = float(_SUBSTRATE_INIT[_ATP_WID])  # zero ATP consumed!
    np.testing.assert_array_equal(
        np.asarray(result["substrates"], dtype=np.float64),
        expected_subs,
    )
