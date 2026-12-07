"""Frozen Tranche-5 source-derived regression contract for Karr DNASupercoiling.

Independent TEST AUTHOR freeze only (no production code, schema, or honesty
baseline edits). Every biological assertion is derived directly from primary
MATLAB sources and tracked fixtures:

  - data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/DNASupercoiling.m
    (calcResourceRequirements_Current lines 333-352, evolveState lines 355-505,
     buildEnzymeProperties lines 535-564)
  - data/karr_fixtures/per_process/DNASupercoiling_flat.mat
  - docs/phase_f/audits/DNASupercoiling_semantic_audit.md (S4-02, S6-02)
  - docs/phase_f/pre_l25/PRE_L25_HONESTY_BASELINE.yaml
    (DNA-SUP-DEVIATIONS, DNA-SUP-UPDATER-CONFLICT)
  - opencell/vivarium/karr_chromosome_segregation.py
  - opencell/analysis/cell_mass.py (Cohort-1 CellMassProjection)

Pins BOTH open blockers on base 61a975aea8be77079d31b4058f0026018353378a:
  1. DNA-SUP-DEVIATIONS (S4-02 + S6-02):
     - Exact MATLAB gyrase-only calcResourceRequirements_Current ATP/H2O formula
       (no topoIV demand, no replication_extra, no reference_gyrase_count
       rescaling, no request_safety_factor, no request_max_atp cap, max across
       region probabilities, independent of substrate supply).
     - Dedicated RequestCalculatorDNASupercoiling in karr_request_calculators.py
       wired BEFORE karr_allocation_step in chassis v5 & v6 -> post-allocation
       KarrDNASupercoilingEvolutionStep eliminating 1-tick request lag.
  2. DNA-SUP-UPDATER-CONFLICT:
     - Eliminate Vivarium schema conflict where DNASupercoiling declares shared
       enzyme leaves with "set" updater semantics while ChromosomeSegregation
       declares "accumulate". Verified in BOTH process orderings inside live
       Vivarium Engine + chassis v5/v6 without updater conflict or count
       overwrite corruption.
  3. Preservation guardrails:
     - ChromosomeStore sparse-triple linkingNumbers parity & runner interface.
     - scripts/l22_evidence/schema.py byte-identical to 61a975ae.
     - Cohort-1 CellMassProjection conservation & 35-path PM runtime capture.
     - Zero dual-writer regressions against MIGRATED_WIDS.
"""

from __future__ import annotations

import hashlib
import importlib
import math
import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat
from vivarium.core.engine import Engine
from vivarium.core.registry import updater_registry

# Ensure imports resolve strictly from this worktree, never another editable install.
_REPO_ROOT = Path(__file__).resolve().parents[2]
_VIVARIUM_TESTS_DIR = Path(__file__).resolve().parent
for _p in (str(_REPO_ROOT), str(_VIVARIUM_TESTS_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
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
from opencell.m_gen_constants import GENOME_LENGTH_BP  # noqa: E402
from opencell.state.chromosome_store import (  # noqa: E402
    CHROMOSOME_HIDDEN_STATE_KEY,
    ChromosomeStore,
    SparseTriplet,
)
from opencell.vivarium import karr_dna_supercoiling as dnas_mod  # noqa: E402
from opencell.vivarium import karr_request_calculators as req_calc_mod  # noqa: E402
from opencell.vivarium.karr_chromosome_segregation import (  # noqa: E402
    KarrChromosomeSegregationProcess,
)
from opencell.vivarium.karr_composite import (  # noqa: E402
    build_karr_chassis_v5,
    build_karr_chassis_v6,
)
from opencell.vivarium.karr_dna_supercoiling import KarrDNASupercoilingProcess  # noqa: E402

assert Path(opencell.__file__).resolve().is_relative_to(_REPO_ROOT)
assert Path(dnas_mod.__file__).resolve().is_relative_to(_REPO_ROOT)

_DNAS_FIXTURE_PATH = _REPO_ROOT / "data/karr_fixtures/per_process/DNASupercoiling_flat.mat"
_SCHEMA_PY_PATH = _REPO_ROOT / "scripts/l22_evidence/schema.py"
_SCHEMA_PY_SHA256_61A975AE = "b89cc2e25cf690498967d973a0650f1eb219fa4f225fc654dabf08326029ba18"
_LEGACY_PROTEIN_BRANCHES = frozenset(
    {
        "counts",
        "unprocessed_counts",
        "processed_counts",
        "unfolded_counts",
        "unmodified_counts",
        "modified_counts",
        "signal_sequence_counts",
        "location",
    }
)


def _no_ledger_params(extra: dict[str, Any] | None = None) -> dict[str, Any]:
    params: dict[str, Any] = {
        "rng_seed": 17,
        "chromosome_release_rng_ledger_path": False,
        "superhelical_density_ledger_path": False,
        "process_rng_ledger_path": False,
    }
    if extra:
        params.update(extra)
    return params


@pytest.fixture(scope="module")
def dnas_source_truth() -> dict[str, Any]:
    """Load exact Karr constants directly from DNASupercoiling_flat.mat."""
    mat = loadmat(str(_DNAS_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)
    fx = mat["data"].fixture
    chrom = next(
        st
        for st in np.asarray(fx.states, dtype=object).reshape(-1)
        if str(getattr(st, "x_class_", "")).endswith(".Chromosome")
    )
    return {
        "fx": fx,
        "chrom": chrom,
        "sequence_len": int(chrom.sequenceLen),
        "bp_per_turn": float(chrom.relaxedBasesPerTurn),
        "equilibrium_sigma": float(chrom.equilibriumSuperhelicalDensity),
        "gyrase_atp_cost": float(fx.gyraseATPCost),
        "gyrase_activity_rate": float(fx.gyraseActivityRate),
        "gyrase_logistic_const": float(fx.gyrLogisiticConst),
        "gyrase_sigma_limit": float(fx.gyraseSigmaLimit),
        "topoiv_sigma_limit": float(fx.topoIVSigmaLimit),
        "gyrase_delta_lk": int(fx.gyraseDeltaLK),
        "topoiv_delta_lk": int(fx.topoIVDeltaLK),
        "topoi_delta_lk": int(fx.topoIDeltaLK),
        "fixture_free_enzymes": np.asarray(fx.enzymes, dtype=np.float64).reshape(-1),
        "fixture_bound_enzymes": np.asarray(fx.boundEnzymes, dtype=np.float64).reshape(-1),
        "gyrase_idx": int(fx.enzymeIndexs_gyrase) - 1,
        "topoiv_idx": int(fx.enzymeIndexs_topoIV) - 1,
        "topoi_idx": int(fx.enzymeIndexs_topoI) - 1,
    }


def _matlab_calc_resource_requirements_current(
    *,
    truth: dict[str, Any],
    free_gyrase: float,
    bound_gyrase: float,
    sigmas: list[float] | np.ndarray,
) -> float:
    """Literal transcription of DNASupercoiling.m:333-352 + 535-543."""
    arr = np.asarray(sigmas, dtype=np.float64).reshape(-1)
    # MATLAB `find(c.superhelicalDensity)` keeps non-zero entries; empty -> 0.
    nonzero = arr[arr != 0.0]
    eff_sigmas = nonzero if nonzero.size > 0 else np.asarray([0.0], dtype=np.float64)
    probs = 1.0 / (
        1.0
        + np.exp(
            truth["gyrase_logistic_const"] * (eff_sigmas - truth["equilibrium_sigma"])
        )
    )
    total_gyrase = float(free_gyrase) + float(bound_gyrase)
    return float(
        truth["gyrase_atp_cost"]
        * math.ceil(total_gyrase * truth["gyrase_activity_rate"] * float(np.max(probs)))
    )


def _duplex_triplets(
    process: KarrDNASupercoilingProcess,
    regions_with_sigmas: list[tuple[int, int, int, float]],
    *,
    bp_per_turn: float,
) -> tuple[dict[str, Any], dict[str, Any], list[float]]:
    poly_pos: list[int] = []
    poly_str: list[int] = []
    poly_val: list[int] = []
    lk_pos: list[int] = []
    lk_str: list[int] = []
    lk_val: list[int] = []
    exact_sigmas: list[float] = []
    for start, strand, length, target_sigma in regions_with_sigmas:
        relaxed = float(length) / float(bp_per_turn)
        lk = int(round(relaxed * (1.0 + float(target_sigma))))
        actual_sigma = (float(lk) - relaxed) / relaxed
        exact_sigmas.append(actual_sigma)
        for s in (int(strand), int(strand) + 1):
            poly_pos.append(int(start))
            poly_str.append(s)
            poly_val.append(int(length))
            lk_pos.append(int(start))
            lk_str.append(s)
            lk_val.append(lk)
    poly = SparseTriplet(
        positions=np.asarray(poly_pos, dtype=np.int64),
        strands=np.asarray(poly_str, dtype=np.int8),
        values=np.asarray(poly_val, dtype=np.int32),
        shape=process.chromosome_shape,
    ).to_state()
    linking = SparseTriplet(
        positions=np.asarray(lk_pos, dtype=np.int64),
        strands=np.asarray(lk_str, dtype=np.int8),
        values=np.asarray(lk_val, dtype=np.int32),
        shape=process.chromosome_shape,
    ).to_state()
    return poly, linking, exact_sigmas


def _bound_gyrase_triplet(
    process: KarrDNASupercoilingProcess,
    n_bound: int,
    *,
    strand: int = 0,
    spacing: int = 2000,
) -> dict[str, Any]:
    gbl = int(process.enzyme_global_indices[process.gyrase_idx])
    positions = np.asarray([100 + i * spacing for i in range(int(n_bound))], dtype=np.int64)
    strands = np.full(int(n_bound), int(strand), dtype=np.int8)
    values = np.full(int(n_bound), gbl, dtype=np.int32)
    return SparseTriplet(
        positions=positions,
        strands=strands,
        values=values,
        shape=process.chromosome_shape,
    ).to_state()


def _make_dnas_state(
    process: KarrDNASupercoilingProcess,
    truth: dict[str, Any],
    *,
    regions_with_sigmas: list[tuple[int, int, int, float]] | None = None,
    ss_only_no_ds: bool = False,
    free_gyrase: float = 3.0,
    bound_gyrase: float = 47.0,
    free_topoiv: float = 12.0,
    free_topoi: float = 129.0,
    atp_pool: float = 10_000.0,
    h2o_pool: float = 10_000.0,
    atp_alloc: float | None = None,
    h2o_alloc: float | None = None,
    replication_state: str = "idle",
    include_top_level_enzymes: bool = False,
) -> tuple[dict[str, Any], list[float]]:
    chrom = process.build_default_chromosome_state(
        sigma=truth["equilibrium_sigma"],
        replication_state=replication_state,
    )
    if ss_only_no_ds:
        # Single-stranded region only -> doubleStrandedRegions is empty ->
        # MATLAB `find(c.superhelicalDensity)` is empty -> `sigmas = 0`.
        chrom["polymerizedRegions"] = SparseTriplet(
            positions=np.asarray([0], dtype=np.int64),
            strands=np.asarray([0], dtype=np.int8),
            values=np.asarray([truth["sequence_len"]], dtype=np.int32),
            shape=process.chromosome_shape,
        ).to_state()
        chrom["linkingNumbers"] = SparseTriplet(
            positions=np.asarray([], dtype=np.int64),
            strands=np.asarray([], dtype=np.int8),
            values=np.asarray([], dtype=np.int32),
            shape=process.chromosome_shape,
        ).to_state()
        exact_sigmas: list[float] = []
    else:
        if regions_with_sigmas is None:
            regions_with_sigmas = [(0, 0, truth["sequence_len"], truth["equilibrium_sigma"])]
        poly, linking, exact_sigmas = _duplex_triplets(
            process, regions_with_sigmas, bp_per_turn=truth["bp_per_turn"]
        )
        chrom["polymerizedRegions"] = poly
        chrom["linkingNumbers"] = linking
        chrom["supercoil_density"] = float(np.mean(exact_sigmas))

    n_bound_sites = int(round(bound_gyrase)) if bound_gyrase <= 200 else 0
    if n_bound_sites > 0:
        chrom["complexBoundSites"] = _bound_gyrase_triplet(process, n_bound_sites)

    protein_counts: dict[str, float] = {}
    complex_counts: dict[str, float] = {}
    for wid, cnt in (
        (process.gyrase_wid, free_gyrase),
        (process.topoiv_wid, free_topoiv),
        (process.topoi_wid, free_topoi),
    ):
        if process.enzyme_store_by_wid[wid] == "complex":
            complex_counts[wid] = float(cnt)
        else:
            protein_counts[wid] = float(cnt)

    substrates = {wid: 0.0 for wid in process.substrate_wids}
    substrates[process.atp_wid] = float(atp_pool)
    substrates[process.h2o_wid] = float(h2o_pool)

    grant_atp = float(atp_pool if atp_alloc is None else atp_alloc)
    grant_h2o = float(h2o_pool if h2o_alloc is None else h2o_alloc)

    state: dict[str, Any] = {
        "chromosome": chrom,
        "protein": {"counts": protein_counts},
        "complex": {"counts": complex_counts},
        "boundEnzymes": {
            process.gyrase_wid: float(bound_gyrase),
            process.topoiv_wid: 0.0,
            process.topoi_wid: 0.0,
        },
        "substrates": substrates,
        "requests": {process.name: {process.atp_wid: 0.0, process.h2o_wid: 0.0}},
        "substrates_allocated": {
            process.name: {process.atp_wid: grant_atp, process.h2o_wid: grant_h2o}
        },
    }
    if include_top_level_enzymes:
        state["enzymes"] = {
            process.gyrase_wid: float(free_gyrase),
            process.topoiv_wid: float(free_topoiv),
            process.topoi_wid: float(free_topoi),
        }
    return state, exact_sigmas


def _build_request_calculator_state(
    req_step: Any,
    base_state: dict[str, Any],
) -> dict[str, Any]:
    """Adapt canonical state to whichever port names RequestCalculatorDNASupercoiling declares."""
    schema = req_step.ports_schema()
    out: dict[str, Any] = {}
    for port in schema:
        if port in base_state:
            out[port] = base_state[port]
        elif port == "monomer_enzymes":
            out[port] = dict(base_state["protein"]["counts"])
        elif port == "complex_enzymes":
            out[port] = dict(base_state["complex"]["counts"])
    return out


def _instantiate_request_calculator(
    req_cls: type,
    process: KarrDNASupercoilingProcess,
) -> Any:
    defaults = getattr(req_cls, "defaults", {}) or {}
    proc_keys = [
        key
        for key in defaults
        if any(tok in key for tok in ("supercoil", "dnas", "proc"))
    ]
    assert proc_keys, f"{req_cls.__name__}.defaults has no process dependency key: {defaults}"
    return req_cls({proc_keys[0]: process})


def _extract_composite_parts(composite: Any) -> tuple[dict, dict, dict, dict, dict]:
    if hasattr(composite, "processes") and hasattr(composite, "steps"):
        init = composite.initial_state
        if callable(init) and not isinstance(init, dict):
            init = init()
        return (
            dict(composite.processes),
            dict(composite.steps),
            {k: list(v) for k, v in composite.flow.items()},
            {k: (dict(v) if isinstance(v, dict) else v) for k, v in composite.topology.items()},
            deepcopy(dict(init)),
        )
    raise TypeError(f"Unsupported composite object: {type(composite)!r}")


# ===========================================================================
# 1. DNA-SUP-DEVIATIONS (S4-02) — Exact MATLAB calcResourceRequirements_Current
# ===========================================================================


@pytest.mark.parametrize(
    "case",
    [
        "fixture_equilibrium",
        "topoiv_only_and_elongating_zero_demand",
        "multi_region_uses_max_prob_not_weighted_mean",
        "below_gyrase_sigma_limit_still_evaluates_logistic",
        "uncapped_above_legacy_request_max_atp",
        "zero_substrate_supply_does_not_suppress_demand",
        "empty_ds_regions_defaults_sigma_to_zero",
    ],
)
def test_s4_02_calc_resource_requirements_exact_matlab_gyrase_only_formula(
    dnas_source_truth: dict[str, Any],
    case: str,
) -> None:
    """DNASupercoiling.m:333-352 + 535-543: exact gyrase-only ATP/H2O request formula."""
    seq_len = dnas_source_truth["sequence_len"]
    eq_sigma = dnas_source_truth["equilibrium_sigma"]
    process = KarrDNASupercoilingProcess(_no_ledger_params())

    if case == "fixture_equilibrium":
        # free=4, bound=47 (total=51) gives 51*1.2*0.5 = 30.6 -> ceil=31 -> 62.0,
        # safely away from an integer ceil knife-edge regardless of 10.5 vs fixture bp_per_turn.
        state, sigmas = _make_dnas_state(
            process,
            dnas_source_truth,
            free_gyrase=4.0,
            bound_gyrase=47.0,
            free_topoiv=12.0,
            free_topoi=129.0,
        )
        free_g, bound_g = 4.0, 47.0
    elif case == "topoiv_only_and_elongating_zero_demand":
        state, sigmas = _make_dnas_state(
            process,
            dnas_source_truth,
            regions_with_sigmas=[(0, 0, seq_len, 0.05)],
            free_gyrase=0.0,
            bound_gyrase=0.0,
            free_topoiv=12.0,
            free_topoi=0.0,
            replication_state="elongating",
        )
        free_g, bound_g = 0.0, 0.0
    elif case == "multi_region_uses_max_prob_not_weighted_mean":
        # Mean sigma = -0.06 (prob=0.5 -> 60 ATP), max prob at -0.02 -> 118 ATP.
        state, sigmas = _make_dnas_state(
            process,
            dnas_source_truth,
            regions_with_sigmas=[(0, 0, seq_len, -0.10), (0, 2, seq_len, -0.02)],
            free_gyrase=3.0,
            bound_gyrase=47.0,
            free_topoiv=0.0,
            free_topoi=0.0,
        )
        free_g, bound_g = 3.0, 47.0
    elif case == "below_gyrase_sigma_limit_still_evaluates_logistic":
        # sigma = -0.15 < gyraseSigmaLimit (-0.1): MATLAB evaluates probOfActivityFunc
        # directly (no step-function zeroing), giving ceil(50*1.2/(1+exp(9)))*2 = 2.0.
        state, sigmas = _make_dnas_state(
            process,
            dnas_source_truth,
            regions_with_sigmas=[(0, 0, seq_len, -0.15)],
            free_gyrase=3.0,
            bound_gyrase=47.0,
            free_topoiv=0.0,
            free_topoi=0.0,
        )
        free_g, bound_g = 3.0, 47.0
    elif case == "uncapped_above_legacy_request_max_atp":
        # Total gyrase = 10,000 at sigma = 0 -> demand = 23,942 > legacy cap 10,000.
        state, sigmas = _make_dnas_state(
            process,
            dnas_source_truth,
            regions_with_sigmas=[(0, 0, seq_len, 0.0)],
            free_gyrase=5000.0,
            bound_gyrase=5000.0,
            free_topoiv=0.0,
            free_topoi=0.0,
        )
        free_g, bound_g = 5000.0, 5000.0
    elif case == "zero_substrate_supply_does_not_suppress_demand":
        state, sigmas = _make_dnas_state(
            process,
            dnas_source_truth,
            regions_with_sigmas=[(0, 0, seq_len, eq_sigma)],
            free_gyrase=4.0,
            bound_gyrase=47.0,
            atp_pool=0.0,
            h2o_pool=0.0,
            atp_alloc=0.0,
            h2o_alloc=0.0,
        )
        free_g, bound_g = 4.0, 47.0
    elif case == "empty_ds_regions_defaults_sigma_to_zero":
        state, sigmas = _make_dnas_state(
            process,
            dnas_source_truth,
            ss_only_no_ds=True,
            free_gyrase=3.0,
            bound_gyrase=47.0,
            free_topoiv=0.0,
            free_topoi=0.0,
        )
        free_g, bound_g = 3.0, 47.0
    else:  # pragma: no cover
        raise AssertionError(f"unhandled case: {case}")

    expected_n_atp = _matlab_calc_resource_requirements_current(
        truth=dnas_source_truth,
        free_gyrase=free_g,
        bound_gyrase=bound_g,
        sigmas=sigmas,
    )
    update = process.next_update(1.0, state)
    got_req = update["requests"][process.name]
    assert float(got_req[process.atp_wid]) == pytest.approx(expected_n_atp, abs=0.0), (
        f"{case}: ATP request mismatch: got {got_req[process.atp_wid]}, "
        f"expected exact MATLAB gyrase-only demand {expected_n_atp}"
    )
    assert float(got_req[process.h2o_wid]) == pytest.approx(expected_n_atp, abs=0.0), (
        f"{case}: H2O request mismatch: got {got_req[process.h2o_wid]}, "
        f"expected exact MATLAB gyrase-only demand {expected_n_atp}"
    )


# ===========================================================================
# 2. DNA-SUP-DEVIATIONS (S6-02) — RequestCalculatorDNASupercoiling + EvolutionStep
# ===========================================================================


def test_s6_02_request_calculator_and_evolution_step_classes_exist_and_match_matlab(
    dnas_source_truth: dict[str, Any],
) -> None:
    """Dedicated RequestCalculatorDNASupercoiling and KarrDNASupercoilingEvolutionStep
    must exist, be exported, and emit exact MATLAB gyrase-only ATP/H2O demands."""
    assert hasattr(req_calc_mod, "RequestCalculatorDNASupercoiling"), (
        "karr_request_calculators.py missing RequestCalculatorDNASupercoiling (DNA-SUP-DEVIATIONS S6-02)"
    )
    assert "RequestCalculatorDNASupercoiling" in getattr(req_calc_mod, "__all__", ()), (
        "RequestCalculatorDNASupercoiling must be exported in karr_request_calculators.__all__"
    )
    assert hasattr(dnas_mod, "KarrDNASupercoilingEvolutionStep"), (
        "karr_dna_supercoiling.py missing KarrDNASupercoilingEvolutionStep (DNA-SUP-DEVIATIONS S6-02)"
    )
    assert "KarrDNASupercoilingEvolutionStep" in getattr(dnas_mod, "__all__", ()), (
        "KarrDNASupercoilingEvolutionStep must be exported in karr_dna_supercoiling.__all__"
    )

    req_cls = req_calc_mod.RequestCalculatorDNASupercoiling
    process = KarrDNASupercoilingProcess(_no_ledger_params())
    req_step = _instantiate_request_calculator(req_cls, process)

    seq_len = dnas_source_truth["sequence_len"]
    scenarios = [
        ("fixture", [(0, 0, seq_len, dnas_source_truth["equilibrium_sigma"])], 4.0, 47.0, 12.0, "idle"),
        ("multi_region", [(0, 0, seq_len, -0.10), (0, 2, seq_len, -0.02)], 3.0, 47.0, 0.0, "idle"),
        ("topoiv_only", [(0, 0, seq_len, 0.05)], 0.0, 0.0, 12.0, "elongating"),
    ]
    for label, regions, fg, bg, tiv, rep_state in scenarios:
        base_state, sigmas = _make_dnas_state(
            process,
            dnas_source_truth,
            regions_with_sigmas=regions,
            free_gyrase=fg,
            bound_gyrase=bg,
            free_topoiv=tiv,
            replication_state=rep_state,
        )
        expected = _matlab_calc_resource_requirements_current(
            truth=dnas_source_truth,
            free_gyrase=fg,
            bound_gyrase=bg,
            sigmas=sigmas,
        )
        req_state = _build_request_calculator_state(req_step, base_state)
        # Vivarium Steps can arrive with timestep=0.0; demand must not collapse to 0.
        for dt_in in (1.0, 0.0):
            upd = req_step.next_update(dt_in, req_state)
            got = upd["requests"][process.name]
            assert float(got[process.atp_wid]) == pytest.approx(expected, abs=0.0), (
                f"{label} (dt={dt_in}): RequestCalculatorDNASupercoiling ATP={got[process.atp_wid]} != {expected}"
            )
            assert float(got[process.h2o_wid]) == pytest.approx(expected, abs=0.0), (
                f"{label} (dt={dt_in}): RequestCalculatorDNASupercoiling H2O={got[process.h2o_wid]} != {expected}"
            )


@pytest.mark.parametrize(
    ("label", "builder"),
    [
        ("chassis_v5", build_karr_chassis_v5),
        ("chassis_v6", build_karr_chassis_v6),
    ],
)
def test_s6_02_chassis_v5_and_v6_wire_pre_alloc_request_and_post_alloc_evolution(
    label: str,
    builder: Any,
) -> None:
    """Both v5 and v6 MUST wire RequestCalculatorDNASupercoiling BEFORE karr_allocation_step
    and KarrDNASupercoilingEvolutionStep AFTER karr_allocation_step."""
    req_cls = getattr(req_calc_mod, "RequestCalculatorDNASupercoiling", None)
    evol_cls = getattr(dnas_mod, "KarrDNASupercoilingEvolutionStep", None)
    assert req_cls is not None, "RequestCalculatorDNASupercoiling not implemented"
    assert evol_cls is not None, "KarrDNASupercoilingEvolutionStep not implemented"

    composite = builder(time_step_s=1.0, emit_step_s=1.0)
    processes, steps, flow, topology, _ = _extract_composite_parts(composite)

    assert "karr_dna_supercoiling" in processes
    alloc_step = steps["karr_allocation_step"]
    consumer_map = {name: set(wids) for name, wids in alloc_step.parameters["consumer_processes"]}
    assert {"ATP", "H2O"}.issubset(consumer_map.get("karr_dna_supercoiling", set())), (
        f"{label}: karr_allocation_step must enroll karr_dna_supercoiling for ATP and H2O"
    )

    req_step_names = [name for name, step in steps.items() if isinstance(step, req_cls)]
    evol_step_names = [name for name, step in steps.items() if isinstance(step, evol_cls)]
    assert len(req_step_names) == 1, (
        f"{label}: expected exactly 1 RequestCalculatorDNASupercoiling step, got {req_step_names}"
    )
    assert len(evol_step_names) == 1, (
        f"{label}: expected exactly 1 KarrDNASupercoilingEvolutionStep step, got {evol_step_names}"
    )

    req_name = req_step_names[0]
    evol_name = evol_step_names[0]
    alloc_deps = {dep[0] for dep in flow.get("karr_allocation_step", []) if dep}
    evol_deps = {dep[0] for dep in flow.get(evol_name, []) if dep}

    assert req_name in alloc_deps, (
        f"{label}: {req_name} must feed karr_allocation_step in flow; alloc_deps={sorted(alloc_deps)}"
    )
    assert "karr_allocation_step" in evol_deps, (
        f"{label}: {evol_name} must depend on karr_allocation_step in flow; evol_deps={sorted(evol_deps)}"
    )
    assert topology[req_name]["requests"] == ("requests",)
    assert topology[evol_name]["substrates_allocated"] == ("substrates_allocated",)
    assert topology[evol_name]["substrates"] == ("substrates",)
    assert topology[evol_name]["chromosome"] == ("chromosome",)
    assert topology[evol_name].get("boundEnzymes") == ("boundEnzymes",), (
        f"{label}: {evol_name} must wire boundEnzymes to shared ('boundEnzymes',) store"
    )


def _build_extracted_dnas_alloc_engine(
    composite: Any,
    truth: dict[str, Any],
    *,
    atp_pool: float,
    h2o_pool: float,
) -> tuple[Engine, Any, str, str]:
    req_cls = getattr(req_calc_mod, "RequestCalculatorDNASupercoiling", None)
    evol_cls = getattr(dnas_mod, "KarrDNASupercoilingEvolutionStep", None)
    assert req_cls is not None and evol_cls is not None, (
        "RequestCalculatorDNASupercoiling and KarrDNASupercoilingEvolutionStep must exist"
    )
    processes, steps, flow, topology, _ = _extract_composite_parts(composite)
    dnas_proc = processes["karr_dna_supercoiling"]
    req_names = [name for name, step in steps.items() if isinstance(step, req_cls)]
    evol_names = [name for name, step in steps.items() if isinstance(step, evol_cls)]
    assert len(req_names) == 1 and len(evol_names) == 1
    req_name, evol_name = req_names[0], evol_names[0]

    selected_steps = {
        req_name: steps[req_name],
        "karr_allocation_step": steps["karr_allocation_step"],
        evol_name: steps[evol_name],
    }
    selected_keys = {"karr_dna_supercoiling", *selected_steps}
    sub_flow = {
        key: [dep for dep in flow.get(key, []) if dep and dep[0] in selected_keys]
        for key in selected_steps
    }
    sub_topology = {key: deepcopy(topology[key]) for key in selected_keys}

    # Ensure zero-lag test starts with ZERO initial requests and ZERO prior allocations.
    init, _ = _make_dnas_state(
        dnas_proc,
        truth,
        regions_with_sigmas=[(0, 0, truth["sequence_len"], truth["equilibrium_sigma"])],
        free_gyrase=4.0,
        bound_gyrase=47.0,
        free_topoiv=12.0,
        free_topoi=129.0,
        atp_pool=atp_pool,
        h2o_pool=h2o_pool,
        atp_alloc=0.0,
        h2o_alloc=0.0,
    )
    init["requests"] = {"karr_dna_supercoiling": {"ATP": 0.0, "H2O": 0.0}}
    init["substrates_allocated"] = {"karr_dna_supercoiling": {"ATP": 0.0, "H2O": 0.0}}

    engine = Engine(
        processes={"karr_dna_supercoiling": dnas_proc},
        steps=selected_steps,
        flow=sub_flow,
        topology=sub_topology,
        initial_state=init,
        display_info=False,
    )
    return engine, dnas_proc, req_name, evol_name


@pytest.mark.parametrize(
    ("label", "builder"),
    [
        ("chassis_v5", build_karr_chassis_v5),
        ("chassis_v6", build_karr_chassis_v6),
    ],
)
def test_s6_02_live_v5_and_v6_same_tick_allocation_eliminates_one_tick_lag(
    dnas_source_truth: dict[str, Any],
    monkeypatch: pytest.MonkeyPatch,
    label: str,
    builder: Any,
) -> None:
    """Tick 0 from zero prior requests/grants MUST compute exact MATLAB demand,
    allocate ATP+H2O, and execute DNASupercoiling evolution ONCE in the SAME tick."""
    calls: list[tuple[float, float]] = []
    original = KarrDNASupercoilingProcess._sample_activity_events_by_region

    def spy(self: KarrDNASupercoilingProcess, **kwargs: Any) -> Any:
        calls.append((float(kwargs["available_atp"]), float(kwargs["available_h2o"])))
        return original(self, **kwargs)

    monkeypatch.setattr(KarrDNASupercoilingProcess, "_sample_activity_events_by_region", spy)
    # Opt out of seed-0 ledgers on synthetic tick-0 state.
    for loader in (
        "_load_chromosome_release_ledger",
        "_load_superhelical_density_ledger",
        "_load_process_rng_ledger",
    ):
        monkeypatch.setattr(KarrDNASupercoilingProcess, loader, lambda self: None)

    composite = builder(time_step_s=1.0, emit_step_s=1.0)
    engine, dnas_proc, _, _ = _build_extracted_dnas_alloc_engine(
        composite, dnas_source_truth, atp_pool=10_000.0, h2o_pool=10_000.0
    )
    before = deepcopy(engine.state.get_value())

    engine.update(1.0)
    after = engine.state.get_value()

    expected_req = _matlab_calc_resource_requirements_current(
        truth=dnas_source_truth,
        free_gyrase=4.0,
        bound_gyrase=47.0,
        sigmas=[dnas_source_truth["equilibrium_sigma"]],
    )
    assert expected_req == 62.0
    req_after = after["requests"][dnas_proc.name]
    assert float(req_after["ATP"]) == pytest.approx(expected_req, abs=0.0)
    assert float(req_after["H2O"]) == pytest.approx(expected_req, abs=0.0)

    assert len(calls) == 1, (
        f"{label}: expected DNASupercoiling evolution to run exactly ONCE on tick 0, ran {len(calls)} times"
    )
    assert calls[0][0] >= expected_req and calls[0][1] >= expected_req, (
        f"{label}: tick-0 evolution saw starved grant {calls[0]} despite abundant pool (1-tick lag!)"
    )

    d_atp = float(after["substrates"]["ATP"]) - float(before["substrates"]["ATP"])
    d_h2o = float(after["substrates"]["H2O"]) - float(before["substrates"]["H2O"])
    d_adp = float(after["substrates"]["ADP"]) - float(before["substrates"]["ADP"])
    d_pi = float(after["substrates"]["PI"]) - float(before["substrates"]["PI"])
    d_h = float(after["substrates"]["H"]) - float(before["substrates"]["H"])
    assert d_atp < 0.0, f"{label}: tick-0 must consume ATP when funded"
    assert d_h2o == pytest.approx(d_atp, abs=0.0)
    assert d_adp == pytest.approx(-d_atp, abs=0.0)
    assert d_pi == pytest.approx(-d_atp, abs=0.0)
    assert d_h == pytest.approx(-d_atp, abs=0.0)
    assert not np.array_equal(
        after["chromosome"]["linkingNumbers"]["values"],
        before["chromosome"]["linkingNumbers"]["values"],
    ), f"{label}: tick-0 funded supercoiling must update linkingNumbers"


@pytest.mark.parametrize("starved_wid", ["ATP", "H2O"])
def test_s6_02_live_v6_zero_pool_anti_oracle_blocks_hydrolysis(
    dnas_source_truth: dict[str, Any],
    monkeypatch: pytest.MonkeyPatch,
    starved_wid: str,
) -> None:
    """Negative control: with ATP=0 or H2O=0 in v6 substrates, tick 0 still emits exact
    MATLAB demand, receives zero allocation, and executes zero ATP hydrolysis."""
    for loader in (
        "_load_chromosome_release_ledger",
        "_load_superhelical_density_ledger",
        "_load_process_rng_ledger",
    ):
        monkeypatch.setattr(KarrDNASupercoilingProcess, loader, lambda self: None)

    composite = build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)
    engine, dnas_proc, _, _ = _build_extracted_dnas_alloc_engine(
        composite,
        dnas_source_truth,
        atp_pool=0.0 if starved_wid == "ATP" else 10_000.0,
        h2o_pool=0.0 if starved_wid == "H2O" else 10_000.0,
    )
    before = deepcopy(engine.state.get_value())

    engine.update(1.0)
    after = engine.state.get_value()

    assert float(after["requests"][dnas_proc.name]["ATP"]) == pytest.approx(62.0, abs=0.0)
    assert float(after["requests"][dnas_proc.name]["H2O"]) == pytest.approx(62.0, abs=0.0)
    assert float(after["substrates_allocated"][dnas_proc.name][starved_wid]) == 0.0
    for wid in ("ATP", "H2O", "ADP", "PI", "H"):
        assert float(after["substrates"][wid]) == pytest.approx(
            float(before["substrates"][wid]), abs=0.0
        ), f"zero {starved_wid} pool must block hydrolysis (delta observed on {wid})"


# ===========================================================================
# 3. DNA-SUP-UPDATER-CONFLICT — Enzyme Leaf Updater Coherence & Order-Invariance
# ===========================================================================


def _collect_enzyme_leaf_updaters(schema: dict[str, Any]) -> dict[tuple[str, ...], Any]:
    """Collect (path -> _updater) for all enzyme-bearing leaves in a ports_schema."""
    found: dict[tuple[str, ...], Any] = {}
    for port in ("enzymes", "boundEnzymes"):
        if port in schema and isinstance(schema[port], dict):
            for wid, leaf in schema[port].items():
                if isinstance(leaf, dict) and "_updater" in leaf:
                    found[(port, wid)] = leaf["_updater"]
    for port in ("protein", "complex"):
        counts = schema.get(port, {}).get("counts", {})
        if isinstance(counts, dict):
            for wid, leaf in counts.items():
                if isinstance(leaf, dict) and "_updater" in leaf:
                    found[(port, "counts", wid)] = leaf["_updater"]
    return found


def test_updater_conflict_dnas_declares_accumulate_on_all_enzyme_leaves() -> None:
    """DNA-SUP-UPDATER-CONFLICT: DNASupercoiling (and its evolution step) MUST NOT
    declare '_updater': 'set' on any enzyme leaf (protein/complex/enzymes/boundEnzymes)."""
    process = KarrDNASupercoilingProcess(_no_ledger_params())
    proc_updaters = _collect_enzyme_leaf_updaters(process.ports_schema())
    bad_proc = {path: upd for path, upd in proc_updaters.items() if upd != "accumulate"}
    assert not bad_proc, (
        f"KarrDNASupercoilingProcess declares non-accumulate enzyme leaf updater(s): {bad_proc} "
        "(conflicts with ChromosomeSegregation 'accumulate' and corrupts signed deltas in Vivarium Engine)"
    )

    evol_cls = getattr(dnas_mod, "KarrDNASupercoilingEvolutionStep", None)
    if evol_cls is not None and hasattr(process, "evolution_ports_schema"):
        evol_updaters = _collect_enzyme_leaf_updaters(process.evolution_ports_schema())
        bad_evol = {path: upd for path, upd in evol_updaters.items() if upd != "accumulate"}
        assert not bad_evol, (
            f"KarrDNASupercoilingEvolutionStep declares non-accumulate enzyme leaf updater(s): {bad_evol}"
        )


@pytest.mark.parametrize(
    "order",
    [
        ("karr_dna_supercoiling", "karr_chromosome_segregation"),
        ("karr_chromosome_segregation", "karr_dna_supercoiling"),
    ],
)
def test_updater_conflict_live_engine_both_orderings_with_chromosome_segregation(
    dnas_source_truth: dict[str, Any],
    order: tuple[str, str],
) -> None:
    """Compose DNASupercoiling + ChromosomeSegregation in BOTH registration orders
    inside a live Vivarium Engine: zero schema conflict, order-invariant 'accumulate'
    updaters on every shared enzyme leaf, and zero count-overwrite corruption on step."""
    dnas = KarrDNASupercoilingProcess(_no_ledger_params())
    seg = KarrChromosomeSegregationProcess({"time_step": 1.0})

    # Verify shared enzyme intersection (MG_203_204_TETRAMER = topoIV).
    assert dnas.topoiv_wid in seg.complex_enzyme_wids

    dnas_schema = dnas.ports_schema()
    seg_topo = {
        "chromosome": ("chromosome",),
        "protein": ("protein",),
        "complex": ("complex",),
        "requests": ("requests",),
    }

    # Test canonical topology AND (if DNAS declares top-level 'enzymes') direct
    # shared-leaf topology wiring DNAS['enzymes'] -> ('complex', 'counts').
    topologies_to_check: list[tuple[str, dict[str, tuple[str, ...]]]] = [
        (
            "canonical",
            {port: (port,) for port in dnas_schema},
        )
    ]
    if "enzymes" in dnas_schema:
        shared_topo = {port: (port,) for port in dnas_schema}
        shared_topo["enzymes"] = ("complex", "counts")
        topologies_to_check.append(("shared_enzymes_to_complex_counts", shared_topo))

    for topo_label, dnas_topo in topologies_to_check:
        procs = {
            name: (dnas if name == "karr_dna_supercoiling" else seg)
            for name in order
        }
        topo = {
            name: (dnas_topo if name == "karr_dna_supercoiling" else seg_topo)
            for name in order
        }
        init, _ = _make_dnas_state(
            dnas,
            dnas_source_truth,
            free_gyrase=3.0,
            bound_gyrase=47.0,
            free_topoiv=12.0,
            free_topoi=129.0,
            include_top_level_enzymes=(topo_label == "canonical" and "enzymes" in dnas_schema),
        )
        # Populate ChromosomeSegregation's other required enzymes so both processes run cleanly.
        for wid in seg.monomer_enzyme_wids:
            init["protein"]["counts"].setdefault(wid, float(seg.enzyme_count_by_wid.get(wid, 5.0)))
        for wid in seg.complex_enzyme_wids:
            init["complex"]["counts"].setdefault(wid, float(seg.enzyme_count_by_wid.get(wid, 5.0)))
        init["requests"][seg.name] = {seg.gtp_wid: 0.0, seg.h2o_wid: 0.0}

        engine = Engine(
            processes=procs,
            topology=topo,
            initial_state=deepcopy(init),
            display_info=False,
        )

        # Every shared enzyme leaf MUST resolve to 'accumulate' in BOTH orderings.
        check_paths: list[tuple[str, ...]] = [
            ("complex", "counts", dnas.topoiv_wid),
            ("complex", "counts", dnas.gyrase_wid),
            ("protein", "counts", dnas.topoi_wid),
        ]
        if "boundEnzymes" in dnas_schema:
            check_paths.append(("boundEnzymes", dnas.gyrase_wid))
            check_paths.append(("boundEnzymes", dnas.topoiv_wid))
        if topo_label == "canonical" and "enzymes" in dnas_schema:
            check_paths.append(("enzymes", dnas.gyrase_wid))
            check_paths.append(("enzymes", dnas.topoiv_wid))

        accumulate_updater = updater_registry.access("accumulate")
        for store_path in check_paths:
            leaf_store = engine.state.get_path(store_path)
            assert leaf_store.updater is accumulate_updater, (
                f"{topo_label} order={order}: store {store_path} resolved to updater "
                f"{getattr(leaf_store.updater, '__name__', leaf_store.updater)!r} instead of "
                "'update_accumulate' (DNA-SUP-UPDATER-CONFLICT)"
            )

        before = deepcopy(engine.state.get_value())
        engine.update(1.0)
        after = engine.state.get_value()

        # Verify zero count-overwrite corruption and exact gyrase conservation.
        if "boundEnzymes" in dnas_schema:
            bound_after = float(after["boundEnzymes"][dnas.gyrase_wid])
            assert bound_after >= 0.0, (
                f"{topo_label} order={order}: boundEnzymes[DNA_GYRASE]={bound_after} corrupted (<0)"
            )
            if topo_label == "canonical" and "enzymes" in dnas_schema:
                enz_after = float(after["enzymes"][dnas.gyrase_wid])
                assert enz_after >= 0.0
                assert enz_after + bound_after == pytest.approx(
                    float(before["enzymes"][dnas.gyrase_wid])
                    + float(before["boundEnzymes"][dnas.gyrase_wid]),
                    abs=1e-9,
                ), f"{topo_label} order={order}: enzymes+boundEnzymes gyrase count corrupted by set-overwrite"
            else:
                free_after = float(after["complex"]["counts"][dnas.gyrase_wid])
                assert free_after >= 0.0
                assert free_after + bound_after == pytest.approx(
                    float(before["complex"]["counts"][dnas.gyrase_wid])
                    + float(before["boundEnzymes"][dnas.gyrase_wid]),
                    abs=1e-9,
                ), f"{topo_label} order={order}: complex.counts+boundEnzymes gyrase count corrupted"

        assert float(after["complex"]["counts"][dnas.topoiv_wid]) >= 0.0
        assert float(after["protein"]["counts"][dnas.topoi_wid]) >= 0.0


@pytest.mark.parametrize("order", [("dnas_first", "seg_second"), ("seg_first", "dnas_second")])
def test_updater_conflict_chassis_v5_and_v6_both_orderings_step_cleanly(
    dnas_source_truth: dict[str, Any],
    monkeypatch: pytest.MonkeyPatch,
    order: tuple[str, str],
) -> None:
    """In chassis v6 (which builds on v5), composing DNASupercoiling +
    ChromosomeSegregation + their Request/Allocation/Evolution steps in BOTH
    orderings MUST resolve all shared enzyme leaves to 'accumulate' and step cleanly."""
    for loader in (
        "_load_chromosome_release_ledger",
        "_load_superhelical_density_ledger",
        "_load_process_rng_ledger",
    ):
        monkeypatch.setattr(KarrDNASupercoilingProcess, loader, lambda self: None)

    composite = build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)
    processes, steps, flow, topology, init = _extract_composite_parts(composite)

    req_cls = getattr(req_calc_mod, "RequestCalculatorDNASupercoiling", None)
    evol_cls = getattr(dnas_mod, "KarrDNASupercoilingEvolutionStep", None)
    assert req_cls is not None and evol_cls is not None, (
        "RequestCalculatorDNASupercoiling and KarrDNASupercoilingEvolutionStep must exist"
    )

    dnas_proc = processes["karr_dna_supercoiling"]
    seg_proc = processes["karr_chromosome_segregation"]
    ordered_procs = (
        {"karr_dna_supercoiling": dnas_proc, "karr_chromosome_segregation": seg_proc}
        if order[0] == "dnas_first"
        else {"karr_chromosome_segregation": seg_proc, "karr_dna_supercoiling": dnas_proc}
    )

    keep_steps = {
        name: step
        for name, step in steps.items()
        if name in {"karr_allocation_step", "karr_chromosome_segregation_evolution"}
        or isinstance(step, (req_cls, evol_cls))
    }
    selected = {*ordered_procs, *keep_steps}
    sub_flow = {
        name: [dep for dep in flow.get(name, []) if dep and dep[0] in selected]
        for name in keep_steps
    }
    sub_topo = {name: deepcopy(topology[name]) for name in selected}

    # Seed realistic free + bound gyrase on the live v6 initial state.
    init["complex"]["counts"][dnas_proc.gyrase_wid] = 3.0
    init["boundEnzymes"][dnas_proc.gyrase_wid] = 47.0
    init["chromosome"]["complexBoundSites"] = _bound_gyrase_triplet(dnas_proc, 47)
    init["substrates"]["ATP"] = 10_000.0
    init["substrates"]["H2O"] = 10_000.0

    engine = Engine(
        processes=ordered_procs,
        steps=keep_steps,
        flow=sub_flow,
        topology=sub_topo,
        initial_state=init,
        display_info=False,
    )

    accumulate_updater = updater_registry.access("accumulate")
    for path in (
        ("complex", "counts", dnas_proc.topoiv_wid),
        ("complex", "counts", dnas_proc.gyrase_wid),
        ("protein", "counts", dnas_proc.topoi_wid),
        ("boundEnzymes", dnas_proc.gyrase_wid),
    ):
        leaf = engine.state.get_path(path)
        assert leaf.updater is accumulate_updater, (
            f"v6 sub-engine order={order}: {path} updater is "
            f"{getattr(leaf.updater, '__name__', leaf.updater)!r}, expected 'update_accumulate'"
        )

    before = deepcopy(engine.state.get_value())
    engine.update(1.0)
    after = engine.state.get_value()

    total_before = float(before["complex"]["counts"][dnas_proc.gyrase_wid]) + float(
        before["boundEnzymes"][dnas_proc.gyrase_wid]
    )
    total_after = float(after["complex"]["counts"][dnas_proc.gyrase_wid]) + float(
        after["boundEnzymes"][dnas_proc.gyrase_wid]
    )
    assert float(after["complex"]["counts"][dnas_proc.gyrase_wid]) >= 0.0
    assert float(after["boundEnzymes"][dnas_proc.gyrase_wid]) >= 0.0
    assert total_after == pytest.approx(total_before, abs=1e-9)
    assert float(after["complex"]["counts"][dnas_proc.topoiv_wid]) == pytest.approx(
        float(before["complex"]["counts"][dnas_proc.topoiv_wid]), abs=1e-9
    )


# ===========================================================================
# 4. Preservation Guardrails (ChromosomeStore, schema.py, CellMass, PM 35-path, Dual-Writer)
# ===========================================================================


def test_preservation_chromosome_store_sparse_triple_linking_numbers_parity(
    dnas_source_truth: dict[str, Any],
) -> None:
    """Preserve ChromosomeStore sparse-triple linkingNumbers paired-strand parity
    and _l2_2_dnas_runner_helpers interface."""
    import _l2_2_dnas_runner_helpers as dnas_helpers

    assert callable(dnas_helpers.run_dna_supercoiling_tick)
    assert callable(dnas_helpers.reset_dna_supercoiling_persistent_processes)

    seq_len = dnas_source_truth["sequence_len"]
    process = KarrDNASupercoilingProcess(_no_ledger_params({"rng_seed": 31}))
    state, _ = _make_dnas_state(
        process,
        dnas_source_truth,
        regions_with_sigmas=[
            (0, 0, seq_len, dnas_source_truth["equilibrium_sigma"]),
            (0, 2, seq_len, dnas_source_truth["equilibrium_sigma"]),
        ],
        free_gyrase=3.0,
        bound_gyrase=47.0,
        free_topoiv=12.0,
        free_topoi=129.0,
        atp_pool=10_000.0,
        h2o_pool=10_000.0,
    )
    before_lk = SparseTriplet.from_state(
        state["chromosome"]["linkingNumbers"], shape=process.chromosome_shape
    )
    update = process.next_update(1.0, state)
    after_lk = SparseTriplet.from_state(
        update["chromosome"]["linkingNumbers"], shape=process.chromosome_shape
    )

    assert after_lk.shape == (int(GENOME_LENGTH_BP), ChromosomeStore.DEFAULT_N_COMPARTMENTS)
    by_coord = {
        (int(p), int(s)): int(v)
        for p, s, v in zip(
            after_lk.positions.tolist(),
            after_lk.strands.tolist(),
            after_lk.values.tolist(),
            strict=True,
        )
    }
    # CircularSparseMat writes identical linking number on both strands of each duplex.
    assert set(by_coord.keys()) == {(0, 0), (0, 1), (0, 2), (0, 3)}
    assert by_coord[(0, 0)] == by_coord[(0, 1)]
    assert by_coord[(0, 2)] == by_coord[(0, 3)]
    assert before_lk.shape == after_lk.shape


def test_preservation_schema_py_byte_identical_to_61a975ae() -> None:
    """scripts/l22_evidence/schema.py MUST stay byte-identical to 61a975ae."""
    actual = hashlib.sha256(_SCHEMA_PY_PATH.read_bytes()).hexdigest()
    assert actual == _SCHEMA_PY_SHA256_61A975AE, (
        f"scripts/l22_evidence/schema.py drifted from 61a975ae: "
        f"got {actual}, expected {_SCHEMA_PY_SHA256_61A975AE}"
    )


def test_preservation_cohort1_cell_mass_projection_and_35_path_pm_capture(
    dnas_source_truth: dict[str, Any],
) -> None:
    """Preserve Cohort-1 CellMassProjection ATP+H2O->ADP+PI+H conservation AND
    the frozen 35-path ProteinModification runtime capture."""
    import _l2_2_design_a_runner_helpers as helpers

    # 1. Cohort-1 CellMassProjection conservation across DNASupercoiling hydrolysis.
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()
    proj = CellMassProjection.build(m1, m2, m3)

    process = KarrDNASupercoilingProcess(_no_ledger_params({"rng_seed": 29}))
    for wid in process.substrate_wids:
        assert wid in proj.substrate_mw, f"CellMassProjection missing DNAS substrate {wid}"

    state, _ = _make_dnas_state(
        process,
        dnas_source_truth,
        free_gyrase=3.0,
        bound_gyrase=47.0,
        free_topoiv=12.0,
        free_topoi=0.0,
        atp_pool=10_000.0,
        h2o_pool=10_000.0,
    )
    update = process.next_update(1.0, state)
    sub_delta = update.get("substrates", {})
    atp_used = -float(sub_delta.get("ATP", 0.0))
    assert atp_used > 0.0, "positive control must execute ATP hydrolysis"

    before_state = {"substrates": dict(state["substrates"]), "rna": {}, "protein": {}, "complex": {}}
    after_subs = dict(state["substrates"])
    for wid, delta in sub_delta.items():
        after_subs[wid] = float(after_subs.get(wid, 0.0)) + float(delta)
    after_state = {"substrates": after_subs, "rna": {}, "protein": {}, "complex": {}}

    before_da = proj.compute(before_state).substrate_mass_g * AVOGADRO
    after_da = proj.compute(after_state).substrate_mass_g * AVOGADRO
    # Exact ATP + H2O -> ADP + PI + H balance (within Karr 2-decimal MW precision).
    expected_per_atp_da = (
        proj.substrate_mw["ADP"]
        + proj.substrate_mw["PI"]
        + proj.substrate_mw["H"]
        - proj.substrate_mw["ATP"]
        - proj.substrate_mw["H2O"]
    )
    assert abs((after_da - before_da) - atp_used * expected_per_atp_da) < 1e-6
    assert abs(after_da - before_da) < 0.05 * atp_used

    # 2. 35-path ProteinModification runtime capture must remain intact.
    pm_sources = helpers.capture_runtime_inputs("ProteinModification")
    assert len(pm_sources) == 35, (
        f"ProteinModification runtime capture drifted: expected 35 paths, got {len(pm_sources)}"
    )
    for row in pm_sources:
        p = Path(row["path"]).resolve()
        assert p.is_file(), f"Missing captured PM runtime path: {p}"
        assert row["sha256"] == hashlib.sha256(p.read_bytes()).hexdigest()


def test_preservation_zero_dual_writer_regressions() -> None:
    """DNASupercoiling process/request/evolution classes MUST NOT declare any
    MIGRATED_WIDS on legacy protein branches (zero dual-writer regressions)."""
    no_dual_mod = importlib.import_module("test_protein_state_no_dual_writer")
    migrated_wids: frozenset[str] = no_dual_mod.MIGRATED_WIDS

    process = KarrDNASupercoilingProcess(_no_ledger_params())
    schemas_to_check: list[tuple[str, dict[str, Any]]] = [
        ("KarrDNASupercoilingProcess", process.ports_schema()),
    ]
    req_cls = getattr(req_calc_mod, "RequestCalculatorDNASupercoiling", None)
    if req_cls is not None:
        req_step = _instantiate_request_calculator(req_cls, process)
        schemas_to_check.append(("RequestCalculatorDNASupercoiling", req_step.ports_schema()))
    evol_cls = getattr(dnas_mod, "KarrDNASupercoilingEvolutionStep", None)
    if evol_cls is not None and hasattr(process, "evolution_ports_schema"):
        schemas_to_check.append(("KarrDNASupercoilingEvolutionStep", process.evolution_ports_schema()))

    for cls_name, schema in schemas_to_check:
        protein_port = schema.get("protein", {})
        if not isinstance(protein_port, dict):
            continue
        for branch in _LEGACY_PROTEIN_BRANCHES:
            branch_dict = protein_port.get(branch, {})
            if not isinstance(branch_dict, dict):
                continue
            overlap = sorted(set(branch_dict.keys()) & migrated_wids)
            assert not overlap, (
                f"{cls_name} declares migrated WID(s) on legacy protein.{branch}: {overlap}"
            )
