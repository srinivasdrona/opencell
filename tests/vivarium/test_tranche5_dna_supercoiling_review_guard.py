"""Frozen independent-reviewer REJECT guard tests for Tranche-5 DNASupercoiling.

Pins two live-Vivarium-Engine blocking defects found during independent review of
fc69d799886d462640fbbd6234bddea0e17ea7f8 (HEAD 89af6ced75e36bc2a806f94d88b34e78283aadb7):

  1. DNAS-REV-01 (DNA-SUP-UPDATER-CONFLICT — live Engine shadow `enzymes` store takeover):
     KarrDNASupercoilingProcess.ports_schema() unconditionally declares a top-level
     `"enzymes"` port with `_default: 0.0`, while `_resolve_enzyme_count()` and
     `evolve_state()` unconditionally prefer `states["enzymes"][wid]` whenever `wid`
     is present. Inside a live Vivarium Engine composing KarrDNASupercoilingProcess
     with KarrChromosomeSegregationProcess (in BOTH orderings) using canonical
     `protein.counts` / `complex.counts` / `boundEnzymes` state (without duplicating
     counts into a non-canonical `initial_state["enzymes"]`):
       - Vivarium auto-creates `("enzymes",)` filled with 0.0, hijacking reads
         (free gyrase=50 collapses to req=0.0 instead of exact MATLAB 60.0; free
         TopoI=129 collapses to 0.0 and produces delta_lk=0 instead of >0).
       - Unbound gyrase is written into the shadow `("enzymes",)` store instead of
         `complex.counts["DNA_GYRASE"]`, leaking canonical gyrase conservation
         (`complex.counts + boundEnzymes` drops 49 -> 47 -> 44 -> 42 over 3 ticks).
       - Even when `dnas["enzymes"]` is wired to `("complex", "counts")`, monomer
         TopoI (`MG_122_MONOMER`) is injected into `complex.counts` as 0.0,
         shadowing `protein.counts["MG_122_MONOMER"] = 129.0` to 0.0.

  2. DNAS-REV-02 (DNA-SUP-DEVIATIONS S4-02/S6-02 — live chassis v5 & v6 tick >= 1
     MATLAB request corruption via seed-0 trace ledgers):
     build_karr_chassis_v5 (inherited by v6) opts out of `process_rng_ledger_path`
     for synthetic chassis bootstrap, but leaves `superhelical_density_ledger_path`
     and `chromosome_release_rng_ledger_path` active on default `rng_seed=0`. On
     tick >= 1, seed-0's real-trace `superhelicalDensity` ledger (region start=22)
     misses the synthetic chassis chromosome region (start=0), collapsing `sigmas`
     from `-0.05885` to `[0.0]` and doubling `RequestCalculatorDNASupercoiling`'s
     ATP/H2O request from exact MATLAB `4.0` to `8.0`.
"""

from __future__ import annotations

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

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

from opencell.state.chromosome_store import ChromosomeStore  # noqa: E402
from opencell.vivarium.karr_chromosome_segregation import (  # noqa: E402
    KarrChromosomeSegregationProcess,
)
from opencell.vivarium.karr_composite import (  # noqa: E402
    build_karr_chassis_v5,
    build_karr_chassis_v6,
)
from opencell.vivarium.karr_dna_supercoiling import KarrDNASupercoilingProcess  # noqa: E402

_DNAS_FIXTURE_PATH = _REPO_ROOT / "data/karr_fixtures/per_process/DNASupercoiling_flat.mat"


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


def _matlab_exact_gyrase_demand(
    *,
    free_gyrase: float,
    bound_gyrase: float,
    sigmas: np.ndarray,
    bp_per_turn: float | None = None,
) -> float:
    del bp_per_turn
    mat = loadmat(str(_DNAS_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)
    fx = mat["data"].fixture
    chrom = next(
        st
        for st in np.asarray(fx.states, dtype=object).reshape(-1)
        if str(getattr(st, "x_class_", "")).endswith(".Chromosome")
    )
    arr = np.asarray(sigmas, dtype=np.float64).reshape(-1)
    nonzero = arr[arr != 0.0]
    eff = nonzero if nonzero.size > 0 else np.asarray([0.0], dtype=np.float64)
    probs = 1.0 / (
        1.0
        + np.exp(
            float(fx.gyrLogisiticConst) * (eff - float(chrom.equilibriumSuperhelicalDensity))
        )
    )
    total = max(0.0, float(free_gyrase)) + max(0.0, float(bound_gyrase))
    return float(
        float(fx.gyraseATPCost)
        * math.ceil(total * float(fx.gyraseActivityRate) * float(np.max(probs)))
    )


def _canonical_seg_topo() -> dict[str, tuple[str, ...]]:
    return {
        "chromosome": ("chromosome",),
        "protein": ("protein",),
        "complex": ("complex",),
        "requests": ("requests",),
    }


@pytest.mark.parametrize(
    "order",
    [
        ("karr_dna_supercoiling", "karr_chromosome_segregation"),
        ("karr_chromosome_segregation", "karr_dna_supercoiling"),
    ],
)
def test_dnas_rev_01_live_engine_canonical_reads_not_shadowed_by_default_enzymes(
    order: tuple[str, str],
) -> None:
    """DNAS-REV-01a: Live Engine with canonical protein/complex/boundEnzymes state
    (no synthetic top-level initial_state['enzymes']) MUST read free gyrase from
    complex.counts, emit exact MATLAB demand (60.0), bind gyrase, and conserve counts."""
    dnas = KarrDNASupercoilingProcess(_no_ledger_params())
    seg = KarrChromosomeSegregationProcess({"time_step": 1.0})

    dnas_topo = {port: (port,) for port in dnas.ports_schema()}
    seg_topo = _canonical_seg_topo()
    procs = {n: (dnas if n == "karr_dna_supercoiling" else seg) for n in order}
    topo = {n: (dnas_topo if n == "karr_dna_supercoiling" else seg_topo) for n in order}

    init: dict[str, Any] = {
        "chromosome": dnas.build_default_chromosome_state(sigma=-0.06),
        "protein": {
            "counts": {w: 5.0 for w in seg.monomer_enzyme_wids} | {dnas.topoi_wid: 129.0}
        },
        "complex": {
            "counts": {w: 5.0 for w in seg.complex_enzyme_wids}
            | {dnas.gyrase_wid: 50.0, dnas.topoiv_wid: 12.0}
        },
        "boundEnzymes": {w: 0.0 for w in dnas.enzyme_wids},
        "substrates": {w: 10_000.0 for w in dnas.substrate_wids},
        "requests": {
            dnas.name: {dnas.atp_wid: 0.0, dnas.h2o_wid: 0.0},
            seg.name: {seg.gtp_wid: 0.0, seg.h2o_wid: 0.0},
        },
        "substrates_allocated": {
            dnas.name: {dnas.atp_wid: 10_000.0, dnas.h2o_wid: 10_000.0}
        },
    }

    engine = Engine(
        processes=procs,
        topology=topo,
        initial_state=deepcopy(init),
        display_info=False,
    )
    acc = updater_registry.access("accumulate")
    for path in (
        ("complex", "counts", dnas.gyrase_wid),
        ("complex", "counts", dnas.topoiv_wid),
        ("protein", "counts", dnas.topoi_wid),
        ("boundEnzymes", dnas.gyrase_wid),
    ):
        assert engine.state.get_path(path).updater is acc

    engine.update(1.0)
    after = engine.state.get_value()

    req = after["requests"][dnas.name]
    assert float(req[dnas.atp_wid]) == pytest.approx(60.0, abs=0.0), (
        f"order={order}: shadow enzymes store hijacked free_gyrase=50 -> ATP req={req[dnas.atp_wid]} != 60.0"
    )
    assert float(req[dnas.h2o_wid]) == pytest.approx(60.0, abs=0.0)

    free_after = float(after["complex"]["counts"][dnas.gyrase_wid])
    bound_after = float(after["boundEnzymes"][dnas.gyrase_wid])
    assert bound_after > 0.0, (
        f"order={order}: gyrase failed to bind from complex.counts (shadow enzymes store takeover)"
    )
    assert free_after + bound_after == pytest.approx(50.0, abs=1e-9), (
        f"order={order}: canonical gyrase conservation broken: free={free_after}, bound={bound_after}"
    )
    assert float(after["substrates"][dnas.atp_wid]) < 10_000.0, (
        f"order={order}: funded supercoiling failed to hydrolyze ATP"
    )


@pytest.mark.parametrize(
    "order",
    [
        ("karr_dna_supercoiling", "karr_chromosome_segregation"),
        ("karr_chromosome_segregation", "karr_dna_supercoiling"),
    ],
)
def test_dnas_rev_01_live_engine_multi_tick_unbinding_and_topoi_not_hijacked(
    order: tuple[str, str],
) -> None:
    """DNAS-REV-01b: Across 3 ticks at sigma=-0.15 without initial_state['enzymes'],
    unbound gyrase MUST return to complex.counts (not leak into shadow enzymes), and
    monomer TopoI in protein.counts MUST remain active (delta_lk > 0)."""
    dnas = KarrDNASupercoilingProcess(_no_ledger_params())
    seg = KarrChromosomeSegregationProcess({"time_step": 1.0})

    dnas_topo = {port: (port,) for port in dnas.ports_schema()}
    seg_topo = _canonical_seg_topo()
    procs = {n: (dnas if n == "karr_dna_supercoiling" else seg) for n in order}
    topo = {n: (dnas_topo if n == "karr_dna_supercoiling" else seg_topo) for n in order}

    init_dnas = dnas.build_default_initialized_state(sigma=-0.15, available_gyrase=40.0)
    bound_init = float(init_dnas["boundEnzymes"][dnas.gyrase_wid])
    total_gyrase = 10.0 + bound_init
    lk_init = np.asarray(init_dnas["chromosome"]["linkingNumbers"]["values"], dtype=np.int64).copy()

    init: dict[str, Any] = {
        "chromosome": init_dnas["chromosome"],
        "protein": {
            "counts": {w: 5.0 for w in seg.monomer_enzyme_wids} | {dnas.topoi_wid: 129.0}
        },
        "complex": {
            "counts": {w: 5.0 for w in seg.complex_enzyme_wids}
            | {dnas.gyrase_wid: 10.0, dnas.topoiv_wid: 12.0}
        },
        "boundEnzymes": dict(init_dnas["boundEnzymes"]),
        "substrates": {w: 10_000.0 for w in dnas.substrate_wids},
        "requests": {
            dnas.name: {dnas.atp_wid: 0.0, dnas.h2o_wid: 0.0},
            seg.name: {seg.gtp_wid: 0.0, seg.h2o_wid: 0.0},
        },
        "substrates_allocated": {
            dnas.name: {dnas.atp_wid: 10_000.0, dnas.h2o_wid: 10_000.0}
        },
    }

    engine = Engine(
        processes=procs,
        topology=topo,
        initial_state=deepcopy(init),
        display_info=False,
    )

    for tick in range(3):
        engine.update(1.0)
        st = engine.state.get_value()
        free_g = float(st["complex"]["counts"][dnas.gyrase_wid])
        bound_g = float(st["boundEnzymes"][dnas.gyrase_wid])
        assert free_g + bound_g == pytest.approx(total_gyrase, abs=1e-9), (
            f"order={order} tick={tick}: gyrase leaked from canonical stores "
            f"(complex.counts={free_g} + boundEnzymes={bound_g} != {total_gyrase}; "
            f"shadow enzymes={st.get('enzymes', {}).get(dnas.gyrase_wid)})"
        )

    final_st = engine.state.get_value()
    assert float(final_st["complex"]["counts"][dnas.gyrase_wid]) > 10.0, (
        f"order={order}: unbound gyrase never returned to complex.counts over 3 ticks"
    )
    lk_final = np.asarray(final_st["chromosome"]["linkingNumbers"]["values"], dtype=np.int64)
    assert np.all(lk_final > lk_init), (
        f"order={order}: TopoI (129 in protein.counts) was shadowed to 0 (lk {lk_init} -> {lk_final})"
    )


def test_dnas_rev_01_shared_enzymes_to_complex_counts_does_not_zero_monomer_topoi() -> None:
    """DNAS-REV-01c: If DNASupercoiling still exposes an `enzymes` port and it is
    wired to ('complex', 'counts'), monomer TopoI in protein.counts MUST NOT be
    shadowed to 0.0."""
    dnas = KarrDNASupercoilingProcess(_no_ledger_params())
    seg = KarrChromosomeSegregationProcess({"time_step": 1.0})
    dnas_schema = dnas.ports_schema()
    dnas_topo = {port: (port,) for port in dnas_schema}
    if "enzymes" in dnas_schema:
        dnas_topo["enzymes"] = ("complex", "counts")

    init: dict[str, Any] = {
        "chromosome": dnas.build_default_chromosome_state(sigma=-0.15),
        "protein": {
            "counts": {w: 5.0 for w in seg.monomer_enzyme_wids} | {dnas.topoi_wid: 129.0}
        },
        "complex": {
            "counts": {w: 5.0 for w in seg.complex_enzyme_wids}
            | {dnas.gyrase_wid: 0.0, dnas.topoiv_wid: 0.0}
        },
        "boundEnzymes": {w: 0.0 for w in dnas.enzyme_wids},
        "substrates": {w: 10_000.0 for w in dnas.substrate_wids},
        "requests": {
            dnas.name: {dnas.atp_wid: 0.0, dnas.h2o_wid: 0.0},
            seg.name: {seg.gtp_wid: 0.0, seg.h2o_wid: 0.0},
        },
        "substrates_allocated": {
            dnas.name: {dnas.atp_wid: 10_000.0, dnas.h2o_wid: 10_000.0}
        },
    }
    lk_before = np.asarray(init["chromosome"]["linkingNumbers"]["values"], dtype=np.int64).copy()

    engine = Engine(
        processes={"karr_dna_supercoiling": dnas, "karr_chromosome_segregation": seg},
        topology={"karr_dna_supercoiling": dnas_topo, "karr_chromosome_segregation": _canonical_seg_topo()},
        initial_state=deepcopy(init),
        display_info=False,
    )
    engine.update(1.0)
    lk_after = np.asarray(
        engine.state.get_value()["chromosome"]["linkingNumbers"]["values"], dtype=np.int64
    )
    assert np.all(lk_after > lk_before), (
        f"TopoI (129 in protein.counts) was shadowed to 0 when enzymes->complex.counts "
        f"(lk {lk_before} -> {lk_after})"
    )


@pytest.mark.parametrize(
    ("label", "builder"),
    [
        ("chassis_v5", build_karr_chassis_v5),
        ("chassis_v6", build_karr_chassis_v6),
    ],
)
def test_dnas_rev_02_live_chassis_v5_and_v6_multi_tick_requests_match_live_chromosome_not_seed0_ledger(
    label: str,
    builder: Any,
) -> None:
    """DNAS-REV-02: In live chassis_v5 and chassis_v6 WITHOUT monkeypatching ledger
    loaders, synthetic chassis bootstrap MUST NOT inject seed-0 real-trace ledgers
    (which clobber tick >= 1 sigma to 0.0 and double ATP/H2O request from 4.0 to 8.0)."""
    composite = builder(time_step_s=1.0, emit_step_s=1.0)
    dnas_proc = composite.processes["karr_dna_supercoiling"]
    req_step = composite.steps["request_calculator_dna_supercoiling"]

    observed: list[tuple[dict[str, float], float]] = []
    orig_next_update = req_step.next_update

    def spy_next_update(timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        upd = orig_next_update(timestep, states)
        chrom = states["chromosome"]
        store = ChromosomeStore.from_state_mapping(chrom, shape=dnas_proc.chromosome_shape)
        poly = dnas_proc._ensure_polymerized_regions(store.get_field("polymerizedRegions"))
        pos_regs = dnas_proc._positive_ds_regions(poly)
        lk = store.get_field("linkingNumbers")
        lk_vals = dnas_proc._align_positive_region_values(
            positive_regions=pos_regs,
            linking_numbers=lk,
            fallback_sigma=float(chrom.get("supercoil_density", dnas_proc.equilibrium_sigma)),
        )
        live_sigmas = dnas_proc._region_sigmas(
            positive_regions=pos_regs, linking_values=lk_vals
        )
        free_g = float(states["complex_enzymes"].get(dnas_proc.gyrase_wid, 0.0))
        bound_g = float(states["boundEnzymes"].get(dnas_proc.gyrase_wid, 0.0))
        expected_atp = _matlab_exact_gyrase_demand(
            free_gyrase=free_g,
            bound_gyrase=bound_g,
            sigmas=live_sigmas,
        )
        observed.append((dict(upd["requests"][dnas_proc.name]), expected_atp))
        return upd

    req_step.next_update = spy_next_update  # type: ignore[method-assign]
    engine = Engine(
        processes=composite.processes,
        steps=composite.steps,
        flow=composite.flow,
        topology=composite.topology,
        initial_state=composite.initial_state,
        display_info=False,
    )
    for _ in range(2):
        engine.update(1.0)

    assert len(observed) >= 3, f"{label}: expected init + 2 tick request evaluations"
    for call_idx, (got_req, expected_atp) in enumerate(observed):
        assert float(got_req[dnas_proc.atp_wid]) == pytest.approx(expected_atp, abs=0.0), (
            f"{label} req call {call_idx}: got ATP={got_req[dnas_proc.atp_wid]}, "
            f"expected live-chromosome MATLAB demand {expected_atp}"
        )
        assert float(got_req[dnas_proc.h2o_wid]) == pytest.approx(expected_atp, abs=0.0), (
            f"{label} req call {call_idx}: got H2O={got_req[dnas_proc.h2o_wid]}, "
            f"expected live-chromosome MATLAB demand {expected_atp}"
        )

    assert dnas_proc._superhelical_density_ledger is None, (
        f"{label}: synthetic chassis must opt out of seed-0 superhelical_density_ledger"
    )
    assert dnas_proc._chromosome_release_ledger is None, (
        f"{label}: synthetic chassis must opt out of seed-0 chromosome_release_rng_ledger"
    )
    assert dnas_proc._process_rng_ledger is None, (
        f"{label}: synthetic chassis must opt out of seed-0 process_rng_ledger"
    )
