"""Chassis pre-allocation wiring guard for Karr DNARepair (Cohort-4 Tranche 4).

Frozen by INDEPENDENT REVIEWER upon REJECT of 75c00e3..40d807d for missing
pre-allocation request/evolution wiring in `karr_request_calculators.py` /
`karr_composite.py`.

Primary MATLAB authority:
- `docs/karr_extracts/architecture/01_simulation_loop.md:148-197`
- `data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/DNARepair.m:829-920`

MATLAB executes `calcResourceRequirements_Current` -> `allocate` -> `evolveState`
within the SAME simulation tick. Without a pre-allocation request step feeding
`karr_allocation_step` and same-tick evolution downstream of `karr_allocation_step`,
`build_karr_chassis_v6()` runs `karr_dna_repair` at tick 0 with zero allocation
(1-tick lag), leaving tick-0 lesions unrepaired and hemiunmethylated MunI sites
unmethylated despite abundant pools.
"""

from __future__ import annotations

import sys
from copy import deepcopy
from pathlib import Path
from typing import Any

import numpy as np
from vivarium.core.engine import Engine

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

from opencell.vivarium.karr_composite import build_karr_chassis_v6

_EXPECTED_CONSUMED_WIDS = frozenset(
    {"AMET", "ATP", "DATP", "DCTP", "DGTP", "DTTP", "H2O", "NAD"}
)


def _seed_v6_tick0_dna_repair_state(
    chassis: Any,
    *,
    nad_pool: float,
    amet_pool: float,
) -> dict[str, Any]:
    """Return a copy of v6 initial_state with 1 SSB + 1 hemiunmethylated MunI site."""
    dna_rep = chassis.processes["karr_dna_repair"]
    base_state = chassis.initial_state if hasattr(chassis, "initial_state") else chassis.state
    init = deepcopy(base_state)

    seq_len = dna_rep.chromosome_length
    shape = dna_rep.chromosome_shape
    init["chromosome"]["polymerizedRegions"] = {
        "positions": np.array([0, 0], dtype=np.int64),
        "strands": np.array([0, 1], dtype=np.int8),
        "values": np.array([seq_len, seq_len], dtype=np.int32),
        "shape": shape,
    }
    init["chromosome"]["strandBreaks"] = {
        "positions": np.array([1009], dtype=np.int64),
        "strands": np.array([0], dtype=np.int8),
        "values": np.array([1], dtype=np.int32),
        "shape": shape,
    }

    # Methylate all MunI sites except site 0 strand 1 -> exactly 1 hemiunmethylated site, 0 unmethylated.
    col_a = int(dna_rep._rm_muni_methylated_positions[0])
    col_b = int(dna_rep._rm_muni_methylated_positions[1])
    m6 = int(dna_rep._m6ad_global_index)
    db_pos: list[int] = []
    db_str: list[int] = []
    db_val: list[int] = []
    for idx, row in enumerate(dna_rep._rm_muni_sites):
        db_pos.append(int(row[col_a]))
        db_str.append(0)
        db_val.append(m6)
        if idx >= 1:
            db_pos.append(int(row[col_b]))
            db_str.append(1)
            db_val.append(m6)
    init["chromosome"]["damagedBases"] = {
        "positions": np.array(db_pos, dtype=np.int64),
        "strands": np.array(db_str, dtype=np.int8),
        "values": np.array(db_val, dtype=np.int32),
        "shape": shape,
    }

    # High ligase + MunI methylase so repair & methylation fire deterministically when allocated.
    init["protein"]["counts"]["MG_254_MONOMER"] = 200.0
    init["complex"]["counts"]["MG_184_DIMER"] = 5000.0
    init["substrates"]["NAD"] = float(nad_pool)
    init["substrates"]["AMET"] = float(amet_pool)
    return init


def test_v6_chassis_enrolls_dna_repair_pre_allocation_request_for_all_8_substrates() -> None:
    """v6 chassis MUST enroll all 8 consumed substrates AND wire same-tick pre-allocation for DNARepair."""
    chassis = build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)
    dna_rep = chassis.processes["karr_dna_repair"]

    alloc_step = chassis.steps["karr_allocation_step"]
    consumer_map = {name: set(wids) for name, wids in alloc_step.parameters["consumer_processes"]}
    assert dna_rep.name in consumer_map
    assert _EXPECTED_CONSUMED_WIDS.issubset(consumer_map[dna_rep.name]), (
        "karr_allocation_step missing consumed DNARepair substrates: "
        f"{sorted(_EXPECTED_CONSUMED_WIDS - consumer_map[dna_rep.name])}"
    )

    alloc_deps = {dep[0] for dep in chassis.flow.get("karr_allocation_step", []) if dep}
    has_req_step = any("dna_repair" in step_name for step_name in alloc_deps)
    has_evol_after_alloc = any(
        "dna_repair" in step_name
        and ("karr_allocation_step",) in chassis.flow.get(step_name, [])
        for step_name in chassis.steps
    )
    assert has_req_step or has_evol_after_alloc, (
        "build_karr_chassis_v6 has NO pre-allocation request step feeding karr_allocation_step "
        "and NO DNARepair evolution step downstream of karr_allocation_step; DNARepair suffers "
        f"a 1-tick allocation lag. alloc_deps={sorted(alloc_deps)}, steps={sorted(chassis.steps)}"
    )


def test_v6_chassis_tick0_same_tick_allocation_repairs_ssb_and_methylates_muni() -> None:
    """On tick 0 of a live build_karr_chassis_v6 Engine, pre-allocation MUST fund SSB ligation and MunI methylation in the same tick."""
    chassis = build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)
    dna_rep = chassis.processes["karr_dna_repair"]
    init = _seed_v6_tick0_dna_repair_state(chassis, nad_pool=1000.0, amet_pool=1000.0)

    engine = Engine(
        processes=chassis.processes,
        steps=chassis.steps,
        flow=chassis.flow,
        topology=chassis.topology,
        initial_state=init,
        emit_step=1.0,
    )
    assert len(engine.state.get_value()["chromosome"]["strandBreaks"]["values"]) == 1
    assert len(engine.state.get_value()["chromosome"]["damagedBases"]["values"]) == 759

    engine.update(1.0)
    st1 = engine.state.get_value()

    req = st1["requests"][dna_rep.name]
    assert float(req.get("NAD", 0.0)) >= 1.0
    assert float(req.get("AMET", 0.0)) >= 1.0

    sb_after = len(st1["chromosome"]["strandBreaks"]["values"])
    db_after = len(st1["chromosome"]["damagedBases"]["values"])
    assert sb_after == 0, (
        f"Tick-0 SSB was not repaired in live v6 Engine (strandBreaks nnz={sb_after}); "
        "pre-allocation did not fund karr_dna_repair in the same tick."
    )
    assert db_after == 760, (
        f"Tick-0 hemiunmethylated MunI site was not methylated in live v6 Engine (damagedBases nnz={db_after}, expected 760); "
        "pre-allocation did not fund karr_dna_repair in the same tick."
    )


def test_v6_chassis_tick0_zero_pool_blocks_repair_and_methylation() -> None:
    """Negative control: with NAD=0 and AMET=0 in v6 chassis substrates, tick-0 emits requests but executes zero ligation/methylation."""
    chassis = build_karr_chassis_v6(time_step_s=1.0, emit_step_s=1.0)
    dna_rep = chassis.processes["karr_dna_repair"]
    init = _seed_v6_tick0_dna_repair_state(chassis, nad_pool=0.0, amet_pool=0.0)

    engine = Engine(
        processes=chassis.processes,
        steps=chassis.steps,
        flow=chassis.flow,
        topology=chassis.topology,
        initial_state=init,
        emit_step=1.0,
    )
    engine.update(1.0)
    st1 = engine.state.get_value()

    req = st1["requests"][dna_rep.name]
    assert float(req.get("NAD", 0.0)) >= 1.0
    assert float(req.get("AMET", 0.0)) >= 1.0
    assert float(st1["substrates_allocated"][dna_rep.name].get("NAD", 0.0)) == 0.0
    assert float(st1["substrates_allocated"][dna_rep.name].get("AMET", 0.0)) == 0.0
    assert len(st1["chromosome"]["strandBreaks"]["values"]) == 1
    assert len(st1["chromosome"]["damagedBases"]["values"]) == 759
