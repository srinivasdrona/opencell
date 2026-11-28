"""Focused reviewer guard tests for ProteinDecay Vivarium Engine & composite integration.

Frozen by the independent reviewer upon auditing commit 546e5fb..29c602f:
- BLOCKER-1: `ProteinDecayLightProcess.ports_schema()` declared `"_updater": "set"` on
  `monomers`, `complexs`, and `RNAs` while `next_update()` emits signed deltas
  (`after - before`), causing real Vivarium `Engine.update(1.0)` steps to overwrite
  positive molecule counts with negative/partial deltas and destroy conservation of mass.
- BLOCKER-2: `build_karr_chassis_v3`, `build_karr_chassis_v4`, and `build_karr_chassis_v5`
  still wire `karr_protein_decay_light["substrates_allocated"]` to disconnected
  `_internal_substrates_allocated*` stores instead of live `("substrates_allocated",)`,
  starving the now-strictly-grant-bounded process of all allocator grants.

Do NOT weaken these assertions or modify the original frozen source contract
`tests/vivarium/test_tranche3_protein_decay_source_contract.py`.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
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

from opencell.vivarium.karr_composite import (  # noqa: E402
    build_karr_chassis_v3,
    build_karr_chassis_v4,
    build_karr_chassis_v5,
)
from opencell.vivarium.karr_protein_decay_light import ProteinDecayLightProcess  # noqa: E402
from opencell.vivarium.protein_state import COMPARTMENTS  # noqa: E402

_COL_C = COMPARTMENTS.index("c")
_FULL_TOPO: dict[str, tuple[str, ...]] = {
    "complex": ("complex",),
    "complexs": ("complexs",),
    "monomers": ("monomers",),
    "RNAs": ("RNAs",),
    "enzymes": ("enzymes",),
    "boundEnzymes": ("boundEnzymes",),
    "substrates": ("substrates",),
    "protein": ("protein",),
    "rna": ("rna",),
    "polypeptide": ("polypeptide",),
    "requests": ("requests",),
    "substrates_allocated": ("substrates_allocated",),
}


def _zero_vec() -> list[float]:
    return [0.0] * len(COMPARTMENTS)


def _c_vec(count: float) -> list[float]:
    vec = _zero_vec()
    vec[_COL_C] = float(count)
    return vec


def test_engine_update_accumulates_monomer_form_deltas_without_overwrite() -> None:
    """Real Vivarium Engine must accumulate signed monomer form deltas elementwise
    (never overwrite positive pool counts via `_updater: 'set'`)."""
    proc = ProteinDecayLightProcess({"rng_seed": 7})
    wid = proc.monomer_base_wids[0]
    clpb_wid = proc.enzyme_wids[proc.enzyme_index_clpb_protease]

    init_state: dict[str, Any] = {
        "monomers": {
            "misfolded": {wid: _c_vec(5.0)},
            "mature": {wid: _c_vec(10.0)},
        },
        "enzymes": {clpb_wid: 5.0},
        "substrates": {"ATP": 100.0, "H2O": 100.0, "ADP": 0.0, "PI": 0.0, "H": 0.0},
        "substrates_allocated": {proc.name: {"ATP": 2.0, "H2O": 2.0}},
    }

    engine = Engine(
        processes={"pd": proc},
        topology={"pd": _FULL_TOPO},
        initial_state=init_state,
    )
    engine.update(1.0)
    after_t1 = engine.state.get_value()

    misfolded_t1 = np.asarray(after_t1["monomers"]["misfolded"][wid], dtype=np.float64)
    mature_t1 = np.asarray(after_t1["monomers"]["mature"][wid], dtype=np.float64)
    np.testing.assert_array_equal(misfolded_t1, np.asarray(_c_vec(3.0)))
    np.testing.assert_array_equal(mature_t1, np.asarray(_c_vec(12.0)))

    # Second tick with same grant (2.0 ATP, 2.0 H2O): 3 -> 1 misfolded, 12 -> 14 mature.
    engine.update(1.0)
    after_t2 = engine.state.get_value()
    misfolded_t2 = np.asarray(after_t2["monomers"]["misfolded"][wid], dtype=np.float64)
    mature_t2 = np.asarray(after_t2["monomers"]["mature"][wid], dtype=np.float64)
    np.testing.assert_array_equal(misfolded_t2, np.asarray(_c_vec(1.0)))
    np.testing.assert_array_equal(mature_t2, np.asarray(_c_vec(14.0)))


def test_engine_update_accumulates_complex_and_rna_deltas_without_overwrite() -> None:
    """Real Vivarium Engine must accumulate signed `complexs`, `RNAs`, and released
    `monomers['damaged']` deltas elementwise without overwriting existing counts."""
    proc = ProteinDecayLightProcess({"rng_seed": 13})

    # 5 damaged MG_229_231_TETRAMER_ox (consumes H:-4 each) with H_alloc=4 -> exactly 1 decays (5 -> 4).
    # 1 damaged MG_0001_048 (unmodified, releases +1 MG_0001 RNA and +1 damaged MG_048_MONOMER)
    # on top of existing RNAs['MG_0001']=4 (4 -> 5) and damaged MG_048_MONOMER=3 (3 -> 4), Lon=0.
    init_state: dict[str, Any] = {
        "complexs": {
            "damaged": {
                "MG_229_231_TETRAMER_ox": _c_vec(5.0),
                "MG_0001_048": _c_vec(1.0),
            }
        },
        "monomers": {
            "damaged": {
                "MG_048_MONOMER": _c_vec(3.0),
            }
        },
        "RNAs": {
            "MG_0001": _c_vec(4.0),
        },
        "enzymes": {},  # Lon=0 so damaged monomers remain in monomers['damaged']
        "substrates": {"H": 50.0, "O2": 0.0},
        "substrates_allocated": {proc.name: {"H": 4.0}},
    }

    engine = Engine(
        processes={"pd": proc},
        topology={"pd": _FULL_TOPO},
        initial_state=init_state,
    )
    engine.update(1.0)
    after = engine.state.get_value()

    np.testing.assert_array_equal(
        np.asarray(after["complexs"]["damaged"]["MG_229_231_TETRAMER_ox"], dtype=np.float64),
        np.asarray(_c_vec(4.0)),
    )
    np.testing.assert_array_equal(
        np.asarray(after["complexs"]["damaged"]["MG_0001_048"], dtype=np.float64),
        np.asarray(_c_vec(0.0)),
    )
    np.testing.assert_array_equal(
        np.asarray(after["RNAs"]["MG_0001"], dtype=np.float64),
        np.asarray(_c_vec(5.0)),
    )
    np.testing.assert_array_equal(
        np.asarray(after["monomers"]["damaged"]["MG_048_MONOMER"], dtype=np.float64),
        np.asarray(_c_vec(4.0)),
    )


@pytest.mark.parametrize(
    ("label", "builder"),
    [
        ("chassis_v3", build_karr_chassis_v3),
        ("chassis_v4", build_karr_chassis_v4),
        ("chassis_v5", build_karr_chassis_v5),
    ],
)
def test_composite_builders_wire_protein_decay_to_live_substrates_allocated(
    label: str,
    builder: Any,
) -> None:
    """Every composite builder enrolling `karr_protein_decay_light` in KarrAllocationStep
    must wire its `substrates_allocated` port to the live `('substrates_allocated',)` store,
    not a disconnected `_internal_substrates_allocated*` dead-end."""
    engine = builder()
    pd_topo = engine.topology["karr_protein_decay_light"]
    assert pd_topo["substrates_allocated"] == ("substrates_allocated",), (
        f"{label} wires karr_protein_decay_light['substrates_allocated'] to "
        f"{pd_topo['substrates_allocated']!r} instead of ('substrates_allocated',), "
        "starving the strictly-grant-bounded process of all KarrAllocationStep grants"
    )
