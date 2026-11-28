"""Independent reviewer guard tests for Cohort-4 R23 FtsZPolymerization (FTSZ-REV-01).

Guards against dual-surface shadowing and negative-count corruption when
`KarrFtsZPolymerizationProcess` executes across multiple ticks in a live
Vivarium `Engine` whose `ports_schema()` exposes both canonical
`protein.counts`/`complex.counts` and legacy flat `enzymes` stores:

1. Canonical-mode Engine: an unseeded default-zero `enzymes` store MUST NOT
   receive dual-written deltas (which drive it negative and partially positive
   on tick 1) and MUST NOT shadow canonical `protein.counts`/`complex.counts`
   on tick 2+ (which previously collapsed tick-2 `requests['GTP']` from 16.0 to
   0.0 and evolved a corrupted 48-monomer shadow instead of the 426-monomer
   canonical state).
2. Flat-mode Engine: unseeded default-zero canonical `protein.counts` /
   `complex.counts` stores MUST NOT receive dual-written deltas that drive them
   negative (`-10.0`).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
from vivarium.core.engine import Engine

# Enforce worktree-local opencell imports regardless of editable installs.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

import opencell  # noqa: E402
from opencell.analysis.cell_mass import CellMassProjection  # noqa: E402
from opencell.m1 import karr_metabolism as km  # noqa: E402
from opencell.m2 import transcription as tx  # noqa: E402
from opencell.m3 import translation as tl  # noqa: E402
from opencell.vivarium.karr_ftsz_polymerization import (  # noqa: E402
    KarrFtsZPolymerizationProcess,
)

assert Path(opencell.__file__).resolve().is_relative_to(_REPO_ROOT), (
    f"Imported opencell from outside assigned worktree: {opencell.__file__}"
)


def _canonical_vec(process: KarrFtsZPolymerizationProcess, state: dict) -> np.ndarray:
    protein_counts = state["protein"]["counts"]
    complex_counts = state["complex"]["counts"]
    vec = np.zeros(len(process.enzyme_wids), dtype=np.float64)
    for idx in process.monomer_enzyme_indices:
        vec[int(idx)] = float(protein_counts[process.enzyme_wids[int(idx)]])
    for idx in process.complex_enzyme_indices:
        vec[int(idx)] = float(complex_counts[process.enzyme_wids[int(idx)]])
    return vec


def test_standalone_engine_canonical_stores_not_shadowed_by_default_enzymes_store() -> None:
    """FTSZ-REV-01 (canonical-mode multi-tick Engine): default-zero `enzymes` must not shadow."""
    m1, m2, m3 = km.load_default(), tx.load_default(), tl.load_default()
    projection = CellMassProjection.build(m1, m2, m3)

    proc = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    init_counts = np.asarray([20, 10, 6, 1, 1, 2, 3, 5, 8, 12, 20], dtype=np.int64)
    expected_total_monomers = int(np.dot(proc.n_monomers, init_counts))
    assert expected_total_monomers == 426

    init_state = {
        "geometry": {"volume": float(proc._geometry_volume)},
        "substrates": {
            "GDP": 100.0,
            "GTP": 50_000.0,
            "PI": 100.0,
            "H2O": 300_000_000.0,
            "H": 100.0,
        },
        "rna": {"counts": {}, "modified_counts": {}, "aminoacylated_counts": {}},
        "protein": {"counts": {"MG_224_MONOMER": float(init_counts[0])}},
        "complex": {
            "counts": {
                wid: float(init_counts[idx + 1])
                for idx, wid in enumerate(proc.complex_enzyme_wids)
            }
        },
        "substrates_allocated": {
            proc.name: {"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0}
        },
    }

    engine = Engine(
        processes={proc.name: proc},
        topology={proc.name: {port: (port,) for port in proc.ports_schema()}},
        initial_state=init_state,
        emit_step=1.0,
    )
    mass_t0 = projection.compute(engine.state.get_value())
    da_t0 = float(mass_t0.extra["substrate_da"] + mass_t0.extra["protein_da"])

    for tick in range(1, 4):
        before = engine.state.get_value()
        before_canon = _canonical_vec(proc, before)
        expected_req_gtp = float(
            before_canon[proc.enzyme_index_ftsz] + before_canon[proc.enzyme_index_ftsz_gdp]
        )
        assert expected_req_gtp > 0.0, f"tick={tick}: non-vacuity guard failed"

        engine.update(1.0)
        after = engine.state.get_value()

        # 1. Default-zero `enzymes` store must never be driven negative or shadow canonical state.
        flat_vals = [float(after["enzymes"][wid]) for wid in proc.enzyme_wids]
        assert min(flat_vals) >= 0.0, (
            f"tick={tick}: dual-write drove default `enzymes` store negative: "
            f"min={min(flat_vals)}, enzymes={after['enzymes']}"
        )
        assert all(v == 0.0 for v in flat_vals), (
            f"tick={tick}: canonical-mode Engine dirtied unseeded `enzymes` shadow store: "
            f"{after['enzymes']}"
        )

        # 2. Request on every tick must match pre-tick canonical FtsZ + FtsZ_GDP (no shadow).
        actual_req_gtp = float(after["requests"][proc.name]["GTP"])
        assert actual_req_gtp == pytest.approx(expected_req_gtp, abs=0.0), (
            f"tick={tick}: anonymous `enzymes` shadow corrupted GTP request: "
            f"expected canonical FtsZ+FtsZ_GDP={expected_req_gtp}, got {actual_req_gtp}"
        )

        # 3. Canonical monomer count and Cohort-1 CellMassProjection remain conserved every tick.
        after_canon = _canonical_vec(proc, after)
        assert np.all(after_canon >= 0.0), f"tick={tick}: negative canonical count {after_canon}"
        assert int(np.rint(float(np.dot(proc.n_monomers, after_canon)))) == expected_total_monomers
        mass_now = projection.compute(after)
        da_now = float(mass_now.extra["substrate_da"] + mass_now.extra["protein_da"])
        assert abs(da_now - da_t0) < 1.0e-6, (
            f"tick={tick}: CellMassProjection drifted by {da_now - da_t0:.6f} Da"
        )


def test_standalone_engine_flat_enzymes_does_not_corrupt_canonical_stores_negative() -> None:
    """FTSZ-REV-01 (flat-mode multi-tick Engine): default-zero canonical stores stay non-negative."""
    proc = KarrFtsZPolymerizationProcess({"rng_seed": 0})
    init_counts = np.asarray([20, 10, 6, 1, 1, 2, 3, 5, 8, 12, 20], dtype=np.int64)
    expected_total_monomers = int(np.dot(proc.n_monomers, init_counts))

    init_state = {
        "geometry": {"volume": float(proc._geometry_volume)},
        "substrates": {
            "GDP": 0.0,
            "GTP": 50_000.0,
            "PI": 0.0,
            "H2O": 300_000_000.0,
            "H": 0.0,
        },
        "enzymes": {wid: float(init_counts[idx]) for idx, wid in enumerate(proc.enzyme_wids)},
        "substrates_allocated": {
            proc.name: {"GTP": 500.0, "GDP": 0.0, "PI": 0.0, "H2O": 0.0, "H": 0.0}
        },
    }

    engine = Engine(
        processes={proc.name: proc},
        topology={proc.name: {port: (port,) for port in proc.ports_schema()}},
        initial_state=init_state,
        emit_step=1.0,
    )

    for tick in range(1, 3):
        before = engine.state.get_value()
        expected_req_gtp = float(
            before["enzymes"]["MG_224_MONOMER"] + before["enzymes"]["MG_224_MONOMER_GDP"]
        )
        assert expected_req_gtp > 0.0

        engine.update(1.0)
        after = engine.state.get_value()

        canon_vals = [
            float(after["protein"]["counts"][wid]) for wid in proc.monomer_enzyme_wids
        ] + [
            float(after["complex"]["counts"][wid]) for wid in proc.complex_enzyme_wids
        ]
        assert min(canon_vals) >= 0.0, (
            f"tick={tick}: flat-mode Engine dual-write drove canonical protein/complex counts "
            f"negative: min={min(canon_vals)}"
        )
        assert all(v == 0.0 for v in canon_vals), (
            f"tick={tick}: flat-mode Engine dirtied unseeded canonical protein/complex stores"
        )

        actual_req_gtp = float(after["requests"][proc.name]["GTP"])
        assert actual_req_gtp == pytest.approx(expected_req_gtp, abs=0.0)

        flat_vec = np.asarray(
            [float(after["enzymes"][wid]) for wid in proc.enzyme_wids], dtype=np.float64
        )
        assert np.all(flat_vec >= 0.0)
        assert int(np.rint(float(np.dot(proc.n_monomers, flat_vec)))) == expected_total_monomers
