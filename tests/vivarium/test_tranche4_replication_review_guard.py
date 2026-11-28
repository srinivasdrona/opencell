"""Frozen Tranche-4 independent reviewer regression guard for Replication.

Captures a live-composite production defect discovered during independent
review of `983d6c3..b1f5398`:

In `opencell/vivarium/karr_composite.py::build_karr_chassis_v5`,
`karr_replication` wires `protein`, `complex`, and `boundEnzymes` (omitting
`enzymes`), yet `KarrReplicationProcess.ports_schema()` still declares
`enzymes` unconditionally. Vivarium therefore supplies a non-empty anonymous
`states["enzymes"]` dict into `karr_replication.next_update()`, causing
`use_split_enzyme_stores = (not enzymes_now_dict) and ...` to evaluate to
`False` on every tick inside `build_karr_chassis_v5`. As a result, live
composite Replication reads `0` helicases/polymerases/primase/SSB4mers from
the disconnected anonymous `enzymes` store (blocking initiation and SSB
dynamics) and writes enzyme deltas away from `protein.counts`/`complex.counts`
(breaking Cohort-1 `CellMassProjection` conservation).
"""

from __future__ import annotations

import copy
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from scipy.io import loadmat

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in loaded.parents:
        for mod_name in list(sys.modules):
            if mod_name == "opencell" or mod_name.startswith("opencell."):
                del sys.modules[mod_name]

from opencell.analysis.cell_mass import CellMassProjection
from opencell.m1 import karr_metabolism as km
from opencell.m2 import transcription as tx
from opencell.m3 import translation as tl
from opencell.state.chromosome_store import SparseTriplet
from opencell.vivarium.karr_composite import build_karr_chassis_v5

_REPLICATION_FIXTURE_PATH = _REPO_ROOT / "data/karr_fixtures/per_process/Replication_flat.mat"


def _dnaa_oric_entries() -> list[tuple[int, int, int]]:
    fx = loadmat(
        str(_REPLICATION_FIXTURE_PATH),
        squeeze_me=True,
        struct_as_record=False,
    )["data"].fixture
    dna_a_1mer_gidx = int(fx.complexIndexs_DnaA_1mer_ATP)
    dna_a_7mer_gidx = int(fx.complexIndexs_DnaA_7mer_ATP)
    box_starts_0based = [int(x) - 1 for x in np.asarray(fx.dnaAFunctionalBoxStartPositions).reshape(-1)]
    r5_idx = int(fx.dnaAFunctionalBoxIndexs_R5) - 1
    r1234_idxs = [int(x) - 1 for x in np.asarray(fx.dnaAFunctionalBoxIndexs_R1234).reshape(-1)]
    return [(box_starts_0based[r5_idx], 0, dna_a_1mer_gidx)] + [
        (box_starts_0based[idx], 0, dna_a_7mer_gidx) for idx in r1234_idxs
    ]


def test_live_v5_chassis_replication_initiates_from_split_protein_complex_stores_and_conserves_mass() -> None:
    """In `build_karr_chassis_v5`, `karr_replication` MUST read live
    `protein.counts` and `complex.counts` (never shadowed by a disconnected
    anonymous `enzymes` store), emit free-enzyme debits onto `protein.counts`
    and `complex.counts`, credit `boundEnzymes`, and conserve Cohort-1
    `CellMassProjection` protein mass across initiation."""
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()
    projection = CellMassProjection.build(m1, m2, m3)

    engine = build_karr_chassis_v5(m1, m2, m3, time_step_s=1.0)
    rep_proc = engine.processes["karr_replication"]
    rep_store = engine.state.get_path(())

    # Seed assembled DnaA-oriC complex on strand 0 and sufficient ATP/H2O grant
    # on the live engine state, keeping the real fixture-seeded protein.counts
    # and complex.counts intact.
    chrom_store = rep_store.inner["chromosome"]
    chrom_store.inner["complexBoundSites"].set_value(
        SparseTriplet.from_regions(
            _dnaa_oric_entries(),
            shape=rep_proc.chromosome_shape,
        ).to_state()
    )
    alloc_store = rep_store.inner["substrates_allocated"].inner[rep_proc.name]
    alloc_store.inner[rep_proc.atp_wid].set_value(200.0)
    alloc_store.inner[rep_proc.h2o_wid].set_value(200.0)

    # Read the exact state view Vivarium passes into karr_replication.next_update().
    live_full_before = copy.deepcopy(engine.state.get_value())
    mass_before = projection.compute(live_full_before)

    rep_view: dict[str, Any] = {}
    for port in rep_proc.ports_schema():
        path = engine.topology["karr_replication"].get(port, (port,))
        rep_view[port] = engine.state.get_path(path).get_value()

    update = rep_proc.next_update(1.0, rep_view)

    # 1. Initiation MUST actually fire using live complex.counts & protein.counts.
    subs_delta = update.get("substrates", {})
    assert subs_delta.get(rep_proc.atp_wid, 0.0) == -46.0, (
        f"Live v5 chassis karr_replication failed to initiate (ATP delta={subs_delta.get(rep_proc.atp_wid, 0.0)}); "
        "likely shadowed by disconnected anonymous 'enzymes' store"
    )
    assert subs_delta.get(rep_proc.h2o_wid, 0.0) == -46.0

    # 2. Enzyme deltas MUST target split protein.counts / complex.counts, NOT anonymous 'enzymes'.
    assert "enzymes" not in update, (
        f"Live v5 chassis karr_replication wrote to disconnected 'enzymes' port: {update['enzymes']}"
    )
    prot_delta = update.get("protein", {}).get("counts", {})
    cplx_delta = update.get("complex", {}).get("counts", {})
    bound_delta = update.get("boundEnzymes", {})
    assert prot_delta.get(rep_proc.enzyme_wid_beta_clamp_monomer, 0.0) == -4.0
    assert prot_delta.get(rep_proc.enzyme_wid_primase, 0.0) == -2.0
    assert cplx_delta.get(rep_proc.enzyme_wid_helicase, 0.0) == -2.0
    assert cplx_delta.get(rep_proc.enzyme_wid_core, 0.0) == -4.0
    assert cplx_delta.get(rep_proc.enzyme_wid_gamma_complex, 0.0) == -2.0
    assert bound_delta.get(rep_proc.enzyme_wid_helicase, 0.0) == 2.0
    assert bound_delta.get(rep_proc.enzyme_wid_2core_beta_clamp_gamma_complex_primase, 0.0) == 2.0

    # 3. Applying the emitted live-chassis deltas MUST conserve CellMassProjection protein mass.
    live_full_after = copy.deepcopy(live_full_before)
    for wid, delta in prot_delta.items():
        live_full_after["protein"]["counts"][wid] = float(live_full_after["protein"]["counts"].get(wid, 0.0) + delta)
    for wid, delta in cplx_delta.items():
        live_full_after["complex"]["counts"][wid] = float(live_full_after["complex"]["counts"].get(wid, 0.0) + delta)
    for wid, delta in bound_delta.items():
        live_full_after["boundEnzymes"][wid] = float(live_full_after["boundEnzymes"].get(wid, 0.0) + delta)
    for wid, delta in subs_delta.items():
        live_full_after["substrates"][wid] = float(live_full_after["substrates"].get(wid, 0.0) + delta)

    mass_after = projection.compute(live_full_after)
    assert mass_after.protein_mass_g == pytest.approx(mass_before.protein_mass_g, rel=1e-12, abs=1e-24), (
        f"Live v5 chassis initiation broke CellMassProjection protein conservation: "
        f"before={mass_before.protein_mass_g:.6e} g, after={mass_after.protein_mass_g:.6e} g"
    )
    assert mass_after.substrate_mass_g == pytest.approx(mass_before.substrate_mass_g, rel=1e-12, abs=1e-24)


def test_live_v5_chassis_replication_dissociates_free_ssb8mer_from_complex_counts() -> None:
    """In `build_karr_chassis_v5`, free `MG_091_OCTAMER` sitting in `complex.counts`
    MUST be dissociated by `karr_replication` onto `complex.counts` (`-3 -> +6
    MG_091_TETRAMER`), proving split-store dispatch is active on idle ticks too."""
    m1 = km.load_default()
    m2 = tx.load_default()
    m3 = tl.load_default()

    engine = build_karr_chassis_v5(m1, m2, m3, time_step_s=1.0)
    rep_proc = engine.processes["karr_replication"]
    engine.state.get_path(("complex", "counts", rep_proc.enzyme_wid_ssb8mer)).set_value(3.0)

    rep_view: dict[str, Any] = {}
    for port in rep_proc.ports_schema():
        path = engine.topology["karr_replication"].get(port, (port,))
        rep_view[port] = engine.state.get_path(path).get_value()

    update = rep_proc.next_update(1.0, rep_view)
    assert "enzymes" not in update
    cplx_delta = update.get("complex", {}).get("counts", {})
    assert cplx_delta.get(rep_proc.enzyme_wid_ssb8mer, 0.0) == -3.0, (
        f"Live v5 chassis karr_replication ignored MG_091_OCTAMER=3 in complex.counts; update={update}"
    )
    assert cplx_delta.get(rep_proc.enzyme_wid_ssb4mer, 0.0) == 6.0
