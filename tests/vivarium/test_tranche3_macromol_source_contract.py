"""Tranche-3 source-derived regression contract for MacromolecularComplexation.

Independent TEST AUTHOR contract frozen against primary MATLAB source
``MacromolecularComplexation.m``, canonical fixture
``MacromolecularComplexation_flat.mat`` (SHA256 verified at runtime),
``ProteinMonomer_flat.mat``, ``ProteinComplex_flat.mat``, ``Rna_flat.mat``,
``PRE_L25_HONESTY_BASELINE.yaml`` (``MCX-DEVIATIONS``), ``dec-004``
(withdrawn ``closed_form_dominant`` claim), and Cohort-1 physical mass
accounting (``opencell/analysis/cell_mass.py`` at ``3530ac9``).

No production code is modified by this contract. Real source-fidelity gaps
are expected to FAIL RED honestly against ``3530ac9`` (0 errors, 0 skips)
until repaired by an independent implementation pass.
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
from opencell.vivarium.karr_macromolecular_complexation import (  # noqa: E402
    MacromolecularComplexationProcess,
    _closed_form_bounds,
    _per_cluster_mc,
)
from opencell.vivarium.protein_state import COMPARTMENTS, MIGRATED_WIDS  # noqa: E402

assert Path(opencell.__file__).resolve().is_relative_to(_REPO_ROOT), "wrong worktree import"

_FIXTURE_REL = Path("data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat")
_FIXTURE_SHA256 = "658e25f30acd8ea84f7bf4b1b2536bf994ad389d9cb575dfeefbf628fe151f01"
_ACTIVE_WINDOW_SEED0_REL = Path(
    "data/m1_sources/karr_native/macromol_active_window/"
    "per_process_traces_v2/MacromolecularComplexation_100ticks.mat"
)


def _extract_wids(raw: Any) -> list[str]:
    return [str(item) for item in np.atleast_1d(raw).reshape(-1)]


def _cell_vector(handle: h5py.File, group: str, observable: str, tick: int) -> np.ndarray:
    ds = handle[group][observable]
    if ds.ndim == 2 and ds.shape[0] > ds.shape[1]:
        ref = ds[tick, 0]
    elif ds.ndim == 2:
        ref = ds[0, tick]
    else:
        ref = ds[tick]
    return np.asarray(handle[ref][()], dtype=np.float64).reshape(-1)


def _build_allocated_state(
    process: MacromolecularComplexationProcess,
    allocated_by_wid: dict[str, float],
    ambient_by_wid: dict[str, float] | None = None,
) -> dict[str, Any]:
    ambient = ambient_by_wid if ambient_by_wid is not None else allocated_by_wid
    return {
        "substrates": {wid: float(ambient.get(wid, 0.0)) for wid in process.substrate_wids},
        "complex": {
            "counts": {wid: 0.0 for wid in process.complex_wids},
            "compartment_counts": {
                wid: {comp: 0.0 for comp in COMPARTMENTS} for wid in process.complex_wids
            },
        },
        "requests": {process.name: {wid: 0.0 for wid in process.substrate_wids}},
        "substrates_allocated": {
            process.name: {wid: float(allocated_by_wid.get(wid, 0.0)) for wid in process.substrate_wids}
        },
    }


def _apply_numeric_deltas(target: dict[str, Any], delta: dict[str, Any]) -> None:
    for key, value in delta.items():
        if isinstance(value, dict):
            sub = target.get(key)
            if not isinstance(sub, dict):
                sub = {}
                target[key] = sub
            _apply_numeric_deltas(sub, value)
        else:
            target[key] = float(target.get(key, 0.0)) + float(value)


@pytest.fixture(scope="module")
def primary_fixtures() -> dict[str, Any]:
    mcx_path = _REPO_ROOT / _FIXTURE_REL
    actual_sha = hashlib.sha256(mcx_path.read_bytes()).hexdigest()
    assert actual_sha == _FIXTURE_SHA256, f"unexpected MCX fixture hash: {actual_sha}"

    mcx = loadmat(str(mcx_path), simplify_cells=True)["data"]["fixture"]
    pc = loadmat(
        str(_REPO_ROOT / "data/karr_fixtures/per_process/ProteinComplex_flat.mat"),
        simplify_cells=True,
    )["data"]["fixture"]
    pm = loadmat(
        str(_REPO_ROOT / "data/karr_fixtures/per_process/ProteinMonomer_flat.mat"),
        simplify_cells=True,
    )["data"]["fixture"]
    rna = loadmat(
        str(_REPO_ROOT / "data/karr_fixtures/per_process/Rna_flat.mat"),
        simplify_cells=True,
    )["data"]["fixture"]

    sub_wids = _extract_wids(mcx["substrateWholeCellModelIDs"])
    cpx_wids = _extract_wids(mcx["complexWholeCellModelIDs"])
    comp = np.asarray(mcx["complexComposition"], dtype=np.int64)
    s2n = np.asarray(mcx["substrates2complexNetworks"], dtype=np.int64).reshape(-1)
    c2n = np.asarray(mcx["complexs2complexNetworks"], dtype=np.int64).reshape(-1)
    sub_mw = np.asarray(mcx["substrateMolecularWeights"], dtype=np.float64).reshape(-1)

    cpx_comp_idx = np.asarray(mcx["complexCompartmentIndexs"], dtype=np.int64).reshape(-1)
    cpx_gidx = np.asarray(mcx["complexGlobalIndexs"], dtype=np.int64).reshape(-1) - 1
    cpx_comp_syms = tuple(COMPARTMENTS[int(ci) - 1] for ci in cpx_comp_idx)

    mon_lidx = np.asarray(mcx["substrateMonomerLocalIndexs"], dtype=np.int64).reshape(-1) - 1
    mon_comp_idx = np.asarray(mcx["substrateMonomerCompartmentIndexs"], dtype=np.int64).reshape(-1)
    rna_lidx = np.asarray(mcx["substrateRNALocalIndexs"], dtype=np.int64).reshape(-1) - 1
    rna_comp_idx = np.asarray(mcx["substrateRNACompartmentIndexs"], dtype=np.int64).reshape(-1)

    sub_comp_idx = np.zeros(len(sub_wids), dtype=np.int64)
    sub_kinds = [""] * len(sub_wids)
    for local_i, ci in zip(mon_lidx, mon_comp_idx, strict=True):
        sub_comp_idx[int(local_i)] = int(ci)
        sub_kinds[int(local_i)] = "monomer"
    for local_i, ci in zip(rna_lidx, rna_comp_idx, strict=True):
        sub_comp_idx[int(local_i)] = int(ci)
        sub_kinds[int(local_i)] = "rna"
    assert np.all(sub_comp_idx > 0)
    sub_comp_syms = tuple(COMPARTMENTS[int(ci) - 1] for ci in sub_comp_idx)

    pc_mw = np.asarray(pc["molecularWeights"], dtype=np.float64).reshape(-1)
    pc_nascent_mw = np.asarray([float(pc_mw[int(g)]) for g in cpx_gidx], dtype=np.float64)

    return {
        "sub_wids": sub_wids,
        "cpx_wids": cpx_wids,
        "comp": comp,
        "s2n": s2n,
        "c2n": c2n,
        "sub_mw": sub_mw,
        "cpx_comp_idx": cpx_comp_idx,
        "cpx_comp_syms": cpx_comp_syms,
        "sub_comp_idx": sub_comp_idx,
        "sub_comp_syms": sub_comp_syms,
        "sub_kinds": tuple(sub_kinds),
        "mon_lidx": mon_lidx,
        "rna_lidx": rna_lidx,
        "pc_nascent_mw": pc_nascent_mw,
        "pm_fixture": pm,
        "pc_fixture": pc,
        "rna_fixture": rna,
    }


@pytest.fixture(scope="module")
def mass_projection() -> CellMassProjection:
    return CellMassProjection.build(km.load_default(), tx.load_default(), tl.load_default())


# ---------------------------------------------------------------------------
# RED CONTRACT 1: MCX-DEVIATIONS / MCX-S4-04 — No silent cluster-1 MC fallback
# ---------------------------------------------------------------------------
def test_cluster1_forbids_silent_mc_fallback_and_preserves_rng(primary_fixtures: dict[str, Any]) -> None:
    """MacromolecularComplexation.m:177-205,294-296 executes buildProteinComplexs_bounds
    exclusively on network 1 (every network-1 substrate has exact row-nnz == 1).
    OC MUST NOT silently fall back to _per_cluster_mc when cluster-1 disjointness
    is violated; it must fail closed with ValueError without advancing self._rng.
    """
    comp = primary_fixtures["comp"]
    s2n = primary_fixtures["s2n"]
    c2n = primary_fixtures["c2n"]

    # Primary-fixture invariant: all 206 cluster-1 substrates belong to exactly 1 complex.
    stoich1 = comp[np.ix_(s2n == 1, c2n == 1)]
    assert stoich1.shape == (206, 145)
    assert np.all(np.sum(stoich1 > 0, axis=1) == 1)

    process = MacromolecularComplexationProcess({"rng_seed": 7})
    c1_cpx = np.flatnonzero(process.complexes2net == 1)
    c1_sub = np.flatnonzero(process.substrates2net == 1)
    # Introduce a deliberate shared-substrate conflict between the first two cluster-1 complexes.
    conflicting_sub = int(c1_sub[np.flatnonzero(process.complex_composition[c1_sub, c1_cpx[0]] > 0)[0]])
    corrupted = process.complex_composition.copy()
    corrupted[conflicting_sub, c1_cpx[1]] = max(1, int(corrupted[conflicting_sub, c1_cpx[0]]))
    process.complex_composition = corrupted

    # Grant enough of every other subunit for both complexes, but only enough of the
    # conflicting subunit for ONE complex so naive bounds would overconsume.
    grants = {wid: 0.0 for wid in process.substrate_wids}
    for cidx in (int(c1_cpx[0]), int(c1_cpx[1])):
        for sidx in np.flatnonzero(corrupted[:, cidx] > 0):
            grants[process.substrate_wids[int(sidx)]] = float(corrupted[int(sidx), cidx] * 2)
    grants[process.substrate_wids[conflicting_sub]] = float(corrupted[conflicting_sub, c1_cpx[0]])

    rng_state_before = deepcopy(process._rng.bit_generator.state)
    state = _build_allocated_state(process, grants)

    with pytest.raises(ValueError, match="(?i)cluster|disjoint|overlap|network"):
        process.next_update(1.0, state)

    assert process._rng.bit_generator.state == rng_state_before


# ---------------------------------------------------------------------------
# RED CONTRACT 2: Exact MATLAB collision-theory rate normalization (no floor)
# ---------------------------------------------------------------------------
def test_collision_theory_rates_do_not_clamp_sub_unit_mean_availability() -> None:
    """MacromolecularComplexation.m:373 computes:
        rates = prod((totalProteinMonomers ./ mean(totalProteinMonomers)) .^ stoich, 1)'
    without clamping mean(totalProteinMonomers) to >= 1.0.

    For available = [1, 1, 0, 0] (mean = 0.5) and stoich = [[1, 1], [0, 1], [0, 0], [0, 0]]:
      - exact MATLAB: r0 = (1/0.5)^1 = 2.0, r1 = (1/0.5)^2 = 4.0 -> P(c1) = 2/3 ≈ 0.6667
      - clamped mean=1.0 bug: r0 = 1.0, r1 = 1.0 -> P(c1) = 0.5000 (>22 SE away at N=4000).
    """
    sub_avail = np.array([1, 1, 0, 0], dtype=np.int64)
    stoich = np.array([[1, 1], [0, 1], [0, 0], [0, 0]], dtype=np.int64)

    n_trials = 4000
    streams = np.random.SeedSequence(20261128).spawn(n_trials)
    c1_wins = 0
    for seq in streams:
        formed = _per_cluster_mc(sub_avail, stoich, np.random.default_rng(seq), 1.0)
        assert int(np.sum(formed)) == 1
        c1_wins += int(formed[1])

    empirical_p1 = c1_wins / n_trials
    expected_p1 = 2.0 / 3.0
    assert abs(empirical_p1 - expected_p1) < 0.03, (
        f"sub-unit mean collision-theory probability mismatch: empirical={empirical_p1:.4f}, "
        f"expected MATLAB exact={expected_p1:.4f} (clamped mean>=1.0 produces ~0.5000)"
    )


# ---------------------------------------------------------------------------
# RED CONTRACT 3: Fixture compartment & substrate-kind metadata exposure
# ---------------------------------------------------------------------------
def test_process_exposes_source_compartment_and_substrate_kind_metadata(
    primary_fixtures: dict[str, Any],
) -> None:
    """MacromolecularComplexation.m:149-153 and MacromolecularComplexation_flat.mat
    bind every complex to its KB compartment (120 'c', 27 'm') and every substrate
    to its species class (208 monomers across 164 'c' / 6 'e' / 38 'm'; 2 mature
    RNAs in 'c') and molecular weight. Process MUST expose these source-derived
    mappings without flattening.
    """
    process = MacromolecularComplexationProcess({"rng_seed": 0})

    for attr in (
        "complex_compartments",
        "substrate_compartments",
        "substrate_kinds",
        "substrate_molecular_weights",
    ):
        assert hasattr(process, attr), f"MacromolecularComplexationProcess missing source attribute {attr!r}"

    assert tuple(process.complex_compartments) == primary_fixtures["cpx_comp_syms"]
    assert tuple(process.substrate_compartments) == primary_fixtures["sub_comp_syms"]
    assert tuple(process.substrate_kinds) == primary_fixtures["sub_kinds"]
    np.testing.assert_allclose(
        np.asarray(process.substrate_molecular_weights, dtype=np.float64),
        primary_fixtures["sub_mw"],
        rtol=0.0,
        atol=0.0,
    )

    assert sum(c == "c" for c in process.complex_compartments) == 120
    assert sum(c == "m" for c in process.complex_compartments) == 27
    assert sum(k == "rna" for k in process.substrate_kinds) == 2
    assert sum(k == "monomer" for k in process.substrate_kinds) == 208


# ---------------------------------------------------------------------------
# RED CONTRACT 4: MCX-S5-01 — Real compartment preservation on complex outputs
# ---------------------------------------------------------------------------
def test_complex_outputs_preserve_source_compartments_without_flattening(
    primary_fixtures: dict[str, Any],
) -> None:
    """MacromolecularComplexation.m:149-153,216,235 writes each formed complex to its
    exact KB compartment (cytosol 'c' or membrane 'm'). Multi-compartment and
    cross-compartment assembly MUST emit compartment-indexed deltas under
    complex.compartment_counts[wid][comp] with zero cross-compartment leakage and
    exact agreement with compatibility complex.counts[wid].
    """
    process = MacromolecularComplexationProcess({"rng_seed": 11})
    schema = process.ports_schema()
    assert "compartment_counts" in schema["complex"], (
        "ports_schema()['complex'] must declare 'compartment_counts' to preserve source compartments"
    )

    sub_wids = primary_fixtures["sub_wids"]
    cpx_wids = primary_fixtures["cpx_wids"]
    comp = primary_fixtures["comp"]
    cpx_comp_map = dict(zip(cpx_wids, primary_fixtures["cpx_comp_syms"], strict=True))

    # Exercise: cytosolic homodimer ('c'), membrane dimer ('m'), cross-compartment
    # membrane pentamer ('e'+'c'+'m' -> 'm'), cytosolic RNP (RNA+monomer -> 'c'),
    # and competitive network-2 membrane pentamers ('c'+'m' -> 'm').
    target_c1 = {
        "MG_005_DIMER": 2,                   # comp 'c'
        "MG_014_015_DIMER": 3,               # comp 'm'
        "MG_040_119_120_121_PENTAMER": 1,    # comp 'm' (subunits in 'e', 'c', 'm')
        "MG_0001_048": 1,                    # comp 'c' (RNA MG_0001 + monomer)
    }
    assert cpx_comp_map["MG_005_DIMER"] == "c"
    assert cpx_comp_map["MG_014_015_DIMER"] == "m"
    assert cpx_comp_map["MG_040_119_120_121_PENTAMER"] == "m"
    assert cpx_comp_map["MG_0001_048"] == "c"
    assert cpx_comp_map["MG_041_062_429_PENTAMER"] == "m"
    assert cpx_comp_map["MG_041_069_429_PENTAMER"] == "m"

    grants: dict[str, float] = {}
    for cpx_wid, copies in target_c1.items():
        cidx = cpx_wids.index(cpx_wid)
        for sidx in np.flatnonzero(comp[:, cidx] > 0):
            wid = sub_wids[int(sidx)]
            grants[wid] = grants.get(wid, 0.0) + float(comp[int(sidx), cidx] * copies)
    # Add network-2 pool supporting exactly 1 competitive pentamer ('m').
    grants["MG_041_MONOMER"] = 10.0
    grants["MG_062_MONOMER"] = 10.0
    grants["MG_069_MONOMER"] = 10.0
    grants["MG_429_MONOMER"] = 2.0

    update = process.next_update(1.0, _build_allocated_state(process, grants))
    assert "compartment_counts" in update["complex"], (
        "next_update must emit complex.compartment_counts preserving KB compartments"
    )
    comp_counts = update["complex"]["compartment_counts"]
    flat_counts = update["complex"]["counts"]

    # Every formed complex must appear ONLY in its exact source compartment.
    assert set(comp_counts.keys()) == set(flat_counts.keys())
    for cpx_wid, flat_val in flat_counts.items():
        expected_comp = cpx_comp_map[cpx_wid]
        per_comp = comp_counts[cpx_wid]
        assert set(per_comp.keys()) == {expected_comp}, (
            f"complex {cpx_wid} leaked outside source compartment {expected_comp!r}: {per_comp}"
        )
        assert float(per_comp[expected_comp]) == float(flat_val)

    for cpx_wid, expected_copies in target_c1.items():
        assert comp_counts[cpx_wid][cpx_comp_map[cpx_wid]] == float(expected_copies)

    net2_formed = sum(
        float(comp_counts.get(wid, {}).get("m", 0.0))
        for wid in ("MG_041_062_429_PENTAMER", "MG_041_069_429_PENTAMER")
    )
    assert net2_formed == 1.0


# ---------------------------------------------------------------------------
# RED CONTRACT 5: Explicit np.random.Generator in network-2 (no global RNG)
# ---------------------------------------------------------------------------
def test_network2_uses_explicit_generator_without_global_rng_mutation() -> None:
    """Stochastic RNG discipline + dec-004: MacromolecularComplexationProcess MUST
    accept an explicit np.random.Generator via parameters={'rng': gen}, drive
    competitive network-2 sampling through it (no deterministic closed-form
    shortcut), and never mutate process-global np.random state.
    """
    grants = {
        "MG_041_MONOMER": 10.0,
        "MG_062_MONOMER": 20.0,
        "MG_069_MONOMER": 20.0,
        "MG_429_MONOMER": 2.0,
    }
    global_before = np.random.get_state()

    n_runs = 32
    streams = np.random.SeedSequence(2026112801).spawn(n_runs)
    c22_wins = 0
    c23_wins = 0
    for seq in streams:
        gen = np.random.default_rng(seq)
        proc = MacromolecularComplexationProcess({"rng": gen})
        assert proc._rng is gen, (
            "MacromolecularComplexationProcess must honor explicit parameters['rng'] Generator"
        )
        update = proc.next_update(1.0, _build_allocated_state(proc, grants))
        d22 = int(update["complex"]["counts"].get("MG_041_062_429_PENTAMER", 0.0))
        d23 = int(update["complex"]["counts"].get("MG_041_069_429_PENTAMER", 0.0))
        assert d22 + d23 == 1
        c22_wins += d22
        c23_wins += d23

    global_after = np.random.get_state()
    assert global_before[0] == global_after[0]
    assert np.array_equal(global_before[1], global_after[1])
    assert global_before[2:] == global_after[2:]

    # Under exact symmetric rates P(22) == P(23) == 0.5, both competitors must win
    # across 32 independent spawned Generators (forbids closed-form shortcut & fixed seed).
    assert c22_wins > 0 and c23_wins > 0
    assert 6 <= c22_wins <= 26, f"unexpected symmetric network-2 split: {c22_wins}/{n_runs}"


# ---------------------------------------------------------------------------
# RED CONTRACT 6: Cohort-1 (3530ac9) physical mass conservation across assembly
# ---------------------------------------------------------------------------
def test_physical_mass_conservation_across_monomer_rna_to_complex_transitions(
    primary_fixtures: dict[str, Any],
    mass_projection: CellMassProjection,
) -> None:
    """Cohort-1 physical ProteinComplex accounting (opencell/analysis/cell_mass.py at
    3530ac9): assembling monomers and RNAs into complexes MUST decrement the real
    physical pools (protein.counts for non-migrated cytosolic monomers,
    protein.compartment_counts['mature'][wid][comp] for migrated 'e'/'m' monomers
    without ever writing migrated WIDs into flat protein.counts, and
    rna.modified_counts for mature RNAs) so CellMassProjection.compute conserves
    exact dry mass (zero phantom mass creation).
    """
    process = MacromolecularComplexationProcess({"rng_seed": 17})
    sub_wids = primary_fixtures["sub_wids"]
    cpx_wids = primary_fixtures["cpx_wids"]
    comp = primary_fixtures["comp"]
    sub_comp_map = dict(zip(sub_wids, primary_fixtures["sub_comp_syms"], strict=True))
    sub_kind_map = dict(zip(sub_wids, primary_fixtures["sub_kinds"], strict=True))
    migrated = frozenset(MIGRATED_WIDS)

    # All 5 selected complex classes have exact zero mature-vs-nascent MW delta
    # (no downstream prosthetic-group addition) and span every physical store path:
    #   - MG_005_DIMER: non-migrated 'c' monomer -> 'c' complex
    #   - MG_014_015_DIMER: migrated 'm' monomers -> 'm' complex
    #   - MG_040_119_120_121_PENTAMER: migrated 'e'+'m' + non-migrated 'c' -> 'm' complex
    #   - MG_0001_048: mature RNA ('c') + non-migrated 'c' monomer -> 'c' complex
    #   - Network-2 pentamers: non-migrated 'c' + migrated 'm' -> 'm' complex
    grants: dict[str, float] = {}
    for cpx_wid, copies in (
        ("MG_005_DIMER", 2),
        ("MG_014_015_DIMER", 2),
        ("MG_040_119_120_121_PENTAMER", 1),
        ("MG_0001_048", 1),
    ):
        cidx = cpx_wids.index(cpx_wid)
        for sidx in np.flatnonzero(comp[:, cidx] > 0):
            wid = sub_wids[int(sidx)]
            grants[wid] = grants.get(wid, 0.0) + float(comp[int(sidx), cidx] * copies)
    grants["MG_041_MONOMER"] = 6.0
    grants["MG_062_MONOMER"] = 6.0
    grants["MG_069_MONOMER"] = 6.0
    grants["MG_429_MONOMER"] = 2.0

    # Seed physical stores with exact starting inventory matching the grants.
    state: dict[str, Any] = _build_allocated_state(process, grants)
    state["protein"] = {
        "counts": {},
        "compartment_counts": {"mature": {}},
    }
    state["rna"] = {"modified_counts": {}}
    for wid, count in grants.items():
        if sub_kind_map[wid] == "rna":
            state["rna"]["modified_counts"][wid] = float(count)
        elif wid in migrated:
            state["protein"]["compartment_counts"]["mature"][wid] = {
                c: (float(count) if c == sub_comp_map[wid] else 0.0) for c in COMPARTMENTS
            }
        else:
            state["protein"]["counts"][wid] = float(count)

    before_mass = mass_projection.compute(state)
    assert before_mass.total_g > 0.0
    assert before_mass.extra["protein_complex_da"] == 0.0

    update = process.next_update(1.0, state)
    assert sum(update["complex"]["counts"].values()) == 7.0

    # Guard against ProteinFlatProjectionWriteError: migrated monomer WIDs MUST NEVER
    # be written into flat update['protein']['counts'].
    flat_protein_delta = update.get("protein", {}).get("counts", {})
    illegal_migrated_flat = set(flat_protein_delta) & migrated
    assert not illegal_migrated_flat, (
        f"migrated monomer WIDs written to derived flat protein.counts: {sorted(illegal_migrated_flat)}"
    )

    # Physical monomer & RNA decrements must be present and match complex stoichiometry.
    assert flat_protein_delta, "non-migrated cytosolic monomer decrements missing from update['protein']['counts']"
    migrated_delta = update.get("protein", {}).get("compartment_counts", {}).get("mature", {})
    assert migrated_delta, (
        "migrated 'e'/'m' monomer decrements missing from update['protein']['compartment_counts']['mature']"
    )
    rna_delta = update.get("rna", {}).get("modified_counts", {})
    assert rna_delta.get("MG_0001") == -1.0, f"expected mature RNA MG_0001 delta -1.0, got {rna_delta}"

    # Apply deltas to a copy of physical state and assert exact Cohort-1 dry-mass conservation.
    after_state = deepcopy(state)
    _apply_numeric_deltas(after_state, update)

    after_mass = mass_projection.compute(after_state)
    added_complex_da = after_mass.extra["protein_complex_da"] - before_mass.extra["protein_complex_da"]
    assert added_complex_da > 0.0
    assert after_mass.total_g == pytest.approx(before_mass.total_g, rel=1e-12, abs=0.0), (
        f"physical dry mass not conserved across complexation: "
        f"before={before_mass.total_g:.15e} g, after={after_mass.total_g:.15e} g, "
        f"delta={(after_mass.total_g - before_mass.total_g):.15e} g, "
        f"added_complex_da={added_complex_da:.3f} Da"
    )


# ---------------------------------------------------------------------------
# BASELINE LOCK 7: Grant-bounded gating & zero-grant anti-oracle control
# ---------------------------------------------------------------------------
def test_grant_bounded_gating_and_zero_grant_anti_oracle_control() -> None:
    """Zero-grant anti-oracle control + partial-grant upper bound: abundant ambient
    substrates MUST NOT be consumed when substrates_allocated is zero, and partial
    grants strictly bound per-substrate consumption and RNG advancement.
    """
    process = MacromolecularComplexationProcess({"rng_seed": 23})
    abundant_ambient = {wid: 500.0 for wid in process.substrate_wids}

    # Anti-oracle zero-grant control: 0 grants + abundant ambient -> 0 complexes, 0 RNG draws.
    rng_before = deepcopy(process._rng.bit_generator.state)
    zero_update = process.next_update(
        1.0, _build_allocated_state(process, {}, ambient_by_wid=abundant_ambient)
    )
    assert zero_update["substrates"] == {}
    assert zero_update["complex"]["counts"] == {}
    assert process._rng.bit_generator.state == rng_before

    # Partial-grant bound: grant enough for 3 MG_014_015_DIMER + 1 network-2 pentamer
    # while ambient holds 500 of every substrate.
    partial_grants = {
        "MG_014_MONOMER": 3.0,
        "MG_015_MONOMER": 3.0,
        "MG_041_MONOMER": 1.0,
        "MG_062_MONOMER": 2.0,
        "MG_069_MONOMER": 2.0,
        "MG_429_MONOMER": 2.0,
    }
    partial_update = process.next_update(
        1.0, _build_allocated_state(process, partial_grants, ambient_by_wid=abundant_ambient)
    )
    assert partial_update["complex"]["counts"].get("MG_014_015_DIMER", 0.0) == 3.0
    net2_total = sum(
        partial_update["complex"]["counts"].get(wid, 0.0)
        for wid in ("MG_041_062_429_PENTAMER", "MG_041_069_429_PENTAMER")
    )
    assert net2_total == 1.0
    for wid, delta in partial_update["substrates"].items():
        assert delta <= 0.0
        assert -delta <= partial_grants.get(wid, 0.0)


# ---------------------------------------------------------------------------
# BASELINE LOCK 8: Full 147-complex / 2-network coverage & active-window net-2
# ---------------------------------------------------------------------------
def test_full_composition_coverage_across_all_147_complexes_and_both_networks(
    primary_fixtures: dict[str, Any],
) -> None:
    """Verify full composition coverage (210 substrates -> 147 complexes across both
    disconnected networks), exact nascent Dalton conservation across all 147
    complexes, exact closed-form network-1 output with zero RNG advancement when
    network-2 is inactive, and unbiased MATLAB collision-theory network-2 sampling
    on real active-window Karr seed-0 trigger-tick availability (dec-004 guard).
    """
    sub_wids = primary_fixtures["sub_wids"]
    cpx_wids = primary_fixtures["cpx_wids"]
    comp = primary_fixtures["comp"]
    s2n = primary_fixtures["s2n"]
    c2n = primary_fixtures["c2n"]

    # Source nascent MW identity across ALL 147 complexes (exact 0.0 Da residual).
    expected_nascent_mw = comp.T @ primary_fixtures["sub_mw"]
    np.testing.assert_allclose(
        primary_fixtures["pc_nascent_mw"], expected_nascent_mw, rtol=0.0, atol=1e-9
    )

    process = MacromolecularComplexationProcess({"rng_seed": 5})
    assert process.substrate_wids == sub_wids
    assert process.complex_wids == cpx_wids
    assert np.array_equal(process.complex_composition, comp)
    assert np.array_equal(process.substrates2net, s2n)
    assert np.array_equal(process.complexes2net, c2n)

    # Full network-1 coverage: supply exact 2x stoichiometric requirement for all 145
    # network-1 complexes while keeping network-2 E1 = 0 -> all 145 complexes form
    # exactly 2 copies, all 206 network-1 substrates are consumed, 0 RNG draws.
    c1_grants: dict[str, float] = {}
    for sidx in np.flatnonzero(s2n == 1):
        c1_grants[sub_wids[int(sidx)]] = float(2 * np.sum(comp[int(sidx), c2n == 1]))
    rng_before = deepcopy(process._rng.bit_generator.state)
    c1_update = process.next_update(1.0, _build_allocated_state(process, c1_grants))
    assert process._rng.bit_generator.state == rng_before

    formed_c1 = {wid: c1_update["complex"]["counts"].get(wid, 0.0) for wid in cpx_wids}
    for idx, wid in enumerate(cpx_wids):
        assert formed_c1[wid] == (2.0 if c2n[idx] == 1 else 0.0)
    assert len(c1_update["substrates"]) == 206

    # Real active-window seed-0 trigger-tick network-2 availability from tracked trace.
    trace_path = _REPO_ROOT / _ACTIVE_WINDOW_SEED0_REL
    assert trace_path.exists(), f"missing tracked active-window trace: {trace_path}"
    with h5py.File(trace_path, "r") as handle:
        before_sub = _cell_vector(handle, "states_before", "substrates", 0)
        before_cpx = _cell_vector(handle, "states_before", "complexs", 0)
        after_cpx = _cell_vector(handle, "states_after", "complexs", 0)
    assert int(round((after_cpx[22] - before_cpx[22]) + (after_cpx[23] - before_cpx[23]))) >= 1

    net2_sub_idx = np.flatnonzero(s2n == 2)
    net2_cpx_idx = np.flatnonzero(c2n == 2)
    net2_stoich = comp[np.ix_(net2_sub_idx, net2_cpx_idx)]
    net2_avail = np.asarray(before_sub[net2_sub_idx], dtype=np.int64)
    assert np.all(_closed_form_bounds(net2_avail, net2_stoich) >= 1)

    # Exact MATLAB collision-theory probability for seed-0 trigger tick.
    mean_avail = float(np.mean(net2_avail))
    exact_rates = np.array(
        [
            float(np.prod(np.power(net2_avail / mean_avail, net2_stoich[:, col], dtype=np.float64)))
            for col in range(net2_stoich.shape[1])
        ],
        dtype=np.float64,
    )
    expected_p22 = float(exact_rates[0] / np.sum(exact_rates))

    n_draws = 1000
    wins_22 = 0
    for seq in np.random.SeedSequence(2026112802).spawn(n_draws):
        formed = _per_cluster_mc(net2_avail, net2_stoich, np.random.default_rng(seq), 1.0)
        assert int(np.sum(formed)) == 1
        wins_22 += int(formed[0])
    empirical_p22 = wins_22 / n_draws
    assert 0 < wins_22 < n_draws, "network-2 must remain genuinely stochastic (dec-004)"
    assert abs(empirical_p22 - expected_p22) < 0.05, (
        f"active-window seed-0 network-2 empirical P(22)={empirical_p22:.4f} vs "
        f"MATLAB exact={expected_p22:.4f}"
    )
