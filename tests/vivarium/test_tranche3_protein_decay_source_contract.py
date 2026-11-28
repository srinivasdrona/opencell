"""Frozen primary-source regression contract for Karr ProteinDecay (Tranche 3 / Cohort 3).

Authoritative primary sources (verified directly, not from derived summaries):
- MATLAB process:
    `data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/ProteinDecay.m`
    - `calcResourceRequirements_Current` (lines 487-529)
    - `evolveState` (lines 532-538)
    - `evolveState_MisfoldProteins` (lines 540-588)
    - `evolveState_RefoldProteins` (lines 590-664)
    - `evolveState_DegradeComplexes` (lines 666-754)
    - `evolveState_DegradeAbortedPolypeptides` (lines 756-833)
    - `evolveState_DegradeMonomers` (lines 835-915)
- MATLAB state & KB helpers:
    - `Compartment.m` / `KnowledgeBase.m`: 6 compartments `('c', 'd', 'e', 'm', 'tc', 'tm')`
      -> 0-based columns `c=0, d=1, e=2, m=3, tc=4, tm=5`
    - `ProteinMonomer.m` (state & kb), `ProteinComplex.m` (state), `Polypeptide.m` (state)
    - `@Simulation/evolveState.m` (lines 63-70): per-process allocator grant bounding
- Primary fixture:
    `data/karr_fixtures/per_process/ProteinDecay_flat.mat`

Every index, stoichiometry matrix, rate, cleavage count, half-life, and sequence
is loaded from `ProteinDecay_flat.mat` at runtime (no naked biology numbers).
Synthetic molecule counts below are controlled causal interventions.
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import Any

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

from opencell.vivarium.karr_protein_decay_light import ProteinDecayLightProcess  # noqa: E402
from opencell.vivarium.karr_request_calculators import RequestCalculatorPD  # noqa: E402
from opencell.vivarium.protein_state import COMPARTMENTS  # noqa: E402

_PROC_KEY = ProteinDecayLightProcess.name
_FIXTURE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "ProteinDecay_flat.mat"

# Canonical 6-compartment columns verified against KnowledgeBase.m & protein_state.COMPARTMENTS
_COL_C = COMPARTMENTS.index("c")
_COL_D = COMPARTMENTS.index("d")
_COL_E = COMPARTMENTS.index("e")
_COL_M = COMPARTMENTS.index("m")
_COL_TC = COMPARTMENTS.index("tc")
_COL_TM = COMPARTMENTS.index("tm")

_MONOMER_FORM_NAMES = (
    "nascent",
    "processedI",
    "processedII",
    "signalSequence",
    "folded",
    "mature",
    "inactivated",
    "bound",
    "misfolded",
    "damaged",
)
_COMPLEX_FORM_NAMES = (
    "nascent",
    "mature",
    "inactivated",
    "bound",
    "misfolded",
    "damaged",
)
_AA_BASES = "ARNDCQEGHILKMFPSTWYV"
_LN2 = math.log(2.0)


class _DeterministicHighPoissonRng:
    """Deterministic stub used only for the legacy complex_wid_filter clipping check."""

    def __init__(self, value: int) -> None:
        self._value = int(value)

    def poisson(self, lam: np.ndarray) -> np.ndarray:
        arr = np.asarray(lam, dtype=np.float64)
        return np.full(arr.shape, self._value, dtype=np.int64)

    def random(self, size: tuple[int, ...] | int | None = None) -> np.ndarray | float:
        if size is None:
            return 0.5
        return np.full(size, 0.5, dtype=np.float64)

    def permutation(self, n: int) -> np.ndarray:
        return np.arange(int(n), dtype=np.int64)


def _str_tuple(raw: Any) -> tuple[str, ...]:
    return tuple(str(x) for x in np.asarray(raw, dtype=object).ravel())


def _int_vec(raw: Any) -> np.ndarray:
    return np.asarray(raw, dtype=np.int64).reshape(-1)


def _coerce_seq(raw: Any) -> str:
    val = raw
    while isinstance(val, np.ndarray):
        if val.size == 0:
            return ""
        val = val.flat[0]
    return str(val)


@dataclass(frozen=True)
class _FixtureSpec:
    substrate_wids: tuple[str, ...]
    enzyme_wids: tuple[str, ...]
    rna_wids: tuple[str, ...]
    monomer_state_wids: tuple[str, ...]
    complex_state_wids: tuple[str, ...]
    monomer_base_wids: tuple[str, ...]
    complex_base_wids: tuple[str, ...]
    n_compartments: int
    monomer_decay_reactions: np.ndarray
    complex_decay_reactions: np.ndarray
    monomer_lon_cleavages: np.ndarray
    complex_monomer_comp: np.ndarray
    complex_rna_comp: np.ndarray
    complex_indexs_modified: frozenset[int]
    monomer_half_lives: np.ndarray
    complex_half_lives: np.ndarray
    monomer_compartments: np.ndarray
    complex_compartments: np.ndarray
    monomer_form_indices: dict[str, np.ndarray]
    complex_form_indices: dict[str, np.ndarray]
    monomer_aa_sequences: tuple[str, ...]
    proteolysis_tag_seq: str
    idx_atp: int
    idx_adp: int
    idx_pi: int
    idx_h: int
    idx_h2o: int
    idx_amino_acids: np.ndarray
    idx_clpb: int
    idx_lon: int
    idx_ftsh: int
    idx_peptidases: np.ndarray
    protein_misfolding_rate: float
    lon_specific_rate: float
    lon_energy_cost: float
    ftsh_specific_rate: float
    ftsh_energy_cost: float
    ftsh_fragment_length: float


@cache
def _fixture_spec() -> _FixtureSpec:
    fx = loadmat(str(_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)["data"].fixture
    states = {
        getattr(st, "x_class_", ""): st for st in np.asarray(fx.states, dtype=object).ravel()
    }
    pm = states["edu.stanford.covert.cell.sim.state.ProteinMonomer"]
    pc = states["edu.stanford.covert.cell.sim.state.ProteinComplex"]
    pp = states["edu.stanford.covert.cell.sim.state.Polypeptide"]

    monomer_form_indices = {
        "nascent": _int_vec(pm.nascentIndexs) - 1,
        "processedI": _int_vec(pm.processedIIndexs) - 1,
        "processedII": _int_vec(pm.processedIIIndexs) - 1,
        "signalSequence": _int_vec(pm.signalSequenceIndexs) - 1,
        "folded": _int_vec(pm.foldedIndexs) - 1,
        "mature": _int_vec(pm.matureIndexs) - 1,
        "inactivated": _int_vec(pm.inactivatedIndexs) - 1,
        "bound": _int_vec(pm.boundIndexs) - 1,
        "misfolded": _int_vec(pm.misfoldedIndexs) - 1,
        "damaged": _int_vec(pm.damagedIndexs) - 1,
    }
    complex_form_indices = {
        "nascent": _int_vec(pc.nascentIndexs) - 1,
        "mature": _int_vec(pc.matureIndexs) - 1,
        "inactivated": _int_vec(pc.inactivatedIndexs) - 1,
        "bound": _int_vec(pc.boundIndexs) - 1,
        "misfolded": _int_vec(pc.misfoldedIndexs) - 1,
        "damaged": _int_vec(pc.damagedIndexs) - 1,
    }
    monomer_state_wids = _str_tuple(pm.wholeCellModelIDs)
    complex_state_wids = _str_tuple(pc.wholeCellModelIDs)

    return _FixtureSpec(
        substrate_wids=_str_tuple(fx.substrateWholeCellModelIDs),
        enzyme_wids=_str_tuple(fx.enzymeWholeCellModelIDs),
        rna_wids=_str_tuple(fx.rnaWholeCellModelIDs),
        monomer_state_wids=monomer_state_wids,
        complex_state_wids=complex_state_wids,
        monomer_base_wids=tuple(monomer_state_wids[i] for i in monomer_form_indices["mature"]),
        complex_base_wids=tuple(complex_state_wids[i] for i in complex_form_indices["mature"]),
        n_compartments=int(np.asarray(fx.monomers).shape[1]),
        monomer_decay_reactions=np.asarray(fx.monomerDecayReactions, dtype=np.int64),
        complex_decay_reactions=np.asarray(fx.complexDecayReactions, dtype=np.int64),
        monomer_lon_cleavages=_int_vec(fx.monomerLonProteaseCleavages),
        complex_monomer_comp=np.asarray(fx.proteinComplexMonomerComposition, dtype=np.int64),
        complex_rna_comp=np.asarray(fx.proteinComplexRNAComposition, dtype=np.int64),
        complex_indexs_modified=frozenset((_int_vec(fx.complexIndexs_modified) - 1).tolist()),
        monomer_half_lives=np.asarray(pm.halfLives, dtype=np.float64).reshape(-1),
        complex_half_lives=np.asarray(pc.halfLives, dtype=np.float64).reshape(-1),
        monomer_compartments=_int_vec(pm.compartments),
        complex_compartments=_int_vec(pc.compartments),
        monomer_form_indices=monomer_form_indices,
        complex_form_indices=complex_form_indices,
        monomer_aa_sequences=tuple(
            _coerce_seq(s) for s in np.asarray(pp.monomerAASequences, dtype=object).ravel()
        ),
        proteolysis_tag_seq=_coerce_seq(pp.proteolysisTagAASequence),
        idx_atp=int(fx.substrateIndexs_atp) - 1,
        idx_adp=int(fx.substrateIndexs_adp) - 1,
        idx_pi=int(fx.substrateIndexs_phosphate) - 1,
        idx_h=int(fx.substrateIndexs_hydrogen) - 1,
        idx_h2o=int(fx.substrateIndexs_water) - 1,
        idx_amino_acids=_int_vec(fx.substrateIndexs_aminoAcids) - 1,
        idx_clpb=int(fx.enzymeIndexs_clpBProtease) - 1,
        idx_lon=int(fx.enzymeIndexs_lonProtease) - 1,
        idx_ftsh=int(fx.enzymeIndexs_ftsHProtease) - 1,
        idx_peptidases=_int_vec(fx.enzymeIndexs_peptidases) - 1,
        protein_misfolding_rate=float(fx.proteinMisfoldingRate),
        lon_specific_rate=float(fx.lonProteaseSpecificRate),
        lon_energy_cost=float(fx.lonProteaseEnergyCost),
        ftsh_specific_rate=float(fx.ftsHProteaseSpecificRate),
        ftsh_energy_cost=float(fx.ftsHProteaseEnergyCost),
        ftsh_fragment_length=float(fx.ftsHProteaseFragmentLength),
    )


def _decay_rates_from_half_lives(half_lives: np.ndarray) -> np.ndarray:
    rates = np.zeros_like(half_lives, dtype=np.float64)
    zero_hl = half_lives == 0.0
    pos_finite = np.isfinite(half_lives) & (half_lives > 0.0)
    rates[zero_hl] = np.inf
    rates[pos_finite] = _LN2 / half_lives[pos_finite]
    return rates


def _build_full_state(
    process: ProteinDecayLightProcess,
    spec: _FixtureSpec,
    *,
    monomers: np.ndarray | None = None,
    complexs: np.ndarray | None = None,
    global_substrates: dict[str, float] | None = None,
    allocated_substrates: dict[str, float] | None = None,
    enzymes: dict[str, float] | None = None,
    aborted_polypeptides: list[list[int]] | None = None,
    legacy_complex_counts: dict[str, float] | None = None,
) -> dict[str, Any]:
    mono_mat = (
        np.zeros((len(spec.monomer_state_wids), spec.n_compartments), dtype=np.int64)
        if monomers is None
        else np.asarray(monomers, dtype=np.int64).copy()
    )
    cplx_mat = (
        np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
        if complexs is None
        else np.asarray(complexs, dtype=np.int64).copy()
    )
    subs_global = {wid: 0.0 for wid in spec.substrate_wids}
    if global_substrates:
        for wid, val in global_substrates.items():
            subs_global[wid] = float(val)
    subs_alloc = {wid: 0.0 for wid in spec.substrate_wids}
    if allocated_substrates:
        for wid, val in allocated_substrates.items():
            subs_alloc[wid] = float(val)
    enz = {wid: 0.0 for wid in spec.enzyme_wids}
    if enzymes:
        for wid, val in enzymes.items():
            enz[wid] = float(val)
    cplx_legacy = {wid: 0.0 for wid in process.complex_wids}
    if legacy_complex_counts:
        for wid, val in legacy_complex_counts.items():
            cplx_legacy[wid] = float(val)

    return {
        "monomers": mono_mat,
        "complexs": cplx_mat,
        "RNAs": np.zeros((len(spec.rna_wids), spec.n_compartments), dtype=np.int64),
        "enzymes": enz,
        "boundEnzymes": {wid: 0.0 for wid in spec.enzyme_wids},
        "substrates": subs_global,
        "substrates_allocated": {_PROC_KEY: subs_alloc},
        "requests": {_PROC_KEY: {wid: 0.0 for wid in spec.substrate_wids}},
        "polypeptide": {
            "abortedPolypeptides": [] if aborted_polypeptides is None else list(aborted_polypeptides)
        },
        "complex": {"counts": cplx_legacy},
        "protein": {"counts": {wid: 0.0 for wid in process.protein_wids}},
        "rna": {"counts": {wid: 0.0 for wid in process.rna_wids}},
    }


def _extract_matrix_delta(
    update: dict[str, Any],
    port: str,
    n_rows: int,
    n_comps: int,
    form_indices: dict[str, np.ndarray],
    base_wids: tuple[str, ...],
) -> np.ndarray:
    """Decode a form- and compartment-preserving state matrix delta from `next_update`.

    Accepts any unambiguous representation:
      1. Full `(n_rows, n_comps)` array-like delta.
      2. Dict keyed by integer row index `{row_idx: [c, d, e, m, tc, tm]}`.
      3. Dict keyed by form name `{form_name: {wid: [c, d, e, m, tc, tm]}}`.

    Explicitly rejects a flat WID-only dict `{wid: vec}` because monomer/complex
    forms share identical WIDs (10 monomer forms x 482 WIDs = 4820 rows;
    6 complex forms x 201 WIDs = 1206 rows), so flat WID keys collide and
    silently overwrite simultaneous form transitions (e.g. mature -1 vs misfolded +1).
    """
    raw = update.get(port)
    if raw is None:
        return np.zeros((n_rows, n_comps), dtype=np.int64)

    if isinstance(raw, (np.ndarray, list, tuple)):
        arr = np.asarray(raw, dtype=np.float64)
        assert arr.shape == (n_rows, n_comps), (
            f"update[{port!r}] array shape {arr.shape} != expected {(n_rows, n_comps)}"
        )
        assert np.array_equal(np.rint(arr), arr), f"update[{port!r}] contains non-integral deltas"
        return np.rint(arr).astype(np.int64)

    if isinstance(raw, dict):
        if not raw:
            return np.zeros((n_rows, n_comps), dtype=np.int64)
        out = np.zeros((n_rows, n_comps), dtype=np.int64)
        keys = list(raw.keys())
        if all(isinstance(k, (int, np.integer)) for k in keys):
            for row_idx, vec in raw.items():
                v = np.asarray(vec, dtype=np.float64).reshape(-1)
                assert v.shape == (n_comps,)
                assert np.array_equal(np.rint(v), v)
                out[int(row_idx), :] += np.rint(v).astype(np.int64)
            return out
        if all(isinstance(k, str) and k in form_indices for k in keys):
            wid_to_pos = {wid: i for i, wid in enumerate(base_wids)}
            for form_name, form_map in raw.items():
                assert isinstance(form_map, dict)
                rows = form_indices[form_name]
                for wid, vec in form_map.items():
                    v = np.asarray(vec, dtype=np.float64).reshape(-1)
                    assert v.shape == (n_comps,)
                    assert np.array_equal(np.rint(v), v)
                    out[int(rows[wid_to_pos[wid]]), :] += np.rint(v).astype(np.int64)
            return out
        pytest.fail(
            f"update[{port!r}] uses flat colliding WID keys ({keys[:3]}...); "
            f"cannot preserve simultaneous form transitions across {len(form_indices)} forms "
            f"sharing the same WIDs"
        )

    pytest.fail(f"Unsupported update[{port!r}] representation: {type(raw).__name__}")


def _extract_rna_cytosol_deltas(update: dict[str, Any], spec: _FixtureSpec) -> dict[str, int]:
    """Read cytosolic RNA release deltas from either `update['RNAs']` or `update['rna']['counts']`."""
    if "RNAs" in update:
        raw = update["RNAs"]
        if isinstance(raw, (np.ndarray, list, tuple)):
            arr = np.asarray(raw, dtype=np.float64)
            assert arr.shape == (len(spec.rna_wids), spec.n_compartments)
            assert np.array_equal(np.rint(arr), arr)
            return {
                wid: int(round(float(arr[i, _COL_C])))
                for i, wid in enumerate(spec.rna_wids)
                if arr[i, _COL_C] != 0
            }
        if isinstance(raw, dict):
            out: dict[str, int] = {}
            for wid, vec in raw.items():
                v = np.asarray(vec, dtype=np.float64).reshape(-1)
                val = int(round(float(v[_COL_C] if v.size > 1 else v[0])))
                if val != 0:
                    out[str(wid)] = val
            return out
    rna_counts = update.get("rna", {}).get("counts", {})
    return {str(wid): int(round(float(val))) for wid, val in rna_counts.items() if float(val) != 0.0}


def _substrate_delta_vector(update: dict[str, Any], spec: _FixtureSpec) -> np.ndarray:
    sub_update = update.get("substrates", {})
    out = np.zeros(len(spec.substrate_wids), dtype=np.float64)
    for i, wid in enumerate(spec.substrate_wids):
        if wid in sub_update:
            out[i] = float(sub_update[wid])
    assert np.array_equal(np.rint(out), out), f"Non-integral substrate deltas: {sub_update}"
    return np.rint(out).astype(np.int64)


def _all_peptidases(spec: _FixtureSpec, count: float) -> dict[str, float]:
    return {spec.enzyme_wids[int(i)]: float(count) for i in spec.idx_peptidases}


def _find_complex_base_index(spec: _FixtureSpec, wid: str) -> int:
    return spec.complex_base_wids.index(wid)


def _find_monomer_base_index(spec: _FixtureSpec, wid: str) -> int:
    return spec.monomer_base_wids.index(wid)


def _matlab_aborted_polypeptide_reaction(spec: _FixtureSpec, monomer_1idx: int, m_len: int, tag_len: int) -> tuple[np.ndarray, int, int]:
    """Exact MATLAB ProteinMonomer.computeBaseCount + computeDecayReaction + FtsH cost."""
    seq = spec.monomer_aa_sequences[monomer_1idx - 1][:m_len] + spec.proteolysis_tag_seq[:tag_len]
    seq_len = len(seq)
    cleavages = max(0, math.ceil(seq_len / spec.ftsh_fragment_length) - 1)
    raw_energy = cleavages * spec.ftsh_energy_cost
    assert raw_energy == float(int(round(raw_energy))), (
        f"Test intervention requires exact integer FtsH energy, got {raw_energy}"
    )
    energy = int(round(raw_energy))

    delta = np.zeros(len(spec.substrate_wids), dtype=np.int64)
    aa_counts = np.zeros(21, dtype=np.int64)
    for i, aa in enumerate(_AA_BASES):
        aa_counts[i] = seq.count(aa)
    # N-terminal formylmethionine replacement (ProteinMonomer.computeBaseCount: nTerminalFormylMethionine=true)
    aa_counts[12] -= 1  # MET
    aa_counts[20] += 1  # FMET
    delta[spec.idx_amino_acids] += aa_counts
    delta[spec.idx_h2o] -= max(0, seq_len - 1)
    delta[spec.idx_atp] -= energy
    delta[spec.idx_adp] += energy
    delta[spec.idx_pi] += energy
    delta[spec.idx_h2o] -= energy
    delta[spec.idx_h] += energy
    return delta, cleavages, energy


# ---------------------------------------------------------------------------
# 1. Compartment-exact misfolding & form-preserving state writeback
# ---------------------------------------------------------------------------
def test_compartment_misfolding_and_form_preserving_writeback() -> None:
    """ProteinDecay.m:540-588 — misfolding occurs in c (0) and tc (4), NEVER in m (3) or tm (5),
    and emits form-preserving (-mature, +misfolded) deltas without WID key collisions."""
    spec = _fixture_spec()
    proc = ProteinDecayLightProcess({"rng_seed": 7})

    # Pick a cytosolic monomer (c), a tc monomer, an m monomer, a tm monomer, and a
    # modified complex (MG_229_231_TETRAMER_ox, requires H=-4) so with H_alloc=0
    # the newly misfolded complex cannot cascade into complex degradation.
    k_mono_c = int(np.where(spec.monomer_compartments[spec.monomer_form_indices["mature"]] == 1)[0][0])
    k_mono_tc = int(np.where(spec.monomer_compartments[spec.monomer_form_indices["mature"]] == 5)[0][0])
    k_mono_m = int(np.where(spec.monomer_compartments[spec.monomer_form_indices["mature"]] == 4)[0][0])
    k_mono_tm = int(np.where(spec.monomer_compartments[spec.monomer_form_indices["mature"]] == 6)[0][0])
    k_cplx_mod = _find_complex_base_index(spec, "MG_229_231_TETRAMER_ox")
    assert int(spec.complex_form_indices["misfolded"][k_cplx_mod]) in spec.complex_indexs_modified

    monomers = np.zeros((len(spec.monomer_state_wids), spec.n_compartments), dtype=np.int64)
    monomers[spec.monomer_form_indices["mature"][k_mono_c], _COL_C] = 2
    monomers[spec.monomer_form_indices["mature"][k_mono_tc], _COL_TC] = 3
    monomers[spec.monomer_form_indices["mature"][k_mono_m], _COL_M] = 4
    monomers[spec.monomer_form_indices["mature"][k_mono_tm], _COL_TM] = 5

    complexs = np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
    complexs[spec.complex_form_indices["mature"][k_cplx_mod], _COL_C] = 2
    complexs[spec.complex_form_indices["mature"][k_cplx_mod], _COL_TC] = 1
    complexs[spec.complex_form_indices["mature"][k_cplx_mod], _COL_M] = 3
    complexs[spec.complex_form_indices["mature"][k_cplx_mod], _COL_TM] = 4

    # Deterministic misfold_prob = min(1, proteinMisfoldingRate * dt) == 1.0.
    # Zero enzymes and zero grants prevent refolding / monomer decay / modified-complex decay.
    dt_certain_misfold = 1.0 / spec.protein_misfolding_rate
    state = _build_full_state(proc, spec, monomers=monomers, complexs=complexs)
    update = proc.next_update(dt_certain_misfold, state)

    mono_delta = _extract_matrix_delta(
        update,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    cplx_delta = _extract_matrix_delta(
        update,
        "complexs",
        len(spec.complex_state_wids),
        spec.n_compartments,
        spec.complex_form_indices,
        spec.complex_base_wids,
    )

    # c and tc MUST misfold completely (mature -> misfolded in the same compartment)
    assert mono_delta[spec.monomer_form_indices["mature"][k_mono_c], _COL_C] == -2
    assert mono_delta[spec.monomer_form_indices["misfolded"][k_mono_c], _COL_C] == +2
    assert mono_delta[spec.monomer_form_indices["mature"][k_mono_tc], _COL_TC] == -3
    assert mono_delta[spec.monomer_form_indices["misfolded"][k_mono_tc], _COL_TC] == +3
    # m and tm MUST NOT misfold
    assert mono_delta[spec.monomer_form_indices["mature"][k_mono_m], _COL_M] == 0
    assert mono_delta[spec.monomer_form_indices["misfolded"][k_mono_m], _COL_M] == 0
    assert mono_delta[spec.monomer_form_indices["mature"][k_mono_tm], _COL_TM] == 0
    assert mono_delta[spec.monomer_form_indices["misfolded"][k_mono_tm], _COL_TM] == 0

    assert cplx_delta[spec.complex_form_indices["mature"][k_cplx_mod], _COL_C] == -2
    assert cplx_delta[spec.complex_form_indices["misfolded"][k_cplx_mod], _COL_C] == +2
    assert cplx_delta[spec.complex_form_indices["mature"][k_cplx_mod], _COL_TC] == -1
    assert cplx_delta[spec.complex_form_indices["misfolded"][k_cplx_mod], _COL_TC] == +1
    assert cplx_delta[spec.complex_form_indices["mature"][k_cplx_mod], _COL_M] == 0
    assert cplx_delta[spec.complex_form_indices["misfolded"][k_cplx_mod], _COL_M] == 0
    assert cplx_delta[spec.complex_form_indices["mature"][k_cplx_mod], _COL_TM] == 0
    assert cplx_delta[spec.complex_form_indices["misfolded"][k_cplx_mod], _COL_TM] == 0


# ---------------------------------------------------------------------------
# 2. Refolding: c + tc compartments only (never m), ClpB gate, partial grant
# ---------------------------------------------------------------------------
def test_refolding_uses_cytosol_and_tc_compartments_and_respects_partial_grant() -> None:
    """ProteinDecay.m:590-664 & @Simulation/evolveState.m:63-70 — ClpB refolds misfolded
    proteins strictly in c (0) and tc (4), leaves m (3) untouched, and is bounded by
    substrates_allocated (never global substrates)."""
    spec = _fixture_spec()
    proc = ProteinDecayLightProcess({"rng_seed": 11})

    k_c = 0
    k_tc = int(np.where(spec.monomer_compartments[spec.monomer_form_indices["mature"]] == 5)[0][0])
    k_m = int(np.where(spec.monomer_compartments[spec.monomer_form_indices["mature"]] == 4)[0][0])

    monomers = np.zeros((len(spec.monomer_state_wids), spec.n_compartments), dtype=np.int64)
    monomers[spec.monomer_form_indices["misfolded"][k_c], _COL_C] = 2
    monomers[spec.monomer_form_indices["misfolded"][k_tc], _COL_TC] = 2
    monomers[spec.monomer_form_indices["misfolded"][k_m], _COL_M] = 3

    # Case A: sufficient grant for all 4 cytosolic (c + tc) misfolded monomers; Lon/peptidases=0
    state_full = _build_full_state(
        proc,
        spec,
        monomers=monomers,
        global_substrates={"ATP": 100.0, "H2O": 100.0},
        allocated_substrates={"ATP": 10.0, "H2O": 10.0},
        enzymes={spec.enzyme_wids[spec.idx_clpb]: 3.0},
    )
    upd_full = proc.next_update(1.0, state_full)
    mono_delta = _extract_matrix_delta(
        upd_full,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    sub_delta = _substrate_delta_vector(upd_full, spec)

    assert mono_delta[spec.monomer_form_indices["misfolded"][k_c], _COL_C] == -2
    assert mono_delta[spec.monomer_form_indices["mature"][k_c], _COL_C] == +2
    assert mono_delta[spec.monomer_form_indices["misfolded"][k_tc], _COL_TC] == -2
    assert mono_delta[spec.monomer_form_indices["mature"][k_tc], _COL_TC] == +2
    assert mono_delta[spec.monomer_form_indices["misfolded"][k_m], _COL_M] == 0
    assert mono_delta[spec.monomer_form_indices["mature"][k_m], _COL_M] == 0

    expected_sub = np.zeros(len(spec.substrate_wids), dtype=np.int64)
    expected_sub[spec.idx_atp] = -4
    expected_sub[spec.idx_h2o] = -4
    expected_sub[spec.idx_adp] = +4
    expected_sub[spec.idx_pi] = +4
    expected_sub[spec.idx_h] = +4
    np.testing.assert_array_equal(sub_delta, expected_sub)

    # Case B: partial grant (ATP=2, H2O=5) despite 1e6 global substrates -> exactly 2 refold
    state_partial = _build_full_state(
        proc,
        spec,
        monomers=monomers,
        global_substrates={"ATP": 1_000_000.0, "H2O": 1_000_000.0},
        allocated_substrates={"ATP": 2.0, "H2O": 5.0},
        enzymes={spec.enzyme_wids[spec.idx_clpb]: 3.0},
    )
    upd_partial = proc.next_update(1.0, state_partial)
    sub_partial = _substrate_delta_vector(upd_partial, spec)
    expected_partial = np.zeros(len(spec.substrate_wids), dtype=np.int64)
    expected_partial[spec.idx_atp] = -2
    expected_partial[spec.idx_h2o] = -2
    expected_partial[spec.idx_adp] = +2
    expected_partial[spec.idx_pi] = +2
    expected_partial[spec.idx_h] = +2
    np.testing.assert_array_equal(sub_partial, expected_partial)

    # Case C: ClpB == 0 -> zero refolding even with full grant
    state_no_clpb = _build_full_state(
        proc,
        spec,
        monomers=monomers,
        global_substrates={"ATP": 100.0, "H2O": 100.0},
        allocated_substrates={"ATP": 10.0, "H2O": 10.0},
        enzymes={spec.enzyme_wids[spec.idx_clpb]: 0.0},
    )
    upd_no_clpb = proc.next_update(1.0, state_no_clpb)
    np.testing.assert_array_equal(
        _substrate_delta_vector(upd_no_clpb, spec),
        np.zeros(len(spec.substrate_wids), dtype=np.int64),
    )


# ---------------------------------------------------------------------------
# 3. Full complex decay: modified stoichiometry (no positive clipping) & subunits
# ---------------------------------------------------------------------------
def test_complex_decay_full_modified_stoichiometry_no_positive_clipping_and_subunit_damage() -> None:
    """ProteinDecay.m:666-754 — all 1206 complex forms obey fixture decayRates, full
    complexDecayReactions (both negative reactants and positive byproducts, never clipped
    to positive-only when ATP/H2O demand is zero), and release damaged monomers/RNAs to c."""
    spec = _fixture_spec()
    proc = ProteinDecayLightProcess({"rng_seed": 13})

    # Subcase A: MG_229_231_TETRAMER_ox damaged (H: -4, O2: +1, ATP=0, H2O=0)
    k_ox = _find_complex_base_index(spec, "MG_229_231_TETRAMER_ox")
    row_ox = int(spec.complex_form_indices["damaged"][k_ox])
    assert row_ox in spec.complex_indexs_modified
    assert spec.complex_half_lives[row_ox] == 0.0
    assert spec.complex_decay_reactions[spec.idx_atp, row_ox] == 0
    assert spec.complex_decay_reactions[spec.idx_h2o, row_ox] == 0
    assert spec.complex_decay_reactions[spec.idx_h, row_ox] < 0

    cplx_a = np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
    cplx_a[row_ox, _COL_C] = 1
    state_a = _build_full_state(
        proc,
        spec,
        complexs=cplx_a,
        global_substrates={"H": 20.0},
        allocated_substrates={"H": 10.0},
        enzymes={},  # Lon=0 so damaged monomer subunits remain visible
    )
    upd_a = proc.next_update(1.0, state_a)
    cplx_delta_a = _extract_matrix_delta(
        upd_a,
        "complexs",
        len(spec.complex_state_wids),
        spec.n_compartments,
        spec.complex_form_indices,
        spec.complex_base_wids,
    )
    mono_delta_a = _extract_matrix_delta(
        upd_a,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    sub_delta_a = _substrate_delta_vector(upd_a, spec)

    assert cplx_delta_a[row_ox, _COL_C] == -1
    np.testing.assert_array_equal(sub_delta_a, spec.complex_decay_reactions[:, row_ox])
    np.testing.assert_array_equal(
        mono_delta_a[spec.monomer_form_indices["damaged"], _COL_C],
        spec.complex_monomer_comp[:, row_ox],
    )

    # Subcase B: MG_287_MONOMER_ddcaACP damaged (consumes AMP/H/PAP/PPI, produces ATP/COA/DDCA)
    k_acp = _find_complex_base_index(spec, "MG_287_MONOMER_ddcaACP")
    row_acp = int(spec.complex_form_indices["damaged"][k_acp])
    assert row_acp in spec.complex_indexs_modified
    assert spec.complex_half_lives[row_acp] == 0.0
    assert spec.complex_decay_reactions[spec.idx_atp, row_acp] > 0

    cplx_b = np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
    cplx_b[row_acp, _COL_C] = 1
    state_b = _build_full_state(
        proc,
        spec,
        complexs=cplx_b,
        global_substrates={"AMP": 10.0, "H": 10.0, "PAP": 10.0, "PPI": 10.0},
        allocated_substrates={"AMP": 5.0, "H": 5.0, "PAP": 5.0, "PPI": 5.0},
        enzymes={},
    )
    upd_b = proc.next_update(1.0, state_b)
    cplx_delta_b = _extract_matrix_delta(
        upd_b,
        "complexs",
        len(spec.complex_state_wids),
        spec.n_compartments,
        spec.complex_form_indices,
        spec.complex_base_wids,
    )
    sub_delta_b = _substrate_delta_vector(upd_b, spec)
    assert cplx_delta_b[row_acp, _COL_C] == -1
    np.testing.assert_array_equal(sub_delta_b, spec.complex_decay_reactions[:, row_acp])

    # Subcase C: RNA-bearing unmodified complex MG_0001_048 damaged
    k_rna = _find_complex_base_index(spec, "MG_0001_048")
    row_rna = int(spec.complex_form_indices["damaged"][k_rna])
    assert spec.complex_rna_comp[:, row_rna].sum() > 0
    cplx_c = np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
    cplx_c[row_rna, _COL_C] = 1
    state_c = _build_full_state(proc, spec, complexs=cplx_c, enzymes={})
    upd_c = proc.next_update(1.0, state_c)
    cplx_delta_c = _extract_matrix_delta(
        upd_c,
        "complexs",
        len(spec.complex_state_wids),
        spec.n_compartments,
        spec.complex_form_indices,
        spec.complex_base_wids,
    )
    mono_delta_c = _extract_matrix_delta(
        upd_c,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    rna_deltas_c = _extract_rna_cytosol_deltas(upd_c, spec)

    assert cplx_delta_c[row_rna, _COL_C] == -1
    np.testing.assert_array_equal(
        mono_delta_c[spec.monomer_form_indices["damaged"], _COL_C],
        spec.complex_monomer_comp[:, row_rna],
    )
    expected_rna = {
        spec.rna_wids[i]: int(spec.complex_rna_comp[i, row_rna])
        for i in range(len(spec.rna_wids))
        if spec.complex_rna_comp[i, row_rna] > 0
    }
    assert rna_deltas_c == expected_rna


# ---------------------------------------------------------------------------
# 4. Monomer decay: exact AA + prosthetic + Lon energy stoichiometry & gating
# ---------------------------------------------------------------------------
def test_monomer_decay_exact_aa_prosthetic_lon_stoichiometry_and_enzyme_gating() -> None:
    """ProteinDecay.m:835-915 — monomer degradation runs on live `monomers` (4820x6),
    emits full monomerDecayReactions (AAs, prosthetic ions, -H2O) plus Lon ATP hydrolysis,
    degrades signal sequences, and requires Lon AND all 6 peptidases."""
    spec = _fixture_spec()
    proc = ProteinDecayLightProcess({"rng_seed": 17})

    # Exemplar 1: cytosolic damaged MG_019_MONOMER (has ZN prosthetic ion + Lon cleavages > 0)
    k_zn = _find_monomer_base_index(spec, "MG_019_MONOMER")
    row_dmg = int(spec.monomer_form_indices["damaged"][k_zn])
    cleavages = int(spec.monomer_lon_cleavages[row_dmg])
    assert spec.monomer_half_lives[row_dmg] == 0.0
    assert cleavages > 0
    assert spec.monomer_decay_reactions[spec.substrate_wids.index("ZN"), row_dmg] > 0

    lon_energy = int(round(spec.lon_energy_cost * cleavages))
    expected_delta = spec.monomer_decay_reactions[:, row_dmg].copy()
    expected_delta[spec.idx_atp] -= lon_energy
    expected_delta[spec.idx_adp] += lon_energy
    expected_delta[spec.idx_pi] += lon_energy
    expected_delta[spec.idx_h2o] -= lon_energy
    expected_delta[spec.idx_h] += lon_energy

    monomers = np.zeros((len(spec.monomer_state_wids), spec.n_compartments), dtype=np.int64)
    monomers[row_dmg, _COL_C] = 1
    enzymes_full = {
        spec.enzyme_wids[spec.idx_lon]: 50.0,
        **_all_peptidases(spec, 10.0),
    }
    state = _build_full_state(
        proc,
        spec,
        monomers=monomers,
        global_substrates={"ATP": 5_000.0, "H2O": 5_000.0},
        allocated_substrates={"ATP": 1_000.0, "H2O": 2_000.0},
        enzymes=enzymes_full,
    )
    upd = proc.next_update(1.0, state)
    mono_delta = _extract_matrix_delta(
        upd,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    sub_delta = _substrate_delta_vector(upd, spec)

    assert mono_delta[row_dmg, _COL_C] == -1
    np.testing.assert_array_equal(sub_delta, expected_delta)

    # Exemplar 2: signalSequence monomer (halfLife == 0) degrades with exact stoichiometry
    k_sig = _find_monomer_base_index(spec, "MG_032_MONOMER")
    row_sig = int(spec.monomer_form_indices["signalSequence"][k_sig])
    sig_cleavages = int(spec.monomer_lon_cleavages[row_sig])
    assert spec.monomer_half_lives[row_sig] == 0.0
    assert np.any(spec.monomer_decay_reactions[:, row_sig] != 0)
    sig_lon_energy = int(round(spec.lon_energy_cost * sig_cleavages))
    expected_sig_delta = spec.monomer_decay_reactions[:, row_sig].copy()
    expected_sig_delta[spec.idx_atp] -= sig_lon_energy
    expected_sig_delta[spec.idx_adp] += sig_lon_energy
    expected_sig_delta[spec.idx_pi] += sig_lon_energy
    expected_sig_delta[spec.idx_h2o] -= sig_lon_energy
    expected_sig_delta[spec.idx_h] += sig_lon_energy

    monomers_sig = np.zeros((len(spec.monomer_state_wids), spec.n_compartments), dtype=np.int64)
    monomers_sig[row_sig, _COL_C] = 1
    upd_sig = proc.next_update(
        1.0,
        _build_full_state(
            proc,
            spec,
            monomers=monomers_sig,
            global_substrates={"ATP": 5_000.0, "H2O": 5_000.0},
            allocated_substrates={"ATP": 1_000.0, "H2O": 2_000.0},
            enzymes=enzymes_full,
        ),
    )
    mono_delta_sig = _extract_matrix_delta(
        upd_sig,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    assert mono_delta_sig[row_sig, _COL_C] == -1
    np.testing.assert_array_equal(_substrate_delta_vector(upd_sig, spec), expected_sig_delta)

    # Peptidase completeness gate: dropping ANY 1 of the 6 peptidases halts monomer decay
    enzymes_missing_one_pep = dict(enzymes_full)
    enzymes_missing_one_pep[spec.enzyme_wids[int(spec.idx_peptidases[-1])]] = 0.0
    upd_gated = proc.next_update(
        1.0,
        _build_full_state(
            proc,
            spec,
            monomers=monomers,
            global_substrates={"ATP": 5_000.0, "H2O": 5_000.0},
            allocated_substrates={"ATP": 1_000.0, "H2O": 2_000.0},
            enzymes=enzymes_missing_one_pep,
        ),
    )
    mono_delta_gated = _extract_matrix_delta(
        upd_gated,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    assert mono_delta_gated[row_dmg, _COL_C] == 0
    np.testing.assert_array_equal(
        _substrate_delta_vector(upd_gated, spec),
        np.zeros(len(spec.substrate_wids), dtype=np.int64),
    )


# ---------------------------------------------------------------------------
# 5. Same-tick complex -> damaged monomer -> amino acid cascade
# ---------------------------------------------------------------------------
def test_complex_decay_cascades_into_same_tick_monomer_decay() -> None:
    """ProteinDecay.m:535-537 — evolveState_DegradeComplexes marks constituent monomers
    as damaged in cytosol, and evolveState_DegradeMonomers degrades them in the SAME tick
    when Lon + all 6 peptidases + ATP/H2O grant are available."""
    spec = _fixture_spec()
    proc = ProteinDecayLightProcess({"rng_seed": 19})

    k_cplx = _find_complex_base_index(spec, "MG_0001_048")
    row_cplx = int(spec.complex_form_indices["damaged"][k_cplx])
    k_sub = _find_monomer_base_index(spec, "MG_048_MONOMER")
    row_sub_dmg = int(spec.monomer_form_indices["damaged"][k_sub])
    assert int(spec.complex_monomer_comp[k_sub, row_cplx]) == 1
    assert int(spec.complex_monomer_comp[:, row_cplx].sum()) == 1

    cleavages = int(spec.monomer_lon_cleavages[row_sub_dmg])
    lon_energy = int(round(spec.lon_energy_cost * cleavages))
    expected_sub = spec.complex_decay_reactions[:, row_cplx] + spec.monomer_decay_reactions[:, row_sub_dmg]
    expected_sub[spec.idx_atp] -= lon_energy
    expected_sub[spec.idx_adp] += lon_energy
    expected_sub[spec.idx_pi] += lon_energy
    expected_sub[spec.idx_h2o] -= lon_energy
    expected_sub[spec.idx_h] += lon_energy

    cplx = np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
    cplx[row_cplx, _COL_C] = 1
    state = _build_full_state(
        proc,
        spec,
        complexs=cplx,
        global_substrates={"ATP": 5_000.0, "H2O": 5_000.0},
        allocated_substrates={"ATP": 1_000.0, "H2O": 2_000.0},
        enzymes={spec.enzyme_wids[spec.idx_lon]: 50.0, **_all_peptidases(spec, 10.0)},
    )
    upd = proc.next_update(1.0, state)
    cplx_delta = _extract_matrix_delta(
        upd,
        "complexs",
        len(spec.complex_state_wids),
        spec.n_compartments,
        spec.complex_form_indices,
        spec.complex_base_wids,
    )
    mono_delta = _extract_matrix_delta(
        upd,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    rna_deltas = _extract_rna_cytosol_deltas(upd, spec)

    assert cplx_delta[row_cplx, _COL_C] == -1
    assert rna_deltas == {"MG_0001": 1}
    # Damaged MG_048_MONOMER was produced (+1) then degraded (-1) in the same tick -> net 0
    assert mono_delta[row_sub_dmg, _COL_C] == 0
    np.testing.assert_array_equal(_substrate_delta_vector(upd, spec), expected_sub)


# ---------------------------------------------------------------------------
# 6. Aborted-polypeptide decay: exact stoichiometry and allocator grant gating
# ---------------------------------------------------------------------------
def test_aborted_polypeptide_decay_stoichiometry_and_grant_gating() -> None:
    """ProteinDecay.m:756-833 & @Simulation/evolveState.m:63-70 — aborted polypeptide
    degradation emits exact AA + FMET + H2O + FtsH ATP hydrolysis and is bounded strictly
    by substrates_allocated (not global substrates)."""
    spec = _fixture_spec()
    proc = ProteinDecayLightProcess({"rng_seed": 23})

    # Length = 138 + 27 = 165 -> cleavages = ceil(165/15) - 1 = 10 -> 10 * 8.3 = 83 exact
    monomer_1idx, m_len, tag_len = 1, 138, len(spec.proteolysis_tag_seq)
    expected_delta, _cleavages, energy = _matlab_aborted_polypeptide_reaction(
        spec, monomer_1idx, m_len, tag_len
    )
    aborted = [[monomer_1idx, m_len, tag_len]]
    enzymes = {spec.enzyme_wids[spec.idx_ftsh]: 10.0, **_all_peptidases(spec, 10.0)}

    # Subcase A: sufficient grant degrades aborted polypeptide with exact stoichiometry
    state_ok = _build_full_state(
        proc,
        spec,
        global_substrates={"ATP": 10_000.0, "H2O": 10_000.0},
        allocated_substrates={"ATP": float(energy + 50), "H2O": float(energy + m_len + tag_len + 50)},
        enzymes=enzymes,
        aborted_polypeptides=aborted,
    )
    upd_ok = proc.next_update(1.0, state_ok)
    np.testing.assert_array_equal(_substrate_delta_vector(upd_ok, spec), expected_delta)
    assert upd_ok.get("polypeptide", {}).get("abortedPolypeptides") == []

    # Subcase B: zero-grant anti-oracle control (global substrates 1e6, allocated 0) -> no decay
    state_zero = _build_full_state(
        proc,
        spec,
        global_substrates={"ATP": 1_000_000.0, "H2O": 1_000_000.0},
        allocated_substrates={"ATP": 0.0, "H2O": 0.0},
        enzymes=enzymes,
        aborted_polypeptides=aborted,
    )
    upd_zero = proc.next_update(1.0, state_zero)
    np.testing.assert_array_equal(
        _substrate_delta_vector(upd_zero, spec),
        np.zeros(len(spec.substrate_wids), dtype=np.int64),
    )
    if "polypeptide" in upd_zero:
        assert upd_zero["polypeptide"]["abortedPolypeptides"] == aborted


# ---------------------------------------------------------------------------
# 7. Zero-grant anti-oracle control across ALL substrate-consuming branches
# ---------------------------------------------------------------------------
def test_zero_grant_anti_oracle_blocks_all_substrate_consuming_branches() -> None:
    """@Simulation/evolveState.m:63-70 — with 1e6 global substrates and abundant enzymes,
    an all-zero substrates_allocated grant MUST block refolding, modified-complex decay,
    monomer decay, and aborted-polypeptide decay simultaneously."""
    spec = _fixture_spec()
    proc = ProteinDecayLightProcess({"rng_seed": 29})

    k_dmg = _find_monomer_base_index(spec, "MG_019_MONOMER")
    row_dmg = int(spec.monomer_form_indices["damaged"][k_dmg])
    row_mis = int(spec.monomer_form_indices["misfolded"][0])

    k_ox = _find_complex_base_index(spec, "MG_229_231_TETRAMER_ox")
    row_ox = int(spec.complex_form_indices["damaged"][k_ox])

    monomers = np.zeros((len(spec.monomer_state_wids), spec.n_compartments), dtype=np.int64)
    monomers[row_mis, _COL_C] = 3
    monomers[row_dmg, _COL_C] = 1
    complexs = np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
    complexs[row_ox, _COL_C] = 1
    aborted = [[1, 138, len(spec.proteolysis_tag_seq)]]

    enzymes = {
        spec.enzyme_wids[spec.idx_clpb]: 10.0,
        spec.enzyme_wids[spec.idx_lon]: 50.0,
        spec.enzyme_wids[spec.idx_ftsh]: 10.0,
        **_all_peptidases(spec, 10.0),
    }
    state = _build_full_state(
        proc,
        spec,
        monomers=monomers,
        complexs=complexs,
        global_substrates={wid: 1_000_000.0 for wid in spec.substrate_wids},
        allocated_substrates={wid: 0.0 for wid in spec.substrate_wids},
        enzymes=enzymes,
        aborted_polypeptides=aborted,
    )
    upd = proc.next_update(1.0, state)

    np.testing.assert_array_equal(
        _substrate_delta_vector(upd, spec),
        np.zeros(len(spec.substrate_wids), dtype=np.int64),
    )
    mono_delta = _extract_matrix_delta(
        upd,
        "monomers",
        len(spec.monomer_state_wids),
        spec.n_compartments,
        spec.monomer_form_indices,
        spec.monomer_base_wids,
    )
    cplx_delta = _extract_matrix_delta(
        upd,
        "complexs",
        len(spec.complex_state_wids),
        spec.n_compartments,
        spec.complex_form_indices,
        spec.complex_base_wids,
    )
    assert np.all(mono_delta == 0)
    assert np.all(cplx_delta == 0)
    if "polypeptide" in upd:
        assert upd["polypeptide"]["abortedPolypeptides"] == aborted


# ---------------------------------------------------------------------------
# 8. Exact calcResourceRequirements_Current across all 4 MATLAB branches
# ---------------------------------------------------------------------------
def test_calc_resource_requirements_current_matches_all_four_matlab_branches() -> None:
    """ProteinDecay.m:487-529 — RequestCalculatorPD must compute exact MATLAB
    calcResourceRequirements_Current across refolding (c+tc only, ClpB-gated),
    complex decay (max(0, -complexDecayReactions), never abs()), monomer decay
    (hydrolysis H2O + peptidase-gated Lon ATP/H2O), and aborted polypeptides."""
    spec = _fixture_spec()
    proc = ProteinDecayLightProcess({"rng_seed": 31})
    calc = RequestCalculatorPD({"pd_light_proc": proc})

    k_tc = int(np.where(spec.monomer_compartments[spec.monomer_form_indices["mature"]] == 5)[0][0])
    k_m = int(np.where(spec.monomer_compartments[spec.monomer_form_indices["mature"]] == 4)[0][0])
    k_dmg = _find_monomer_base_index(spec, "MG_019_MONOMER")
    row_dmg = int(spec.monomer_form_indices["damaged"][k_dmg])
    k_acp = _find_complex_base_index(spec, "MG_287_MONOMER_ddcaACP")
    row_acp_dmg = int(spec.complex_form_indices["damaged"][k_acp])
    row_cplx_mis = int(spec.complex_form_indices["misfolded"][0])

    monomers = np.zeros((len(spec.monomer_state_wids), spec.n_compartments), dtype=np.int64)
    monomers[spec.monomer_form_indices["misfolded"][0], _COL_C] = 2
    monomers[spec.monomer_form_indices["misfolded"][k_tc], _COL_TC] = 1
    monomers[spec.monomer_form_indices["misfolded"][k_m], _COL_M] = 5  # membrane decoy: MUST be excluded
    monomers[row_dmg, _COL_C] = 1

    complexs = np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
    complexs[row_cplx_mis, _COL_C] = 1
    complexs[row_acp_dmg, _COL_C] = 1

    aborted = [[1, 138, len(spec.proteolysis_tag_seq)]]
    enzymes = {
        spec.enzyme_wids[spec.idx_clpb]: 2.0,
        spec.enzyme_wids[spec.idx_lon]: 20.0,
        spec.enzyme_wids[spec.idx_ftsh]: 10.0,
        **_all_peptidases(spec, 5.0),
    }

    # Exact MATLAB calcResourceRequirements_Current reference calculation (ProteinDecay.m:488-528)
    mnmers_ct = monomers[:, _COL_C] + monomers[:, _COL_TC]
    cmplxs_ct = complexs[:, _COL_C] + complexs[:, _COL_TC]
    mono_rates = _decay_rates_from_half_lives(spec.monomer_half_lives)
    cplx_rates = _decay_rates_from_half_lives(spec.complex_half_lives)

    expected = np.zeros(len(spec.substrate_wids), dtype=np.float64)
    # 1. Refolding
    n_refold = float(
        mnmers_ct[spec.monomer_form_indices["misfolded"]].sum()
        + cmplxs_ct[spec.complex_form_indices["misfolded"]].sum()
    )
    expected[spec.idx_atp] += n_refold
    expected[spec.idx_h2o] += n_refold
    # 2. Complex degradation
    cmplx_decays = cmplxs_ct * np.minimum(1.0, cplx_rates)
    expected += np.maximum(0, -spec.complex_decay_reactions) @ cmplx_decays
    # 3. Monomer degradation
    mnmer_decays = mnmers_ct * np.minimum(1.0, mono_rates)
    expected += np.maximum(0, -spec.monomer_decay_reactions) @ mnmer_decays
    lon_term = spec.lon_energy_cost * min(
        20.0 * spec.lon_specific_rate,
        float(mnmer_decays @ spec.monomer_lon_cleavages),
    )
    expected[spec.idx_atp] += lon_term
    expected[spec.idx_h2o] += lon_term
    # 4. Aborted polypeptides
    aborted_len = 138 + len(spec.proteolysis_tag_seq)
    ftsh_cleavages = math.ceil(aborted_len / spec.ftsh_fragment_length) - 1
    ftsh_energy = math.ceil(
        spec.ftsh_energy_cost * min(math.ceil(10.0 * spec.ftsh_specific_rate), ftsh_cleavages)
    )
    expected[spec.idx_atp] += ftsh_energy
    expected[spec.idx_h2o] += ftsh_energy + (aborted_len - 1)

    state = _build_full_state(
        proc,
        spec,
        monomers=monomers,
        complexs=complexs,
        enzymes=enzymes,
        aborted_polypeptides=aborted,
    )
    req_upd = calc.next_update(1.0, state)
    req = req_upd["requests"][_PROC_KEY]

    for wid in ("ATP", "H2O", "AMP", "H", "PAP", "PPI"):
        idx = spec.substrate_wids.index(wid)
        assert wid in req, f"RequestCalculatorPD missing required consumed substrate {wid!r}"
        assert req[wid] == pytest.approx(float(expected[idx]), rel=0.0, abs=1e-9), (
            f"RequestCalculatorPD[{wid!r}] = {req[wid]} != MATLAB {expected[idx]}"
        )

    # Enzyme-off control: ClpB=0 and one peptidase=0 must zero refolding + Lon terms
    # while keeping non-enzyme hydrolysis & complex terms intact (ProteinDecay.m:494-514).
    enzymes_off = dict(enzymes)
    enzymes_off[spec.enzyme_wids[spec.idx_clpb]] = 0.0
    enzymes_off[spec.enzyme_wids[int(spec.idx_peptidases[0])]] = 0.0
    req_off = calc.next_update(
        1.0,
        _build_full_state(
            proc,
            spec,
            monomers=monomers,
            complexs=complexs,
            enzymes=enzymes_off,
            aborted_polypeptides=aborted,
        ),
    )["requests"][_PROC_KEY]
    assert req_off["ATP"] == pytest.approx(float(ftsh_energy), rel=0.0, abs=1e-9)
    assert req_off["H2O"] == pytest.approx(
        float(expected[spec.idx_h2o] - n_refold - lon_term), rel=0.0, abs=1e-9
    )

    # Anti-abs() sign check: ATP-producing complex alone must request 0 ATP, NOT abs(+ATP)
    cplx_only_acp = np.zeros((len(spec.complex_state_wids), spec.n_compartments), dtype=np.int64)
    cplx_only_acp[row_acp_dmg, _COL_C] = 1
    proc_acp = ProteinDecayLightProcess({"complex_wid_filter": ["MG_287_MONOMER_ddcaACP"]})
    calc_acp = RequestCalculatorPD({"pd_light_proc": proc_acp})
    req_acp = calc_acp.next_update(
        1.0,
        _build_full_state(
            proc_acp,
            spec,
            complexs=cplx_only_acp,
            legacy_complex_counts={"MG_287_MONOMER_ddcaACP": 1.0},
        ),
    )["requests"][_PROC_KEY]
    assert req_acp["ATP"] == 0.0


# ---------------------------------------------------------------------------
# 9. Positive-only substrate clipping removed on legacy complex_wid_filter surface
# ---------------------------------------------------------------------------
def test_positive_only_clipping_removed_on_legacy_complex_surface() -> None:
    """ProteinDecay.m:751-753 & ProteinDecay_semantic_audit.md (PD-S2-02 / PD-S4-02) —
    even when ATP and H2O demand are both zero, negative non-ATP/H2O substrate deltas
    (such as H: -4 on MG_229_231_TETRAMER_ox) MUST NOT be clipped away."""
    spec = _fixture_spec()
    target = "MG_229_231_TETRAMER_ox"
    proc = ProteinDecayLightProcess({"complex_wid_filter": [target], "rng_seed": 37})
    proc._rng = _DeterministicHighPoissonRng(10)

    k_ox = _find_complex_base_index(spec, target)
    row_ox_mat = int(spec.complex_form_indices["mature"][k_ox])
    expected_h = int(spec.complex_decay_reactions[spec.idx_h, row_ox_mat])
    expected_o2 = int(spec.complex_decay_reactions[spec.substrate_wids.index("O2"), row_ox_mat])
    assert expected_h < 0 and expected_o2 > 0

    state = _build_full_state(
        proc,
        spec,
        global_substrates={"H": 20.0},
        allocated_substrates={"H": 10.0},
        legacy_complex_counts={target: 1.0},
    )
    upd = proc.next_update(1.0, state)
    subs = upd.get("substrates", {})
    assert subs.get("H") == float(expected_h), (
        f"Negative H delta ({expected_h}) was clipped away when ATP/H2O demand was 0; got {subs}"
    )
    assert subs.get("O2") == float(expected_o2)
