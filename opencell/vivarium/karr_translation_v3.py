"""Primary-source Vivarium Process for Karr 2012 Translation.

Implements ``Translation.m`` (``calcResourceRequirements_Current`` lines 570-596
and ``evolveState`` lines 606-912) together with ``util/polymerize.m`` directly
from the canonical ``*_flat.mat`` fixtures:
  - Atomic normal-binding lifecycle on row-802 ``complex.bound_counts.RIBOSOME_70S``
    (distinct from free mature row-400 ``complex.counts.RIBOSOME_70S``) coupled
    with public ``ribosome.*`` and ``polypeptide.*`` slot/polymer arrays
    (``set`` updaters) and the synchronization guard (``Translation.m:606-611``).
  - Sequence-driven charged-tRNA polymerization over
    ``Polypeptide.monomerTRNASequences`` / ``proteolysisTagTRNASequence``
    depleting ``rna.aminoacylated_counts`` and recovering ``rna.modified_counts``
    (37-key tRNA + tmRNA naming aligned with ``tRNAAminoacylation``), with zero
    direct free AA/FMET substrate consumption.
  - Exact allocated ``GTP`` and ``H2O`` request/consumption and ``GDP``, ``PI``,
    ``H``, and first-codon ``H2O`` writeback, without global-pool rescue or
    zero-as-unlimited bypasses.
  - Per-cell integer molecule count reference frame; kinetic rate constants
    (``ribosomeElongationRate`` [aa/s], ``stepSizeSec`` [s],
    ``tmRNABindingProbability`` [1/tick]) are loaded from ``Translation_flat.mat``.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat
from vivarium.core.process import Process, Step

from opencell.m3 import translation as tl
from opencell.m3 import translation_v2 as tl_v2
from opencell.vivarium.protein_state import MIGRATED_WIDS, compartment_counts_schema

_DEFAULT_TRANSLATION_FIXTURE_PATH = (
    Path("data") / "karr_fixtures" / "per_process" / "Translation_flat.mat"
)
_DEFAULT_RIBOSOME_FIXTURE_PATH = (
    Path("data") / "karr_fixtures" / "per_process" / "Ribosome_flat.mat"
)
_DEFAULT_POLYPEPTIDE_FIXTURE_PATH = (
    Path("data") / "karr_fixtures" / "per_process" / "Polypeptide_flat.mat"
)
_DEFAULT_RNA_FIXTURE_PATH = (
    Path("data") / "karr_fixtures" / "per_process" / "Rna_flat.mat"
)
_DEFAULT_M2_IDS_PATH = Path("data") / "karr_fixtures" / "karr_native_m2.json"

TL_PHASE_STORE_KEY = "_internal_translation_phase"


def _resolve_fixture_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.exists():
        return candidate.resolve()

    rooted = Path(__file__).resolve().parents[2] / candidate
    if rooted.exists():
        return rooted.resolve()

    raise FileNotFoundError(f"Fixture not found: {path}")


def _parse_wid_array(value: object) -> tuple[str, ...]:
    values = np.asarray(value, dtype=object).reshape(-1)
    out: list[str] = []
    for raw in values:
        item: object = raw
        while isinstance(item, np.ndarray):
            if item.size == 0:
                item = ""
                break
            item = item.flat[0]
        out.append(str(item))
    return tuple(out)


def _scalar_int(value: object) -> int:
    return int(np.asarray(value).reshape(-1)[0])


def _scalar_float(value: object) -> float:
    return float(np.asarray(value).reshape(-1)[0])


def _one_based_indices(value: object) -> np.ndarray:
    return np.atleast_1d(np.asarray(value, dtype=np.int64)).reshape(-1) - 1


@dataclass(frozen=True)
class _TranslationFixtureBundle:
    step_size_sec: float
    ribosome_elongation_rate: int
    tmrna_binding_probability: float
    substrate_wids: tuple[str, ...]
    substrate_idx_gtp: int
    substrate_idx_gdp: int
    substrate_idx_pi: int
    substrate_idx_water: int
    substrate_idx_hydrogen: int
    enzyme_wids: tuple[str, ...]
    enzyme_idx_translation_factors: tuple[int, ...]
    enzyme_idx_if1: int
    enzyme_idx_if2: int
    enzyme_idx_if3: int
    enzyme_idx_elongation_factors: tuple[int, ...]
    enzyme_idx_efg: int
    enzyme_idx_term_factor: int
    enzyme_idx_recyc_factor: int
    enzyme_idx_30s: int
    enzyme_idx_30s_if3: int
    enzyme_idx_50s: int
    enzyme_idx_70s: int
    enzyme_idx_tmrna: int
    enzyme_idx_tmrna_bp: int
    enzyme_idx_pth: int
    monomer_enzyme_wids: tuple[str, ...]
    complex_enzyme_wids: tuple[str, ...]
    rna_enzyme_wids: tuple[str, ...]
    trna_wids: tuple[str, ...]
    tmrna_wid: str
    mrna_wids: tuple[str, ...]
    mrna_gene_composition: np.ndarray
    monomer_wids: tuple[str, ...]
    monomer_lengths: np.ndarray
    monomer_trna_sequences: tuple[np.ndarray, ...]
    proteolysis_tag_length: int
    proteolysis_tag_trna_sequence: np.ndarray
    rib_active_value: int
    rib_not_exist_value: int
    rib_stalled_value: int
    fixture_enzymes: np.ndarray
    fixture_bound_enzymes: np.ndarray
    fixture_free_trnas: np.ndarray
    fixture_aa_trnas: np.ndarray
    fixture_free_tmrna: int
    fixture_aa_tmrna: int
    fixture_bound_tmrna: int
    fixture_mrna_counts: np.ndarray
    fixture_rib_states: np.ndarray
    fixture_rib_bound_mrnas: np.ndarray
    fixture_rib_mrna_positions: np.ndarray
    fixture_rib_tmrna_positions: np.ndarray
    fixture_pol_aborted: np.ndarray


@lru_cache(maxsize=4)
def _load_translation_fixture_bundle(
    tl_path: str,
    rib_path: str,
    pol_path: str,
    rna_path: str,
    m2_ids_path: str,
) -> _TranslationFixtureBundle:
    tl_fx = loadmat(tl_path, squeeze_me=True, struct_as_record=False)["data"].fixture
    rib_fx = loadmat(rib_path, squeeze_me=True, struct_as_record=False)["data"].fixture
    pol_fx = loadmat(pol_path, squeeze_me=True, struct_as_record=False)["data"].fixture
    rna_fx = loadmat(rna_path, squeeze_me=True, struct_as_record=False)["data"].fixture
    m2_ids = json.loads(Path(m2_ids_path).read_text(encoding="utf-8"))["ids"]

    substrate_wids = _parse_wid_array(tl_fx.substrateWholeCellModelIDs)
    enzyme_wids = _parse_wid_array(tl_fx.enzymeWholeCellModelIDs)

    tf_idxs = tuple(int(i) for i in _one_based_indices(tl_fx.enzymeIndexs_translationFactors))
    ef_idxs = tuple(int(i) for i in _one_based_indices(tl_fx.enzymeIndexs_elongationFactors))
    mon_idxs = _one_based_indices(tl_fx.enzymeMonomerLocalIndexs)
    cpx_idxs = _one_based_indices(tl_fx.enzymeComplexLocalIndexs)
    rna_idxs = _one_based_indices(tl_fx.enzymeRNALocalIndexs)

    monomer_enzyme_wids = tuple(enzyme_wids[int(i)] for i in mon_idxs)
    complex_enzyme_wids = tuple(enzyme_wids[int(i)] for i in cpx_idxs)
    rna_enzyme_wids = tuple(enzyme_wids[int(i)] for i in rna_idxs)

    trna_wids = _parse_wid_array(tl_fx.freeTRNAWholeCellModelIDs)
    tmrna_wid = str(tl_fx.aminoacylatedTMRNAWholeCellModelID)

    coding_rows = np.flatnonzero(np.asarray(m2_ids["gene_types_525"]) == "mRNA")
    rna_all_wids = _parse_wid_array(rna_fx.wholeCellModelIDs)
    mature_rows = _one_based_indices(rna_fx.matureIndexs)
    mrna_cols = _one_based_indices(rna_fx.matureMRNAIndexs)
    mrna_wids = tuple(rna_all_wids[int(mature_rows[int(c)])] for c in mrna_cols)
    mrna_gene_comp = np.asarray(rna_fx.matureRNAGeneComposition, dtype=np.int64)[
        np.ix_(coding_rows, mrna_cols)
    ]
    mrna_gene_comp.setflags(write=False)
    mrna_counts_fx = np.asarray(rna_fx.counts, dtype=np.int64)[mature_rows[mrna_cols], 0]
    mrna_counts_fx.setflags(write=False)

    monomer_wids = _parse_wid_array(pol_fx.monomerWholeCellModelIDs)
    monomer_lengths = np.asarray(pol_fx.monomerLengths, dtype=np.int64).reshape(-1).copy()
    monomer_lengths.setflags(write=False)
    monomer_trna_seqs = []
    for raw_seq in np.asarray(pol_fx.monomerTRNASequences, dtype=object).reshape(-1):
        arr = np.asarray(raw_seq, dtype=np.int64).reshape(-1).copy()
        arr.setflags(write=False)
        monomer_trna_seqs.append(arr)
    tag_seq = np.asarray(pol_fx.proteolysisTagTRNASequence, dtype=np.int64).reshape(-1).copy()
    tag_seq.setflags(write=False)

    fx_enzymes = np.asarray(tl_fx.enzymes, dtype=np.int64).reshape(-1).copy()
    fx_enzymes.setflags(write=False)
    fx_bound_enzymes = np.asarray(tl_fx.boundEnzymes, dtype=np.int64).reshape(-1).copy()
    fx_bound_enzymes.setflags(write=False)
    fx_free_trnas = np.asarray(tl_fx.freeTRNAs, dtype=np.int64).reshape(-1).copy()
    fx_free_trnas.setflags(write=False)
    fx_aa_trnas = np.asarray(tl_fx.aminoacylatedTRNAs, dtype=np.int64).reshape(-1).copy()
    fx_aa_trnas.setflags(write=False)

    rib_states = np.asarray(rib_fx.states, dtype=np.int64).reshape(-1).copy()
    rib_states.setflags(write=False)
    rib_bound_mrnas = np.asarray(rib_fx.boundMRNAs, dtype=np.int64).reshape(-1).copy()
    rib_bound_mrnas.setflags(write=False)
    rib_mrna_positions = np.asarray(rib_fx.mRNAPositions, dtype=np.int64).reshape(-1).copy()
    rib_mrna_positions.setflags(write=False)
    rib_tmrna_positions = np.asarray(rib_fx.tmRNAPositions, dtype=np.int64).reshape(-1).copy()
    rib_tmrna_positions.setflags(write=False)

    raw_aborted = np.asarray(pol_fx.abortedPolypeptides, dtype=np.int64)
    pol_aborted = (
        raw_aborted.reshape(-1, 3).copy()
        if raw_aborted.size
        else np.zeros((0, 3), dtype=np.int64)
    )
    pol_aborted.setflags(write=False)

    return _TranslationFixtureBundle(
        step_size_sec=_scalar_float(tl_fx.stepSizeSec),
        ribosome_elongation_rate=_scalar_int(tl_fx.ribosomeElongationRate),
        tmrna_binding_probability=_scalar_float(tl_fx.tmRNABindingProbability),
        substrate_wids=substrate_wids,
        substrate_idx_gtp=_scalar_int(tl_fx.substrateIndexs_gtp) - 1,
        substrate_idx_gdp=_scalar_int(tl_fx.substrateIndexs_gdp) - 1,
        substrate_idx_pi=_scalar_int(tl_fx.substrateIndexs_phosphate) - 1,
        substrate_idx_water=_scalar_int(tl_fx.substrateIndexs_water) - 1,
        substrate_idx_hydrogen=_scalar_int(tl_fx.substrateIndexs_hydrogen) - 1,
        enzyme_wids=enzyme_wids,
        enzyme_idx_translation_factors=tf_idxs,
        enzyme_idx_if1=_scalar_int(tl_fx.enzymeIndexs_initiationFactor1) - 1,
        enzyme_idx_if2=_scalar_int(tl_fx.enzymeIndexs_initiationFactor2) - 1,
        enzyme_idx_if3=_scalar_int(tl_fx.enzymeIndexs_initiationFactor3) - 1,
        enzyme_idx_elongation_factors=ef_idxs,
        enzyme_idx_efg=_scalar_int(tl_fx.enzymeIndexs_elongationGFactor) - 1,
        enzyme_idx_term_factor=_scalar_int(tl_fx.enzymeIndexs_terminationFactor) - 1,
        enzyme_idx_recyc_factor=_scalar_int(tl_fx.enzymeIndexs_recyclingFactor) - 1,
        enzyme_idx_30s=_scalar_int(tl_fx.enzymeIndexs_ribosome30S) - 1,
        enzyme_idx_30s_if3=_scalar_int(tl_fx.enzymeIndexs_ribosome30SIF3) - 1,
        enzyme_idx_50s=_scalar_int(tl_fx.enzymeIndexs_ribosome50S) - 1,
        enzyme_idx_70s=_scalar_int(tl_fx.enzymeIndexs_ribosome70S) - 1,
        enzyme_idx_tmrna=_scalar_int(tl_fx.enzymeIndexs_tmRNA) - 1,
        enzyme_idx_tmrna_bp=_scalar_int(tl_fx.enzymeIndexs_tmRNABindingProtein) - 1,
        enzyme_idx_pth=_scalar_int(tl_fx.enzymeIndexs_peptidylTRNAHydrolase) - 1,
        monomer_enzyme_wids=monomer_enzyme_wids,
        complex_enzyme_wids=complex_enzyme_wids,
        rna_enzyme_wids=rna_enzyme_wids,
        trna_wids=trna_wids,
        tmrna_wid=tmrna_wid,
        mrna_wids=mrna_wids,
        mrna_gene_composition=mrna_gene_comp,
        monomer_wids=monomer_wids,
        monomer_lengths=monomer_lengths,
        monomer_trna_sequences=tuple(monomer_trna_seqs),
        proteolysis_tag_length=_scalar_int(pol_fx.proteolysisTagLength),
        proteolysis_tag_trna_sequence=tag_seq,
        rib_active_value=_scalar_int(rib_fx.activeValue),
        rib_not_exist_value=_scalar_int(rib_fx.notExistValue),
        rib_stalled_value=_scalar_int(rib_fx.stalledValue),
        fixture_enzymes=fx_enzymes,
        fixture_bound_enzymes=fx_bound_enzymes,
        fixture_free_trnas=fx_free_trnas,
        fixture_aa_trnas=fx_aa_trnas,
        fixture_free_tmrna=_scalar_int(tl_fx.freeTMRNA),
        fixture_aa_tmrna=_scalar_int(tl_fx.aminoacylatedTMRNA),
        fixture_bound_tmrna=_scalar_int(tl_fx.boundTMRNA),
        fixture_mrna_counts=mrna_counts_fx,
        fixture_rib_states=rib_states,
        fixture_rib_bound_mrnas=rib_bound_mrnas,
        fixture_rib_mrna_positions=rib_mrna_positions,
        fixture_rib_tmrna_positions=rib_tmrna_positions,
        fixture_pol_aborted=pol_aborted,
    )


def _count_bases(sequences: np.ndarray, n_bases: int) -> np.ndarray:
    """Count occurrences of 1-based base IDs 1..n_bases at each column."""
    width = sequences.shape[1]
    counts = np.zeros((n_bases, width + 1), dtype=np.int64)
    if sequences.shape[0] == 0 or width == 0:
        return counts
    for col in range(width):
        col_vals = sequences[:, col]
        valid = col_vals[(col_vals >= 1) & (col_vals <= n_bases)]
        if valid.size:
            counts[:, col + 1] = np.bincount(valid - 1, minlength=n_bases)
    return counts


def _calculate_elongation_limits(
    sequences: np.ndarray,
    n_bases: int,
    base_amounts: np.ndarray,
    energy: int,
    energy_cost_per_base: int,
) -> tuple[int, np.ndarray, np.ndarray]:
    """Literal port of ``polymerize.m:calculateElongationLimits``."""
    cum_base_counts = np.cumsum(_count_bases(sequences, n_bases), axis=1)
    n_cols = cum_base_counts.shape[1]

    # 0-based column index of the last column where cum_base_counts <= base_amounts.
    ok_bases = cum_base_counts <= base_amounts[:, None]
    base_limits = (n_cols - 1) - np.argmax(ok_bases[:, ::-1], axis=1)

    total_cum = np.sum(cum_base_counts, axis=0)
    ok_energy = total_cum * energy_cost_per_base <= energy
    energy_limit = int((n_cols - 1) - int(np.argmax(ok_energy[::-1])))

    elongation = int(min(int(np.min(base_limits)), energy_limit))
    base_usage = cum_base_counts[:, elongation]

    if elongation + 1 < n_cols:
        limiting_bases = np.flatnonzero(base_limits == elongation)
    else:
        limiting_bases = np.zeros(0, dtype=np.int64)
    return elongation, base_usage, limiting_bases


def _sequence_lengths(sequences: np.ndarray, pad_value: int) -> np.ndarray:
    """Literal port of ``polymerize.m:lengths``."""
    n_seq, width = sequences.shape
    result = np.zeros(n_seq, dtype=np.int64)
    if n_seq == 0 or width == 0:
        return result
    present = sequences != pad_value
    has_any = np.any(present, axis=1)
    if np.any(has_any):
        last_from_right = np.argmax(present[has_any, ::-1], axis=1)
        result[has_any] = width - last_from_right
    return result


def polymerize(
    sequences: np.ndarray,
    base_amounts: np.ndarray,
    n_bases: int,
    base_pad_value: int,
    energy: int,
    energy_cost_per_base: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, int]:
    """Literal port of ``edu.stanford.covert.cell.sim.util.polymerize``."""
    seqs = np.asarray(sequences, dtype=np.int64)
    if seqs.ndim == 1:
        seqs = seqs.reshape(1, -1)
    amounts = np.asarray(base_amounts, dtype=np.int64).reshape(-1).copy()
    n_sequences = int(seqs.shape[0])
    base_costs = np.zeros(n_bases, dtype=np.int64)
    energy_cost = 0
    progress = np.zeros(n_sequences, dtype=np.int64)
    active_seq_idxs = np.arange(n_sequences, dtype=np.int64)
    seq_lengths = _sequence_lengths(seqs, base_pad_value)
    rem_energy = int(energy)

    if n_sequences == 0 or np.any(amounts < 0):
        return progress, amounts, base_costs, rem_energy, energy_cost

    while seqs.shape[0] > 0 and seqs.shape[1] > 0 and rem_energy >= energy_cost_per_base:
        tf = progress[active_seq_idxs] < seq_lengths[active_seq_idxs]
        active_seq_idxs = active_seq_idxs[tf]
        seqs = seqs[tf, :]
        if seqs.shape[0] == 0:
            break

        elongation, base_usage, limiting_bases = _calculate_elongation_limits(
            seqs, n_bases, amounts, rem_energy, energy_cost_per_base
        )

        progress[active_seq_idxs] = np.minimum(
            progress[active_seq_idxs] + elongation,
            seq_lengths[active_seq_idxs],
        )
        amounts -= base_usage
        base_costs += base_usage
        step_energy = energy_cost_per_base * int(np.sum(base_usage))
        rem_energy -= step_energy
        energy_cost += step_energy
        seqs = seqs[:, elongation:]
        if seqs.shape[1] == 0:
            break

        if limiting_bases.size > 0:
            keep = np.ones(seqs.shape[0], dtype=bool)
            for base_idx in limiting_bases:
                base_id = int(base_idx) + 1
                seq_idxs = np.flatnonzero(seqs[:, 0] == base_id)
                if seq_idxs.size == 0:
                    continue
                rand_order = rng.permutation(seq_idxs.size)
                avail = max(0, int(amounts[base_idx]))
                if avail < seq_idxs.size:
                    keep[seq_idxs[rand_order[avail:]]] = False
            active_seq_idxs = active_seq_idxs[keep]
            seqs = seqs[keep, :]
        elif elongation == 0:
            n_last = min(int(rem_energy // energy_cost_per_base), int(active_seq_idxs.size))
            if n_last <= 0:
                break
            idxs = rng.permutation(active_seq_idxs.size)[:n_last]
            progress[active_seq_idxs[idxs]] += 1
            chosen_bases = seqs[idxs, 0]
            valid_chosen = chosen_bases[(chosen_bases >= 1) & (chosen_bases <= n_bases)]
            step_usage = np.bincount(valid_chosen - 1, minlength=n_bases).astype(np.int64)
            amounts -= step_usage
            base_costs += step_usage
            last_energy = energy_cost_per_base * n_last
            rem_energy -= last_energy
            energy_cost += last_energy
            break

    return progress, amounts, base_costs, rem_energy, energy_cost


def _phase_ports_schema() -> dict[str, Any]:
    return {
        "defer_to_step": {"_default": False, "_updater": "set", "_emit": False},
        "request_ready": {"_default": False, "_updater": "set", "_emit": False},
    }


class KarrTranslationV3Process(Process):
    """Primary-source Karr 2012 Translation process."""

    name = "karr_translation_v3"
    defaults: dict[str, Any] = {
        "kinetics_model": None,
        "mechanism_inputs": None,
        "time_step": 1.0,
        "write_substrate_deltas": True,
        "use_allocator_budget": False,
        "substrate_default": 0.0,
        "rng_seed": 0,
        "fixture_path": str(_DEFAULT_TRANSLATION_FIXTURE_PATH),
        "ribosome_fixture_path": str(_DEFAULT_RIBOSOME_FIXTURE_PATH),
        "polypeptide_fixture_path": str(_DEFAULT_POLYPEPTIDE_FIXTURE_PATH),
        "rna_fixture_path": str(_DEFAULT_RNA_FIXTURE_PATH),
        "m2_ids_path": str(_DEFAULT_M2_IDS_PATH),
        "defer_evolution_to_step": False,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        kinetics_model = self.parameters.get("kinetics_model")
        if kinetics_model is None:
            kinetics_model = tl.load_default()
        mechanism_inputs = self.parameters.get("mechanism_inputs")
        if mechanism_inputs is None:
            mechanism_inputs = tl_v2.load_default()

        self.kinetics_model: tl.KarrTranslationModel = kinetics_model
        self.mechanism_inputs: tl_v2.RibosomeMechanismInputs = mechanism_inputs

        bundle = _load_translation_fixture_bundle(
            str(_resolve_fixture_path(self.parameters["fixture_path"])),
            str(_resolve_fixture_path(self.parameters["ribosome_fixture_path"])),
            str(_resolve_fixture_path(self.parameters["polypeptide_fixture_path"])),
            str(_resolve_fixture_path(self.parameters["rna_fixture_path"])),
            str(_resolve_fixture_path(self.parameters["m2_ids_path"])),
        )
        self._fx = bundle

        self.protein_ids: tuple[str, ...] = bundle.monomer_wids
        if self.protein_ids != tuple(self.kinetics_model.protein_wcm_ids):
            raise ValueError("Polypeptide monomerWholeCellModelIDs drift from kinetics model")

        self.aa_ids: tuple[str, ...] = self.kinetics_model.aa_wcm_ids
        self.substrate_wids: tuple[str, ...] = bundle.substrate_wids
        self.substrate_wid_gtp: str = bundle.substrate_wids[bundle.substrate_idx_gtp]
        self.substrate_wid_gdp: str = bundle.substrate_wids[bundle.substrate_idx_gdp]
        self.substrate_wid_pi: str = bundle.substrate_wids[bundle.substrate_idx_pi]
        self.substrate_wid_water: str = bundle.substrate_wids[bundle.substrate_idx_water]
        self.substrate_wid_hydrogen: str = bundle.substrate_wids[bundle.substrate_idx_hydrogen]
        # Translation.m:570-596 requests and consumes ONLY GTP and H2O.
        self.allocation_substrate_wids: tuple[str, ...] = (
            self.substrate_wid_gtp,
            self.substrate_wid_water,
        )

        self.enzyme_wids: tuple[str, ...] = bundle.enzyme_wids
        self.monomer_enzyme_wids: tuple[str, ...] = bundle.monomer_enzyme_wids
        self.complex_enzyme_wids: tuple[str, ...] = bundle.complex_enzyme_wids
        self.rna_enzyme_wids: tuple[str, ...] = bundle.rna_enzyme_wids
        self.trna_wids: tuple[str, ...] = bundle.trna_wids
        self.tmrna_wid: str = bundle.tmrna_wid
        self.trna_and_tmrna_wids: tuple[str, ...] = (*bundle.trna_wids, bundle.tmrna_wid)
        self.mrna_wids: tuple[str, ...] = bundle.mrna_wids
        self.n_trnas: int = len(self.trna_wids)

        self.step_size_sec: float = bundle.step_size_sec
        self.ribosome_elongation_rate: int = bundle.ribosome_elongation_rate
        self.tmrna_binding_probability: float = bundle.tmrna_binding_probability
        self.rib_active_value: int = bundle.rib_active_value
        self.rib_not_exist_value: int = bundle.rib_not_exist_value
        self.rib_stalled_value: int = bundle.rib_stalled_value

        self._monomer_enzyme_set = frozenset(self.monomer_enzyme_wids)
        self._complex_enzyme_set = frozenset(self.complex_enzyme_wids)
        self._enzyme_index_by_wid = {wid: i for i, wid in enumerate(self.enzyme_wids)}

        # Retained only as a read-only attribute for legacy safe-dt tests; never used in biology.
        self._fallback_n_active_ribosomes = int(self.mechanism_inputs.n_active_ribosomes)
        self._rng: np.random.Generator = np.random.default_rng(int(self.parameters["rng_seed"]))

    def fixture_initial_state(self) -> dict[str, Any]:
        """Return canonical flat-fixture initial counts for chassis seeding."""
        fx = self._fx
        free_by_wid = {
            wid: float(fx.fixture_enzymes[i]) for i, wid in enumerate(self.enzyme_wids)
        }
        bound_by_wid = {
            wid: float(fx.fixture_bound_enzymes[i]) for i, wid in enumerate(self.enzyme_wids)
        }
        mrna_map = {
            wid: float(fx.fixture_mrna_counts[i]) for i, wid in enumerate(self.mrna_wids)
        }
        free_trna_map = {
            wid: float(fx.fixture_free_trnas[i]) for i, wid in enumerate(self.trna_wids)
        }
        aa_trna_map = {
            wid: float(fx.fixture_aa_trnas[i]) for i, wid in enumerate(self.trna_wids)
        }
        return {
            "protein_counts": {w: free_by_wid[w] for w in self.monomer_enzyme_wids},
            "protein_bound_counts": {w: bound_by_wid[w] for w in self.monomer_enzyme_wids},
            "complex_counts": {w: free_by_wid[w] for w in self.complex_enzyme_wids},
            "complex_bound_counts": {w: bound_by_wid[w] for w in self.complex_enzyme_wids},
            "rna_modified_counts": {
                **mrna_map,
                **free_trna_map,
                self.tmrna_wid: float(fx.fixture_free_tmrna),
            },
            "rna_aminoacylated_counts": {
                **aa_trna_map,
                self.tmrna_wid: float(fx.fixture_aa_tmrna),
            },
            "rna_bound_counts": {self.tmrna_wid: float(fx.fixture_bound_tmrna)},
            "ribosome": {
                "states": fx.fixture_rib_states.copy(),
                "boundMRNAs": fx.fixture_rib_bound_mrnas.copy(),
                "mRNAPositions": fx.fixture_rib_mrna_positions.copy(),
                "tmRNAPositions": fx.fixture_rib_tmrna_positions.copy(),
            },
            "polypeptide": {
                "boundMRNAs": fx.fixture_rib_bound_mrnas.copy(),
                "nascentMonomerLengths": fx.fixture_rib_mrna_positions.copy(),
                "proteolysisTagLengths": fx.fixture_rib_tmrna_positions.copy(),
                "abortedPolypeptides": fx.fixture_pol_aborted.copy(),
            },
        }

    def ports_schema(self) -> dict[str, Any]:
        rna_modified_wids = (*self.mrna_wids, *self.trna_and_tmrna_wids)
        schema: dict[str, Any] = {
            "rna": {
                "modified_counts": {"*": {"_updater": "accumulate"}},
                "aminoacylated_counts": {"*": {"_updater": "accumulate"}},
            },
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self.monomer_enzyme_wids
                },
                "bound_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self.monomer_enzyme_wids
                },
                "unprocessed_counts": {
                    pid: {
                        "_default": 0.0,
                        "_updater": "accumulate",
                        "_emit": True,
                    }
                    for pid in self.protein_ids
                    if pid not in MIGRATED_WIDS
                },
                "compartment_counts": {
                    "nascent": compartment_counts_schema(MIGRATED_WIDS)["nascent"]
                },
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self.complex_enzyme_wids
                },
                "bound_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self.complex_enzyme_wids
                },
            },
            "rna": {
                "modified_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in rna_modified_wids
                },
                "aminoacylated_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self.trna_and_tmrna_wids
                },
                "bound_counts": {
                    self.tmrna_wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                },
            },
            "ribosome": {
                "states": {
                    "_default": np.zeros(0, dtype=np.int64),
                    "_updater": "set",
                    "_emit": False,
                },
                "boundMRNAs": {
                    "_default": np.zeros(0, dtype=np.int64),
                    "_updater": "set",
                    "_emit": False,
                },
                "mRNAPositions": {
                    "_default": np.zeros(0, dtype=np.int64),
                    "_updater": "set",
                    "_emit": False,
                },
                "tmRNAPositions": {
                    "_default": np.zeros(0, dtype=np.int64),
                    "_updater": "set",
                    "_emit": False,
                },
            },
            "polypeptide": {
                "boundMRNAs": {
                    "_default": np.zeros(0, dtype=np.int64),
                    "_updater": "set",
                    "_emit": False,
                },
                "nascentMonomerLengths": {
                    "_default": np.zeros(0, dtype=np.int64),
                    "_updater": "set",
                    "_emit": False,
                },
                "proteolysisTagLengths": {
                    "_default": np.zeros(0, dtype=np.int64),
                    "_updater": "set",
                    "_emit": False,
                },
                "abortedPolypeptides": {
                    "_default": [],
                    "_updater": "set",
                    "_emit": False,
                },
            },
            "substrates": {
                wid: {
                    "_default": float(self.parameters["substrate_default"]),
                    "_updater": "accumulate",
                    "_emit": True,
                }
                for wid in self.substrate_wids
            },
        }
        if bool(self.parameters["use_allocator_budget"]):
            schema["substrates_allocated"] = {
                self.name: {
                    wid: {"_default": 0.0, "_emit": False}
                    for wid in self.allocation_substrate_wids
                }
            }
        if bool(self.parameters.get("defer_evolution_to_step", False)):
            schema["phase"] = _phase_ports_schema()
        return schema

    @staticmethod
    def _coerce_nonneg_int(value: object) -> int:
        fval = float(value)
        if not np.isfinite(fval):
            raise ValueError(f"Non-finite count: {value}")
        return max(0, int(np.floor(fval + 1e-9)))

    def calculate_request(
        self,
        states: dict[str, Any],
        timestep: float | None = None,
    ) -> dict[str, float]:
        """Literal port of ``Translation.m:570-596`` ``calcResourceRequirements_Current``."""
        fx = self._fx
        dt = float(self.parameters["time_step"]) if timestep is None or timestep <= 0.0 else float(timestep)
        step_rate = max(0, int(np.rint(float(self.ribosome_elongation_rate) * dt)))

        protein_counts = states.get("protein", {}).get("counts", {})
        complex_state = states.get("complex", {})
        complex_counts = complex_state.get("counts", {})
        complex_bound_counts = complex_state.get("bound_counts", {})
        rna_aa = states.get("rna", {}).get("aminoacylated_counts", {})

        if3 = self._coerce_nonneg_int(protein_counts.get(self.enzyme_wids[fx.enzyme_idx_if3], 0.0))
        r30 = self._coerce_nonneg_int(complex_counts.get(self.enzyme_wids[fx.enzyme_idx_30s], 0.0))
        r30_if3 = self._coerce_nonneg_int(
            complex_counts.get(self.enzyme_wids[fx.enzyme_idx_30s_if3], 0.0)
        )
        r50 = self._coerce_nonneg_int(complex_counts.get(self.enzyme_wids[fx.enzyme_idx_50s], 0.0))
        free70 = self._coerce_nonneg_int(
            complex_counts.get(self.enzyme_wids[fx.enzyme_idx_70s], 0.0)
        )
        bound70 = self._coerce_nonneg_int(
            complex_bound_counts.get(self.enzyme_wids[fx.enzyme_idx_70s], 0.0)
        )

        n_ribosomes = free70 + bound70 + min(r30_if3 + min(r30, if3), r50)
        charged_total = sum(
            self._coerce_nonneg_int(rna_aa.get(wid, 0.0)) for wid in self.trna_and_tmrna_wids
        )
        n_initiations = n_ribosomes
        n_elongations = min(charged_total, n_ribosomes * step_rate)
        n_terminations = n_ribosomes

        gtp_req = float(n_initiations + 2 * n_elongations + 3 * n_terminations)
        # Exact MATLAB Translation.m:595 overwrite: result(water) = +nElongations.
        water_req = float(n_elongations)
        return {
            self.substrate_wid_gtp: gtp_req,
            self.substrate_wid_water: water_req,
        }

    def _read_public_enzymes(self, states: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
        protein_state = states.get("protein", {})
        protein_counts = protein_state.get("counts", {}) if isinstance(protein_state, dict) else {}
        protein_bound = (
            protein_state.get("bound_counts", {}) if isinstance(protein_state, dict) else {}
        )
        complex_state = states.get("complex", {})
        complex_counts = complex_state.get("counts", {}) if isinstance(complex_state, dict) else {}
        complex_bound = (
            complex_state.get("bound_counts", {}) if isinstance(complex_state, dict) else {}
        )
        rna_state = states.get("rna", {})
        rna_modified = rna_state.get("modified_counts", {}) if isinstance(rna_state, dict) else {}
        rna_bound = rna_state.get("bound_counts", {}) if isinstance(rna_state, dict) else {}

        free_vec = np.zeros(len(self.enzyme_wids), dtype=np.int64)
        bound_vec = np.zeros(len(self.enzyme_wids), dtype=np.int64)
        for i, wid in enumerate(self.enzyme_wids):
            if wid in self._monomer_enzyme_set:
                free_vec[i] = self._coerce_nonneg_int(protein_counts.get(wid, 0.0))
                bound_vec[i] = self._coerce_nonneg_int(protein_bound.get(wid, 0.0))
            elif wid in self._complex_enzyme_set:
                free_vec[i] = self._coerce_nonneg_int(complex_counts.get(wid, 0.0))
                bound_vec[i] = self._coerce_nonneg_int(complex_bound.get(wid, 0.0))
            else:
                free_vec[i] = self._coerce_nonneg_int(rna_modified.get(wid, 0.0))
                bound_vec[i] = self._coerce_nonneg_int(rna_bound.get(wid, 0.0))
        return free_vec, bound_vec

    def _evolve_state(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        """Literal port of ``Translation.m:606-912`` ``evolveState``."""
        fx = self._fx
        dt = float(timestep) if timestep > 0.0 else float(self.parameters["time_step"])
        elongation_rate = max(0, int(np.rint(float(self.ribosome_elongation_rate) * dt)))

        # 1. Read Ribosome & Polypeptide state and enforce synchronization guard (lines 606-611).
        rib_store = states.get("ribosome", {}) if isinstance(states.get("ribosome"), dict) else {}
        pol_store = (
            states.get("polypeptide", {}) if isinstance(states.get("polypeptide"), dict) else {}
        )
        rib_states = np.asarray(rib_store.get("states", []), dtype=np.int64).reshape(-1).copy()
        rib_bound_mrnas = (
            np.asarray(rib_store.get("boundMRNAs", []), dtype=np.int64).reshape(-1).copy()
        )
        rib_mrna_positions = (
            np.asarray(rib_store.get("mRNAPositions", []), dtype=np.int64).reshape(-1).copy()
        )
        rib_tmrna_positions = (
            np.asarray(rib_store.get("tmRNAPositions", []), dtype=np.int64).reshape(-1).copy()
        )

        pol_bound_mrnas = (
            np.asarray(pol_store.get("boundMRNAs", []), dtype=np.int64).reshape(-1).copy()
        )
        pol_nascent_lengths = (
            np.asarray(pol_store.get("nascentMonomerLengths", []), dtype=np.int64)
            .reshape(-1)
            .copy()
        )
        pol_tag_lengths = (
            np.asarray(pol_store.get("proteolysisTagLengths", []), dtype=np.int64)
            .reshape(-1)
            .copy()
        )
        raw_aborted = np.asarray(pol_store.get("abortedPolypeptides", []), dtype=np.int64)
        pol_aborted = (
            raw_aborted.reshape(-1, 3).copy()
            if raw_aborted.size
            else np.zeros((0, 3), dtype=np.int64)
        )

        if (
            not np.array_equal(rib_bound_mrnas, pol_bound_mrnas)
            or not np.array_equal(rib_mrna_positions, pol_nascent_lengths)
            or not np.array_equal(rib_tmrna_positions, pol_tag_lengths)
            or rib_states.shape != pol_bound_mrnas.shape
        ):
            raise ValueError("Ribosomes and polypeptides must be synchronized")

        # 2. Read enzymes, RNAs, and strict GTP/H2O allocation (lines 615-676).
        free_enz_before, bound_enz_before = self._read_public_enzymes(states)
        tf_idxs = np.asarray(fx.enzyme_idx_translation_factors, dtype=np.int64)
        ef_local_idxs = np.asarray(
            [tf_idxs.tolist().index(i) for i in fx.enzyme_idx_elongation_factors],
            dtype=np.int64,
        )
        idx_if1 = tf_idxs.tolist().index(fx.enzyme_idx_if1)
        idx_if2 = tf_idxs.tolist().index(fx.enzyme_idx_if2)
        idx_if3 = tf_idxs.tolist().index(fx.enzyme_idx_if3)
        idx_efg = tf_idxs.tolist().index(fx.enzyme_idx_efg)
        idx_term = tf_idxs.tolist().index(fx.enzyme_idx_term_factor)
        idx_recyc = tf_idxs.tolist().index(fx.enzyme_idx_recyc_factor)

        free_tf = free_enz_before[tf_idxs].copy()
        bound_tf = bound_enz_before[tf_idxs].copy()
        ribosome_30s = int(free_enz_before[fx.enzyme_idx_30s])
        ribosome_30s_if3 = int(free_enz_before[fx.enzyme_idx_30s_if3])
        ribosome_50s = int(free_enz_before[fx.enzyme_idx_50s])
        ribosome_70s = int(free_enz_before[fx.enzyme_idx_70s])
        bound_ribosome_70s = int(bound_enz_before[fx.enzyme_idx_70s])
        free_tmrna_bp = int(free_enz_before[fx.enzyme_idx_tmrna_bp])
        free_pth = int(free_enz_before[fx.enzyme_idx_pth])

        rna_state = states.get("rna", {}) if isinstance(states.get("rna"), dict) else {}
        rna_modified = (
            rna_state.get("modified_counts", {})
            if isinstance(rna_state.get("modified_counts"), dict)
            else {}
        )
        rna_aminoacylated = (
            rna_state.get("aminoacylated_counts", {})
            if isinstance(rna_state.get("aminoacylated_counts"), dict)
            else {}
        )
        rna_bound = (
            rna_state.get("bound_counts", {})
            if isinstance(rna_state.get("bound_counts"), dict)
            else {}
        )

        free_tmrna_before = self._coerce_nonneg_int(rna_modified.get(self.tmrna_wid, 0.0))
        aa_tmrna_before = self._coerce_nonneg_int(rna_aminoacylated.get(self.tmrna_wid, 0.0))
        bound_tmrna_before = self._coerce_nonneg_int(rna_bound.get(self.tmrna_wid, 0.0))
        free_tmrna = free_tmrna_before
        aa_tmrna = aa_tmrna_before
        bound_tmrna = bound_tmrna_before

        free_trnas_before = np.array(
            [self._coerce_nonneg_int(rna_modified.get(w, 0.0)) for w in self.trna_wids],
            dtype=np.int64,
        )
        aa_trnas_before = np.array(
            [self._coerce_nonneg_int(rna_aminoacylated.get(w, 0.0)) for w in self.trna_wids],
            dtype=np.int64,
        )
        total_trnas = free_trnas_before + aa_trnas_before
        aa_trnas = aa_trnas_before.copy()

        mrna_mature_counts = np.array(
            [self._coerce_nonneg_int(rna_modified.get(w, 0.0)) for w in self.mrna_wids],
            dtype=np.int64,
        )
        mrnas_by_gene = fx.mrna_gene_composition @ mrna_mature_counts
        bnd_probs = mrnas_by_gene.astype(np.int64, copy=True)

        if bool(self.parameters["use_allocator_budget"]):
            grant_source = states.get("substrates_allocated", {}).get(self.name, {})
        else:
            grant_source = states.get("substrates", {})
        if not isinstance(grant_source, dict):
            grant_source = {}
        energy_allocation = self._coerce_nonneg_int(grant_source.get(self.substrate_wid_gtp, 0.0))
        water_allocation = self._coerce_nonneg_int(grant_source.get(self.substrate_wid_water, 0.0))
        available_energy = energy_allocation
        available_water = water_allocation

        # 3. Form 30S-IF3 (lines 629-632).
        new_30s_if3 = min(ribosome_30s, int(free_tf[idx_if3]))
        ribosome_30s_if3 += new_30s_if3
        ribosome_30s -= new_30s_if3
        free_tf[idx_if3] -= new_30s_if3

        # 4. Allocate slot space for new ribosomes (lines 634-647).
        if bound_ribosome_70s + ribosome_30s_if3 > rib_states.size:
            add_n = bound_ribosome_70s + ribosome_30s_if3
            rib_states = np.concatenate(
                [rib_states, np.full(add_n, self.rib_not_exist_value, dtype=np.int64)]
            )
            pol_bound_mrnas = np.concatenate([pol_bound_mrnas, np.zeros(add_n, dtype=np.int64)])
            pol_nascent_lengths = np.concatenate(
                [pol_nascent_lengths, np.zeros(add_n, dtype=np.int64)]
            )
            pol_tag_lengths = np.concatenate([pol_tag_lengths, np.zeros(add_n, dtype=np.int64)])

        # 5. Classify ribosome slots (lines 650-662).
        act_ribs = np.flatnonzero(
            (rib_states == self.rib_active_value) | (rib_states == self.rib_stalled_value)
        )
        not_exist_ribs = np.flatnonzero(rib_states == self.rib_not_exist_value)
        elng_ribs = np.zeros(rib_states.size, dtype=bool)
        elng_seqs = np.zeros((rib_states.size, elongation_rate), dtype=np.int64)
        term_ribs = np.zeros(rib_states.size, dtype=bool)
        active_only = (rib_states == self.rib_active_value) & (pol_bound_mrnas > 0)
        if np.any(active_only):
            term_ribs[active_only] = (
                fx.monomer_lengths[pol_bound_mrnas[active_only] - 1]
                == pol_nascent_lengths[active_only]
            )
        term_ribs |= pol_tag_lengths == fx.proteolysis_tag_length

        # 6. Recycle elongation factors (lines 678-682).
        free_tf[ef_local_idxs] += bound_tf[ef_local_idxs]
        bound_tf[ef_local_idxs] = 0

        # 7. Select bound mRNAs to elongate (lines 684-722).
        n_elong_candidates = min(
            int(act_ribs.size),
            bound_ribosome_70s,
            int(min(available_energy, available_water) // 2),
        )
        if n_elong_candidates > 0:
            rand_order = self._rng.permutation(act_ribs.size)
            for idx in range(n_elong_candidates):
                i = int(act_ribs[int(rand_order[idx])])
                if not term_ribs[i]:
                    if np.all(free_tf[ef_local_idxs] > 0):
                        free_tf[ef_local_idxs] -= 1
                        bound_tf[ef_local_idxs] += 1
                    else:
                        continue
                if rib_states[i] == self.rib_active_value and pol_bound_mrnas[i] > 0:
                    gene_0 = int(pol_bound_mrnas[i]) - 1
                    start = int(pol_nascent_lengths[i])
                    stop = min(int(fx.monomer_lengths[gene_0]), start + elongation_rate)
                    seg = fx.monomer_trna_sequences[gene_0][start:stop]
                    if seg.size > 0:
                        elng_seqs[i, : seg.size] = seg
                    elng_ribs[i] = True
                elif rib_states[i] == self.rib_stalled_value:
                    start = int(pol_tag_lengths[i])
                    stop = min(fx.proteolysis_tag_length, start + elongation_rate)
                    seg = fx.proteolysis_tag_trna_sequence[start:stop]
                    if seg.size > 0:
                        elng_seqs[i, : seg.size] = seg
                    elng_ribs[i] = True
        n_elongating_ribosomes = int(np.sum(elng_ribs))

        # 8. Initiate translation into atomic bound-70S & identified slots (lines 740-767).
        n_initiating_ribosomes = min(
            ribosome_30s_if3,
            ribosome_50s,
            int(free_tf[idx_if1]),
            int(free_tf[idx_if2]),
            max(0, min(available_energy, available_water) - 2 * n_elongating_ribosomes),
            int(np.sum(mrnas_by_gene)),
            int(not_exist_ribs.size),
        )
        if n_initiating_ribosomes > 0:
            ribosome_30s_if3 -= n_initiating_ribosomes
            ribosome_50s -= n_initiating_ribosomes
            bound_ribosome_70s += n_initiating_ribosomes
            free_tf[idx_if3] += n_initiating_ribosomes
            available_energy -= n_initiating_ribosomes
            available_water -= n_initiating_ribosomes
            for idx in range(n_initiating_ribosomes):
                i = int(not_exist_ribs[idx])
                total_prob = float(np.sum(bnd_probs))
                if total_prob <= 0.0:
                    break
                probs = bnd_probs.astype(np.float64) / total_prob
                chosen_gene_0 = int(self._rng.choice(bnd_probs.size, p=probs))
                pol_bound_mrnas[i] = chosen_gene_0 + 1
                pol_nascent_lengths[i] = 0
                pol_tag_lengths[i] = 0
                rib_states[i] = self.rib_active_value
                bnd_probs[chosen_gene_0] = max(0, int(bnd_probs[chosen_gene_0]) - 1)

        # 9. Translate active sequences via polymerize.m (lines 771-795).
        elng_idx = np.flatnonzero(elng_ribs)
        translation_progress = np.zeros(elng_idx.size, dtype=np.int64)
        translation_cost = np.zeros(self.n_trnas, dtype=np.int64)
        if elng_idx.size > 0 and elongation_rate > 0:
            is_first_codon = (pol_nascent_lengths[elng_idx] + pol_tag_lengths[elng_idx]) == 0
            n_first_codon_candidates = int(np.sum(is_first_codon))
            avail_ew = max(0, min(available_energy, available_water - n_first_codon_candidates))
            translation_progress, aa_trnas, translation_cost, avail_ew_2, _ = polymerize(
                elng_seqs[elng_idx, :],
                aa_trnas,
                self.n_trnas,
                0,
                avail_ew,
                2,
                self._rng,
            )
            if np.any(translation_progress > 0):
                energy_spent = avail_ew - avail_ew_2
                first_codon_progressed = int(np.sum(is_first_codon & (translation_progress > 0)))
                available_water -= energy_spent + first_codon_progressed
                available_energy -= energy_spent

                active_elng = rib_states[elng_idx] == self.rib_active_value
                pol_nascent_lengths[elng_idx] += (
                    translation_progress * active_elng.astype(np.int64)
                )
                stalled_elng = rib_states[elng_idx] == self.rib_stalled_value
                if np.any(stalled_elng):
                    pol_tag_lengths[elng_idx] += (
                        translation_progress * stalled_elng.astype(np.int64)
                    )

        # 10. Terminate, remain elongating, or stall (lines 798-878).
        tmp_prog = np.zeros(rib_states.size, dtype=np.int64)
        if elng_idx.size > 0:
            tmp_prog[elng_idx] = translation_progress
        monomer_deltas = np.zeros(len(self.protein_ids), dtype=np.int64)
        new_aborted: list[tuple[int, int, int]] = []

        if rib_states.size > 0:
            term_order = self._rng.permutation(rib_states.size)
            for raw_i in term_order:
                i = int(raw_i)
                gene_done = (
                    pol_bound_mrnas[i] > 0
                    and pol_nascent_lengths[i] >= int(fx.monomer_lengths[pol_bound_mrnas[i] - 1])
                )
                tag_done = pol_tag_lengths[i] >= fx.proteolysis_tag_length
                if elng_ribs[i] and (tmp_prog[i] > 0 or gene_done or tag_done):
                    if (
                        (gene_done or tag_done)
                        and free_tf[idx_term] > 0
                        and free_tf[idx_recyc] > 0
                        and (free_tf[idx_efg] > 0 or tmp_prog[i] > 0)
                        and free_tf[idx_if3] > 0
                        and available_energy >= 2
                        and available_water >= 2
                    ):
                        available_energy -= 2
                        available_water -= 2
                        if rib_states[i] == self.rib_active_value:
                            monomer_deltas[pol_bound_mrnas[i] - 1] += 1
                        elif rib_states[i] == self.rib_stalled_value:
                            new_aborted.append(
                                (
                                    int(pol_bound_mrnas[i]),
                                    int(pol_nascent_lengths[i]),
                                    fx.proteolysis_tag_length,
                                )
                            )
                            bound_tmrna -= 1
                            free_tmrna += 1
                        rib_states[i] = self.rib_not_exist_value
                        pol_nascent_lengths[i] = 0
                        pol_tag_lengths[i] = 0
                        pol_bound_mrnas[i] = 0
                        bound_ribosome_70s -= 1
                        ribosome_30s += 1
                        ribosome_50s += 1
                elif (
                    rib_states[i] == self.rib_active_value
                    and pol_nascent_lengths[i] > 0
                    and aa_tmrna > 0
                    and free_tmrna_bp > 0
                    and free_pth > 0
                    and float(self._rng.random()) < self.tmrna_binding_probability
                ):
                    rib_states[i] = self.rib_stalled_value
                    bound_tmrna += 1
                    aa_tmrna -= 1
                    pol_tag_lengths[i] = 1

        if new_aborted:
            pol_aborted = np.vstack([pol_aborted, np.asarray(new_aborted, dtype=np.int64)])

        # 11. Synchronize Ribosome and Polypeptide (lines 883-886).
        rib_bound_mrnas_out = pol_bound_mrnas.copy()
        rib_mrna_positions_out = pol_nascent_lengths.copy()
        rib_tmrna_positions_out = pol_tag_lengths.copy()

        # 12. Reassemble free/bound enzyme vectors & emit public-port deltas (lines 889-911).
        free_enz_after = free_enz_before.copy()
        bound_enz_after = bound_enz_before.copy()
        free_enz_after[tf_idxs] = free_tf
        bound_enz_after[tf_idxs] = bound_tf
        free_enz_after[fx.enzyme_idx_30s] = ribosome_30s
        free_enz_after[fx.enzyme_idx_30s_if3] = ribosome_30s_if3
        free_enz_after[fx.enzyme_idx_50s] = ribosome_50s
        free_enz_after[fx.enzyme_idx_70s] = ribosome_70s
        bound_enz_after[fx.enzyme_idx_70s] = bound_ribosome_70s
        free_enz_after[fx.enzyme_idx_tmrna_bp] = free_tmrna_bp
        free_enz_after[fx.enzyme_idx_pth] = free_pth

        free_trnas_after = total_trnas - aa_trnas

        protein_counts_delta: dict[str, float] = {}
        protein_bound_delta: dict[str, float] = {}
        complex_counts_delta: dict[str, float] = {}
        complex_bound_delta: dict[str, float] = {}
        for i, wid in enumerate(self.enzyme_wids):
            d_free = int(free_enz_after[i] - free_enz_before[i])
            d_bound = int(bound_enz_after[i] - bound_enz_before[i])
            if wid in self._monomer_enzyme_set:
                if d_free != 0:
                    protein_counts_delta[wid] = float(d_free)
                if d_bound != 0:
                    protein_bound_delta[wid] = float(d_bound)
            elif wid in self._complex_enzyme_set:
                if d_free != 0:
                    complex_counts_delta[wid] = float(d_free)
                if d_bound != 0:
                    complex_bound_delta[wid] = float(d_bound)

        unprocessed_delta: dict[str, float] = {}
        migrated_nascent_delta: dict[str, dict[str, float]] = {}
        for i, pid in enumerate(self.protein_ids):
            delta_i = int(monomer_deltas[i])
            if delta_i == 0:
                continue
            if pid in MIGRATED_WIDS:
                migrated_nascent_delta[pid] = {"c": float(delta_i)}
            else:
                unprocessed_delta[pid] = float(delta_i)

        rna_mod_delta: dict[str, float] = {}
        rna_aa_delta: dict[str, float] = {}
        rna_bound_delta: dict[str, float] = {}
        for k, wid in enumerate(self.trna_wids):
            d_free = int(free_trnas_after[k] - free_trnas_before[k])
            d_aa = int(aa_trnas[k] - aa_trnas_before[k])
            if d_free != 0:
                rna_mod_delta[wid] = float(d_free)
            if d_aa != 0:
                rna_aa_delta[wid] = float(d_aa)
        if free_tmrna != free_tmrna_before:
            rna_mod_delta[self.tmrna_wid] = float(free_tmrna - free_tmrna_before)
        if aa_tmrna != aa_tmrna_before:
            rna_aa_delta[self.tmrna_wid] = float(aa_tmrna - aa_tmrna_before)
        if bound_tmrna != bound_tmrna_before:
            rna_bound_delta[self.tmrna_wid] = float(bound_tmrna - bound_tmrna_before)

        update: dict[str, Any] = {
            "ribosome": {
                "states": rib_states,
                "boundMRNAs": rib_bound_mrnas_out,
                "mRNAPositions": rib_mrna_positions_out,
                "tmRNAPositions": rib_tmrna_positions_out,
            },
            "polypeptide": {
                "boundMRNAs": pol_bound_mrnas.copy(),
                "nascentMonomerLengths": pol_nascent_lengths.copy(),
                "proteolysisTagLengths": pol_tag_lengths.copy(),
                "abortedPolypeptides": pol_aborted,
            },
        }

        protein_update: dict[str, Any] = {}
        if protein_counts_delta:
            protein_update["counts"] = protein_counts_delta
        if protein_bound_delta:
            protein_update["bound_counts"] = protein_bound_delta
        if unprocessed_delta:
            protein_update["unprocessed_counts"] = unprocessed_delta
        if migrated_nascent_delta:
            protein_update["compartment_counts"] = {"nascent": migrated_nascent_delta}
        if protein_update:
            update["protein"] = protein_update

        complex_update: dict[str, Any] = {}
        if complex_counts_delta:
            complex_update["counts"] = complex_counts_delta
        if complex_bound_delta:
            complex_update["bound_counts"] = complex_bound_delta
        if complex_update:
            update["complex"] = complex_update

        rna_update: dict[str, Any] = {}
        if rna_mod_delta:
            rna_update["modified_counts"] = rna_mod_delta
        if rna_aa_delta:
            rna_update["aminoacylated_counts"] = rna_aa_delta
        if rna_bound_delta:
            rna_update["bound_counts"] = rna_bound_delta
        if rna_update:
            update["rna"] = rna_update

        if bool(self.parameters["write_substrate_deltas"]):
            energy_used = energy_allocation - available_energy
            water_used = water_allocation - available_water
            total_trna_cost = int(np.sum(translation_cost))
            substrate_update: dict[str, float] = {}
            if energy_used != 0:
                substrate_update[self.substrate_wid_gtp] = float(-energy_used)
                substrate_update[self.substrate_wid_gdp] = float(energy_used)
                substrate_update[self.substrate_wid_pi] = float(energy_used)
            if water_used != 0:
                substrate_update[self.substrate_wid_water] = float(-water_used)
            h_produced = energy_used + total_trna_cost
            if h_produced != 0:
                substrate_update[self.substrate_wid_hydrogen] = float(h_produced)
            if substrate_update:
                update["substrates"] = substrate_update

        return update

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        phase = states.get("phase")
        if (
            bool(self.parameters.get("defer_evolution_to_step", False))
            and isinstance(phase, dict)
            and phase.get("defer_to_step") is True
        ):
            if phase.get("request_ready") is True:
                update = self._evolve_state(timestep, states)
                update["phase"] = {"request_ready": False}
                return update
            return {"phase": {"request_ready": True}}
        return self._evolve_state(timestep, states)


class KarrTranslationV3EvolutionStep(Step):
    """Execute Translation post-allocation and strictly after tRNAAminoacylation."""

    name = "karr_translation_evolution"
    defaults: dict[str, Any] = {"translation_process": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        proc = self.parameters.get("translation_process")
        if not isinstance(proc, KarrTranslationV3Process):
            raise ValueError(
                "KarrTranslationV3EvolutionStep requires parameter: translation_process"
            )
        self._tl_proc = proc

    def ports_schema(self) -> dict[str, Any]:
        schema = self._tl_proc.ports_schema()
        if "phase" not in schema:
            schema["phase"] = _phase_ports_schema()
        return schema

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        phase = states.get("phase", {})
        if not isinstance(phase, dict) or phase.get("request_ready") is not True:
            return {}
        return self._tl_proc.next_update(float(self._tl_proc.parameters["time_step"]), states)


__all__ = [
    "TL_PHASE_STORE_KEY",
    "KarrTranslationV3Process",
    "KarrTranslationV3EvolutionStep",
    "polymerize",
]
