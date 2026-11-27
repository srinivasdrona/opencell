"""Vivarium Process wrapper for primary-source Karr Transcription.

Primary sources:
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/Transcription.m``
  - ``:251-285`` substrate (12) and enzyme (6) vocabularies and indices
  - ``:364-370`` nascent TU RNA binding (``rna.nascentIndexs``)
  - ``:609-615`` ``calcResourceRequirements_Current`` (NMP-composition NTP + H2O demand)
  - ``:618-973`` ``evolveState`` (RNAP state machine, sequence-driven ``polymerize``,
    water-clipped termination, exact PPI/H2O/H stoichiometry)
  - ``:978-986`` two-column ``(nTU, 2)`` chromosome-copy binding probabilities
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+state/Metabolite.m:208-211``
  ``nmpComposition = biomassComposition(nmpIndexs, :) / sum(biomassComposition(nmpIndexs, :), 'all')``
- ``data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+util/polymerize.m``
- ``data/karr_fixtures/per_process/Transcription_flat.mat``

Dynamic-pool discipline (A3 step 2, non-negotiable):
- Read consumer inputs (``complex.counts``, ``protein.counts``, ``substrates_allocated``,
  ``tx_rate_fold_change``, ``chromosome``) inside every ``next_update`` call.
- Never cache runtime store counts in ``__init__`` or read any ``trace_hint`` / oracle file.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat
from vivarium.core.process import Process

from opencell.m2 import transcription as tx
from opencell.m2 import transcription_v2 as tx_v2
from opencell.state.chromosome_store import ChromosomeStore, sparse_triplet_schema

_DEFAULT_TX_FIXTURE_PATH = "data/karr_fixtures/per_process/Transcription_flat.mat"
_BASE_TO_INT: dict[str, int] = {"A": 0, "C": 1, "G": 2, "U": 3, "T": 3}


def _resolve_fixture_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.exists():
        return candidate
    repo_root = Path(__file__).resolve().parents[2]
    rooted = repo_root / candidate
    if rooted.exists():
        return rooted
    raise FileNotFoundError(f"Transcription fixture not found: {path}")


def _parse_wids(raw: object) -> tuple[str, ...]:
    arr = np.asarray(raw, dtype=object).reshape(-1)
    out: list[str] = []
    for item in arr:
        val: object = item
        while isinstance(val, np.ndarray):
            if val.size == 0:
                val = ""
                break
            val = val.flat[0]
        out.append(str(val))
    return tuple(out)


def _scalar_int(value: object) -> int:
    return int(np.rint(float(np.asarray(value, dtype=float).reshape(-1)[0])))


def _scalar_float(value: object) -> float:
    return float(np.asarray(value, dtype=float).reshape(-1)[0])


@dataclass(frozen=True)
class _TranscriptionFixtureData:
    substrate_wids: tuple[str, ...]
    ntp_wids: tuple[str, ...]
    ppi_wid: str
    water_wid: str
    hydrogen_wid: str
    enzyme_wids: tuple[str, ...]
    monomer_enzyme_wids: tuple[str, ...]
    complex_enzyme_wids: tuple[str, ...]
    sigma_wid: str
    elongation_factor_wid: str
    termination_factor_wid: str
    rnap_wid: str
    rnap_holo_wid: str
    enzymes_snapshot: tuple[float, ...]
    bound_enzymes_snapshot: tuple[float, ...]
    elongation_rate: float
    nmp_composition: tuple[float, ...]
    state_transition_probabilities: tuple[tuple[float, ...], ...]
    idx_active: int
    idx_sb: int
    idx_nsb: int
    idx_free: int
    val_active: int
    val_sb: int
    val_nsb: int
    val_free: int
    val_not_exist: int
    tu_wids: tuple[str, ...]
    tu_lengths: tuple[int, ...]
    tu_binding_probs: tuple[float, ...]
    tu_sequences_encoded: tuple[bytes, ...]
    init_rnap_states: tuple[int, ...]
    init_bound_tu: tuple[int, ...]
    init_bound_chr: tuple[int, ...]
    n_active_snapshot: int


@lru_cache(maxsize=4)
def _load_transcription_fixture(fixture_path: str) -> _TranscriptionFixtureData:
    resolved = _resolve_fixture_path(fixture_path)
    fx = loadmat(str(resolved), squeeze_me=True, struct_as_record=False)["data"].fixture

    substrate_wids = _parse_wids(fx.substrateWholeCellModelIDs)
    ntp_idx0 = np.asarray(fx.substrateIndexs_ntp, dtype=int).reshape(-1) - 1
    ntp_wids = tuple(substrate_wids[int(i)] for i in ntp_idx0)
    ppi_wid = substrate_wids[_scalar_int(fx.substrateIndexs_diphosphate) - 1]
    water_wid = substrate_wids[_scalar_int(fx.substrateIndexs_water) - 1]
    hydrogen_wid = substrate_wids[_scalar_int(fx.substrateIndexs_hydrogen) - 1]

    enzyme_wids = _parse_wids(fx.enzymeWholeCellModelIDs)
    monomer_idx0 = np.asarray(fx.enzymeMonomerLocalIndexs, dtype=int).reshape(-1) - 1
    complex_idx0 = np.asarray(fx.enzymeComplexLocalIndexs, dtype=int).reshape(-1) - 1
    monomer_enzyme_wids = tuple(enzyme_wids[int(i)] for i in monomer_idx0)
    complex_enzyme_wids = tuple(enzyme_wids[int(i)] for i in complex_idx0)

    sigma_wid = enzyme_wids[_scalar_int(fx.enzymeIndexs_sigmaFactor) - 1]
    elongation_factor_wid = enzyme_wids[_scalar_int(fx.enzymeIndexs_elongationFactor) - 1]
    termination_factor_wid = enzyme_wids[_scalar_int(fx.enzymeIndexs_terminationFactor) - 1]
    rnap_wid = enzyme_wids[_scalar_int(fx.enzymeIndexs_rnaPolymerase) - 1]
    rnap_holo_wid = enzyme_wids[_scalar_int(fx.enzymeIndexs_rnaPolymeraseHoloenzyme) - 1]

    enzymes_snapshot = tuple(float(x) for x in np.asarray(fx.enzymes, dtype=float).reshape(-1))
    bound_enzymes_snapshot = tuple(
        float(x) for x in np.asarray(fx.boundEnzymes, dtype=float).reshape(-1)
    )
    elongation_rate = _scalar_float(fx.rnaPolymeraseElongationRate)
    p_st = np.asarray(fx.stateTransitionProbabilities, dtype=float)
    state_transition_probabilities = tuple(tuple(float(v) for v in row) for row in p_st)

    states = np.asarray(fx.states, dtype=object).reshape(-1)
    st_met = states[1]
    nmp_idx0 = np.asarray(st_met.nmpIndexs, dtype=int).reshape(-1) - 1
    biomass_comp = np.asarray(st_met.biomassComposition, dtype=float)
    nmp_raw = biomass_comp[nmp_idx0, :].sum(axis=1)
    nmp_total = float(np.sum(nmp_raw))
    if nmp_total <= 0.0 or not np.isfinite(nmp_total):
        raise ValueError(f"Invalid NMP biomass composition sum in {resolved}: {nmp_total}")
    nmp_composition = tuple(float(v / nmp_total) for v in nmp_raw)

    st_rnap = states[6]
    idx_active = _scalar_int(st_rnap.activelyTranscribingIndex) - 1
    idx_sb = _scalar_int(st_rnap.specificallyBoundIndex) - 1
    idx_nsb = _scalar_int(st_rnap.nonSpecificallyBoundIndex) - 1
    idx_free = _scalar_int(st_rnap.freeIndex) - 1
    val_active = _scalar_int(st_rnap.activelyTranscribingValue)
    val_sb = _scalar_int(st_rnap.specificallyBoundValue)
    val_nsb = _scalar_int(st_rnap.nonSpecificallyBoundValue)
    val_free = _scalar_int(st_rnap.freeValue)
    val_not_exist = _scalar_int(st_rnap.notExistValue)

    st_tr = states[7]
    tu_wids = _parse_wids(st_tr.transcriptionUnitWholeCellModelIDs)
    tu_lengths = tuple(
        int(x) for x in np.asarray(st_tr.transcriptionUnitLengths, dtype=int).reshape(-1)
    )
    tu_binding_probs = tuple(
        float(x)
        for x in np.asarray(fx.transcriptionUnitBindingProbabilities, dtype=float).reshape(-1)
    )
    raw_seqs = _parse_wids(st_tr.transcriptionUnitSequences)
    if len(raw_seqs) != len(tu_wids) or len(tu_lengths) != len(tu_wids):
        raise ValueError(
            "Transcription fixture TU dimension mismatch: "
            f"wids={len(tu_wids)} lengths={len(tu_lengths)} seqs={len(raw_seqs)}"
        )
    encoded_seqs: list[bytes] = []
    for seq in raw_seqs:
        encoded = np.fromiter(
            (_BASE_TO_INT.get(ch, -1) for ch in seq),
            dtype=np.int8,
            count=len(seq),
        )
        encoded_seqs.append(encoded.tobytes())

    rnap_states_arr = np.asarray(st_rnap.states, dtype=int).reshape(-1)
    bound_tus_arr = np.asarray(st_tr.boundTranscriptionUnits, dtype=int).reshape(-1) - 1
    bound_chr_arr = np.asarray(st_tr.boundTranscriptChromosome, dtype=int).reshape(-1)
    n_slots = min(rnap_states_arr.size, bound_tus_arr.size, bound_chr_arr.size)
    init_rnap_states: list[int] = []
    init_bound_tu: list[int] = []
    init_bound_chr: list[int] = []
    for slot_i in range(n_slots):
        sval = int(rnap_states_arr[slot_i])
        if sval == val_not_exist:
            continue
        tu_i = int(bound_tus_arr[slot_i])
        chr_i = int(bound_chr_arr[slot_i])
        if sval >= val_active and not (0 <= tu_i < len(tu_wids)):
            continue
        init_rnap_states.append(sval)
        init_bound_tu.append(tu_i if 0 <= tu_i < len(tu_wids) else -1)
        init_bound_chr.append(chr_i if chr_i > 0 else 0)

    n_active_snapshot = int(sum(1 for sval in init_rnap_states if sval >= val_active))

    return _TranscriptionFixtureData(
        substrate_wids=substrate_wids,
        ntp_wids=ntp_wids,
        ppi_wid=ppi_wid,
        water_wid=water_wid,
        hydrogen_wid=hydrogen_wid,
        enzyme_wids=enzyme_wids,
        monomer_enzyme_wids=monomer_enzyme_wids,
        complex_enzyme_wids=complex_enzyme_wids,
        sigma_wid=sigma_wid,
        elongation_factor_wid=elongation_factor_wid,
        termination_factor_wid=termination_factor_wid,
        rnap_wid=rnap_wid,
        rnap_holo_wid=rnap_holo_wid,
        enzymes_snapshot=enzymes_snapshot,
        bound_enzymes_snapshot=bound_enzymes_snapshot,
        elongation_rate=elongation_rate,
        nmp_composition=nmp_composition,
        state_transition_probabilities=state_transition_probabilities,
        idx_active=idx_active,
        idx_sb=idx_sb,
        idx_nsb=idx_nsb,
        idx_free=idx_free,
        val_active=val_active,
        val_sb=val_sb,
        val_nsb=val_nsb,
        val_free=val_free,
        val_not_exist=val_not_exist,
        tu_wids=tu_wids,
        tu_lengths=tu_lengths,
        tu_binding_probs=tu_binding_probs,
        tu_sequences_encoded=tuple(encoded_seqs),
        init_rnap_states=tuple(init_rnap_states),
        init_bound_tu=tuple(init_bound_tu),
        init_bound_chr=tuple(init_bound_chr),
        n_active_snapshot=n_active_snapshot,
    )


def _polymerize(
    seq_rows: np.ndarray,
    base_amounts: np.ndarray,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact port of ``edu.stanford.covert.cell.sim.util.polymerize`` (energyCostPerBase = 0)."""
    n_seq, n_cols = seq_rows.shape
    progress = np.zeros(n_seq, dtype=np.int64)
    rem = np.asarray(base_amounts, dtype=np.int64).copy()
    used = np.zeros(4, dtype=np.int64)

    if n_seq == 0 or n_cols == 0 or np.any(rem < 0):
        return progress, rem, used

    # Trailing-pad lengths: number of valid bases per row.
    seq_lengths = np.sum(seq_rows >= 0, axis=1, dtype=np.int64)
    active_idxs = np.arange(n_seq, dtype=np.int64)
    cur_seqs = seq_rows

    while cur_seqs.shape[0] > 0 and cur_seqs.shape[1] > 0:
        still_active = progress[active_idxs] < seq_lengths[active_idxs]
        if not np.any(still_active):
            break
        active_idxs = active_idxs[still_active]
        cur_seqs = cur_seqs[still_active, :]

        ncols = cur_seqs.shape[1]
        counts = np.zeros((4, ncols + 1), dtype=np.int64)
        for base_i in range(4):
            counts[base_i, 1:] = np.sum(cur_seqs == base_i, axis=0, dtype=np.int64)
        cum_counts = np.cumsum(counts, axis=1)

        base_limits = np.zeros(4, dtype=np.int64)
        for base_i in range(4):
            ok = np.flatnonzero(cum_counts[base_i, :] <= rem[base_i])
            base_limits[base_i] = int(ok[-1]) if ok.size > 0 else 0

        elongation = int(np.min(base_limits))
        base_usage = cum_counts[:, elongation]

        progress[active_idxs] = np.minimum(
            progress[active_idxs] + elongation,
            seq_lengths[active_idxs],
        )
        rem -= base_usage
        used += base_usage
        cur_seqs = cur_seqs[:, elongation:]
        if cur_seqs.shape[1] == 0:
            break

        limiting_bases = np.flatnonzero(base_limits == elongation)
        if limiting_bases.size == 0:
            break

        keep = np.ones(cur_seqs.shape[0], dtype=bool)
        for base_i in limiting_bases:
            need_idx = np.flatnonzero(cur_seqs[:, 0] == int(base_i))
            avail = int(rem[int(base_i)])
            if need_idx.size > avail:
                perm = rng.permutation(need_idx.size)
                keep[need_idx[perm[avail:]]] = False
        active_idxs = active_idxs[keep]
        cur_seqs = cur_seqs[keep, :]

    return progress, rem, used


def _chromosome_has_second_copy(chrom_state: Any) -> bool:
    """Detect whether chromosome copy 2 is polymerized (Transcription.m:750-766)."""
    if not isinstance(chrom_state, dict) or not chrom_state:
        return False
    if chrom_state.get("replication_state") == "complete":
        return True
    poly = chrom_state.get("polymerizedRegions")
    if isinstance(poly, dict):
        strands = np.asarray(poly.get("strands", ()), dtype=np.int64).reshape(-1)
        values = np.asarray(poly.get("values", ()), dtype=np.int64).reshape(-1)
        n = min(strands.size, values.size)
        if n > 0 and bool(np.any((strands[:n] >= 2) & (values[:n] > 0))):
            return True
    return False


class KarrTranscriptionV3Process(Process):
    """Primary-source Karr Transcription process on the 335 fixture TUs.

    Implements ``Transcription.m``:
    - ``calcResourceRequirements_Current`` (:609-615): NMP-composition NTP demand
      and ``H2O = nActive``.
    - ``evolveState`` (:618-973): RNAP state transitions (free/NSB -> specifically
      bound -> actively transcribing -> terminated), greedy sequence-driven NTP
      polymerization (``polymerize.m``), water-clipped termination releasing nascent
      ``TU_001..TU_335`` RNAs, and exact ``-usedNTPs``, ``+sum(usedNTPs) PPI``,
      ``-nTrmPols H2O``, ``+nTrmPols H`` integer stoichiometry.
    - Two-column ``(copy1, copy2)`` ``tx_rate_fold_change`` preservation with scalar
      backward compatibility.
    """

    name = "karr_transcription_v3"
    defaults: dict[str, Any] = {
        "kinetics_model": None,
        "mechanism_inputs": None,
        "fixture_path": _DEFAULT_TX_FIXTURE_PATH,
        "time_step": 1.0,
        "write_substrate_deltas": True,
        "use_allocator_budget": False,
        "substrate_default": 0.0,
        "rng_seed": 0,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        kinetics_model = self.parameters.get("kinetics_model")
        if kinetics_model is None:
            kinetics_model = tx.calibrated_chassis_model(tx.load_default())
        mechanism_inputs = self.parameters.get("mechanism_inputs")
        if mechanism_inputs is None:
            mechanism_inputs = tx_v2.load_default()

        self.kinetics_model: tx.KarrTranscriptionModel = kinetics_model
        self.mechanism_inputs: tx_v2.MechanismInputs = mechanism_inputs
        self.gene_ids = self.kinetics_model.gene_wcm_ids

        fx = _load_transcription_fixture(str(self.parameters["fixture_path"]))
        self._fx = fx
        self.substrate_wids: tuple[str, ...] = fx.substrate_wids
        self.consumed_substrates: tuple[str, ...] = fx.ntp_wids
        self._ntp_wids: tuple[str, ...] = fx.ntp_wids
        self._ppi_wid: str = fx.ppi_wid
        self._water_wid: str = fx.water_wid
        self._hydrogen_wid: str = fx.hydrogen_wid
        self.allocation_substrate_wids: tuple[str, ...] = (*fx.ntp_wids, fx.water_wid)

        self.enzyme_wids: tuple[str, ...] = fx.enzyme_wids
        self.monomer_enzyme_wids: tuple[str, ...] = fx.monomer_enzyme_wids
        self.complex_enzyme_wids: tuple[str, ...] = fx.complex_enzyme_wids
        self._enzyme_snapshot_by_wid: dict[str, float] = dict(
            zip(fx.enzyme_wids, fx.enzymes_snapshot, strict=True)
        )
        self._bound_enzyme_snapshot_by_wid: dict[str, float] = dict(
            zip(fx.enzyme_wids, fx.bound_enzymes_snapshot, strict=True)
        )

        self.tu_wids: tuple[str, ...] = fx.tu_wids
        self.rna_wids: tuple[str, ...] = fx.tu_wids
        self.rna_primary_wids: tuple[str, ...] = fx.tu_wids
        self._tu_idx_by_wid: dict[str, int] = {wid: idx for idx, wid in enumerate(self.tu_wids)}
        self._tu_lengths: np.ndarray = np.asarray(fx.tu_lengths, dtype=np.int64)
        self._tu_binding_probs: np.ndarray = np.asarray(fx.tu_binding_probs, dtype=np.float64)
        self._tu_sequences: tuple[np.ndarray, ...] = tuple(
            np.frombuffer(buf, dtype=np.int8) for buf in fx.tu_sequences_encoded
        )

        self.elongation_rate: float = float(fx.elongation_rate)
        self.nmp_composition: np.ndarray = np.asarray(fx.nmp_composition, dtype=np.float64)
        self._state_transition_probs: np.ndarray = np.asarray(
            fx.state_transition_probabilities, dtype=np.float64
        )
        self._fallback_n_active_rnap: int = int(fx.n_active_snapshot)
        self._chromosome_shape: tuple[int, int] = (ChromosomeStore.DEFAULT_SEQUENCE_LEN, 4)

        self._rnap_states: np.ndarray = np.asarray(fx.init_rnap_states, dtype=np.int64).copy()
        self._bound_tu: np.ndarray = np.asarray(fx.init_bound_tu, dtype=np.int64).copy()
        self._bound_chr: np.ndarray = np.asarray(fx.init_bound_chr, dtype=np.int64).copy()
        self._rng = np.random.default_rng(int(self.parameters["rng_seed"]))

    def calc_resource_requirements(self, n_active_rnap: float, dt_s: float = 1.0) -> dict[str, float]:
        """Exact ``Transcription.m:609-615`` substrate demand for the allocator."""
        active = max(0.0, float(n_active_rnap))
        scale_dt = max(0.0, float(dt_s))
        requests: dict[str, float] = {}
        for idx, ntp_wid in enumerate(self._ntp_wids):
            requests[ntp_wid] = (
                2.0 * float(self.nmp_composition[idx]) * active * self.elongation_rate * scale_dt
            )
        requests[self._water_wid] = active * scale_dt
        return requests

    def ports_schema(self) -> dict[str, Any]:
        schema: dict[str, Any] = {
            "rna": {
                "counts": {
                    tu_wid: {
                        "_default": 0.0,
                        "_updater": "accumulate",
                        "_emit": True,
                    }
                    for tu_wid in self.tu_wids
                }
            },
            "substrates": {
                wid: {
                    "_default": float(self.parameters["substrate_default"]),
                    "_updater": "accumulate",
                    "_emit": True,
                }
                for wid in self.substrate_wids
            },
            "protein": {
                "counts": {
                    wid: {
                        "_default": float(self._enzyme_snapshot_by_wid.get(wid, 0.0)),
                        "_updater": "accumulate",
                        "_emit": False,
                    }
                    for wid in self.monomer_enzyme_wids
                }
            },
            "complex": {
                "counts": {
                    self._fx.rnap_wid: {
                        "_default": float(self._fallback_n_active_rnap),
                        "_updater": "accumulate",
                        "_emit": False,
                    },
                    self._fx.rnap_holo_wid: {
                        "_default": 0.0,
                        "_updater": "accumulate",
                        "_emit": False,
                    },
                }
            },
            "boundEnzymes": {
                wid: {
                    "_default": 0.0,
                    "_updater": "accumulate",
                    "_emit": False,
                }
                for wid in self.enzyme_wids
            },
            "tx_rate_fold_change": {
                tu_wid: {"_default": 1.0, "_updater": "set", "_emit": False}
                for tu_wid in self.tu_wids
            },
            "chromosome": {
                "polymerizedRegions": sparse_triplet_schema(self._chromosome_shape, emit=False),
            },
        }
        if bool(self.parameters["use_allocator_budget"]):
            schema["substrates_allocated"] = {
                self.name: {
                    wid: {"_default": 0.0, "_emit": False} for wid in self.allocation_substrate_wids
                }
            }
        return schema

    def _stochastic_round_nonnegative(self, expected_count: float) -> int:
        if not np.isfinite(expected_count):
            raise RuntimeError(f"non-finite expected count {expected_count}")
        magnitude = max(0.0, float(expected_count))
        base = int(np.floor(magnitude))
        frac = float(np.clip(magnitude - float(base), 0.0, 1.0))
        return base + int(self._rng.binomial(1, frac))

    def _read_factor_count(self, wid: str, states: dict[str, Any]) -> int:
        enzymes = states.get("enzymes")
        if isinstance(enzymes, dict) and wid in enzymes:
            raw = float(enzymes[wid])
            return max(0, int(np.rint(raw))) if np.isfinite(raw) else 0
        protein_counts = states.get("protein", {}).get("counts", {})
        if isinstance(protein_counts, dict) and wid in protein_counts:
            raw = float(protein_counts[wid])
            return max(0, int(np.rint(raw))) if np.isfinite(raw) else 0
        return max(0, int(np.rint(self._enzyme_snapshot_by_wid.get(wid, 0.0))))

    def _read_rnap_active_cap(self, states: dict[str, Any]) -> int | None:
        """Total RNAP pool (free + bound) per ``Transcription.m:627-633``."""
        has_any_rnap_input = False

        free_total = 0.0
        enzymes = states.get("enzymes")
        complex_counts = states.get("complex", {}).get("counts", {})
        if isinstance(enzymes, dict) and (
            self._fx.rnap_wid in enzymes or self._fx.rnap_holo_wid in enzymes
        ):
            has_any_rnap_input = True
            core_raw = float(enzymes.get(self._fx.rnap_wid, 0.0))
            holo_raw = float(enzymes.get(self._fx.rnap_holo_wid, 0.0))
            free_total = (
                (max(0.0, core_raw) if np.isfinite(core_raw) else 0.0)
                + (max(0.0, holo_raw) if np.isfinite(holo_raw) else 0.0)
            )
        elif isinstance(complex_counts, dict) and (
            self._fx.rnap_wid in complex_counts or self._fx.rnap_holo_wid in complex_counts
        ):
            has_any_rnap_input = True
            core_raw = float(complex_counts.get(self._fx.rnap_wid, 0.0))
            holo_raw = float(complex_counts.get(self._fx.rnap_holo_wid, 0.0))
            free_total = (
                (max(0.0, core_raw) if np.isfinite(core_raw) else 0.0)
                + (max(0.0, holo_raw) if np.isfinite(holo_raw) else 0.0)
            )

        bound_total = 0.0
        bound_enzymes = states.get("boundEnzymes")
        if isinstance(bound_enzymes, dict) and (
            self._fx.rnap_wid in bound_enzymes or self._fx.rnap_holo_wid in bound_enzymes
        ):
            has_any_rnap_input = True
            bnd_core_raw = float(bound_enzymes.get(self._fx.rnap_wid, 0.0))
            bnd_holo_raw = float(bound_enzymes.get(self._fx.rnap_holo_wid, 0.0))
            bound_total = (
                (max(0.0, bnd_core_raw) if np.isfinite(bnd_core_raw) else 0.0)
                + (max(0.0, bnd_holo_raw) if np.isfinite(bnd_holo_raw) else 0.0)
            )

        if not has_any_rnap_input:
            return None
        total = free_total + bound_total
        if not np.isfinite(total):
            return 0
        return int(np.rint(total))

    def _read_fold_change_matrix(self, states: dict[str, Any]) -> np.ndarray:
        n_tu = len(self.tu_wids)
        fold_change = np.ones((n_tu, 2), dtype=np.float64)
        raw_fc = states.get("tx_rate_fold_change")
        if not isinstance(raw_fc, dict) or not raw_fc:
            return fold_change

        for tu_wid, raw_val in raw_fc.items():
            idx = self._tu_idx_by_wid.get(str(tu_wid))
            if idx is None:
                continue
            if isinstance(raw_val, (tuple, list, np.ndarray)):
                arr = np.asarray(raw_val, dtype=np.float64).reshape(-1)
                if arr.size == 2:
                    c0 = float(arr[0]) if np.isfinite(arr[0]) else 0.0
                    c1 = float(arr[1]) if np.isfinite(arr[1]) else 0.0
                    fold_change[idx, 0] = max(0.0, c0)
                    fold_change[idx, 1] = max(0.0, c1)
                elif arr.size == 1:
                    val = float(arr[0]) if np.isfinite(arr[0]) else 0.0
                    fold_change[idx, 0] = max(0.0, val)
                    fold_change[idx, 1] = max(0.0, val)
                else:
                    raise ValueError(
                        f"tx_rate_fold_change[{tu_wid!r}] expected scalar or 2-copy pair, "
                        f"got length {arr.size}"
                    )
            else:
                val = float(raw_val)
                val = max(0.0, val) if np.isfinite(val) else 0.0
                fold_change[idx, 0] = val
                fold_change[idx, 1] = val
        return fold_change

    def _read_substrate_budgets(self, states: dict[str, Any]) -> tuple[np.ndarray, int]:
        if bool(self.parameters["use_allocator_budget"]):
            source = states.get("substrates_allocated", {}).get(self.name, {})
        else:
            source = states.get("substrates", {})
        if not isinstance(source, dict):
            source = {}

        ntp_budget = np.zeros(4, dtype=np.int64)
        for idx, ntp_wid in enumerate(self._ntp_wids):
            raw = float(source.get(ntp_wid, 0.0))
            if np.isfinite(raw) and raw > 0.0:
                ntp_budget[idx] = int(np.floor(raw))

        raw_water = float(source.get(self._water_wid, 0.0))
        water_budget = int(np.floor(raw_water)) if (np.isfinite(raw_water) and raw_water > 0.0) else 0
        return ntp_budget, water_budget

    def _ensure_rnap_capacity(self, target_active: int | None) -> None:
        if target_active is None:
            return
        cur_total = int(self._rnap_states.size)
        if target_active > cur_total:
            extra = target_active - cur_total
            self._rnap_states = np.concatenate(
                [self._rnap_states, np.full(extra, self._fx.val_free, dtype=np.int64)]
            )
            self._bound_tu = np.concatenate(
                [self._bound_tu, np.full(extra, -1, dtype=np.int64)]
            )
            self._bound_chr = np.concatenate(
                [self._bound_chr, np.zeros(extra, dtype=np.int64)]
            )

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        dt = float(timestep)
        if not np.isfinite(dt) or dt <= 0.0:
            return {}

        fx = self._fx
        rnap_cap = self._read_rnap_active_cap(states)
        if rnap_cap is not None and rnap_cap <= 0:
            return {}
        self._ensure_rnap_capacity(rnap_cap)

        n_free_sigma = self._read_factor_count(fx.sigma_wid, states)
        n_free_elong = self._read_factor_count(fx.elongation_factor_wid, states)
        n_free_term = self._read_factor_count(fx.termination_factor_wid, states)
        fold_change = self._read_fold_change_matrix(states)
        has_copy2 = _chromosome_has_second_copy(states.get("chromosome"))
        ntp_budget, water_budget = self._read_substrate_budgets(states)

        # Indices of RNAPs in each state BEFORE this tick's state transitions (Transcription.m:665-672).
        bnd_pol_before = int(
            np.sum((self._rnap_states > fx.val_active) | (self._rnap_states == fx.val_nsb))
        )
        bnd_holo_before = int(
            np.sum((self._rnap_states == fx.val_sb) | (self._rnap_states == fx.val_active))
        )
        act_pols = np.flatnonzero(self._rnap_states >= fx.val_active)
        if rnap_cap is not None and act_pols.size > rnap_cap:
            act_pols = act_pols[:rnap_cap]

        sb_pols = np.flatnonzero(self._rnap_states == fx.val_sb)
        free_nsb_pols = np.flatnonzero(
            (self._rnap_states == fx.val_nsb) | (self._rnap_states == fx.val_free)
        )
        if sb_pols.size > 1:
            sb_pols = sb_pols[self._rng.permutation(sb_pols.size)]
        if free_nsb_pols.size > 1:
            free_nsb_pols = free_nsb_pols[self._rng.permutation(free_nsb_pols.size)]

        p_st = self._state_transition_probs

        # 1. Specifically bound polymerases initiating (Transcription.m:686-706).
        n_init_max = self._stochastic_round_nonnegative(
            float(sb_pols.size) * float(p_st[fx.idx_active, fx.idx_sb])
        )
        n_init_max = min(n_init_max, int(sb_pols.size))
        if n_init_max > 0:
            init_idxs = sb_pols[:n_init_max]
            self._rnap_states[init_idxs] = fx.val_active

        # 2. Specifically bound polymerases unbinding to free (Transcription.m:708-727).
        n_stay_sb = self._stochastic_round_nonnegative(
            float(sb_pols.size) * float(p_st[fx.idx_sb, fx.idx_sb])
        )
        n_unsb = max(0, int(sb_pols.size) - n_init_max - n_stay_sb)
        if n_unsb > 0:
            unsb_idxs = sb_pols[sb_pols.size - n_unsb :]
            self._rnap_states[unsb_idxs] = fx.val_free
            self._bound_tu[unsb_idxs] = -1
            self._bound_chr[unsb_idxs] = 0
            n_free_sigma += n_unsb

        # 3. Free / NSB polymerases becoming specifically bound (Transcription.m:729-779).
        # states["enzymes"][sigma] already stores free sigma (Transcription.m:625,731).
        n_available_sigma = max(0, n_free_sigma)
        n_try_sb = self._stochastic_round_nonnegative(
            min(
                float(free_nsb_pols.size) * float(p_st[fx.idx_sb, fx.idx_free]),
                float(n_available_sigma),
            )
        )
        n_try_sb = min(n_try_sb, int(free_nsb_pols.size))
        if n_try_sb > 0:
            p_binds = self._tu_binding_probs[:, None] * fold_change
            if not has_copy2:
                p_binds[:, 1] = 0.0
            p_binds = np.where(np.isfinite(p_binds) & (p_binds > 0.0), p_binds, 0.0)
            # Column-major flatten matches MATLAB pBnds(:): copy 1 [0..nTU-1], copy 2 [nTU..2*nTU-1].
            flat_probs = p_binds.ravel(order="F")
            total_prob = float(np.sum(flat_probs))
            if total_prob > 0.0:
                weights = flat_probs / total_prob
                drawn = self._rng.choice(flat_probs.size, size=n_try_sb, replace=True, p=weights)
                n_tu = len(self.tu_wids)
                bind_idxs = free_nsb_pols[:n_try_sb]
                self._rnap_states[bind_idxs] = fx.val_sb
                self._bound_tu[bind_idxs] = (drawn % n_tu).astype(np.int64)
                self._bound_chr[bind_idxs] = np.where(drawn < n_tu, 1, 2).astype(np.int64)

        # 4. Remaining free/NSB partition (Transcription.m:781-806).
        rem_free_nsb = np.flatnonzero(
            (self._rnap_states == fx.val_nsb) | (self._rnap_states == fx.val_free)
        )
        if rem_free_nsb.size > 0:
            p_nsb = float(p_st[fx.idx_nsb, fx.idx_free])
            p_free = float(p_st[fx.idx_free, fx.idx_free])
            denom = p_nsb + p_free
            frac_nsb = (p_nsb / denom) if denom > 0.0 else 0.0
            n_nsb = min(
                int(rem_free_nsb.size),
                self._stochastic_round_nonnegative(float(rem_free_nsb.size) * frac_nsb),
            )
            self._rnap_states[rem_free_nsb] = fx.val_free
            if n_nsb > 0:
                self._rnap_states[rem_free_nsb[:n_nsb]] = fx.val_nsb
            self._bound_tu[rem_free_nsb] = -1
            self._bound_chr[rem_free_nsb] = 0

        # 5. Sequence-driven active elongation (Transcription.m:819-920).
        used_ntps = np.zeros(4, dtype=np.int64)
        elong_rate_tick = int(np.rint(self.elongation_rate * dt))
        if act_pols.size > 0 and n_free_elong > 0 and elong_rate_tick > 0:
            tu_idxs = self._bound_tu[act_pols]
            pos1 = self._rnap_states[act_pols]
            rem_lens = np.maximum(0, self._tu_lengths[tu_idxs] - pos1 + 1)
            elng_max = np.minimum(elong_rate_tick, rem_lens)
            max_cols = int(np.max(elng_max)) if elng_max.size > 0 else 0
            if max_cols > 0 and int(np.sum(ntp_budget)) > 0:
                act_seqs = np.full((act_pols.size, max_cols), -1, dtype=np.int8)
                for row_i in range(act_pols.size):
                    span = int(elng_max[row_i])
                    if span <= 0:
                        continue
                    start0 = int(pos1[row_i]) - 1
                    seq_arr = self._tu_sequences[int(tu_idxs[row_i])]
                    act_seqs[row_i, :span] = seq_arr[start0 : start0 + span]
                elng_prog, _, used_ntps = _polymerize(act_seqs, ntp_budget, self._rng)
                self._rnap_states[act_pols] = self._rnap_states[act_pols] + elng_prog

        # 6. Water-clipped termination and nascent TU release (Transcription.m:922-960).
        terminated_counts: dict[str, int] = {}
        n_trm_pols = 0
        if act_pols.size > 0 and n_free_elong > 0 and n_free_term > 0:
            trm_mask = self._rnap_states[act_pols] > self._tu_lengths[self._bound_tu[act_pols]]
            trm_pols = act_pols[trm_mask]
            n_trm = int(trm_pols.size)
            if n_trm > water_budget:
                if water_budget <= 0:
                    trm_pols = np.empty(0, dtype=np.int64)
                    n_trm = 0
                else:
                    order = self._rng.permutation(n_trm)
                    trm_pols = trm_pols[order[:water_budget]]
                    n_trm = int(water_budget)
            if n_trm > 0:
                n_trm_pols = n_trm
                for slot_i in trm_pols:
                    tu_wid = self.tu_wids[int(self._bound_tu[slot_i])]
                    terminated_counts[tu_wid] = terminated_counts.get(tu_wid, 0) + 1
                self._rnap_states[trm_pols] = fx.val_free
                self._bound_tu[trm_pols] = -1
                self._bound_chr[trm_pols] = 0

        # 7. Assemble exact integer RNA, substrate, and boundEnzymes deltas (Transcription.m:950-972).
        update: dict[str, Any] = {}
        if terminated_counts:
            update["rna"] = {
                "counts": {tu_wid: float(cnt) for tu_wid, cnt in terminated_counts.items()}
            }

        if bool(self.parameters["write_substrate_deltas"]):
            sub_deltas: dict[str, float] = {}
            total_ntp_used = int(np.sum(used_ntps))
            for idx, ntp_wid in enumerate(self._ntp_wids):
                amt = int(used_ntps[idx])
                if amt > 0:
                    sub_deltas[ntp_wid] = float(-amt)
            if total_ntp_used > 0:
                sub_deltas[self._ppi_wid] = float(total_ntp_used)
            if n_trm_pols > 0:
                sub_deltas[self._water_wid] = float(-n_trm_pols)
                sub_deltas[self._hydrogen_wid] = float(n_trm_pols)
            if sub_deltas:
                update["substrates"] = sub_deltas

        if isinstance(states.get("boundEnzymes"), dict):
            bnd_pol_after = int(
                np.sum((self._rnap_states > fx.val_active) | (self._rnap_states == fx.val_nsb))
            )
            bnd_holo_after = int(
                np.sum((self._rnap_states == fx.val_sb) | (self._rnap_states == fx.val_active))
            )
            d_bnd_pol = bnd_pol_after - bnd_pol_before
            d_bnd_holo = bnd_holo_after - bnd_holo_before
            bnd_deltas: dict[str, float] = {}
            if d_bnd_pol != 0:
                bnd_deltas[fx.rnap_wid] = float(d_bnd_pol)
            if d_bnd_holo != 0:
                bnd_deltas[fx.rnap_holo_wid] = float(d_bnd_holo)
            if bnd_deltas:
                update["boundEnzymes"] = bnd_deltas

        return update
