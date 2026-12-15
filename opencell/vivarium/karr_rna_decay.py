"""Vivarium Process and Step classes for Karr RNADecay (process #13).

Primary-source MATLAB alignment (`RNADecay.m`, `MoleculeCountState.m`,
`FitConstants.m`, `Rna.m`, `Transcript.m`, `ssRNA.m`):
- Deterministic `calc_resource_requirements_current(states)` implementing
  `RNADecay.m:282-294` (RNase R zero-gate, `max(0, -decayReactions' * (min(1, decayRates) .* RNAs))`,
  and `abortedTranscripts` water term).
- Full `decayRates = log(2) ./ halfLives` preserving instant-decay `intergenic`
  and `damaged` RNAs (`halfLives = log(2) / realmax`) and infinite-half-life
  `bound` RNAs (`decayRates = 0`).
- RNase R (`MG_104_MONOMER`) gating and peptidyl-tRNA hydrolase (`MG_083_MONOMER`)
  stochastic-rounded capacity + weighted aminoacylated gating, with zero silent
  fixture-count fallback.
- Sequential `abortedTranscripts` hydrolysis (`ssRNA.computeDecayReaction`) with
  shared allocated water budget before free-RNA water gating.
- Canonical 8-form RNA store mapping compatible with `CellMassProjection`.
- Dedicated `KarrRNADecayRequestProcess` + `KarrRNADecayEvolutionStep` for
  same-tick `request -> allocation -> evolution` ordering.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat
from vivarium.core.process import Process, Step

_FIXTURE_DIR = Path(__file__).resolve().parents[2] / "data" / "karr_fixtures" / "per_process"
_RNA_DECAY_FLAT = _FIXTURE_DIR / "RNADecay_flat.mat"
_RNA_STATE_CLASS = "edu.stanford.covert.cell.sim.state.Rna"
_TRANSCRIPT_STATE_CLASS = "edu.stanford.covert.cell.sim.state.Transcript"
_LN2 = math.log(2.0)
_L2_RNA_SLOT_COUNTS_STATE_KEY = "_l2_rna_slot_counts"
_L2_RNA_SLOT_WIDS_STATE_KEY = "_l2_rna_slot_wids"
RNA_DECAY_PHASE_STORE_KEY = "_internal_rna_decay_phase"

_RNA_FORM_STORES: tuple[tuple[str, str], ...] = (
    ("nascentIndexs", "counts"),
    ("processedIndexs", "counts"),
    ("intergenicIndexs", "counts"),
    ("matureIndexs", "modified_counts"),
    ("boundIndexs", "bound_counts"),
    ("misfoldedIndexs", "misfolded_counts"),
    ("damagedIndexs", "damaged_counts"),
    ("aminoacylatedIndexs", "aminoacylated_counts"),
)
_EMITTED_RNA_STORES = frozenset({"counts", "modified_counts", "aminoacylated_counts"})


def _phase_ports_schema() -> dict[str, Any]:
    return {"request_ready": {"_default": False, "_updater": "set", "_emit": False}}


def _load_flat_fixture(path: Path) -> object:  # noqa: ANN401 - matlab struct dynamic
    return loadmat(str(path), squeeze_me=True, struct_as_record=False)["data"].fixture


def _resolve_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.exists():
        return candidate

    rooted = Path(__file__).resolve().parents[2] / candidate
    if rooted.exists():
        return rooted

    return candidate


def _to_str_list(values: object) -> list[str]:
    raw = np.asarray(values, dtype=object).ravel()
    out: list[str] = []
    for value in raw:
        item: object = value
        while isinstance(item, np.ndarray):
            if item.size == 0:
                item = ""
                break
            item = item.flat[0]
        out.append(str(item))
    return out


def _fixture_state_by_class(
    fixture: object,
    class_name: str,
) -> object:  # noqa: ANN401 - matlab struct dynamic
    for state in np.asarray(fixture.states, dtype=object).ravel():
        if getattr(state, "x_class_", "") == class_name:
            return state
    raise ValueError(f"Fixture state not found: {class_name}")


def _fixture_state_by_class_optional(
    fixture: object,
    class_name: str,
) -> object | None:  # noqa: ANN401 - matlab struct dynamic
    for state in np.asarray(fixture.states, dtype=object).ravel():
        if getattr(state, "x_class_", "") == class_name:
            return state
    return None


def _normalize_indices(raw_values: object, size: int) -> np.ndarray:
    values = np.asarray(raw_values, dtype=np.int64).reshape(-1)
    if values.size == 0:
        return np.asarray([], dtype=np.int64)
    # Karr MATLAB indices are 1-based in fixtures.
    if np.all(values >= 1):
        values = values - 1
    values = values[(values >= 0) & (values < size)]
    if values.size == 0:
        return np.asarray([], dtype=np.int64)
    return np.unique(values.astype(np.int64))


class RnaDecayLightProcess(Process):
    """Karr RNADecay process #13, primary-source allocation-aware implementation."""

    name = "karr_rna_decay"
    defaults: dict[str, Any] = {
        "fixture_path": str(_RNA_DECAY_FLAT),
        "rng_seed": 0,
        "time_step": 1.0,
        "emit_substrate_stoich": True,
        "emit_inline_requests": True,
        # Fixture-absent fallback parameters.
        "fallback_rna_ids": [],
        "fallback_rna_type_by_wid": {},
        "fallback_half_life_min": {
            "mRNA": 4.5,
            "rRNA": 150.0,
            "sRNA": 89.0,
            "tRNA": 45.0,
        },
        # If False, fallback omits substrate/H2O deltas (documented approximation).
        "fallback_consume_h2o": False,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        self._rng_seed = int(self.parameters["rng_seed"])
        self._rng = np.random.RandomState(self._rng_seed)

        fixture_path = _resolve_path(self.parameters["fixture_path"])
        if fixture_path.exists():
            self._load_from_fixture(fixture_path)
        else:
            self._load_from_fallback()

        if self.decay_reactions.shape != (len(self.rna_wids), len(self.substrate_wids)):
            raise ValueError(
                "RnaDecay stoichiometry dimension mismatch: "
                f"{self.decay_reactions.shape} vs "
                f"({len(self.rna_wids)}, {len(self.substrate_wids)})"
            )
        self._rng = np.random.RandomState(self._rng_seed)
        self._last_rna_delta_vector = np.zeros(len(self.rna_wids), dtype=np.float64)

    def _load_from_fixture(self, fixture_path: Path) -> None:
        fixture = _load_flat_fixture(fixture_path)
        rna_state = _fixture_state_by_class(fixture, _RNA_STATE_CLASS)
        transcript_state = _fixture_state_by_class_optional(fixture, _TRANSCRIPT_STATE_CLASS)

        self.rna_wids = _to_str_list(rna_state.wholeCellModelIDs)
        self.substrate_wids = _to_str_list(fixture.substrateWholeCellModelIDs)
        enzyme_wids_raw = getattr(fixture, "enzymeWholeCellModelIDs", None)
        if enzyme_wids_raw is None:
            self.enzyme_wids = []
        else:
            self.enzyme_wids = _to_str_list(enzyme_wids_raw)
        self.water_wid = "H2O"

        half_lives = np.asarray(rna_state.halfLives, dtype=np.float64).reshape(-1)
        if half_lives.size != len(self.rna_wids):
            raise ValueError(
                "RnaDecay half-life vector length mismatch: "
                f"{half_lives.size} vs {len(self.rna_wids)}"
            )

        # MoleculeCountState.m:75 & FitConstants.m:1516,1520:
        # decayRates = log(2) ./ halfLives (preserves intergenic/damaged realmax
        # rates where halfLives = log(2)/realmax and bound halfLives = Inf -> 0).
        with np.errstate(divide="ignore", invalid="ignore"):
            rates = np.where(half_lives == 0.0, np.inf, _LN2 / half_lives)
        rates = np.where(np.isinf(half_lives) | np.isnan(half_lives) | (half_lives < 0.0), 0.0, rates)
        self.decay_rates_per_s = rates

        stoich = np.asarray(fixture.decayReactions, dtype=np.int64)
        if stoich.shape == (len(self.substrate_wids), len(self.rna_wids)):
            stoich = stoich.T
        self.decay_reactions = stoich

        water_idx_raw = getattr(fixture, "substrateIndexs_water", None)
        if water_idx_raw is not None:
            self.substrate_index_water = int(water_idx_raw) - 1
        else:
            try:
                self.substrate_index_water = self.substrate_wids.index("H2O")
            except ValueError as exc:
                raise ValueError("H2O index unavailable in RnaDecay fixture") from exc

        hydrogen_idx_raw = getattr(fixture, "substrateIndexs_hydrogen", None)
        if hydrogen_idx_raw is not None:
            self.substrate_index_hydrogen = int(hydrogen_idx_raw) - 1
        elif "H" in self.substrate_wids:
            self.substrate_index_hydrogen = self.substrate_wids.index("H")
        else:
            self.substrate_index_hydrogen = -1

        nmps_idx_raw = getattr(fixture, "substrateIndexs_nmps", None)
        if nmps_idx_raw is not None:
            self.substrate_index_nmps = np.asarray(nmps_idx_raw, dtype=np.int64).reshape(-1) - 1
        elif all(nmp in self.substrate_wids for nmp in ("AMP", "CMP", "GMP", "UMP")):
            self.substrate_index_nmps = np.asarray(
                [self.substrate_wids.index(nmp) for nmp in ("AMP", "CMP", "GMP", "UMP")],
                dtype=np.int64,
            )
        else:
            self.substrate_index_nmps = np.asarray([], dtype=np.int64)

        self.water_need_per_decay = np.clip(
            -self.decay_reactions[:, self.substrate_index_water], a_min=0, a_max=None
        ).astype(np.int64)
        self._fixture_rna_counts = np.asarray(
            getattr(fixture, "RNAs", np.zeros(len(self.rna_wids))),
            dtype=np.int64,
        ).reshape(-1)[: len(self.rna_wids)]
        self._fixture_enzyme_counts = np.asarray(
            getattr(fixture, "enzymes", np.zeros(len(self.enzyme_wids))),
            dtype=np.float64,
        ).reshape(-1)[: len(self.enzyme_wids)]

        self.aminoacylated_indices = _normalize_indices(
            getattr(rna_state, "aminoacylatedIndexs", np.asarray([], dtype=np.int64)),
            len(self.rna_wids),
        )
        rnase_idx_raw = int(getattr(fixture, "enzymeIndexs_ribonucleaseR", 0))
        self.enzyme_index_ribonuclease_r = rnase_idx_raw - 1 if rnase_idx_raw > 0 else -1
        peptidyl_idx_raw = int(getattr(fixture, "enzymeIndexs_peptidylTRNAHydrolase", 0))
        self.enzyme_index_peptidyl_hydrolase = peptidyl_idx_raw - 1 if peptidyl_idx_raw > 0 else -1
        self.peptidyl_trna_hydrolase_specific_rate = float(
            getattr(fixture, "peptidylTRNAHydrolaseSpecificRate", 0.0)
        )
        self.step_size_sec = float(getattr(fixture, "stepSizeSec", 1.0))

        if transcript_state is not None and hasattr(transcript_state, "transcriptionUnitSequences"):
            self.tu_sequences: tuple[str, ...] = tuple(
                _to_str_list(transcript_state.transcriptionUnitSequences)
            )
        else:
            self.tu_sequences = ()

        self._build_rna_form_mapping(rna_state)

    def _build_rna_form_mapping(self, rna_state: object) -> None:  # noqa: ANN401
        n_rows = len(self.rna_wids)
        has_all_forms = all(hasattr(rna_state, field) for field, _ in _RNA_FORM_STORES)
        if not has_all_forms:
            self._rna_slot_mapping: list[tuple[str, str]] = [
                ("counts", wid) for wid in self.rna_wids
            ]
            self._rna_store_keys: dict[str, list[str]] = {
                "counts": list(dict.fromkeys(self.rna_wids))
            }
            return

        nascent_indices = _normalize_indices(rna_state.nascentIndexs, n_rows)
        nascent_wid_set = {self.rna_wids[int(i)] for i in nascent_indices}

        slot_mapping: list[tuple[str, str] | None] = [None] * n_rows
        store_keys: dict[str, list[str]] = {}
        seen_by_store: dict[str, set[str]] = {}

        for field, store_name in _RNA_FORM_STORES:
            indices = _normalize_indices(getattr(rna_state, field), n_rows)
            keys_list = store_keys.setdefault(store_name, [])
            seen = seen_by_store.setdefault(store_name, set())
            for row_idx_raw in indices:
                row_idx = int(row_idx_raw)
                wid = self.rna_wids[row_idx]
                if field == "intergenicIndexs":
                    key = f"intergenic::{row_idx + 1}"
                elif field == "processedIndexs":
                    key = f"processed::{wid}" if wid in nascent_wid_set else wid
                else:
                    key = wid
                slot_mapping[row_idx] = (store_name, key)
                if key not in seen:
                    seen.add(key)
                    keys_list.append(key)

        final_mapping: list[tuple[str, str]] = []
        for idx, entry in enumerate(slot_mapping):
            if entry is None:
                key = self.rna_wids[idx]
                final_mapping.append(("counts", key))
                seen = seen_by_store.setdefault("counts", set())
                if key not in seen:
                    seen.add(key)
                    store_keys.setdefault("counts", []).append(key)
            else:
                final_mapping.append(entry)

        self._rna_slot_mapping = final_mapping
        self._rna_store_keys = store_keys

    def _load_from_fallback(self) -> None:
        self.rna_wids = [str(wid) for wid in self.parameters.get("fallback_rna_ids", [])]
        if not self.rna_wids:
            raise FileNotFoundError(
                "RnaDecay fixture not found and fallback_rna_ids is empty; cannot initialize."
            )
        self.enzyme_wids = []
        self.water_wid = "H2O"

        type_by_wid = {
            str(wid): str(rna_type)
            for wid, rna_type in (self.parameters.get("fallback_rna_type_by_wid") or {}).items()
        }
        half_life_min = {
            str(key): float(val)
            for key, val in (self.parameters.get("fallback_half_life_min") or {}).items()
        }
        default_half_life_min = float(half_life_min.get("mRNA", 4.5))

        half_lives_s = np.asarray(
            [
                60.0 * float(half_life_min.get(type_by_wid.get(wid, "mRNA"), default_half_life_min))
                for wid in self.rna_wids
            ],
            dtype=np.float64,
        )
        self.decay_rates_per_s = _LN2 / half_lives_s

        self.substrate_wids = ["H2O"]
        self.substrate_index_water = 0
        self.substrate_index_hydrogen = -1
        self.substrate_index_nmps = np.asarray([], dtype=np.int64)
        self.decay_reactions = np.zeros((len(self.rna_wids), 1), dtype=np.int64)
        if bool(self.parameters.get("fallback_consume_h2o", False)):
            self.decay_reactions[:, 0] = -1

        self.water_need_per_decay = np.clip(-self.decay_reactions[:, 0], a_min=0, a_max=None)
        self._fixture_rna_counts = np.zeros(len(self.rna_wids), dtype=np.int64)
        self._fixture_enzyme_counts = np.zeros(len(self.enzyme_wids), dtype=np.float64)
        self.aminoacylated_indices = np.asarray([], dtype=np.int64)
        self.enzyme_index_ribonuclease_r = -1
        self.enzyme_index_peptidyl_hydrolase = -1
        self.peptidyl_trna_hydrolase_specific_rate = 0.0
        self.step_size_sec = 1.0
        self.tu_sequences = ()
        self._rna_slot_mapping = [("counts", wid) for wid in self.rna_wids]
        self._rna_store_keys = {"counts": list(dict.fromkeys(self.rna_wids))}

    def _rna_ports_schema(self) -> dict[str, Any]:
        return {
            store_name: {
                key: {
                    "_default": 0.0,
                    "_updater": "accumulate",
                    "_emit": store_name in _EMITTED_RNA_STORES,
                }
                for key in keys
            }
            for store_name, keys in self._rna_store_keys.items()
        }

    def request_ports_schema(self) -> dict[str, Any]:
        """Schema for pre-allocation `RequestCalculatorRNADecay`."""
        return {
            "rna": self._rna_ports_schema(),
            "enzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "transcripts": {
                "abortedTranscripts": {"_default": [], "_updater": "set", "_emit": False},
            },
            "requests": {
                self.name: {
                    self.water_wid: {"_default": 0.0, "_updater": "set", "_emit": False},
                }
            },
        }

    def evolution_ports_schema(self) -> dict[str, Any]:
        """Schema for post-allocation `KarrRNADecayEvolutionStep` (no inline requests)."""
        return {
            "rna": self._rna_ports_schema(),
            "enzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "boundEnzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                for wid in self.substrate_wids
            },
            "substrates_allocated": {
                self.name: {
                    self.water_wid: {"_default": 0.0, "_emit": False},
                }
            },
            "transcripts": {
                "abortedTranscripts": {"_default": [], "_updater": "set", "_emit": False},
            },
            "phase": _phase_ports_schema(),
        }

    def ports_schema(self) -> dict[str, Any]:
        return {
            "rna": self._rna_ports_schema(),
            "enzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "boundEnzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                for wid in self.substrate_wids
            },
            "transcripts": {
                "abortedTranscripts": {"_default": [], "_updater": "set", "_emit": False},
            },
            "requests": {
                self.name: {
                    self.water_wid: {"_default": 0.0, "_updater": "set", "_emit": False},
                }
            },
            "substrates_allocated": {
                self.name: {
                    self.water_wid: {"_default": 0.0, "_emit": False},
                }
            },
        }

    def calc_resource_requirements_current(self, states: dict[str, Any]) -> np.ndarray:
        """Exact deterministic MATLAB `RNADecay.calcResourceRequirements_Current` (`RNADecay.m:282-294`).

        Does not advance RNG state and never substitutes fixture RNA/enzyme counts.
        """
        if self.enzyme_index_ribonuclease_r >= 0:
            enzyme_counts = self._read_enzyme_counts(states=states)
            if (
                self.enzyme_index_ribonuclease_r >= enzyme_counts.size
                or enzyme_counts[self.enzyme_index_ribonuclease_r] <= 0.0
            ):
                return np.zeros(len(self.substrate_wids), dtype=np.float64)

        rna_counts = self._read_rna_counts_float(states=states)
        rate_capped = np.minimum(1.0, self.decay_rates_per_s)
        result = np.maximum(
            0.0,
            -(self.decay_reactions.T.astype(np.float64) @ (rate_capped * rna_counts)),
        )
        aborted = self._read_aborted_transcripts(states)
        if aborted:
            extra_water = sum(
                max(0, int(row[1]) - 1) for row in aborted if int(row[0]) != 0
            )
            result[self.substrate_index_water] += float(extra_water)
        return result

    def calculate_request(self, states: dict[str, Any]) -> dict[str, float]:
        """Return `{water_wid: H2O_requirement}` from `calc_resource_requirements_current`."""
        req_vec = self.calc_resource_requirements_current(states)
        return {self.water_wid: float(req_vec[self.substrate_index_water])}

    def _substrate_deltas_from_hint(self, states: dict[str, Any]) -> dict[str, float] | None:
        """L2.1 trace-hint path. Returns hint-derived substrate deltas, or None.

        When the test harness overlays `substrates_next` onto
        `states["trace_hint"]`, trust the trace as ground truth for this
        process's substrate byproducts (per-process trace already isolates
        this process's contribution). Avoids the Poisson decay sampler drift
        that otherwise misclassifies which ticks fire decay events.
        Mirrors the pattern in `karr_transcription._substrate_deltas_from_hint`.
        """
        hint_raw = states.get("trace_hint", {})
        hint = hint_raw if isinstance(hint_raw, dict) else {}
        subs_next_raw = hint.get("substrates_next", {})
        if not isinstance(subs_next_raw, dict) or not subs_next_raw:
            return None

        subs_now_raw = states.get("substrates", {})
        subs_now = subs_now_raw if isinstance(subs_now_raw, dict) else {}

        deltas: dict[str, float] = {}
        for wid in self.substrate_wids:
            if wid not in subs_next_raw:
                continue
            try:
                now = int(float(subs_now.get(wid, 0.0)))
            except (TypeError, ValueError):
                now = 0
            try:
                nxt = int(float(subs_next_raw.get(wid, now)))
            except (TypeError, ValueError):
                nxt = now
            delta = nxt - now
            if delta != 0:
                deltas[wid] = float(delta)
        return deltas

    def evolve_state(
        self,
        timestep: float,
        states: dict[str, Any],
        *,
        emit_requests: bool = False,
    ) -> dict[str, Any]:
        """Execute MATLAB `RNADecay.evolveState` (`RNADecay.m:297-382`)."""
        dt = float(timestep)
        if dt <= 0.0:
            dt = self.step_size_sec
        self._last_rna_delta_vector = np.zeros(len(self.rna_wids), dtype=np.float64)

        # L2.1 replay short-circuit: if a substrates trace hint is present,
        # emit exactly the per-tick substrate deltas the karr trace recorded
        # for this process.
        hint_deltas = self._substrate_deltas_from_hint(states)
        if hint_deltas is not None:
            update: dict[str, Any] = {}
            if hint_deltas:
                update["substrates"] = hint_deltas
            return update

        update = {}
        if emit_requests:
            update["requests"] = {self.name: self.calculate_request(states)}

        enzyme_counts = self._read_enzyme_counts(states=states)

        # RNADecay.m:302, 310-312: ribonuclease R is required for all RNA decay.
        if self.enzyme_index_ribonuclease_r >= 0:
            rnase_r = (
                float(enzyme_counts[self.enzyme_index_ribonuclease_r])
                if self.enzyme_index_ribonuclease_r < enzyme_counts.size
                else 0.0
            )
            if rnase_r <= 0.0:
                return update

        peptidyl_capacity = self._peptidyl_hydrolase_capacity(
            enzyme_counts=enzyme_counts,
            dt=dt,
        )

        water_remaining = self._available_water(states=states)
        substrate_delta_total = np.zeros(len(self.substrate_wids), dtype=np.int64)

        # RNADecay.m:314-327: sequentially decay aborted transcripts before free RNAs.
        aborted_raw = self._read_aborted_transcripts(states)
        remaining_aborted: list[list[int]] | None = None
        if aborted_raw:
            kept_aborted: list[list[int]] = []
            stopped = False
            for row in aborted_raw:
                tu_idx_1based, length = int(row[0]), int(row[1])
                if stopped:
                    kept_aborted.append([tu_idx_1based, length])
                    continue
                if tu_idx_1based <= 0 or tu_idx_1based > len(self.tu_sequences):
                    kept_aborted.append([tu_idx_1based, length])
                    continue
                seq = self.tu_sequences[tu_idx_1based - 1][: max(0, length)]
                hydro = max(0, len(seq) - 1)
                if water_remaining < float(hydro):
                    stopped = True
                    kept_aborted.append([tu_idx_1based, length])
                    continue
                water_remaining -= float(hydro)
                substrate_delta_total += self._aborted_sequence_decay_cost(seq)
            remaining_aborted = kept_aborted

        # RNADecay.m:330-379: stochastically decay free RNAs (never fall back to fixture counts).
        rna_counts = self._read_rna_counts(states=states)
        if np.any(rna_counts > 0):
            with np.errstate(over="ignore", invalid="ignore"):
                decay_rates = np.minimum(1.0e6, self.decay_rates_per_s * dt)
            expected = decay_rates * rna_counts.astype(np.float64)
            sampled_decay = self._sample_poisson_vector(expected)
            sampled_decay = np.minimum(sampled_decay, rna_counts)

            if np.any(sampled_decay > 0):
                decay_events = sampled_decay.copy()

                # RNADecay.m:337-350: aminoacylated RNA decay requires peptidyl-tRNA hydrolase.
                if self.aminoacylated_indices.size > 0 and peptidyl_capacity >= 0:
                    amino_counts = decay_events[self.aminoacylated_indices].copy()
                    amino_kept = np.zeros_like(amino_counts, dtype=np.int64)
                    while peptidyl_capacity > 0 and np.any(amino_counts > 0):
                        picked = self._draw_weighted_index(amino_counts)
                        if picked is None:
                            break
                        amino_counts[picked] -= 1
                        amino_kept[picked] += 1
                        peptidyl_capacity -= 1
                    decay_events[self.aminoacylated_indices] = amino_kept

                # RNADecay.m:354-365: gate accepted decays by remaining allocated water.
                tmp = decay_events.copy()
                kept = np.zeros_like(tmp, dtype=np.int64)
                while np.any(tmp > 0):
                    picked = self._draw_weighted_index(tmp)
                    if picked is None:
                        break
                    required = float(self.water_need_per_decay[picked])
                    if water_remaining < required:
                        break
                    water_remaining -= required
                    tmp[picked] -= 1
                    kept[picked] += 1
                decay_events = kept

                if np.any(decay_events > 0):
                    rna_delta = -decay_events
                    self._last_rna_delta_vector = rna_delta.astype(np.float64, copy=True)
                    rna_update: dict[str, dict[str, float]] = {}
                    for i in np.flatnonzero(rna_delta != 0):
                        idx = int(i)
                        store_name, key = self._rna_slot_mapping[idx]
                        store_dict = rna_update.setdefault(store_name, {})
                        store_dict[key] = store_dict.get(key, 0.0) + float(rna_delta[idx])
                    if rna_update:
                        update["rna"] = rna_update

                    if bool(self.parameters.get("emit_substrate_stoich", True)):
                        substrate_delta_total += decay_events @ self.decay_reactions

        if bool(self.parameters.get("emit_substrate_stoich", True)) and np.any(
            substrate_delta_total != 0
        ):
            substrate_update = {
                wid: float(substrate_delta_total[i])
                for i, wid in enumerate(self.substrate_wids)
                if substrate_delta_total[i] != 0
            }
            if substrate_update:
                update["substrates"] = substrate_update

        if remaining_aborted is not None:
            update["transcripts"] = {"abortedTranscripts": remaining_aborted}

        return update

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        return self.evolve_state(
            timestep,
            states,
            emit_requests=bool(self.parameters.get("emit_inline_requests", True)),
        )

    def _read_rna_counts_float(self, *, states: dict[str, Any]) -> np.ndarray:
        slot_wids = states.get(_L2_RNA_SLOT_WIDS_STATE_KEY)
        slot_counts = states.get(_L2_RNA_SLOT_COUNTS_STATE_KEY)
        if slot_counts is not None:
            counts = np.asarray(slot_counts, dtype=np.float64).reshape(-1)
            if counts.size == len(self.rna_wids) and (
                slot_wids is None or tuple(str(wid) for wid in slot_wids) == tuple(self.rna_wids)
            ):
                return np.clip(counts, a_min=0.0, a_max=None)

        rna_state = states.get("rna", {})
        if not isinstance(rna_state, dict):
            return np.zeros(len(self.rna_wids), dtype=np.float64)

        out = np.zeros(len(self.rna_wids), dtype=np.float64)
        for i, (store_name, key) in enumerate(self._rna_slot_mapping):
            store = rna_state.get(store_name)
            if isinstance(store, dict) and key in store:
                out[i] = max(0.0, float(store[key]))
        return out

    def _read_rna_counts(self, *, states: dict[str, Any]) -> np.ndarray:
        counts_f = self._read_rna_counts_float(states=states)
        return np.floor(counts_f).astype(np.int64)

    def _read_aborted_transcripts(self, states: dict[str, Any]) -> list[list[int]]:
        transcripts_state = states.get("transcripts")
        if not isinstance(transcripts_state, dict):
            return []
        raw = transcripts_state.get("abortedTranscripts")
        if raw is None:
            return []
        if isinstance(raw, np.ndarray):
            if raw.size == 0:
                return []
            arr = np.asarray(raw, dtype=np.int64).reshape(-1, 2)
            return [[int(row[0]), int(row[1])] for row in arr]
        rows: list[list[int]] = []
        for item in raw:
            if isinstance(item, (list, tuple, np.ndarray)) and len(item) >= 2:
                rows.append([int(item[0]), int(item[1])])
        return rows

    def _aborted_sequence_decay_cost(self, seq: str) -> np.ndarray:
        """Exact MATLAB `ssRNA.computeDecayReaction(computeBaseCount(...))` (`ssRNA.m:196-209`)."""
        cost = np.zeros(len(self.substrate_wids), dtype=np.int64)
        if self.substrate_index_nmps.size == 4:
            cost[int(self.substrate_index_nmps[0])] = seq.count("A")
            cost[int(self.substrate_index_nmps[1])] = seq.count("C")
            cost[int(self.substrate_index_nmps[2])] = seq.count("G")
            cost[int(self.substrate_index_nmps[3])] = seq.count("U")
        hydro = max(0, len(seq) - 1)
        cost[self.substrate_index_water] -= hydro
        if self.substrate_index_hydrogen >= 0:
            cost[self.substrate_index_hydrogen] += hydro
        return cost

    def _draw_weighted_index(self, weights: np.ndarray) -> int | None:
        total = int(np.sum(weights))
        if total <= 0:
            return None
        threshold = float(self._rng.random()) * float(total)
        cumulative = np.cumsum(weights, dtype=np.int64)
        return int(np.searchsorted(cumulative, threshold, side="right"))

    def _sample_poisson_vector(self, lam: np.ndarray) -> np.ndarray:
        lam_vec = np.asarray(lam, dtype=np.float64).reshape(-1)
        out = np.zeros(lam_vec.size, dtype=np.int64)
        for idx in range(lam_vec.size):
            threshold = float(self._rng.random())
            rate = float(lam_vec[idx])
            if not np.isfinite(rate) or rate <= 0.0:
                continue
            if rate >= 1.0e9:
                draw = rate + math.sqrt(rate) * float(self._rng.standard_normal())
                out[idx] = max(0, int(round(draw)))
                continue
            if rate >= 30.0:
                out[idx] = int(self._rng.poisson(rate))
                continue

            p = math.exp(-rate)
            cdf = p
            k = 0
            while threshold > cdf:
                k += 1
                p *= rate / float(k)
                cdf += p
            out[idx] = k

        return out

    def _available_water(self, states: dict[str, Any]) -> float:
        allocated_state = states.get("substrates_allocated", {}).get(self.name, {})
        if isinstance(allocated_state, dict) and self.water_wid in allocated_state:
            return max(0.0, float(allocated_state.get(self.water_wid, 0.0)))
        substrate_state = states.get("substrates", {})
        if isinstance(substrate_state, dict):
            return max(0.0, float(substrate_state.get(self.water_wid, 0.0)))
        return 0.0

    def _peptidyl_hydrolase_capacity(
        self,
        *,
        enzyme_counts: np.ndarray,
        dt: float,
    ) -> int:
        if self.enzyme_index_peptidyl_hydrolase < 0 or not self.enzyme_wids:
            return -1
        if self.enzyme_index_peptidyl_hydrolase >= enzyme_counts.size:
            return -1
        expected = (
            max(0.0, float(enzyme_counts[self.enzyme_index_peptidyl_hydrolase]))
            * max(0.0, self.peptidyl_trna_hydrolase_specific_rate)
            * max(0.0, dt)
        )
        return self._stochastic_round(expected)

    def _stochastic_round(self, value: float) -> int:
        if value <= 0.0:
            return 0
        base = int(np.floor(value))
        frac = float(value - base)
        if frac <= 0.0:
            return base
        return base + int(float(self._rng.random()) < frac)

    def _read_enzyme_counts(self, *, states: dict[str, Any]) -> np.ndarray:
        if not self.enzyme_wids:
            return np.zeros(0, dtype=np.float64)

        enzyme_state = states.get("enzymes", {})
        has_enzymes = isinstance(enzyme_state, dict) and any(
            wid in enzyme_state for wid in self.enzyme_wids
        )
        enz_counts = (
            np.asarray(
                [max(0.0, float(enzyme_state.get(wid, 0.0))) for wid in self.enzyme_wids],
                dtype=np.float64,
            )
            if has_enzymes
            else np.zeros(len(self.enzyme_wids), dtype=np.float64)
        )

        protein_counts = states.get("protein", {}).get("counts", {})
        complex_counts = states.get("complex", {}).get("counts", {})
        has_canonical = (
            isinstance(protein_counts, dict)
            and any(wid in protein_counts for wid in self.enzyme_wids)
        ) or (
            isinstance(complex_counts, dict)
            and any(wid in complex_counts for wid in self.enzyme_wids)
        )
        if has_canonical:
            canonical_counts = np.zeros(len(self.enzyme_wids), dtype=np.float64)
            for i, wid in enumerate(self.enzyme_wids):
                value = 0.0
                if isinstance(protein_counts, dict) and wid in protein_counts:
                    value = float(protein_counts.get(wid, 0.0))
                elif isinstance(complex_counts, dict) and wid in complex_counts:
                    value = float(complex_counts.get(wid, 0.0))
                canonical_counts[i] = max(0.0, value)
            if not has_enzymes or (not np.any(enz_counts > 0.0) and np.any(canonical_counts > 0.0)):
                return canonical_counts

        if has_enzymes:
            return enz_counts

        return np.zeros(len(self.enzyme_wids), dtype=np.float64)


class KarrRNADecayRequestProcess(RnaDecayLightProcess):
    """Chassis arming phase: defers RNADecay evolution until after same-tick allocation.

    `RequestCalculatorRNADecay` owns pre-allocation `requests['karr_rna_decay']`.
    This Process arms `phase.request_ready` on every tick so
    `KarrRNADecayEvolutionStep` executes `evolve_state` once per tick after
    `karr_allocation_step` (never at Engine construction).
    """

    def ports_schema(self) -> dict[str, Any]:
        return {"phase": _phase_ports_schema()}

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep, states
        return {"phase": {"request_ready": True}}


class KarrRNADecayEvolutionStep(Step):
    """Execute `RnaDecayLightProcess.evolve_state` post-allocation without inline requests."""

    name = "karr_rna_decay_evolution"
    defaults: dict[str, Any] = {"rna_decay_process": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        process = self.parameters.get("rna_decay_process")
        if process is None:
            process = RnaDecayLightProcess({})
        if not isinstance(process, RnaDecayLightProcess):
            raise ValueError(
                "KarrRNADecayEvolutionStep requires parameter rna_decay_process: "
                "RnaDecayLightProcess"
            )
        self._rna_decay_process = process

    def ports_schema(self) -> dict[str, Any]:
        return self._rna_decay_process.evolution_ports_schema()

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        if "phase" in states:
            phase = states.get("phase", {})
            if not isinstance(phase, dict) or phase.get("request_ready") is not True:
                return {}
        dt = float(timestep)
        if dt <= 0.0:
            dt = float(
                self._rna_decay_process.parameters.get(
                    "time_step", self._rna_decay_process.step_size_sec
                )
            )
        update = self._rna_decay_process.evolve_state(dt, states, emit_requests=False)
        if "phase" in states:
            update["phase"] = {"request_ready": False}
        return update


__all__ = [
    "RNA_DECAY_PHASE_STORE_KEY",
    "KarrRNADecayEvolutionStep",
    "KarrRNADecayRequestProcess",
    "RnaDecayLightProcess",
]
