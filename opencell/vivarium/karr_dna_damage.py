"""Vivarium Process for Karr DNADamage (Karr-light v1).

Karr primary source:
- data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/DNADamage.m
- docs/karr_extracts/process/04_DNADamage.md

This v1 implements only stochastic lesion creation and advisory replication
stall signaling. Repair chemistry and lesion-class-specific chromosome arrays
(`gapSites`, `damagedBases`, `strandBreaks`, etc.) are deferred to pc-t7/v2.
"""

from __future__ import annotations

import functools
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat
from vivarium.core.process import Process

from opencell.m_gen_constants import GENOME_LENGTH_BP as _DEFAULT_SEQUENCE_LENGTH_NT
from opencell.state.chromosome_store import (
    _UNSEEDED_RAND_STREAM_STATE,
    CHROMOSOME_RAND_STREAM_KEY,
    ChromosomeStore,
    SparseTriplet,
    sparse_triplet_schema,
)
from opencell.vivarium.chromosome_views import current_damage_sites
from opencell.vivarium.karr_dna_damage_rng import KarrLedgerReplayStream, KarrMcg16807Stream

_DEFAULT_FIXTURE_PATH = "data/karr_fixtures/per_process/DNADamage_flat.mat"
# Chromosome state's own per-process-style fixture. Carries the WholeCellKB
# monomer/complex DNA-footprint arrays (`monomerDNAFootprints`,
# `complexDNAFootprints`) that Karr's Chromosome.m::sampleAccessibleSites
# subtracts from `nAccessibleSites`. Not part of DNADamage's own fixture --
# DNADamage.m never touches these arrays directly, it delegates to
# `this.chromosome.setSiteDamaged`, which lives on the Chromosome state.
_DEFAULT_CHROMOSOME_FIXTURE_PATH = "data/karr_fixtures/per_process/Chromosome_flat.mat"
# The literal positive-strand nucleotide sequence backing
# Chromosome.m::sampleAccessibleSites' string-motif branch (`this.sequence.
# subsequence(...)`). Same tracked fixture/convention already used by
# karr_replication.py.
_DEFAULT_CHROMOSOME_SEQUENCE_PATH = "data/karr_fixtures/per_process/Chromosome_positive_strand.txt"
# Karr's Chromosome duplex strands come in Watson/Crick pairs. In OC's
# 0-based strand indexing (matching karr_replication.py's own convention,
# e.g. karr_replication.py:2968-2971) odd strands (1, 3) are the reverse
# complement of the tracked positive-strand sequence: read 3'->5' along the
# forward coordinate (direction=-1) with each base complemented; even
# strands (0, 2) are read forward (direction=+1) with no complementation.
_BASE_COMPLEMENT_LUT = np.arange(256, dtype=np.uint8)
_BASE_COMPLEMENT_LUT[ord("A")] = ord("T")
_BASE_COMPLEMENT_LUT[ord("C")] = ord("G")
_BASE_COMPLEMENT_LUT[ord("G")] = ord("C")
_BASE_COMPLEMENT_LUT[ord("T")] = ord("A")
_DAMAGE_KINDS = ("uv_like", "oxidative", "alkylation", "depurination")
_DAMAGE_FIELDS = (
    "damagedBases",
    "strandBreaks",
    "gapSites",
    "abasicSites",
    "damagedSugarPhosphates",
)

# Radiation gating: maps damage kind → substrate WID that must be >0 for
# that kind to fire.  Karr DNADamage.m line 549: if radiationLclIdx ~= 0,
# selectionProbability *= substrates(radiationLclIdx).  uv_like covers the
# 10 UVB_radiation-gated reactions; oxidative covers the 13 gamma_radiation-
# gated reactions.  Spontaneous kinds (alkylation, depurination) have no
# radiation gate and fire unconditionally at their (very low) base rates.
_RADIATION_GATE: dict[str, str] = {
    "uv_like": "UVB_radiation",
    "oxidative": "gamma_radiation",
}
_SPARSE_DAMAGE_FIELDS = (*_DAMAGE_FIELDS, "intrastrandCrossLinks", "hollidayJunctions")
# Chromosome.m:455-461 initializes these four CircularSparseMat channels with
# `false(0,1)` (logical arrays); MATLAB's `this.(damageType)(posStrnds) = val`
# therefore coerces any nonzero product index to logical `true` (1).
_LOGICAL_DAMAGE_FIELDS = frozenset({"gapSites", "abasicSites", "strandBreaks", "hollidayJunctions"})
_DAMAGE_KIND_TO_CHROMOSOME_FIELD = {
    "uv_like": "intrastrandCrossLinks",
    "oxidative": "damagedBases",
    "alkylation": "damagedBases",
    "depurination": "abasicSites",
}


_MCG_MODULUS = 2_147_483_647
_MCG_MULTIPLIER = 16_807
_MCG_BLOCK_SIZE = 65_536


@functools.lru_cache(maxsize=1)
def _mcg_block_powers() -> np.ndarray:
    powers = np.empty(_MCG_BLOCK_SIZE, dtype=np.int64)
    p = 1
    for i in range(_MCG_BLOCK_SIZE):
        p = (p * _MCG_MULTIPLIER) % _MCG_MODULUS
        powers[i] = p
    powers.setflags(write=False)
    return powers


def _draw_mcg_raw_states(initial_raw: int, count: int) -> tuple[np.ndarray, int]:
    """Compute `count` consecutive mcg16807 states bit-identically to scalar loop."""
    if count <= 0:
        return np.empty(0, dtype=np.int64), int(initial_raw)
    powers = _mcg_block_powers()
    out = np.empty(count, dtype=np.int64)
    x = int(initial_raw)
    for offset in range(0, count, _MCG_BLOCK_SIZE):
        sz = min(_MCG_BLOCK_SIZE, count - offset)
        chunk = (x * powers[:sz]) % _MCG_MODULUS
        out[offset : offset + sz] = chunk
        x = int(chunk[-1])
    return out, x


def _draw_randi_zero_based(rng: Any, imax: int, count: int) -> np.ndarray:
    """Draw `count` 0-based uniform integers in `[0, imax)` using MATLAB's
    `ceil(imax * rand()) - 1` formula, bit-identical to `[rng.randi(imax) - 1]`.

    Uses vectorized blockwise mcg16807 arithmetic when `rng` is a genuine
    `KarrMcg16807Stream` (exact class, never `KarrLedgerReplayStream`) or
    `_SharedChromosomeStreamAdapter` for large batches, and falls back to
    scalar `rng.randi(imax) - 1` otherwise.
    """
    if count <= 0:
        return np.empty(0, dtype=np.int64)
    if count >= 256:
        if type(rng) is KarrMcg16807Stream:
            raw_states, next_raw = _draw_mcg_raw_states(int(rng._state), count)
            rng._state = next_raw
            return np.ceil(float(imax) * (raw_states / float(_MCG_MODULUS))).astype(np.int64) - 1
        if type(rng) is _SharedChromosomeStreamAdapter:
            backing = rng._backing
            raw_in = backing._decode_mcg_state(backing._mcg_state)
            raw_states, next_raw = _draw_mcg_raw_states(int(raw_in), count)
            backing._mcg_state = backing._encode_mcg_state(next_raw)
            return np.ceil(float(imax) * (raw_states / float(_MCG_MODULUS))).astype(np.int64) - 1
    return np.asarray([rng.randi(imax) - 1 for _ in range(count)], dtype=np.int64)


class _SharedChromosomeStreamAdapter(KarrMcg16807Stream):
    """Adapt a live `ChromosomeStateRandStream` to `KarrMcg16807Stream`'s
    MATLAB-faithful sampling primitives, advancing the backing stream in place."""

    __slots__ = ("_backing",)

    def __init__(self, backing: Any) -> None:
        self._backing = backing

    def rand(self) -> float:
        return float(self._backing.rand())

def _resolve_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.exists():
        return candidate

    repo_root = Path(__file__).resolve().parents[2]
    rooted = repo_root / candidate
    if rooted.exists():
        return rooted

    return candidate


def _load_chromosome_positive_sequence(
    path: str | Path,
    *,
    expected_length: int,
    expected_gc_content: float,
) -> np.ndarray:
    """Load and validate the tracked positive-strand nucleotide sequence.

    Same fixture/validation convention as karr_replication.py's own loader:
    fail closed (raise) on a length or GC-content mismatch rather than
    silently sampling against the wrong genome. Cached by resolved path
    (this process is constructed hundreds of times across ensembles/tests;
    re-reading and re-validating a 580kb text file on every construction is
    a measured >500ms/construction regression -- the cache returns a fresh
    copy so no instance can mutate another's array).
    """
    resolved = _resolve_path(path)
    if not resolved.exists():
        raise FileNotFoundError(f"Chromosome positive-strand sequence fixture not found: {path}")
    cached = _load_chromosome_positive_sequence_cached(str(resolved), int(expected_length), float(expected_gc_content))
    return cached.copy()


@functools.lru_cache(maxsize=8)
def _load_chromosome_positive_sequence_cached(
    resolved_path: str,
    expected_length: int,
    expected_gc_content: float,
) -> np.ndarray:
    sequence = "".join(Path(resolved_path).read_text(encoding="ascii").split())
    if len(sequence) != expected_length:
        raise ValueError(
            f"Chromosome positive-strand sequence length {len(sequence)} does not match "
            f"expected fixture length {expected_length}"
        )
    invalid_bases = sorted(set(sequence) - {"A", "C", "G", "T"})
    if invalid_bases:
        raise ValueError(f"Chromosome positive-strand sequence contains invalid bases: {invalid_bases}")
    gc_content = float((sequence.count("G") + sequence.count("C")) / max(1, len(sequence)))
    if not np.isclose(gc_content, expected_gc_content, atol=1e-12, rtol=0.0):
        raise ValueError(
            f"Chromosome positive-strand GC content {gc_content} does not match "
            f"expected fixture GC content {expected_gc_content}"
        )
    array = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
    array.setflags(write=False)
    return array


def _safe_int(value: object, default: int = 0) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return int(default)


def _coerce_scalar(value: object) -> object:
    out = value
    while isinstance(out, np.ndarray):
        if out.size == 0:
            return ""
        out = out.flat[0]
    return out


def _is_finite_number(value: object) -> bool:
    try:
        return bool(np.isfinite(float(value)))
    except (TypeError, ValueError):
        return False


def _coerce_position_set(entries: Iterable[object]) -> set[tuple[int, int] | int]:
    positions: set[tuple[int, int] | int] = set()
    for entry in entries:
        if not isinstance(entry, dict):
            continue
        pos = entry.get("position")
        if not _is_finite_number(pos):
            continue
        ipos = int(float(pos))
        if ipos <= 0:
            continue
        strand = entry.get("strand")
        if _is_finite_number(strand):
            positions.add((ipos - 1, int(float(strand))))
        else:
            positions.add(ipos)
    return positions


class KarrDNADamageProcess(Process):
    """Karr Process_DNADamage light port: stochastic lesion creation only."""

    name = "karr_dna_damage"
    defaults: dict[str, Any] = {
        "fixture_path": _DEFAULT_FIXTURE_PATH,
        "chromosome_fixture_path": _DEFAULT_CHROMOSOME_FIXTURE_PATH,
        "chromosome_sequence_path": _DEFAULT_CHROMOSOME_SEQUENCE_PATH,
        "rng_seed": 0,
        "time_step": 1.0,
        "sequence_length_nt": None,
        "enforce_unique_positions": True,
        "fork_match_tolerance_nt": 0,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        # Literal Karr RNG: every process AND every state object gets its
        # own `RandStream('mcg16807')`, reset with the identical scalar
        # `simulation.seed` (Process.m::seedRandStream,
        # CellState.m -- no per-object offset). `_reaction_order_rng`
        # stands in for DNADamage's own stream (used for exactly one
        # `randperm` per tick, in `evolveState`) -- this pathway is
        # genuinely isolated and can be made bit-identical.
        # `_site_sampling_rng` stands in for `this.chromosome.randStream`,
        # which Karr actually shares and advances across most of the 28
        # processes; an isolated single-process replay cannot reproduce
        # its exact draw position (see karr_dna_damage_rng.py's module
        # docstring), so this stream is structurally faithful (every
        # formula it implements is Karr's literal formula) but not
        # bit-identical to Karr's real interleaved draw sequence.
        seed_param = int(self.parameters["rng_seed"])
        # KarrMcg16807Stream fails closed on seed<=0 (see its docstring);
        # `rng_seed: 0` is this codebase's widespread "no seed specified"
        # default (used by numpy's `default_rng`, which accepts 0 fine),
        # so substitute a fixed valid seed only for that sentinel case --
        # any explicit nonzero seed (e.g. the genuine seed2000 replay)
        # passes through unchanged.
        effective_seed = seed_param if seed_param > 0 else 1
        self._reaction_order_rng = KarrMcg16807Stream(effective_seed)
        self._site_sampling_rng = KarrMcg16807Stream(effective_seed)
        self.damage_kinds = list(_DAMAGE_KINDS)
        self._tick_index = 0
        self.chromosome_length = int(_DEFAULT_SEQUENCE_LENGTH_NT)
        self.chromosome_shape = (self.chromosome_length, ChromosomeStore.DEFAULT_N_COMPARTMENTS)
        self.substrate_wids: list[str] = []
        self.enzyme_wids: list[str] = []
        self.allocation_substrate_wids: list[str] = []
        self.active_small_molecule_wids: list[str] = []
        self.radiation_substrate_wids: list[str] = []
        self._allocation_substrate_indices: list[int] = []
        self.m6ad_metabolite_index: int | None = None
        self.sequence_gc_content = 0.5
        self.reaction_bounds = np.zeros((0, 2), dtype=np.float64)
        self.reaction_small_molecule_stoich = np.zeros((0, 0), dtype=np.float64)
        self.reaction_radiation = np.zeros((0,), dtype=np.int64)
        self.reaction_ids: list[str] = []
        self.reaction_damage_types: list[str] = []
        self.reaction_dna_products = np.zeros((0,), dtype=np.int64)
        self.reaction_vulnerable_motifs: list[object] = []
        self.reaction_vulnerable_motif_types: list[str] = []
        self.monomer_dna_footprints = np.zeros((0,), dtype=np.float64)
        self.complex_dna_footprints = np.zeros((0,), dtype=np.float64)
        self.monomer_dna_footprint_binding_strandedness = np.zeros((0,), dtype=np.int64)
        self.complex_dna_footprint_binding_strandedness = np.zeros((0,), dtype=np.int64)
        # Fail-closed default: 0 never equals a fixture-loaded
        # dnaStrandedness_dsDNA code (Karr's WholeCellKB values are 1/2/3),
        # so an unavailable fixture degrades to "no occupant is ever
        # treated as dsDNA-binding" rather than fabricating a match.
        self.dna_strandedness_dsdna = 0
        self._load_schema_observables(self.parameters.get("fixture_path", _DEFAULT_FIXTURE_PATH))
        self._load_footprint_fixture(
            self.parameters.get("chromosome_fixture_path", _DEFAULT_CHROMOSOME_FIXTURE_PATH)
        )

        sequence_length_param = self.parameters.get("sequence_length_nt")
        if sequence_length_param is not None and _is_finite_number(sequence_length_param):
            self.sequence_length_nt = max(1, int(float(sequence_length_param)))
        else:
            self.sequence_length_nt = self._load_sequence_length_from_fixture(
                self.parameters.get("fixture_path", _DEFAULT_FIXTURE_PATH)
            )
        self.sequence_length_nt = min(self.sequence_length_nt, self.chromosome_length)
        self.fork_match_tolerance_nt = max(0, _safe_int(self.parameters.get("fork_match_tolerance_nt"), 0))
        self.enforce_unique_positions = bool(self.parameters.get("enforce_unique_positions", True))
        # Literal Karr Chromosome.m::sampleAccessibleSites string-motif
        # branch needs the actual nucleotide sequence to verify a candidate
        # site really carries the requested motif -- a GC-content-only
        # proxy (the prior implementation) can select positions that never
        # contain the reaction's vulnerable motif at all.
        self._chromosome_positive_sequence = _load_chromosome_positive_sequence(
            self.parameters.get("chromosome_sequence_path", _DEFAULT_CHROMOSOME_SEQUENCE_PATH),
            expected_length=self.chromosome_length,
            expected_gc_content=self.sequence_gc_content,
        )


    def _load_schema_observables(self, fixture_path: str | Path) -> None:
        resolved = _resolve_path(fixture_path)
        if not resolved.exists():
            return
        try:
            fixture = loadmat(str(resolved), squeeze_me=True, struct_as_record=False)["data"].fixture
        except Exception:
            return
        substrate_ids = getattr(fixture, "substrateWholeCellModelIDs", None)
        enzyme_ids = getattr(fixture, "enzymeWholeCellModelIDs", None)
        if substrate_ids is not None:
            self.substrate_wids = [str(_coerce_scalar(raw)) for raw in np.asarray(substrate_ids, dtype=object).ravel()]
        if enzyme_ids is not None:
            self.enzyme_wids = [str(_coerce_scalar(raw)) for raw in np.asarray(enzyme_ids, dtype=object).ravel()]
        reaction_bounds = getattr(fixture, "reactionBounds", None)
        reaction_ids = getattr(fixture, "reactionWholeCellModelIDs", None)
        reaction_small_stoich = getattr(fixture, "reactionSmallMoleculeStoichiometryMatrix", None)
        reaction_damage_types = getattr(fixture, "reactionDamageTypes", None)
        reaction_dna_products = getattr(fixture, "reactionDNAProduct", None)
        reaction_radiation = getattr(fixture, "reactionRadiation", None)
        reaction_vulnerable_motifs = getattr(fixture, "reactionVulnerableMotifs", None)
        reaction_vulnerable_motif_types = getattr(fixture, "reactionVulnerableMotifTypes", None)
        if reaction_bounds is not None:
            self.reaction_bounds = np.asarray(reaction_bounds, dtype=np.float64)
        if reaction_ids is not None:
            self.reaction_ids = [str(_coerce_scalar(raw)) for raw in np.asarray(reaction_ids, dtype=object).ravel()]
        if reaction_small_stoich is not None:
            self.reaction_small_molecule_stoich = np.asarray(reaction_small_stoich, dtype=np.float64)
            consumed_idx = np.flatnonzero(
                np.any(self.reaction_small_molecule_stoich < 0.0, axis=1)
            ).tolist()
            self._allocation_substrate_indices = [int(idx) for idx in consumed_idx]
            self.allocation_substrate_wids = [
                self.substrate_wids[int(idx)]
                for idx in consumed_idx
                if 0 <= int(idx) < len(self.substrate_wids)
            ]
            active_sm_idx = np.flatnonzero(
                np.any(self.reaction_small_molecule_stoich != 0.0, axis=1)
            ).tolist()
            self.active_small_molecule_wids = [
                self.substrate_wids[int(idx)]
                for idx in active_sm_idx
                if 0 <= int(idx) < len(self.substrate_wids)
            ]
        if reaction_damage_types is not None:
            self.reaction_damage_types = [
                str(_coerce_scalar(raw))
                for raw in np.asarray(reaction_damage_types, dtype=object).ravel()
            ]
        if reaction_dna_products is not None:
            self.reaction_dna_products = np.asarray(reaction_dna_products, dtype=np.int64).reshape(-1)
        if reaction_radiation is not None:
            self.reaction_radiation = np.asarray(reaction_radiation, dtype=np.int64).reshape(-1)
            rad_wids: list[str] = []
            for raw_rad in self.reaction_radiation.tolist():
                local_idx = int(raw_rad) - 1
                if 0 <= local_idx < len(self.substrate_wids):
                    wid = self.substrate_wids[local_idx]
                    if wid not in rad_wids:
                        rad_wids.append(wid)
            self.radiation_substrate_wids = rad_wids
        if reaction_vulnerable_motifs is not None:
            self.reaction_vulnerable_motifs = [
                _coerce_scalar(raw) for raw in np.asarray(reaction_vulnerable_motifs, dtype=object).ravel()
            ]
        if reaction_vulnerable_motif_types is not None:
            self.reaction_vulnerable_motif_types = [
                str(_coerce_scalar(raw))
                for raw in np.asarray(reaction_vulnerable_motif_types, dtype=object).ravel()
            ]

        states = np.asarray(getattr(fixture, "states", []), dtype=object).ravel()
        for state in states:
            cls = str(getattr(state, "x_class_", ""))
            if cls.endswith("Metabolite"):
                m6ad = getattr(state, "m6ADIndexs", None)
                if _is_finite_number(m6ad):
                    m6ad_i = int(float(m6ad))
                    if m6ad_i > 0:
                        self.m6ad_metabolite_index = m6ad_i
            elif cls.endswith("Chromosome"):
                gc = getattr(state, "sequenceGCContent", None)
                if _is_finite_number(gc):
                    self.sequence_gc_content = float(gc)

    def _load_footprint_fixture(self, fixture_path: str | Path) -> None:
        """Load WholeCellKB monomer/complex DNA-footprint arrays.

        Karr source: Chromosome.m::sampleAccessibleSites subtracts
        ``sum(this.monomerDNAFootprints(boundMonomers, 1))`` and
        ``sum(this.complexDNAFootprints(boundComplexs, 1))`` from
        ``nAccessibleSites``. These arrays are indexed by the 1-based global
        monomer/complex index stored as the *value* of each
        ``monomerBoundSites``/``complexBoundSites`` sparse entry; index i
        (0-based, ``value - 1``) here holds the footprint (nt) for global
        species index ``value``. Fail closed (empty arrays -> zero
        contribution, not fabricated data) if the fixture is unavailable.

        Also loads ``monomerDNAFootprintBindingStrandedness`` /
        ``complexDNAFootprintBindingStrandedness`` (same 0-based ``value -
        1`` indexing convention) and the ``dnaStrandedness_dsDNA`` code
        constant, both consumed by ``_footprint_occupied_by_strand`` to
        reproduce Karr Chromosome.m::isRegionProteinFree's occupant-side
        rule: a bound occupant whose own binding strandedness is dsDNA
        occludes both strands of its duplex pair, not just its recorded
        strand.
        """
        resolved = _resolve_path(fixture_path)
        if not resolved.exists():
            return
        try:
            fixture = loadmat(str(resolved), squeeze_me=True, struct_as_record=False)["data"].fixture
        except Exception:
            return
        monomer_footprints = getattr(fixture, "monomerDNAFootprints", None)
        complex_footprints = getattr(fixture, "complexDNAFootprints", None)
        if monomer_footprints is not None:
            self.monomer_dna_footprints = np.asarray(monomer_footprints, dtype=np.float64).reshape(-1)
        if complex_footprints is not None:
            self.complex_dna_footprints = np.asarray(complex_footprints, dtype=np.float64).reshape(-1)
        monomer_strandedness = getattr(fixture, "monomerDNAFootprintBindingStrandedness", None)
        complex_strandedness = getattr(fixture, "complexDNAFootprintBindingStrandedness", None)
        if monomer_strandedness is not None:
            self.monomer_dna_footprint_binding_strandedness = np.asarray(
                monomer_strandedness, dtype=np.int64
            ).reshape(-1)
        if complex_strandedness is not None:
            self.complex_dna_footprint_binding_strandedness = np.asarray(
                complex_strandedness, dtype=np.int64
            ).reshape(-1)
        dsdna_code = getattr(fixture, "dnaStrandedness_dsDNA", None)
        if dsdna_code is not None:
            self.dna_strandedness_dsdna = int(np.asarray(dsdna_code).reshape(-1)[0])

    def ports_schema(self) -> dict[str, Any]:
        chromosome_schema = {
            field: sparse_triplet_schema(self.chromosome_shape, emit=True)
            for field in _SPARSE_DAMAGE_FIELDS
        }
        chromosome_schema.update(
            {
                "polymerizedRegions": sparse_triplet_schema(self.chromosome_shape, emit=False),
                "monomerBoundSites": sparse_triplet_schema(self.chromosome_shape, emit=False),
                "complexBoundSites": sparse_triplet_schema(self.chromosome_shape, emit=False),
                CHROMOSOME_RAND_STREAM_KEY: {
                    "_default": _UNSEEDED_RAND_STREAM_STATE.copy(),
                    "_updater": "set",
                    "_emit": True,
                },
                "damage_events_cumulative": {
                    "_default": [],
                    "_updater": "accumulate",
                    "_emit": True,
                },
                "repair_events_cumulative": {
                    "_default": [],
                    "_updater": "accumulate",
                    "_emit": True,
                },
                "fork_position_bp": {
                    "left": {"_default": None, "_updater": "accumulate", "_emit": False},
                    "right": {"_default": None, "_updater": "accumulate", "_emit": False},
                },
                "replication_stall_flag": {
                    "_default": 0.0,
                    "_updater": "accumulate",
                    "_emit": True,
                },
                "replication_state": {
                    "_default": "idle",
                    "_updater": "set",
                    "_emit": False,
                },
            }
        )
        return {
            "chromosome": chromosome_schema,
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.substrate_wids
            },
            "enzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "boundEnzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "requests": {
                self.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self.allocation_substrate_wids
                }
            },
            "substrates_allocated": {
                self.name: {
                    wid: {"_default": 0.0, "_emit": False}
                    for wid in self.allocation_substrate_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        dt = float(timestep) if timestep > 0 else float(self.parameters["time_step"])
        self._tick_index += 1
        current_requests = self.calcResourceRequirements_Current(states)
        requests_update = {
            self.name: {
                self.substrate_wids[idx]: float(current_requests[idx])
                for idx in self._allocation_substrate_indices
                if 0 <= int(idx) < len(self.substrate_wids) and int(idx) < current_requests.size
            }
        }
        update: dict[str, Any] = {"requests": requests_update}
        if dt <= 0:
            return update

        chromosome_state = states.get("chromosome", {})
        chromosome_store = self._resolve_chromosome_store(chromosome_state)
        working_chromosome_store = chromosome_store.copy()
        working_chromosome_state = dict(chromosome_state)
        existing_sites = current_damage_sites(states)
        occupied_positions = _coerce_position_set(existing_sites)
        occupied_positions.update(self._occupied_positions_from_sparse(working_chromosome_state))
        fork_positions = self._active_fork_positions(chromosome_state)
        sparse_by_field = self._sparse_damage_entries(chromosome_state)
        touched_sparse_fields: set[str] = set()

        # Literal Karr DNADamage.m::evolveState per-reaction loop. Firing is
        # never derived from calcExpectedReactionRates()/
        # calcNumberVulnerableSites() (those exist solely for
        # calcResourceRequirements_Current above, matching Karr's own
        # split); each reaction gets its own stepSizeSec*reactionBounds(:,2)
        # selectionProbability, gated by a random-order maxReactions cap
        # read from a same-tick-mutable substrate pool (substrate
        # writeback, Karr line: `substrates = substrates + numDamaged *
        # reactionSmallMoleculeStoichiometryMatrix(:,j)`).
        n_accessible_sites = self._n_accessible_sites(working_chromosome_store, working_chromosome_state)
        alloc_container = states.get("substrates_allocated")
        has_allocator_entry = (
            isinstance(alloc_container, dict)
            and self.name in alloc_container
            and isinstance(alloc_container[self.name], dict)
        )
        allocated_state = alloc_container[self.name] if has_allocator_entry else {}
        substrates_state = states.get("substrates", {})
        allocation_wid_set = frozenset(self.allocation_substrate_wids)
        working_substrates: dict[str, float] = {
            wid: self._allocated_or_state(
                allocated_state,
                substrates_state,
                wid,
                allocator_wired=has_allocator_entry,
                is_allocated_substrate=(wid in allocation_wid_set),
            )
            for wid in self.substrate_wids
        }
        substrate_deltas: dict[str, float] = {}

        shared_stream = (
            None
            if isinstance(self._site_sampling_rng, KarrLedgerReplayStream)
            else chromosome_store.rand_stream()
        )
        previous_site_rng = self._site_sampling_rng
        if shared_stream is not None:
            self._site_sampling_rng = _SharedChromosomeStreamAdapter(shared_stream)

        new_sites: list[dict[str, Any]] = []
        n_reactions = int(self.reaction_bounds.shape[0]) if self.reaction_bounds.ndim >= 2 else 0

        try:
            for rxn_idx in self._reaction_order(n_reactions):
                rxn_idx = int(rxn_idx)

                max_reactions = self._max_reactions_for_reaction(rxn_idx, working_substrates=working_substrates)
                if max_reactions is not None and max_reactions <= 0:
                    continue

                selection_probability = self._selection_probability(rxn_idx, dt, working_substrates)
                if selection_probability <= 0.0:
                    continue

                sampled_coords = self._sample_reaction_coords(
                    reaction_index=rxn_idx,
                    max_reactions=max_reactions,
                    selection_probability=selection_probability,
                    n_accessible_sites=n_accessible_sites,
                    chromosome_state=working_chromosome_state,
                    chromosome_store=working_chromosome_store,
                    sparse_by_field=sparse_by_field,
                    occupied_positions=occupied_positions,
                )
                if not sampled_coords:
                    continue

                damage_field = self._reaction_damage_field(rxn_idx)
                damage_product = self._reaction_damage_product(rxn_idx)
                stored_product = (
                    int(bool(damage_product))
                    if damage_field in _LOGICAL_DAMAGE_FIELDS
                    else int(damage_product)
                )
                reaction_id = self._reaction_id(rxn_idx)
                kind = self._legacy_damage_kind(rxn_idx)
                for event_idx, (zero_based_pos, strand) in enumerate(sampled_coords):
                    pos = int(zero_based_pos) + 1
                    site_id = f"{reaction_id}@{int(pos)}@tick{self._tick_index}@{event_idx}"
                    damage = {
                        "id": site_id,
                        "site_id": site_id,
                        "position": int(pos),
                        "strand": int(strand),
                        "kind": str(kind),
                        "reaction_id": reaction_id,
                        "reaction_index": int(rxn_idx),
                        "damage_field": damage_field,
                        "damage_product": stored_product,
                        "age_ticks": 0,
                    }
                    new_sites.append(damage)
                    sparse_key = (int(zero_based_pos), int(strand))
                    if stored_product != 0:
                        sparse_by_field[damage_field][sparse_key] = stored_product
                    else:
                        sparse_by_field[damage_field].pop(sparse_key, None)
                    touched_sparse_fields.add(damage_field)
                    if self.enforce_unique_positions and self._reaction_uses_sequence_sampling(rxn_idx):
                        occupied_positions.add(sparse_key)

                # Sequential in-tick chromosome mutation (DNADamage.m:557-560,
                # Chromosome.m:2526): later reactions in randomOrder immediately
                # observe newly created lesions and updated nAccessibleSites.
                updated_field_state = self._sparse_field_to_state(sparse_by_field[damage_field])
                working_chromosome_state[damage_field] = updated_field_state
                working_chromosome_store.set_field(damage_field, updated_field_state)
                n_accessible_sites = self._n_accessible_sites(
                    working_chromosome_store, working_chromosome_state
                )

                # Substrate writeback (Karr line 543): the small-molecule pool
                # this same reaction consumed/produced feeds every subsequent
                # reaction this tick (working_substrates) AND must be
                # reflected in the real `substrates` port (accumulate updater)
                # so DNADamage's consumption is not silently dropped.
                count = len(sampled_coords)
                if count and self.reaction_small_molecule_stoich.size and rxn_idx < self.reaction_small_molecule_stoich.shape[1]:
                    stoich_col = self.reaction_small_molecule_stoich[:, rxn_idx]
                    for sub_idx, delta in enumerate(stoich_col.tolist()):
                        if delta == 0.0 or sub_idx >= len(self.substrate_wids):
                            continue
                        wid = self.substrate_wids[sub_idx]
                        contribution = count * float(delta)
                        working_substrates[wid] = working_substrates.get(wid, 0.0) + contribution
                        substrate_deltas[wid] = substrate_deltas.get(wid, 0.0) + contribution
        finally:
            self._site_sampling_rng = previous_site_rng

        if substrate_deltas:
            update["substrates"] = {wid: delta for wid, delta in substrate_deltas.items() if delta != 0.0}

        chromosome_update: dict[str, Any] = {}
        if shared_stream is not None:
            post_rand_state = chromosome_store.rand_state()
            if post_rand_state is not None:
                chromosome_update[CHROMOSOME_RAND_STREAM_KEY] = post_rand_state

        if new_sites:
            fork_hit = self._fork_hit(new_sites, fork_positions)
            chromosome_update["damage_events_cumulative"] = new_sites
            chromosome_update.update(self._sparse_damage_writeback(sparse_by_field, touched_sparse_fields))
            if fork_hit:
                chromosome_update["replication_stall_flag"] = 1.0

        if chromosome_update:
            update["chromosome"] = chromosome_update
        return update

    def calcResourceRequirements_Current(self, states: dict[str, Any] | None = None) -> np.ndarray:
        if states is None:
            states = {}
        rates = self.calcExpectedReactionRates(states)
        if self.reaction_small_molecule_stoich.size == 0 or rates.size == 0:
            return np.zeros((len(self.substrate_wids),), dtype=np.float64)
        requirements = np.maximum(
            0.0,
            -self.reaction_small_molecule_stoich @ rates,
        )
        return np.asarray(requirements, dtype=np.float64).reshape(-1)

    def calcExpectedReactionRates(self, states: dict[str, Any] | None = None) -> np.ndarray:
        if states is None:
            states = {}
        if self.reaction_bounds.size == 0:
            return np.zeros((0,), dtype=np.float64)
        n_vulnerable_sites = self.calcNumberVulnerableSites(states)
        rates = np.asarray(n_vulnerable_sites, dtype=np.float64) * self.reaction_bounds[:, 1]
        substrates_state = states.get("substrates", {})
        for rxn_idx, radiation_sub_idx in enumerate(self.reaction_radiation.tolist()):
            if int(radiation_sub_idx) == 0:
                continue
            local_idx = int(radiation_sub_idx) - 1
            if local_idx < 0 or local_idx >= len(self.substrate_wids):
                continue
            wid = self.substrate_wids[local_idx]
            rates[rxn_idx] *= max(0.0, float(substrates_state.get(wid, 0.0)))
        return rates

    def calcNumberVulnerableSites(self, states: dict[str, Any] | None = None) -> np.ndarray:
        if states is None:
            states = {}
        n_reactions = int(self.reaction_bounds.shape[0]) if self.reaction_bounds.ndim >= 2 else 0
        out = np.zeros((n_reactions,), dtype=np.float64)
        if n_reactions <= 0:
            return out

        chromosome_state = states.get("chromosome", {})
        chromosome_store = self._resolve_chromosome_store(chromosome_state)
        polymerized_nt = self._polymerized_nt_count(chromosome_store)
        dntp_composition = np.asarray(
            [
                (1.0 - float(self.sequence_gc_content)) / 2.0,
                float(self.sequence_gc_content) / 2.0,
                float(self.sequence_gc_content) / 2.0,
                (1.0 - float(self.sequence_gc_content)) / 2.0,
            ],
            dtype=np.float64,
        )
        base_to_idx = {"A": 0, "C": 1, "G": 2, "T": 3}

        damaged_sites = self._damaged_sites_value_map(chromosome_store, chromosome_state)
        damaged_coords_by_value: dict[int, set[tuple[int, int]]] = {}
        for coord, value in damaged_sites.items():
            damaged_coords_by_value.setdefault(int(value), set()).add(coord)

        for rxn_idx in range(min(n_reactions, len(self.reaction_vulnerable_motifs))):
            motif = self.reaction_vulnerable_motifs[rxn_idx]
            motif_type = (
                self.reaction_vulnerable_motif_types[rxn_idx]
                if rxn_idx < len(self.reaction_vulnerable_motif_types)
                else ""
            )
            if isinstance(motif, str):
                letters = [base_to_idx[base] for base in motif if base in base_to_idx]
                if not letters:
                    out[rxn_idx] = 0.0
                    continue
                out[rxn_idx] = float(polymerized_nt) * float(np.prod(dntp_composition[letters]))
                continue

            try:
                motif_value = int(motif)
            except (TypeError, ValueError):
                continue
            if not motif_type or not hasattr(chromosome_store, "get_field"):
                continue
            try:
                specific_triplet = chromosome_store.get_field(str(motif_type))
            except KeyError:
                continue
            specific_coords = {
                (int(position), int(strand))
                for position, strand, value in zip(
                    specific_triplet.positions.tolist(),
                    specific_triplet.strands.tolist(),
                    specific_triplet.values.tolist(),
                    strict=False,
                )
                if int(value) == motif_value
            }
            if not specific_coords:
                continue
            damaged_coords = damaged_coords_by_value.get(motif_value, set())
            if not damaged_coords:
                continue
            out[rxn_idx] = float(len(specific_coords & damaged_coords))
        return out

    def _allocated_or_state(
        self,
        allocated_state: dict[str, Any],
        substrates_state: dict[str, Any],
        wid: str,
        *,
        allocator_wired: bool = False,
        is_allocated_substrate: bool = False,
    ) -> float:
        if allocator_wired and is_allocated_substrate:
            return max(0.0, float(allocated_state.get(wid, 0.0)))
        if wid in allocated_state:
            return max(0.0, float(allocated_state.get(wid, 0.0)))
        return max(0.0, float(substrates_state.get(wid, 0.0)))

    def _reaction_order(self, n_reactions: int) -> np.ndarray:
        """Literal Karr `DNADamage.m::evolveState`:
        `randomOrder = this.randStream.randperm(numel(reactionWholeCellModelIDs))`
        -- DNADamage's own, genuinely-isolated per-tick RNG draw. Karr's
        `randperm` is 1-based; OC's reaction arrays are 0-based, so every
        returned index is shifted down by one."""
        if n_reactions <= 0:
            return np.asarray([], dtype=np.int64)
        order_1based = self._reaction_order_rng.randperm(int(n_reactions))
        return np.asarray([idx - 1 for idx in order_1based], dtype=np.int64)

    def _reaction_id(self, reaction_index: int) -> str:
        if 0 <= int(reaction_index) < len(self.reaction_ids):
            return self.reaction_ids[int(reaction_index)]
        return f"reaction_{int(reaction_index)}"

    def _reaction_damage_field(self, reaction_index: int) -> str:
        # Fail-closed (item 6): an unknown/out-of-range reaction damage
        # type is a corrupt-fixture or programming error, never silently
        # routed to a plausible-looking default field.
        if reaction_index < 0 or reaction_index >= len(self.reaction_damage_types):
            raise ValueError(
                f"DNADamage reaction index {reaction_index} has no reactionDamageTypes "
                "entry (fail-closed: refusing to guess a damage field)"
            )
        field = str(self.reaction_damage_types[int(reaction_index)])
        if field not in _SPARSE_DAMAGE_FIELDS:
            raise ValueError(
                f"DNADamage reaction index {reaction_index} damage field {field!r} is not "
                "a known sparse chromosome field (fail-closed: refusing to guess a damage field)"
            )
        return field

    def _reaction_damage_product(self, reaction_index: int) -> int:
        if 0 <= int(reaction_index) < int(self.reaction_dna_products.size):
            return int(self.reaction_dna_products[int(reaction_index)])
        return 1

    def _legacy_damage_kind(self, reaction_index: int) -> str:
        field = self._reaction_damage_field(reaction_index)
        reaction_id = self._reaction_id(reaction_index)
        radiation_idx = int(self.reaction_radiation[int(reaction_index)]) if int(reaction_index) < self.reaction_radiation.size else 0
        if field == "intrastrandCrossLinks":
            return "uv_like"
        if "BaseLoss" in reaction_id or field == "abasicSites":
            return "depurination"
        if radiation_idx != 0 or field in {"strandBreaks", "damagedSugarPhosphates"}:
            return "oxidative"
        if "BaseDeamination" in reaction_id or field == "damagedBases":
            return "alkylation"
        return "oxidative"

    def _stochastic_round(self, value: float) -> int:
        """Literal Karr `RandStream.stochasticRound`
        (`+util/RandStream.m`): `roundUp = rand(size(value)) <
        mod(value, 1); value(roundUp) = ceil(...); value(~roundUp) =
        floor(...)`. The draw is consumed UNCONDITIONALLY -- even for
        `value <= 0` or an exact integer -- so this must never
        special-case those inputs to skip the draw (that would
        desynchronize every subsequent draw from Karr's real sequence;
        see the inversion test
        `test_inversion_skipping_draw_for_nonpositive_value_desyncs_stream`
        in `tests/vivarium/test_karr_dna_damage_rng.py`). Delegates to the
        site-sampling stream, since Karr's `stochasticRound` calls here
        are always made through `this.chromosome.randStream`, not
        DNADamage's own stream (see `karr_dna_damage_rng.py` docstring)."""
        return self._site_sampling_rng.stochastic_round(float(value))

    def _selection_probability(
        self,
        reaction_index: int,
        dt: float,
        working_substrates: dict[str, float],
    ) -> float:
        """Literal Karr DNADamage.m::evolveState selectionProbability.

        `selectionProbability = stepSizeSec * reactionBounds(j,2)`, scaled
        by the radiation-dose substrate level when `reactionRadiation(j) ~=
        0`. This never reads calcExpectedReactionRates()/
        calcNumberVulnerableSites() -- those are a distinct Karr code path
        used only for FBA resource-request bookkeeping.
        """
        if self.reaction_bounds.ndim < 2 or reaction_index < 0 or reaction_index >= self.reaction_bounds.shape[0]:
            return 0.0
        prob = float(dt) * float(self.reaction_bounds[int(reaction_index), 1])
        if prob == 0.0:
            return 0.0
        radiation_idx = (
            int(self.reaction_radiation[int(reaction_index)]) if reaction_index < self.reaction_radiation.size else 0
        )
        if radiation_idx != 0:
            local_idx = radiation_idx - 1
            if local_idx < 0 or local_idx >= len(self.substrate_wids):
                return 0.0
            wid = self.substrate_wids[local_idx]
            prob *= max(0.0, float(working_substrates.get(wid, 0.0)))
        return max(0.0, prob)

    def _n_accessible_sites(
        self,
        chromosome_store: ChromosomeStore,
        chromosome_state: dict[str, Any],
    ) -> float:
        """Literal Karr Chromosome.m::sampleAccessibleSites nAccessibleSites.

        `nAccessibleSites = collapse(polymerizedRegions)
        - sum(monomerDNAFootprints(boundMonomers))
        - sum(complexDNAFootprints(boundComplexs)) - nnz(damagedSites)`.
        """
        polymerized_nt = self._polymerized_nt_count(chromosome_store)
        monomer_footprint_sum = self._bound_footprint_sum(
            chromosome_store, "monomerBoundSites", self.monomer_dna_footprints
        )
        complex_footprint_sum = self._bound_footprint_sum(
            chromosome_store, "complexBoundSites", self.complex_dna_footprints
        )
        damaged_nnz = float(len(self._damaged_sites_value_map(chromosome_store, chromosome_state)))
        return max(0.0, polymerized_nt - monomer_footprint_sum - complex_footprint_sum - damaged_nnz)

    def _bound_footprint_sum(
        self,
        chromosome_store: ChromosomeStore,
        field_name: str,
        footprint_table: np.ndarray,
    ) -> float:
        if footprint_table.size == 0:
            return 0.0
        try:
            triplet = chromosome_store.get_field(field_name)
        except KeyError:
            return 0.0
        n = int(footprint_table.size)
        total = 0.0
        for value in triplet.values.tolist():
            idx = int(value) - 1
            if 0 <= idx < n:
                total += float(footprint_table[idx])
        return total

    def _max_reactions_for_reaction(
        self,
        reaction_index: int,
        *,
        working_substrates: dict[str, float],
    ) -> int | None:
        if self.reaction_small_molecule_stoich.size == 0:
            return None
        if reaction_index < 0 or reaction_index >= self.reaction_small_molecule_stoich.shape[1]:
            return None
        stoich = np.asarray(self.reaction_small_molecule_stoich[:, int(reaction_index)], dtype=np.float64).reshape(-1)
        denom = np.abs(np.maximum(0.0, -stoich))
        active = denom > 0.0
        if not np.any(active):
            return None
        ratios: list[float] = []
        for sub_idx in np.flatnonzero(active).tolist():
            if sub_idx < 0 or sub_idx >= len(self.substrate_wids):
                return 0
            wid = self.substrate_wids[int(sub_idx)]
            available = max(0.0, float(working_substrates.get(wid, 0.0)))
            ratios.append(available / float(denom[int(sub_idx)]))
        if not ratios:
            return None
        return max(0, int(np.floor(min(ratios))))

    def _reaction_uses_sequence_sampling(self, reaction_index: int) -> bool:
        if reaction_index < 0 or reaction_index >= len(self.reaction_vulnerable_motifs):
            return True
        return isinstance(self.reaction_vulnerable_motifs[int(reaction_index)], str)

    def _sample_reaction_coords(
        self,
        *,
        reaction_index: int,
        max_reactions: int | None,
        selection_probability: float,
        n_accessible_sites: float,
        chromosome_state: dict[str, Any],
        chromosome_store: ChromosomeStore | None = None,
        sparse_by_field: dict[str, dict[tuple[int, int], int]],
        occupied_positions: set[tuple[int, int] | int],
    ) -> list[tuple[int, int]]:
        if selection_probability <= 0.0:
            return []
        if max_reactions is not None and max_reactions <= 0:
            return []

        store = chromosome_store if chromosome_store is not None else self._resolve_chromosome_store(chromosome_state)
        motif = self.reaction_vulnerable_motifs[int(reaction_index)] if reaction_index < len(self.reaction_vulnerable_motifs) else ""
        if not isinstance(motif, str):
            # Karr Chromosome.m::setSiteDamaged non-string branch:
            # `maxDamages = min(maxDamages, stochasticRound(nCandidates * probDamage))`
            candidates = self._reaction_candidate_coords(
                chromosome_state, reaction_index, chromosome_store=store
            )
            if not candidates:
                return []
            # Karr: `positionsStrands = find(vulnerableMotif ==
            # this.(vulnerableMotifType) & vulnerableMotif ==
            # this.damagedSites_nonRedundant)` -- MATLAB's single-output
            # `find` on a `[dnaLength x nCompartments]`-shaped array
            # returns results in ascending COLUMN-MAJOR linear-index
            # order, i.e. the SAME (strand, position) linear ordering as
            # `SparseMat.unique_subs`/`sort_subs` (strand's weight
            # `dnaLength` dominates position's weight `1` -- see
            # `_sample_literal_motif_sites`'s docstring for the verified
            # derivation). `_reaction_candidate_coords` instead returns
            # candidates in whatever order the underlying sparse triplet
            # happens to store them -- sort by (strand, position) so the
            # index<->candidate mapping `randsample`/`randomlySelectNRows`
            # consumes below matches Karr's real `find`-ordered input.
            candidates = sorted(candidates, key=lambda coord: (coord[1], coord[0]))
            n_sites = self._stochastic_round(len(candidates) * selection_probability)
            if max_reactions is not None:
                n_sites = min(n_sites, int(max_reactions))
            if n_sites <= 0:
                return []
            # Karr: `positionsStrands = this.randStream.randomlySelectNRows(
            # positionsStrands, maxDamages)` -- site-sampling stream, not
            # DNADamage's own reaction-order stream. Chromosome.m's
            # `setSiteDamaged` calls `randomlySelectNRows` UNCONDITIONALLY
            # once any candidates exist (no "skip if already exactly the
            # right count" branch in the real source) -- this call is
            # already unconditional here (no `if len(candidates) >
            # n_sites` guard), unlike the string-motif branch below,
            # which had exactly that bug (see _sample_literal_motif_sites).
            limit = min(n_sites, len(candidates))
            order_1based = self._site_sampling_rng.randsample_without_replacement(len(candidates), limit)
            # Karr: `RandStream.randomlySelectNRows` is `rndIdxs =
            # sort(randsample(this.randStream, size(mat, 1), nRndRows,
            # false)); mat = mat(rndIdxs, :)` (+edu/+stanford/+covert/
            # +util/RandStream.m:249-252) -- the selected 1-based row
            # indices are sorted ASCENDING before indexing into the
            # candidate matrix, not left in raw `randsample` draw order.
            # This does not change WHICH candidates get selected (a pure
            # reordering), but it does change the returned list's order,
            # which downstream damage-site processing consumes
            # positionally -- must match Karr's real row order exactly.
            order_1based = sorted(order_1based)
            return [candidates[idx - 1] for idx in order_1based]

        # Karr Chromosome.m::sampleAccessibleSites string-motif branch:
        # `nGC = sum(seq=='G'|seq=='C')`;
        # `nSites = min(nSites, stochasticRound(nAccessibleSites * prob *
        #  (gc/2)^nGC * ((1-gc)/2)^(seqLen-nGC)))`.
        gc = float(self.sequence_gc_content)
        # Karr: `nGC = sum(seq=='G'|seq=='C')`; the complement exponent is
        # `seqLen - nGC`, not an explicit A/T count, so any non-G/C
        # character in the motif (there are none in practice, but this
        # matches the literal formula for any input) falls in that bucket.
        n_gc = sum(1 for base in motif if base in ("G", "C"))
        n_complement = len(motif) - n_gc
        gc_term = (gc / 2.0) ** n_gc * ((1.0 - gc) / 2.0) ** n_complement
        n_sites = self._stochastic_round(n_accessible_sites * selection_probability * gc_term)
        if max_reactions is not None:
            n_sites = min(n_sites, int(max_reactions))
        if n_sites <= 0:
            return []

        return self._sample_literal_motif_sites(
            motif=motif,
            n_sites=n_sites,
            chromosome_store=store,
            chromosome_state=chromosome_state,
            occupied_positions=occupied_positions,
        )

    def _sample_literal_motif_sites(
        self,
        *,
        motif: str,
        n_sites: int,
        chromosome_store: ChromosomeStore,
        chromosome_state: dict[str, Any],
        occupied_positions: set[tuple[int, int] | int],
    ) -> list[tuple[int, int]]:
        """Literal Karr Chromosome.m::sampleAccessibleSites string-motif
        search (the position-selection half; the ``nSites`` target itself
        is the caller's already-literal
        ``stochasticRound(nAccessibleSites*prob*gcTerm)``).

        For up to 15 iterations (``while iter < 15``), draws
        ``max(2*deficit, deficit+10)`` random (position, strand) candidates,
        keeps only those whose strand-aware subsequence (forward + as-is on
        even OC strands, backward + complemented on odd OC strands -- see
        ``_BASE_COMPLEMENT_LUT``) equals ``motif`` exactly *and* whose
        window is polymerized, footprint-free, undamaged, and not already
        claimed by another reaction this tick, accumulating only unique
        (position, strand) pairs (``unique_subs``). Once accumulated
        reaches ``n_sites`` it randomly selects exactly that many
        (``randomlySelectNRows``) and returns them sorted (``sort_subs``).
        """
        if n_sites <= 0:
            return []
        dna_length = int(self.sequence_length_nt)
        polymerized_strands = self._polymerized_strands(chromosome_store)
        if polymerized_strands:
            n_strands = min(int(self.chromosome_shape[1]), max(polymerized_strands) + 1)
        else:
            n_strands = int(self.chromosome_shape[1])
        seq_len = len(motif)
        if dna_length <= 0 or n_strands <= 0 or seq_len <= 0:
            return []
        motif_codes = np.frombuffer(motif.encode("ascii"), dtype=np.uint8)

        intervals_by_strand = self._polymerized_intervals_by_strand(chromosome_store)
        footprint_occupied = self._footprint_occupied_by_strand(chromosome_store)
        damaged_coords = self._damaged_sites_value_map(chromosome_store, chromosome_state)
        occupied_coords = {item for item in occupied_positions if isinstance(item, tuple)}
        occupied_legacy_positions = {
            int(item) for item in occupied_positions if isinstance(item, (int, np.integer))
        }

        accumulated: dict[tuple[int, int], None] = {}
        use_vectorized = (
            n_sites >= 512
            and "_window_accessible" not in self.__dict__
        )
        if use_vectorized:
            accessible_mask = self._build_accessible_mask(
                n_strands=n_strands,
                dna_length=dna_length,
                intervals_by_strand=intervals_by_strand,
                footprint_occupied=footprint_occupied,
                damaged_coords=damaged_coords,
                occupied_coords=occupied_coords,
                occupied_legacy_positions=occupied_legacy_positions,
            )
            acc_mask = np.zeros((n_strands, dna_length), dtype=bool)
            n_accumulated = 0
            iterations = 0
            while iterations < 15 and n_accumulated < n_sites:
                iterations += 1
                deficit = n_sites - n_accumulated
                n_more = max(2 * deficit, deficit + 10)
                pos_arr = _draw_randi_zero_based(self._site_sampling_rng, dna_length, n_more)
                str_arr = _draw_randi_zero_based(self._site_sampling_rng, n_strands, n_more)

                is_rev = (str_arr & 1) == 1
                if seq_len == 1:
                    bases = self._chromosome_positive_sequence[pos_arr]
                    bases = np.where(is_rev, _BASE_COMPLEMENT_LUT[bases], bases)
                    valid = (bases == motif_codes[0]) & accessible_mask[str_arr, pos_arr]
                else:
                    valid = np.ones(n_more, dtype=bool)
                    direction = np.where(is_rev, -1, 1)
                    for offset in range(seq_len):
                        wpos = (pos_arr + direction * offset) % dna_length
                        bases = self._chromosome_positive_sequence[wpos]
                        bases = np.where(is_rev, _BASE_COMPLEMENT_LUT[bases], bases)
                        valid &= (bases == motif_codes[offset]) & accessible_mask[str_arr, wpos]
                        if not np.any(valid):
                            break
                if np.any(valid):
                    acc_mask[str_arr[valid], pos_arr[valid]] = True
                    n_accumulated = int(np.count_nonzero(acc_mask))
            strands_found, pos_found = np.nonzero(acc_mask)
            candidates = list(zip(pos_found.tolist(), strands_found.tolist(), strict=False))
        else:
            iterations = 0
            while iterations < 15 and len(accumulated) < n_sites:
                iterations += 1
                deficit = n_sites - len(accumulated)
                n_more = max(2 * deficit, deficit + 10)
                # Karr: `positions = ceil(dnaLength * rand(nMoreSites,1))`,
                # THEN (as a separate, subsequent vector draw, not
                # interleaved) `strands = ceil(nStrands * rand(nMoreSites,1))`
                # -- both 1-based; OC's 0-based coordinates subtract 1.
                positions = _draw_randi_zero_based(self._site_sampling_rng, dna_length, n_more).tolist()
                strands = _draw_randi_zero_based(self._site_sampling_rng, n_strands, n_more).tolist()
                for position, strand in zip(positions, strands, strict=False):
                    coord = (int(position), int(strand))
                    if coord in accumulated:
                        continue
                    is_reverse = strand % 2 == 1
                    direction = -1 if is_reverse else 1
                    window = [(position + direction * offset) % dna_length for offset in range(seq_len)]
                    bases = self._chromosome_positive_sequence[np.asarray(window, dtype=np.int64)]
                    if is_reverse:
                        bases = _BASE_COMPLEMENT_LUT[bases]
                    if not np.array_equal(bases, motif_codes):
                        continue
                    if coord in occupied_coords or (int(position) + 1) in occupied_legacy_positions:
                        continue
                    if not self._window_accessible(window, strand, intervals_by_strand, footprint_occupied, damaged_coords):
                        continue
                    accumulated[coord] = None

            # Karr: `positionsStrands = edu.stanford.covert.util.SparseMat.
            # unique_subs([positionsStrands; positions(idxs) strands(idxs)],
            # [dnaLength this.nCompartments])` is called on the ACCUMULATED
            # list every loop iteration (not once at the end). `unique_subs`
            # (and the final `sort_subs` below) both linearize `[position
            # strand]` rows via `(subs-1)*[1 cumprod(siz(1:end-1))]'` --
            # verified directly against `SparseMat.m` -- i.e. weight vector
            # `[1, dnaLength]` for `siz=[dnaLength, nCompartments]`: STRAND's
            # weight (`dnaLength`) dominates POSITION's (`1`), so both
            # functions sort primarily by STRAND, then by POSITION (not the
            # reverse). `accumulated`'s Python dict instead preserves
            # DISCOVERY order (whatever order the random draws happened to
            # find each candidate) -- NOT the order Karr's `unique_subs` hands
            # to `randomlySelectNRows`/`randsample`. Sort by (strand,
            # position) BEFORE selecting so the index<->candidate mapping
            # `randsample` consumes matches Karr's real one exactly: this
            # affects WHICH physical sites get selected whenever
            # `len(candidates) > n_sites` (a genuine subset draw), not merely
            # how many raw draws are consumed.
            candidates = sorted(accumulated.keys(), key=lambda coord: (coord[1], coord[0]))
        if len(candidates) >= n_sites:
            # Karr: `if size(positionsStrands,1) >= nSites:
            # positionsStrands = this.randStream.randomlySelectNRows(
            # positionsStrands, nSites); break; end` -- the real
            # Chromosome.m::sampleAccessibleSites loop calls
            # `randomlySelectNRows` UNCONDITIONALLY whenever accumulated
            # candidates reach (>=) the target, including the EXACT-match
            # case (`len(candidates) == n_sites`). `randsample(stream, n,
            # n, false)` with `n==k` still consumes `n` real draws (a
            # full `randperm(n)`, since randsample.m's `4*k>n` branch
            # fires for any k>=1 when k==n) even though the output is
            # merely a reordering of the same candidates. A prior version
            # of this code used `if len(candidates) > n_sites` (strictly
            # greater), which silently SKIPPED this mandatory draw
            # whenever the search found exactly the requested number of
            # sites on its first sufficient round -- desynchronizing the
            # shared site-sampling stream from Karr's real one for every
            # subsequent draw in the same tick. Caught via a per-reaction
            # side-by-side ledger diff against live MATLAB
            # (scripts/matlab/instrument_dnadamage_tick4_per_reaction.m):
            # seed2000 tick4's DNADamage_THYTHY_cyclobutane_THYTHY_UVB_radiation
            # reaction found exactly 1 candidate needing exactly 1 site,
            # and real MATLAB still drew `randperm(1)` (1 raw draw) for
            # the trivial "selection".
            order_1based = self._site_sampling_rng.randsample_without_replacement(len(candidates), n_sites)
            candidates = [candidates[idx - 1] for idx in order_1based]
        # Karr's final `sort_subs` call (`if nSites > 1`) uses the
        # IDENTICAL (strand, position) linear-index weight vector as
        # `unique_subs` above (verified: `sort_subs`'s default
        # `colSortOrder` produces the same weight vector by
        # construction) -- not (position, strand).
        candidates.sort(key=lambda coord: (coord[1], coord[0]))
        return candidates

    def _build_accessible_mask(
        self,
        *,
        n_strands: int,
        dna_length: int,
        intervals_by_strand: dict[int, list[tuple[int, int]]],
        footprint_occupied: set[tuple[int, int]],
        damaged_coords: dict[tuple[int, int], int],
        occupied_coords: set[tuple[int, int]],
        occupied_legacy_positions: set[int],
    ) -> np.ndarray:
        mask = np.zeros((n_strands, dna_length), dtype=bool)
        for strand, intervals in intervals_by_strand.items():
            if not (0 <= strand < n_strands):
                continue
            for start, region_len in intervals:
                if region_len <= 0:
                    continue
                if region_len >= dna_length:
                    mask[strand, :] = True
                    break
                s0 = int(start) % dna_length
                end = s0 + int(region_len)
                if end <= dna_length:
                    mask[strand, s0:end] = True
                else:
                    mask[strand, s0:dna_length] = True
                    mask[strand, 0 : end - dna_length] = True
        for blocked in (footprint_occupied, damaged_coords, occupied_coords):
            if not blocked:
                continue
            for pos, strand in blocked:
                if 0 <= strand < n_strands and 0 <= pos < dna_length:
                    mask[strand, pos] = False
        if occupied_legacy_positions:
            for pos_1b in occupied_legacy_positions:
                pos_0b = int(pos_1b) - 1
                if 0 <= pos_0b < dna_length:
                    mask[:, pos_0b] = False
        return mask

    def _window_accessible(
        self,
        window: list[int],
        strand: int,
        intervals_by_strand: dict[int, list[tuple[int, int]]],
        footprint_occupied: set[tuple[int, int]],
        damaged_coords: dict[tuple[int, int], int],
    ) -> bool:
        for pos in window:
            if not self._is_polymerized(intervals_by_strand, pos, strand):
                return False
            if (pos, strand) in footprint_occupied:
                return False
            if (pos, strand) in damaged_coords:
                return False
        return True

    def _polymerized_strands(self, chromosome_store: ChromosomeStore) -> set[int]:
        try:
            triplet = chromosome_store.get_field("polymerizedRegions")
        except KeyError:
            return set()
        return {
            int(strand)
            for strand, value in zip(
                triplet.strands.tolist(), triplet.values.tolist(), strict=False
            )
            if int(value) > 0
        }

    def _polymerized_intervals_by_strand(
        self, chromosome_store: ChromosomeStore
    ) -> dict[int, list[tuple[int, int]]]:
        try:
            triplet = chromosome_store.get_field("polymerizedRegions")
        except KeyError:
            triplet = None
        by_strand: dict[int, list[tuple[int, int]]] = {}
        total = 0
        if triplet is not None:
            for position, strand, value in zip(
                triplet.positions.tolist(), triplet.strands.tolist(), triplet.values.tolist(), strict=False
            ):
                length = int(value)
                if length <= 0:
                    continue
                total += length
                by_strand.setdefault(int(strand), []).append((int(position), length))
        if total <= 0:
            # Same fallback convention as _polymerized_nt_count: an
            # un-replicated cell's chromosome (no polymerizedRegions data
            # at all) is fully polymerized on strands 0/1 (one duplex)
            # only, not on strands 2/3 (the not-yet-existing daughter copy).
            return {0: [(0, self.sequence_length_nt)], 1: [(0, self.sequence_length_nt)]}
        return by_strand

    def _is_polymerized(
        self,
        intervals_by_strand: dict[int, list[tuple[int, int]]],
        position: int,
        strand: int,
    ) -> bool:
        intervals = intervals_by_strand.get(int(strand))
        if not intervals:
            return False
        length = self.sequence_length_nt
        return any((int(position) - start) % length < region_len for start, region_len in intervals)

    def _footprint_occupied_by_strand(self, chromosome_store: ChromosomeStore) -> set[tuple[int, int]]:
        """Strand-aware positions occluded by bound-protein DNA footprints.

        Literal Karr Chromosome.m::isRegionProteinFree occupant-side rule:
        each bound monomer/complex occludes its own recorded strand; if that
        occupant's OWN ``monomerDNAFootprintBindingStrandedness`` /
        ``complexDNAFootprintBindingStrandedness`` equals
        ``dnaStrandedness_dsDNA`` (1-based MATLAB pairing
        ``2*ceil(strand/2)-1``/``2*ceil(strand/2)``, i.e. strands {1,2} and
        {3,4}), it *also* occludes the partner strand of its duplex pair --
        here 0-based strands {0,1} and {2,3}, so the partner of ``strand``
        is ``strand ^ 1``. Non-dsDNA-binding occupants (e.g. ssDNA-binding
        monomers) occlude only their own literal recorded strand.
        """
        occupied: set[tuple[int, int]] = set()
        if self.sequence_length_nt <= 0:
            return occupied
        for field_name, footprint_table, strandedness_table in (
            ("monomerBoundSites", self.monomer_dna_footprints, self.monomer_dna_footprint_binding_strandedness),
            ("complexBoundSites", self.complex_dna_footprints, self.complex_dna_footprint_binding_strandedness),
        ):
            if footprint_table.size == 0:
                continue
            try:
                triplet = chromosome_store.get_field(field_name)
            except KeyError:
                continue
            n = int(footprint_table.size)
            for position, strand, value in zip(
                triplet.positions.tolist(), triplet.strands.tolist(), triplet.values.tolist(), strict=False
            ):
                idx = int(value) - 1
                if not (0 <= idx < n):
                    continue
                footprint = int(footprint_table[idx])
                if footprint <= 0:
                    continue
                own_strand = int(strand)
                strands_to_mark = [own_strand]
                if (
                    self.dna_strandedness_dsdna
                    and 0 <= idx < strandedness_table.size
                    and int(strandedness_table[idx]) == self.dna_strandedness_dsdna
                ):
                    strands_to_mark.append(own_strand ^ 1)
                start = int(position)
                for offset in range(footprint):
                    pos = (start + offset) % self.sequence_length_nt
                    for marked_strand in strands_to_mark:
                        occupied.add((pos, marked_strand))
        return occupied

    def _reaction_candidate_coords(
        self,
        chromosome_state: dict[str, Any],
        reaction_index: int,
        *,
        chromosome_store: ChromosomeStore | None = None,
    ) -> list[tuple[int, int]]:
        if reaction_index < 0 or reaction_index >= len(self.reaction_vulnerable_motifs):
            return []
        motif = self.reaction_vulnerable_motifs[int(reaction_index)]
        motif_type = (
            self.reaction_vulnerable_motif_types[int(reaction_index)]
            if reaction_index < len(self.reaction_vulnerable_motif_types)
            else ""
        )
        try:
            motif_value = int(motif)
        except (TypeError, ValueError):
            return []
        if not motif_type:
            return []

        store = chromosome_store if chromosome_store is not None else self._resolve_chromosome_store(chromosome_state)
        try:
            specific_triplet = store.get_field(str(motif_type))
        except KeyError:
            return []
        # Chromosome.m:2505: `vulnerableMotif == this.(vulnerableMotifType) &
        # vulnerableMotif == this.damagedSites_nonRedundant`
        # (`getDamagedSites(true, true, false, false, false, false, true)`).
        damaged_sites = self._damaged_sites_value_map(
            store, chromosome_state, include_shifts=False, include_m6ad=True
        )
        damaged_coords = {
            coord for coord, value in damaged_sites.items() if int(value) == motif_value
        }
        if not damaged_coords:
            return []

        candidates: list[tuple[int, int]] = []
        for position, strand, value in zip(
            specific_triplet.positions.tolist(),
            specific_triplet.strands.tolist(),
            specific_triplet.values.tolist(),
            strict=False,
        ):
            coord = (int(position), int(strand))
            if int(value) == motif_value and coord in damaged_coords:
                candidates.append(coord)
        return candidates

    def _polymerized_nt_count(self, chromosome_store: ChromosomeStore) -> float:
        try:
            polymerized = chromosome_store.get_field("polymerizedRegions")
        except KeyError:
            polymerized = SparseTriplet.empty(*self.chromosome_shape)
        total = float(np.sum(np.asarray(polymerized.values, dtype=np.float64)))
        if total > 0.0:
            return total
        return float(2 * self.sequence_length_nt)

    def _damaged_sites_value_map(
        self,
        chromosome_store: ChromosomeStore,
        chromosome_state: dict[str, Any],
        *,
        include_shifts: bool = True,
        include_m6ad: bool = False,
    ) -> dict[tuple[int, int], int]:
        """Literal Karr Chromosome.m::getDamagedSites (`1707-1758`, `3617-3880`,
        `4105-4230`).

        Defaults (`include_shifts=True, include_m6ad=False`) compute MATLAB's
        `c.damagedSites = getDamagedSites(true, true, true, true, false, true, false)`:
        - excludes canonical m6AD methylation (`metabolite.m6ADIndexs`) from `damagedBases`,
        - includes `intrastrandCrossLinks5` (`p+1` on even OC strand / `p-1` on odd OC strand),
        - includes `strandBreaks5 + strandBreaks3` (`(p, s)` and `(p+1, s)`),
        - includes `hollidayJunctions5 + hollidayJunctions3` (`(p, s)` and `(p-1, s)`).

        Setting `include_shifts=False, include_m6ad=True` computes MATLAB's
        `c.damagedSites_nonRedundant = getDamagedSites(true, true, false, false, false, false, true)`.
        """
        m6ad_coords = set() if include_m6ad else self._rm_m6ad_coords(chromosome_state)
        m6ad_value = None if include_m6ad else self.m6ad_metabolite_index
        seq_len = int(self.chromosome_shape[0])
        combined: dict[tuple[int, int], int] = {}

        def _add(pos: int, strand: int, delta: int) -> None:
            if delta == 0:
                return
            key = (int(pos) % seq_len, int(strand))
            new_val = int(combined.get(key, 0) + int(delta))
            if new_val == 0:
                combined.pop(key, None)
            else:
                combined[key] = new_val

        for field_name in (
            "damagedBases",
            "gapSites",
            "abasicSites",
            "damagedSugarPhosphates",
            "intrastrandCrossLinks",
            "strandBreaks",
            "hollidayJunctions",
        ):
            triplet = chromosome_store.get_field(field_name)
            for position, strand, value in zip(
                triplet.positions.tolist(),
                triplet.strands.tolist(),
                triplet.values.tolist(),
                strict=False,
            ):
                pos_i = int(position)
                strand_i = int(strand)
                val_i = int(value)
                if val_i == 0:
                    continue
                if field_name == "damagedBases":
                    if m6ad_value is not None and val_i == m6ad_value:
                        continue
                    if (pos_i, strand_i) in m6ad_coords:
                        continue
                _add(pos_i, strand_i, val_i)
                if not include_shifts:
                    continue
                if field_name == "intrastrandCrossLinks":
                    # Chromosome.m:1734-1736 & 3813-3815 & 4185-4193:
                    # intrastrandCrossLinks5 = shiftCircularSparseMatBase3Prime.
                    # MATLAB odd strand (1,3 -> OC even 0,2): p + 1;
                    # MATLAB even strand (2,4 -> OC odd 1,3): p - 1.
                    shift = 1 if (strand_i % 2 == 0) else -1
                    _add(pos_i + shift, strand_i, val_i)
                elif field_name == "strandBreaks":
                    # Chromosome.m:1742-1748 & 3828-3845 & 4208-4230:
                    # strandBreaks5 (unshiftBond5Prime) + strandBreaks3 (unshiftBond3Prime)
                    # adds +val at (p, s) and +val at (p + 1, s) on all strands.
                    _add(pos_i, strand_i, val_i)
                    _add(pos_i + 1, strand_i, val_i)
                elif field_name == "hollidayJunctions":
                    # Chromosome.m:1749-1755 & 3858-3875 & 4200-4222:
                    # hollidayJunctions5 (shiftBond3Prime) + hollidayJunctions3 (shiftBond5Prime)
                    # adds +val at (p, s) and +val at (p - 1, s) on all strands.
                    _add(pos_i, strand_i, val_i)
                    _add(pos_i - 1, strand_i, val_i)
        return combined

    def _rm_m6ad_coords(self, chromosome_state: dict[str, Any]) -> set[tuple[int, int]]:
        raw = chromosome_state.get("m6ADMethylatedSites")
        if not isinstance(raw, dict):
            return set()
        triplet = SparseTriplet.from_state(raw, shape=self.chromosome_shape)
        return {
            (int(position), int(strand))
            for position, strand in zip(
                triplet.positions.tolist(),
                triplet.strands.tolist(),
                strict=False,
            )
        }

    def _active_fork_positions(self, chromosome_state: dict[str, Any]) -> set[int]:
        replication_state = str(chromosome_state.get("replication_state", "idle"))
        if replication_state in {"idle", "initiating", "complete"}:
            return set()

        raw = chromosome_state.get("fork_position_bp", {})
        if isinstance(raw, dict):
            candidates: list[object] = [raw.get("left"), raw.get("right")]
        else:
            candidates = [None, None]

        out: set[int] = set()
        for value in candidates:
            if not _is_finite_number(value):
                continue
            pos = int(round(float(value)))
            if 1 <= pos <= self.sequence_length_nt:
                out.add(pos)
        return out

    def _fork_hit(self, new_sites: list[dict[str, Any]], fork_positions: set[int]) -> bool:
        if not fork_positions:
            return False
        tolerance = int(self.fork_match_tolerance_nt)
        if tolerance <= 0:
            return any(int(site["position"]) in fork_positions for site in new_sites)

        for site in new_sites:
            pos = int(site["position"])
            for fork_pos in fork_positions:
                if abs(pos - fork_pos) <= tolerance:
                    return True
        return False

    def _resolve_chromosome_store(self, chrom_state: dict[str, Any]) -> ChromosomeStore:
        return ChromosomeStore.from_state_mapping(chrom_state, shape=self.chromosome_shape)

    def _occupied_positions_from_sparse(self, chrom_state: dict[str, Any]) -> set[tuple[int, int]]:
        store = self._resolve_chromosome_store(chrom_state)
        return set(self._damaged_sites_value_map(store, chrom_state).keys())

    def _sparse_damage_entries(self, chrom_state: dict[str, Any]) -> dict[str, dict[tuple[int, int], int]]:
        store = self._resolve_chromosome_store(chrom_state)
        by_field: dict[str, dict[tuple[int, int], int]] = {}
        for field_name in _SPARSE_DAMAGE_FIELDS:
            triplet = store.get_field(field_name)
            by_field[field_name] = {
                (int(position), int(strand)): int(value)
                for position, strand, value in zip(
                    triplet.positions.tolist(),
                    triplet.strands.tolist(),
                    triplet.values.tolist(),
                    strict=False,
                )
                if int(value) != 0
            }
        return by_field

    def _sparse_field_to_state(self, field_entries: dict[tuple[int, int], int]) -> dict[str, Any]:
        entries = sorted(field_entries.items(), key=lambda item: (item[0][0], item[0][1]))
        if entries:
            positions = np.asarray([coord[0] for coord, _ in entries], dtype=np.int64)
            strands = np.asarray([coord[1] for coord, _ in entries], dtype=np.int64)
            values = np.asarray([value for _, value in entries], dtype=np.int64)
        else:
            positions = np.array([], dtype=np.int64)
            strands = np.array([], dtype=np.int64)
            values = np.array([], dtype=np.int64)
        return SparseTriplet(
            positions=positions,
            strands=strands,
            values=values,
            shape=self.chromosome_shape,
        ).to_state()

    def _sparse_damage_writeback(
        self,
        by_field: dict[str, dict[tuple[int, int], int]],
        touched_fields: set[str],
    ) -> dict[str, Any]:
        return {
            field_name: self._sparse_field_to_state(by_field[field_name])
            for field_name in sorted(touched_fields)
        }

    def _load_sequence_length_from_fixture(self, fixture_path: str | Path) -> int:
        resolved = _resolve_path(fixture_path)
        if not resolved.exists():
            return _DEFAULT_SEQUENCE_LENGTH_NT

        try:
            fixture = loadmat(str(resolved), squeeze_me=True, struct_as_record=False)["data"].fixture
            states = np.asarray(getattr(fixture, "states", []), dtype=object).ravel()
            for state in states:
                cls = str(getattr(state, "x_class_", ""))
                if cls.endswith("Chromosome"):
                    seq_len = _safe_int(getattr(state, "sequenceLen", 0), 0)
                    if seq_len > 0:
                        return seq_len
        except Exception:
            return _DEFAULT_SEQUENCE_LENGTH_NT

        return _DEFAULT_SEQUENCE_LENGTH_NT


__all__ = ["KarrDNADamageProcess"]
