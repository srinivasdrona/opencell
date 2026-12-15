"""Vivarium composer: M1 (Karr metabolism) + M2 (transcription) + M3 (translation).

This is the **chassis-composition proof**: M1, M2 and M3 tick together
inside a single Engine, share the ``substrates`` store, and run for
many seconds without crashing.

Topology (shared stores):
  * ``metabolic_reaction``  -- written by M1 only (645 fluxs + growth scalars)
  * ``substrates``          -- M1 declares all 585 substrate WCM IDs
                               seeded from Karr's cytosol snapshot;
                               M2 writes negative ATP/CTP/GTP/UTP deltas;
                               M3 writes per-AA negative deltas keyed by
                               the 20 standard amino-acid WCM IDs (these
                               IDs already live inside Karr's 585-substrate
                               vocabulary, so no extra placeholder key is
                               required).
                               All three processes share the same store.
  * ``rna``                 -- written by M2 only (525 RNA counts)
  * ``protein``             -- written by M3 only (482 protein counts)

Substrate writeback is still chassis-grade only:  M2/M3's per-tick
deltas are decremented from the shared counts; M1 does not yet
read them back into its FBA bounds (that requires Karr's
calcFluxBounds() port + the 585->1686 metabolite-x-compartment count
mapping, both deferred to the integrator pass).
"""

from __future__ import annotations

import logging
from collections.abc import Mapping
from copy import deepcopy
from functools import lru_cache
from pathlib import Path
from types import MethodType
from typing import TYPE_CHECKING, Any

import numpy as np
from vivarium.core.process import Process, Step

from opencell.m1 import calc_flux_bounds as cfb
from opencell.m1 import karr_metabolism as km
from opencell.m2 import transcription as tx
from opencell.m2 import transcription_v2 as tx_v2
from opencell.m3 import translation as tl
from opencell.m3 import translation_v2 as tl_v2
from opencell.state.chromosome_store import CHROMOSOME_RAND_STREAM_KEY
from opencell.util.chromosome_state_rand import ChromosomeStateRandStream
from opencell.vivarium.karr_allocation_step import KarrAllocationStep
from opencell.vivarium.karr_cell_cycle_coordinator import CellCycleCoordinator
from opencell.vivarium.karr_chromosome_condensation import (
    PHASE_STORE_KEY,
    KarrChromosomeCondensationEvolutionStep,
    KarrChromosomeCondensationProcess,
    KarrChromosomeCondensationRequestProcess,
)
from opencell.vivarium.karr_chromosome_segregation import (
    KarrChromosomeSegregationEvolutionStep,
    KarrChromosomeSegregationProcess,
)
from opencell.vivarium.karr_cytokinesis import (
    CYTOKINESIS_PHASE_STORE_KEY,
    KarrCytokinesisEvolutionStep,
    KarrCytokinesisProcess,
    KarrCytokinesisRequestProcess,
)
from opencell.vivarium.karr_dna_damage import KarrDNADamageProcess
from opencell.vivarium.karr_dna_repair import (
    DNA_REPAIR_PHASE_STORE_KEY,
    KarrDNARepairEvolutionStep,
    KarrDNARepairProcess,
)
from opencell.vivarium.karr_dna_supercoiling import (
    DNA_SUPERCOILING_PHASE_STORE_KEY,
    KarrDNASupercoilingEvolutionStep,
    KarrDNASupercoilingProcess,
)
from opencell.vivarium.karr_ftsz_polymerization import (
    FTSZ_PHASE_STORE_KEY,
    KarrFtsZPolymerizationEvolutionStep,
    KarrFtsZPolymerizationRequestProcess,
)
from opencell.vivarium.karr_host_interaction import KarrHostInteractionProcess
from opencell.vivarium.karr_macromolecular_complexation import MacromolecularComplexationProcess
from opencell.vivarium.karr_macromolecular_complexation_stub import (
    MacromolecularComplexationStubProcess,
)
from opencell.vivarium.karr_metabolism import KarrMetabolismProcess
from opencell.vivarium.karr_observability_step import KarrObservabilityStep
from opencell.vivarium.karr_protein_activation import KarrProteinActivationProcess
from opencell.vivarium.karr_protein_decay_light import ProteinDecayLightProcess
from opencell.vivarium.karr_protein_folding import (
    PF_PHASE_STORE_KEY,
    KarrProteinFoldingEvolutionStep,
    KarrProteinFoldingRequestProcess,
)
from opencell.vivarium.karr_protein_modification import (
    PM_PHASE_STORE_KEY,
    KarrProteinModificationEvolutionStep,
    KarrProteinModificationRequestProcess,
)
from opencell.vivarium.karr_protein_processing_i import (
    PP1_PHASE_STORE_KEY,
    KarrProteinProcessingIEvolutionStep,
    KarrProteinProcessingIRequestProcess,
)
from opencell.vivarium.karr_protein_processing_ii import (
    PP2_PHASE_STORE_KEY,
    KarrProteinProcessingIIEvolutionStep,
    KarrProteinProcessingIIProcess,
    KarrProteinProcessingIIRequestProcess,
)
from opencell.vivarium.karr_protein_translocation import KarrProteinTranslocationProcess
from opencell.vivarium.karr_replication import KarrReplicationProcess
from opencell.vivarium.karr_replication_initiation import (
    REP_INIT_PHASE_STORE_KEY,
    KarrReplicationInitiationEvolutionStep,
    KarrReplicationInitiationRequestProcess,
)
from opencell.vivarium.karr_request_calculators import (
    RequestCalculatorD2,
    RequestCalculatorDNADamage,
    RequestCalculatorDNARepair,
    RequestCalculatorDNASupercoiling,
    RequestCalculatorFtsZ,
    RequestCalculatorMetabolism,
    RequestCalculatorPD,
    RequestCalculatorProteinPathway,
    RequestCalculatorPTransloc,
    RequestCalculatorRepInit,
    RequestCalculatorRibAsm,
    RequestCalculatorRNADecay,
    RequestCalculatorRNAPathway,
    RequestCalculatorTranscription,
    RequestCalculatorTranslation,
    RequestCalculatorTRNA,
)
from opencell.vivarium.karr_ribosome_assembly import KarrRibosomeAssemblyProcess
from opencell.vivarium.karr_rna_decay import (
    RNA_DECAY_PHASE_STORE_KEY,
    KarrRNADecayEvolutionStep,
    KarrRNADecayRequestProcess,
)
from opencell.vivarium.karr_rna_modification import (
    RNA_MODIFICATION_PHASE,
    KarrRNAModificationEvolutionStep,
    KarrRNAModificationRequestProcess,
)
from opencell.vivarium.karr_rna_processing import (
    RNA_PROCESSING_PHASE,
    KarrRNAProcessingEvolutionStep,
    KarrRNAProcessingRequestProcess,
)
from opencell.vivarium.karr_terminal_organelle_assembly import (
    KarrTerminalOrganelleAssemblyProcess,
)
from opencell.vivarium.karr_transcription import KarrTranscriptionProcess
from opencell.vivarium.karr_transcription_v2 import KarrTranscriptionV2Process
from opencell.vivarium.karr_transcription_v3 import KarrTranscriptionV3Process
from opencell.vivarium.karr_transcriptional_regulation import (
    KarrTranscriptionalRegulationProcess,
)
from opencell.vivarium.karr_translation import KarrTranslationProcess
from opencell.vivarium.karr_translation_v2 import KarrTranslationV2Process
from opencell.vivarium.karr_translation_v3 import (
    TL_PHASE_STORE_KEY,
    KarrTranslationV3EvolutionStep,
    KarrTranslationV3Process,
)
from opencell.vivarium.karr_trna_aminoacylation import (
    TRNA_PHASE_STORE_KEY,
    KarrTRNAAminoacylationEvolutionStep,
    KarrTRNAAminoacylationProcess,
)
from opencell.vivarium.protein_flat_projection_step import ProteinFlatProjectionStep
from opencell.vivarium.protein_state import (
    MIGRATED_WIDS,
    initial_compartment_counts,
    load_mature_seed_from_canonical_fixture,
)

# Builders below spell the leaf key as a literal string (not this imported
# name) so a static AST scan of this module can find the constant directly
# inside each builder's function body (see
# tests/vivarium/test_shared_chromosome_state_stage_ab.py::
# test_stage_ab_composite_builders_initial_state_chromosome_rand_stream).
# This assertion guards against the literal ever drifting from the
# authoritative module constant.
assert CHROMOSOME_RAND_STREAM_KEY == "_shared_rand_stream_state"

if TYPE_CHECKING:
    from vivarium.core.engine import Engine


_M1_SUBSTRATE_DEFAULT = 1.0
_KARR_CYTOSOL_COMPARTMENT_0 = 0
_LOGGER = logging.getLogger(__name__)
_TRNA_TRANSLATION_PHASE = "_internal_trna_translation_phase"


def _publish_trna_commit_phase(
    self: KarrTRNAAminoacylationProcess, command: str, args: tuple, kwargs: dict
) -> Any:
    if command == "next_update" and args[0] <= 0:
        return {}
    result = Process.run_command_method(self, command, args, kwargs)
    if command == "next_update":
        # The phase is applied atomically with the actual charging delta.
        result = {
            **result,
            "translation_phase": {"generation": 1, "duration": float(args[0])},
        }
    return result


def _translation_after_trna_command(
    self: KarrTranslationV3Process, command: str, args: tuple, kwargs: dict
) -> Any:
    if command != "next_update":
        return Process.run_command_method(self, command, args, kwargs)
    _, states = args
    phase = states.get("translation_phase", {})
    generation = int(phase.get("generation", 0))
    duration = float(phase.get("duration", 0.0))
    if generation <= self._rna37_completed_generation or duration <= 0:
        return {}
    result = Process.run_command_method(self, command, (duration, states), kwargs)
    self._rna37_completed_generation = generation
    return result


def _configure_trna_translation_boundary(
    trna: KarrTRNAAminoacylationProcess, translation: KarrTranslationV3Process
) -> None:
    phase_schema = {
        "generation": {"_default": 0, "_updater": "accumulate", "_emit": False},
        "duration": {"_default": 0.0, "_updater": "set", "_emit": False},
    }
    trna.merge_overrides({"translation_phase": phase_schema})
    translation.merge_overrides({"translation_phase": phase_schema})
    trna.run_command_method = MethodType(_publish_trna_commit_phase, trna)
    # Retain the actual V3 owner and its public next_update.
    # Gate before dispatch: constructor/repeated Step passes must not invoke it.
    translation.is_step = MethodType(Step.is_step, translation)
    translation.run_command_method = MethodType(_translation_after_trna_command, translation)
    translation._rna37_completed_generation = 0


@lru_cache(maxsize=1)
def _d2_stub_complex_seed_defaults() -> dict[str, float]:
    """Canonical complex seed defaults from the D2 stub fixture snapshot."""
    d2_stub_proc = MacromolecularComplexationStubProcess()
    return {
        wid: float(d2_stub_proc._complex_counts_schema[wid]["_default"])
        for wid in d2_stub_proc.d2_owned_wids
    }


def _seed_required_complex_wids(
    *,
    complex_counts: dict[str, float],
    required_wids: list[str],
) -> None:
    defaults = _d2_stub_complex_seed_defaults()
    for wid in required_wids:
        if wid not in defaults:
            raise KeyError(f"Missing D2-stub complex default for required WID '{wid}'")
        complex_counts.setdefault(wid, float(defaults[wid]))


def _seed_or_verify_count(
    counts: dict[str, float],
    *,
    wid: str,
    value: float,
    store_label: str,
    owner: str = "ChromosomeCondensation",
) -> None:
    """Seed ``wid`` with a source-derived value, or verify an existing duplicate matches it."""
    existing = counts.get(wid)
    if existing is None:
        counts[wid] = float(value)
    elif float(existing) != float(value):
        raise ValueError(
            f"Incompatible duplicate seed for {store_label}['{wid}']: "
            f"existing={float(existing)} vs {owner} source-derived={float(value)}"
        )


def _seeded_chromosome_rand_stream_state(seed: int) -> np.ndarray:
    """Seed-once-at-init shared chromosome RNG leaf value (dec-007 Decision
    3, DC-2/§4.3): ``[seed, mcg_state]`` for a freshly-constructed
    ``ChromosomeStateRandStream(seed)``, as an int64 shape-``(2,)`` array.
    Composite builders call this exactly once, at initial-state
    construction, to seed ``initial_state['chromosome']
    ['_shared_rand_stream_state']`` -- the ONLY place production is
    permitted to seed an absent key (``next_update`` never reseeds)."""
    stream = ChromosomeStateRandStream(int(seed))
    state = stream.get_state()
    return np.array([state["seed"], state["mcg_state"]], dtype=np.int64)


class _CallableInitialStateDict(dict):
    """A plain ``dict`` that is ALSO callable, delegating the call to a
    captured bound method.

    ``vivarium.core.composer.Composite.initial_state`` is a METHOD (not an
    attribute) that merges the composite's ``state`` with any override
    passed in and fills in schema defaults
    (``tests/vivarium/test_karr_protein_modification.py``'s
    ``test_chassis_seeded_mg109_complex_enzyme_drives_mg109_only_targets``
    calls it exactly this way: ``composite.initial_state()``). The Stage
    A+B contract additionally requires ``getattr(chassis, "initial_state",
    None)`` to be a plain ``dict`` (so callers can read
    ``chassis.initial_state["chromosome"][...]`` directly without calling
    it, matching the ``Engine``-returning builders' plain-dict
    ``.initial_state`` attribute). Both are satisfied simultaneously by
    installing one of these in place of the bound method: attribute access
    sees a real ``dict`` (this object IS one), while calling it
    (``chassis.initial_state()``) forwards verbatim to the ORIGINAL bound
    method, so every pre-existing call site keeps its exact prior
    behavior."""

    def __init__(self, data: dict[str, Any], bound_method: Any) -> None:
        super().__init__(data)
        self._bound_method = bound_method

    def __call__(self, *args: Any, **kwargs: Any) -> Any:
        return self._bound_method(*args, **kwargs)


class _StateDictWithGetValue(dict):
    """A ``dict`` exposing ``get_value()`` for Engine/Composite state parity."""

    def get_value(self) -> dict[str, Any]:
        return self


def _seed_translation_lifecycle_state(
    m3_proc: KarrTranslationV3Process,
    *,
    protein_counts: dict[str, float],
    complex_counts: dict[str, float],
    rna_modified: dict[str, float],
    rna_aminoacylated: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Seed synchronized Translation free/bound enzymes, mature mRNAs/tRNAs, and slots.

    Preserves row-400 mature RIBOSOME_70S (``complex.counts``) distinct from
    row-802 bound RIBOSOME_70S (``complex.bound_counts``).
    """
    tl_seed = m3_proc.fixture_initial_state()
    for wid, count in tl_seed["protein_counts"].items():
        protein_counts.setdefault(wid, float(count))
    for wid, count in tl_seed["complex_counts"].items():
        if wid == "RIBOSOME_70S":
            complex_counts[wid] = float(count)
        else:
            complex_counts.setdefault(wid, float(count))
    for wid, count in tl_seed["rna_modified_counts"].items():
        if float(rna_modified.get(wid, 0.0)) == 0.0:
            rna_modified[wid] = float(count)
    if rna_aminoacylated is not None:
        for wid, count in tl_seed["rna_aminoacylated_counts"].items():
            rna_aminoacylated.setdefault(wid, float(count))
    return {
        "protein_bound_counts": dict(tl_seed["protein_bound_counts"]),
        "complex_bound_counts": dict(tl_seed["complex_bound_counts"]),
        "rna_bound_counts": dict(tl_seed["rna_bound_counts"]),
        "ribosome": tl_seed["ribosome"],
        "polypeptide": tl_seed["polypeptide"],
    }


def _seed_condensation_enzyme_state(
    *,
    complex_counts: dict[str, float],
    bound_enzymes: dict[str, float],
    condensation_proc: KarrChromosomeCondensationProcess,
) -> None:
    """Seed ChromosomeCondensation's free/bound SMC state from its fixture and trace anchor."""
    _seed_or_verify_count(
        complex_counts,
        wid=condensation_proc.smc_wid,
        value=float(condensation_proc._fixture_enzyme_smc),
        store_label="complex.counts",
    )
    _seed_or_verify_count(
        complex_counts,
        wid=condensation_proc.smc_adp_wid,
        value=float(condensation_proc._fixture_enzyme_smc_adp),
        store_label="complex.counts",
    )
    _seed_or_verify_count(
        bound_enzymes,
        wid=condensation_proc.smc_adp_wid,
        value=float(condensation_proc.trace_anchor_bound),
        store_label="boundEnzymes",
    )


def _seed_cytokinesis_shared_state(
    *,
    initial_state: dict[str, Any],
    cytokinesis_proc: KarrCytokinesisProcess,
) -> None:
    """Seed shared geometry, ftsZRing, complex.counts, and boundEnzymes for Cytokinesis."""
    geometry = initial_state.setdefault("geometry", {})
    geometry["width"] = float(cytokinesis_proc.initial_width)
    geometry["pinchedDiameter"] = float(cytokinesis_proc.initial_pinched_diameter)
    geometry["pinched"] = bool(cytokinesis_proc.initial_pinched_diameter <= 0.0)

    initial_state["ftsZRing"] = {
        "numEdges": int(
            cytokinesis_proc.calc_num_edges(
                pinched_diameter=cytokinesis_proc.initial_pinched_diameter,
                filament_length_nm=cytokinesis_proc.default_filament_length_nm,
            )
        ),
        "numEdgesOneStraight": int(cytokinesis_proc.initial_num_edges_one_straight),
        "numEdgesTwoStraight": int(cytokinesis_proc.initial_num_edges_two_straight),
        "numEdgesTwoBent": int(cytokinesis_proc.initial_num_edges_two_bent),
        "numResidualBent": int(cytokinesis_proc.initial_num_residual_bent),
        "numFtsZSubunitsPerFilament": int(cytokinesis_proc.num_ftsz_subunits_per_filament),
        "filamentLengthInNm": float(cytokinesis_proc.default_filament_length_nm),
    }

    complex_counts = initial_state.setdefault("complex", {}).setdefault("counts", {})
    bound_enzymes = initial_state.setdefault("boundEnzymes", {})
    for wid, count in cytokinesis_proc.initial_enzyme_counts_by_wid.items():
        _seed_or_verify_count(
            complex_counts,
            wid=wid,
            value=float(count),
            store_label="complex.counts",
            owner="Cytokinesis",
        )
    for wid, count in cytokinesis_proc.initial_bound_enzyme_counts_by_wid.items():
        _seed_or_verify_count(
            bound_enzymes,
            wid=wid,
            value=float(count),
            store_label="boundEnzymes",
            owner="Cytokinesis",
        )
    initial_state[CYTOKINESIS_PHASE_STORE_KEY] = {"request_ready": False}


def _load_karr_initial_substrate_counts(
    m1_model: km.KarrMetabolismModel,
) -> dict[str, float]:
    """Map Karr's 585 substrate IDs to cytosol counts from the dynamics snapshot."""
    dyn = cfb.load_default_dynamics()
    sub_ids = [str(wid) for wid in m1_model.raw["ids"]["substrate_wcm_585"]]
    if dyn.substrates_snapshot.shape[0] != len(sub_ids):
        raise ValueError(
            "Karr dynamics substrate snapshot row count "
            f"{dyn.substrates_snapshot.shape[0]} != substrate ID count {len(sub_ids)}"
        )
    return {
        sid: float(dyn.substrates_snapshot[idx, _KARR_CYTOSOL_COMPARTMENT_0])
        for idx, sid in enumerate(sub_ids)
    }


def _load_karr_initial_substrate_compartments(
    m1_model: km.KarrMetabolismModel,
) -> dict[str, dict[str, float]]:
    """Map Karr's 585 substrates to canonical 6-compartment counts ``(c,d,e,m,tc,tm)``."""
    from opencell.m1.karr_metabolism_writeback import CYTOSOL, EXTRACELLULAR, MEMBRANE

    dyn = cfb.load_default_dynamics()
    sub_ids = [str(wid) for wid in m1_model.raw["ids"]["substrate_wcm_585"]]
    if dyn.substrates_snapshot.shape[0] != len(sub_ids):
        raise ValueError(
            "Karr dynamics substrate snapshot row count "
            f"{dyn.substrates_snapshot.shape[0]} != substrate ID count {len(sub_ids)}"
        )
    return {
        sid: {
            "c": float(dyn.substrates_snapshot[idx, CYTOSOL]),
            "d": 0.0,
            "e": float(dyn.substrates_snapshot[idx, EXTRACELLULAR]),
            "m": float(dyn.substrates_snapshot[idx, MEMBRANE]),
            "tc": 0.0,
            "tm": 0.0,
        }
        for idx, sid in enumerate(sub_ids)
    }


def _karr_process_eval_order(
    process_keys: list[str],
    rng: np.random.Generator,
    *,
    trna_key: str = "karr_trna_aminoacylation",
    translation_key: str = "karr_translation",
) -> list[str]:
    """Sample Karr's seeded ``randperm`` process order (``Simulation/evolveState.m:48-57``)
    subject to ``idx(tRNAAminoacylation) < idx(Translation)``.
    """
    keys = list(process_keys)
    n = len(keys)
    if n <= 1:
        return keys
    has_constraint = (trna_key in keys) and (translation_key in keys)
    while True:
        perm = rng.permutation(n)
        ordered = [keys[int(i)] for i in perm]
        if not has_constraint or ordered.index(trna_key) < ordered.index(translation_key):
            return ordered


@lru_cache(maxsize=1)
def _d2_stub_complex_defaults() -> dict[str, float]:
    seed_proc = MacromolecularComplexationStubProcess()
    return {
        wid: float(schema["_default"])
        for wid, schema in seed_proc._complex_counts_schema.items()
    }


def _seeded_complex_counts_for_wids(wids: set[str]) -> dict[str, float]:
    if not wids:
        return {}
    defaults = _d2_stub_complex_defaults()
    missing = sorted(wid for wid in wids if wid not in defaults)
    if missing:
        joined = ", ".join(missing)
        raise KeyError(f"Missing D2 complex-count seed defaults for WIDs: {joined}")
    return {wid: defaults[wid] for wid in sorted(wids)}


def _load_d2_mature_complex_counts_snapshot() -> dict[str, float]:
    """Load canonical mature complex counts from the D2 stub snapshot path."""
    d2_stub = MacromolecularComplexationStubProcess({})
    return {
        wid: float(d2_stub._complex_counts_schema[wid]["_default"]) for wid in d2_stub.d2_owned_wids
    }


def _seed_protein_activation_shared_state(
    initial_state: dict[str, Any],
    process: KarrProteinActivationProcess,
) -> None:
    canonical = process.canonical_state()
    for store_name in ("protein", "complex"):
        target_store = initial_state.setdefault(store_name, {})
        source_store = canonical[store_name]
        target_store.setdefault("counts", {}).update(source_store["counts"])
        for branch_name, branch_state in source_store.items():
            if branch_name == "counts":
                continue
            if branch_name == "activity":
                target_store.setdefault("activity", {}).update(branch_state)
            else:
                target_store[branch_name] = deepcopy(branch_state)
    initial_state["stimuli"] = dict(canonical["stimuli"])
    initial_state["geometry"] = dict(canonical["geometry"])


def _new_protein_flat_projection_steps() -> tuple[ProteinFlatProjectionStep, ProteinFlatProjectionStep]:
    """Construct the Stage-1a `protein_flat_projection_pre`/`_post` Step
    instances (design D5). `pre` is registered with an empty `flow` entry
    (layer 0); `post` is registered with a `flow` entry depending on every
    AUTH-W Step present in the calling builder. Behavior-neutral: with
    `opencell.vivarium.protein_state.MIGRATED_WIDS` empty in Stage 1a,
    neither instance reads or writes any leaf (see
    `protein_flat_projection_step.py`).
    """
    pre_step = ProteinFlatProjectionStep({})
    pre_step.name = "protein_flat_projection_pre"
    post_step = ProteinFlatProjectionStep({})
    post_step.name = "protein_flat_projection_post"
    return pre_step, post_step


CHASSIS_V6_EXPECTED_PROCESS_KEYS: tuple[str, ...] = (
    "karr_replication",
    "karr_replication_initiation",
    "karr_dna_supercoiling",
    "karr_chromosome_condensation",
    "karr_chromosome_segregation",
    "karr_dna_damage",
    "karr_dna_repair",
    "karr_ftsz_polymerization",
    "karr_cytokinesis",
    "karr_terminal_organelle_assembly",
    "karr_cell_cycle_coordinator",
    "karr_host_interaction",
    "karr_rna_decay",
    "karr_rna_processing",
    "karr_rna_modification",
    "karr_trna_aminoacylation",
    "karr_ribosome_assembly",
    "karr_protein_processing_i",
    "karr_protein_processing_ii",
    "karr_protein_folding",
    "karr_protein_modification",
    "karr_protein_translocation",
    "karr_protein_activation",
    "karr_protein_decay_light",
    "karr_macromolecular_complexation",
    "karr_metabolism",
    "karr_transcription",
    "karr_translation",
    "karr_transcriptional_regulation",
)

CHASSIS_V6_RUNTIME_IDENTITY_EXPECTED_CLASSES: dict[str, type[Any]] = {
    # Composition L0 currently flags only these runtime identity promotions.
    "karr_transcription": KarrTranscriptionV3Process,
    "karr_translation": KarrTranslationV3Process,
}
CHASSIS_V6_RUNTIME_IDENTITY_EXPECTED_CLASS_QUALNAMES: dict[str, str] = {
    key: cls.__qualname__ for key, cls in CHASSIS_V6_RUNTIME_IDENTITY_EXPECTED_CLASSES.items()
}
CHASSIS_V6_RUNTIME_IDENTITY_LEGACY_KEYS: tuple[str, ...] = (
    "karr_transcription_v3",
    "karr_translation_v3",
)
_TRANSLATION_FIXTURE_NPZ_PATH = (
    Path(__file__).resolve().parents[2] / "data" / "karr_fixtures" / "per_process" / "Translation.npz"
)
_TRANSLATION_FIXTURE_MONOMERS_KEY = "fixture__monomers"


def _resolve_process_map(chassis: Any) -> Mapping[str, Any]:
    if isinstance(chassis, Mapping):
        maybe_processes = chassis.get("processes")
        if isinstance(maybe_processes, Mapping):
            return maybe_processes
        return chassis
    maybe_processes = getattr(chassis, "processes", None)
    if isinstance(maybe_processes, Mapping):
        return maybe_processes
    raise TypeError(
        "Expected a chassis/composite with a process mapping (mapping['processes'] or .processes)."
    )


def assert_chassis_runtime_identity(chassis: Any) -> None:
    """Fail fast when v6 TX/TL runtime classes drift from the audited v3 bindings."""
    process_map = _resolve_process_map(chassis)
    failures: list[str] = []

    for key, expected_cls in CHASSIS_V6_RUNTIME_IDENTITY_EXPECTED_CLASSES.items():
        proc = process_map.get(key)
        if proc is None:
            failures.append(f"missing process key '{key}'")
            continue
        observed_cls = proc.__class__
        if observed_cls is not expected_cls:
            expected_class_path = f"{expected_cls.__module__}.{expected_cls.__qualname__}"
            observed_class_path = f"{observed_cls.__module__}.{observed_cls.__qualname__}"
            failures.append(
                f"{key}: expected class {expected_class_path}, observed {observed_class_path}"
            )

    for legacy_key in CHASSIS_V6_RUNTIME_IDENTITY_LEGACY_KEYS:
        if legacy_key in process_map:
            failures.append(f"legacy process key '{legacy_key}' should not exist in v6 runtime map")

    if failures:
        raise AssertionError(
            "Chassis runtime identity guardrail failed:\n - " + "\n - ".join(failures)
        )


def _load_translation_fixture_monomers() -> np.ndarray:
    if not _TRANSLATION_FIXTURE_NPZ_PATH.exists():
        raise FileNotFoundError(f"Translation fixture companion NPZ not found: {_TRANSLATION_FIXTURE_NPZ_PATH}")
    with np.load(_TRANSLATION_FIXTURE_NPZ_PATH, allow_pickle=False) as payload:
        if _TRANSLATION_FIXTURE_MONOMERS_KEY not in payload:
            raise KeyError(
                f"Missing '{_TRANSLATION_FIXTURE_MONOMERS_KEY}' in {_TRANSLATION_FIXTURE_NPZ_PATH}"
            )
        return np.asarray(payload[_TRANSLATION_FIXTURE_MONOMERS_KEY], dtype=float).reshape(-1)


def compute_baseline_demand_per_s(
    m2_model: tx.KarrTranscriptionModel,
    m3_model: tl.KarrTranslationModel,
    *,
    condition: int = 1,
) -> dict[str, float]:
    """Build the {sid: rate_per_s} map used by M1's pool-replenishment
    source term.

    Combines un-throttled M2 NTP demand (4 keys) and un-throttled M3
    per-AA demand (20 keys) at ``synth_scale=1.0``.  This is the rate
    at which M1 must produce each demand-side substrate to keep the
    Karr-snapshot pool flat under the actual M2/M3 models attached to
    the composer (so e.g. ``condition`` and custom models propagate).
    """
    ntp = tx.ntp_consumption_per_s(
        tx.calibrated_chassis_model(m2_model),
        condition=condition,
    )
    aa = tl.aa_consumption_per_s(m3_model)
    out: dict[str, float] = {s: float(ntp[s]) for s in ("ATP", "CTP", "GTP", "UTP")}
    for a in m3_model.aa_wcm_ids:
        out[a] = float(aa[a])
    return out


def build_karr_m1_m2_engine(
    *,
    m1_model: km.KarrMetabolismModel | None = None,
    m2_model: tx.KarrTranscriptionModel | None = None,
    time_step_s: float = 1.0,
    emit_step_s: float | None = None,
    condition: int = 1,
) -> Engine:
    """Build a Vivarium Engine running M1 and M2 in lockstep (1s tick)."""
    from vivarium.core.engine import Engine

    if m1_model is None:
        m1_model = km.load_default()
    if m2_model is None:
        m2_model = tx.load_default()

    m1_proc = KarrMetabolismProcess(
        {
            "model": m1_model,
            "time_step": time_step_s,
        }
    )
    m2_proc = KarrTranscriptionProcess(
        {
            "model": m2_model,
            "time_step": time_step_s,
            "condition": condition,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
        }
    )

    rxn_ids = m1_model.rxn_wcm_ids_645
    sub_ids = m1_model.raw["ids"]["substrate_wcm_585"]
    rna_init = {
        g: float(m2_model.counts_mature[i, condition]) for i, g in enumerate(m2_model.gene_wcm_ids)
    }

    engine = Engine(
        processes={"m1_karr": m1_proc, "m2_karr": m2_proc},
        topology={
            "m1_karr": {
                "metabolic_reaction": ("metabolic_reaction",),
                "substrates": ("substrates",),
            },
            "m2_karr": {
                "rna": ("rna",),
                "substrates": ("substrates",),
            },
        },
        initial_state={
            "metabolic_reaction": {
                "fluxs": {rid: float(m1_model.fluxs_stored[i]) for i, rid in enumerate(rxn_ids)},
                "growth_per_s": float(m1_model.stored_runtime["growth_per_s"]),
                "growth_per_h": float(m1_model.stored_runtime["growth_per_h"]),
            },
            "substrates": {sid: _M1_SUBSTRATE_DEFAULT for sid in sub_ids},
            "rna": {"counts": rna_init},
        },
        emit_step=emit_step_s or time_step_s,
    )
    return engine


def build_karr_m1_m2_m3_engine(
    *,
    m1_model: km.KarrMetabolismModel | None = None,
    m2_model: tx.KarrTranscriptionModel | None = None,
    m3_model: tl.KarrTranslationModel | None = None,
    time_step_s: float = 1.0,
    emit_step_s: float | None = None,
    condition: int = 1,
    dynamic_bounds: bool = False,
    enable_throttle: bool = False,
    enable_pool_replenishment: bool = False,
) -> Engine:
    """Build a Vivarium Engine running M1, M2 AND M3 in lockstep (1s tick).

    ``dynamic_bounds=True`` enables Phase B M1 dynamic-bounds mode:
    M1 reads M2/M3 NTP/AA demand from the shared ``substrates`` store
    into a private compartmented state, recomputes flux bounds via
    Karr's ``calcFluxBounds`` (rules 1-5) every tick, and emits a
    ``m1_dynamic_diagnostics`` port.

    ``enable_throttle=True`` (Phase C.3) wires the read side of the
    closed loop: M1 publishes its 24 demand-side cytosol pools into a
    shared ``m1_pools`` store every tick, and M2/M3 read it to clamp
    their analytical-integrator synthesis scale ``f`` to the per-tick
    pool head-room.  Requires ``dynamic_bounds=True``.  Default off
    keeps the 528-test baseline trajectory unchanged.

    ``enable_pool_replenishment=True`` (Phase C.4) closes the chassis
    loop: at the end of every tick M1 adds a calibrated source term
    (un-throttled M2/M3 demand at this composer's ``condition`` /
    models) to its internal cytosol slice.  Under f=1 drain == replenish
    so pools stay at Karr's snapshot SS; under throttle-induced
    starvation pools recover and the throttle eventually unfreezes.
    Requires ``dynamic_bounds=True``.  Default off keeps the prior
    pure-drain semantics intact.
    """
    from vivarium.core.engine import Engine

    if enable_throttle and not dynamic_bounds:
        raise ValueError(
            "enable_throttle=True requires dynamic_bounds=True "
            "(throttle reads m1_pools which only M1 dynamic mode publishes)"
        )
    if enable_pool_replenishment and not dynamic_bounds:
        raise ValueError("enable_pool_replenishment=True requires dynamic_bounds=True")

    if m1_model is None:
        m1_model = km.load_default()
    if m2_model is None:
        m2_model = tx.load_default()
    if m3_model is None:
        m3_model = tl.load_default()

    baseline_demand: dict[str, float] | None = None
    if enable_pool_replenishment:
        baseline_demand = compute_baseline_demand_per_s(
            m2_model,
            m3_model,
            condition=condition,
        )

    m1_proc = KarrMetabolismProcess(
        {
            "model": m1_model,
            "time_step": time_step_s,
            "dynamic_bounds": dynamic_bounds,
            "enable_pool_replenishment": enable_pool_replenishment,
            "baseline_demand_per_s": baseline_demand,
        }
    )
    m2_proc = KarrTranscriptionProcess(
        {
            "model": m2_model,
            "time_step": time_step_s,
            "condition": condition,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
            "enable_throttle": enable_throttle,
        }
    )
    m3_proc = KarrTranslationProcess(
        {
            "model": m3_model,
            "time_step": time_step_s,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
            "enable_throttle": enable_throttle,
        }
    )
    d2_proc = MacromolecularComplexationStubProcess()

    rxn_ids = m1_model.rxn_wcm_ids_645
    sub_ids = m1_model.raw["ids"]["substrate_wcm_585"]
    rna_init = {
        g: float(m2_model.counts_mature[i, condition]) for i, g in enumerate(m2_model.gene_wcm_ids)
    }
    prot_init = {
        p: float(m3_model.counts_mature[i]) for i, p in enumerate(m3_model.protein_wcm_ids)
    }

    initial_substrates: dict[str, float] = {sid: _M1_SUBSTRATE_DEFAULT for sid in sub_ids}
    # M3 now writes per-AA deltas using IDs that are already in M1's 585
    # substrate vocabulary; no extra placeholder key required.

    m1_topo = {
        "metabolic_reaction": ("metabolic_reaction",),
        "substrates": ("substrates",),
    }
    m2_topo: dict[str, tuple[str, ...]] = {
        "rna": ("rna",),
        "substrates": ("substrates",),
    }
    m3_topo: dict[str, tuple[str, ...]] = {
        "protein": ("protein",),
        "substrates": ("substrates",),
    }
    d2_topo: dict[str, tuple[str, ...]] = {
        "complex": ("complex",),
    }
    if dynamic_bounds:
        m1_topo["m1_dynamic_diagnostics"] = ("m1_dynamic_diagnostics",)
        m1_topo["m1_pools"] = ("m1_pools",)
    if enable_throttle:
        m2_topo["m1_pools"] = ("m1_pools",)
        m3_topo["m1_pools"] = ("m1_pools",)

    initial_state: dict[str, Any] = {
        "metabolic_reaction": {
            "fluxs": {rid: float(m1_model.fluxs_stored[i]) for i, rid in enumerate(rxn_ids)},
            "growth_per_s": float(m1_model.stored_runtime["growth_per_s"]),
            "growth_per_h": float(m1_model.stored_runtime["growth_per_h"]),
        },
        "substrates": initial_substrates,
        "rna": {"counts": rna_init},
        "protein": {"counts": prot_init},
        "complex": {
            "counts": {
                wid: float(d2_proc._complex_counts_schema[wid]["_default"])
                for wid in d2_proc.d2_owned_wids
            },
        },
    }
    if dynamic_bounds:
        initial_state["m1_dynamic_diagnostics"] = {k: 0.0 for k in m1_proc._diagnostics_schema()}
        from opencell.vivarium.karr_metabolism import _CYTOSOL_COMPARTMENT_0

        initial_state["m1_pools"] = {
            sid: float(m1_proc._sub_state[idx, _CYTOSOL_COMPARTMENT_0])
            for sid, idx in m1_proc._demand_idx_pairs
        }

    engine = Engine(
        processes={
            "m1_karr": m1_proc,
            "m2_karr": m2_proc,
            "m3_karr": m3_proc,
            "d2_stub": d2_proc,
        },
        topology={
            "m1_karr": m1_topo,
            "m2_karr": m2_topo,
            "m3_karr": m3_topo,
            "d2_stub": d2_topo,
        },
        initial_state=initial_state,
        emit_step=emit_step_s or time_step_s,
    )
    return engine


def build_karr_chassis_v2(
    *,
    m1_model: km.KarrMetabolismModel | None = None,
    m2_model: tx.KarrTranscriptionModel | None = None,
    m3_model: tl.KarrTranslationModel | None = None,
    m2_mechanism_inputs: tx_v2.MechanismInputs | None = None,
    m3_mechanism_inputs: tl_v2.RibosomeMechanismInputs | None = None,
    time_step_s: float = 1.0,
    emit_step_s: float | None = None,
    condition: int = 1,
    dynamic_bounds: bool = False,
    enable_pool_replenishment: bool = False,
) -> Engine:
    """Build the A3 v2 chassis (M1 + M2v2 + M3v2 + d2-stub).

    Use this builder for forward-modeling work where M2/M3 should be
    mechanism-driven and read ``complex.counts`` every tick. Keep using
    :func:`build_karr_m1_m2_m3_engine` for legacy regression tests that
    still target v1 prescribed-rate behavior.
    """
    from vivarium.core.engine import Engine

    if enable_pool_replenishment and not dynamic_bounds:
        raise ValueError("enable_pool_replenishment=True requires dynamic_bounds=True")

    if m1_model is None:
        m1_model = km.load_default()
    if m2_model is None:
        m2_model = tx.load_default()
    if m3_model is None:
        m3_model = tl.load_default()
    if m2_mechanism_inputs is None:
        m2_mechanism_inputs = tx_v2.load_default()
    if m3_mechanism_inputs is None:
        m3_mechanism_inputs = tl_v2.load_default()

    baseline_demand: dict[str, float] | None = None
    if enable_pool_replenishment:
        baseline_demand = compute_baseline_demand_per_s(
            m2_model,
            m3_model,
            condition=condition,
        )

    m1_proc = KarrMetabolismProcess(
        {
            "model": m1_model,
            "time_step": time_step_s,
            "dynamic_bounds": dynamic_bounds,
            "enable_pool_replenishment": enable_pool_replenishment,
            "baseline_demand_per_s": baseline_demand,
        }
    )
    m2_proc = KarrTranscriptionV2Process(
        {
            "kinetics_model": tx.calibrated_chassis_model(m2_model),
            "mechanism_inputs": m2_mechanism_inputs,
            "time_step": time_step_s,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
        }
    )
    m3_proc = KarrTranslationV2Process(
        {
            "kinetics_model": m3_model,
            "mechanism_inputs": m3_mechanism_inputs,
            "time_step": time_step_s,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
        }
    )
    d2_proc = MacromolecularComplexationStubProcess()

    rxn_ids = m1_model.rxn_wcm_ids_645
    sub_ids = m1_model.raw["ids"]["substrate_wcm_585"]
    rna_init = {
        g: float(m2_model.counts_mature[i, condition]) for i, g in enumerate(m2_model.gene_wcm_ids)
    }
    prot_init = {
        p: float(m3_model.counts_mature[i]) for i, p in enumerate(m3_model.protein_wcm_ids)
    }

    initial_substrates: dict[str, float] = {sid: _M1_SUBSTRATE_DEFAULT for sid in sub_ids}
    complex_counts: dict[str, float] = {
        wid: float(d2_proc._complex_counts_schema[wid]["_default"]) for wid in d2_proc.d2_owned_wids
    }
    if "RIBOSOME_70S" not in complex_counts:
        complex_counts["RIBOSOME_70S"] = float(m3_mechanism_inputs.n_active_ribosomes)

    m1_topo = {
        "metabolic_reaction": ("metabolic_reaction",),
        "substrates": ("substrates",),
    }
    m2_topo: dict[str, tuple[str, ...]] = {
        "rna": ("rna",),
        "substrates": ("substrates",),
        "complex": ("complex",),
    }
    m3_topo: dict[str, tuple[str, ...]] = {
        "protein": ("protein",),
        "substrates": ("substrates",),
        "complex": ("complex",),
    }
    d2_topo: dict[str, tuple[str, ...]] = {
        "complex": ("complex",),
    }
    if dynamic_bounds:
        m1_topo["m1_dynamic_diagnostics"] = ("m1_dynamic_diagnostics",)
        m1_topo["m1_pools"] = ("m1_pools",)

    initial_state: dict[str, Any] = {
        "metabolic_reaction": {
            "fluxs": {rid: float(m1_model.fluxs_stored[i]) for i, rid in enumerate(rxn_ids)},
            "growth_per_s": float(m1_model.stored_runtime["growth_per_s"]),
            "growth_per_h": float(m1_model.stored_runtime["growth_per_h"]),
        },
        "substrates": initial_substrates,
        "rna": {"counts": rna_init},
        "protein": {"counts": prot_init},
        "complex": {"counts": complex_counts},
    }
    if dynamic_bounds:
        initial_state["m1_dynamic_diagnostics"] = {k: 0.0 for k in m1_proc._diagnostics_schema()}
        from opencell.vivarium.karr_metabolism import _CYTOSOL_COMPARTMENT_0

        initial_state["m1_pools"] = {
            sid: float(m1_proc._sub_state[idx, _CYTOSOL_COMPARTMENT_0])
            for sid, idx in m1_proc._demand_idx_pairs
        }

    engine = Engine(
        processes={
            "m1_karr": m1_proc,
            "m2_karr": m2_proc,
            "m3_karr": m3_proc,
            "d2_stub": d2_proc,
        },
        topology={
            "m1_karr": m1_topo,
            "m2_karr": m2_topo,
            "m3_karr": m3_topo,
            "d2_stub": d2_topo,
        },
        initial_state=initial_state,
        emit_step=emit_step_s or time_step_s,
    )
    return engine


def build_karr_chassis_v3(
    m1_model: km.KarrMetabolismModel | None = None,
    m2_model: tx.KarrTranscriptionModel | None = None,
    m3_model: tl.KarrTranslationModel | None = None,
    *,
    m2_mechanism_inputs: tx_v2.MechanismInputs | None = None,
    m3_mechanism_inputs: tl_v2.RibosomeMechanismInputs | None = None,
    time_step_s: float = 1.0,
    emit_step_s: float | None = None,
    condition: int = 1,
    dynamic_bounds: bool = False,
    enable_pool_replenishment: bool = False,
) -> Engine:
    """Build the A3 v3 chassis (M1 + M2v3 + M3v3 + D2-real + PD-light).

    v3 differences from v2:
      - M2/M3 wrappers are delta-emitting accumulate writers (v3 wrappers)
      - D2-stub is replaced with real D.2 complexation
      - ProteinDecay-light closes the complex ratchet
      - RequestCalculator steps + KarrAllocationStep wire Karr-style requests
    """
    from vivarium.core.engine import Engine

    if enable_pool_replenishment and not dynamic_bounds:
        raise ValueError("enable_pool_replenishment=True requires dynamic_bounds=True")

    if m1_model is None:
        m1_model = km.load_default()
    if m2_model is None:
        m2_model = tx.load_default()
    if m3_model is None:
        m3_model = tl.load_default()
    if m2_mechanism_inputs is None:
        m2_mechanism_inputs = tx_v2.load_default()
    if m3_mechanism_inputs is None:
        m3_mechanism_inputs = tl_v2.load_default()

    baseline_demand: dict[str, float] | None = None
    if enable_pool_replenishment:
        baseline_demand = compute_baseline_demand_per_s(
            m2_model,
            m3_model,
            condition=condition,
        )

    m1_proc = KarrMetabolismProcess(
        {
            "model": m1_model,
            "time_step": time_step_s,
            "dynamic_bounds": dynamic_bounds,
            "use_allocator_budget": True,
            "enable_pool_replenishment": enable_pool_replenishment,
            "baseline_demand_per_s": baseline_demand,
        }
    )
    m2_proc = KarrTranscriptionV3Process(
        {
            "kinetics_model": tx.calibrated_chassis_model(m2_model),
            "mechanism_inputs": m2_mechanism_inputs,
            "time_step": time_step_s,
            "use_allocator_budget": True,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
        }
    )
    m3_proc = KarrTranslationV3Process(
        {
            "kinetics_model": m3_model,
            "mechanism_inputs": m3_mechanism_inputs,
            "time_step": time_step_s,
            "use_allocator_budget": True,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
        }
    )
    d2_proc = MacromolecularComplexationProcess({"time_step": time_step_s})
    decay_proc = ProteinDecayLightProcess({"time_step": time_step_s})
    p_trans_proc = KarrProteinTranslocationProcess({"time_step": time_step_s})

    allocation_substrates = sorted(
        set(m1_model.raw["ids"]["substrate_wcm_585"])
        | set(m1_proc.allocation_substrate_wids)
        | set(m2_proc.allocation_substrate_wids)
        | set(m3_proc.allocation_substrate_wids)
        | set(d2_proc.substrate_wids)
        | set(decay_proc.substrate_wids)
        | set(p_trans_proc.allocation_substrate_wids)
    )
    consumer_processes: list[tuple[str, list[str]]] = [
        (m2_proc.name, list(m2_proc.allocation_substrate_wids)),
        (m3_proc.name, list(m3_proc.allocation_substrate_wids)),
        ("karr_macromolecular_complexation", list(d2_proc.substrate_wids)),
        ("karr_protein_decay_light", list(decay_proc.allocation_substrate_wids)),
        (p_trans_proc.name, list(p_trans_proc.allocation_substrate_wids)),
    ]
    if m1_proc.allocation_substrate_wids:
        consumer_processes.insert(0, (m1_proc.name, list(m1_proc.allocation_substrate_wids)))
    allocation_step = KarrAllocationStep(
        {
            "consumer_processes": consumer_processes,
            "substrate_wids": allocation_substrates,
        }
    )
    req_d2 = RequestCalculatorD2({"d2_real_proc": d2_proc})
    req_pd = RequestCalculatorPD({"pd_light_proc": decay_proc})
    req_metabolism = RequestCalculatorMetabolism({"metabolism_proc": m1_proc})
    req_transcription = RequestCalculatorTranscription({"transcription_proc": m2_proc})
    req_translation = RequestCalculatorTranslation({"translation_proc": m3_proc})
    req_protein_translocation = RequestCalculatorPTransloc(
        {"protein_translocation_proc": p_trans_proc}
    )
    protein_flat_projection_pre, protein_flat_projection_post = (
        _new_protein_flat_projection_steps()
    )

    rxn_ids = m1_model.rxn_wcm_ids_645
    m1_sub_ids = [str(wid) for wid in m1_model.raw["ids"]["substrate_wcm_585"]]
    rna_init = {
        g: float(m2_model.counts_mature[i, condition]) for i, g in enumerate(m2_model.gene_wcm_ids)
    }
    prot_init = {
        p: float(m3_model.counts_mature[i]) for i, p in enumerate(m3_model.protein_wcm_ids)
    }

    initial_substrates: dict[str, float] = {sid: 0.0 for sid in allocation_substrates}
    for sid in m1_sub_ids:
        initial_substrates[sid] = _M1_SUBSTRATE_DEFAULT
    # Seed D.2's free-monomer substrate pool from M3's mature monomer snapshot.
    for wid, cnt in prot_init.items():
        if wid in initial_substrates:
            initial_substrates[wid] = max(initial_substrates[wid], cnt)
    for wid, cnt in rna_init.items():
        if wid in initial_substrates:
            initial_substrates[wid] = max(initial_substrates[wid], cnt)

    complex_counts = {
        "RNA_POLYMERASE": float(m2_mechanism_inputs.n_active_rnap),
    }
    rna_modified_v3: dict[str, float] = {}
    rna_aa_v3: dict[str, float] = {}
    tl_lifecycle_v3 = _seed_translation_lifecycle_state(
        m3_proc,
        protein_counts=prot_init,
        complex_counts=complex_counts,
        rna_modified=rna_modified_v3,
        rna_aminoacylated=rna_aa_v3,
    )

    m1_topo = {
        "metabolic_reaction": ("metabolic_reaction",),
        "substrates": ("substrates",),
        "substrates_allocated": ("substrates_allocated",),
    }
    if dynamic_bounds:
        m1_topo["m1_dynamic_diagnostics"] = ("m1_dynamic_diagnostics",)
        m1_topo["m1_pools"] = ("m1_pools",)

    topology: dict[str, dict[str, tuple[str, ...]]] = {
        "karr_metabolism": m1_topo,
        "karr_transcription_v3": {
            "rna": ("rna",),
            "substrates": ("substrates",),
            "complex": ("complex",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_translation_v3": {
            "protein": ("protein",),
            "substrates": ("substrates",),
            "complex": ("complex",),
            "rna": ("rna",),
            "ribosome": ("ribosome",),
            "polypeptide": ("polypeptide",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_macromolecular_complexation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "rna": ("rna",),
            "complex": ("complex",),
            "requests": ("_internal_requests",),
            "substrates_allocated": ("_internal_substrates_allocated",),
        },
        "karr_protein_decay_light": {
            "complex": ("complex",),
            "substrates": ("substrates",),
            "protein": ("protein",),
            "rna": ("rna",),
            "requests": ("_internal_requests",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_protein_translocation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_ptrans",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "request_calculator_d2": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_pd": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_metabolism": {
            "requests": ("requests",),
        },
        "request_calculator_transcription": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_translation": {
            "protein": ("protein",),
            "complex": ("complex",),
            "rna": ("rna",),
            "requests": ("requests",),
        },
        "request_calculator_protein_translocation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "karr_allocation_step": {
            "substrates": ("substrates",),
            "requests": ("requests",),
            "substrates_allocated": ("substrates_allocated",),
        },
        # Stage 1a (design D5): behavior-neutral flat-projection Steps.
        "protein_flat_projection_pre": {"protein": ("protein",)},
        "protein_flat_projection_post": {"protein": ("protein",)},
    }

    initial_state: dict[str, Any] = {
        "metabolic_reaction": {
            "fluxs": {rid: float(m1_model.fluxs_stored[i]) for i, rid in enumerate(rxn_ids)},
            "growth_per_s": float(m1_model.stored_runtime["growth_per_s"]),
            "growth_per_h": float(m1_model.stored_runtime["growth_per_h"]),
        },
        "substrates": initial_substrates,
        "rna": {
            "counts": rna_init,
            "modified_counts": rna_modified_v3,
            "aminoacylated_counts": rna_aa_v3,
            "bound_counts": tl_lifecycle_v3["rna_bound_counts"],
        },
        "protein": {
            "counts": prot_init,
            "bound_counts": tl_lifecycle_v3["protein_bound_counts"],
            "compartment_counts": initial_compartment_counts(
                seed_mature=load_mature_seed_from_canonical_fixture()
            ),
        },
        "complex": {
            "counts": complex_counts,
            "bound_counts": tl_lifecycle_v3["complex_bound_counts"],
        },
        "ribosome": tl_lifecycle_v3["ribosome"],
        "polypeptide": tl_lifecycle_v3["polypeptide"],
    }
    if dynamic_bounds:
        initial_state["m1_dynamic_diagnostics"] = {k: 0.0 for k in m1_proc._diagnostics_schema()}
        from opencell.vivarium.karr_metabolism import _CYTOSOL_COMPARTMENT_0

        initial_state["m1_pools"] = {
            sid: float(m1_proc._sub_state[idx, _CYTOSOL_COMPARTMENT_0])
            for sid, idx in m1_proc._demand_idx_pairs
        }

    engine = Engine(
        processes={
            "karr_metabolism": m1_proc,
            "karr_transcription_v3": m2_proc,
            "karr_translation_v3": m3_proc,
            "karr_macromolecular_complexation": d2_proc,
            "karr_protein_decay_light": decay_proc,
            "karr_protein_translocation": p_trans_proc,
        },
        steps={
            "request_calculator_d2": req_d2,
            "request_calculator_pd": req_pd,
            "request_calculator_metabolism": req_metabolism,
            "request_calculator_transcription": req_transcription,
            "request_calculator_translation": req_translation,
            "request_calculator_protein_translocation": req_protein_translocation,
            "karr_allocation_step": allocation_step,
            "protein_flat_projection_pre": protein_flat_projection_pre,
            "protein_flat_projection_post": protein_flat_projection_post,
        },
        flow={
            "request_calculator_d2": [],
            "request_calculator_pd": [],
            "request_calculator_metabolism": [],
            "request_calculator_transcription": [],
            "request_calculator_translation": [],
            "request_calculator_protein_translocation": [("protein_flat_projection_pre",)],
            "karr_allocation_step": [
                ("request_calculator_d2",),
                ("request_calculator_pd",),
                ("request_calculator_metabolism",),
                ("request_calculator_transcription",),
                ("request_calculator_translation",),
                ("request_calculator_protein_translocation",),
            ],
            "protein_flat_projection_pre": [],
            "protein_flat_projection_post": [("karr_allocation_step",)],
        },
        topology=topology,
        initial_state=initial_state,
        emit_step=emit_step_s or time_step_s,
        display_info=False,
    )
    return engine


def build_karr_chassis_v4(
    m1_model: km.KarrMetabolismModel | None = None,
    m2_model: tx.KarrTranscriptionModel | None = None,
    m3_model: tl.KarrTranslationModel | None = None,
    *,
    m2_mechanism_inputs: tx_v2.MechanismInputs | None = None,
    m3_mechanism_inputs: tl_v2.RibosomeMechanismInputs | None = None,
    time_step_s: float = 1.0,
    emit_step_s: float | None = None,
    condition: int = 1,
    dynamic_bounds: bool = False,
    enable_pool_replenishment: bool = False,
    karr_parity_mode: bool = True,
) -> Engine:
    """Build the Phase-B chassis v4 with RNA/protein maturation processes."""
    from vivarium.core.engine import Engine

    if enable_pool_replenishment and not dynamic_bounds:
        raise ValueError("enable_pool_replenishment=True requires dynamic_bounds=True")

    if m1_model is None:
        m1_model = km.load_default()
    if m2_model is None:
        m2_model = tx.load_default()
    if m3_model is None:
        m3_model = tl.load_default()
    if m2_mechanism_inputs is None:
        m2_mechanism_inputs = tx_v2.load_default()
    if m3_mechanism_inputs is None:
        m3_mechanism_inputs = tl_v2.load_default()

    baseline_demand: dict[str, float] | None = None
    if enable_pool_replenishment:
        baseline_demand = compute_baseline_demand_per_s(
            m2_model,
            m3_model,
            condition=condition,
        )

    m1_proc = KarrMetabolismProcess(
        {
            "model": m1_model,
            "time_step": time_step_s,
            "dynamic_bounds": dynamic_bounds,
            "use_allocator_budget": True,
            "enable_pool_replenishment": enable_pool_replenishment,
            "baseline_demand_per_s": baseline_demand,
        }
    )
    m2_proc = KarrTranscriptionV3Process(
        {
            "kinetics_model": tx.calibrated_chassis_model(m2_model),
            "mechanism_inputs": m2_mechanism_inputs,
            "time_step": time_step_s,
            "use_allocator_budget": True,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
        }
    )
    m3_proc = KarrTranslationV3Process(
        {
            "kinetics_model": m3_model,
            "mechanism_inputs": m3_mechanism_inputs,
            "time_step": time_step_s,
            "use_allocator_budget": True,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
            "defer_evolution_to_step": True,
        }
    )
    d2_proc = MacromolecularComplexationProcess({"time_step": time_step_s})
    decay_proc = ProteinDecayLightProcess({"time_step": time_step_s})
    trna_proc = KarrTRNAAminoacylationProcess(
        {
            "time_step": time_step_s,
            "emit_noop_update": True,
            "emit_trace_heartbeat_on_noop": True,
            "defer_evolution_to_step": True,
        }
    )
    trna_evolution_step = KarrTRNAAminoacylationEvolutionStep({"trna_process": trna_proc})
    tl_evolution_step = KarrTranslationV3EvolutionStep({"translation_process": m3_proc})
    ribasm_proc = KarrRibosomeAssemblyProcess({"time_step": time_step_s})
    tx_reg_complex_wids = (
        set(d2_proc.complex_wids)
        | set(ribasm_proc.complex_wids)
        | {"RNA_POLYMERASE", "RIBOSOME_70S"}
    )
    tx_reg_proc = KarrTranscriptionalRegulationProcess(
        {
            "time_step": time_step_s,
            "complex_wids": sorted(tx_reg_complex_wids),
        }
    )
    tx_reg_tf_complex_wids = sorted(
        wid
        for wid in tx_reg_proc.tf_wids
        if getattr(tx_reg_proc, "_tf_wid_source", {}).get(wid) == "complex"
    )
    rna_proc = KarrRNAProcessingEvolutionStep({"time_step": time_step_s})
    rna_request = KarrRNAProcessingRequestProcess({"time_step": time_step_s})
    rna_mod_proc = KarrRNAModificationEvolutionStep({"time_step": time_step_s})
    rna_mod_request = KarrRNAModificationRequestProcess({"time_step": time_step_s})
    pp1_proc = KarrProteinProcessingIEvolutionStep({"time_step": time_step_s})
    pp1_request = KarrProteinProcessingIRequestProcess({"time_step": time_step_s})
    pp2_proc = KarrProteinProcessingIIProcess({"time_step": time_step_s})
    pp2_request_proc = KarrProteinProcessingIIRequestProcess({"time_step": time_step_s})
    pp2_evolution_step = KarrProteinProcessingIIEvolutionStep({"processing_process": pp2_proc})
    p_mod_proc = KarrProteinModificationRequestProcess({"time_step": time_step_s})
    p_mod_evolution = KarrProteinModificationEvolutionStep({"modification_process": p_mod_proc})
    p_fold_proc = KarrProteinFoldingRequestProcess({"time_step": time_step_s})
    p_fold_evolution = KarrProteinFoldingEvolutionStep({"folding_process": p_fold_proc})
    p_trans_proc = KarrProteinTranslocationProcess({"time_step": time_step_s})
    p_activation_proc = KarrProteinActivationProcess({"time_step": time_step_s})
    # Geometry.volume is shared into FtsZ below, but this chassis currently
    # has no source-faithful dynamic volume producer. The store starts from
    # FtsZ's fitted fixture default; only the isolated replay gate overlays
    # captured per-tick Karr volume and may claim live-volume fidelity.
    ftsz_proc = KarrFtsZPolymerizationRequestProcess({"time_step": time_step_s})
    ftsz_evolution_step = KarrFtsZPolymerizationEvolutionStep({"ftsz_process": ftsz_proc})

    trna_consumed = [
        trna_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(trna_proc.reaction_stoich < 0, axis=1))
    ]
    rna_proc_consumed = [
        rna_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(rna_proc.reaction_stoich < 0, axis=1))
    ]
    rna_mod_consumed = [
        rna_mod_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(rna_mod_proc.reaction_stoich < 0, axis=1))
    ]
    pp2_consumed = [
        pp2_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(pp2_proc.reaction_stoich < 0, axis=1))
    ]
    p_mod_consumed = [
        p_mod_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(p_mod_proc.reaction_stoich < 0, axis=1))
    ]
    p_fold_consumed = list(p_fold_proc.active_prosthetic_substrate_wids)

    allocation_substrates = sorted(
        set(m1_model.raw["ids"]["substrate_wcm_585"])
        | set(m1_proc.allocation_substrate_wids)
        | set(m2_proc.allocation_substrate_wids)
        | set(m3_proc.allocation_substrate_wids)
        | set(d2_proc.substrate_wids)
        | set(decay_proc.substrate_wids)
        | set(trna_consumed)
        | set(ribasm_proc.substrate_wids)
        | set(rna_proc_consumed)
        | set(rna_mod_consumed)
        | {pp1_proc.substrate_wids[pp1_proc.substrate_idx_water]}
        | set(pp2_consumed)
        | set(p_mod_consumed)
        | set(p_fold_consumed)
        | set(p_trans_proc.allocation_substrate_wids)
        | set(p_activation_proc.substrate_wids)
        | set(ftsz_proc.substrate_wids)
    )
    consumer_processes = [
        (m2_proc.name, list(m2_proc.allocation_substrate_wids)),
        (m3_proc.name, list(m3_proc.allocation_substrate_wids)),
        ("karr_macromolecular_complexation", list(d2_proc.substrate_wids)),
        ("karr_protein_decay_light", list(decay_proc.allocation_substrate_wids)),
        (
            ribasm_proc.name,
            [ribasm_proc.substrate_wid_gtp, ribasm_proc.substrate_wid_h2o],
        ),
        (trna_proc.name, trna_consumed),
        (rna_proc.name, rna_proc_consumed),
        (rna_mod_proc.name, rna_mod_consumed),
        (pp1_proc.name, [pp1_proc.substrate_wids[pp1_proc.substrate_idx_water]]),
        (pp2_proc.name, pp2_consumed),
        (p_mod_proc.name, p_mod_consumed),
        (p_fold_proc.name, p_fold_consumed),
        (p_trans_proc.name, list(p_trans_proc.allocation_substrate_wids)),
        (ftsz_proc.name, list(ftsz_proc.substrate_wids)),
    ]
    if m1_proc.allocation_substrate_wids:
        consumer_processes.insert(0, (m1_proc.name, list(m1_proc.allocation_substrate_wids)))
    allocation_step = KarrAllocationStep(
        {
            "consumer_processes": consumer_processes,
            "substrate_wids": allocation_substrates,
        }
    )
    req_d2 = RequestCalculatorD2({"d2_real_proc": d2_proc})
    req_ftsz = RequestCalculatorFtsZ({"ftsz_proc": ftsz_proc})
    req_pd = RequestCalculatorPD({"pd_light_proc": decay_proc})
    req_ribasm = RequestCalculatorRibAsm({"ribasm_proc": ribasm_proc})
    req_trna = RequestCalculatorTRNA({"trna_proc": trna_proc})
    req_rna = RequestCalculatorRNAPathway(
        {
            "rna_processing_proc": rna_proc,
            "rna_modification_proc": rna_mod_proc,
        }
    )
    req_protein = RequestCalculatorProteinPathway(
        {
            "protein_processing_i_proc": pp1_proc,
            "protein_processing_ii_proc": pp2_proc,
            "protein_modification_proc": p_mod_proc,
            "protein_folding_proc": p_fold_proc,
            "protein_translocation_proc": p_trans_proc,
        }
    )
    req_metabolism = RequestCalculatorMetabolism(
        {
            "metabolism_proc": m1_proc,
            "karr_parity_mode": karr_parity_mode,
        }
    )
    req_transcription = RequestCalculatorTranscription({"transcription_proc": m2_proc})
    req_translation = RequestCalculatorTranslation({"translation_proc": m3_proc})
    req_protein_translocation = RequestCalculatorPTransloc(
        {"protein_translocation_proc": p_trans_proc}
    )
    protein_flat_projection_pre, protein_flat_projection_post = (
        _new_protein_flat_projection_steps()
    )

    rxn_ids = m1_model.rxn_wcm_ids_645
    m1_sub_ids = [str(wid) for wid in m1_model.raw["ids"]["substrate_wcm_585"]]
    rna_init = {
        g: float(m2_model.counts_mature[i, condition]) for i, g in enumerate(m2_model.gene_wcm_ids)
    }
    prot_init = {
        p: float(m3_model.counts_mature[i]) for i, p in enumerate(m3_model.protein_wcm_ids)
    }

    initial_substrates: dict[str, float] = {sid: 0.0 for sid in allocation_substrates}
    for sid in m1_sub_ids:
        initial_substrates[sid] = _M1_SUBSTRATE_DEFAULT
    for wid, cnt in prot_init.items():
        if wid in initial_substrates:
            initial_substrates[wid] = max(initial_substrates[wid], cnt)
    for wid, cnt in rna_init.items():
        if wid in initial_substrates:
            initial_substrates[wid] = max(initial_substrates[wid], cnt)

    aminoacylated_init: dict[str, float] = {wid: 0.0 for wid in trna_proc.aminoacylated_rna_wids}
    for wid in trna_proc.free_rna_wids:
        total = max(0.0, float(rna_init.get(wid, 0.0)))
        free = total / 3.0
        charged = total - free
        rna_init[wid] = free
        if wid in aminoacylated_init:
            aminoacylated_init[wid] = charged
    rna_modified_init: dict[str, float] = {wid: 0.0 for wid in rna_mod_proc.modified_rna_wids}
    for wid in trna_proc.free_rna_wids:
        rna_modified_init[wid] = rna_init[wid]
        rna_init[wid] = 0.0
    tx_rate_fold_init: dict[str, float] = {tu_wid: 1.0 for tu_wid in m2_proc.tu_wids}

    protein_unprocessed_init = {
        wid: 0.0
        for wid in sorted(
            set(pp1_proc.unprocessed_monomer_wids) | set(pp2_proc.unprocessed_monomer_wids)
        )
        if wid not in MIGRATED_WIDS
    }
    protein_unfolded_init = {
        wid: 0.0 for wid in p_fold_proc.unfolded_monomer_wids if wid not in MIGRATED_WIDS
    }
    protein_unmodified_init = {
        wid: float(prot_init.get(wid, 0.0)) for wid in p_mod_proc.unmodified_monomer_wids
    }
    protein_processed_init = {
        wid: 0.0 for wid in pp2_proc.processed_monomer_wids if wid not in MIGRATED_WIDS
    }
    protein_signal_seq_init = {
        wid: 0.0 for wid in pp2_proc.signal_sequence_monomer_wids if wid not in MIGRATED_WIDS
    }
    protein_modified_init = {wid: 0.0 for wid in p_mod_proc.modified_monomer_wids}
    protein_enzyme_init = {
        wid: float(prot_init.get(wid, 0.0))
        for wid in sorted(set(pp1_proc.enzyme_wids) | set(pp2_proc.enzyme_wids))
    }
    for i, wid in enumerate(pp1_proc.enzyme_wids):
        if wid in pp1_proc.protein_enzyme_wids:
            protein_enzyme_init[wid] = float(pp1_proc._fixture_enzyme_counts[i])
            prot_init[wid] = protein_enzyme_init[wid]
        else:
            protein_enzyme_init.pop(wid, None)
    protein_activity_init = {wid: 0 for wid in p_activation_proc.regulated_protein_wids}

    mature_complex_counts = _load_d2_mature_complex_counts_snapshot()
    complex_counts = {
        wid: float(mature_complex_counts.get(wid, 0.0)) for wid in sorted(tx_reg_complex_wids)
    }
    for i, wid in enumerate(pp1_proc.enzyme_wids):
        if wid in pp1_proc.complex_enzyme_wids:
            complex_counts[wid] = float(pp1_proc._fixture_enzyme_counts[i])
    trna_complex_seed_proc = MacromolecularComplexationStubProcess()
    missing_trna_complex_seed_wids = [
        wid
        for wid in trna_proc.complex_enzyme_wids
        if wid not in trna_complex_seed_proc._complex_counts_schema
    ]
    if missing_trna_complex_seed_wids:
        missing = ", ".join(missing_trna_complex_seed_wids[:5])
        raise KeyError(
            "v4 chassis missing canonical complex seed defaults for "
            f"karr_trna_aminoacylation enzyme WIDs: {missing}"
        )
    for wid in trna_proc.complex_enzyme_wids:
        complex_counts.setdefault(wid, float(trna_complex_seed_proc._complex_counts_schema[wid]["_default"]))
    for wid in ribasm_proc.complex_wids:
        complex_counts.setdefault(wid, 0.0)
    for wid, count in _seeded_complex_counts_for_wids(set(rna_proc.complex_enzyme_wids)).items():
        complex_counts.setdefault(wid, count)
    for wid in p_fold_proc.complex_enzyme_wids:
        complex_counts.setdefault(wid, float(p_fold_proc.enzyme_initial_counts_by_wid.get(wid, 0.0)))
    for wid, count in ftsz_proc.initial_complex_counts_by_wid.items():
        complex_counts[wid] = max(float(complex_counts.get(wid, 0.0)), count)
    _seed_required_complex_wids(
        complex_counts=complex_counts,
        required_wids=p_mod_proc.complex_enzyme_wids,
    )
    complex_counts["RNA_POLYMERASE"] = max(
        complex_counts.get("RNA_POLYMERASE", 0.0),
        float(m2_mechanism_inputs.n_active_rnap),
    )
    tl_lifecycle_v4 = _seed_translation_lifecycle_state(
        m3_proc,
        protein_counts=prot_init,
        complex_counts=complex_counts,
        rna_modified=rna_modified_init,
        rna_aminoacylated=aminoacylated_init,
    )
    missing_tx_reg_complex_wids = sorted(
        wid for wid in tx_reg_tf_complex_wids if wid not in mature_complex_counts
    )
    if missing_tx_reg_complex_wids:
        _LOGGER.warning(
            "build_karr_chassis_v4: %d tx-reg TF complex WIDs missing mature complex snapshot; "
            "seeding zero defaults (%s)",
            len(missing_tx_reg_complex_wids),
            ",".join(missing_tx_reg_complex_wids),
        )
    zero_seeded_regulatory_tfs: list[str] = []
    activation_owned_complex_wids = {
        wid
        for wid in p_activation_proc.regulated_protein_wids
        if p_activation_proc.store_by_wid[wid] == "complex"
    }
    for tf_i, tf_wid in enumerate(tx_reg_proc.tf_wids):
        if (
            tf_wid not in tx_reg_tf_complex_wids
            or tf_wid not in mature_complex_counts
            or tf_wid in activation_owned_complex_wids
        ):
            continue
        has_regulatory_target = bool(
            np.any(tx_reg_proc.tf_promoter_affinity[tf_i] > 0.0)
            or np.any(np.abs(tx_reg_proc.tf_tu_fold_change[tf_i] - 1.0) > 1e-12)
            or np.any(np.abs(tx_reg_proc.tf_other_activities[tf_i] - 1.0) > 1e-12)
        )
        if has_regulatory_target and complex_counts.get(tf_wid, 0.0) <= 0.0:
            complex_counts[tf_wid] = 1.0
            zero_seeded_regulatory_tfs.append(tf_wid)
    if zero_seeded_regulatory_tfs:
        _LOGGER.warning(
            "build_karr_chassis_v4: %d regulation-active complex TF WIDs had zero mature "
            "snapshot counts; seeding one copy for chassis bootstrap (%s)",
            len(zero_seeded_regulatory_tfs),
            ",".join(sorted(zero_seeded_regulatory_tfs)),
        )

    m1_topo = {
        "metabolic_reaction": ("metabolic_reaction",),
        "substrates": ("substrates",),
        "substrates_allocated": ("substrates_allocated",),
    }
    if dynamic_bounds:
        m1_topo["m1_dynamic_diagnostics"] = ("m1_dynamic_diagnostics",)
        m1_topo["m1_pools"] = ("m1_pools",)

    topology: dict[str, dict[str, tuple[str, ...]]] = {
        "karr_metabolism": m1_topo,
        "karr_transcription_v3": {
            "rna": ("rna",),
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates_allocated": ("substrates_allocated",),
            "tx_rate_fold_change": ("tx_rate_fold_change",),
        },
        "karr_translation_v3": {
            "protein": ("protein",),
            "substrates": ("substrates",),
            "complex": ("complex",),
            "rna": ("rna",),
            "ribosome": ("ribosome",),
            "polypeptide": ("polypeptide",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (TL_PHASE_STORE_KEY,),
        },
        "karr_translation_evolution": {
            "protein": ("protein",),
            "substrates": ("substrates",),
            "complex": ("complex",),
            "rna": ("rna",),
            "ribosome": ("ribosome",),
            "polypeptide": ("polypeptide",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (TL_PHASE_STORE_KEY,),
        },
        "karr_macromolecular_complexation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "rna": ("rna",),
            "complex": ("complex",),
            "requests": ("_internal_requests_d2",),
            "substrates_allocated": ("_internal_substrates_allocated_d2",),
        },
        "karr_protein_decay_light": {
            "complex": ("complex",),
            "substrates": ("substrates",),
            "protein": ("protein",),
            "rna": ("rna",),
            "requests": ("_internal_requests_pd",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_trna_aminoacylation": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_trna",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (TRNA_PHASE_STORE_KEY,),
        },
        "karr_trna_aminoacylation_evolution": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_trna",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (TRNA_PHASE_STORE_KEY,),
        },
        "karr_ribosome_assembly": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_ribasm",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_transcriptional_regulation": {
            "protein": ("protein",),
            "complex": ("complex",),
            "tf_binding": ("tf_binding",),
            "tx_rate_fold_change": ("tx_rate_fold_change",),
            "chromosome": ("chromosome",),
        },
        "karr_rna_processing": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_rna_proc",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (RNA_PROCESSING_PHASE,),
        },
        "karr_rna_processing_request": {"phase": (RNA_PROCESSING_PHASE,)},
        "karr_rna_modification": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_rna_mod",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (RNA_MODIFICATION_PHASE,),
        },
        "karr_rna_modification_request": {"phase": (RNA_MODIFICATION_PHASE,)},
        "karr_protein_processing_i": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_pp1",),
            "substrates_allocated": ("substrates_allocated",),
            "protein_enzyme_counts": ("protein", "counts"),
            "phase": (PP1_PHASE_STORE_KEY,),
        },
        "karr_protein_processing_i_request": {"phase": (PP1_PHASE_STORE_KEY,)},
        "karr_protein_processing_ii": {
            "phase": (PP2_PHASE_STORE_KEY,),
        },
        "karr_protein_processing_ii_evolution": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "requests": ("_internal_requests_pp2",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PP2_PHASE_STORE_KEY,),
        },
        "karr_protein_modification": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_pmod",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PM_PHASE_STORE_KEY,),
        },
        "karr_protein_modification_evolution": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PM_PHASE_STORE_KEY,),
        },
        "karr_protein_folding": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "unfoldedComplexs": ("unfoldedComplexs",),
            "foldedComplexs": ("foldedComplexs",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PF_PHASE_STORE_KEY,),
        },
        "karr_protein_folding_evolution": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "unfoldedComplexs": ("unfoldedComplexs",),
            "foldedComplexs": ("foldedComplexs",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PF_PHASE_STORE_KEY,),
        },
        "karr_protein_translocation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_ptrans",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_protein_activation": {
            "protein": ("protein",),
            "complex": ("complex",),
            "stimuli": ("stimuli",),
            "geometry": ("geometry",),
        },
        "karr_ftsz_polymerization": {
            "cell": ("cell",),
            "geometry": ("geometry",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (FTSZ_PHASE_STORE_KEY,),
        },
        "karr_ftsz_polymerization_evolution": {
            "cell": ("cell",),
            "geometry": ("geometry",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (FTSZ_PHASE_STORE_KEY,),
        },
        "request_calculator_ftsz": {
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_d2": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_pd": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_ribasm": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "requests": ("requests",),
        },
        "request_calculator_trna": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_rna_pathway": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_protein_pathway": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "unfoldedComplexs": ("unfoldedComplexs",),
            "requests": ("requests",),
            "pp1_protein_enzyme_counts": ("protein", "counts"),
        },
        "request_calculator_metabolism": {
            "requests": ("requests",),
        },
        "request_calculator_transcription": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_translation": {
            "protein": ("protein",),
            "complex": ("complex",),
            "rna": ("rna",),
            "requests": ("requests",),
        },
        "request_calculator_protein_translocation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "karr_allocation_step": {
            "substrates": ("substrates",),
            "requests": ("requests",),
            "substrates_allocated": ("substrates_allocated",),
        },
        # Stage 1a (design D5): behavior-neutral flat-projection Steps.
        "protein_flat_projection_pre": {"protein": ("protein",)},
        "protein_flat_projection_post": {"protein": ("protein",)},
    }

    initial_state: dict[str, Any] = {
        "metabolic_reaction": {
            "fluxs": {rid: float(m1_model.fluxs_stored[i]) for i, rid in enumerate(rxn_ids)},
            "growth_per_s": float(m1_model.stored_runtime["growth_per_s"]),
            "growth_per_h": float(m1_model.stored_runtime["growth_per_h"]),
        },
        "substrates": initial_substrates,
        "rna": {
            "counts": rna_init,
            "aminoacylated_counts": aminoacylated_init,
            "modified_counts": rna_modified_init,
            "bound_counts": tl_lifecycle_v4["rna_bound_counts"],
        },
        "protein": {
            "counts": prot_init,
            "bound_counts": tl_lifecycle_v4["protein_bound_counts"],
            "unprocessed_counts": protein_unprocessed_init,
            "unfolded_counts": protein_unfolded_init,
            "unmodified_counts": protein_unmodified_init,
            "processed_counts": protein_processed_init,
            "signal_sequence_counts": protein_signal_seq_init,
            "modified_counts": protein_modified_init,
            "enzyme_counts": protein_enzyme_init,
            "activity": protein_activity_init,
            "compartment_counts": initial_compartment_counts(
                seed_mature=load_mature_seed_from_canonical_fixture()
            ),
        },
        "complex": {
            "counts": complex_counts,
            "bound_counts": tl_lifecycle_v4["complex_bound_counts"],
        },
        "ribosome": tl_lifecycle_v4["ribosome"],
        "polypeptide": tl_lifecycle_v4["polypeptide"],
        TRNA_PHASE_STORE_KEY: {"defer_to_step": True, "request_ready": False},
        TL_PHASE_STORE_KEY: {"defer_to_step": True, "request_ready": False},
        "unfoldedComplexs": {wid: 0.0 for wid in p_fold_proc.unfolded_complex_wids},
        "foldedComplexs": {wid: 0.0 for wid in p_fold_proc.folded_complex_wids},
        "stimuli": {},
        "tx_rate_fold_change": tx_rate_fold_init,
        PF_PHASE_STORE_KEY: {"request_ready": False},
        FTSZ_PHASE_STORE_KEY: {"request_ready": False},
        "chromosome": {
            "_shared_rand_stream_state": _seeded_chromosome_rand_stream_state(0),
        },
        "cell": {
            "ftsz_ring_count": float(ftsz_proc.initial_ring_count),
            "ftsz_ring_complete": bool(
                ftsz_proc.initial_ring_count
                >= int(ftsz_proc.parameters["ring_complete_threshold"])
            ),
        },
    }
    _seed_protein_activation_shared_state(initial_state, p_activation_proc)
    if dynamic_bounds:
        initial_state["m1_dynamic_diagnostics"] = {k: 0.0 for k in m1_proc._diagnostics_schema()}
        from opencell.vivarium.karr_metabolism import _CYTOSOL_COMPARTMENT_0

        initial_state["m1_pools"] = {
            sid: float(m1_proc._sub_state[idx, _CYTOSOL_COMPARTMENT_0])
            for sid, idx in m1_proc._demand_idx_pairs
        }

    engine = Engine(
        processes={
            "karr_metabolism": m1_proc,
            "karr_transcription_v3": m2_proc,
            "karr_translation_v3": m3_proc,
            "karr_macromolecular_complexation": d2_proc,
            "karr_protein_decay_light": decay_proc,
            "karr_trna_aminoacylation": trna_proc,
            "karr_ribosome_assembly": ribasm_proc,
            "karr_transcriptional_regulation": tx_reg_proc,
            "karr_rna_processing": rna_proc,
            "karr_rna_processing_request": rna_request,
            "karr_rna_modification": rna_mod_proc,
            "karr_rna_modification_request": rna_mod_request,
            "karr_protein_processing_i": pp1_proc,
            "karr_protein_processing_i_request": pp1_request,
            "karr_protein_processing_ii": pp2_request_proc,
            "karr_protein_modification": p_mod_proc,
            "karr_protein_folding": p_fold_proc,
            "karr_protein_translocation": p_trans_proc,
            "karr_protein_activation": p_activation_proc,
            "karr_ftsz_polymerization": ftsz_proc,
        },
        steps={
            "request_calculator_d2": req_d2,
            "request_calculator_ftsz": req_ftsz,
            "request_calculator_pd": req_pd,
            "request_calculator_ribasm": req_ribasm,
            "request_calculator_trna": req_trna,
            "request_calculator_rna_pathway": req_rna,
            "request_calculator_protein_pathway": req_protein,
            "request_calculator_metabolism": req_metabolism,
            "request_calculator_transcription": req_transcription,
            "request_calculator_translation": req_translation,
            "request_calculator_protein_translocation": req_protein_translocation,
            "karr_allocation_step": allocation_step,
            "karr_trna_aminoacylation_evolution": trna_evolution_step,
            "karr_translation_evolution": tl_evolution_step,
            "karr_protein_processing_ii_evolution": pp2_evolution_step,
            "karr_protein_modification_evolution": p_mod_evolution,
            "karr_protein_folding_evolution": p_fold_evolution,
            "karr_ftsz_polymerization_evolution": ftsz_evolution_step,
            "protein_flat_projection_pre": protein_flat_projection_pre,
            "protein_flat_projection_post": protein_flat_projection_post,
        },
        flow={
            "request_calculator_d2": [],
            "request_calculator_ftsz": [("protein_flat_projection_pre",)],
            "request_calculator_pd": [],
            "request_calculator_ribasm": [("protein_flat_projection_pre",)],
            "request_calculator_trna": [],
            "request_calculator_rna_pathway": [],
            "karr_rna_modification": [("karr_allocation_step",)],
            "karr_rna_modification_request": [],
            "karr_rna_processing": [("karr_allocation_step",)],
            "karr_rna_processing_request": [],
            "request_calculator_protein_pathway": [("protein_flat_projection_pre",)],
            "request_calculator_metabolism": [],
            "request_calculator_transcription": [],
            "request_calculator_translation": [],
            "request_calculator_protein_translocation": [("protein_flat_projection_pre",)],
            "karr_allocation_step": [
                ("request_calculator_d2",),
                ("request_calculator_ftsz",),
                ("request_calculator_pd",),
                ("request_calculator_ribasm",),
                ("request_calculator_trna",),
                ("request_calculator_rna_pathway",),
                ("request_calculator_protein_pathway",),
                ("request_calculator_metabolism",),
                ("request_calculator_transcription",),
                ("request_calculator_translation",),
                ("request_calculator_protein_translocation",),
            ],
            "karr_trna_aminoacylation_evolution": [("karr_allocation_step",)],
            "karr_translation_evolution": [
                ("karr_allocation_step",),
                ("karr_trna_aminoacylation_evolution",),
            ],
            "protein_flat_projection_pre": [],
            "karr_protein_processing_i": [("karr_allocation_step",)],
            "karr_protein_processing_ii_evolution": [("karr_allocation_step",)],
            "karr_protein_modification_evolution": [("karr_allocation_step",)],
            "karr_protein_folding_evolution": [("karr_allocation_step",)],
            "karr_ftsz_polymerization_evolution": [("karr_allocation_step",)],
            "protein_flat_projection_post": [
                ("karr_protein_processing_i",),
                ("karr_protein_processing_ii_evolution",),
                ("karr_protein_modification_evolution",),
                ("karr_protein_folding_evolution",),
                ("karr_ftsz_polymerization_evolution",),
                ("karr_translation_evolution",),
            ],
        },
        topology=topology,
        initial_state=initial_state,
        emit_step=emit_step_s or time_step_s,
    )
    return engine




def build_karr_chassis_v5(
    m1_model: km.KarrMetabolismModel | None = None,
    m2_model: tx.KarrTranscriptionModel | None = None,
    m3_model: tl.KarrTranslationModel | None = None,
    *,
    m2_mechanism_inputs: tx_v2.MechanismInputs | None = None,
    m3_mechanism_inputs: tl_v2.RibosomeMechanismInputs | None = None,
    time_step_s: float = 1.0,
    emit_step_s: float | None = None,
    condition: int = 1,
    dynamic_bounds: bool = True,
    enable_pool_replenishment: bool = False,
    seed_from_fixture: bool = True,
    karr_parity_mode: bool = True,
    rng_seed: int = 0,
) -> Engine:
    """Build the Phase-C chassis v5 with integrated replication/cell-cycle processes."""
    from vivarium.core.engine import Engine

    if enable_pool_replenishment and not dynamic_bounds:
        raise ValueError("enable_pool_replenishment=True requires dynamic_bounds=True")

    if m1_model is None:
        m1_model = km.load_default()
    if m2_model is None:
        m2_model = tx.load_default()
    if m3_model is None:
        m3_model = tl.load_default()
    if m2_mechanism_inputs is None:
        m2_mechanism_inputs = tx_v2.load_default()
    if m3_mechanism_inputs is None:
        m3_mechanism_inputs = tl_v2.load_default()

    baseline_demand: dict[str, float] | None = None
    if enable_pool_replenishment:
        baseline_demand = compute_baseline_demand_per_s(
            m2_model,
            m3_model,
            condition=condition,
        )

    m1_proc = KarrMetabolismProcess(
        {
            "model": m1_model,
            "time_step": time_step_s,
            "dynamic_bounds": dynamic_bounds,
            "use_allocator_budget": True,
            "enable_karr_substrate_writeback": True,
            "solver": "glpk",
            "pfba": False,
            "use_full_objective": True,
            "rng_seed": int(rng_seed),
            "enable_pool_replenishment": enable_pool_replenishment,
            "baseline_demand_per_s": baseline_demand,
        }
    )
    # L0 runtime-identity invariant (S03/S04): v5/v6 canonical chassis binds
    # TX/TL to the v3 process classes, never the legacy wrapper classes.
    m2_proc = KarrTranscriptionV3Process(
        {
            "kinetics_model": tx.calibrated_chassis_model(m2_model),
            "mechanism_inputs": m2_mechanism_inputs,
            "time_step": time_step_s,
            "use_allocator_budget": True,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
        }
    )
    m3_proc = KarrTranslationV3Process(
        {
            "kinetics_model": m3_model,
            "mechanism_inputs": m3_mechanism_inputs,
            "time_step": time_step_s,
            "use_allocator_budget": True,
            "substrate_default": _M1_SUBSTRATE_DEFAULT,
            "defer_evolution_to_step": True,
        }
    )
    d2_proc = MacromolecularComplexationProcess({"time_step": time_step_s})
    decay_proc = ProteinDecayLightProcess({"time_step": time_step_s})
    trna_proc = KarrTRNAAminoacylationProcess(
        {
            "time_step": time_step_s,
            "emit_noop_update": True,
            "emit_trace_heartbeat_on_noop": True,
            "defer_evolution_to_step": True,
        }
    )
    _configure_trna_translation_boundary(trna_proc, m3_proc)
    trna_evolution_step = KarrTRNAAminoacylationEvolutionStep({"trna_process": trna_proc})
    tl_evolution_step = KarrTranslationV3EvolutionStep({"translation_process": m3_proc})
    ribasm_proc = KarrRibosomeAssemblyProcess({"time_step": time_step_s})
    tx_reg_complex_wids = (
        set(d2_proc.complex_wids)
        | set(ribasm_proc.complex_wids)
        | {"RNA_POLYMERASE", "RIBOSOME_70S"}
    )
    tx_reg_proc = KarrTranscriptionalRegulationProcess(
        {
            "time_step": time_step_s,
            "complex_wids": sorted(tx_reg_complex_wids),
        }
    )
    tx_reg_tf_complex_wids = sorted(
        wid
        for wid in tx_reg_proc.tf_wids
        if getattr(tx_reg_proc, "_tf_wid_source", {}).get(wid) == "complex"
    )
    rna_proc = KarrRNAProcessingEvolutionStep({"time_step": time_step_s})
    rna_request = KarrRNAProcessingRequestProcess({"time_step": time_step_s})
    rna_mod_proc = KarrRNAModificationEvolutionStep({"time_step": time_step_s})
    rna_mod_request = KarrRNAModificationRequestProcess({"time_step": time_step_s})
    rna_decay_proc = KarrRNADecayRequestProcess({"time_step": time_step_s})
    rna_decay_evolution_step = KarrRNADecayEvolutionStep({"rna_decay_process": rna_decay_proc})
    pp1_proc = KarrProteinProcessingIEvolutionStep({"time_step": time_step_s})
    pp1_request = KarrProteinProcessingIRequestProcess({"time_step": time_step_s})
    pp2_proc = KarrProteinProcessingIIProcess({"time_step": time_step_s})
    pp2_request_proc = KarrProteinProcessingIIRequestProcess({"time_step": time_step_s})
    pp2_evolution_step = KarrProteinProcessingIIEvolutionStep({"processing_process": pp2_proc})
    p_mod_proc = KarrProteinModificationRequestProcess({"time_step": time_step_s})
    p_mod_evolution = KarrProteinModificationEvolutionStep({"modification_process": p_mod_proc})
    p_fold_proc = KarrProteinFoldingRequestProcess({"time_step": time_step_s})
    p_fold_evolution = KarrProteinFoldingEvolutionStep({"folding_process": p_fold_proc})
    p_trans_proc = KarrProteinTranslocationProcess({"time_step": time_step_s})
    p_activation_proc = KarrProteinActivationProcess({"time_step": time_step_s})

    rep_init_proc = KarrReplicationInitiationRequestProcess({"time_step": time_step_s})
    rep_init_evolution_step = KarrReplicationInitiationEvolutionStep(
        {"rep_init_process": rep_init_proc}
    )
    rep_proc = KarrReplicationProcess(
        {"time_step": time_step_s, "use_split_enzyme_stores": True}
    )
    supercoil_proc = KarrDNASupercoilingProcess(
        {
            "time_step": time_step_s,
            # Chassis bootstrap is a synthetic (non-trace-driven)
            # initialization, not a replay of MATLAB's real seed-0
            # evolveState() sequence, even though the process's default
            # rng_seed (0) falls inside the reserved 0-199 real-ledger
            # range. Opt out of all three real-trace seed-0 ledgers here
            # so build_default_initialized_state() and multi-tick chassis
            # execution read live chromosome state and use the process's
            # own approximate proxy RNG stream, matching the other
            # synthetic/test call sites' established convention.
            "process_rng_ledger_path": False,
            "superhelical_density_ledger_path": False,
            "chromosome_release_rng_ledger_path": False,
            "defer_evolution_to_step": True,
        }
    )
    supercoil_evolution_step = KarrDNASupercoilingEvolutionStep(
        {"dna_supercoiling_process": supercoil_proc}
    )
    condensation_proc = KarrChromosomeCondensationRequestProcess({"time_step": time_step_s})
    condensation_evolution_step = KarrChromosomeCondensationEvolutionStep(
        {"condensation_process": condensation_proc}
    )
    segregation_proc = KarrChromosomeSegregationProcess({"time_step": time_step_s})
    segregation_evolution_step = KarrChromosomeSegregationEvolutionStep(
        {"segregation_process": segregation_proc}
    )
    dna_damage_proc = KarrDNADamageProcess({"time_step": time_step_s})
    dna_repair_proc = KarrDNARepairProcess(
        {"time_step": time_step_s, "defer_evolution_to_step": True}
    )
    dna_repair_evolution_step = KarrDNARepairEvolutionStep(
        {"dna_repair_process": dna_repair_proc}
    )
    # Geometry.volume is shared into FtsZ below, but this chassis currently
    # has no source-faithful dynamic volume producer. The store starts from
    # FtsZ's fitted fixture default; only the isolated replay gate overlays
    # captured per-tick Karr volume and may claim live-volume fidelity.
    ftsz_proc = KarrFtsZPolymerizationRequestProcess({"time_step": time_step_s})
    ftsz_evolution_step = KarrFtsZPolymerizationEvolutionStep({"ftsz_process": ftsz_proc})
    cytokinesis_proc = KarrCytokinesisRequestProcess({"time_step": time_step_s})
    cytokinesis_evolution_step = KarrCytokinesisEvolutionStep(
        {"cytokinesis_process": cytokinesis_proc}
    )
    terminal_organelle_proc = KarrTerminalOrganelleAssemblyProcess({"time_step": time_step_s})

    coordinator_step = CellCycleCoordinator(
        {
            "time_step": time_step_s,
            "terc_position_bp": float(rep_proc.terc_position_bp),
        }
    )

    trna_consumed = [
        trna_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(trna_proc.reaction_stoich < 0, axis=1))
    ]
    rna_proc_consumed = [
        rna_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(rna_proc.reaction_stoich < 0, axis=1))
    ]
    rna_mod_consumed = [
        rna_mod_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(rna_mod_proc.reaction_stoich < 0, axis=1))
    ]
    pp2_consumed = [
        pp2_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(pp2_proc.reaction_stoich < 0, axis=1))
    ]
    p_mod_consumed = [
        p_mod_proc.substrate_wids[int(i)]
        for i in np.flatnonzero(np.any(p_mod_proc.reaction_stoich < 0, axis=1))
    ]
    p_fold_consumed = list(p_fold_proc.active_prosthetic_substrate_wids)

    allocation_substrates = sorted(
        set(m1_model.raw["ids"]["substrate_wcm_585"])
        | set(m1_proc.allocation_substrate_wids)
        | set(m2_proc.allocation_substrate_wids)
        | set(m3_proc.allocation_substrate_wids)
        | set(d2_proc.substrate_wids)
        | set(decay_proc.substrate_wids)
        | set(trna_consumed)
        | set(ribasm_proc.substrate_wids)
        | set(rna_proc_consumed)
        | set(rna_mod_consumed)
        | set(rna_decay_proc.substrate_wids)
        | {pp1_proc.substrate_wids[pp1_proc.substrate_idx_water]}
        | set(pp2_consumed)
        | set(p_mod_consumed)
        | set(p_fold_consumed)
        | set(p_trans_proc.allocation_substrate_wids)
        | set(p_activation_proc.substrate_wids)
        | {rep_init_proc.atp_wid, rep_init_proc.water_wid}
        | set(rep_proc.dntp_wids)
        | {rep_proc.atp_wid, rep_proc.h2o_wid, rep_proc.nad_wid}
        | {supercoil_proc.atp_wid, supercoil_proc.h2o_wid}
        | {condensation_proc.atp_wid, condensation_proc.water_wid}
        | {segregation_proc.gtp_wid, segregation_proc.h2o_wid}
        | set(dna_damage_proc.allocation_substrate_wids)
        | set(dna_repair_proc.tracked_substrates)
        | set(ftsz_proc.substrate_wids)
        | {cytokinesis_proc.water_wid}
    )
    allocation_step = KarrAllocationStep(
        {
            "consumer_processes": [
                (m1_proc.name, list(m1_proc.allocation_substrate_wids)),
                (m2_proc.name, list(m2_proc.allocation_substrate_wids)),
                (m3_proc.name, list(m3_proc.allocation_substrate_wids)),
                ("karr_macromolecular_complexation", list(d2_proc.substrate_wids)),
                ("karr_protein_decay_light", list(decay_proc.allocation_substrate_wids)),
                (
                    ribasm_proc.name,
                    [ribasm_proc.substrate_wid_gtp, ribasm_proc.substrate_wid_h2o],
                ),
                (trna_proc.name, trna_consumed),
                (rna_proc.name, rna_proc_consumed),
                (rna_mod_proc.name, rna_mod_consumed),
                (rna_decay_proc.name, [rna_decay_proc.water_wid]),
                (pp1_proc.name, [pp1_proc.substrate_wids[pp1_proc.substrate_idx_water]]),
                (pp2_proc.name, pp2_consumed),
                (p_mod_proc.name, p_mod_consumed),
                (p_fold_proc.name, p_fold_consumed),
                (p_trans_proc.name, list(p_trans_proc.allocation_substrate_wids)),
                (rep_init_proc.name, [rep_init_proc.atp_wid, rep_init_proc.water_wid]),
                (
                    rep_proc.name,
                    [*rep_proc.dntp_wids, rep_proc.atp_wid, rep_proc.h2o_wid, rep_proc.nad_wid],
                ),
                (supercoil_proc.name, [supercoil_proc.atp_wid, supercoil_proc.h2o_wid]),
                (
                    condensation_proc.name,
                    [condensation_proc.atp_wid, condensation_proc.water_wid],
                ),
                (
                    segregation_proc.name,
                    [segregation_proc.gtp_wid, segregation_proc.h2o_wid],
                ),
                (dna_damage_proc.name, list(dna_damage_proc.allocation_substrate_wids)),
                (dna_repair_proc.name, list(dna_repair_proc.tracked_substrates)),
                (ftsz_proc.name, list(ftsz_proc.substrate_wids)),
                (cytokinesis_proc.name, [cytokinesis_proc.water_wid]),
            ],
            "substrate_wids": allocation_substrates,
            "compartmented_consumer_wids": {
                m1_proc.name: {"e": list(m1_proc.allocation_external_wids)},
            },
        }
    )
    req_d2 = RequestCalculatorD2({"d2_real_proc": d2_proc})
    req_ftsz = RequestCalculatorFtsZ({"ftsz_proc": ftsz_proc})
    req_pd = RequestCalculatorPD({"pd_light_proc": decay_proc})
    req_ribasm = RequestCalculatorRibAsm({"ribasm_proc": ribasm_proc})
    req_trna = RequestCalculatorTRNA({"trna_proc": trna_proc})
    req_rna = RequestCalculatorRNAPathway(
        {
            "rna_processing_proc": rna_proc,
            "rna_modification_proc": rna_mod_proc,
        }
    )
    req_rna_decay = RequestCalculatorRNADecay({"rna_decay_proc": rna_decay_proc})
    req_protein = RequestCalculatorProteinPathway(
        {
            "protein_processing_i_proc": pp1_proc,
            "protein_processing_ii_proc": pp2_proc,
            "protein_modification_proc": p_mod_proc,
            "protein_folding_proc": p_fold_proc,
            "protein_translocation_proc": p_trans_proc,
        }
    )
    req_metabolism = RequestCalculatorMetabolism(
        {
            "metabolism_proc": m1_proc,
            "karr_parity_mode": karr_parity_mode,
        }
    )
    req_transcription = RequestCalculatorTranscription({"transcription_proc": m2_proc})
    req_translation = RequestCalculatorTranslation({"translation_proc": m3_proc})
    req_protein_translocation = RequestCalculatorPTransloc(
        {"protein_translocation_proc": p_trans_proc}
    )
    req_rep_init = RequestCalculatorRepInit({"rep_init_proc": rep_init_proc})
    req_dna_supercoiling = RequestCalculatorDNASupercoiling(
        {"dna_supercoiling_proc": supercoil_proc}
    )
    req_dna_damage = RequestCalculatorDNADamage({"dna_damage_proc": dna_damage_proc})
    req_dna_repair = RequestCalculatorDNARepair({"dna_repair_proc": dna_repair_proc})
    protein_flat_projection_pre, protein_flat_projection_post = (
        _new_protein_flat_projection_steps()
    )

    rxn_ids = m1_model.rxn_wcm_ids_645
    m1_sub_ids = [str(wid) for wid in m1_model.raw["ids"]["substrate_wcm_585"]]
    rna_init = {
        g: float(m2_model.counts_mature[i, condition]) for i, g in enumerate(m2_model.gene_wcm_ids)
    }
    prot_init = {
        p: float(m3_model.counts_mature[i]) for i, p in enumerate(m3_model.protein_wcm_ids)
    }

    karr_initial_counts = _load_karr_initial_substrate_counts(m1_model)
    initial_substrates: dict[str, float] = {sid: 0.0 for sid in allocation_substrates}
    for sid in m1_sub_ids:
        initial_substrates[sid] = karr_initial_counts.get(sid, _M1_SUBSTRATE_DEFAULT)
    for wid in (*dna_damage_proc.active_small_molecule_wids, *dna_damage_proc.radiation_substrate_wids):
        initial_substrates.setdefault(wid, 0.0)
    for wid, cnt in prot_init.items():
        if wid in initial_substrates:
            initial_substrates[wid] = max(initial_substrates[wid], cnt)
    for wid, cnt in rna_init.items():
        if wid in initial_substrates:
            initial_substrates[wid] = max(initial_substrates[wid], cnt)

    aminoacylated_init: dict[str, float] = {wid: 0.0 for wid in trna_proc.aminoacylated_rna_wids}
    for wid in trna_proc.free_rna_wids:
        total = max(0.0, float(rna_init.get(wid, 0.0)))
        free = total / 3.0
        charged = total - free
        rna_init[wid] = free
        if wid in aminoacylated_init:
            aminoacylated_init[wid] = charged
    rna_modified_init: dict[str, float] = {wid: 0.0 for wid in rna_mod_proc.modified_rna_wids}
    for wid in trna_proc.free_rna_wids:
        rna_modified_init[wid] = rna_init[wid]
        rna_init[wid] = 0.0
    tx_rate_fold_init: dict[str, float] = {tu_wid: 1.0 for tu_wid in m2_proc.tu_wids}

    # Track-A5 decision: keep non-fixture seeding as an explicit opt-out for
    # debugging/non-replay experiments, but default to fixture-aligned t=0 parity.
    if seed_from_fixture:
        fixture_monomers = _load_translation_fixture_monomers()
        n_fixture = int(fixture_monomers.size)
        n_model = len(m3_model.protein_wcm_ids)
        if n_fixture != n_model:
            raise ValueError(
                "Translation fixture/model monomer dimension mismatch: "
                f"fixture={n_fixture} model={n_model}"
            )
        protein_unprocessed_seed = {
            pid: float(fixture_monomers[idx]) for idx, pid in enumerate(m3_model.protein_wcm_ids)
        }
    else:
        protein_unprocessed_seed = {
            pid: float(prot_init.get(pid, 0.0)) for pid in m3_model.protein_wcm_ids
        }

    unprocessed_monomer_wids = set(pp1_proc.unprocessed_monomer_wids) | set(
        pp2_proc.unprocessed_monomer_wids
    )
    if seed_from_fixture:
        # Ensure every translation monomer is explicitly initialized so ports-schema
        # defaults cannot reintroduce non-zero counts_mature values.
        unprocessed_monomer_wids |= set(m3_model.protein_wcm_ids)
    # Design D1/C6: every translocatable WID is migrated (Stage 2); its
    # nascent pool lives at `compartment_counts.nascent`, not this legacy
    # queue -- seeding it here would resurrect a leaf no reader consults
    # (confirmed empirically: `build_karr_chassis_v6`'s realized store had
    # `unprocessed_counts` keys for every then-migrated WID before this fix).
    unprocessed_monomer_wids -= set(MIGRATED_WIDS)
    protein_unprocessed_init = {
        wid: float(protein_unprocessed_seed.get(wid, 0.0))
        for wid in sorted(unprocessed_monomer_wids)
    }
    protein_unfolded_init = {
        wid: float(prot_init.get(wid, 0.0))
        for wid in p_fold_proc.unfolded_monomer_wids
        if wid not in MIGRATED_WIDS
    }
    protein_unmodified_init = {
        wid: float(prot_init.get(wid, 0.0)) for wid in p_mod_proc.unmodified_monomer_wids
    }
    protein_processed_init = {
        wid: 0.0 for wid in pp2_proc.processed_monomer_wids if wid not in MIGRATED_WIDS
    }
    protein_signal_seq_init = {
        wid: 0.0 for wid in pp2_proc.signal_sequence_monomer_wids if wid not in MIGRATED_WIDS
    }
    protein_modified_init = {wid: 0.0 for wid in p_mod_proc.modified_monomer_wids}
    protein_enzyme_init = {
        wid: float(prot_init.get(wid, 0.0))
        for wid in sorted(set(pp1_proc.enzyme_wids) | set(pp2_proc.enzyme_wids))
    }
    for i, wid in enumerate(pp1_proc.enzyme_wids):
        if wid in pp1_proc.protein_enzyme_wids:
            protein_enzyme_init[wid] = float(pp1_proc._fixture_enzyme_counts[i])
            prot_init[wid] = protein_enzyme_init[wid]
        else:
            protein_enzyme_init.pop(wid, None)
    protein_activity_init = {wid: 0 for wid in p_activation_proc.regulated_protein_wids}

    mature_complex_counts = _load_d2_mature_complex_counts_snapshot()
    complex_counts = {
        wid: float(mature_complex_counts.get(wid, 0.0)) for wid in sorted(tx_reg_complex_wids)
    }
    supercoil_seed_counts = {
        supercoil_proc.gyrase_wid: float(supercoil_proc.parameters["reference_gyrase_count"]),
        supercoil_proc.topoiv_wid: float(supercoil_proc.parameters["reference_topoiv_count"]),
    }
    for wid, count in supercoil_seed_counts.items():
        complex_counts[wid] = max(float(complex_counts.get(wid, 0.0)), count)
    for i, wid in enumerate(pp1_proc.enzyme_wids):
        if wid in pp1_proc.complex_enzyme_wids:
            complex_counts[wid] = float(pp1_proc._fixture_enzyme_counts[i])
    trna_complex_seed_proc = MacromolecularComplexationStubProcess()
    missing_trna_complex_seed_wids = [
        wid
        for wid in trna_proc.complex_enzyme_wids
        if wid not in trna_complex_seed_proc._complex_counts_schema
    ]
    if missing_trna_complex_seed_wids:
        missing = ", ".join(missing_trna_complex_seed_wids[:5])
        raise KeyError(
            "v5 chassis missing canonical complex seed defaults for "
            f"karr_trna_aminoacylation enzyme WIDs: {missing}"
        )
    for wid in trna_proc.complex_enzyme_wids:
        complex_counts.setdefault(wid, float(trna_complex_seed_proc._complex_counts_schema[wid]["_default"]))
    for wid in ribasm_proc.complex_wids:
        complex_counts.setdefault(wid, 0.0)
    for wid in segregation_proc.complex_enzyme_wids:
        seed_count = float(segregation_proc.enzyme_count_by_wid.get(wid, 0.0))
        complex_counts[wid] = max(float(complex_counts.get(wid, 0.0)), seed_count)
    for wid in dna_repair_proc.complex_enzyme_wids:
        complex_counts.setdefault(wid, float(dna_repair_proc.enzyme_defaults.get(wid, 0.0)))
    for wid, count in _seeded_complex_counts_for_wids(set(rna_proc.complex_enzyme_wids)).items():
        complex_counts.setdefault(wid, count)
    for wid in p_fold_proc.complex_enzyme_wids:
        complex_counts.setdefault(wid, float(p_fold_proc.enzyme_initial_counts_by_wid.get(wid, 0.0)))
    for wid in rep_init_proc.complex_enzyme_wids:
        complex_counts.setdefault(wid, 0.0)
    for wid, count in ftsz_proc.initial_complex_counts_by_wid.items():
        complex_counts[wid] = max(float(complex_counts.get(wid, 0.0)), count)
    _seed_required_complex_wids(
        complex_counts=complex_counts,
        required_wids=p_mod_proc.complex_enzyme_wids,
    )
    complex_counts["RNA_POLYMERASE"] = max(
        complex_counts.get("RNA_POLYMERASE", 0.0),
        float(m2_mechanism_inputs.n_active_rnap),
    )
    tl_lifecycle_v5 = _seed_translation_lifecycle_state(
        m3_proc,
        protein_counts=prot_init,
        complex_counts=complex_counts,
        rna_modified=rna_modified_init,
        rna_aminoacylated=aminoacylated_init,
    )
    missing_tx_reg_complex_wids = sorted(
        wid for wid in tx_reg_tf_complex_wids if wid not in mature_complex_counts
    )
    if missing_tx_reg_complex_wids:
        _LOGGER.warning(
            "build_karr_chassis_v5: %d tx-reg TF complex WIDs missing mature complex snapshot; "
            "seeding zero defaults (%s)",
            len(missing_tx_reg_complex_wids),
            ",".join(missing_tx_reg_complex_wids),
        )
    zero_seeded_regulatory_tfs: list[str] = []
    activation_owned_complex_wids = {
        wid
        for wid in p_activation_proc.regulated_protein_wids
        if p_activation_proc.store_by_wid[wid] == "complex"
    }
    for tf_i, tf_wid in enumerate(tx_reg_proc.tf_wids):
        if (
            tf_wid not in tx_reg_tf_complex_wids
            or tf_wid not in mature_complex_counts
            or tf_wid in activation_owned_complex_wids
        ):
            continue
        has_regulatory_target = bool(
            np.any(tx_reg_proc.tf_promoter_affinity[tf_i] > 0.0)
            or np.any(np.abs(tx_reg_proc.tf_tu_fold_change[tf_i] - 1.0) > 1e-12)
            or np.any(np.abs(tx_reg_proc.tf_other_activities[tf_i] - 1.0) > 1e-12)
        )
        if has_regulatory_target and complex_counts.get(tf_wid, 0.0) <= 0.0:
            complex_counts[tf_wid] = 1.0
            zero_seeded_regulatory_tfs.append(tf_wid)
    if zero_seeded_regulatory_tfs:
        _LOGGER.warning(
            "build_karr_chassis_v5: %d regulation-active complex TF WIDs had zero mature "
            "snapshot counts; seeding one copy for chassis bootstrap (%s)",
            len(zero_seeded_regulatory_tfs),
            ",".join(sorted(zero_seeded_regulatory_tfs)),
        )

    supercoil_available_gyrase = float(complex_counts.get(supercoil_proc.gyrase_wid, 0.0))
    supercoil_init = supercoil_proc.build_default_initialized_state(
        replication_state="idle",
        available_gyrase=supercoil_available_gyrase,
    )
    if supercoil_proc.enzyme_store_by_wid.get(supercoil_proc.gyrase_wid) == "complex":
        complex_counts[supercoil_proc.gyrase_wid] = float(supercoil_init["free_gyrase_count"])
    else:
        prot_init[supercoil_proc.gyrase_wid] = float(supercoil_init["free_gyrase_count"])

    bound_enzymes_init = dict(supercoil_init["boundEnzymes"])
    _seed_condensation_enzyme_state(
        complex_counts=complex_counts,
        bound_enzymes=bound_enzymes_init,
        condensation_proc=condensation_proc,
    )
    for wid in rep_proc.enzyme_wids:
        bound_enzymes_init.setdefault(wid, 0.0)

    m1_topo = {
        "metabolic_reaction": ("metabolic_reaction",),
        "substrates": ("substrates",),
        "substrate_compartment_counts": ("substrate_compartment_counts",),
        "substrates_allocated": ("substrates_allocated",),
        "substrates_allocated_compartments": ("substrates_allocated_compartments",),
    }
    if dynamic_bounds:
        m1_topo["m1_dynamic_diagnostics"] = ("m1_dynamic_diagnostics",)
        m1_topo["m1_pools"] = ("m1_pools",)

    topology: dict[str, dict[str, tuple[str, ...]]] = {
        "karr_metabolism": m1_topo,
        "karr_transcription_v3": {
            "rna": ("rna",),
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "chromosome": ("chromosome",),
            "substrates_allocated": ("substrates_allocated",),
            "tx_rate_fold_change": ("tx_rate_fold_change",),
        },
        "karr_translation_v3": {
            "rna": ("rna",),
            "protein": ("protein",),
            "substrates": ("substrates",),
            "complex": ("complex",),
            "ribosome": ("ribosome",),
            "polypeptide": ("polypeptide",),
            "substrates_allocated": ("substrates_allocated",),
            "translation_phase": (_TRNA_TRANSLATION_PHASE,),
            "phase": (TL_PHASE_STORE_KEY,),
        },
        "karr_translation_evolution": {
            "protein": ("protein",),
            "substrates": ("substrates",),
            "complex": ("complex",),
            "rna": ("rna",),
            "ribosome": ("ribosome",),
            "polypeptide": ("polypeptide",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (TL_PHASE_STORE_KEY,),
        },
        "karr_macromolecular_complexation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "rna": ("rna",),
            "complex": ("complex",),
            "requests": ("_internal_requests_d2",),
            "substrates_allocated": ("_internal_substrates_allocated_d2",),
        },
        "karr_protein_decay_light": {
            "complex": ("complex",),
            "substrates": ("substrates",),
            "protein": ("protein",),
            "rna": ("rna",),
            "requests": ("_internal_requests_pd",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_trna_aminoacylation": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_trna",),
            "substrates_allocated": ("substrates_allocated",),
            "translation_phase": (_TRNA_TRANSLATION_PHASE,),
            "phase": (TRNA_PHASE_STORE_KEY,),
        },
        "karr_trna_aminoacylation_evolution": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_trna",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (TRNA_PHASE_STORE_KEY,),
        },
        "karr_ribosome_assembly": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_ribasm",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_transcriptional_regulation": {
            "protein": ("protein",),
            "complex": ("complex",),
            "tf_binding": ("tf_binding",),
            "tx_rate_fold_change": ("tx_rate_fold_change",),
            "chromosome": ("chromosome",),
        },
        "karr_rna_processing": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_rna_proc",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (RNA_PROCESSING_PHASE,),
        },
        "karr_rna_processing_request": {"phase": (RNA_PROCESSING_PHASE,)},
        "karr_rna_modification": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_rna_mod",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (RNA_MODIFICATION_PHASE,),
        },
        "karr_rna_modification_request": {"phase": (RNA_MODIFICATION_PHASE,)},
        "karr_rna_decay": {"phase": (RNA_DECAY_PHASE_STORE_KEY,)},
        "karr_rna_decay_evolution": {
            "rna": ("rna",),
            "enzymes": ("protein", "counts"),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "transcripts": ("transcripts",),
            "phase": (RNA_DECAY_PHASE_STORE_KEY,),
        },
        "request_calculator_rna_decay": {
            "rna": ("rna",),
            "enzymes": ("protein", "counts"),
            "transcripts": ("transcripts",),
            "requests": ("requests",),
        },
        "karr_protein_processing_i": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_pp1",),
            "substrates_allocated": ("substrates_allocated",),
            "protein_enzyme_counts": ("protein", "counts"),
            "phase": (PP1_PHASE_STORE_KEY,),
        },
        "karr_protein_processing_i_request": {"phase": (PP1_PHASE_STORE_KEY,)},
        "karr_protein_processing_ii": {
            "phase": (PP2_PHASE_STORE_KEY,),
        },
        "karr_protein_processing_ii_evolution": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "requests": ("_internal_requests_pp2",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PP2_PHASE_STORE_KEY,),
        },
        "karr_protein_modification": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_pmod",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PM_PHASE_STORE_KEY,),
        },
        "karr_protein_modification_evolution": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PM_PHASE_STORE_KEY,),
        },
        "karr_protein_folding": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "unfoldedComplexs": ("unfoldedComplexs",),
            "foldedComplexs": ("foldedComplexs",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PF_PHASE_STORE_KEY,),
        },
        "karr_protein_folding_evolution": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "unfoldedComplexs": ("unfoldedComplexs",),
            "foldedComplexs": ("foldedComplexs",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PF_PHASE_STORE_KEY,),
        },
        "karr_protein_translocation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("_internal_requests_ptrans",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_protein_activation": {
            "protein": ("protein",),
            "complex": ("complex",),
            "stimuli": ("stimuli",),
            "geometry": ("geometry",),
        },
        "karr_replication_initiation": {
            "chromosome": ("chromosome",),
            "protein": ("protein",),
            "complex": ("complex",),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "requests": ("_internal_requests_rep_init",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (REP_INIT_PHASE_STORE_KEY,),
        },
        "karr_replication_initiation_evolution": {
            "chromosome": ("chromosome",),
            "protein": ("protein",),
            "complex": ("complex",),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (REP_INIT_PHASE_STORE_KEY,),
        },
        "karr_replication": {
            "chromosome": ("chromosome",),
            "protein": ("protein",),
            "complex": ("complex",),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "requests": ("requests",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_dna_supercoiling": {
            "chromosome": ("chromosome",),
            "protein": ("protein",),
            "complex": ("complex",),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "requests": ("requests",),
            "substrates_allocated": ("substrates_allocated",),
            "tx_rate_fold_change": ("tx_rate_fold_change",),
            "phase": (DNA_SUPERCOILING_PHASE_STORE_KEY,),
        },
        "request_calculator_dna_supercoiling": {
            "chromosome": ("chromosome",),
            "monomer_enzymes": ("protein", "counts"),
            "complex_enzymes": ("complex", "counts"),
            "boundEnzymes": ("boundEnzymes",),
            "requests": ("requests",),
        },
        "karr_dna_supercoiling_evolution": {
            "chromosome": ("chromosome",),
            "monomer_enzymes": ("protein", "counts"),
            "complex": ("complex",),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "tx_rate_fold_change": ("tx_rate_fold_change",),
            "phase": (DNA_SUPERCOILING_PHASE_STORE_KEY,),
        },
        "karr_chromosome_condensation": {
            "chromosome": ("chromosome",),
            "enzymes": ("complex", "counts"),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "requests": ("requests",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PHASE_STORE_KEY,),
        },
        "karr_chromosome_condensation_evolution": {
            "chromosome": ("chromosome",),
            "enzymes": ("complex", "counts"),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (PHASE_STORE_KEY,),
        },
        "karr_chromosome_segregation": {
            "chromosome": ("chromosome",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "karr_chromosome_segregation_evolution": {
            "chromosome": ("chromosome",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_dna_damage": {
            "chromosome": ("chromosome",),
            "substrates": ("substrates",),
            "requests": ("requests",),
            "substrates_allocated": ("substrates_allocated",),
        },
        "karr_dna_repair": {
            "chromosome": ("chromosome",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates": ("substrates",),
            "requests": ("requests",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (DNA_REPAIR_PHASE_STORE_KEY,),
        },
        "request_calculator_dna_repair": {
            "chromosome": ("chromosome",),
            "monomer_enzymes": ("protein", "counts"),
            "complex_enzymes": ("complex", "counts"),
            "requests": ("requests",),
        },
        "karr_dna_repair_evolution": {
            "chromosome": ("chromosome",),
            "monomer_enzymes": ("protein", "counts"),
            "complex_enzymes": ("complex", "counts"),
            "boundEnzymes": ("boundEnzymes",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (DNA_REPAIR_PHASE_STORE_KEY,),
        },
        "karr_ftsz_polymerization": {
            "cell": ("cell",),
            "geometry": ("geometry",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (FTSZ_PHASE_STORE_KEY,),
        },
        "karr_ftsz_polymerization_evolution": {
            "cell": ("cell",),
            "geometry": ("geometry",),
            "protein": ("protein",),
            "complex": ("complex",),
            "substrates": ("substrates",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (FTSZ_PHASE_STORE_KEY,),
        },
        "request_calculator_ftsz": {
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "karr_cytokinesis": {
            "ftsZRing": ("ftsZRing",),
            "enzymes": ("complex", "counts"),
            "requests": ("requests",),
            "phase": (CYTOKINESIS_PHASE_STORE_KEY,),
        },
        "karr_cytokinesis_evolution": {
            "cell": ("cell",),
            "chromosome": ("chromosome",),
            "geometry": ("geometry",),
            "ftsZRing": ("ftsZRing",),
            "substrates": ("substrates",),
            "enzymes": ("complex", "counts"),
            "boundEnzymes": ("boundEnzymes",),
            "substrates_allocated": ("substrates_allocated",),
            "phase": (CYTOKINESIS_PHASE_STORE_KEY,),
        },
        "karr_terminal_organelle_assembly": {
            "protein": ("protein",),
        },
        "request_calculator_d2": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_pd": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_ribasm": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "requests": ("requests",),
        },
        "request_calculator_trna": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_rna_pathway": {
            "substrates": ("substrates",),
            "rna": ("rna",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_protein_pathway": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "unfoldedComplexs": ("unfoldedComplexs",),
            "requests": ("requests",),
            "pp1_protein_enzyme_counts": ("protein", "counts"),
        },
        "request_calculator_protein_translocation": {
            "substrates": ("substrates",),
            "protein": ("protein",),
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_metabolism": {
            "metabolic_reaction": ("metabolic_reaction",),
            "phenotype_observables": ("phenotype_observables",),
            "requests": ("requests",),
        },
        "request_calculator_transcription": {
            "complex": ("complex",),
            "requests": ("requests",),
        },
        "request_calculator_translation": {
            "protein": ("protein",),
            "complex": ("complex",),
            "rna": ("rna",),
            "requests": ("requests",),
        },
        "request_calculator_rep_init": {
            "chromosome": ("chromosome",),
            "protein": ("protein",),
            "complex": ("complex",),
            "boundEnzymes": ("boundEnzymes",),
            "requests": ("requests",),
        },
        "request_calculator_dna_damage": {
            "chromosome": ("chromosome",),
            "substrates": ("substrates",),
            "requests": ("requests",),
        },
        "karr_allocation_step": {
            "substrates": ("substrates",),
            "substrate_compartment_counts": ("substrate_compartment_counts",),
            "requests": ("requests",),
            "substrates_allocated": ("substrates_allocated",),
            "substrates_allocated_compartments": ("substrates_allocated_compartments",),
        },
        "cell_cycle_coordinator": {
            "chromosome": ("chromosome",),
            "cell": ("cell",),
        },
        # Stage 1a (design D5): behavior-neutral flat-projection Steps.
        "protein_flat_projection_pre": {"protein": ("protein",)},
        "protein_flat_projection_post": {"protein": ("protein",)},
    }

    initial_state: dict[str, Any] = {
        "metabolic_reaction": {
            "fluxs": {rid: float(m1_model.fluxs_stored[i]) for i, rid in enumerate(rxn_ids)},
            "growth_per_s": float(m1_model.stored_runtime["growth_per_s"]),
            "growth_per_h": float(m1_model.stored_runtime["growth_per_h"]),
        },
        "substrates": initial_substrates,
        "rna": {
            "counts": rna_init,
            "aminoacylated_counts": aminoacylated_init,
            "modified_counts": rna_modified_init,
            "bound_counts": tl_lifecycle_v5["rna_bound_counts"],
        },
        "protein": {
            "counts": prot_init,
            "bound_counts": tl_lifecycle_v5["protein_bound_counts"],
            "unprocessed_counts": protein_unprocessed_init,
            "unfolded_counts": protein_unfolded_init,
            "unmodified_counts": protein_unmodified_init,
            "processed_counts": protein_processed_init,
            "signal_sequence_counts": protein_signal_seq_init,
            "modified_counts": protein_modified_init,
            "enzyme_counts": protein_enzyme_init,
            "activity": protein_activity_init,
            "compartment_counts": initial_compartment_counts(
                seed_mature=load_mature_seed_from_canonical_fixture()
            ),
        },
        "complex": {
            "counts": complex_counts,
            "bound_counts": tl_lifecycle_v5["complex_bound_counts"],
        },
        "ribosome": tl_lifecycle_v5["ribosome"],
        "polypeptide": tl_lifecycle_v5["polypeptide"],
        TRNA_PHASE_STORE_KEY: {"defer_to_step": True, "request_ready": False},
        TL_PHASE_STORE_KEY: {"defer_to_step": True, "request_ready": False},
        "unfoldedComplexs": {wid: 0.0 for wid in p_fold_proc.unfolded_complex_wids},
        "foldedComplexs": {wid: 0.0 for wid in p_fold_proc.folded_complex_wids},
        "stimuli": {},
        "tx_rate_fold_change": tx_rate_fold_init,
        "boundEnzymes": bound_enzymes_init,
        PHASE_STORE_KEY: {"request_ready": False},
        RNA_DECAY_PHASE_STORE_KEY: {"request_ready": False},
        PP2_PHASE_STORE_KEY: {"request_ready": False},
        PF_PHASE_STORE_KEY: {"request_ready": False},
        REP_INIT_PHASE_STORE_KEY: {"request_ready": False},
        DNA_SUPERCOILING_PHASE_STORE_KEY: {"request_ready": False},
        DNA_REPAIR_PHASE_STORE_KEY: {"request_ready": False},
        FTSZ_PHASE_STORE_KEY: {"request_ready": False},
        "chromosome": {
            **supercoil_init["chromosome"],
            "_shared_rand_stream_state": _seeded_chromosome_rand_stream_state(0),
            "fork_position_bp": {"left": 0.0, "right": 0.0},
            "fork_positions": {"left": 0.0, "right": 0.0},
            "events": {"replication_complete": 0.0},
            "smc_bound_count": float(condensation_proc.trace_anchor_bound),
            "condensation_level": float(condensation_proc.default_condensation_level),
            "forks_passing": False,
            "segregation_progress": 0.0,
            "segregation_complete": False,
            "daughter_pole_positions": {"left": 0.0, "right": 0.0},
            "cell_cycle_event": "none",
            "damage_sites": [],
            "replication_stall_flag": 0.0,
            "repair_count": 0.0,
            "repair_count_by_pathway": {
                "ber": 0.0,
                "ner": 0.0,
                "hr": 0.0,
                "nhej_like": 0.0,
            },
        },
        "cell": {
            "ftsz_ring_count": float(ftsz_proc.initial_ring_count),
            "ftsz_ring_complete": bool(
                ftsz_proc.initial_ring_count
                >= int(ftsz_proc.parameters["ring_complete_threshold"])
            ),
            "cycle_phase": "idle",
            "gate_allow_cytokinesis": False,
            "division_progress": 0.0,
            "division_complete": False,
            "division_event_count": 0.0,
        },
    }
    _seed_protein_activation_shared_state(initial_state, p_activation_proc)
    _seed_cytokinesis_shared_state(
        initial_state=initial_state,
        cytokinesis_proc=cytokinesis_proc,
    )
    if dynamic_bounds:
        initial_state["m1_dynamic_diagnostics"] = {k: 0.0 for k in m1_proc._diagnostics_schema()}
        from opencell.vivarium.karr_metabolism import _CYTOSOL_COMPARTMENT_0

        initial_state["m1_pools"] = {
            sid: float(m1_proc._sub_state[idx, _CYTOSOL_COMPARTMENT_0])
            for sid, idx in m1_proc._demand_idx_pairs
        }

    engine = Engine(
        processes={
            "karr_metabolism": m1_proc,
            "karr_transcription_v3": m2_proc,
            "karr_translation_v3": m3_proc,
            "karr_macromolecular_complexation": d2_proc,
            "karr_protein_decay_light": decay_proc,
            "karr_trna_aminoacylation": trna_proc,
            "karr_ribosome_assembly": ribasm_proc,
            "karr_transcriptional_regulation": tx_reg_proc,
            "karr_rna_processing": rna_proc,
            "karr_rna_processing_request": rna_request,
            "karr_rna_modification": rna_mod_proc,
            "karr_rna_modification_request": rna_mod_request,
            "karr_rna_decay": rna_decay_proc,
            "karr_protein_processing_i": pp1_proc,
            "karr_protein_processing_i_request": pp1_request,
            "karr_protein_processing_ii": pp2_request_proc,
            "karr_protein_modification": p_mod_proc,
            "karr_protein_folding": p_fold_proc,
            "karr_protein_translocation": p_trans_proc,
            "karr_protein_activation": p_activation_proc,
            "karr_replication_initiation": rep_init_proc,
            "karr_replication": rep_proc,
            "karr_dna_supercoiling": supercoil_proc,
            "karr_chromosome_condensation": condensation_proc,
            "karr_chromosome_segregation": segregation_proc,
            "karr_dna_damage": dna_damage_proc,
            "karr_dna_repair": dna_repair_proc,
            "karr_ftsz_polymerization": ftsz_proc,
            "karr_cytokinesis": cytokinesis_proc,
            "karr_terminal_organelle_assembly": terminal_organelle_proc,
        },
        steps={
            "request_calculator_d2": req_d2,
            "request_calculator_ftsz": req_ftsz,
            "request_calculator_pd": req_pd,
            "request_calculator_ribasm": req_ribasm,
            "request_calculator_trna": req_trna,
            "request_calculator_rna_pathway": req_rna,
            "request_calculator_rna_decay": req_rna_decay,
            "request_calculator_protein_pathway": req_protein,
            "request_calculator_protein_translocation": req_protein_translocation,
            "request_calculator_metabolism": req_metabolism,
            "request_calculator_transcription": req_transcription,
            "request_calculator_translation": req_translation,
            "request_calculator_rep_init": req_rep_init,
            "request_calculator_dna_supercoiling": req_dna_supercoiling,
            "request_calculator_dna_damage": req_dna_damage,
            "request_calculator_dna_repair": req_dna_repair,
            "karr_allocation_step": allocation_step,
            "karr_trna_aminoacylation_evolution": trna_evolution_step,
            "karr_translation_evolution": tl_evolution_step,
            "karr_rna_decay_evolution": rna_decay_evolution_step,
            "karr_protein_processing_ii_evolution": pp2_evolution_step,
            "karr_protein_modification_evolution": p_mod_evolution,
            "karr_protein_folding_evolution": p_fold_evolution,
            "karr_replication_initiation_evolution": rep_init_evolution_step,
            "karr_dna_supercoiling_evolution": supercoil_evolution_step,
            "karr_chromosome_condensation_evolution": condensation_evolution_step,
            "karr_chromosome_segregation_evolution": segregation_evolution_step,
            "karr_dna_repair_evolution": dna_repair_evolution_step,
            "karr_ftsz_polymerization_evolution": ftsz_evolution_step,
            "karr_cytokinesis_evolution": cytokinesis_evolution_step,
            "cell_cycle_coordinator": coordinator_step,
            "protein_flat_projection_pre": protein_flat_projection_pre,
            "protein_flat_projection_post": protein_flat_projection_post,
        },
        flow={
            "karr_translation_v3": [("karr_allocation_step",)],
            "request_calculator_d2": [],
            "request_calculator_ftsz": [("protein_flat_projection_pre",)],
            "request_calculator_pd": [],
            "request_calculator_ribasm": [("protein_flat_projection_pre",)],
            "request_calculator_trna": [],
            "request_calculator_rna_pathway": [],
            "request_calculator_rna_decay": [],
            "karr_rna_modification": [("karr_allocation_step",)],
            "karr_rna_modification_request": [],
            "karr_rna_processing": [("karr_allocation_step",)],
            "karr_rna_processing_request": [],
            "request_calculator_protein_pathway": [("protein_flat_projection_pre",)],
            "request_calculator_protein_translocation": [("protein_flat_projection_pre",)],
            "request_calculator_metabolism": [],
            "request_calculator_transcription": [],
            "request_calculator_translation": [],
            "request_calculator_rep_init": [],
            "request_calculator_dna_supercoiling": [("protein_flat_projection_pre",)],
            "request_calculator_dna_damage": [],
            "request_calculator_dna_repair": [("protein_flat_projection_pre",)],
            "karr_allocation_step": [
                ("request_calculator_d2",),
                ("request_calculator_ftsz",),
                ("request_calculator_pd",),
                ("request_calculator_ribasm",),
                ("request_calculator_trna",),
                ("request_calculator_rna_pathway",),
                ("request_calculator_rna_decay",),
                ("request_calculator_protein_pathway",),
                ("request_calculator_protein_translocation",),
                ("request_calculator_metabolism",),
                ("request_calculator_transcription",),
                ("request_calculator_translation",),
                ("request_calculator_rep_init",),
                ("request_calculator_dna_supercoiling",),
                ("request_calculator_dna_damage",),
                ("request_calculator_dna_repair",),
            ],
            "karr_rna_decay_evolution": [("karr_allocation_step",)],
            "karr_replication_initiation_evolution": [("karr_allocation_step",)],
            "karr_trna_aminoacylation_evolution": [("karr_allocation_step",)],
            "karr_translation_evolution": [
                ("karr_allocation_step",),
                ("karr_trna_aminoacylation_evolution",),
            ],
            "karr_dna_supercoiling_evolution": [("karr_allocation_step",)],
            "karr_chromosome_condensation_evolution": [("karr_allocation_step",)],
            "karr_protein_processing_i": [("karr_allocation_step",)],
            "karr_protein_processing_ii_evolution": [("karr_allocation_step",)],
            "karr_protein_modification_evolution": [("karr_allocation_step",)],
            "karr_protein_folding_evolution": [("karr_allocation_step",)],
            "karr_chromosome_segregation_evolution": [("karr_allocation_step",)],
            "karr_dna_repair_evolution": [("karr_allocation_step",)],
            "karr_ftsz_polymerization_evolution": [("karr_allocation_step",)],
            "karr_cytokinesis_evolution": [("karr_allocation_step",)],
            "cell_cycle_coordinator": [("karr_chromosome_segregation_evolution",)],
            "protein_flat_projection_pre": [],
            "protein_flat_projection_post": [
                ("karr_protein_processing_i",),
                ("karr_allocation_step",),
                ("karr_protein_modification_evolution",),
                ("karr_protein_folding_evolution",),
                ("karr_replication_initiation_evolution",),
                ("karr_dna_supercoiling_evolution",),
                ("karr_chromosome_condensation_evolution",),
                ("karr_chromosome_segregation_evolution",),
                ("karr_cytokinesis_evolution",),
                ("karr_protein_processing_ii_evolution",),
                ("karr_dna_repair_evolution",),
                ("karr_ftsz_polymerization_evolution",),
                ("karr_translation_evolution",),
            ],
        },
        topology=topology,
        initial_state=initial_state,
        emit_step=emit_step_s or time_step_s,
    )
    return engine



def build_karr_chassis_v6(
    m1_model: km.KarrMetabolismModel | None = None,
    m2_model: tx.KarrTranscriptionModel | None = None,
    m3_model: tl.KarrTranslationModel | None = None,
    *,
    m2_mechanism_inputs: tx_v2.MechanismInputs | None = None,
    m3_mechanism_inputs: tl_v2.RibosomeMechanismInputs | None = None,
    time_step_s: float = 1.0,
    emit_step_s: float | None = None,
    condition: int = 1,
    dynamic_bounds: bool = True,
    enable_pool_replenishment: bool = False,
    host_adhesion_gates_division: bool = False,
    seed_from_fixture: bool = True,
    karr_parity_mode: bool = True,
    rng_seed: int = 0,
) -> Any:
    """Build the Phase-D v6 composite (v5 + RNA decay + HostInteraction).

    Runtime-identity invariant: TX/TL keys in the returned process map must
    point to the canonical v3 runtime classes (`KarrTranscriptionV3Process`
    and `KarrTranslationV3Process`) under canonical keys
    (`karr_transcription`, `karr_translation`).
    """
    del host_adhesion_gates_division

    from vivarium.core.composer import Composite

    base_engine = build_karr_chassis_v5(
        m1_model=m1_model,
        m2_model=m2_model,
        m3_model=m3_model,
        m2_mechanism_inputs=m2_mechanism_inputs,
        m3_mechanism_inputs=m3_mechanism_inputs,
        time_step_s=time_step_s,
        emit_step_s=emit_step_s,
        condition=condition,
        dynamic_bounds=dynamic_bounds,
        enable_pool_replenishment=enable_pool_replenishment,
        seed_from_fixture=seed_from_fixture,
        karr_parity_mode=karr_parity_mode,
        rng_seed=rng_seed,
    )

    processes = dict(base_engine.processes)
    steps = dict(base_engine.steps)
    flow = {key: list(deps) for key, deps in base_engine.flow.items()}
    topology: dict[str, dict[str, tuple[str, ...]] | tuple[str, ...]] = {}
    for proc_key, proc_topology in base_engine.topology.items():
        if isinstance(proc_topology, dict):
            topology[proc_key] = dict(proc_topology)
        else:
            topology[proc_key] = proc_topology
    initial_state = deepcopy(base_engine.initial_state)

    # Canonical process-key map expected by chassis_v6 integration gates.
    # Runtime-identity guardrail below enforces that remapped keys still point
    # to canonical v3 classes rather than legacy wrapper classes.
    for old_key, new_key in (
        ("karr_transcription_v3", "karr_transcription"),
        ("karr_translation_v3", "karr_translation"),
    ):
        owner = processes.pop(old_key, None)
        if owner is None:
            owner = steps.pop(old_key)
        processes[new_key] = owner
        processes[new_key].name = new_key
        topology[new_key] = topology.pop(old_key)
        if old_key in flow:
            flow[new_key] = flow.pop(old_key)
        # TX remains a Process; the same V3 Translation owner is a gated
        # evolution Step receiving the producer's real duration, never dt=0.

    # Promote coordinator from step inventory to process inventory so it is
    # visible in the process-key scorecard while preserving existing class logic.
    coordinator_step = steps.pop("cell_cycle_coordinator")
    processes["karr_cell_cycle_coordinator"] = coordinator_step
    topology["karr_cell_cycle_coordinator"] = topology.pop("cell_cycle_coordinator")
    flow.pop("cell_cycle_coordinator", None)

    host_interaction_proc = KarrHostInteractionProcess({"time_step": time_step_s})
    processes["karr_host_interaction"] = host_interaction_proc
    topology["karr_host_interaction"] = {
        "cell": ("cell",),
        "protein": ("protein",),
        "complex": ("complex",),
    }
    protein_counts = initial_state["protein"]["counts"]
    complex_counts = initial_state["complex"]["counts"]
    for wid, count in host_interaction_proc.fitted_monomer_counts_by_wid.items():
        protein_counts[wid] = count
    for wid, count in host_interaction_proc.fitted_complex_counts_by_wid.items():
        complex_counts[wid] = count
    _seed_condensation_enzyme_state(
        complex_counts=complex_counts,
        bound_enzymes=initial_state["boundEnzymes"],
        condensation_proc=processes["karr_chromosome_condensation"],
    )
    _seed_cytokinesis_shared_state(
        initial_state=initial_state,
        cytokinesis_proc=processes["karr_cytokinesis"],
    )
    initial_state["cell"].update(
        host_interaction_proc.calculate_host_state(protein_counts, complex_counts)
    )

    allocation_step = steps["karr_allocation_step"]
    consumer_map: dict[str, list[str]] = {
        str(proc_name): [str(wid) for wid in wids]
        for proc_name, wids in allocation_step.parameters["consumer_processes"]
    }
    for old_key, new_key in (
        ("karr_transcription_v3", "karr_transcription"),
        ("karr_translation_v3", "karr_translation"),
    ):
        if old_key in consumer_map:
            existing = consumer_map.get(new_key, [])
            consumer_map[new_key] = sorted(set(existing) | set(consumer_map.pop(old_key)))
    consumer_processes = [(proc_name, wids) for proc_name, wids in consumer_map.items()]
    substrate_wids = sorted(set(allocation_step.parameters["substrate_wids"]) | {"H2O"})
    steps["karr_allocation_step"] = KarrAllocationStep(
        {
            "consumer_processes": consumer_processes,
            "substrate_wids": substrate_wids,
            "compartmented_consumer_wids": deepcopy(
                allocation_step.parameters.get("compartmented_consumer_wids", {})
            ),
        }
    )
    steps["karr_observability_step"] = KarrObservabilityStep(
        {
            "m1_model": processes["karr_metabolism"].model,
            "m2_model": processes["karr_transcription"].kinetics_model,
            "m3_model": processes["karr_translation"].kinetics_model,
            "genome_half_bp": float(processes["karr_replication"].terc_position_bp),
        }
    )
    topology["karr_observability_step"] = {
        "rna": ("rna",),
        "protein": ("protein",),
        "complex": ("complex",),
        "chromosome": ("chromosome",),
        "cell": ("cell",),
        "substrates": ("substrates",),
        "substrate_compartment_counts": ("substrate_compartment_counts",),
        "phenotype_observables": ("phenotype_observables",),
    }
    flow["karr_observability_step"] = [
        ("karr_rna_decay_evolution",),
        ("karr_replication_initiation_evolution",),
        ("karr_dna_supercoiling_evolution",),
        ("karr_chromosome_condensation_evolution",),
        ("karr_chromosome_segregation_evolution",),
        ("karr_ftsz_polymerization_evolution",),
        ("karr_cytokinesis_evolution",),
        ("protein_flat_projection_post",),
    ]

    initial_state["substrate_compartment_counts"] = _load_karr_initial_substrate_compartments(
        processes["karr_metabolism"].model
    )

    chromosome_state = initial_state.setdefault("chromosome", {})
    chromosome_state.pop("damage_sites", None)
    chromosome_state.setdefault("damage_events_cumulative", [])
    chromosome_state.setdefault("repair_events_cumulative", [])
    assert_chassis_runtime_identity(processes)

    # Simulation/evolveState.m:48-57: seeded Karr randperm process execution order
    # preserving hard constraint tRNAAminoacylation < Translation.
    ordered_keys = _karr_process_eval_order(
        list(processes.keys()),
        np.random.default_rng(int(rng_seed)),
    )
    ordered_processes = {key: processes[key] for key in ordered_keys}

    composite = Composite(
        processes=ordered_processes,
        steps=steps,
        flow=flow,
        topology=topology,
        state=initial_state,
    )
    # Stage A+B (dec-007): expose `.initial_state` as a plain dict for
    # direct attribute access (matching the Engine-returning builders,
    # v4/v5) while preserving every pre-existing `composite.initial_state()`
    # CALL site's exact behavior (see `_CallableInitialStateDict`).
    composite.initial_state = _CallableInitialStateDict(initial_state, composite.initial_state)
    composite.state = _StateDictWithGetValue(composite.state)
    return composite

__all__ = [
    "CHASSIS_V6_EXPECTED_PROCESS_KEYS",
    "assert_chassis_runtime_identity",
    "build_karr_chassis_v6",
    "build_karr_chassis_v5",
    "build_karr_chassis_v4",
    "build_karr_chassis_v3",
    "build_karr_chassis_v2",
    "build_karr_m1_m2_engine",
    "build_karr_m1_m2_m3_engine",
    "compute_baseline_demand_per_s",
]
