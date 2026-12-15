from __future__ import annotations

import filecmp
import hashlib
import json
import re
import sys
from functools import cache, lru_cache, wraps
from pathlib import Path
from typing import Any

import h5py
import numpy as np
from scipy.io import loadmat
from scipy.stats import wasserstein_distance

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in loaded.parents:
        for mod_name in list(sys.modules):
            if mod_name == "opencell" or mod_name.startswith("opencell."):
                del sys.modules[mod_name]

_HELPER_DIR = Path(__file__).resolve().parent
if str(_HELPER_DIR) not in sys.path:
    sys.path.insert(0, str(_HELPER_DIR))

from l2_replay_common import (  # noqa: E402
    apply_count_update,
    build_state_template,
    forbid_sut_oracle_file_io,
    load_fixture_channel_wids,
    overlay_observable_into_state,
    project_observable_from_state,
    project_trace_matrix_to_482,
    project_vector_onto_wids,
    refresh_allocator_views,
)
from _rna_replay_inputs import (  # noqa: E402
    assert_source_inputs as _assert_rna_source_inputs,
    execute_rna_update,
    project_source_state as _project_rna_source_state,
    source_before_state as _rna_source_before_state,
)

from opencell.m1 import karr_metabolism as m1_karr_metabolism  # noqa: E402
from opencell.m2 import transcription as m2_karr_transcription  # noqa: E402
from opencell.m2 import transcription_v2 as m2_karr_transcription_v2  # noqa: E402
from opencell.m3 import translation as m3_karr_translation  # noqa: E402
from opencell.state.chromosome_store import ChromosomeStore, SparseTriplet  # noqa: E402
from opencell.vivarium.karr_cytokinesis import KarrCytokinesisProcess  # noqa: E402
from opencell.vivarium.karr_dna_repair import KarrDNARepairProcess  # noqa: E402
from opencell.vivarium.karr_dna_supercoiling import KarrDNASupercoilingProcess  # noqa: E402
from opencell.vivarium.karr_macromolecular_complexation import (  # noqa: E402
    MacromolecularComplexationProcess,
)
from opencell.vivarium.karr_metabolism import KarrMetabolismProcess  # noqa: E402
from opencell.vivarium.karr_protein_decay_light import ProteinDecayLightProcess  # noqa: E402
from opencell.vivarium.karr_protein_folding import KarrProteinFoldingProcess  # noqa: E402
from opencell.vivarium.karr_protein_modification import KarrProteinModificationProcess  # noqa: E402
from opencell.vivarium.karr_protein_processing_i import KarrProteinProcessingIProcess  # noqa: E402
from opencell.vivarium.karr_protein_processing_ii import (
    KarrProteinProcessingIIProcess,  # noqa: E402
)
from opencell.vivarium.karr_protein_translocation import (
    KarrProteinTranslocationProcess,  # noqa: E402
)
from opencell.vivarium.karr_replication import KarrReplicationProcess  # noqa: E402
from opencell.vivarium.karr_replication_initiation import (
    KarrReplicationInitiationProcess,  # noqa: E402
)
from opencell.vivarium.karr_ribosome_assembly import KarrRibosomeAssemblyProcess  # noqa: E402
from opencell.vivarium.karr_rna_decay import RnaDecayLightProcess  # noqa: E402
from opencell.vivarium.karr_rna_modification import KarrRNAModificationProcess  # noqa: E402
from opencell.vivarium.karr_rna_processing import KarrRNAProcessingProcess  # noqa: E402
from opencell.vivarium.karr_transcription_v3 import KarrTranscriptionV3Process  # noqa: E402
from opencell.vivarium.karr_translation import KarrTranslationProcess  # noqa: E402
from opencell.vivarium.karr_trna_aminoacylation import KarrTRNAAminoacylationProcess  # noqa: E402

_ACTUAL_REPO_ROOT = Path(__file__).resolve().parents[2]
L2_2_VALIDATION_SEED = 0xCA11B
ABSOLUTE_FLOOR = 1.0
TRIVIAL_RNG_K_ENG = 2.0
ALGORITHMIC_SHALLOW_K_ENG = 2.0
ALGORITHMIC_DEEP_K_ENG = 3.0
_METABOLISM_ORACLE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process_replay" / "Metabolism.npz"
_TRANSLATION_ORACLE_PATH = (
    _REPO_ROOT / "data" / "karr_fixtures" / "per_process_replay" / "Translation.npz"
)
_TRANSCRIPTION_ORACLE_PATH = (
    _REPO_ROOT / "data" / "karr_fixtures" / "per_process_replay" / "Transcription.npz"
)
_TRANSCRIPTION_FIXTURE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "Transcription_flat.mat"
_RNA_DECAY_ORACLE_PATH = _REPO_ROOT / "data" / "karr_fixtures" / "per_process_replay" / "RNADecay.npz"
_PROTEIN_DECAY_ORACLE_PATH = (
    _REPO_ROOT / "data" / "karr_fixtures" / "per_process_replay" / "ProteinDecay.npz"
)
_CYTOKINESIS_ORACLE_PATH = (
    _REPO_ROOT / "data" / "karr_fixtures" / "per_process_replay" / "Cytokinesis.npz"
)
_MACROMOL_MONOMER_STORE_PATH_OVERRIDE = {"monomers": ("substrates",)}
_TRANSLATION_MRNA_STORE_PATH_OVERRIDE = {"mRNAs": ("rna", "counts")}
_RNA_STORE_PATH_OVERRIDE = {"RNAs": ("rna", "counts")}
# `_run_*_tick` helpers construct their per-tick process instance keyed on
# `_sample_seed(seed, tick)` (a fresh SeedSequence-derived value, effectively
# unique per (seed, tick) pair -- see `_sample_seed`). An `lru_cache` keyed on
# that value therefore almost never hits: every tick call is a cache *miss*
# that inserts one more permanently-retained instance. With `maxsize=None`
# (the historical default for these per-process caches) a full N=50/M=200
# ensemble retains all 10,000 constructed instances for the life of the
# process, each carrying its own copy of the process's (identical, re-loaded
# every construction) fixture-derived arrays -- an unbounded, ever-growing
# retention that scales with tick count, not with anything the process
# actually needs concurrently live (only the single most-recently-built
# instance is ever read from). `ProteinDecayLightProcess` in particular
# retains large per-instance arrays (AA-sequence tuples, complex/monomer
# composition matrices) on top of a reloaded `.mat` fixture per construction;
# empirically (`scripts/probe_protein_decay_memory_staircase.py`) this
# measured ~2.7-5.5 MiB retained per cached instance with 100% cache-miss
# rate, i.e. unbounded growth with construction count -- exactly the
# ~0.78 GiB/min-with-no-plateau RSS growth observed at N=50/M=200. Bounding
# the cache to a small `maxsize` restores the intended "avoid reconstructing
# on an immediate re-call with the same key" caching behavior (still fully
# deterministic and side-effect free -- `_protein_decay_process` is a pure
# function of `seed`) while capping worst-case retained memory to
# `maxsize` instances regardless of how many ticks/seeds are swept.
#
# Scope C1 (mechanical inventory, follow-up to the ProteinDecay-only fix
# above): this is not specific to ProteinDecay -- every `_run_*_tick`
# per-process constructor in this file that is (a) decorated
# `@lru_cache(maxsize=None)` and (b) called with `_sample_seed(seed, tick)`
# as its cache key has the exact same unbounded-retention shape, for the
# same reason (the key is effectively unique per (seed, tick) pair). All
# such factories are bound to this same constant below:
# `_metabolism_process`, `_transcription_process`, `_translation_process`,
# `_rna_decay_process`, `_rna_processing_process`, `_rna_modification_process`,
# `_trna_aminoacylation_process`, `_protein_decay_process`,
# `_protein_modification_process`, `_protein_folding_process`,
# `_protein_translocation_process`, `_ribosome_assembly_process`,
# `_macromol_process`, `_cytokinesis_process`, `_dna_supercoiling_process`,
# `_replication_process`, `_dna_repair_process`,
# `_replication_initiation_process`. A single shared bound (rather than a
# per-process tuned value) is deliberate: every one of these functions is a
# pure, side-effect-free constructor of its `seed` argument (no shared
# mutable state escapes eviction), so correctness is identical for any
# `maxsize >= 1`; there is no empirical basis (and this task forbids
# guessing) for picking a different bound per process absent a measured
# need, so the smallest value that preserves the cache's original intent
# (avoid reconstructing on an immediate repeat call with the same key) is
# reused everywhere.
#
# Deliberately NOT touched, because they are not per-tick-unique-keyed
# factories:
#   - Zero-argument caches (`_metabolism_model`, `_metabolism_dynamics`,
#     `_translation_model`): `maxsize=None` on a zero-arg function can only
#     ever hold exactly one entry (there is only one possible cache key),
#     so these are already effectively singleton caches regardless of
#     `maxsize` -- bounding them further would be a no-op.
#   - `maxsize=1` metadata/projection caches (`_rna_processing_channel_metadata`,
#     `_rna_modification_channel_metadata`, `_trna_aminoacylation_channel_metadata`,
#     `_macromol_channel_metadata`, `_transcription_projection_inputs`,
#     `_translation_projection_inputs`, `_protein_decay_projection_inputs`):
#     none take a per-tick-unique key (either zero args, or the
#     projection-inputs ones call their process factory with the fixed
#     `seed=0`), and all are already explicitly bounded to 1 -- legitimate
#     reusable static/singleton caches, not part of this leak shape.
#   - `_protein_processing_i_process` / `_protein_processing_ii_process`
#     (called from `_run_protein_processing_i_tick` /
#     `_run_protein_processing_ii_tick`): neither carries an `lru_cache`
#     decorator at all, so nothing is retained across ticks -- a repeated
#     per-tick construction cost (performance), not a memory leak.
#
# Caveat for external callers that intentionally reuse a `(seed, tick)` key:
# within this harness's own sweep, `_sample_seed(seed, tick)` keys are never
# repeated, so bounding these caches is retention-only (no behavior change
# for the sweep itself -- see the numerical equivalence tests in
# test_l2_2_design_a_runner_cache_bounds.py). However,
# tests/vivarium/_substrate_stress/trnaaa_stress_v2.py deliberately re-runs
# the same (seed, tick) grid once per alpha in its ALPHAS sweep, calling
# `_trna_aminoacylation_process(_sample_seed(seed, tick))` each time. Under
# the old maxsize=None cache, a same-key call recurring across alpha passes
# was a cache *hit*, silently returning the instance left over from a
# *previous* alpha's `next_update()` call -- an RNG-state leak across
# nominally-independent alpha conditions. Under this bounded cache, that
# entry is long evicted by the time the next alpha pass reaches it, so each
# alpha now gets a fresh, independently-seeded reconstruction instead (more
# correct, but numerically different from the old behavior for that one
# script). See
# test_trna_aminoacylation_reconstruction_after_eviction_ignores_prior_perturbation
# in test_l2_2_design_a_runner_cache_bounds.py for a direct test of this
# eviction-independence mechanism. No code change is made to the stress
# script -- this is a documentation note only.
_PER_TICK_PROCESS_CACHE_MAXSIZE = 4

_RNA_SLOT_COUNTS_STATE_KEY = "_l2_rna_slot_counts"
_RNA_SLOT_WIDS_STATE_KEY = "_l2_rna_slot_wids"
_EXTERNAL_V2_PROCESS_ROOT_FALLBACK = frozenset(
    {
        "RNAProcessing",
        "RNAModification",
        "tRNAAminoacylation",
        "ProteinModification",
        "ProteinFolding",
        "ProteinTranslocation",
        "RibosomeAssembly",
    }
)


def capture_input_source(path: Path, **identity: Any) -> dict[str, Any]:
    """Capture bytes before consumption; never substitute a finalization hash."""
    resolved = Path(path).resolve()
    digest = hashlib.sha256()
    with resolved.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return {"path": str(resolved), "sha256": digest.hexdigest(), **identity}


def verify_input_sources(sources: list[dict[str, Any]]) -> None:
    for source in sources:
        current = capture_input_source(Path(source["path"]))
        if current["sha256"] != source["sha256"]:
            raise ValueError(f"Consumed input source hash drift: {source['path']}")


def merge_input_sources(*groups: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_path: dict[str, dict[str, Any]] = {}
    for group in groups:
        for source in group:
            path = str(Path(source["path"]).resolve())
            previous = by_path.get(path)
            if previous is not None and (
                previous["sha256"] != source["sha256"]
                or ("seed" in previous and "seed" in source and previous["seed"] != source["seed"])
            ):
                raise ValueError(f"Conflicting consumed input source identities: {path}")
            by_path[path] = {**(previous or {}), **source, "path": path}
    return list(by_path.values())


def capture_runtime_inputs(process_name: str) -> list[dict[str, Any]]:
    """Bind required code and fixture bytes before oracle/model consumption."""
    from scripts.l22_evidence import catalog, schema

    entry = catalog.in_scope_processes()[process_name]
    paths = [
        *schema.shared_source_files_for_harness(entry.harness_type).values(),
        *schema.HARNESS_DEPENDENCY_FILES.get(entry.harness_type, {}).values(),
        *schema.PROCESS_DEPENDENCY_FILES.get(process_name, {}).values(),
        _REPO_ROOT / entry.oc_module,
    ]
    uses_protein_authority = schema.PROTEIN_STATE_MODULE in paths
    fixture_names = [process_name, *schema.PROCESS_PARAMETER_FIXTURES.get(process_name, ())]
    if uses_protein_authority:
        fixture_names.extend(schema.PROTEIN_AUTHORITY_FIXTURES)
    paths.extend(
        _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / f"{name}_flat.mat"
        for name in dict.fromkeys(fixture_names)
    )
    sources = merge_input_sources([capture_input_source(path) for path in paths])
    if uses_protein_authority:
        from opencell.vivarium import protein_state

        # MIGRATED_WIDS is computed at import time, before this run's snapshots.
        # Re-read its two authorities rather than attest newer, never-used bytes
        # through the membership loaders' process-global caches.
        migrated = (
            protein_state._load_toa_fixture_substrate_wids.__wrapped__()
            | protein_state._load_pt_fixture_translocating_wids.__wrapped__()
        )
        if migrated != frozenset(protein_state.MIGRATED_WIDS):
            raise ValueError("Consumed protein authority inputs differ from cached MIGRATED_WIDS")
    if process_name in {"RNAProcessing", "RNAModification"}:
        channels = (
            ("unprocessedRNAs", "processedRNAs", "intergenicRNAs")
            if process_name == "RNAProcessing" else ("unmodifiedRNAs", "modifiedRNAs")
        )
        for channel in channels:
            if load_fixture_channel_wids(process_name, channel) != (
                load_fixture_channel_wids.__wrapped__(process_name, channel)
            ):
                raise ValueError(f"Consumed RNA fixture inputs differ from cached {channel}")
        if process_name == "RNAModification":
            from opencell.vivarium.karr_rna_modification import _nascent_rna_wids

            if _nascent_rna_wids() != _nascent_rna_wids.__wrapped__():
                raise ValueError("Consumed RNA fixture inputs differ from cached nascent WIDs")
    verify_input_sources(sources)
    return sources


class _LoadedChannels(dict[str, np.ndarray]):
    def __init__(self, channels: dict[str, np.ndarray], input_sources: list[dict[str, Any]]) -> None:
        super().__init__(channels)
        self.input_sources = input_sources


def _bind_legacy_oracle(path_name: str):
    def decorate(loader):
        @wraps(loader)
        def load_bound():
            source = capture_input_source(globals()[path_name])
            oracle = loader()
            verify_input_sources([source])
            oracle["input_sources"] = merge_input_sources(oracle.get("input_sources", []), [source])
            return oracle
        return load_bound
    return decorate


def _karr_native_root() -> Path:
    return _REPO_ROOT / "data" / "m1_sources" / "karr_native"


def _karr_native_candidate_roots(process_name: str) -> tuple[Path, ...]:
    candidates = [_karr_native_root()]
    if (
        process_name in _EXTERNAL_V2_PROCESS_ROOT_FALLBACK
        and _REPO_ROOT == _ACTUAL_REPO_ROOT
    ):
        candidates.extend(
            (
                Path("E:/opencell/data/m1_sources/karr_native"),
                Path("/mnt/e/opencell/data/m1_sources/karr_native"),
            )
        )
    seen: set[str] = set()
    unique: list[Path] = []
    for candidate in candidates:
        key = str(candidate)
        if key in seen:
            continue
        seen.add(key)
        unique.append(candidate)
    return tuple(unique)


def _v2_canonical_seed0_mat_path(process_name: str) -> Path:
    """Resolve the extractor's normal (non-suffixed) seed-0 output path.

    `extract_per_process_traces_v2.m`'s default invocation (no explicit
    `output_subdir`/seed override) writes seed 0 directly to the unsuffixed
    `per_process_traces_v2/` directory, not to a seed-padded `_s000/`
    subdirectory. This is the canonical, first-class location for seed 0.
    """
    rel = Path("per_process_traces_v2") / f"{process_name}_100ticks.mat"
    for root in _karr_native_candidate_roots(process_name):
        candidate = root / rel
        if candidate.exists():
            return candidate
    return _karr_native_root() / rel


def _v2_suffixed_seed_mat_path(process_name: str, seed: int) -> Path | None:
    """Resolve a seed-padded `per_process_traces_v2_s{seed:03d}/` path, if present."""
    rel = Path(f"per_process_traces_v2_s{int(seed):03d}") / f"{process_name}_100ticks.mat"
    for root in _karr_native_candidate_roots(process_name):
        candidate = root / rel
        if candidate.exists():
            return candidate
    return None


def _v2_seed_mat_path(process_name: str, seed: int) -> Path:
    """Resolve the on-disk seed trace path for the generic v2 layout.

    Seed 0 precedence: the canonical unsuffixed `per_process_traces_v2/`
    trace is authoritative (see `_v2_canonical_seed0_mat_path`). A seed-padded
    `per_process_traces_v2_s000/` file (e.g. from a bounded multi-seed pilot)
    is only used as a fallback when the canonical file is absent. If *both*
    exist, they must be byte-identical; a mismatch means the two sources
    disagree about what "seed 0" is (e.g. one is stale/regenerated with a
    different extractor schema) and we fail loudly rather than silently pick
    one, per the seed-mixing policy in
    `docs/phase_f/l2_2_design_a/MULTISEED_PILOT_REPORT.md`.

    Seeds > 0 are unaffected: they only ever live under the seed-padded
    `_sNNN/` directory.
    """
    if process_name == "ReplicationInitiation":
        return _repinit_v2_seed_mat_path(int(seed))
    if int(seed) == 0:
        canonical = _v2_canonical_seed0_mat_path(process_name)
        suffixed = _v2_suffixed_seed_mat_path(process_name, 0)
        if canonical.exists() and suffixed is not None:
            if not filecmp.cmp(canonical, suffixed, shallow=False):
                raise ValueError(
                    f"Seed-0 conflict for {process_name!r}: canonical unsuffixed trace "
                    f"{canonical} and seed-padded trace {suffixed} both exist and differ. "
                    "Canonical unsuffixed seed 0 is authoritative; refusing to silently "
                    "choose between two divergent seed-0 sources. Remove or regenerate the "
                    "stale one (see docs/phase_f/l2_2_design_a/MULTISEED_PILOT_REPORT.md)."
                )
            return canonical
        if canonical.exists():
            return canonical
        if suffixed is not None:
            return suffixed
        return canonical
    rel = Path(f"per_process_traces_v2_s{int(seed):03d}") / f"{process_name}_100ticks.mat"
    for root in _karr_native_candidate_roots(process_name):
        candidate = root / rel
        if candidate.exists():
            return candidate
    return _karr_native_root() / rel


def _ensembles_seed_mat_path(process_name: str, seed: int) -> Path:
    return (
        _karr_native_root()
        / "ensembles"
        / str(process_name).lower()
        / f"seed_{int(seed):03d}"
        / f"{process_name}_100ticks.mat"
    )


def _ensembles_manifest_path(process_name: str) -> Path:
    return _karr_native_root() / "ensembles" / str(process_name).lower() / "MANIFEST.json"


def _legacy_seed_slice(legacy_oracle: dict[str, Any], key: str, seed_count: int) -> np.ndarray:
    arr = np.asarray(legacy_oracle[key], dtype=np.float64)
    if arr.ndim != 3:
        raise ValueError(f"Legacy oracle key {key!r} must have shape (seed, tick, dim); got {arr.shape}")
    if arr.shape[0] == int(seed_count):
        return np.asarray(arr, dtype=np.float64)
    if arr.shape[0] != 1:
        raise ValueError(
            f"Legacy oracle key {key!r} cannot be expanded to {seed_count} seeds from shape {arr.shape}"
        )
    return np.repeat(arr, int(seed_count), axis=0)


def _matlab_ref_to_vector(handle: h5py.File, ref: Any) -> np.ndarray:
    if not ref:
        raise ValueError("Encountered null HDF5 reference in MATLAB trace cell array.")
    arr = np.asarray(handle[ref][()], dtype=np.float64)
    return np.asarray(arr.reshape(-1), dtype=np.float64)


def _matlab_channel_matrix(handle: h5py.File, dataset: h5py.Dataset) -> np.ndarray:
    if dataset.ndim != 2 or 1 not in dataset.shape:
        raise ValueError(
            "MATLAB trace channel must be a 2D cell array with a singleton axis; "
            f"got {dataset.name} shape={dataset.shape}"
        )
    if dataset.shape[0] == 1:
        refs = [dataset[0, tick] for tick in range(dataset.shape[1])]
    else:
        refs = [dataset[tick, 0] for tick in range(dataset.shape[0])]
    vectors = [_matlab_ref_to_vector(handle, ref) for ref in refs]
    widths = {int(vector.shape[0]) for vector in vectors}
    if len(widths) > 1:
        raise ValueError(
            f"Inconsistent vector widths in {dataset.name}: {sorted(widths)}"
        )
    return np.asarray(np.stack(vectors, axis=0), dtype=np.float64)


def _mat_channel_width(handle: h5py.File, dataset: h5py.Dataset) -> int:
    """Return a channel's per-tick vector width by resolving only its first ref.

    Used by the schema preflight, which only needs shapes (not full per-tick
    data) to detect drift cheaply before the expensive full stack-and-load.
    """
    first_ref = dataset[0, 0] if dataset.shape[0] == 1 else dataset[0, 0]
    return int(_matlab_ref_to_vector(handle, first_ref).shape[0])


def _seed_schema_preflight(seed_paths: list[Path], *, process_name: str | None = None) -> None:
    """Reject an incompatible seed set before any stacking is attempted.

    Compares every seed trace's `states_before`/`states_after` channel keys
    and per-channel vector widths against the first seed in `seed_paths`.
    Raises `ValueError` naming the process, the offending seed file(s), and
    the mismatched channel(s) on any drift, so a partial/incompatible seed
    range (e.g. an old fixture missing channels a newer extractor emits) is
    rejected loudly instead of silently truncated or corrupted by a failed
    `np.stack` deep inside the loader.

    This is a standalone preflight (usable on its own, e.g. for an audit
    report across `per_process_traces_v2_s*/`) and is also integrated
    directly into `_load_seeded_mat_channels`, which every generic v2/
    specialized-ensemble loader path goes through.
    """
    if len(seed_paths) < 2:
        return
    label = process_name or "<unknown process>"
    reference_path = seed_paths[0]
    expected_keys: dict[str, tuple[str, ...]] = {}
    expected_widths: dict[str, tuple[int, Path]] = {}

    for seed_path in seed_paths:
        with h5py.File(seed_path, "r") as handle:
            for section in ("states_before", "states_after"):
                if section not in handle:
                    raise ValueError(
                        f"Schema drift for {label} seed set {[str(p) for p in seed_paths]}: "
                        f"{seed_path} is missing the {section!r} group present in "
                        f"{reference_path}. Regenerate this process's complete seed range "
                        "together instead of mixing schemas."
                    )
                group = handle[section]
                keys = tuple(sorted(str(key) for key in group))
                if section not in expected_keys:
                    expected_keys[section] = keys
                elif keys != expected_keys[section]:
                    missing = sorted(set(expected_keys[section]) - set(keys))
                    extra = sorted(set(keys) - set(expected_keys[section]))
                    raise ValueError(
                        f"Schema drift for {label} seed set {[str(p) for p in seed_paths]}: "
                        f"{seed_path} '{section}' channels {keys} do not match "
                        f"{reference_path} '{section}' channels {expected_keys[section]} "
                        f"(missing={missing}, extra={extra}). Regenerate this process's "
                        "complete seed range together instead of mixing schemas."
                    )
                for channel in keys:
                    if channel == "chromosome":
                        continue
                    width = _mat_channel_width(handle, group[channel])
                    width_key = f"{section}/{channel}"
                    if width_key not in expected_widths:
                        expected_widths[width_key] = (width, seed_path)
                        continue
                    expected_width, expected_source = expected_widths[width_key]
                    if width != expected_width:
                        raise ValueError(
                            f"Schema drift for {label} seed set {[str(p) for p in seed_paths]}: "
                            f"{seed_path} channel {width_key!r} has width {width} but "
                            f"{expected_source} has width {expected_width}. Regenerate this "
                            "process's complete seed range together instead of mixing schemas."
                        )


def _load_seeded_mat_channels(
    seed_paths: list[Path], *, process_name: str | None = None
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], int]:
    input_sources = [capture_input_source(path) for path in seed_paths]
    _seed_schema_preflight(seed_paths, process_name=process_name)
    before_by_channel: dict[str, list[np.ndarray]] = {}
    after_by_channel: dict[str, list[np.ndarray]] = {}
    before_keys_expected: tuple[str, ...] | None = None
    after_keys_expected: tuple[str, ...] | None = None
    n_ticks_expected: int | None = None

    for source, seed_path in zip(input_sources, seed_paths, strict=True):
        with h5py.File(seed_path, "r") as handle:
            parent = seed_path.parent.name
            match = re.fullmatch(r"(?:per_process_traces_v2_s|seed_)(\d+)", parent)
            seed = int(match.group(1)) if match else 0 if parent == "per_process_traces_v2" else None
            if "metadata/rng_seed" in handle:
                embedded_seed = int(np.asarray(handle["metadata/rng_seed"][()]).reshape(-1)[0])
                if seed is not None and embedded_seed != seed:
                    raise ValueError(f"Input seed identity mismatch in {seed_path}: {embedded_seed} != {seed}")
                seed = embedded_seed
            if seed is not None:
                source["seed"] = seed
            if "states_before" not in handle or "states_after" not in handle:
                raise ValueError(f"Missing states_before/states_after groups in {seed_path}")

            before_group = handle["states_before"]
            after_group = handle["states_after"]
            before_keys = tuple(sorted(str(key) for key in before_group))
            after_keys = tuple(sorted(str(key) for key in after_group))
            if before_keys_expected is None:
                before_keys_expected = before_keys
                after_keys_expected = after_keys
            elif before_keys != before_keys_expected or after_keys != after_keys_expected:
                raise ValueError(
                    "Observable schema drift across ensemble seeds: "
                    f"{seed_path} before={before_keys} after={after_keys}; "
                    f"expected before={before_keys_expected} after={after_keys_expected}"
                )

            for channel in before_keys:
                # Chromosome is a structured sparse-triple group, not a count vector.
                # It is loaded separately via `load_chromosome_oracle_for_process`
                # for chromosome-primary processes; skip it here.
                if channel == "chromosome":
                    continue
                matrix = _matlab_channel_matrix(handle, before_group[channel])
                if n_ticks_expected is None:
                    n_ticks_expected = int(matrix.shape[0])
                elif matrix.shape[0] != n_ticks_expected:
                    raise ValueError(
                        f"Tick-count drift in {seed_path} channel {channel!r}: "
                        f"{matrix.shape[0]} vs expected {n_ticks_expected}"
                    )
                before_by_channel.setdefault(channel, []).append(matrix)

            for channel in after_keys:
                if channel == "chromosome":
                    continue
                matrix = _matlab_channel_matrix(handle, after_group[channel])
                if n_ticks_expected is None:
                    n_ticks_expected = int(matrix.shape[0])
                elif matrix.shape[0] != n_ticks_expected:
                    raise ValueError(
                        f"Tick-count drift in {seed_path} channel {channel!r}: "
                        f"{matrix.shape[0]} vs expected {n_ticks_expected}"
                    )
                after_by_channel.setdefault(channel, []).append(matrix)

    before_stacked = {
        channel: np.asarray(np.stack(matrices, axis=0), dtype=np.float64)
        for channel, matrices in before_by_channel.items()
    }
    after_stacked = {
        channel: np.asarray(np.stack(matrices, axis=0), dtype=np.float64)
        for channel, matrices in after_by_channel.items()
    }
    verify_input_sources(input_sources)
    return _LoadedChannels(before_stacked, input_sources), after_stacked, int(n_ticks_expected or 0)


def _required_ensemble_keys(process_name: str) -> tuple[tuple[str, ...], tuple[str, ...]]:
    if process_name == "Metabolism":
        return ("substrates", "enzymes", "boundEnzymes"), ("substrates",)
    if process_name == "Translation":
        return ("substrates", "enzymes", "boundEnzymes", "monomers", "mRNAs"), (
            "substrates",
            "monomers",
            "boundEnzymes",
        )
    if process_name == "Transcription":
        return ("substrates", "enzymes", "boundEnzymes", "RNAs"), (
            "substrates",
            "RNAs",
            "boundEnzymes",
        )
    if process_name == "RNADecay":
        return ("substrates", "enzymes", "boundEnzymes", "RNAs"), ("substrates", "RNAs")
    if process_name == "RNAProcessing":
        return (
            "substrates",
            "enzymes",
            "boundEnzymes",
            "unprocessedRNAs",
            "processedRNAs",
            "intergenicRNAs",
        ), ("substrates", "unprocessedRNAs", "processedRNAs", "intergenicRNAs")
    if process_name == "RNAModification":
        return (
            "substrates",
            "enzymes",
            "boundEnzymes",
            "unmodifiedRNAs",
            "modifiedRNAs",
        ), ("substrates", "unmodifiedRNAs", "modifiedRNAs")
    if process_name == "tRNAAminoacylation":
        return (
            "substrates",
            "enzymes",
            "boundEnzymes",
            "freeRNAs",
            "aminoacylatedRNAs",
        ), ("substrates", "freeRNAs", "aminoacylatedRNAs")
    if process_name == "ProteinDecay":
        return ("substrates", "enzymes", "monomers", "complexs"), (
            "substrates",
            "monomers",
            "complexs",
        )
    if process_name == "ProteinModification":
        return (
            "substrates",
            "enzymes",
            "boundEnzymes",
            "unmodifiedMonomers",
            "modifiedMonomers",
        ), ("substrates", "unmodifiedMonomers", "modifiedMonomers")
    if process_name == "ProteinFolding":
        return (
            "substrates",
            "enzymes",
            "boundEnzymes",
            "unfoldedMonomers",
            "unfoldedComplexs",
            "foldedMonomers",
            "foldedComplexs",
        ), (
            "substrates",
            "unfoldedMonomers",
            "unfoldedComplexs",
            "foldedMonomers",
            "foldedComplexs",
        )
    if process_name == "ProteinTranslocation":
        return ("substrates", "enzymes", "boundEnzymes", "monomers"), (
            "substrates",
            "monomers",
        )
    if process_name == "ProteinProcessingI":
        return ("substrates", "enzymes", "unprocessedMonomers"), (
            "substrates",
            "unprocessedMonomers",
        )
    if process_name == "ProteinProcessingII":
        return ("substrates", "enzymes", "unprocessedMonomers"), (
            "substrates",
            "unprocessedMonomers",
        )
    if process_name == "RibosomeAssembly":
        return (
            "substrates",
            "enzymes",
            "boundEnzymes",
            "monomers",
            "complexs",
            "RNAs",
        ), ("substrates", "complexs")
    if process_name == "MacromolecularComplexation":
        return ("substrates", "complexs"), ("substrates", "complexs")
    if process_name == "Cytokinesis":
        return ("substrates", "enzymes", "boundEnzymes"), ("substrates",)
    if process_name == "DNASupercoiling":
        # chromosome is loaded separately via load_chromosome_oracle_for_process;
        # only count-vector channels are listed here.
        return ("substrates", "enzymes", "boundEnzymes"), ("substrates",)
    if process_name == "Replication":
        # chromosome loaded separately. Replication outputs include boundEnzymes
        # so we list it in the after side.
        return ("substrates", "enzymes", "boundEnzymes"), ("substrates", "boundEnzymes")
    if process_name == "DNARepair":
        # chromosome loaded separately; substrates is the only count-vector output.
        return ("substrates", "enzymes", "boundEnzymes"), ("substrates",)
    if process_name == "ReplicationInitiation":
        # chromosome loaded separately; complexs is aliased from boundEnzymes data.
        return ("substrates", "enzymes", "boundEnzymes"), ("substrates", "boundEnzymes")
    raise ValueError(f"Unsupported Design-A process {process_name!r}.")


def _format_ensemble_oracle(
    *,
    process_name: str,
    oracle_path: Path,
    seed_paths: list[Path],
    before_channels: dict[str, np.ndarray],
    after_channels: dict[str, np.ndarray],
) -> dict[str, Any]:
    if process_name == "ProteinFolding":
        required_before, required_after = _required_ensemble_keys(process_name)
        missing_before = [name for name in required_before if name not in before_channels]
        missing_after = [name for name in required_after if name not in after_channels]
        if missing_before or missing_after:
            raise ValueError(
                f"ProteinFolding missing source families: before={missing_before}, "
                f"after={missing_after}; fixture/legacy backfill is not observed input"
            )
    if process_name in {"RNAProcessing", "RNAModification"}:
        required_before, required_after = _required_ensemble_keys(process_name)
        missing_before = [channel for channel in required_before if channel not in before_channels]
        missing_after = [channel for channel in required_after if channel not in after_channels]
        if missing_before or missing_after:
            raise ValueError(
                f"{process_name} missing RNA source families: before={missing_before}, "
                f"after={missing_after}; legacy backfill is not source evidence"
            )
    sources = getattr(before_channels, "input_sources", None)
    if not sources:
        raise ValueError("Ensemble inputs lack load-time source hashes")
    oracle = _format_ensemble_channels(
        process_name=process_name, oracle_path=oracle_path, seed_paths=seed_paths,
        before_channels=before_channels, after_channels=after_channels,
    )
    oracle["input_sources"] = merge_input_sources(sources)
    if all("seed" in source for source in sources[:len(seed_paths)]):
        oracle["seed_ids"] = [source["seed"] for source in sources[:len(seed_paths)]]
    return oracle


def _format_ensemble_channels(
    *,
    process_name: str,
    oracle_path: Path,
    seed_paths: list[Path],
    before_channels: dict[str, np.ndarray],
    after_channels: dict[str, np.ndarray],
) -> dict[str, Any]:
    if process_name == "ProteinFolding":
        from l2_replay_common import (
            _folding_source_axes,
            _folding_source_check_counts,
            _folding_source_validate_before,
        )

        required_before, required_after = _required_ensemble_keys(process_name)
        missing_before = [name for name in required_before if name not in before_channels]
        missing_after = [name for name in required_after if name not in after_channels]
        if missing_before or missing_after:
            raise ValueError(
                f"ProteinFolding missing source families: before={missing_before}, "
                f"after={missing_after}; fixture/legacy backfill is not observed input"
            )
        process = _protein_folding_process(0)
        _folding_source_validate_before(process, before_channels)
        substrates = np.asarray(before_channels["substrates"])
        if substrates.ndim != 3 or substrates.shape[0] != len(seed_paths):
            raise ValueError("ProteinFolding ensemble seed/tick/count shape mismatch")
        axes = _folding_source_axes(process)
        for name in required_after:
            array = _folding_source_check_counts(after_channels[name], f"{name} after")
            if array.shape != (*substrates.shape[:2], len(axes[name])):
                raise ValueError(f"ProteinFolding {name} after source shape/axis mismatch")
        forms = ("unfoldedMonomers", "unfoldedComplexs", "foldedMonomers", "foldedComplexs")
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": len(seed_paths),
            "n_ticks_available": substrates.shape[1],
            "before_substrates": substrates,
            "before_enzymes": np.asarray(before_channels["enzymes"]),
            "before_bound_enzymes": np.asarray(before_channels["boundEnzymes"]),
            "before_monomers": np.concatenate([before_channels[name] for name in forms], axis=2),
            "before_unfolded_complexs": np.asarray(before_channels["unfoldedComplexs"]),
            "before_folded_complexs": np.asarray(before_channels["foldedComplexs"]),
            "after_substrates": np.asarray(after_channels["substrates"]),
            "after_monomers": np.concatenate([after_channels[name] for name in forms], axis=2),
            "ensemble_missing_before_channels": (),
            "ensemble_missing_after_channels": (),
        }
    canonical_seed_count = int(len(seed_paths))
    n_ticks_available = int(next(iter(before_channels.values())).shape[1]) if before_channels else 0
    required_before, required_after = _required_ensemble_keys(process_name)
    legacy_oracle: dict[str, Any] | None = None

    def before_channel(channel: str, legacy_key: str) -> np.ndarray:
        nonlocal legacy_oracle
        if channel in before_channels:
            return np.asarray(before_channels[channel], dtype=np.float64)
        if legacy_oracle is None:
            legacy_oracle = _oracle_dispatch()[process_name]()
            before_channels.input_sources.extend(legacy_oracle["input_sources"])
        return _legacy_seed_slice(legacy_oracle, legacy_key, canonical_seed_count)

    def after_channel(channel: str, legacy_key: str) -> np.ndarray:
        nonlocal legacy_oracle
        if channel in after_channels:
            return np.asarray(after_channels[channel], dtype=np.float64)
        if legacy_oracle is None:
            legacy_oracle = _oracle_dispatch()[process_name]()
            before_channels.input_sources.extend(legacy_oracle["input_sources"])
        return _legacy_seed_slice(legacy_oracle, legacy_key, canonical_seed_count)

    missing_before = [channel for channel in required_before if channel not in before_channels]
    missing_after = [channel for channel in required_after if channel not in after_channels]

    if process_name == "Metabolism":
        before_substrates_raw = before_channel("substrates", "before_substrates")
        after_substrates_raw = after_channel("substrates", "after_substrates")
        before_substrates_cube = np.asarray(
            [_metabolism_substrate_cube(seed_matrix) for seed_matrix in before_substrates_raw],
            dtype=np.float64,
        )
        after_substrates_cube = np.asarray(
            [_metabolism_substrate_cube(seed_matrix) for seed_matrix in after_substrates_raw],
            dtype=np.float64,
        )
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": np.asarray(
                [_project_metabolism_substrate_cube(seed_matrix) for seed_matrix in before_substrates_raw],
                dtype=np.float64,
            ),
            "after_substrates": np.asarray(
                [_project_metabolism_substrate_cube(seed_matrix) for seed_matrix in after_substrates_raw],
                dtype=np.float64,
            ),
            "before_substrates_cube": before_substrates_cube,
            "after_substrates_cube": after_substrates_cube,
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "Transcription":
        before_substrates_raw = before_channel("substrates", "before_substrates")
        after_substrates_raw = after_channel("substrates", "after_substrates")
        before_rnas_raw = before_channel("RNAs", "before_rnas")
        after_rnas_raw = after_channel("RNAs", "after_rnas")
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": np.asarray(
                [_project_transcription_substrate_cube(seed_matrix) for seed_matrix in before_substrates_raw],
                dtype=np.float64,
            ),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "before_rnas": np.asarray(
                [_project_transcription_rna_cube(seed_matrix) for seed_matrix in before_rnas_raw],
                dtype=np.float64,
            ),
            "after_substrates": np.asarray(
                [_project_transcription_substrate_cube(seed_matrix) for seed_matrix in after_substrates_raw],
                dtype=np.float64,
            ),
            "after_rnas": np.asarray(
                [_project_transcription_rna_cube(seed_matrix) for seed_matrix in after_rnas_raw],
                dtype=np.float64,
            ),
            "after_bound_enzymes": after_channel("boundEnzymes", "after_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "Translation":
        before_substrates_raw = before_channel("substrates", "before_substrates")
        after_substrates_raw = after_channel("substrates", "after_substrates")
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": np.asarray(
                [_project_translation_substrate_cube(seed_matrix) for seed_matrix in before_substrates_raw],
                dtype=np.float64,
            ),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "before_monomers": before_channel("monomers", "before_monomers"),
            "before_mrnas": before_channel("mRNAs", "before_mrnas"),
            "after_substrates": np.asarray(
                [_project_translation_substrate_cube(seed_matrix) for seed_matrix in after_substrates_raw],
                dtype=np.float64,
            ),
            "after_monomers": after_channel("monomers", "after_monomers"),
            "after_bound_enzymes": after_channel("boundEnzymes", "after_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "RNADecay":
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "before_rnas": before_channel("RNAs", "before_rnas"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_rnas": after_channel("RNAs", "after_rnas"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "RNAProcessing":
        if missing_before or missing_after:
            raise ValueError(
                f"{process_name} missing RNA source families: before={missing_before}, "
                f"after={missing_after}; legacy backfill is not source evidence"
            )
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "before_rnas": _concatenate_rna_channels(
                before_channel("unprocessedRNAs", "before_rnas"),
                before_channel("processedRNAs", "before_rnas"),
                before_channel("intergenicRNAs", "before_rnas"),
            ),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_rnas": _concatenate_rna_channels(
                after_channel("unprocessedRNAs", "after_rnas"),
                after_channel("processedRNAs", "after_rnas"),
                after_channel("intergenicRNAs", "after_rnas"),
            ),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "RNAModification":
        if missing_before or missing_after:
            raise ValueError(
                f"{process_name} missing RNA source families: before={missing_before}, "
                f"after={missing_after}; legacy backfill is not source evidence"
            )
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "before_rnas": _concatenate_rna_channels(
                before_channel("unmodifiedRNAs", "before_rnas"),
                before_channel("modifiedRNAs", "before_rnas"),
            ),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_rnas": _concatenate_rna_channels(
                after_channel("unmodifiedRNAs", "after_rnas"),
                after_channel("modifiedRNAs", "after_rnas"),
            ),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "tRNAAminoacylation":
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "before_rnas": _concatenate_rna_channels(
                before_channel("freeRNAs", "before_rnas"),
                before_channel("aminoacylatedRNAs", "before_rnas"),
            ),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_rnas": _concatenate_rna_channels(
                after_channel("freeRNAs", "after_rnas"),
                after_channel("aminoacylatedRNAs", "after_rnas"),
            ),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "ProteinModification":
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "before_monomers": _concatenate_channel_cubes(
                before_channel("unmodifiedMonomers", "before_monomers"),
                before_channel("modifiedMonomers", "before_monomers"),
            ),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_monomers": _concatenate_channel_cubes(
                after_channel("unmodifiedMonomers", "after_monomers"),
                after_channel("modifiedMonomers", "after_monomers"),
            ),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "ProteinTranslocation":
        before_monomers_raw = before_channel("monomers", "before_monomers")
        after_monomers_raw = after_channel("monomers", "after_monomers")
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            # ProteinTranslocation's trace stores monomers as (6 compartments,
            # 482 base proteins) per tick; the v2 ensemble loader flattens
            # this to 2892 compartment-major positions. Keep all 2892: the
            # compartment axis is exactly what translocation moves copies
            # across, so collapsing it would hide that movement.
            "before_monomers": np.asarray(
                [_project_protein_translocation_monomer_cube(seed_matrix) for seed_matrix in before_monomers_raw],
                dtype=np.float64,
            ),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_monomers": np.asarray(
                [_project_protein_translocation_monomer_cube(seed_matrix) for seed_matrix in after_monomers_raw],
                dtype=np.float64,
            ),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name in ("ProteinProcessingI", "ProteinProcessingII"):
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_monomers": before_channel("unprocessedMonomers", "before_monomers"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_monomers": after_channel("unprocessedMonomers", "after_monomers"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "RibosomeAssembly":
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "before_monomers": before_channel("monomers", "before_monomers"),
            "before_complexs": before_channel("complexs", "before_complexs"),
            "before_rnas": before_channel("RNAs", "before_rnas"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_complexs": after_channel("complexs", "after_complexs"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "ProteinDecay":
        before_monomers_raw = before_channel("monomers", "before_monomers")
        before_complexs_raw = before_channel("complexs", "before_complexs")
        after_monomers_raw = after_channel("monomers", "after_monomers")
        after_complexs_raw = after_channel("complexs", "after_complexs")
        before_monomers_cube = (
            before_monomers_raw.reshape(
                before_monomers_raw.shape[0], before_monomers_raw.shape[1], 6, 4820
            )
            if before_monomers_raw.ndim == 3 and before_monomers_raw.shape[-1] == 6 * 4820
            else before_monomers_raw
        )
        before_complexs_cube = (
            before_complexs_raw.reshape(
                before_complexs_raw.shape[0], before_complexs_raw.shape[1], 6, 1206
            )
            if before_complexs_raw.ndim == 3 and before_complexs_raw.shape[-1] == 6 * 1206
            else before_complexs_raw
        )
        out: dict[str, Any] = {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_monomers": np.asarray(
                [_project_protein_decay_monomer_cube(seed_matrix) for seed_matrix in before_monomers_raw],
                dtype=np.float64,
            ),
            "before_complexs": np.asarray(
                [_project_protein_decay_complex_cube(seed_matrix) for seed_matrix in before_complexs_raw],
                dtype=np.float64,
            ),
            "before_monomers_raw": np.asarray(before_monomers_cube, dtype=np.float64),
            "before_complexs_raw": np.asarray(before_complexs_cube, dtype=np.float64),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "after_monomers": np.asarray(
                [_project_protein_decay_monomer_cube(seed_matrix) for seed_matrix in after_monomers_raw],
                dtype=np.float64,
            ),
            "after_complexs": np.asarray(
                [_project_protein_decay_complex_cube(seed_matrix) for seed_matrix in after_complexs_raw],
                dtype=np.float64,
            ),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }
        if "RNAs" in before_channels:
            before_rnas_raw = np.asarray(before_channels["RNAs"], dtype=np.float64)
            before_rnas_cube = (
                before_rnas_raw.reshape(
                    before_rnas_raw.shape[0], before_rnas_raw.shape[1], 6, 7
                )
                if before_rnas_raw.ndim == 3 and before_rnas_raw.shape[-1] == 6 * 7
                else before_rnas_raw
            )
            out["before_rnas_raw"] = np.asarray(before_rnas_cube, dtype=np.float64)
        if "boundEnzymes" in before_channels:
            out["before_bound_enzymes"] = np.asarray(
                before_channels["boundEnzymes"], dtype=np.float64
            )
        return out

    if process_name == "MacromolecularComplexation":
        before_substrates_raw = before_channel("substrates", "before_substrates")
        after_substrates_raw = after_channel("substrates", "after_substrates")
        before_complexs_raw = before_channel("complexs", "before_complexs")
        after_complexs_raw = after_channel("complexs", "after_complexs")
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_substrates_raw,
            "before_monomers": np.asarray(
                [_project_macromol_monomer_cube(seed_matrix) for seed_matrix in before_substrates_raw],
                dtype=np.float64,
            ),
            "before_complexs": before_complexs_raw,
            "after_substrates": after_substrates_raw,
            "after_monomers": np.asarray(
                [_project_macromol_monomer_cube(seed_matrix) for seed_matrix in after_substrates_raw],
                dtype=np.float64,
            ),
            "after_complexs": after_complexs_raw,
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "Cytokinesis":
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "Cytokinesis":
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "DNASupercoiling":
        # Day-39: chromosome channel is loaded separately via
        # load_chromosome_oracle_for_process. Only count-vector channels appear here.
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "Replication":
        # Day-39: chromosome loaded separately. Replication output includes boundEnzymes.
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "after_bound_enzymes": after_channel("boundEnzymes", "after_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "DNARepair":
        # Day-39: chromosome-primary hurdle gating; only count-vector channel is substrates.
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    if process_name == "ReplicationInitiation":
        # Day-39: RI's catalog calls primary_channel='complexs' but the trace stores
        # the DnaA complex states (free + bound) in boundEnzymes / enzymes (15-element
        # vector). Alias boundEnzymes -> complexs for the runner's count-vector path.
        # chromosome is loaded separately as input (event_channels=['chromosome']
        # makes it event-deferred, not gated).
        return {
            "process": process_name,
            "oracle_path": oracle_path,
            "canonical_seed_count": canonical_seed_count,
            "n_ticks_available": n_ticks_available,
            "before_substrates": before_channel("substrates", "before_substrates"),
            "after_substrates": after_channel("substrates", "after_substrates"),
            "before_enzymes": before_channel("enzymes", "before_enzymes"),
            "before_bound_enzymes": before_channel("boundEnzymes", "before_bound_enzymes"),
            "after_bound_enzymes": after_channel("boundEnzymes", "after_bound_enzymes"),
            "before_complexs": before_channel("boundEnzymes", "before_bound_enzymes"),
            "after_complexs": after_channel("boundEnzymes", "after_bound_enzymes"),
            "ensemble_missing_before_channels": tuple(missing_before),
            "ensemble_missing_after_channels": tuple(missing_after),
        }

    raise ValueError(f"Unsupported Design-A process {process_name!r}.")


def _load_v2_ensemble(process_name: str, max_seeds: int = 200) -> dict[str, Any] | None:
    seed_paths = [
        _v2_seed_mat_path(process_name, seed)
        for seed in range(int(max_seeds))
        if _v2_seed_mat_path(process_name, seed).exists()
    ]
    if (
        process_name == "MacromolecularComplexation"
        and _REPO_ROOT == _ACTUAL_REPO_ROOT
        and len(seed_paths) < int(max_seeds)
    ):
        for candidate_root in (
            Path("E:/opencell/data/m1_sources/karr_native"),
            Path("/mnt/e/opencell/data/m1_sources/karr_native"),
        ):
            candidate_seed_paths = [
                candidate_root
                / f"per_process_traces_v2_s{seed:03d}"
                / f"{process_name}_100ticks.mat"
                for seed in range(int(max_seeds))
                if (
                    candidate_root
                    / f"per_process_traces_v2_s{seed:03d}"
                    / f"{process_name}_100ticks.mat"
                ).exists()
            ]
            if len(candidate_seed_paths) > len(seed_paths):
                seed_paths = candidate_seed_paths
    if not seed_paths:
        return None
    before_channels, after_channels, _ = _load_seeded_mat_channels(
        seed_paths, process_name=process_name
    )
    return _format_ensemble_oracle(
        process_name=process_name,
        oracle_path=seed_paths[0],
        seed_paths=seed_paths,
        before_channels=before_channels,
        after_channels=after_channels,
    )


def _load_ensembles_layout(process_name: str, max_seeds: int = 50) -> dict[str, Any] | None:
    seed_paths = [
        _ensembles_seed_mat_path(process_name, seed)
        for seed in range(int(max_seeds))
        if _ensembles_seed_mat_path(process_name, seed).exists()
    ]
    if not seed_paths:
        return None

    before_channels, after_channels, _ = _load_seeded_mat_channels(
        seed_paths, process_name=process_name
    )
    manifest_path = _ensembles_manifest_path(process_name)
    if manifest_path.exists():
        manifest_source = capture_input_source(manifest_path)
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        manifest_seed_count = manifest.get("present_seed_count", manifest.get("expected_seed_count"))
        if manifest_seed_count is not None and int(manifest_seed_count) != len(seed_paths):
            raise ValueError(
                f"Manifest seed-count mismatch for {process_name}: "
                f"manifest={manifest_seed_count} actual={len(seed_paths)}"
            )
        manifest_observables = manifest.get("observable_schema_set")
        if manifest_observables is not None:
            observed_schema = tuple(sorted(set(before_channels) | set(after_channels)))
            expected_schema = tuple(sorted(str(channel) for channel in manifest_observables))
            if observed_schema != expected_schema:
                raise ValueError(
                    f"Manifest observable mismatch for {process_name}: "
                    f"manifest={expected_schema} actual={observed_schema}"
                )
        verify_input_sources([manifest_source])
        before_channels.input_sources.append(manifest_source)

    return _format_ensemble_oracle(
        process_name=process_name,
        oracle_path=manifest_path if manifest_path.exists() else seed_paths[0],
        seed_paths=seed_paths,
        before_channels=before_channels,
        after_channels=after_channels,
    )


def _oracle_dispatch() -> dict[str, Any]:
    return {
        "Metabolism": _load_metabolism_oracle,
        "Translation": _load_translation_oracle,
        "Transcription": _load_transcription_oracle,
        "RNADecay": _load_rna_decay_oracle,
        "ProteinModification": _load_protein_modification_oracle,
        "ProteinFolding": _load_protein_folding_oracle,
        "ProteinTranslocation": _load_protein_translocation_oracle,
        "ProteinDecay": _load_protein_decay_oracle,
        "RibosomeAssembly": _load_ribosome_assembly_oracle,
        "MacromolecularComplexation": _load_macromol_oracle,
        "Cytokinesis": _load_cytokinesis_oracle,
    }


def load_karr_oracle(process: str) -> dict[str, Any]:
    """Load the canonical Karr oracle for a Design-A process."""
    if process == "ReplicationInitiation":
        return _load_replication_initiation_v2_ensemble()
    v2_oracle = _load_v2_ensemble(process)
    specialized_ensemble_oracle = _load_ensembles_layout(process)
    if v2_oracle is not None and specialized_ensemble_oracle is not None:
        sources = merge_input_sources(
            v2_oracle.get("input_sources", []),
            specialized_ensemble_oracle.get("input_sources", []),
        )
        if int(v2_oracle.get("canonical_seed_count", 0)) >= int(
            specialized_ensemble_oracle.get("canonical_seed_count", 0)
        ):
            v2_oracle["input_sources"] = sources
            return v2_oracle
        specialized_ensemble_oracle["input_sources"] = sources
        return specialized_ensemble_oracle
    if v2_oracle is not None:
        return v2_oracle
    if specialized_ensemble_oracle is not None:
        return specialized_ensemble_oracle

    loaders = _oracle_dispatch()
    loader = loaders.get(process)
    if loader is None:
        raise ValueError(f"Unsupported Design-A process {process!r}.")

    legacy_oracle = loader()
    legacy_warnings = list(legacy_oracle.get("warnings", ()))
    legacy_warnings.append(
        "KARR_LEGACY_SINGLE_SEED_FALLBACK: no ensemble found for "
        f"{process} at per_process_traces_v2_s{{NNN}}/ or ensembles/<process>/seed_NNN/; "
        f"using legacy single-seed npz at per_process_replay/{process}.npz. "
        "Distributional gate is degraded to N-OC-samples vs 1-Karr-sample."
    )
    legacy_oracle["canonical_seed_count"] = 1
    legacy_oracle["warnings"] = legacy_warnings
    return legacy_oracle


@_bind_legacy_oracle("_METABOLISM_ORACLE_PATH")
def _load_metabolism_oracle() -> dict[str, Any]:
    if not _METABOLISM_ORACLE_PATH.exists():
        raise FileNotFoundError(f"Missing Metabolism oracle fixture: {_METABOLISM_ORACLE_PATH}")

    with np.load(_METABOLISM_ORACLE_PATH, allow_pickle=False) as payload:
        before_substrates = np.asarray(payload["state_before__substrates"], dtype=np.float64)[:, 0, :]
        after_substrates = np.asarray(payload["states_after__substrates"], dtype=np.float64)[:, 0, :]
        before_enzymes = np.asarray(payload["state_before__enzymes"], dtype=np.float64)[:, 0, :]
        before_bound = np.asarray(payload["state_before__boundEnzymes"], dtype=np.float64)[:, 0, :]

    return {
        "process": "Metabolism",
        "oracle_path": _METABOLISM_ORACLE_PATH,
        "canonical_seed_count": 1,
        "n_ticks_available": int(before_substrates.shape[0]),
        "before_substrates": before_substrates[np.newaxis, :, :],
        "after_substrates": after_substrates[np.newaxis, :, :],
        "before_enzymes": before_enzymes[np.newaxis, :, :],
        "before_bound_enzymes": before_bound[np.newaxis, :, :],
    }


@_bind_legacy_oracle("_TRANSCRIPTION_ORACLE_PATH")
def _load_transcription_oracle() -> dict[str, Any]:
    if not _TRANSCRIPTION_ORACLE_PATH.exists():
        raise FileNotFoundError(f"Missing Transcription oracle fixture: {_TRANSCRIPTION_ORACLE_PATH}")

    with np.load(_TRANSCRIPTION_ORACLE_PATH, allow_pickle=False) as payload:
        before_substrates_raw = np.asarray(payload["state_before__substrates"], dtype=np.float64)[:, 0, :]
        after_substrates_raw = np.asarray(payload["states_after__substrates"], dtype=np.float64)[:, 0, :]
        before_enzymes = np.asarray(payload["state_before__enzymes"], dtype=np.float64)[:, 0, :]
        before_bound = np.asarray(payload["state_before__boundEnzymes"], dtype=np.float64)[:, 0, :]
        before_rnas_raw = np.asarray(payload["state_before__RNAs"], dtype=np.float64)[:, 0, :]
        after_rnas_raw = np.asarray(payload["states_after__RNAs"], dtype=np.float64)[:, 0, :]
        after_bound = np.asarray(payload["states_after__boundEnzymes"], dtype=np.float64)[:, 0, :]

    before_substrates = _project_transcription_substrate_cube(before_substrates_raw)
    after_substrates = _project_transcription_substrate_cube(after_substrates_raw)
    before_rnas = _project_transcription_rna_cube(before_rnas_raw)
    after_rnas = _project_transcription_rna_cube(after_rnas_raw)

    return {
        "process": "Transcription",
        "oracle_path": _TRANSCRIPTION_ORACLE_PATH,
        "canonical_seed_count": 1,
        "n_ticks_available": int(before_substrates.shape[0]),
        "before_substrates": before_substrates[np.newaxis, :, :],
        "before_enzymes": before_enzymes[np.newaxis, :, :],
        "before_bound_enzymes": before_bound[np.newaxis, :, :],
        "before_rnas": before_rnas[np.newaxis, :, :],
        "after_substrates": after_substrates[np.newaxis, :, :],
        "after_rnas": after_rnas[np.newaxis, :, :],
        "after_bound_enzymes": after_bound[np.newaxis, :, :],
    }


@_bind_legacy_oracle("_TRANSLATION_ORACLE_PATH")
def _load_translation_oracle() -> dict[str, Any]:
    if not _TRANSLATION_ORACLE_PATH.exists():
        raise FileNotFoundError(f"Missing Translation oracle fixture: {_TRANSLATION_ORACLE_PATH}")

    with np.load(_TRANSLATION_ORACLE_PATH, allow_pickle=False) as payload:
        before_substrates_raw = np.asarray(payload["state_before__substrates"], dtype=np.float64)[:, 0, :]
        after_substrates_raw = np.asarray(payload["states_after__substrates"], dtype=np.float64)[:, 0, :]
        before_enzymes = np.asarray(payload["state_before__enzymes"], dtype=np.float64)[:, 0, :]
        before_bound = np.asarray(payload["state_before__boundEnzymes"], dtype=np.float64)[:, 0, :]
        before_monomers = np.asarray(payload["state_before__monomers"], dtype=np.float64)[:, 0, :]
        before_mrnas = np.asarray(payload["state_before__mRNAs"], dtype=np.float64)[:, 0, :]
        after_monomers = np.asarray(payload["states_after__monomers"], dtype=np.float64)[:, 0, :]
        after_bound = np.asarray(payload["states_after__boundEnzymes"], dtype=np.float64)[:, 0, :]

    before_substrates = _project_translation_substrate_cube(before_substrates_raw)
    after_substrates = _project_translation_substrate_cube(after_substrates_raw)
    return {
        "process": "Translation",
        "oracle_path": _TRANSLATION_ORACLE_PATH,
        "canonical_seed_count": 1,
        "n_ticks_available": int(before_substrates.shape[0]),
        "before_substrates": before_substrates[np.newaxis, :, :],
        "before_enzymes": before_enzymes[np.newaxis, :, :],
        "before_bound_enzymes": before_bound[np.newaxis, :, :],
        "before_monomers": before_monomers[np.newaxis, :, :],
        "before_mrnas": before_mrnas[np.newaxis, :, :],
        "after_substrates": after_substrates[np.newaxis, :, :],
        "after_monomers": after_monomers[np.newaxis, :, :],
        "after_bound_enzymes": after_bound[np.newaxis, :, :],
    }


@_bind_legacy_oracle("_RNA_DECAY_ORACLE_PATH")
def _load_rna_decay_oracle() -> dict[str, Any]:
    if not _RNA_DECAY_ORACLE_PATH.exists():
        raise FileNotFoundError(f"Missing RNADecay oracle fixture: {_RNA_DECAY_ORACLE_PATH}")

    with np.load(_RNA_DECAY_ORACLE_PATH, allow_pickle=False) as payload:
        before_substrates = np.asarray(payload["state_before__substrates"], dtype=np.float64)[:, 0, :]
        before_enzymes = np.asarray(payload["state_before__enzymes"], dtype=np.float64)[:, 0, :]
        before_bound = np.asarray(payload["state_before__boundEnzymes"], dtype=np.float64)[:, 0, :]
        before_rnas = np.asarray(payload["state_before__RNAs"], dtype=np.float64)[:, 0, :]
        after_substrates = np.asarray(payload["states_after__substrates"], dtype=np.float64)[:, 0, :]
        after_rnas = np.asarray(payload["states_after__RNAs"], dtype=np.float64)[:, 0, :]

    return {
        "process": "RNADecay",
        "oracle_path": _RNA_DECAY_ORACLE_PATH,
        "canonical_seed_count": 1,
        "n_ticks_available": int(before_substrates.shape[0]),
        "before_substrates": before_substrates[np.newaxis, :, :],
        "before_enzymes": before_enzymes[np.newaxis, :, :],
        "before_bound_enzymes": before_bound[np.newaxis, :, :],
        "before_rnas": before_rnas[np.newaxis, :, :],
        "after_substrates": after_substrates[np.newaxis, :, :],
        "after_rnas": after_rnas[np.newaxis, :, :],
    }


@_bind_legacy_oracle("_PROTEIN_DECAY_ORACLE_PATH")
def _load_protein_decay_oracle() -> dict[str, Any]:
    if not _PROTEIN_DECAY_ORACLE_PATH.exists():
        raise FileNotFoundError(f"Missing ProteinDecay oracle fixture: {_PROTEIN_DECAY_ORACLE_PATH}")

    with np.load(_PROTEIN_DECAY_ORACLE_PATH, allow_pickle=False) as payload:
        before_substrates = np.asarray(payload["state_before__substrates"], dtype=np.float64)[:, 0, :]
        before_enzymes = np.asarray(payload["state_before__enzymes"], dtype=np.float64)[:, 0, :]
        before_monomers_raw = np.asarray(payload["state_before__monomers"], dtype=np.float64)
        before_complexs_raw = np.asarray(payload["state_before__complexs"], dtype=np.float64)
        after_substrates = np.asarray(payload["states_after__substrates"], dtype=np.float64)[:, 0, :]
        after_monomers_raw = np.asarray(payload["states_after__monomers"], dtype=np.float64)
        after_complexs_raw = np.asarray(payload["states_after__complexs"], dtype=np.float64)

    before_monomers = _project_protein_decay_monomer_cube(before_monomers_raw)
    before_complexs = _project_protein_decay_complex_cube(before_complexs_raw)
    after_monomers = _project_protein_decay_monomer_cube(after_monomers_raw)
    after_complexs = _project_protein_decay_complex_cube(after_complexs_raw)

    return {
        "process": "ProteinDecay",
        "oracle_path": _PROTEIN_DECAY_ORACLE_PATH,
        "canonical_seed_count": 1,
        "n_ticks_available": int(before_substrates.shape[0]),
        "before_substrates": before_substrates[np.newaxis, :, :],
        "before_enzymes": before_enzymes[np.newaxis, :, :],
        "before_monomers": before_monomers[np.newaxis, :, :],
        "before_complexs": before_complexs[np.newaxis, :, :],
        "after_substrates": after_substrates[np.newaxis, :, :],
        "after_monomers": after_monomers[np.newaxis, :, :],
        "after_complexs": after_complexs[np.newaxis, :, :],
    }


def _load_protein_modification_oracle() -> dict[str, Any]:
    raise FileNotFoundError(
        "ProteinModification has no dedicated legacy single-seed loader; "
        "use per_process_traces_v2 ensemble inputs."
    )


def _load_protein_folding_oracle() -> dict[str, Any]:
    raise FileNotFoundError(
        "ProteinFolding has no dedicated legacy single-seed loader; "
        "use per_process_traces_v2 ensemble inputs."
    )


def _load_protein_translocation_oracle() -> dict[str, Any]:
    raise FileNotFoundError(
        "ProteinTranslocation has no dedicated legacy single-seed loader; "
        "use per_process_traces_v2 ensemble inputs."
    )


def _load_ribosome_assembly_oracle() -> dict[str, Any]:
    raise FileNotFoundError(
        "RibosomeAssembly has no dedicated legacy single-seed loader; "
        "use per_process_traces_v2 ensemble inputs."
    )


def _load_macromol_oracle() -> dict[str, Any]:
    raise FileNotFoundError(
        "MacromolecularComplexation has no dedicated legacy single-seed loader; "
        "use per_process_traces_v2 ensemble inputs."
    )


@_bind_legacy_oracle("_CYTOKINESIS_ORACLE_PATH")
def _load_cytokinesis_oracle() -> dict[str, Any]:
    if not _CYTOKINESIS_ORACLE_PATH.exists():
        raise FileNotFoundError(f"Missing Cytokinesis oracle fixture: {_CYTOKINESIS_ORACLE_PATH}")

    with np.load(_CYTOKINESIS_ORACLE_PATH, allow_pickle=False) as payload:
        before_substrates = np.asarray(payload["state_before__substrates"], dtype=np.float64)[:, 0, :]
        after_substrates = np.asarray(payload["states_after__substrates"], dtype=np.float64)[:, 0, :]
        before_enzymes = np.asarray(payload["state_before__enzymes"], dtype=np.float64)[:, 0, :]
        before_bound = np.asarray(payload["state_before__boundEnzymes"], dtype=np.float64)[:, 0, :]

    return {
        "process": "Cytokinesis",
        "oracle_path": _CYTOKINESIS_ORACLE_PATH,
        "canonical_seed_count": 1,
        "n_ticks_available": int(before_substrates.shape[0]),
        "before_substrates": before_substrates[np.newaxis, :, :],
        "after_substrates": after_substrates[np.newaxis, :, :],
        "before_enzymes": before_enzymes[np.newaxis, :, :],
        "before_bound_enzymes": before_bound[np.newaxis, :, :],
    }


def _concatenate_channel_cubes(*segments: np.ndarray) -> np.ndarray:
    arrays = [np.asarray(segment, dtype=np.float64) for segment in segments]
    return np.asarray(np.concatenate(arrays, axis=2), dtype=np.float64)


def _concatenate_rna_channels(*segments: np.ndarray) -> np.ndarray:
    return _concatenate_channel_cubes(*segments)


def _split_rna_vector(vector: np.ndarray, segment_lengths: tuple[int, ...]) -> tuple[np.ndarray, ...]:
    arr = np.asarray(vector, dtype=np.float64).reshape(-1)
    expected = int(sum(segment_lengths))
    if arr.size != expected:
        raise ValueError(f"RNA vector length mismatch: got {arr.size}, expected {expected}")
    offsets: list[int] = [0]
    for length in segment_lengths:
        offsets.append(offsets[-1] + int(length))
    return tuple(arr[offsets[idx] : offsets[idx + 1]] for idx in range(len(segment_lengths)))


def _replace_active_rna_wids(
    *,
    full_before: np.ndarray,
    full_wids: tuple[str, ...],
    active_after: np.ndarray,
    active_wids: list[str] | tuple[str, ...],
) -> np.ndarray:
    out = np.asarray(full_before, dtype=np.float64).reshape(-1).copy()
    active_arr = np.asarray(active_after, dtype=np.float64).reshape(-1)
    active_ids = [str(wid) for wid in active_wids]
    if active_arr.size != len(active_ids):
        raise ValueError(
            f"Active RNA vector/WID mismatch: len(vector)={active_arr.size} len(wids)={len(active_ids)}"
        )
    index_by_wid = {str(wid): idx for idx, wid in enumerate(full_wids)}
    for idx, wid in enumerate(active_ids):
        full_idx = index_by_wid.get(wid)
        if full_idx is not None:
            out[full_idx] = float(active_arr[idx])
    return out


@lru_cache(maxsize=1)
def _rna_processing_channel_metadata() -> dict[str, Any]:
    unprocessed_wids = tuple(load_fixture_channel_wids("RNAProcessing", "unprocessedRNAs"))
    raw_processed_wids = tuple(load_fixture_channel_wids("RNAProcessing", "processedRNAs"))
    intergenic_wids = tuple(load_fixture_channel_wids("RNAProcessing", "intergenicRNAs"))
    unprocessed_set = set(unprocessed_wids)
    processed_state_wids = tuple(
        f"processed::{wid}" if wid in unprocessed_set else wid
        for wid in raw_processed_wids
    )
    return {
        "unprocessed_wids": unprocessed_wids,
        "processed_state_wids": processed_state_wids,
        "intergenic_wids": intergenic_wids,
        "primary_wids": tuple(unprocessed_wids + processed_state_wids + intergenic_wids),
    }


@lru_cache(maxsize=1)
def _rna_modification_channel_metadata() -> dict[str, Any]:
    unmodified_wids = tuple(load_fixture_channel_wids("RNAModification", "unmodifiedRNAs"))
    modified_wids = tuple(load_fixture_channel_wids("RNAModification", "modifiedRNAs"))
    return {
        "unmodified_wids": unmodified_wids,
        "modified_wids": modified_wids,
        "primary_wids": tuple(unmodified_wids + modified_wids),
    }


@lru_cache(maxsize=1)
def _trna_aminoacylation_channel_metadata() -> dict[str, Any]:
    free_wids = tuple(load_fixture_channel_wids("tRNAAminoacylation", "freeRNAs"))
    amino_wids = tuple(load_fixture_channel_wids("tRNAAminoacylation", "aminoacylatedRNAs"))
    return {
        "free_wids": free_wids,
        "aminoacylated_wids": amino_wids,
        "primary_wids": tuple(free_wids + amino_wids),
    }


@cache
def _metabolism_model() -> Any:
    return m1_karr_metabolism.load_default()


@cache
def _metabolism_dynamics() -> Any:
    # Day-38: pre-load dynamics inputs outside SUT-oracle guard since
    # dynamic_bounds=True needs the karr_native_m1_dynamics fixture.
    from opencell.m1 import calc_flux_bounds as cfb
    return cfb.load_default_dynamics()


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _metabolism_process(seed: int) -> KarrMetabolismProcess:
    # Day-38: dynamic_bounds=True + Karr's 4-step substrate writeback enabled.
    # See docs/phase_f/METABOLISM_FIX_DESIGN.md for rationale.
    # Day-40: solver="glpk" matches Karr 2012's GLPK MEX. On the degenerate
    # biomass-objective LP (cond ~ 6.7e+12 at the allocated state) HiGHS picks
    # different vertices from GLPK and produces a ~6.7x larger flux L1 gap
    # vs the recorded Karr trace. See docs/phase_f/METABOLISM_FIX_DESIGN.md
    # and scripts/probe_glpk_vs_highs_metab.py for the empirical comparison.
    # NOTE: pFBA was tested Day-40 and rejected — although biologically
    # equivalent (growth bit-matches Karr to 10ppm), the minimum-|flux|
    # solution writes substrates very differently from Karr's recorded
    # GLPK 4.x basis. Substrate writeback L1 went UP from 81K (GLPK-only)
    # to 143K (worse than HiGHS at 130K). Kept solve_fba(pfba=...) as an
    # available experiment flag but disabled here.
    model = _metabolism_model()
    dyn = _metabolism_dynamics()
    with forbid_sut_oracle_file_io():
        process = KarrMetabolismProcess({
            "rng_seed": int(seed),
            "model": model,
            "dynamic_bounds": True,
            "enable_karr_substrate_writeback": True,
            "dynamics_inputs": dyn,
            "solver": "glpk",
        })
    # Day-43 Part 2: L2.2 Metabolism gates on FVA feasibility (W1 retained as diagnostic).
    process.l2_2_metric_type = "fva_feasibility"
    return process


@cache
def _translation_model() -> Any:
    return m3_karr_translation.load_default()


@cache
def _transcription_kinetics_model() -> Any:
    return m2_karr_transcription.calibrated_chassis_model(m2_karr_transcription.load_default())


@cache
def _transcription_mechanism_inputs() -> Any:
    return m2_karr_transcription_v2.load_default()


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _transcription_process(seed: int) -> KarrTranscriptionV3Process:
    kinetics_model = _transcription_kinetics_model()
    mechanism_inputs = _transcription_mechanism_inputs()
    with forbid_sut_oracle_file_io():
        return KarrTranscriptionV3Process(
            {
                "kinetics_model": kinetics_model,
                "mechanism_inputs": mechanism_inputs,
                "rng_seed": int(seed),
                "use_allocator_budget": True,
                "write_substrate_deltas": True,
            }
        )


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _translation_process(seed: int) -> KarrTranslationProcess:
    model = _translation_model()
    with forbid_sut_oracle_file_io():
        return KarrTranslationProcess({"rng_seed": int(seed), "model": model})


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _rna_decay_process(seed: int) -> RnaDecayLightProcess:
    with forbid_sut_oracle_file_io():
        return RnaDecayLightProcess({"rng_seed": int(seed)})


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _rna_processing_process(seed: int) -> KarrRNAProcessingProcess:
    metadata = _rna_processing_channel_metadata()
    with forbid_sut_oracle_file_io():
        process = KarrRNAProcessingProcess({"rng_seed": int(seed)})
    process.rna_primary_wids = list(metadata["primary_wids"])
    return process


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _rna_modification_process(seed: int) -> KarrRNAModificationProcess:
    metadata = _rna_modification_channel_metadata()
    with forbid_sut_oracle_file_io():
        process = KarrRNAModificationProcess({"rng_seed": int(seed)})
    process.rna_primary_wids = list(metadata["primary_wids"])
    return process


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _trna_aminoacylation_process(seed: int) -> KarrTRNAAminoacylationProcess:
    metadata = _trna_aminoacylation_channel_metadata()
    with forbid_sut_oracle_file_io():
        process = KarrTRNAAminoacylationProcess({"rng_seed": int(seed)})
    process.rna_primary_wids = list(metadata["primary_wids"])
    return process


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _protein_decay_process(seed: int) -> ProteinDecayLightProcess:
    with forbid_sut_oracle_file_io():
        return ProteinDecayLightProcess({"rng_seed": int(seed)})


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _protein_modification_process(seed: int) -> KarrProteinModificationProcess:
    with forbid_sut_oracle_file_io():
        process = KarrProteinModificationProcess({"rng_seed": int(seed)})
    process.monomer_wids = (
        list(process.all_unmodified_monomer_wids) + list(process.all_modified_monomer_wids)
    )
    return process


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _protein_folding_process(seed: int) -> KarrProteinFoldingProcess:
    with forbid_sut_oracle_file_io():
        process = KarrProteinFoldingProcess({"rng_seed": int(seed)})
    process.monomer_wids = (
        list(process.unfolded_monomer_wids)
        + list(process.unfolded_complex_wids)
        + list(process.folded_monomer_wids)
        + list(process.folded_complex_wids)
    )
    return process


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _protein_translocation_process(seed: int) -> KarrProteinTranslocationProcess:
    with forbid_sut_oracle_file_io():
        return KarrProteinTranslocationProcess({"rng_seed": int(seed)})


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _ribosome_assembly_process(seed: int) -> KarrRibosomeAssemblyProcess:
    with forbid_sut_oracle_file_io():
        process = KarrRibosomeAssemblyProcess({"rng_seed": int(seed)})
    process.rna_wids = list(process.rna_subunit_wids)
    return process


@lru_cache(maxsize=1)
def _macromol_channel_metadata() -> dict[str, Any]:
    fixture_path = _REPO_ROOT / "data" / "karr_fixtures" / "per_process" / "MacromolecularComplexation_flat.mat"
    if not fixture_path.exists() and _REPO_ROOT == _ACTUAL_REPO_ROOT:
        for candidate in (
            Path("E:/opencell/data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat"),
            Path("/mnt/e/opencell/data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat"),
        ):
            if candidate.exists():
                fixture_path = candidate
                break
    fixture = loadmat(str(fixture_path), squeeze_me=True, struct_as_record=False)["data"].fixture
    substrate_wids = tuple(str(x) for x in np.asarray(fixture.substrateWholeCellModelIDs, dtype=object).reshape(-1))
    monomer_indices = tuple(
        sorted(
            {
                int(value) - 1
                for value in np.asarray(fixture.substrateMonomerLocalIndexs, dtype=np.int64).reshape(-1)
                if int(value) > 0
            }
        )
    )
    return {
        "substrate_wids": substrate_wids,
        "monomer_indices": monomer_indices,
        "monomer_wids": tuple(substrate_wids[idx] for idx in monomer_indices),
    }


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _macromol_process(seed: int) -> MacromolecularComplexationProcess:
    metadata = _macromol_channel_metadata()
    with forbid_sut_oracle_file_io():
        process = MacromolecularComplexationProcess({"rng_seed": int(seed)})
    process.monomer_wids = list(metadata["monomer_wids"])
    process.monomer_indices = np.asarray(metadata["monomer_indices"], dtype=np.int64)
    return process


@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _cytokinesis_process(seed: int) -> KarrCytokinesisProcess:
    with forbid_sut_oracle_file_io():
        return KarrCytokinesisProcess(
            {
                "rng_seed": int(seed),
                # Avoid the trace_path open during __init__ which would otherwise
                # trigger forbid_sut_oracle_file_io. The trace tick count is only
                # used to default active_division_rate; we provide that explicitly.
                "trace_path": "",
                "active_division_rate_per_s": 0.01,
            }
        )


def _sample_seed(seed: int, tick: int) -> int:
    ss = np.random.SeedSequence([L2_2_VALIDATION_SEED, int(seed), int(tick)])
    return int(ss.generate_state(1, dtype=np.uint32)[0])


def _tick_dispatch() -> dict[str, Any]:
    return {
        "Metabolism": _run_metabolism_tick,
        "Translation": _run_translation_tick,
        "Transcription": _run_transcription_tick,
        "RNADecay": _run_rna_decay_tick,
        "RNAProcessing": _run_rna_processing_tick,
        "RNAModification": _run_rna_modification_tick,
        "tRNAAminoacylation": _run_trna_aminoacylation_tick,
        "ProteinModification": _run_protein_modification_tick,
        "ProteinFolding": _run_protein_folding_tick,
        "ProteinTranslocation": _run_protein_translocation_tick,
        "ProteinDecay": _run_protein_decay_tick,
        "ProteinProcessingI": _run_protein_processing_i_tick,
        "ProteinProcessingII": _run_protein_processing_ii_tick,
        "RibosomeAssembly": _run_ribosome_assembly_tick,
        "MacromolecularComplexation": _run_macromol_tick,
        "Cytokinesis": _run_cytokinesis_tick,
        "DNASupercoiling": _run_dna_supercoiling_tick,
        "Replication": _run_replication_tick,
        "DNARepair": _run_dna_repair_tick,
        "ReplicationInitiation": _run_replication_initiation_tick,
    }


def run_oc_tick(process_name: str, seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    runners = _tick_dispatch()
    runner = runners.get(process_name)
    if runner is None:
        raise ValueError(f"Unsupported Design-A process {process_name!r}.")
    return runner(seed=int(seed), tick=int(tick), state=state)


def _run_metabolism_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell Metabolism tick from a prepared state snapshot."""
    process = _metabolism_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="boundEnzymes",
        vector=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    oc_after = project_observable_from_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        wids=substrate_wids,
        bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
    )
    return {
        "substrates": np.asarray(oc_after, dtype=np.float64),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_transcription_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell Transcription tick from a prepared state snapshot."""
    process = _transcription_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    rna_wids = list(state["rna_wids"])

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="boundEnzymes",
        vector=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="RNAs",
        vector=np.asarray(state["oracle_before_rnas"], dtype=np.float64),
        wids=rna_wids,
        store_path_override=_RNA_STORE_PATH_OVERRIDE,
    )
    # Day-37 PM: removed overlay_trace_after_hint for substrates/boundEnzymes/RNAs.
    # The hint feed turned this runner into oracle laundering for Transcription's
    # CHEMISTRY_BYPASS short-circuit (it echoed the hinted next-state back as
    # output, producing tautological PASSes). Per Day-37 L2.2 strict-rubric
    # baseline (LAUNDERED_VIA_HINT_FEED bucket), the honest behavior is to NOT
    # feed the trace_after_hint and let biology compute its own output.
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            ),
            dtype=np.float64,
        ),
        "RNAs": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="RNAs",
                wids=rna_wids,
                bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
                store_path_override=_RNA_STORE_PATH_OVERRIDE,
            ),
            dtype=np.float64,
        ),
        "boundEnzymes": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="boundEnzymes",
                wids=enzyme_wids,
                bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            ),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_translation_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell Translation tick from a prepared state snapshot."""
    process = _translation_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    monomer_wids = list(state["monomer_wids"])
    mrna_wids = list(state["mrna_wids"])

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="boundEnzymes",
        vector=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="monomers",
        vector=np.asarray(state["oracle_before_monomers"], dtype=np.float64),
        wids=monomer_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="mRNAs",
        vector=np.asarray(state["oracle_before_mrnas"], dtype=np.float64),
        wids=mrna_wids,
        store_path_override=_TRANSLATION_MRNA_STORE_PATH_OVERRIDE,
    )
    # Day-37 PM: removed overlay_trace_after_hint for substrates/monomers/
    # boundEnzymes. The hint feed turned this runner into oracle laundering
    # for Translation's REPLAY_GUARD short-circuit. Per Day-37 L2.2 strict-
    # rubric baseline (LAUNDERED_VIA_HINT_FEED bucket), the honest behavior
    # is to NOT feed the trace_after_hint and let biology compute its own
    # output. Translation's REPLAY_GUARD is hint-gated and transparent
    # without a hint, so this exposes whatever biology actually does.
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            ),
            dtype=np.float64,
        ),
        "monomers": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="monomers",
                wids=monomer_wids,
                bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            ),
            dtype=np.float64,
        ),
        "boundEnzymes": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="boundEnzymes",
                wids=enzyme_wids,
                bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            ),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _overlay_rna_decay_slot_counts(
    *,
    state: dict[str, Any],
    vector: np.ndarray,
    wids: list[str],
) -> None:
    state[_RNA_SLOT_COUNTS_STATE_KEY] = np.asarray(vector, dtype=np.float64).reshape(-1).copy()
    state[_RNA_SLOT_WIDS_STATE_KEY] = tuple(str(wid) for wid in wids)


def _apply_rna_decay_slot_update(*, process: Any, state: dict[str, Any]) -> None:
    slot_counts = state.get(_RNA_SLOT_COUNTS_STATE_KEY)
    slot_delta = getattr(process, "_last_rna_delta_vector", None)
    if slot_counts is None or slot_delta is None:
        return

    counts_arr = np.asarray(slot_counts, dtype=np.float64).reshape(-1)
    delta_arr = np.asarray(slot_delta, dtype=np.float64).reshape(-1)
    if counts_arr.shape != delta_arr.shape:
        raise ValueError(
            "RNADecay slot-count update shape mismatch: "
            f"counts={counts_arr.shape} delta={delta_arr.shape}"
        )
    state[_RNA_SLOT_COUNTS_STATE_KEY] = counts_arr + delta_arr


def _project_rna_decay_slot_counts(
    *,
    process: Any,
    state: dict[str, Any],
    wids: list[str],
    bound_enzymes_before: np.ndarray | None,
) -> np.ndarray:
    slot_counts = state.get(_RNA_SLOT_COUNTS_STATE_KEY)
    slot_wids = state.get(_RNA_SLOT_WIDS_STATE_KEY)
    if slot_counts is not None:
        counts_arr = np.asarray(slot_counts, dtype=np.float64).reshape(-1)
        if counts_arr.size == len(wids) and (
            slot_wids is None or tuple(str(wid) for wid in wids) == tuple(slot_wids)
        ):
            return counts_arr

    return np.asarray(
        project_observable_from_state(
            process=process,
            state=state,
            observable="RNAs",
            wids=wids,
            bound_enzymes_before=bound_enzymes_before,
            store_path_override=_RNA_STORE_PATH_OVERRIDE,
        ),
        dtype=np.float64,
    )


def _run_rna_decay_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell RNADecay tick from a prepared state snapshot."""
    process = _rna_decay_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    rna_wids = list(state["rna_wids"])

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="RNAs",
        vector=np.asarray(state["oracle_before_rnas"], dtype=np.float64),
        wids=rna_wids,
        store_path_override=_RNA_STORE_PATH_OVERRIDE,
    )
    _overlay_rna_decay_slot_counts(
        state=runtime_state,
        vector=np.asarray(state["oracle_before_rnas"], dtype=np.float64),
        wids=rna_wids,
    )
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    _apply_rna_decay_slot_update(process=process, state=runtime_state)
    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            ),
            dtype=np.float64,
        ),
        "RNAs": np.asarray(
            _project_rna_decay_slot_counts(
                process=process,
                state=runtime_state,
                wids=rna_wids,
                bound_enzymes_before=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            ),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_rna_processing_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run a fresh RNAProcessing sample from captured-before source inputs."""
    process = _rna_processing_process.__wrapped__(_sample_seed(seed, tick))
    metadata = _rna_processing_channel_metadata()
    assert list(state["substrate_wids"]) == list(process.substrate_wids)
    assert list(state["enzyme_wids"]) == list(process.enzyme_wids)
    unprocessed_before, processed_before, intergenic_before = _split_rna_vector(
        np.asarray(state["oracle_before_rnas"], dtype=np.float64),
        (
            len(metadata["unprocessed_wids"]),
            len(metadata["processed_state_wids"]),
            len(metadata["intergenic_wids"]),
        ),
    )

    before = {
        "substrates": state["oracle_before_substrates"],
        "enzymes": state["oracle_before_enzymes"],
        "boundEnzymes": state["oracle_before_bound_enzymes"],
        "unprocessedRNAs": unprocessed_before, "processedRNAs": processed_before,
        "intergenicRNAs": intergenic_before,
    }
    runtime_state = _rna_source_before_state(process, before)
    _assert_rna_source_inputs(process, runtime_state, before)
    execute_rna_update(process, runtime_state)
    after = _project_rna_source_state(process, runtime_state)
    return {
        "substrates": after["substrates"],
        "RNAs": np.concatenate([after["unprocessedRNAs"], after["processedRNAs"],
                                after["intergenicRNAs"]]),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_rna_modification_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run a fresh sample of all 347 RM source forms, without cached execution."""
    process = _rna_modification_process.__wrapped__(_sample_seed(seed, tick))
    metadata = _rna_modification_channel_metadata()
    assert list(state["substrate_wids"]) == list(process.substrate_wids)
    assert list(state["enzyme_wids"]) == list(process.enzyme_wids)
    full_unmodified_before, full_modified_before = _split_rna_vector(
        np.asarray(state["oracle_before_rnas"], dtype=np.float64),
        (
            len(metadata["unmodified_wids"]),
            len(metadata["modified_wids"]),
        ),
    )
    before = {
        "substrates": state["oracle_before_substrates"],
        "enzymes": state["oracle_before_enzymes"],
        "boundEnzymes": state["oracle_before_bound_enzymes"],
        "unmodifiedRNAs": full_unmodified_before, "modifiedRNAs": full_modified_before,
    }
    runtime_state = _rna_source_before_state(process, before)
    _assert_rna_source_inputs(process, runtime_state, before)
    execute_rna_update(process, runtime_state)
    after = _project_rna_source_state(process, runtime_state)
    return {
        "substrates": after["substrates"],
        "RNAs": np.asarray(
            np.concatenate([after["unmodifiedRNAs"], after["modifiedRNAs"]]),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_trna_aminoacylation_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell tRNAAminoacylation tick from a prepared state snapshot."""
    process = _trna_aminoacylation_process(_sample_seed(seed, tick))
    metadata = _trna_aminoacylation_channel_metadata()
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    bound_enzymes_before = np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64)
    free_before, aminoacylated_before = _split_rna_vector(
        np.asarray(state["oracle_before_rnas"], dtype=np.float64),
        (
            len(metadata["free_wids"]),
            len(metadata["aminoacylated_wids"]),
        ),
    )

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="freeRNAs",
        vector=free_before,
        wids=list(process.free_rna_wids),
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="aminoacylatedRNAs",
        vector=aminoacylated_before,
        wids=list(process.aminoacylated_rna_wids),
    )
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)

    free_after = project_observable_from_state(
        process=process,
        state=runtime_state,
        observable="freeRNAs",
        wids=list(process.free_rna_wids),
        bound_enzymes_before=bound_enzymes_before,
    )
    aminoacylated_after = project_observable_from_state(
        process=process,
        state=runtime_state,
        observable="aminoacylatedRNAs",
        wids=list(process.aminoacylated_rna_wids),
        bound_enzymes_before=bound_enzymes_before,
    )
    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=bound_enzymes_before,
            ),
            dtype=np.float64,
        ),
        "RNAs": np.asarray(
            np.concatenate([free_after, aminoacylated_after]),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_protein_modification_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Sample the source-only PM transition on its full registered 482+482 surface."""
    from opencell.vivarium.protein_state import COMPARTMENTS, MIGRATED_WIDS

    sample_seed = _sample_seed(seed, tick)
    # A repeated validation sample must not reuse an already-advanced cached RNG.
    # Retain the bounded factory for metadata, but construct a fresh owner per sample.
    process = _protein_modification_process.__wrapped__(sample_seed)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    assert substrate_wids == list(process.substrate_wids)
    assert enzyme_wids == list(process.enzyme_wids)
    unmodified_wids = list(process.all_unmodified_monomer_wids)
    modified_wids = list(process.all_modified_monomer_wids)
    full_n = len(unmodified_wids)
    raw = np.asarray(state["oracle_before_monomers"], dtype=np.float64).reshape(-1)
    assert raw.size == len(unmodified_wids) + len(modified_wids)
    assert list(state.get("monomer_wids", unmodified_wids + modified_wids)) == (
        unmodified_wids + modified_wids
    )
    substrates_before = np.asarray(state["oracle_before_substrates"], dtype=np.float64)
    enzymes_before = np.asarray(state["oracle_before_enzymes"], dtype=np.float64)
    assert substrates_before.shape == (len(substrate_wids),)
    assert enzymes_before.shape == (len(enzyme_wids),)
    bound_enzymes_before = np.asarray(
        state.get("oracle_before_bound_enzymes", np.zeros(len(enzyme_wids), dtype=np.float64)),
        dtype=np.float64,
    )
    runtime_state: dict[str, Any] = {
        "substrates": dict(zip(substrate_wids, map(float, substrates_before), strict=True)),
        "substrates_allocated": {
            process.name: dict(zip(substrate_wids, map(float, substrates_before), strict=True))
        },
        "protein": {
            "counts": {},
            "unmodified_counts": {},
            "modified_counts": {},
            "compartment_counts": {
                form: {wid: dict.fromkeys(COMPARTMENTS, 0.0) for wid in MIGRATED_WIDS}
                for form in ("folded", "mature")
            },
        },
        "complex": {"counts": {}},
        "boundEnzymes": dict(zip(enzyme_wids, map(float, bound_enzymes_before), strict=True)),
    }
    for i, wid in enumerate(enzyme_wids):
        port = "complex" if wid in process.complex_enzyme_wids else "protein"
        runtime_state[port]["counts"][wid] = float(enzymes_before[i])
    for form, branch, wids, values in (
        ("folded", "unmodified_counts", unmodified_wids, raw[:full_n]),
        ("mature", "modified_counts", modified_wids, raw[full_n:]),
    ):
        for wid, value in zip(wids, values, strict=True):
            if wid in MIGRATED_WIDS:
                compartment = process.migrated_compartment_by_wid[wid]
                runtime_state["protein"]["compartment_counts"][form][wid][compartment] = float(value)
            else:
                runtime_state["protein"][branch][wid] = float(value)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)

    def monomer_after(form: str, branch: str, wids: list[str]) -> np.ndarray:
        return np.asarray([
            runtime_state["protein"]["compartment_counts"][form][wid][process.migrated_compartment_by_wid[wid]]
            if wid in MIGRATED_WIDS else runtime_state["protein"][branch][wid]
            for wid in wids
        ], dtype=np.float64)

    return {
        "substrates": np.asarray(
            [runtime_state["substrates"][wid] for wid in substrate_wids], dtype=np.float64
        ),
        "monomers": np.concatenate([
            monomer_after("folded", "unmodified_counts", unmodified_wids),
            monomer_after("mature", "modified_counts", modified_wids),
        ]),
        "sample_seed": sample_seed,
    }


def _run_protein_folding_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run the public process from four complete, distinct source-form blocks."""
    from l2_replay_common import (
        _folding_source_axes,
        _folding_source_check_counts,
        _folding_source_validate_before,
    )

    process = _protein_folding_process(_sample_seed(seed, tick))
    axes = _folding_source_axes(process)
    forms = ("unfoldedMonomers", "unfoldedComplexs", "foldedMonomers", "foldedComplexs")
    required_payload = (
        "oracle_before_substrates",
        "oracle_before_enzymes",
        "oracle_before_bound_enzymes",
        "oracle_before_monomers",
    )
    missing = [name for name in required_payload if name not in state]
    if missing:
        raise ValueError(f"ProteinFolding missing source-before payload: {missing}")
    for key, expected in (
        ("substrate_wids", axes["substrates"]),
        ("enzyme_wids", axes["enzymes"]),
        ("monomer_wids", process.monomer_wids),
    ):
        if list(state.get(key, ())) != expected:
            raise ValueError(f"ProteinFolding {key} source WID axis mismatch")
    combined = _folding_source_check_counts(state["oracle_before_monomers"], "monomers before")
    if combined.shape != (sum(len(axes[name]) for name in forms),):
        raise ValueError(
            f"ProteinFolding four-form source length/shape mismatch: {combined.shape}"
        )
    before = {
        "substrates": np.asarray(state["oracle_before_substrates"]),
        "enzymes": np.asarray(state["oracle_before_enzymes"]),
        "boundEnzymes": np.asarray(state["oracle_before_bound_enzymes"]),
    }
    offset = 0
    for name in forms:
        length = len(axes[name])
        before[name] = combined[offset : offset + length]
        offset += length
    for name, key in (
        ("unfoldedComplexs", "oracle_before_unfolded_complexs"),
        ("foldedComplexs", "oracle_before_folded_complexs"),
    ):
        if key in state:
            explicit = _folding_source_check_counts(state[key], name)
            if explicit.shape != before[name].shape or not np.array_equal(explicit, before[name]):
                raise ValueError(f"ProteinFolding {name} explicit source shape/axis mismatch")
    _folding_source_validate_before(process, before)
    runtime_state = build_state_template(process)
    for name in axes:
        overlay_observable_into_state(
            process=process,
            state=runtime_state,
            observable=name,
            vector=before[name],
            wids=axes[name],
        )
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    after = {
        name: project_observable_from_state(
            process=process,
            state=runtime_state,
            observable=name,
            wids=axes[name],
            bound_enzymes_before=before["boundEnzymes"],
        )
        for name in ("substrates", *forms)
    }
    return {
        "substrates": after["substrates"],
        "monomers": np.concatenate([after[name] for name in forms]),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_protein_translocation_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell ProteinTranslocation tick from a prepared state snapshot."""
    process = _protein_translocation_process.__wrapped__(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    monomer_wids = list(state["monomer_wids"])
    bound_enzymes_before = np.asarray(
        state.get("oracle_before_bound_enzymes", np.zeros(len(enzyme_wids), dtype=np.float64)),
        dtype=np.float64,
    )

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="monomers",
        vector=np.asarray(state["oracle_before_monomers"], dtype=np.float64),
        wids=monomer_wids,
    )
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=bound_enzymes_before,
            ),
            dtype=np.float64,
        ),
        "monomers": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="monomers",
                wids=monomer_wids,
                bound_enzymes_before=bound_enzymes_before,
                # Positions outside the translocation authority pass through
                # exactly; only the authority WIDs take the process's update.
                before_vector=np.asarray(state["oracle_before_monomers"], dtype=np.float64),
            ),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _coerce_protein_decay_matrix(
    raw: Any,
    n_rows: int,
    n_comps: int,
) -> np.ndarray:
    """Convert raw Karr HDF5 `(n_comps, n_rows)`, `(n_rows, n_comps)`, or flat vector
    into `(n_rows, n_comps)` float64 matrix."""
    arr = np.asarray(raw, dtype=np.float64)
    if arr.shape == (n_rows, n_comps):
        return arr.copy()
    if arr.shape == (n_comps, n_rows):
        return arr.T.copy()
    if arr.size == n_rows * n_comps:
        return arr.reshape(n_comps, n_rows).T.copy()
    raise ValueError(
        f"Unexpected ProteinDecay raw state shape {arr.shape}; expected "
        f"({n_comps}, {n_rows}) or ({n_rows}, {n_comps})"
    )


def _overlay_protein_decay_form_matrix(
    store: dict[str, dict[str, list[float]]],
    matrix: np.ndarray,
    row_lookup: tuple[tuple[str, str], ...],
) -> None:
    """Populate nonzero rows of a `(n_rows, n_comps)` matrix into `{form_name: {wid: [6]}}`."""
    nz_rows = np.flatnonzero(np.any(matrix != 0.0, axis=1))
    for row_idx in nz_rows.tolist():
        form_name, wid = row_lookup[row_idx]
        if form_name and wid:
            store[form_name][wid] = [float(x) for x in matrix[row_idx, :].tolist()]


def _extract_protein_decay_form_matrix(
    store: dict[str, dict[str, Any]],
    n_rows: int,
    n_comps: int,
    form_indices: dict[str, np.ndarray],
    base_wids: list[str],
) -> np.ndarray:
    """Read `{form_name: {wid: [6]}}` back into a `(n_rows, n_comps)` float64 matrix."""
    out = np.zeros((n_rows, n_comps), dtype=np.float64)
    for form_name, rows in form_indices.items():
        form_store = store.get(form_name, {})
        if not isinstance(form_store, dict):
            continue
        for pos, row_idx in enumerate(rows.tolist()):
            vec = form_store.get(base_wids[pos])
            if vec is not None:
                out[int(row_idx), :] = vec
    return out


def _run_protein_decay_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell ProteinDecay tick from a prepared state snapshot."""
    process = _protein_decay_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    monomer_wids = list(state["monomer_wids"])
    complex_wids = list(state["complex_wids"])
    bound_enzymes_before = np.asarray(
        state.get("oracle_before_bound_enzymes", np.zeros(len(enzyme_wids), dtype=np.float64)),
        dtype=np.float64,
    )

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    if "oracle_before_bound_enzymes" in state:
        overlay_observable_into_state(
            process=process,
            state=runtime_state,
            observable="boundEnzymes",
            vector=bound_enzymes_before,
            wids=enzyme_wids,
        )

    raw_monomers = state.get("oracle_before_monomers_raw")
    raw_complexs = state.get("oracle_before_complexs_raw")
    raw_rnas = state.get("oracle_before_rnas_raw")
    use_full_state = raw_monomers is not None and raw_complexs is not None

    if use_full_state:
        n_comps = int(process._state_compartment_count)
        mono_mat = _coerce_protein_decay_matrix(
            raw_monomers, len(process.monomer_state_wids), n_comps
        )
        cplx_mat = _coerce_protein_decay_matrix(
            raw_complexs, len(process.complex_state_wids), n_comps
        )
        _overlay_protein_decay_form_matrix(
            runtime_state["monomers"], mono_mat, process._monomer_row_to_form_wid
        )
        _overlay_protein_decay_form_matrix(
            runtime_state["complexs"], cplx_mat, process._complex_row_to_form_wid
        )
        if raw_rnas is not None:
            rna_mat = _coerce_protein_decay_matrix(raw_rnas, len(process.rna_wids), n_comps)
            nz_rnas = np.flatnonzero(np.any(rna_mat != 0.0, axis=1))
            for row_idx in nz_rnas.tolist():
                runtime_state["RNAs"][process.rna_wids[row_idx]] = [
                    float(x) for x in rna_mat[row_idx, :].tolist()
                ]
    else:
        overlay_observable_into_state(
            process=process,
            state=runtime_state,
            observable="monomers",
            vector=np.asarray(state["oracle_before_monomers"], dtype=np.float64),
            wids=monomer_wids,
        )
        overlay_observable_into_state(
            process=process,
            state=runtime_state,
            observable="complexs",
            vector=np.asarray(state["oracle_before_complexs"], dtype=np.float64),
            wids=complex_wids,
        )

    # Do not feed ProteinDecay's measured channels back through trace_hint:
    # ProteinDecayLightProcess.next_update has a trace-hint replay path for
    # substrates/monomers/complexs, so doing so launders the oracle directly
    # into the projected output instead of measuring the SUT update.
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)

    if use_full_state:
        n_comps = int(process._state_compartment_count)
        mono_after_mat = _extract_protein_decay_form_matrix(
            runtime_state["monomers"],
            len(process.monomer_state_wids),
            n_comps,
            process.monomer_form_indices,
            process.monomer_base_wids,
        )
        cplx_after_mat = _extract_protein_decay_form_matrix(
            runtime_state["complexs"],
            len(process.complex_state_wids),
            n_comps,
            process.complex_form_indices,
            process.complex_base_wids,
        )
        monomers_out = project_trace_matrix_to_482(mono_after_mat.T)
        complexs_out = _project_protein_decay_complex_cube(
            cplx_after_mat.T[np.newaxis, :, :]
        )[0]
    else:
        monomers_out = np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="monomers",
                wids=monomer_wids,
                bound_enzymes_before=bound_enzymes_before,
            ),
            dtype=np.float64,
        )
        complexs_out = np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="complexs",
                wids=complex_wids,
                bound_enzymes_before=bound_enzymes_before,
            ),
            dtype=np.float64,
        )

    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=bound_enzymes_before,
            ),
            dtype=np.float64,
        ),
        "monomers": np.asarray(monomers_out, dtype=np.float64),
        "complexs": np.asarray(complexs_out, dtype=np.float64),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_ribosome_assembly_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell RibosomeAssembly tick from a prepared state snapshot."""
    process = _ribosome_assembly_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    monomer_wids = list(state["monomer_wids"])
    complex_wids = list(state["complex_wids"])
    rna_wids = list(state["rna_wids"])
    bound_enzymes_before = np.asarray(
        state.get("oracle_before_bound_enzymes", np.zeros(len(enzyme_wids), dtype=np.float64)),
        dtype=np.float64,
    )

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="monomers",
        vector=np.asarray(state["oracle_before_monomers"], dtype=np.float64),
        wids=monomer_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="complexs",
        vector=np.asarray(state["oracle_before_complexs"], dtype=np.float64),
        wids=complex_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="RNAs",
        vector=np.asarray(state["oracle_before_rnas"], dtype=np.float64),
        wids=rna_wids,
        store_path_override=_RNA_STORE_PATH_OVERRIDE,
    )
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=bound_enzymes_before,
            ),
            dtype=np.float64,
        ),
        "complexs": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="complexs",
                wids=complex_wids,
                bound_enzymes_before=bound_enzymes_before,
            ),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_macromol_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell MacromolecularComplexation tick from a prepared state snapshot."""
    process = _macromol_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    monomer_wids = list(state["monomer_wids"])
    complex_wids = list(state["complex_wids"])

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    # MacromolecularComplexation's logical monomer channel is the monomer-only
    # subset of the mixed substrate pool; keep it in the same underlying store.
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="monomers",
        vector=np.asarray(state["oracle_before_monomers"], dtype=np.float64),
        wids=monomer_wids,
        store_path_override=_MACROMOL_MONOMER_STORE_PATH_OVERRIDE,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="complexs",
        vector=np.asarray(state["oracle_before_complexs"], dtype=np.float64),
        wids=complex_wids,
    )
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=None,
            ),
            dtype=np.float64,
        ),
        "monomers": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="monomers",
                wids=monomer_wids,
                bound_enzymes_before=None,
                store_path_override=_MACROMOL_MONOMER_STORE_PATH_OVERRIDE,
            ),
            dtype=np.float64,
        ),
        "complexs": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="complexs",
                wids=complex_wids,
                bound_enzymes_before=None,
            ),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_cytokinesis_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell Cytokinesis tick from a prepared state snapshot.

    Cytokinesis has primary_channel=substrates per catalog. The SUT exposes 4 substrate
    WIDs (GTP, H, H2O, PI) but the Karr replay oracle only snapshots the 3 reaction
    byproducts (PI, H2O, H - GTP hydrolysis products). Project SUT output down to the
    3 oracle WIDs for the W1 comparison.

    The SUT writes substrates only when the division event fires within the tick's
    seed_window=[-50, 0] from division. Expected verdict at flat 100-tick replay is
    INSUFFICIENT_SAMPLES per catalog notes.
    """
    process = _cytokinesis_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    sut_substrate_wids = list(process._substrate_wids)
    oracle_substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    bound_enzymes_before = np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64)

    oracle_before_substrates = np.asarray(state["oracle_before_substrates"], dtype=np.float64)
    sut_before_substrates = np.zeros(len(sut_substrate_wids), dtype=np.float64)
    for oracle_idx, wid in enumerate(oracle_substrate_wids):
        if wid in sut_substrate_wids:
            sut_idx = sut_substrate_wids.index(wid)
            sut_before_substrates[sut_idx] = oracle_before_substrates[oracle_idx]

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=sut_before_substrates,
        wids=sut_substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="boundEnzymes",
        vector=bound_enzymes_before,
        wids=enzyme_wids,
    )
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)

    sut_substrates_after = np.asarray(
        project_observable_from_state(
            process=process,
            state=runtime_state,
            observable="substrates",
            wids=sut_substrate_wids,
            bound_enzymes_before=bound_enzymes_before,
        ),
        dtype=np.float64,
    )
    oracle_substrates_out = np.zeros(len(oracle_substrate_wids), dtype=np.float64)
    for oracle_idx, wid in enumerate(oracle_substrate_wids):
        if wid in sut_substrate_wids:
            sut_idx = sut_substrate_wids.index(wid)
            oracle_substrates_out[oracle_idx] = sut_substrates_after[sut_idx]

    return {
        "substrates": oracle_substrates_out,
        "sample_seed": _sample_seed(seed, tick),
    }


def compute_w1(oc: Any, karr: Any) -> float:
    """Compute the channel Wasserstein distance between OC and Karr samples."""
    oc_arr = np.asarray(oc, dtype=np.float64).reshape(-1)
    karr_arr = np.asarray(karr, dtype=np.float64).reshape(-1)
    return float(wasserstein_distance(oc_arr, karr_arr))


def compute_null_q95(
    *,
    karr_vectors: np.ndarray,
    bootstrap_B: int,
    rng_seed: int = L2_2_VALIDATION_SEED,
) -> dict[str, Any]:
    """Compute the Karr-only null q95 using seed-level bootstrap resampling."""
    karr_arr = np.asarray(karr_vectors, dtype=np.float64)
    if karr_arr.ndim != 3:
        raise ValueError(f"karr_vectors must have shape (seed, tick, dim); got {karr_arr.shape}")

    n_seeds, n_ticks, _ = karr_arr.shape
    rng = np.random.default_rng(int(rng_seed))
    bootstrap_values = np.zeros(int(bootstrap_B), dtype=np.float64)
    for idx in range(int(bootstrap_B)):
        lhs = rng.integers(0, n_seeds, size=n_seeds)
        rhs = rng.integers(0, n_seeds, size=n_seeds)
        per_sample = []
        for lhs_seed, rhs_seed in zip(lhs, rhs, strict=False):
            for tick in range(n_ticks):
                per_sample.append(compute_w1(karr_arr[int(lhs_seed), tick], karr_arr[int(rhs_seed), tick]))
        bootstrap_values[idx] = float(np.mean(per_sample)) if per_sample else 0.0

    return {
        "q95_null": float(np.percentile(bootstrap_values, 95)) if bootstrap_values.size else 0.0,
        "bootstrap_values": bootstrap_values,
        "bootstrap_B": int(bootstrap_B),
        "n_karr_seeds": int(n_seeds),
        "n_ticks": int(n_ticks),
    }


@lru_cache(maxsize=1)
def _transcription_projection_inputs() -> dict[str, Any]:
    process = _transcription_process(0)
    fixture = loadmat(str(_TRANSCRIPTION_FIXTURE_PATH), squeeze_me=True, struct_as_record=False)["data"].fixture
    states = np.asarray(getattr(fixture, "states", []), dtype=object).reshape(-1)
    rna_gene_projection: np.ndarray | None = None
    for state in states:
        if hasattr(state, "nascentRNAGeneComposition"):
            rna_gene_projection = np.asarray(state.nascentRNAGeneComposition, dtype=np.float64)
            break
    if rna_gene_projection is None:
        raise ValueError(
            f"Missing nascentRNAGeneComposition in Transcription fixture: {_TRANSCRIPTION_FIXTURE_PATH}"
        )
    oc_rna_wids = tuple(
        str(x) for x in getattr(process, "rna_primary_wids", getattr(process, "gene_ids", ()))
    )
    return {
        "karr_substrate_wids": tuple(load_fixture_channel_wids("Transcription", "substrates")),
        "oc_substrate_wids": tuple(str(x) for x in process.substrate_wids),
        "rna_gene_projection": rna_gene_projection,
        "oc_rna_wids": oc_rna_wids,
    }


def _project_transcription_substrate_cube(values: np.ndarray) -> np.ndarray:
    inputs = _transcription_projection_inputs()
    arr = np.asarray(values, dtype=np.float64)
    out = np.zeros((arr.shape[0], len(inputs["oc_substrate_wids"])), dtype=np.float64)
    for tick in range(arr.shape[0]):
        out[tick, :] = project_vector_onto_wids(
            karr_vector=arr[tick],
            karr_wids=inputs["karr_substrate_wids"],
            oc_wids=inputs["oc_substrate_wids"],
        )
    return out


def _project_transcription_rna_cube(values: np.ndarray) -> np.ndarray:
    inputs = _transcription_projection_inputs()
    arr = np.asarray(values, dtype=np.float64)
    if arr.shape[1] == len(inputs["oc_rna_wids"]):
        return arr
    projection = np.asarray(inputs["rna_gene_projection"], dtype=np.float64)
    if arr.shape[1] != projection.shape[1]:
        raise ValueError(
            "Transcription RNA oracle width does not match nascentRNAGeneComposition: "
            f"{arr.shape[1]} vs {projection.shape[1]}"
        )
    return np.asarray(arr @ projection.T, dtype=np.float64)


@lru_cache(maxsize=1)
def _translation_projection_inputs() -> dict[str, Any]:
    process = _translation_process(0)
    return {
        "karr_substrate_wids": tuple(load_fixture_channel_wids("Translation", "substrates")),
        "oc_substrate_wids": tuple(str(x) for x in getattr(process, "aa_ids", ())),
    }


def _project_translation_substrate_cube(values: np.ndarray) -> np.ndarray:
    inputs = _translation_projection_inputs()
    arr = np.asarray(values, dtype=np.float64)
    out = np.zeros((arr.shape[0], len(inputs["oc_substrate_wids"])), dtype=np.float64)
    for tick in range(arr.shape[0]):
        out[tick, :] = project_vector_onto_wids(
            karr_vector=arr[tick],
            karr_wids=inputs["karr_substrate_wids"],
            oc_wids=inputs["oc_substrate_wids"],
        )
    return out


@lru_cache(maxsize=1)
def _protein_decay_projection_inputs() -> dict[str, Any]:
    process = _protein_decay_process(0)
    return {
        "complex_width": len(process.complex_wids),
    }


def _project_protein_decay_monomer_cube(values: np.ndarray) -> np.ndarray:
    """Project ProteinDecay's per-tick monomer cube down to the 482-protein base.

    The v2 ensemble loader's _matlab_ref_to_vector flattens each per-tick HDF5
    dataset to a 1-D vector. ProteinDecay's raw per-tick monomer shape is
    (6 compartments, 4820 = 482 proteins x 10 forms), so the flattened length
    is 28920. Reshape back to (6, 4820) per tick before projection.
    """
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim == 2 and arr.shape[-1] == 28920:
        arr = arr.reshape(arr.shape[0], 6, 4820)
    return np.asarray(
        [project_trace_matrix_to_482(arr[tick]) for tick in range(arr.shape[0])],
        dtype=np.float64,
    )


def _project_protein_translocation_monomer_cube(values: np.ndarray) -> np.ndarray:
    """Return ProteinTranslocation's per-tick monomer cube as full 2,892-position vectors.

    The trace stores monomers as (6 compartments, 482 base proteins) per tick, in
    Karr compartment order c, d, e, m, tc, tm. The v2 ensemble loader flattens each
    tick to 6*482=2892 positions, compartment-major (offset = compartment * 482 +
    protein index). Accept (ticks, 2892) or (ticks, 6, 482) and return
    (ticks, 2892) in that order.

    Translocation conserves the per-WID total across compartments and only moves
    copies between them, so summing compartments (or keeping a single one) would
    erase exactly the movement this process performs. The compartment axis is
    therefore never collapsed here, and the legacy (ticks, 482) shape is rejected
    rather than treated as a sufficient observable.
    """
    arr = np.asarray(values, dtype=np.float64)
    compartment_count = 6
    protein_count = 482
    flat_width = compartment_count * protein_count

    if arr.ndim == 2 and arr.shape[-1] == flat_width:
        return arr.copy()
    if arr.ndim == 3 and arr.shape[1:] == (compartment_count, protein_count):
        return arr.reshape(arr.shape[0], flat_width)
    raise ValueError(
        "ProteinTranslocation monomers ensemble must be (ticks, "
        f"{flat_width}) or (ticks, {compartment_count}, {protein_count}); got "
        f"shape={arr.shape}. The compartment-collapsed (ticks, {protein_count}) "
        "projection is rejected because it hides translocation movement."
    )


def _project_metabolism_substrate_cube(values: np.ndarray) -> np.ndarray:
    """Project Metabolism's per-tick substrate cube down to the 585-substrate base.

    The v2 ensemble loader's _matlab_ref_to_vector flattens each per-tick HDF5
    dataset to a 1-D vector. Metabolism's raw per-tick substrate shape is
    (3 compartments, 585 substrates), so the flattened length is 1755.
    Reshape back to (3, 585) per tick before projection.

    KarrMetabolismProcess reads the shared `substrates` store into the cytosolic
    slice of its internal compartmented substrate state each tick, so the oracle
    projection must select the cytosolic compartment rather than sum across all
    compartments.
    """
    cube = _metabolism_substrate_cube(values)
    return np.asarray(cube.sum(axis=2), dtype=np.float64)


def _metabolism_substrate_cube(values: np.ndarray) -> np.ndarray:
    """Return metabolism substrates as (ticks, 585, 3) in (row, compartment) order."""
    arr = np.asarray(values, dtype=np.float64)
    compartment_count = 3
    substrate_count = 585
    flat_width = compartment_count * substrate_count

    if arr.ndim == 2 and arr.shape[-1] == flat_width:
        # Raw flattened trace vectors: reshape to (ticks, compartment, row), then transpose.
        return np.asarray(
            arr.reshape(arr.shape[0], compartment_count, substrate_count).transpose(0, 2, 1),
            dtype=np.float64,
        )

    if arr.ndim == 2 and arr.shape[-1] == substrate_count:
        # Legacy projected traces without compartment detail: treat as cytosol-only.
        out = np.zeros((arr.shape[0], substrate_count, compartment_count), dtype=np.float64)
        out[:, :, 0] = arr
        return out

    if arr.ndim == 3 and arr.shape[1:] == (compartment_count, substrate_count):
        return np.asarray(arr.transpose(0, 2, 1), dtype=np.float64)

    if arr.ndim == 3 and arr.shape[1:] == (substrate_count, compartment_count):
        return np.asarray(arr, dtype=np.float64)

    raise ValueError(
        "Metabolism substrate cube expected shape "
        f"(ticks, {flat_width}), (ticks, {substrate_count}), "
        f"(ticks, {compartment_count}, {substrate_count}), or "
        f"(ticks, {substrate_count}, {compartment_count}); got {arr.shape}"
    )


def _project_protein_decay_complex_cube(values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=np.float64)
    complex_width = int(_protein_decay_projection_inputs()["complex_width"])
    flat = arr.reshape(arr.shape[0], -1)
    return np.asarray(flat[:, :complex_width], dtype=np.float64)


def _project_macromol_monomer_cube(values: np.ndarray) -> np.ndarray:
    arr = np.asarray(values, dtype=np.float64)
    monomer_indices = np.asarray(_macromol_channel_metadata()["monomer_indices"], dtype=np.int64)
    return np.asarray(arr[:, monomer_indices], dtype=np.float64)


__all__ = [
    "ALGORITHMIC_DEEP_K_ENG",
    "ALGORITHMIC_SHALLOW_K_ENG",
    "ABSOLUTE_FLOOR",
    "L2_2_VALIDATION_SEED",
    "TRIVIAL_RNG_K_ENG",
    "_METABOLISM_ORACLE_PATH",
    "_TRANSLATION_ORACLE_PATH",
    "_RNA_DECAY_ORACLE_PATH",
    "_PROTEIN_DECAY_ORACLE_PATH",
    "_TRANSCRIPTION_ORACLE_PATH",
    "compute_null_q95",
    "compute_w1",
    "load_karr_oracle",
    "run_oc_tick",
]


def _protein_processing_i_process(seed: int) -> KarrProteinProcessingIProcess:
    with forbid_sut_oracle_file_io():
        process = KarrProteinProcessingIProcess({"rng_seed": int(seed)})
    process.monomer_wids = list(process.unprocessed_monomer_wids)
    return process


def _protein_processing_ii_process(seed: int) -> KarrProteinProcessingIIProcess:
    with forbid_sut_oracle_file_io():
        process = KarrProteinProcessingIIProcess({"rng_seed": int(seed)})
    process.monomer_wids = list(process.unprocessed_monomer_wids)
    return process


def _run_protein_processing_i_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell ProteinProcessingI tick from a prepared state snapshot."""
    process = _protein_processing_i_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    monomer_wids = list(state["monomer_wids"])
    for channel, observable, wids in (
        ("substrates", "substrates", substrate_wids),
        ("enzymes", "enzymes", enzyme_wids),
        ("monomers", "unprocessedMonomers", monomer_wids),
    ):
        overlay_observable_into_state(
            process=process, state=runtime_state, observable=observable,
            vector=np.asarray(state[f"oracle_before_{channel}"], dtype=np.float64), wids=wids,
        )
    refresh_allocator_views(process, runtime_state)
    runtime_state["requests"][process.name] = process.calculate_request(runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=None,
            ),
            dtype=np.float64,
        ),
        "monomers": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="unprocessedMonomers",
                wids=monomer_wids,
                bound_enzymes_before=None,
            ),
            dtype=np.float64,
        ),
        "sample_seed": _sample_seed(seed, tick),
    }


def _run_protein_processing_ii_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell ProteinProcessingII tick from a prepared state snapshot."""
    process = _protein_processing_ii_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])
    monomer_wids = list(state["monomer_wids"])
    before_substrates = np.asarray(state["oracle_before_substrates"], dtype=np.float64)
    before_enzymes = np.asarray(state["oracle_before_enzymes"], dtype=np.float64)
    before_monomers = np.asarray(state["oracle_before_monomers"], dtype=np.float64)
    for label, wids, expected, values in (
        ("substrates", substrate_wids, process.substrate_wids, before_substrates),
        ("enzymes", enzyme_wids, process.enzyme_wids, before_enzymes),
        ("monomers", monomer_wids, process.unprocessed_monomer_wids, before_monomers),
    ):
        if wids != list(expected) or values.shape != (len(wids),):
            raise ValueError(f"PP2 {label} fixture WID-order/length mismatch")

    # ProteinProcessingII.m:199-217 and Process.m:611-670: local processed-I
    # and mature enzyme rows, not compatibility enzyme/mature-count shadows.
    runtime_state["substrates"].update(zip(substrate_wids, before_substrates, strict=True))
    protein = runtime_state["protein"]
    authority = protein["compartment_counts"]
    for wid, count in zip(monomer_wids, before_monomers, strict=True):
        if wid in process.migrated_compartment_by_wid:
            authority["processed_i"][wid][process.migrated_compartment_by_wid[wid]] = float(count)
        else:
            protein["processed_counts"][wid] = float(count)
    for wid, count in zip(enzyme_wids, before_enzymes, strict=True):
        authority["mature"][wid][process.enzyme_compartment_by_wid[wid]] = float(count)
    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)
    # Catalog monomers are this local processed-I vector, not the full
    # six-compartment authority cube used by ProteinTranslocation.
    monomers_after, _ = process.read_processing_inputs(runtime_state)
    return {
        "substrates": np.asarray(
            [runtime_state["substrates"][wid] for wid in substrate_wids],
            dtype=np.float64,
        ),
        "monomers": monomers_after,
        "sample_seed": _sample_seed(seed, tick),
    }


# ----------------------------------------------------------------------
# Chromosome-primary process infrastructure (Day-39, 2026-06-25).
#
# Per PC_T7_CHROMOSOME_PORT_DESIGN: the 4 in-scope chromosome-primary
# processes (DNASupercoiling, Replication, ReplicationInitiation,
# DNARepair) need chromosome sparse-triple state + projection extraction.
# This block provides the shared infrastructure; per-process factories
# and tick handlers follow.
# ----------------------------------------------------------------------


def _chromosome_store_at(trace: h5py.File, group_name: str, tick: int) -> ChromosomeStore:
    """Load one tick's chromosome state from an open trace file."""
    ds = trace[f"{group_name}/chromosome"]
    ref = ds[0, tick] if ds.shape[0] == 1 else ds[tick, 0]
    return ChromosomeStore.from_hdf5_group(trace[ref])


def load_chromosome_oracle_for_process(
    process_name: str,
    seeds: list[int],
    m_ticks: int,
) -> dict[str, Any]:
    """Pre-load chromosome sparse-triple stores for all seeds x ticks.

    Returns:
        {
          'process': str,
          'before_stores': list[list[ChromosomeStore]]  # [seed_idx][tick]
          'after_stores':  list[list[ChromosomeStore]]
          'seed_paths': list[Path]
          'n_seeds': int,
          'm_ticks': int,
        }
    """
    seed_paths: list[Path] = []
    before_stores: list[list[ChromosomeStore]] = []
    after_stores: list[list[ChromosomeStore]] = []
    for seed in seeds:
        path = _v2_seed_mat_path(process_name, int(seed))
        if not path.exists():
            raise FileNotFoundError(
                f"Missing chromosome trace for {process_name} seed {seed} at {path}"
            )
        seed_paths.append(path)
        with h5py.File(path, "r") as trace:
            available_ticks = int(np.asarray(trace["metadata/n_ticks"][()]).reshape(-1)[0])
            if m_ticks > available_ticks:
                raise ValueError(
                    f"Trace for {process_name} seed {seed} has only {available_ticks} ticks "
                    f"but runner requested {m_ticks}"
                )
            seed_before = [
                _chromosome_store_at(trace, "states_before", tick) for tick in range(m_ticks)
            ]
            seed_after = [
                _chromosome_store_at(trace, "states_after", tick) for tick in range(m_ticks)
            ]
            before_stores.append(seed_before)
            after_stores.append(seed_after)
    return {
        "process": process_name,
        "before_stores": before_stores,
        "after_stores": after_stores,
        "seed_paths": seed_paths,
        "n_seeds": len(seeds),
        "m_ticks": m_ticks,
    }


def _chromosome_projection_component(
    spec_token: str,
    before: ChromosomeStore,
    after: ChromosomeStore,
) -> float:
    """Compute one projection component from before/after stores.

    Supported tokens:
      - '<field>.delta_value_sum'           — sum of all values
      - '<field>.delta_nnz'                 — count of distinct sparse positions
      - '<field>.delta_value_sum_strand_<N>' — sum of values where strand ==
                                              N (N is 1-based per catalog
                                              convention; converted to
                                              0-based before comparing
                                              against SparseTriplet storage)
      - 'repair_event_present'              — 1.0 if any DNARepair damage field
                                              changed nnz this tick, else 0.0
    """
    # Special meta-tokens (no dot)
    if spec_token == "repair_event_present":
        # DNARepair touches 5 damage fields; an event happened if any nnz changed
        damage_fields = (
            "damagedBases",
            "strandBreaks",
            "gapSites",
            "abasicSites",
            "damagedSugarPhosphates",
        )
        for fld in damage_fields:
            b = before.get_field(fld)
            a = after.get_field(fld)
            if len(b.positions) != len(a.positions):
                return 1.0
        return 0.0

    field_name, op = spec_token.split(".", 1)
    b = before.get_field(field_name)
    a = after.get_field(field_name)
    if op == "delta_value_sum":
        return float(a.values.sum() - b.values.sum())
    if op == "delta_nnz":
        return float(len(a.positions) - len(b.positions))
    if op.startswith("delta_value_sum_strand_"):
        try:
            strand_n = int(op.removeprefix("delta_value_sum_strand_"))
        except ValueError as exc:
            raise ValueError(f"Bad strand index in token {spec_token!r}") from exc
        # PROCESS_CATALOG.yaml's `strand_1..strand_4` tokens are MATLAB's
        # 1-based strand numbering, but ChromosomeStore/SparseTriplet always
        # store 0-based strand indices (opencell/state/chromosome_store.py:
        # 226-231 subtracts 1 from every MATLAB-sourced `strands` array on
        # load; opencell/vivarium/karr_replication.py:385-386 does the same
        # for `leadingStrandIndexs`/`laggingStrandIndexs`). Comparing the raw
        # 1-based token directly against 0-based storage silently shifts every
        # strand by one (strand_1 token picks 0-based index 1, i.e. Karr's
        # strand 2) and leaves strand_4 permanently dead (0-based index 4 is
        # out of the valid 0..3 range for a 4-strand chromosome). Convert the
        # catalog token to 0-based before comparing.
        strand_idx = strand_n - 1
        b_sum = float(b.values[b.strands == strand_idx].sum()) if len(b.strands) > 0 else 0.0
        a_sum = float(a.values[a.strands == strand_idx].sum()) if len(a.strands) > 0 else 0.0
        return a_sum - b_sum
    raise ValueError(f"Unsupported chromosome projection op: {op!r} (token {spec_token!r})")


def chromosome_projection_matrix(
    *,
    before_stores: list[list[ChromosomeStore]],
    after_stores: list[list[ChromosomeStore]],
    projection_spec: tuple[str, ...] | list[str],
) -> np.ndarray:
    """Compute (n_seeds, m_ticks, n_components) projection matrix from per-tick stores."""
    n_seeds = len(before_stores)
    if n_seeds == 0:
        raise ValueError("no seeds in chromosome oracle")
    m_ticks = len(before_stores[0])
    n_comp = len(projection_spec)
    matrix = np.zeros((n_seeds, m_ticks, n_comp), dtype=np.float64)
    for seed_idx in range(n_seeds):
        for tick in range(m_ticks):
            b = before_stores[seed_idx][tick]
            a = after_stores[seed_idx][tick]
            for comp_idx, token in enumerate(projection_spec):
                matrix[seed_idx, tick, comp_idx] = _chromosome_projection_component(token, b, a)
    return matrix


def _overlay_chromosome_into_state(
    state: dict[str, Any],
    store: ChromosomeStore,
) -> None:
    """Place a ChromosomeStore's sparse-triple state into a runtime state dict."""
    chrom_state = state.setdefault("chromosome", {})
    if not isinstance(chrom_state, dict):
        raise TypeError("state['chromosome'] must be a dict for chromosome-primary processes")
    chrom_state.update(store.to_state())


def _apply_chromosome_update(
    before: ChromosomeStore,
    chrom_update: dict[str, Any] | None,
) -> ChromosomeStore:
    """Apply a process's chromosome update dict to the before-store; return the after-store.

    Per PC_T7 Decision D4: processes emit whole-field sparse-triple replacements
    for the fields they touch. Other fields pass through unchanged from before.
    Scalar mirrors (supercoil_density, fork_position_bp, etc.) are ignored here
    (they are not chromosome sparse fields).
    """
    new_state = before.to_state()
    if isinstance(chrom_update, dict):
        for field_name, value in chrom_update.items():
            if field_name not in new_state:
                continue  # skip scalar legacy mirrors
            if isinstance(value, dict) and "positions" in value:
                new_state[field_name] = SparseTriplet.from_state(
                    value, shape=before.shape
                ).to_state()
    return ChromosomeStore.from_state_mapping(new_state, shape=before.shape)


# ---- DNASupercoiling --------------------------------------------------

@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _dna_supercoiling_process(seed: int) -> KarrDNASupercoilingProcess:
    with forbid_sut_oracle_file_io():
        return KarrDNASupercoilingProcess({"rng_seed": int(seed)})


from _l2_2_dnas_runner_helpers import (  # noqa: E402
    run_dna_supercoiling_tick as _run_dna_supercoiling_tick,
)
from _l2_2_repinit_runner_helpers import (  # noqa: E402
    load_replication_initiation_v2_ensemble as _load_replication_initiation_v2_ensemble,
    repinit_v2_seed_mat_path as _repinit_v2_seed_mat_path,
)


# ---- Replication ------------------------------------------------------

@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _replication_process(seed: int) -> KarrReplicationProcess:
    with forbid_sut_oracle_file_io():
        return KarrReplicationProcess({"rng_seed": int(seed)})


def _replication_triplet_equals(left: Any, right: Any) -> bool:
    return (
        np.array_equal(left.positions, right.positions)
        and np.array_equal(left.strands, right.strands)
        and np.array_equal(left.values, right.values)
    )


def _replication_requires_initiating_flag(
    process: KarrReplicationProcess,
    chrom_store_before: ChromosomeStore,
) -> bool:
    """Per-process Replication traces do not carry OC's coordination-only
    `replication_state` flag. Recover the one missing pre-replisome phase
    bit from Karr's own live chromosome snapshot alone: a chromosome that
    still has the pristine mother-only polymerized topology and no
    replisome complexes/strand breaks is the exact t=0 pre-initiation
    state that Karr's first tick immediately runs through
    `initiateReplication`. Ignore unrelated chromosome-bound proteins:
    they are already present in the real seed-0 `complexBoundSites`
    snapshot and are not part of the replisome gate."""
    idle_store = process._resolve_chromosome_store(
        process.build_default_chromosome_state(replication_state="idle"),
        trust_regions=True,
    )
    if not _replication_triplet_equals(
        chrom_store_before.get_field("polymerizedRegions"),
        idle_store.get_field("polymerizedRegions"),
    ):
        return False
    if not _replication_triplet_equals(
        chrom_store_before.get_field("strandBreaks"),
        idle_store.get_field("strandBreaks"),
    ):
        return False
    complex_bound_sites = chrom_store_before.get_field("complexBoundSites")
    leading_positions = np.asarray(process._leading_polymerase_positions(complex_bound_sites), dtype=np.int64)
    lagging_positions = np.asarray(process._lagging_polymerase_positions(complex_bound_sites), dtype=np.int64)
    return (
        not process._is_any_helicase_bound(complex_bound_sites)
        and np.all(leading_positions < 0)
        and np.all(lagging_positions < 0)
    )


def _run_replication_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell Replication tick from a prepared state snapshot."""
    process = _replication_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    if "oracle_before_bound_enzymes" in state:
        overlay_observable_into_state(
            process=process,
            state=runtime_state,
            observable="boundEnzymes",
            vector=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            wids=enzyme_wids,
        )

    # Overlay Karr's chromosome state (NOT a fixture default).
    chrom_store_before: ChromosomeStore = state["oracle_before_chromosome_store"]
    _overlay_chromosome_into_state(runtime_state, chrom_store_before)
    if _replication_requires_initiating_flag(process, chrom_store_before):
        runtime_state["chromosome"]["replication_state"] = "initiating"

    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)

    chrom_update = update.get("chromosome", {}) if isinstance(update, dict) else {}
    chrom_after_store = _apply_chromosome_update(chrom_store_before, chrom_update)

    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=None,
            ),
            dtype=np.float64,
        ),
        "boundEnzymes": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="boundEnzymes",
                wids=enzyme_wids,
                bound_enzymes_before=None,
            ),
            dtype=np.float64,
        ),
        "chromosome_after_store": chrom_after_store,
        "sample_seed": _sample_seed(seed, tick),
    }


# ---- DNARepair --------------------------------------------------------

@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _dna_repair_process(seed: int) -> KarrDNARepairProcess:
    with forbid_sut_oracle_file_io():
        return KarrDNARepairProcess({"rng_seed": int(seed)})


def _run_dna_repair_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell DNARepair tick from a prepared state snapshot."""
    process = _dna_repair_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    if "oracle_before_bound_enzymes" in state:
        overlay_observable_into_state(
            process=process,
            state=runtime_state,
            observable="boundEnzymes",
            vector=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            wids=enzyme_wids,
        )

    # Overlay Karr's chromosome state (5 damage fields + others)
    chrom_store_before: ChromosomeStore = state["oracle_before_chromosome_store"]
    _overlay_chromosome_into_state(runtime_state, chrom_store_before)

    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)

    chrom_update = update.get("chromosome", {}) if isinstance(update, dict) else {}
    chrom_after_store = _apply_chromosome_update(chrom_store_before, chrom_update)

    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=None,
            ),
            dtype=np.float64,
        ),
        "chromosome_after_store": chrom_after_store,
        "sample_seed": _sample_seed(seed, tick),
    }


# ---- ReplicationInitiation --------------------------------------------

@lru_cache(maxsize=_PER_TICK_PROCESS_CACHE_MAXSIZE)
def _replication_initiation_process(seed: int) -> KarrReplicationInitiationProcess:
    with forbid_sut_oracle_file_io():
        return KarrReplicationInitiationProcess({"rng_seed": int(seed)})


def _run_replication_initiation_tick(seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
    """Run one OpenCell ReplicationInitiation tick from a prepared state snapshot.

    RI's catalog says primary_channel='complexs' but Karr's trace stores DnaA
    complex states in boundEnzymes (15-element). We alias them: 'complexs' in
    catalog == boundEnzymes data in trace == enzyme_wids in process.
    """
    process = _replication_initiation_process(_sample_seed(seed, tick))
    runtime_state = build_state_template(process)
    substrate_wids = list(state["substrate_wids"])
    enzyme_wids = list(state["enzyme_wids"])

    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="substrates",
        vector=np.asarray(state["oracle_before_substrates"], dtype=np.float64),
        wids=substrate_wids,
    )
    overlay_observable_into_state(
        process=process,
        state=runtime_state,
        observable="enzymes",
        vector=np.asarray(state["oracle_before_enzymes"], dtype=np.float64),
        wids=enzyme_wids,
    )
    if "oracle_before_bound_enzymes" in state:
        overlay_observable_into_state(
            process=process,
            state=runtime_state,
            observable="boundEnzymes",
            vector=np.asarray(state["oracle_before_bound_enzymes"], dtype=np.float64),
            wids=enzyme_wids,
        )

    chrom_store_before: ChromosomeStore = state["oracle_before_chromosome_store"]
    _overlay_chromosome_into_state(runtime_state, chrom_store_before)

    refresh_allocator_views(process, runtime_state)
    with forbid_sut_oracle_file_io():
        update = process.next_update(1.0, runtime_state)
    apply_count_update(runtime_state, update)

    chrom_update = update.get("chromosome", {}) if isinstance(update, dict) else {}
    chrom_after_store = _apply_chromosome_update(chrom_store_before, chrom_update)

    # 'complexs' channel is aliased from boundEnzymes per RI catalog mismatch.
    bound_after = np.asarray(
        project_observable_from_state(
            process=process,
            state=runtime_state,
            observable="boundEnzymes",
            wids=enzyme_wids,
            bound_enzymes_before=None,
        ),
        dtype=np.float64,
    )

    return {
        "substrates": np.asarray(
            project_observable_from_state(
                process=process,
                state=runtime_state,
                observable="substrates",
                wids=substrate_wids,
                bound_enzymes_before=None,
            ),
            dtype=np.float64,
        ),
        "boundEnzymes": bound_after,
        "complexs": bound_after,  # alias for catalog primary_channel
        "chromosome_after_store": chrom_after_store,
        "sample_seed": _sample_seed(seed, tick),
    }
