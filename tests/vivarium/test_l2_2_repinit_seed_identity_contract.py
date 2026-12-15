"""Fail-closed seed-identity & source-binding contract for ReplicationInitiation L2.2.

Root cause documented in commits 6cc6494 / a7da684 and REPINIT_SEED_MANIFEST.json:
MATLAB's ReplicationInitiation M200 extractor writes 1-based ``metadata/rng_seed``
(``seed + 1``, i.e. 1..50) into 0-based seed directories
``per_process_traces_v2_s000..s049/ReplicationInitiation_200ticks.mat``.

Shared ``_l2_2_design_a_runner_helpers._load_seeded_mat_channels()`` (commit 5a94d0f)
assumes 0-based ``metadata/rng_seed == dir_seed`` for generic processes and rejects
seed 0 with ``ValueError: Input seed identity mismatch ...: 1 != 0``.

Because ``tests/vivarium/_l2_2_repinit_runner_helpers.py`` is already registered as a
ReplicationInitiation-only dependency in
``scripts/l22_evidence/schema.py::PROCESS_DEPENDENCY_FILES["ReplicationInitiation"]``,
fixing ``load_replication_initiation_v2_ensemble()`` inside
``_l2_2_repinit_runner_helpers.py`` requires ZERO edits to
``_l2_2_design_a_runner_helpers.py``, ``l2_2_design_a_runner.py``, or ``schema.py``
(zero provenance staling of any other process).
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    _loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in _loaded.parents:
        for _mod in list(sys.modules):
            if _mod == "opencell" or _mod.startswith("opencell."):
                del sys.modules[_mod]

_HELPER_DIR = Path(__file__).resolve().parent
if str(_HELPER_DIR) not in sys.path:
    sys.path.insert(0, str(_HELPER_DIR))

import _l2_2_design_a_runner_helpers as runner_helpers  # noqa: E402
import _l2_2_repinit_runner_helpers as repinit_helpers  # noqa: E402

_PROCESS_NAME = "ReplicationInitiation"
_N_SEEDS = 50
_M_TICKS = 200
_KARR_NATIVE_ROOT = _REPO_ROOT / "data" / "m1_sources" / "karr_native"
_MANIFEST_PATH = _REPO_ROOT / "docs" / "phase_f" / "l2_2_design_a" / "REPINIT_SEED_MANIFEST.json"

# Exact protected-file SHA256 digests:
# - scripts/l22_evidence/schema.py remains byte-identical to base
#   3530ac959664e9264ea4c0dda612e4ae125b9dcd.
# - tests/vivarium/_l2_2_design_a_runner_helpers.py and
#   tests/vivarium/l2_2_design_a_runner.py carry only the accepted PP1
#   (24457149) and ProteinDecay (9990cf1b) combined-integration adapters, plus
#   the accepted Transcription (8c506e3f) and ProteinFolding (ad2b9e84)
#   Design-A adapters in the helpers, on top of 3530ac95 (zero
#   ReplicationInitiation modifications; RepInit's 1-based rng_seed loader
#   stays strictly scoped to _l2_2_repinit_runner_helpers.py).
_PROTECTED_FILE_SHA256_AT_3530AC95: dict[str, str] = {
    "tests/vivarium/_l2_2_design_a_runner_helpers.py": (
        "5f2688b55f80443ae50473a87951b0ea7bf4f61a2c488a35768ca7f12215906e"
    ),
    "tests/vivarium/l2_2_design_a_runner.py": (
        "0dc2fea38bd245c97ac19a9d1b790d22d03b3d89e10f9d0c0037536920c797e4"
    ),
    "scripts/l22_evidence/schema.py": (
        "b89cc2e25cf690498967d973a0650f1eb219fa4f225fc654dabf08326029ba18"
    ),
}


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_synthetic_repinit_trace(
    path: Path,
    *,
    n_ticks: int = _M_TICKS,
    rng_seed: int | None = 1,
    substrates_width: int = 5,
    enzymes_width: int = 15,
    include_bound_enzymes: bool = True,
    extra_channel: str | None = None,
    override_channel_ticks: dict[tuple[str, str], int] | None = None,
) -> Path:
    """Create a minimal v7.3-compatible HDF5 ReplicationInitiation trace file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    overrides = override_channel_ticks or {}

    with h5py.File(path, "w") as handle:
        meta = handle.create_group("metadata")
        meta.create_dataset("n_ticks", data=np.array([[float(n_ticks)]], dtype=np.float64))
        if rng_seed is not None:
            meta.create_dataset("rng_seed", data=np.array([[float(rng_seed)]], dtype=np.float64))

        refs_group = handle.create_group("#refs#")
        ref_counter = 0

        def _add_ref_channel(section_group: h5py.Group, section: str, name: str, width: int) -> None:
            nonlocal ref_counter
            ticks = overrides.get((section, name), n_ticks)
            ref_arr = np.empty((1, ticks), dtype=h5py.ref_dtype)
            # Reuse one shared payload per channel to keep synthetic fixtures fast & compact.
            payload_name = f"d_{ref_counter}"
            ref_counter += 1
            if name == "chromosome":
                chr_grp = refs_group.create_group(payload_name)
                chr_grp.create_dataset("sequenceLen", data=np.array([[580076.0]], dtype=np.float64))
                target_ref = chr_grp.ref
            else:
                val = float((rng_seed or 0) + (1 if section == "states_after" else 0))
                ds = refs_group.create_dataset(
                    payload_name,
                    data=np.full((width, 1), val, dtype=np.float64),
                )
                target_ref = ds.ref
            for t in range(ticks):
                ref_arr[0, t] = target_ref
            section_group.create_dataset(name, data=ref_arr, dtype=h5py.ref_dtype)

        for section in ("states_before", "states_after"):
            sec_group = handle.create_group(section)
            _add_ref_channel(sec_group, section, "substrates", substrates_width)
            _add_ref_channel(sec_group, section, "enzymes", enzymes_width)
            if include_bound_enzymes:
                _add_ref_channel(sec_group, section, "boundEnzymes", enzymes_width)
            _add_ref_channel(sec_group, section, "chromosome", 1)
            if extra_channel is not None:
                _add_ref_channel(sec_group, section, extra_channel, 3)

    return path


def _build_synthetic_ensemble(
    root: Path,
    rng_seeds: list[int | None],
    *,
    per_seed_kwargs: dict[int, dict[str, Any]] | None = None,
) -> list[Path]:
    kwargs_by_seed = per_seed_kwargs or {}
    paths: list[Path] = []
    for seed_idx, embedded in enumerate(rng_seeds):
        seed_path = (
            root / f"per_process_traces_v2_s{seed_idx:03d}" / f"{_PROCESS_NAME}_{_M_TICKS}ticks.mat"
        )
        _write_synthetic_repinit_trace(
            seed_path,
            rng_seed=embedded,
            **kwargs_by_seed.get(seed_idx, {}),
        )
        paths.append(seed_path)
    return paths


def _skip_if_raw_data_absent() -> None:
    expected = [
        _KARR_NATIVE_ROOT / f"per_process_traces_v2_s{seed:03d}" / f"{_PROCESS_NAME}_{_M_TICKS}ticks.mat"
        for seed in range(_N_SEEDS)
    ]
    if not all(path.is_file() for path in expected):
        pytest.skip(
            "Genuine gitignored RepInit raw seed traces are not present in this checkout; "
            "CI-portable skip matching test_l2_2_repinit_trace_identity.py."
        )


# ---------------------------------------------------------------------------
# 1. Valid 0-based directory s{seed:03d} with 1-based metadata/rng_seed == seed + 1
# ---------------------------------------------------------------------------


def test_loads_0based_seed_dirs_with_1based_rng_seed_and_binds_sources(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """load_replication_initiation_v2_ensemble() MUST accept 0-based s{seed:03d}
    directories whose embedded metadata/rng_seed equals seed + 1, return 0-based
    oracle['seed_ids'] == [0, 1, 2] for load_chromosome_oracle_for_process, bind
    exact load-time SHA256 hashes in oracle['input_sources'], and allow
    verify_input_sources() to detect post-load file tampering.
    """
    seed_paths = _build_synthetic_ensemble(tmp_path, [1, 2, 3])
    expected_hashes = {str(p.resolve()): _sha256_file(p) for p in seed_paths}

    monkeypatch.setattr(repinit_helpers, "_KARR_NATIVE_ROOT", tmp_path)
    monkeypatch.setattr(repinit_helpers, "_catalog_n_seeds", lambda: 3)

    oracle = repinit_helpers.load_replication_initiation_v2_ensemble()

    assert oracle["process"] == _PROCESS_NAME
    assert oracle["canonical_seed_count"] == 3
    assert oracle["n_ticks_available"] == _M_TICKS
    assert oracle["seed_ids"] == [0, 1, 2], (
        f"oracle['seed_ids'] must be 0-based [0, 1, 2] for load_chromosome_oracle_for_process; "
        f"got {oracle.get('seed_ids')!r}"
    )
    assert oracle["before_substrates"].shape == (3, _M_TICKS, 5)
    assert oracle["after_substrates"].shape == (3, _M_TICKS, 5)
    assert oracle["before_complexs"].shape == (3, _M_TICKS, 15)
    assert oracle["after_complexs"].shape == (3, _M_TICKS, 15)

    sources = oracle.get("input_sources", [])
    assert len(sources) == 3
    assert [s["seed"] for s in sources] == [0, 1, 2]
    for source in sources:
        resolved = str(Path(source["path"]).resolve())
        assert resolved in expected_hashes
        assert source["sha256"] == expected_hashes[resolved]

    # Re-verification succeeds while on-disk bytes are untouched.
    runner_helpers.verify_input_sources(sources)

    # Post-load drift MUST fail closed via verify_input_sources.
    with seed_paths[1].open("ab") as fh:
        fh.write(b"\x00")
    with pytest.raises(ValueError, match="hash drift"):
        runner_helpers.verify_input_sources(sources)


def test_fails_closed_on_mid_load_source_hash_drift(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """load_replication_initiation_v2_ensemble() MUST re-verify load-time source
    hashes before returning so mid-load tampering fails closed.
    """
    seed_paths = _build_synthetic_ensemble(tmp_path, [1, 2])
    monkeypatch.setattr(repinit_helpers, "_KARR_NATIVE_ROOT", tmp_path)
    monkeypatch.setattr(repinit_helpers, "_catalog_n_seeds", lambda: 2)

    original_capture = runner_helpers.capture_input_source
    mutated = {"done": False}

    def _tamper_after_initial_capture(path: Path, **identity: Any) -> dict[str, Any]:
        result = original_capture(path, **identity)
        if not mutated["done"] and Path(path).resolve() == seed_paths[0].resolve():
            mutated["done"] = True
            # Append a byte after capture so end-of-load verify_input_sources sees drift.
            with seed_paths[0].open("ab") as fh:
                fh.write(b"\x01")
        return result

    monkeypatch.setattr(runner_helpers, "capture_input_source", _tamper_after_initial_capture)
    with pytest.raises(ValueError, match="hash drift|Consumed input source"):
        repinit_helpers.load_replication_initiation_v2_ensemble()


# ---------------------------------------------------------------------------
# 2. Fail-closed metadata/rng_seed and cross-seed schema/tick-count guards
# ---------------------------------------------------------------------------


def test_fails_closed_when_metadata_rng_seed_missing(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Missing metadata/rng_seed MUST fail closed (never silently accepted)."""
    _build_synthetic_ensemble(tmp_path, [None])
    monkeypatch.setattr(repinit_helpers, "_KARR_NATIVE_ROOT", tmp_path)
    monkeypatch.setattr(repinit_helpers, "_catalog_n_seeds", lambda: 1)

    with pytest.raises((repinit_helpers.RepInitTraceIdentityError, ValueError), match="rng_seed"):
        repinit_helpers.load_replication_initiation_v2_ensemble()


@pytest.mark.parametrize(
    ("case_name", "rng_seeds", "forbidden_substring", "expected_seed_marker"),
    [
        # 0-based rng_seed=0 in s000 violates RepInit's pinned 1-based seed+1 contract.
        ("zero_based_in_s000", [0], None, "s000"),
        # Swapped seeds (2 in s000, 1 in s001) must fail against expected 1, not expected 0.
        ("swapped_s000_s001", [2, 1], "!= 0", "s000"),
        # Duplicate rng_seed (1 in s000 AND 1 in s001) must pass s000 and reject s001.
        ("duplicate_rng_seed", [1, 1], "!= 0", "s001"),
    ],
    ids=["zero_based_in_s000", "swapped_s000_s001", "duplicate_rng_seed"],
)
def test_fails_closed_when_metadata_rng_seed_violates_one_based_contract(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    case_name: str,
    rng_seeds: list[int | None],
    forbidden_substring: str | None,
    expected_seed_marker: str,
) -> None:
    """Every seed s{i:03d} MUST carry metadata/rng_seed == i + 1; 0-based,
    swapped, or duplicate rng_seed values MUST fail closed on the offending seed.
    """
    _build_synthetic_ensemble(tmp_path, rng_seeds)
    monkeypatch.setattr(repinit_helpers, "_KARR_NATIVE_ROOT", tmp_path)
    monkeypatch.setattr(repinit_helpers, "_catalog_n_seeds", lambda: len(rng_seeds))

    with pytest.raises((repinit_helpers.RepInitTraceIdentityError, ValueError)) as exc_info:
        repinit_helpers.load_replication_initiation_v2_ensemble()

    message = str(exc_info.value)
    assert expected_seed_marker in message, (
        f"[{case_name}] expected offending seed directory {expected_seed_marker!r} in error, got: {message}"
    )
    if forbidden_substring is not None:
        assert forbidden_substring not in message, (
            f"[{case_name}] failed for obsolete 0-based comparison ({forbidden_substring!r}) "
            f"instead of 1-based seed+1 validation: {message}"
        )


def test_fails_closed_on_channel_schema_width_and_tick_drift_across_seeds(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Cross-seed channel key drift, vector-width drift, and tick-count drift
    MUST fail closed on the offending seed (after accepting valid s000 rng_seed=1).
    """
    # Case A: channel-key drift (extra channel in s001)
    root_keys = tmp_path / "keys_drift"
    _build_synthetic_ensemble(root_keys, [1, 2], per_seed_kwargs={1: {"extra_channel": "unexpectedChan"}})
    monkeypatch.setattr(repinit_helpers, "_KARR_NATIVE_ROOT", root_keys)
    monkeypatch.setattr(repinit_helpers, "_catalog_n_seeds", lambda: 2)
    with pytest.raises((repinit_helpers.RepInitTraceIdentityError, ValueError)) as exc_keys:
        repinit_helpers.load_replication_initiation_v2_ensemble()
    assert "!= 0" not in str(exc_keys.value)
    assert "s001" in str(exc_keys.value)

    # Case B: channel vector-width drift (substrates width 6 in s001 vs 5 in s000)
    root_width = tmp_path / "width_drift"
    _build_synthetic_ensemble(root_width, [1, 2], per_seed_kwargs={1: {"substrates_width": 6}})
    monkeypatch.setattr(repinit_helpers, "_KARR_NATIVE_ROOT", root_width)
    monkeypatch.setattr(repinit_helpers, "_catalog_n_seeds", lambda: 2)
    with pytest.raises((repinit_helpers.RepInitTraceIdentityError, ValueError)) as exc_width:
        repinit_helpers.load_replication_initiation_v2_ensemble()
    assert "!= 0" not in str(exc_width.value)
    assert "s001" in str(exc_width.value)

    # Case C: tick-count drift (150 ticks in s001 states_after/substrates)
    root_ticks = tmp_path / "ticks_drift"
    _build_synthetic_ensemble(
        root_ticks,
        [1, 2],
        per_seed_kwargs={1: {"override_channel_ticks": {("states_after", "substrates"): 150}}},
    )
    monkeypatch.setattr(repinit_helpers, "_KARR_NATIVE_ROOT", root_ticks)
    monkeypatch.setattr(repinit_helpers, "_catalog_n_seeds", lambda: 2)
    with pytest.raises((repinit_helpers.RepInitTraceIdentityError, ValueError), match="tick"):
        repinit_helpers.load_replication_initiation_v2_ensemble()


# ---------------------------------------------------------------------------
# 3. Shared runner & schema isolation guard (zero staling of other processes)
# ---------------------------------------------------------------------------


def test_shared_runner_and_schema_files_untouched_relative_to_3530ac95() -> None:
    """Fixing RepInit's 1-based rng_seed contract belongs strictly inside
    _l2_2_repinit_runner_helpers.py; _l2_2_design_a_runner_helpers.py,
    l2_2_design_a_runner.py, and scripts/l22_evidence/schema.py MUST remain
    byte-identical to base 3530ac959664e9264ea4c0dda612e4ae125b9dcd.
    """
    for rel_path, expected_sha256 in _PROTECTED_FILE_SHA256_AT_3530AC95.items():
        actual = _sha256_file(_REPO_ROOT / rel_path)
        assert actual == expected_sha256, (
            f"Protected shared file {rel_path!r} drifted from 3530ac95 baseline "
            f"(expected {expected_sha256}, got {actual}); fix must stay scoped to "
            "tests/vivarium/_l2_2_repinit_runner_helpers.py only."
        )


# ---------------------------------------------------------------------------
# 4. Real 50-seed staged M200 ensemble verification (CI-portable skip)
# ---------------------------------------------------------------------------


def test_real_50_seed_staged_ensemble_loads_with_verified_manifest_hashes() -> None:
    """When all 50 genuine M200 traces are staged locally,
    load_replication_initiation_v2_ensemble() MUST load all 50 seeds with
    0-based seed_ids 0..49, shape (50, 200, *), and 50/50 load-time SHA256
    input_sources matching REPINIT_SEED_MANIFEST.json.
    """
    _skip_if_raw_data_absent()

    manifest = json.loads(_MANIFEST_PATH.read_text(encoding="utf-8"))
    assert len(manifest) == _N_SEEDS
    manifest_sha_by_seed = {int(entry["seed"]): str(entry["sha256"]).lower() for entry in manifest}

    oracle = repinit_helpers.load_replication_initiation_v2_ensemble()

    assert oracle["process"] == _PROCESS_NAME
    assert oracle["canonical_seed_count"] == _N_SEEDS
    assert oracle["n_ticks_available"] == _M_TICKS
    assert oracle["seed_ids"] == list(range(_N_SEEDS))
    assert oracle["before_substrates"].shape == (_N_SEEDS, _M_TICKS, 5)
    assert oracle["after_substrates"].shape == (_N_SEEDS, _M_TICKS, 5)
    assert oracle["before_complexs"].shape == (_N_SEEDS, _M_TICKS, 15)
    assert oracle["after_complexs"].shape == (_N_SEEDS, _M_TICKS, 15)

    sources = oracle.get("input_sources", [])
    assert len(sources) == _N_SEEDS
    assert [int(source["seed"]) for source in sources] == list(range(_N_SEEDS))
    for source in sources:
        seed = int(source["seed"])
        assert str(source["sha256"]).lower() == manifest_sha_by_seed[seed], (
            f"seed {seed}: loaded input_source sha256 disagrees with REPINIT_SEED_MANIFEST.json"
        )
    runner_helpers.verify_input_sources(sources)
