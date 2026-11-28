"""Frozen Design-A before/projection adapter contract for Karr ProteinDecay (Tranche 3 / Cohort 3).

Authoritative catalog entry (docs/phase_f/l2_2_design_a/PROCESS_CATALOG.yaml):
  - name: ProteinDecay
    oc_module: opencell/vivarium/karr_protein_decay_light.py
    bucket: ALGORITHMIC_SHALLOW
    in_scope_L2_2: true
    M_ticks: 200
    N_seeds: 50
    event_density: sparse
    input_channels: [substrates, enzymes, monomers, complexs]
    output_channels: [substrates, monomers, complexs]
    primary_channel: monomers
    karr_artifact: per_process_traces_v2

Root adapter defect pinned by this contract:
1. `l2_replay_common.apply_count_update` ignores `monomers`, `complexs`, and `RNAs`
   keys and lacks elementwise accumulation for `{form_name: {wid: [6]}}` / `{wid: [6]}`
   compartment vectors.
2. `_l2_2_design_a_runner_helpers._format_ensemble_channels("ProteinDecay")` drops the
   full `(6, 4820)` monomers / `(6, 1206)` complexs before cubes and omits `RNAs` and
   `boundEnzymes`.
3. `l2_2_design_a_runner.run_design_a` + `_l2_2_design_a_runner_helpers._run_protein_decay_tick`
   feed only collapsed 482/147 vectors into `protein.counts`/`complex.counts`, leaving
   `monomers` (4820x6), `complexs` (1206x6), and `RNAs` (7x6) all zero -> silent 0/20
   dead-tick collapse against genuine seed-0 Karr M200 traces (which mutate monomers on
   9/20 and substrates on 10/20 ticks, including deterministic signal-sequence decay on
   tick 3).

Do NOT weaken these assertions or launder `states_after` / `trace_hint`.
"""

from __future__ import annotations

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
        for _mod_name in list(sys.modules):
            if _mod_name == "opencell" or _mod_name.startswith("opencell."):
                del sys.modules[_mod_name]

_HELPER_DIR = Path(__file__).resolve().parent
if str(_HELPER_DIR) not in sys.path:
    sys.path.insert(0, str(_HELPER_DIR))

import l2_2_design_a_runner as design_a_runner  # noqa: E402
import l2_replay_common as l2c  # noqa: E402
from opencell.vivarium.karr_protein_decay_light import ProteinDecayLightProcess  # noqa: E402
from opencell.vivarium.protein_state import COMPARTMENTS  # noqa: E402

runner_helpers = design_a_runner.runner_helpers

_SEED0_M200_PATH = (
    _REPO_ROOT
    / "data"
    / "m1_sources"
    / "karr_native"
    / "per_process_traces_v2"
    / "ProteinDecay_100ticks.mat"
)
_COL_C = COMPARTMENTS.index("c")


def _zero_vec() -> list[float]:
    return [0.0] * len(COMPARTMENTS)


def _c_vec(count: float) -> list[float]:
    vec = _zero_vec()
    vec[_COL_C] = float(count)
    return vec


def _load_seed0_slice(n_ticks: int = 20) -> dict[str, dict[str, np.ndarray]]:
    """Read genuine seed-0 M200 before/after slices directly from staged HDF5."""
    assert _SEED0_M200_PATH.is_file(), f"Missing staged seed-0 M200 trace: {_SEED0_M200_PATH}"
    out: dict[str, dict[str, np.ndarray]] = {"before": {}, "after": {}}
    with h5py.File(_SEED0_M200_PATH, "r") as handle:
        recorded_ticks = int(np.asarray(handle["metadata/n_ticks"][()]).reshape(-1)[0])
        recorded_seed = int(np.asarray(handle["metadata/rng_seed"][()]).reshape(-1)[0])
        assert recorded_ticks == 200, f"Expected true M200 trace, got n_ticks={recorded_ticks}"
        assert recorded_seed == 0, f"Expected seed 0, got rng_seed={recorded_seed}"
        for side, group_name in (("before", "states_before"), ("after", "states_after")):
            for obs in ("substrates", "enzymes", "boundEnzymes", "monomers", "complexs", "RNAs"):
                ds = handle[group_name][obs]
                frames = [np.asarray(handle[ds[0, t]][()], dtype=np.float64) for t in range(n_ticks)]
                out[side][obs] = np.stack(frames, axis=0)
    return out


def _build_seed0_tick_state(
    process: ProteinDecayLightProcess,
    seed0: dict[str, dict[str, np.ndarray]],
    tick: int,
) -> tuple[dict[str, Any], np.ndarray, np.ndarray]:
    """Construct a clean `states_before`-only input dict for `_run_protein_decay_tick`."""
    before_sub = seed0["before"]["substrates"][tick].reshape(-1)
    before_enz = seed0["before"]["enzymes"][tick].reshape(-1)
    before_bound = seed0["before"]["boundEnzymes"][tick].reshape(-1)
    before_mono_raw = seed0["before"]["monomers"][tick]  # (6, 4820)
    before_cplx_raw = seed0["before"]["complexs"][tick]  # (6, 1206)
    before_rnas_raw = seed0["before"]["RNAs"][tick]  # (6, 7)

    before_mono_482 = l2c.project_trace_matrix_to_482(before_mono_raw)
    before_cplx_147 = runner_helpers._project_protein_decay_complex_cube(
        before_cplx_raw[np.newaxis, :, :]
    )[0]

    state: dict[str, Any] = {
        "substrate_wids": list(process.substrate_wids),
        "enzyme_wids": list(process.enzyme_wids),
        "monomer_wids": list(process.protein_wids),
        "complex_wids": list(process.complex_wids),
        "rna_wids": list(process.rna_wids),
        "oracle_before_substrates": before_sub,
        "oracle_before_enzymes": before_enz,
        "oracle_before_bound_enzymes": before_bound,
        "oracle_before_monomers": before_mono_482,
        "oracle_before_complexs": before_cplx_147,
        "oracle_before_monomers_raw": before_mono_raw,
        "oracle_before_complexs_raw": before_cplx_raw,
        "oracle_before_rnas_raw": before_rnas_raw,
    }
    return state, before_mono_482, before_sub


# ---------------------------------------------------------------------------
# 1. apply_count_update accumulates nested {form_name: {wid: [6]}} & RNAs [6]
# ---------------------------------------------------------------------------
def test_apply_count_update_accumulates_nested_protein_decay_vector_deltas() -> None:
    """`l2_replay_common.apply_count_update` must accumulate form- and compartment-
    preserving deltas emitted by `ProteinDecayLightProcess.next_update` elementwise
    (never ignore `monomers`/`complexs`/`RNAs` or overwrite existing vectors)."""
    proc = ProteinDecayLightProcess({"rng_seed": 7})
    wid = proc.monomer_base_wids[0]
    clpb_wid = proc.enzyme_wids[proc.enzyme_index_clpb_protease]

    state = l2c.build_state_template(proc)
    state["monomers"]["misfolded"][wid] = _c_vec(5.0)
    state["monomers"]["mature"][wid] = _c_vec(10.0)
    state["monomers"]["damaged"]["MG_048_MONOMER"] = _c_vec(3.0)
    state["complexs"]["damaged"]["MG_229_231_TETRAMER_ox"] = _c_vec(5.0)
    state["complexs"]["damaged"]["MG_0001_048"] = _c_vec(1.0)
    state["RNAs"]["MG_0001"] = _c_vec(4.0)
    state["enzymes"][clpb_wid] = 5.0
    state["substrates"]["ATP"] = 100.0
    state["substrates"]["H2O"] = 100.0
    state["substrates"]["H"] = 50.0
    state["substrates_allocated"][proc.name]["ATP"] = 2.0
    state["substrates_allocated"][proc.name]["H2O"] = 2.0
    state["substrates_allocated"][proc.name]["H"] = 4.0

    update = proc.next_update(1.0, state)
    l2c.apply_count_update(state, update)

    np.testing.assert_array_equal(
        np.asarray(state["monomers"]["misfolded"][wid], dtype=np.float64),
        np.asarray(_c_vec(3.0)),
    )
    np.testing.assert_array_equal(
        np.asarray(state["monomers"]["mature"][wid], dtype=np.float64),
        np.asarray(_c_vec(12.0)),
    )
    np.testing.assert_array_equal(
        np.asarray(state["monomers"]["damaged"]["MG_048_MONOMER"], dtype=np.float64),
        np.asarray(_c_vec(4.0)),
    )
    np.testing.assert_array_equal(
        np.asarray(state["complexs"]["damaged"]["MG_229_231_TETRAMER_ox"], dtype=np.float64),
        np.asarray(_c_vec(4.0)),
    )
    np.testing.assert_array_equal(
        np.asarray(state["complexs"]["damaged"]["MG_0001_048"], dtype=np.float64),
        np.asarray(_c_vec(0.0)),
    )
    np.testing.assert_array_equal(
        np.asarray(state["RNAs"]["MG_0001"], dtype=np.float64),
        np.asarray(_c_vec(5.0)),
    )
    # Refolding consumes 2 ATP, 2 H2O and produces +2 ADP, +2 PI, +2 H;
    # MG_229_231_TETRAMER_ox consumes 4 H and produces +1 O2 -> net H delta = -2.
    assert state["substrates"]["ATP"] == 98.0
    assert state["substrates"]["H2O"] == 98.0
    assert state["substrates"]["H"] == 48.0
    assert state["substrates"]["O2"] == 1.0


# ---------------------------------------------------------------------------
# 2. _run_protein_decay_tick restores full seed-0 before-state & emits real mutations
# ---------------------------------------------------------------------------
def test_protein_decay_tick_restores_full_seed0_before_state_and_emits_real_mutations() -> None:
    """`_run_protein_decay_tick` must restore full `(4820, 6)` monomers, `(1206, 6)`
    complexs, and `(7, 6)` RNAs from genuine seed-0 `states_before` (without any
    `states_after`/`trace_hint`), emit real active mutations over ticks 0..19 (eliminating
    the 0/20 dead-tick collapse), match deterministic signal-sequence tick 3 exactly, and
    preserve exact integer counts across all projected output channels."""
    seed0 = _load_seed0_slice(n_ticks=20)
    proc = runner_helpers._protein_decay_process(0)

    mono_mut_ticks = 0
    sub_mut_ticks = 0
    tick3_result: dict[str, Any] | None = None
    tick3_before_mono: np.ndarray | None = None
    tick3_before_sub: np.ndarray | None = None

    for tick in range(20):
        state, before_mono_482, before_sub = _build_seed0_tick_state(proc, seed0, tick)
        result = runner_helpers._run_protein_decay_tick(seed=0, tick=tick, state=state)

        for key, expected_len in (
            ("substrates", len(proc.substrate_wids)),
            ("monomers", len(proc.protein_wids)),
            ("complexs", len(proc.complex_wids)),
        ):
            vec = np.asarray(result[key], dtype=np.float64)
            assert vec.shape == (expected_len,), f"tick={tick} {key} shape={vec.shape}"
            assert np.all(np.isfinite(vec)), f"tick={tick} {key} contains non-finite values"
            assert np.array_equal(np.rint(vec), vec), f"tick={tick} {key} non-integral"

        if not np.array_equal(result["monomers"], before_mono_482):
            mono_mut_ticks += 1
        if not np.array_equal(result["substrates"], before_sub):
            sub_mut_ticks += 1

        if tick == 3:
            tick3_result = result
            tick3_before_mono = before_mono_482
            tick3_before_sub = before_sub

    assert tick3_result is not None
    assert tick3_before_mono is not None
    assert tick3_before_sub is not None

    # Genuine seed-0 tick 3 has 1 cytosolic signalSequence monomer (halfLife=0) with
    # Lon + all 6 peptidases + ATP/H2O present -> deterministic 1-monomer decay and
    # bit-exact MATLAB substrate stoichiometry.
    karr_after_sub_t3 = seed0["after"]["substrates"][3].reshape(-1)
    karr_after_mono_t3 = l2c.project_trace_matrix_to_482(seed0["after"]["monomers"][3])
    assert int(np.rint(karr_after_mono_t3 - tick3_before_mono).sum()) == -1
    assert int(np.rint(tick3_result["monomers"] - tick3_before_mono).sum()) == -1, (
        "Tick 3 deterministic signalSequence decay was lost (adapter collapsed 4820x6 before-state)"
    )
    np.testing.assert_array_equal(
        tick3_result["substrates"] - tick3_before_sub,
        karr_after_sub_t3 - tick3_before_sub,
    )

    # Genuine seed-0 has 9 monomer-mutating ticks and 10 substrate-mutating ticks in 0..19;
    # adapter must produce live active mutations rather than 0/20 dead-tick collapse.
    assert mono_mut_ticks >= 5, f"Expected live monomer mutations across ticks 0..19, got {mono_mut_ticks}/20"
    assert sub_mut_ticks >= 5, f"Expected live substrate mutations across ticks 0..19, got {sub_mut_ticks}/20"


# ---------------------------------------------------------------------------
# 3. Non-vacuous anti-laundering on a live mutating seed-0 tick
# ---------------------------------------------------------------------------
def test_protein_decay_tick_anti_laundering_ignores_poisoned_after_fields() -> None:
    """Poisoning `oracle_after_*` with large synthetic constants must not change any bit
    of `_run_protein_decay_tick` on a genuinely mutating tick (seed 0, tick 3)."""
    seed0 = _load_seed0_slice(n_ticks=4)
    proc = runner_helpers._protein_decay_process(0)

    clean_state, before_mono_482, _ = _build_seed0_tick_state(proc, seed0, tick=3)
    poisoned_state = dict(clean_state)
    poisoned_state["oracle_after_substrates"] = np.full(len(proc.substrate_wids), 99_999.0)
    poisoned_state["oracle_after_monomers"] = np.full(len(proc.protein_wids), 99_999.0)
    poisoned_state["oracle_after_complexs"] = np.full(len(proc.complex_wids), 99_999.0)

    res_clean = runner_helpers._run_protein_decay_tick(seed=0, tick=3, state=clean_state)
    res_poisoned = runner_helpers._run_protein_decay_tick(seed=0, tick=3, state=poisoned_state)

    for key in ("substrates", "monomers", "complexs"):
        np.testing.assert_array_equal(res_clean[key], res_poisoned[key])
    # Non-vacuity: the clean tick must actually mutate monomers on tick 3.
    assert int(np.rint(res_clean["monomers"] - before_mono_482).sum()) == -1


@pytest.fixture(scope="module")
def seed0_v2_oracle() -> dict[str, Any]:
    oracle = runner_helpers._load_v2_ensemble("ProteinDecay", max_seeds=1)
    assert oracle is not None
    return oracle


# ---------------------------------------------------------------------------
# 4. v2 ensemble oracle loader retains full before cubes + RNAs + boundEnzymes
# ---------------------------------------------------------------------------
def test_protein_decay_v2_oracle_preserves_full_before_cubes_and_rnas(
    seed0_v2_oracle: dict[str, Any],
) -> None:
    """`_load_v2_ensemble('ProteinDecay', max_seeds=1)` must retain the canonical
    `(1, 200, 482)` monomer projection AND expose full uncollapsed before cubes
    (`before_monomers_raw`, `before_complexs_raw`, `before_rnas_raw`,
    `before_bound_enzymes`) from genuine staged M200 traces."""
    oracle = seed0_v2_oracle
    assert int(oracle["canonical_seed_count"]) == 1
    assert int(oracle["n_ticks_available"]) == 200
    assert oracle["before_monomers"].shape == (1, 200, 482)
    assert oracle["after_monomers"].shape == (1, 200, 482)

    assert "before_monomers_raw" in oracle, (
        "ProteinDecay v2 oracle dropped full (6, 4820) before_monomers_raw cube"
    )
    assert "before_complexs_raw" in oracle, (
        "ProteinDecay v2 oracle dropped full (6, 1206) before_complexs_raw cube"
    )
    assert "before_rnas_raw" in oracle, (
        "ProteinDecay v2 oracle omitted before_rnas_raw (6, 7) cube"
    )
    assert "before_bound_enzymes" in oracle, (
        "ProteinDecay v2 oracle omitted before_bound_enzymes (9,)"
    )

    assert oracle["before_monomers_raw"].shape in {(1, 200, 6, 4820), (1, 200, 4820, 6)}
    assert oracle["before_complexs_raw"].shape in {(1, 200, 6, 1206), (1, 200, 1206, 6)}
    assert oracle["before_rnas_raw"].shape in {(1, 200, 6, 7), (1, 200, 7, 6)}
    assert oracle["before_bound_enzymes"].shape == (1, 200, 9)


# ---------------------------------------------------------------------------
# 5. End-to-end Design-A runner plumbs full before cubes into ProteinDecay ticks
# ---------------------------------------------------------------------------
def test_design_a_runner_plumbs_full_before_cubes_into_protein_decay_tick(
    seed0_v2_oracle: dict[str, Any],
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """`l2_2_design_a_runner.run_design_a` must plumb the full before cubes into
    `sample_state` for `ProteinDecay` so tick 3 executes real signal-sequence decay
    end-to-end (5-tick seed-0 smoke, NOT the full N50/M200 campaign)."""
    seed0_direct = _load_seed0_slice(n_ticks=5)

    monkeypatch.setattr(runner_helpers, "load_karr_oracle", lambda process: seed0_v2_oracle)

    captured: dict[int, tuple[dict[str, Any], dict[str, Any]]] = {}
    real_run_oc_tick = runner_helpers.run_oc_tick

    def _spy_run_oc_tick(process: str, seed: int, tick: int, state: dict[str, Any]) -> dict[str, Any]:
        result = real_run_oc_tick(process, seed, tick, state)
        captured[int(tick)] = (dict(state), dict(result))
        return result

    monkeypatch.setattr(runner_helpers, "run_oc_tick", _spy_run_oc_tick)

    design_a_runner.run_design_a(
        process="ProteinDecay",
        seeds=[0],
        m_ticks=5,
        out_dir=tmp_path / "pd_adapter_smoke",
        bootstrap_B=10,
    )

    assert 3 in captured
    t3_state, t3_result = captured[3]
    assert "oracle_before_monomers_raw" in t3_state, (
        "run_design_a did not plumb oracle_before_monomers_raw into ProteinDecay sample_state"
    )
    assert "oracle_before_complexs_raw" in t3_state, (
        "run_design_a did not plumb oracle_before_complexs_raw into ProteinDecay sample_state"
    )
    assert "oracle_before_rnas_raw" in t3_state, (
        "run_design_a did not plumb oracle_before_rnas_raw into ProteinDecay sample_state"
    )

    before_mono_t3 = l2c.project_trace_matrix_to_482(seed0_direct["before"]["monomers"][3])
    before_sub_t3 = seed0_direct["before"]["substrates"][3].reshape(-1)
    karr_after_sub_t3 = seed0_direct["after"]["substrates"][3].reshape(-1)

    assert int(np.rint(t3_result["monomers"] - before_mono_t3).sum()) == -1
    np.testing.assert_array_equal(
        t3_result["substrates"] - before_sub_t3,
        karr_after_sub_t3 - before_sub_t3,
    )
