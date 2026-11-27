"""Regression tests for primary-source KarrTranscriptionV3Process scaling and zero-RNAP invariants.

Reconciled during Tranche-3 R14 independent review against preserved legacy RED
receipts in ``artifacts/tranche3/transcription_doer/combined_transcription_pytest.log``:
the Bug-7 ``_mechanism_scale`` ODE surrogate patch was superseded by the
primary-source ``Transcription.m`` RNAP state machine and fixture-derived
``calc_resource_requirements``. Zero-RNAP, grant-bounded drain, and TU
fold-change invariants are retained on the canonical 335-TU surface.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

# Ensure pytest imports from this worktree even if another editable install exists.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in loaded.parents:
        for mod_name in list(sys.modules):
            if mod_name == "opencell" or mod_name.startswith("opencell."):
                del sys.modules[mod_name]

from opencell.vivarium.karr_transcription_v3 import KarrTranscriptionV3Process


def _make_state(
    process: KarrTranscriptionV3Process,
    *,
    n_active_rnap: float | None = None,
    ntp_pool: float = 5000.0,
    water_pool: float = 100.0,
) -> dict:
    active = (
        float(process._fallback_n_active_rnap)
        if n_active_rnap is None
        else float(n_active_rnap)
    )
    substrates = {wid: 0.0 for wid in process.substrate_wids}
    for ntp in ("ATP", "CTP", "GTP", "UTP"):
        substrates[ntp] = float(ntp_pool)
    substrates["H2O"] = float(water_pool)
    return {
        "rna": {"counts": {tu: 0.0 for tu in process.tu_wids}},
        "substrates": substrates,
        "complex": {"counts": {"RNA_POLYMERASE": active, "RNA_POLYMERASE_HOLOENZYME": 0.0}},
        "protein": {
            "counts": {
                wid: float(process._enzyme_snapshot_by_wid.get(wid, 0.0))
                for wid in process.monomer_enzyme_wids
            }
        },
    }


def test_fixture_elongation_rate_and_nmp_composition_are_normalized() -> None:
    proc = KarrTranscriptionV3Process({})
    assert np.isfinite(proc.elongation_rate) and proc.elongation_rate > 0.0
    assert proc.nmp_composition.shape == (4,)
    assert np.all(proc.nmp_composition > 0.0)
    assert np.isclose(float(np.sum(proc.nmp_composition)), 1.0, rtol=1e-12, atol=0.0)


def test_resource_requirements_scale_linearly_with_active_rnap() -> None:
    proc = KarrTranscriptionV3Process({})
    req_10 = proc.calc_resource_requirements(10.0, dt_s=1.0)
    req_35 = proc.calc_resource_requirements(35.0, dt_s=1.0)
    for wid in ("ATP", "CTP", "GTP", "UTP", "H2O"):
        assert req_10[wid] > 0.0
        assert np.isclose(req_35[wid] / req_10[wid], 3.5, rtol=1e-12)


def test_ntp_drain_is_bounded_and_balanced_by_ppi() -> None:
    proc = KarrTranscriptionV3Process({"rng_seed": 0})
    state = _make_state(proc, ntp_pool=5000.0, water_pool=100.0)
    update = proc.next_update(1.0, state)
    subs = update.get("substrates", {})
    ntp_consumed = sum(-float(subs.get(ntp, 0.0)) for ntp in ("ATP", "CTP", "GTP", "UTP"))
    assert 0.0 < ntp_consumed <= proc._fallback_n_active_rnap * proc.elongation_rate
    assert float(subs.get("PPI", 0.0)) == ntp_consumed


def test_fold_change_multipliers_still_work() -> None:
    target_tu = "TU_140"
    proc_on = KarrTranscriptionV3Process({"rng_seed": 0})
    proc_off = KarrTranscriptionV3Process({"rng_seed": 0})

    state_on = _make_state(proc_on)
    state_on["tx_rate_fold_change"] = {tu: (50.0 if tu == target_tu else 0.0) for tu in proc_on.tu_wids}
    state_off = _make_state(proc_off)
    state_off["tx_rate_fold_change"] = {tu: 0.0 for tu in proc_off.tu_wids}

    produced_on = 0.0
    produced_off = 0.0
    for _ in range(100):
        produced_on += float(proc_on.next_update(1.0, state_on).get("rna", {}).get("counts", {}).get(target_tu, 0.0))
        produced_off += float(proc_off.next_update(1.0, state_off).get("rna", {}).get("counts", {}).get(target_tu, 0.0))
    assert produced_on > produced_off and produced_on >= 1.0


def test_zero_rnap_yields_zero_synth_and_zero_drain() -> None:
    proc = KarrTranscriptionV3Process({})
    state = _make_state(proc, n_active_rnap=0.0)
    update = proc.next_update(1.0, state)

    rna_deltas = np.array(list(update.get("rna", {}).get("counts", {}).values()), dtype=float)
    assert np.all(rna_deltas <= 0.0)
    assert float(sum(update.get("substrates", {}).values())) == 0.0
