"""Independent reviewer regression guards for Tranche-3 R14 Transcription (REJECT).

Frozen by the independent reviewer against doer commits ``d9fb6bb..bf3c4d9``
without altering the original frozen contract
``tests/vivarium/test_tranche3_transcription_source_contract.py``
(SHA256 ``04e1905cd21952fc6749ce70691ac624e7f381fc7964db68221a0354467d39f7``).

Primary-source defects guarded here:
1. ``Transcription.m:627-633`` defines total RNAPs as
   ``nTotPols = nFrePols + nBndPols + nFreHols + nBndHols``
   (free ``enzymes`` PLUS bound ``boundEnzymes``). Ignoring ``boundEnzymes``
   when free ``enzymes[RNA_POLYMERASE] == 0`` (as on 60/100 real Karr oracle
   ticks) makes ``KarrTranscriptionV3Process`` return ``{}`` (dead silent) in
   the Design-A runner and collapses 100-tick NTP elongation from 63,168 to
   2,913 (0 RNAs terminated vs 65 in Karr).
2. ``Transcription.m:967-972`` and ``PROCESS_CATALOG.yaml``
   (``output_channels: [substrates, rnas, boundEnzymes]``) require
   ``boundEnzymes`` tracking/emission on the canonical process rather than
   leaving ``boundEnzymes`` identically unchanged on every tick.
3. ``scripts/pre_l25_honesty.py`` evidence line spans for ``Transcription``
   must have zero out-of-bounds line errors, and
   ``data/schemas/per_process_wiring/Transcription.yaml`` OC anchors for
   ``KarrTranscriptionV3Process`` must match actual AST line ranges.
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path
from typing import Any

import numpy as np
import yaml

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
if "opencell" in sys.modules:
    loaded = Path(getattr(sys.modules["opencell"], "__file__", "")).resolve()
    if _REPO_ROOT not in loaded.parents:
        for mod_name in list(sys.modules):
            if mod_name == "opencell" or mod_name.startswith("opencell."):
                del sys.modules[mod_name]

from opencell.vivarium.karr_transcription_v3 import KarrTranscriptionV3Process  # noqa: E402
from scripts import pre_l25_honesty  # noqa: E402
from tests.vivarium._l2_2_design_a_runner_helpers import (  # noqa: E402
    _load_transcription_oracle,
    _run_transcription_tick,
    _transcription_projection_inputs,
)
from tests.vivarium.l2_replay_common import load_fixture_channel_wids  # noqa: E402

_WIRING_YAML_PATH = _REPO_ROOT / "data" / "schemas" / "per_process_wiring" / "Transcription.yaml"
_V3_MODULE_PATH = _REPO_ROOT / "opencell" / "vivarium" / "karr_transcription_v3.py"


def test_direct_v3_honors_bound_rnaps_when_free_rnap_is_zero_and_emits_bound_enzymes() -> None:
    """Transcription.m:627-633,967-972: free RNAP=0 with bound RNAP=40 must transcribe and update boundEnzymes."""
    proc = KarrTranscriptionV3Process(
        {"use_allocator_budget": True, "write_substrate_deltas": True, "rng_seed": 0}
    )
    state: dict[str, Any] = {
        "rna": {"counts": {tu: 0.0 for tu in proc.tu_wids}},
        "substrates": {wid: 20000.0 for wid in proc.substrate_wids},
        "substrates_allocated": {
            proc.name: {
                "ATP": 5000.0,
                "CTP": 5000.0,
                "GTP": 5000.0,
                "UTP": 5000.0,
                "H2O": 100.0,
            }
        },
        # Exact Karr t=0 split from Transcription_flat.mat: 0 free RNAPs, 40 bound RNAPs.
        "complex": {"counts": {"RNA_POLYMERASE": 0.0, "RNA_POLYMERASE_HOLOENZYME": 0.0}},
        "protein": {
            "counts": {
                "MG_249_MONOMER": 13.0,
                "MG_282_MONOMER": 50.0,
                "MG_141_MONOMER": 17.0,
                "MG_027_MONOMER": 124.0,
            }
        },
        "enzymes": {
            "MG_249_MONOMER": 13.0,
            "MG_282_MONOMER": 50.0,
            "MG_141_MONOMER": 17.0,
            "MG_027_MONOMER": 124.0,
            "RNA_POLYMERASE": 0.0,
            "RNA_POLYMERASE_HOLOENZYME": 0.0,
        },
        "boundEnzymes": {
            "MG_249_MONOMER": 0.0,
            "MG_282_MONOMER": 0.0,
            "MG_141_MONOMER": 0.0,
            "MG_027_MONOMER": 0.0,
            "RNA_POLYMERASE": 40.0,
            "RNA_POLYMERASE_HOLOENZYME": 0.0,
        },
    }

    total_ntp = 0.0
    any_bound_enzyme_update = False
    for _ in range(25):
        update = proc.next_update(1.0, state)
        subs = update.get("substrates", {})
        tick_ntp = sum(-float(subs.get(ntp, 0.0)) for ntp in ("ATP", "CTP", "GTP", "UTP"))
        assert float(subs.get("PPI", 0.0)) == tick_ntp
        total_ntp += tick_ntp
        bnd_upd = update.get("boundEnzymes", {})
        if isinstance(bnd_upd, dict) and any(float(v) != 0.0 for v in bnd_upd.values()):
            any_bound_enzyme_update = True

    assert total_ntp > 0.0, (
        "KarrTranscriptionV3Process went dead silent when free RNA_POLYMERASE=0 and "
        "boundEnzymes['RNA_POLYMERASE']=40 (violates Transcription.m:627-633 nTotPols = free + bound)"
    )
    assert any_bound_enzyme_update, (
        "KarrTranscriptionV3Process emitted zero boundEnzymes updates across 25 active ticks "
        "(violates Transcription.m:967-972 and PROCESS_CATALOG.yaml output_channels)"
    )


def test_design_a_runner_transcribes_on_real_oracle_ticks_with_zero_free_rnap() -> None:
    """Design-A _run_transcription_tick must not collapse to dead silent when oracle enzymes[RNAP]==0."""
    oracle = _load_transcription_oracle()
    inputs = _transcription_projection_inputs()
    sub_wids = list(inputs["oc_substrate_wids"])
    enz_wids = list(load_fixture_channel_wids("Transcription", "enzymes"))
    rna_wids = list(inputs["oc_rna_wids"])

    # Ticks 0, 2, 3, 8 all have oracle_before_enzymes[RNA_POLYMERASE] == 0 and
    # oracle_before_bound_enzymes[RNA_POLYMERASE] in {39, 40}, with Karr elongating
    # 43, 1340, 1800, 1735 NTPs respectively.
    checked_ticks = (0, 2, 3, 8)
    ntp_by_tick: dict[int, int] = {}
    for tick in checked_ticks:
        snap = {
            "substrate_wids": sub_wids,
            "enzyme_wids": enz_wids,
            "rna_wids": rna_wids,
            "oracle_before_substrates": oracle["before_substrates"][0, tick],
            "oracle_before_enzymes": oracle["before_enzymes"][0, tick],
            "oracle_before_bound_enzymes": oracle["before_bound_enzymes"][0, tick],
            "oracle_before_rnas": oracle["before_rnas"][0, tick],
        }
        assert int(snap["oracle_before_enzymes"][4]) == 0
        assert int(snap["oracle_before_bound_enzymes"][4]) >= 38
        out = _run_transcription_tick(0, tick, snap)
        ds = out["substrates"] - snap["oracle_before_substrates"]
        ntp_used = int(np.rint(-np.sum(ds[:4])))
        ppi_prod = int(np.rint(ds[9]))
        assert ppi_prod == ntp_used
        ntp_by_tick[tick] = ntp_used

    # Ticks 2, 3, 8 have all four NTPs generously available in Karr (>1300 NTPs consumed).
    for tick in (2, 3, 8):
        assert ntp_by_tick[tick] >= 500, (
            f"Design-A runner tick={tick} (enzymes[RNAP]=0, boundEnzymes[RNAP]>=39) collapsed to "
            f"{ntp_by_tick[tick]} NTPs (expected >=500 from ~35 active bound RNAPs; all checked={ntp_by_tick})"
        )


def test_pre_l25_honesty_baseline_has_zero_transcription_evidence_integrity_errors() -> None:
    """PRE_L25_HONESTY_BASELINE Transcription evidence spans must pass pre_l25_honesty audit."""
    baseline_path = _REPO_ROOT / "docs" / "phase_f" / "pre_l25" / "PRE_L25_HONESTY_BASELINE.yaml"
    audit = pre_l25_honesty.audit_baseline(baseline_path, root=_REPO_ROOT)
    assert audit.process_count == 28, f"Honesty audit failed to load baseline: {audit.problems}"
    tx_problems = [p for p in audit.problems if "Transcription/" in p]
    assert not tx_problems, f"PRE_L25_HONESTY_BASELINE Transcription integrity errors: {tx_problems}"


def test_transcription_wiring_yaml_v3_anchors_match_actual_ast_spans() -> None:
    """data/schemas/per_process_wiring/Transcription.yaml v3 anchors must match real AST line ranges."""
    src = _V3_MODULE_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)
    spans: dict[str, tuple[int, int]] = {}
    tracked_symbols = {
        "KarrTranscriptionV3Process",
        "__init__",
        "calc_resource_requirements",
        "ports_schema",
        "next_update",
    }
    for node in ast.walk(tree):
        if isinstance(node, (ast.ClassDef, ast.FunctionDef)) and node.name in tracked_symbols:
            spans[node.name] = (int(node.lineno), int(node.end_lineno or node.lineno))

    wiring = yaml.safe_load(_WIRING_YAML_PATH.read_text(encoding="utf-8"))

    def _parse_span(raw: str) -> tuple[int, int]:
        lo_s, hi_s = str(raw).split("-", maxsplit=1)
        return int(lo_s), int(hi_s)

    checks = [
        (
            "integration_touchpoints.calcFluxBounds.oc",
            wiring["integration_touchpoints"]["calcFluxBounds"]["oc"]["source"]["lines"],
            spans["KarrTranscriptionV3Process"],
        ),
        (
            "unit_conversion_chain.steps[0].anchor",
            wiring["unit_conversion_chain"]["steps"][0]["anchor"]["lines"],
            spans["next_update"],
        ),
        (
            "source_anchors.oc_blocks.v3_ports_schema",
            wiring["source_anchors"]["oc_blocks"]["v3_ports_schema"]["lines"],
            spans["ports_schema"],
        ),
    ]
    bad: list[str] = []
    for label, recorded_raw, (actual_lo, actual_hi) in checks:
        rec_lo, rec_hi = _parse_span(recorded_raw)
        if rec_lo < actual_lo or rec_hi > actual_hi:
            bad.append(f"{label}: recorded {rec_lo}-{rec_hi} outside actual {actual_lo}-{actual_hi}")
    assert not bad, f"Transcription.yaml contains stale/out-of-range v3 AST anchors: {bad}"
