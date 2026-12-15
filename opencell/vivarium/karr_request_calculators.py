"""Vivarium Step helpers that compute per-tick allocation requests."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from vivarium.core.process import Step

from opencell.m1.compartmented import AVOGADRO, SECONDS_PER_HOUR


def _consumed_wids_from_stoich(substrate_wids: list[str], stoich: np.ndarray) -> list[str]:
    consumed_idx = np.flatnonzero(np.any(np.asarray(stoich, dtype=np.int64) < 0, axis=1))
    return [substrate_wids[int(idx)] for idx in consumed_idx]


def _require_process_dependencies(
    owner: str, parameters: dict[str, Any], expected: dict[str, type]
) -> None:
    """Fail closed at construction unless every named parameter is the exact process family."""
    problems: list[str] = []
    for parameter, expected_cls in expected.items():
        value = parameters.get(parameter)
        if value is None:
            problems.append(f"{parameter} is missing (expected {expected_cls.__name__})")
        elif not isinstance(value, expected_cls):
            problems.append(
                f"{parameter} must be a {expected_cls.__name__}, got {type(value).__name__}"
            )
    if problems:
        raise ValueError(f"{owner} requires explicit process dependencies: " + "; ".join(problems))


def _request_from_available(
    substrate_state: dict[str, Any],
    target_wids: list[str],
    *,
    active: bool,
) -> dict[str, float]:
    if not active:
        return {wid: 0.0 for wid in target_wids}
    return {wid: max(0.0, float(substrate_state.get(wid, 0.0))) for wid in target_wids}


class _SafeDtMixin:
    def _safe_dt(self, timestep: float, eps: float | None = None) -> float:
        """Return a strictly-positive effective dt for substrate-demand scaling.

        Per RC-shared PR (2026-05-26): Vivarium Step.timestep can legitimately
        arrive as 0.0 between composite scheduling cycles. Naive `* timestep`
        scaling then collapses substrate demand to 0 and suppresses requests.

        Strategy: prefer the wrapped process's configured `time_step` when
        available; otherwise floor the incoming timestep at `eps` (default 1.0 s).
        """

        configured = getattr(getattr(self, "_proc", None), "parameters", {}).get("time_step")
        if configured is not None:
            configured_dt = float(configured)
            if configured_dt > 0.0:
                return configured_dt
        floor = 1.0 if eps is None else float(eps)
        return max(floor, float(timestep))


class RequestCalculatorD2(Step):
    """Emit D.2-real metabolite requests.

    Karr D.2 (MacromolecularComplexation) requests no metabolites in
    ``calcResourceRequirements_Current``, so this step writes zeros.
    """

    name = "request_calculator_d2"
    defaults: dict[str, Any] = {"d2_real_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        d2_real_proc = self.parameters.get("d2_real_proc")
        if d2_real_proc is None:
            raise ValueError("RequestCalculatorD2 requires parameter: d2_real_proc")
        self._d2_real_proc = d2_real_proc
        self._zero_requests = {wid: 0.0 for wid in self._d2_real_proc.substrate_wids}

    def ports_schema(self) -> dict[str, Any]:
        return {
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                    for wid in self._d2_real_proc.complex_wids
                }
            },
            "requests": {
                "karr_macromolecular_complexation": {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._d2_real_proc.substrate_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep, states
        return {"requests": {"karr_macromolecular_complexation": dict(self._zero_requests)}}


class RequestCalculatorPD(_SafeDtMixin, Step):
    """Estimate ProteinDecay substrate requirements via MATLAB calcResourceRequirements_Current."""

    name = "request_calculator_pd"
    defaults: dict[str, Any] = {"pd_light_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        pd_light_proc = self.parameters.get("pd_light_proc")
        if pd_light_proc is None:
            raise ValueError("RequestCalculatorPD requires parameter: pd_light_proc")
        self._pd_light_proc = pd_light_proc
        self._proc = pd_light_proc

    def ports_schema(self) -> dict[str, Any]:
        proc_schema = self._pd_light_proc.ports_schema()
        return {
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                    for wid in self._pd_light_proc.complex_wids
                }
            },
            "monomers": proc_schema["monomers"],
            "complexs": proc_schema["complexs"],
            "enzymes": proc_schema["enzymes"],
            "polypeptide": proc_schema["polypeptide"],
            "requests": {
                "karr_protein_decay_light": {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._pd_light_proc.allocation_substrate_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        if not bool(self._pd_light_proc.parameters["consume_atp_h2o"]):
            return {
                "requests": {
                    "karr_protein_decay_light": {
                        wid: 0.0 for wid in self._pd_light_proc.allocation_substrate_wids
                    }
                }
            }

        req_vec = self._pd_light_proc.calc_resource_requirements_current(
            states, timestep=self._safe_dt(timestep)
        )
        return {
            "requests": {
                "karr_protein_decay_light": {
                    wid: float(req_vec[idx])
                    for wid, idx in self._pd_light_proc.allocation_substrate_indices
                }
            }
        }


class RequestCalculatorRibAsm(Step):
    """Compute RibosomeAssembly GTP/H2O request from current subunit state."""

    name = "request_calculator_ribasm"
    defaults: dict[str, Any] = {"ribasm_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_ribosome_assembly import KarrRibosomeAssemblyProcess

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"ribasm_proc": KarrRibosomeAssemblyProcess},
        )
        self._ribasm_proc = self.parameters["ribasm_proc"]

    def ports_schema(self) -> dict[str, Any]:
        return {
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._ribasm_proc.substrate_wids
            },
            "rna": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                    for wid in self._ribasm_proc.rna_subunit_wids
                }
            },
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._ribasm_proc.protein_state_wids
                }
            },
            "requests": {
                self._ribasm_proc.name: {
                    self._ribasm_proc.substrate_wid_gtp: {
                        "_default": 0.0,
                        "_updater": "set",
                        "_emit": False,
                    },
                    self._ribasm_proc.substrate_wid_h2o: {
                        "_default": 0.0,
                        "_updater": "set",
                        "_emit": False,
                    },
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        formable = self._ribasm_proc.estimate_formable_without_substrates(states)
        hydrolysis_events = sum(
            int(formable.get(particle_wid, 0))
            * int(self._ribasm_proc.n_gtpases_per_particle[particle_wid])
            for particle_wid in self._ribasm_proc.complex_wids
        )
        request = float(max(0, hydrolysis_events))
        return {
            "requests": {
                self._ribasm_proc.name: {
                    self._ribasm_proc.substrate_wid_gtp: request,
                    self._ribasm_proc.substrate_wid_h2o: request,
                }
            }
        }


class RequestCalculatorTRNA(Step):
    """Compute allocation request for tRNA aminoacylation metabolites."""

    name = "request_calculator_trna"
    defaults: dict[str, Any] = {"trna_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        trna_proc = self.parameters.get("trna_proc")
        if trna_proc is None:
            raise ValueError("RequestCalculatorTRNA requires parameter: trna_proc")
        self._trna_proc = trna_proc
        self._consumed_substrate_wids = _consumed_wids_from_stoich(
            self._trna_proc.substrate_wids,
            self._trna_proc.reaction_stoich,
        )

    def ports_schema(self) -> dict[str, Any]:
        source_schema = self._trna_proc.ports_schema()
        return {
            **{port: source_schema[port] for port in (
                "substrates", "rna", "protein", "enzymes", "freeRNAs", "aminoacylatedRNAs"
            )},
            **({"complex": source_schema["complex"]} if "complex" in source_schema else {}),
            "requests": {
                self._trna_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._trna_proc.substrate_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        proc = self._trna_proc
        rna = states.get("rna", {})
        mature_store = rna.get("modified_counts", {})
        has_mature = isinstance(mature_store, dict) and any(
            wid != "*" for wid in mature_store
        )
        free_name = "modified_counts" if has_mature else "counts"
        free_store = rna.get(free_name, {})
        if not free_store and free_name == "counts":
            free_store = proc._legacy_vector_to_wid_counts(states.get("freeRNAs"), proc.free_rna_wids)
        charged_store = rna.get("aminoacylated_counts", {})
        if not charged_store:
            charged_store = proc._legacy_vector_to_wid_counts(
                states.get("aminoacylatedRNAs"), proc.aminoacylated_rna_wids
            )
        free = np.asarray([float(free_store.get(w, 0.0)) for w in proc.free_rna_wids])
        charged = np.asarray([
            float(charged_store.get(w, 0.0)) for w in proc.aminoacylated_rna_wids
        ])
        enzymes = proc._read_enzyme_vector(
            states=states,
            protein_count_store=states.get("protein", {}).get("counts", {}),
            complex_count_store=states.get("complex", {}).get("counts", {}),
        )
        # Vivarium Steps receive zero dt; their request covers the process's
        # next real step, never a zero-duration biological evolution.
        dt = float(timestep) if timestep > 0 else float(proc.parameters["time_step"])
        demand = np.maximum(0, -proc.reaction_stoich) @ np.minimum(
            proc.reaction_modification @ (free + charged + 1),
            proc.reaction_catalysis @ enzymes[:proc.n_species_enzymes] * dt,
        )
        return {"requests": {proc.name: {
            wid: float(value) for wid, value in zip(proc.substrate_wids, demand, strict=True)
        }}}


class RequestCalculatorRNAPathway(Step):
    """Compute shared requests for RNAProcessing + RNAModification."""

    name = "request_calculator_rna_pathway"
    defaults: dict[str, Any] = {"rna_processing_proc": None, "rna_modification_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        self._rp_proc = self.parameters.get("rna_processing_proc")
        self._rm_proc = self.parameters.get("rna_modification_proc")
        if self._rp_proc is None or self._rm_proc is None:
            raise ValueError(
                "RequestCalculatorRNAPathway requires rna_processing_proc and rna_modification_proc"
            )

    def ports_schema(self) -> dict[str, Any]:
        return {
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in sorted(
                    set(self._rp_proc.substrate_wids) | set(self._rm_proc.substrate_wids)
                )
            },
            "rna": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                    for wid in sorted(
                        set(self._rp_proc.rna_wids) | set(self._rm_proc.processed_rna_wids)
                    )
                }
            },
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in sorted(
                        set(self._rp_proc.monomer_enzyme_wids)
                        | set(self._rm_proc.monomer_enzyme_wids)
                    )
                }
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in sorted(
                        set(self._rp_proc.complex_enzyme_wids)
                        | set(self._rm_proc.complex_enzyme_wids)
                    )
                }
            },
            "requests": {
                self._rp_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._rp_proc.substrate_wids
                },
                self._rm_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._rm_proc.substrate_wids
                },
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        rp_request = self._rp_proc.calculate_request(states)
        rm_request = self._rm_proc.calculate_request(states)
        return {
            "requests": {
                self._rp_proc.name: rp_request,
                self._rm_proc.name: rm_request,
            }
        }


class RequestCalculatorProteinPathway(Step):
    """Compute shared requests for protein maturation pathway processes."""

    name = "request_calculator_protein_pathway"
    defaults: dict[str, Any] = {
        "protein_processing_i_proc": None,
        "protein_processing_ii_proc": None,
        "protein_modification_proc": None,
        "protein_folding_proc": None,
        "protein_translocation_proc": None,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_protein_folding import KarrProteinFoldingProcess
        from opencell.vivarium.karr_protein_modification import (
            KarrProteinModificationProcess,
        )
        from opencell.vivarium.karr_protein_processing_i import (
            KarrProteinProcessingIProcess,
        )
        from opencell.vivarium.karr_protein_processing_ii import (
            KarrProteinProcessingIIProcess,
        )
        from opencell.vivarium.karr_protein_translocation import (
            KarrProteinTranslocationProcess,
        )

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {
                "protein_processing_i_proc": KarrProteinProcessingIProcess,
                "protein_processing_ii_proc": KarrProteinProcessingIIProcess,
                "protein_modification_proc": KarrProteinModificationProcess,
                "protein_folding_proc": KarrProteinFoldingProcess,
                "protein_translocation_proc": KarrProteinTranslocationProcess,
            },
        )
        self._pp1_proc = self.parameters["protein_processing_i_proc"]
        self._pp2_proc = self.parameters["protein_processing_ii_proc"]
        self._pm_proc = self.parameters["protein_modification_proc"]
        self._pf_proc = self.parameters["protein_folding_proc"]
        self._pt_proc = self.parameters["protein_translocation_proc"]

    def ports_schema(self) -> dict[str, Any]:
        from opencell.vivarium.protein_state import MIGRATED_WIDS, compartment_counts_schema

        pp2_inputs = self._pp2_proc.input_protein_schema()
        all_substrate_wids = sorted(
            set(self._pp1_proc.substrate_wids)
            | set(self._pp2_proc.substrate_wids)
            | set(self._pm_proc.substrate_wids)
            | set(self._pf_proc.substrate_wids)
            | set(self._pt_proc.request_wids)
        )
        return {
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in all_substrate_wids
            },
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in sorted(
                        set(self._pp1_proc.protein_enzyme_wids)
                        | set(self._pp2_proc.enzyme_wids)
                        | set(self._pm_proc.monomer_enzyme_wids)
                        | set(self._pf_proc.protein_enzyme_wids)
                        | set(self._pt_proc.protein_count_wids)
                    )
                    if wid not in MIGRATED_WIDS
                },
                "compartment_counts": {
                    **pp2_inputs["compartment_counts"],
                    "nascent": compartment_counts_schema(MIGRATED_WIDS)["nascent"],
                    "processed_ii": compartment_counts_schema(MIGRATED_WIDS)["processed_ii"],
                    "folded": compartment_counts_schema(MIGRATED_WIDS)["folded"],
                },
                "enzyme_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._pp1_proc.protein_enzyme_wids
                },
                # Design D4: the PT-specific `location` declaration (the
                # Stage-1 leak frozen-manifest C3 checks for) is deleted
                # outright -- `protein.location` has no Karr analogue and no
                # process declares it anywhere after Stage 2. `unprocessed_counts`
                # is pp1/pp2's own nascent-queue surface and is filtered by
                # `MIGRATED_WIDS` to match their own `ports_schema()` exactly
                # (every translocatable WID is migrated, so its nascent pool
                # lives at the compartment authority, not this legacy branch).
                "unprocessed_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in sorted(
                        set(self._pp1_proc.unprocessed_monomer_wids)
                        | set(self._pp2_proc.unprocessed_monomer_wids)
                    )
                    if wid not in MIGRATED_WIDS
                },
                # Design D1/C6: filtered the same way, even though this
                # class's manifest entry is only checked on
                # `unprocessed_counts`/`location` -- C6 walks the REALIZED
                # store after a 100-tick chassis run, and an unfiltered
                # schema declaration here would resurrect a migrated WID's
                # leaf via mere default-value presence, independent of
                # whether this Step's `next_update` ever writes a nonzero
                # delta to it.
                "processed_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._pp2_proc.processed_monomer_wids
                    if wid not in MIGRATED_WIDS
                },
                "unfolded_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._pf_proc.unfolded_monomer_wids
                    if wid not in MIGRATED_WIDS
                },
                "unmodified_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._pm_proc.unmodified_monomer_wids
                    if wid not in MIGRATED_WIDS
                },
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in sorted(
                        set(self._pm_proc.complex_enzyme_wids)
                        | set(self._pp1_proc.complex_enzyme_wids)
                        | set(self._pf_proc.complex_enzyme_wids)
                    )
                },
            },
            "unfoldedComplexs": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._pf_proc.unfolded_complex_wids
            },
            "pp1_protein_enzyme_counts": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._pp1_proc.protein_enzyme_wids
            },
            "requests": {
                self._pp1_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._pp1_proc.substrate_wids
                },
                self._pp2_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._pp2_proc.substrate_wids
                },
                self._pm_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._pm_proc.substrate_wids
                },
                self._pf_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._pf_proc.substrate_wids
                },
                self._pt_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._pt_proc.request_wids
                },
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        pp1_inputs = dict(states)
        if "pp1_protein_enzyme_counts" in states:
            pp1_inputs["protein_enzyme_counts"] = states["pp1_protein_enzyme_counts"]
        pp1_req = self._pp1_proc.calculate_request(pp1_inputs)

        pp2_req = self._pp2_proc.calculate_request(states)

        pm_req = self._pm_proc.calculate_request(states)

        pf_req = self._pf_proc.calculate_request(states)

        # Design D4: this calculator's PT contribution is deleted outright
        # (not merely zeroed) -- `RequestCalculatorPTransloc` is the sole
        # writer of `requests[self._pt_proc.name]`; it reads only the
        # compartment authority and enzyme pools, never this class's legacy
        # `counts`/`location` reads (both gone). Leaving a second,
        # now-reading-nothing writer here would be exactly the dual-writer
        # shape this design bans, even though its value happened to be
        # overwritten by the later-running PTransloc calculator today.
        return {
            "requests": {
                self._pp1_proc.name: pp1_req,
                self._pp2_proc.name: pp2_req,
                self._pm_proc.name: pm_req,
                self._pf_proc.name: pf_req,
            }
        }


class RequestCalculatorTranscription(_SafeDtMixin, Step):
    """Compute allocator requests for mechanism-driven transcription."""

    name = "request_calculator_transcription"
    defaults: dict[str, Any] = {"transcription_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        tx_proc = self.parameters.get("transcription_proc")
        if tx_proc is None:
            raise ValueError("RequestCalculatorTranscription requires parameter: transcription_proc")
        self._tx_proc = tx_proc
        self._proc = tx_proc
        self._request_wids = list(self._tx_proc.allocation_substrate_wids)

    def ports_schema(self) -> dict[str, Any]:
        return {
            "complex": {
                "counts": {
                    "RNA_POLYMERASE": {
                        "_default": float(self._tx_proc._fallback_n_active_rnap),
                        "_updater": "accumulate",
                        "_emit": False,
                    }
                }
            },
            "requests": {
                self._tx_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._request_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        if not (
            bool(self._tx_proc.parameters.get("write_substrate_deltas", True))
            and bool(self._tx_proc.parameters.get("use_allocator_budget", False))
        ):
            return {"requests": {self._tx_proc.name: {wid: 0.0 for wid in self._request_wids}}}

        n_active = float(
            states.get("complex", {})
            .get("counts", {})
            .get("RNA_POLYMERASE", self._tx_proc._fallback_n_active_rnap)
        )
        n_active = max(0.0, n_active)
        dt = self._safe_dt(timestep)
        raw_requests = self._tx_proc.calc_resource_requirements(n_active, dt_s=dt)
        requests = {wid: max(0.0, float(raw_requests.get(wid, 0.0))) for wid in self._request_wids}
        return {"requests": {self._tx_proc.name: requests}}


class RequestCalculatorTranslation(_SafeDtMixin, Step):
    """Compute allocator requests for Translation per ``Translation.m:570-596``."""

    name = "request_calculator_translation"
    defaults: dict[str, Any] = {"translation_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        tl_proc = self.parameters.get("translation_proc")
        if tl_proc is None:
            raise ValueError("RequestCalculatorTranslation requires parameter: translation_proc")
        self._tl_proc = tl_proc
        self._proc = tl_proc
        self._request_wids = list(self._tl_proc.allocation_substrate_wids)

    def ports_schema(self) -> dict[str, Any]:
        if3_wid = self._tl_proc.enzyme_wids[self._tl_proc._fx.enzyme_idx_if3]
        rib_count_wids = (
            self._tl_proc.enzyme_wids[self._tl_proc._fx.enzyme_idx_30s],
            self._tl_proc.enzyme_wids[self._tl_proc._fx.enzyme_idx_30s_if3],
            self._tl_proc.enzyme_wids[self._tl_proc._fx.enzyme_idx_50s],
            self._tl_proc.enzyme_wids[self._tl_proc._fx.enzyme_idx_70s],
        )
        r70_wid = self._tl_proc.enzyme_wids[self._tl_proc._fx.enzyme_idx_70s]
        return {
            "protein": {
                "counts": {
                    if3_wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False},
                }
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in rib_count_wids
                },
                "bound_counts": {
                    r70_wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False},
                },
            },
            "rna": {
                "aminoacylated_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._tl_proc.trna_and_tmrna_wids
                }
            },
            "requests": {
                self._tl_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._request_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        if not (
            bool(self._tl_proc.parameters.get("write_substrate_deltas", True))
            and bool(self._tl_proc.parameters.get("use_allocator_budget", False))
        ):
            return {"requests": {self._tl_proc.name: {wid: 0.0 for wid in self._request_wids}}}

        raw_req = self._tl_proc.calculate_request(states, timestep=self._safe_dt(timestep))
        requests = {wid: max(0.0, float(raw_req.get(wid, 0.0))) for wid in self._request_wids}
        return {"requests": {self._tl_proc.name: requests}}


class RequestCalculatorPTransloc(_SafeDtMixin, Step):
    """Compute allocator requests for protein translocation substrate demand.

    Literal transcription of `ProteinTranslocation.m:284-301`
    `calcResourceRequirements_Current` (design D4): `translocases` and `SRPs`
    are enzyme-capacity caps (complex/protein counts x rate x dt, in amino
    acids -- no division by `aaTranslocatedPerATP`); `ATP`/`GTP` are each
    capped by the corresponding capacity against the sum of pending
    `processed_i["c"]` copies' exact cost. No substrate-pool read anywhere
    in this class -- the pool-floor deviation (PT-S4-03) is deleted, not
    guarded.
    """

    name = "request_calculator_protein_translocation"
    defaults: dict[str, Any] = {"protein_translocation_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_protein_translocation import (
            KarrProteinTranslocationProcess,
        )

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"protein_translocation_proc": KarrProteinTranslocationProcess},
        )
        pt_proc = self.parameters["protein_translocation_proc"]
        self._pt_proc = pt_proc
        self._proc = pt_proc
        self._request_wids = list(self._pt_proc.allocation_substrate_wids)
        self._atp_wid = str(self._pt_proc.atp_wid)
        self._gtp_wid = str(self._pt_proc.gtp_wid)
        self._h2o_wid = str(self._pt_proc.h2o_wid)
        self._complex_enzyme_wid_set = set(self._pt_proc.complex_enzyme_wids)

    def ports_schema(self) -> dict[str, Any]:
        from opencell.vivarium.protein_state import MIGRATED_WIDS, compartment_counts_schema

        processed_i_schema = compartment_counts_schema(MIGRATED_WIDS)["processed_i"]
        return {
            # Design D4: declared for topology-wiring compatibility only
            # (C12's own minimal composite wires it); `next_update` never
            # reads from this port -- the pool-floor read path is deleted,
            # not merely unused.
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._request_wids
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._pt_proc.complex_count_wids
                }
            },
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in sorted(set(self._pt_proc.protein_count_wids))
                },
                "compartment_counts": {
                    "processed_i": {
                        wid: processed_i_schema[wid]
                        for wid in self._pt_proc.translocatable_wids_in_fixture_order
                    }
                },
            },
            "requests": {
                self._pt_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._request_wids
                }
            },
        }

    def _enzyme_count(self, states: dict[str, Any], wid: str) -> float:
        if wid in self._complex_enzyme_wid_set:
            complex_counts_state = states.get("complex", {}).get("counts", {})
            return max(0.0, float(complex_counts_state.get(wid, 0.0)))
        protein_counts_state = states.get("protein", {}).get("counts", {})
        return max(0.0, float(protein_counts_state.get(wid, 0.0)))

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        dt = self._safe_dt(timestep)
        processed_i_state = (
            states.get("protein", {}).get("compartment_counts", {}).get("processed_i", {})
        )
        requests = {wid: 0.0 for wid in self._request_wids}

        atpase = self._enzyme_count(states, self._pt_proc.translocase_atpase_wid)
        pore = self._enzyme_count(states, self._pt_proc.translocase_pore_wid)
        srp = self._enzyme_count(states, self._pt_proc.srp_wid)
        receptor = self._enzyme_count(states, self._pt_proc.srp_receptor_wid)

        # `:284-285` -- translocases in amino acids (NOT divided by
        # `aaTranslocatedPerATP`, unlike `evolveState`'s per-copy cost).
        translocases = math.ceil(
            min(atpase, pore) * self._pt_proc.translocase_specific_rate * dt
        )
        # `:286` -- SRPs in monomers.
        srps = math.ceil(min(srp, receptor) * dt)

        atp_need = 0.0
        srp_pending = 0.0
        for wid in self._pt_proc.translocatable_wids_in_fixture_order:
            pending = max(0.0, float(processed_i_state.get(wid, {}).get("c", 0.0)))
            if pending <= 0.0:
                continue
            atp_need += pending * float(self._pt_proc.atp_cost_by_wid[wid])
            if self._pt_proc.pathway_by_wid.get(wid) == "srp":
                srp_pending += pending

        # `:287` -- ATP capped by translocase capacity against pending-copy cost.
        atp_request = min(float(translocases), atp_need)
        # `:288` -- GTP capped by SRP capacity against pending SRP-pathway copies.
        gtp_request = float(self._pt_proc.srp_gtp_cost_per_monomer) * min(
            float(srps), srp_pending
        )
        # `:289` -- water identity.
        h2o_request = atp_request + gtp_request

        requests[self._atp_wid] = atp_request
        requests[self._gtp_wid] = gtp_request
        requests[self._h2o_wid] = h2o_request
        return {"requests": {self._pt_proc.name: requests}}


class RequestCalculatorMetabolism(Step):
    """Emit allocator requests from Karr's ``Metabolism.calcResourceRequirements_Current``
    (``Metabolism.m:1188-1196`` + ``Simulation/evolveState.m:35``).
    """

    name = "request_calculator_metabolism"
    defaults: dict[str, Any] = {
        "metabolism_proc": None,
        "parameters_fixture_path": None,
        "metabolism_fixture_path": None,
        "include_growth_coupled_gam": True,
        "cell_dry_mass_g": None,
        "growth_rate_per_s": None,
        "karr_parity_mode": True,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        m1_proc = self.parameters.get("metabolism_proc")
        if m1_proc is None:
            raise ValueError("RequestCalculatorMetabolism requires parameter: metabolism_proc")
        self._m1_proc = m1_proc
        self.karr_parity_mode = bool(self.parameters.get("karr_parity_mode", True))
        self._request_wids = list(self._m1_proc.allocation_substrate_wids)
        self._atp_wid = "ATP" if "ATP" in self._request_wids else None

        params_path = (
            Path(self.parameters["parameters_fixture_path"])
            if self.parameters.get("parameters_fixture_path") is not None
            else self._default_parameters_fixture_path()
        )
        metab_path = (
            Path(self.parameters["metabolism_fixture_path"])
            if self.parameters.get("metabolism_fixture_path") is not None
            else self._default_metabolism_fixture_path()
        )
        req_fixture = getattr(self._m1_proc, "_karr_requirements_fixture", None)
        if req_fixture is None or self.parameters.get("parameters_fixture_path") is not None:
            from opencell.m1.karr_metabolism_writeback import KarrMetabolismRequirementsFixture

            req_fixture = KarrMetabolismRequirementsFixture.from_files(metab_path, params_path)
        self._req_fixture = req_fixture
        self._sub_id_to_idx: dict[str, int] = {
            wid: i for i, wid in enumerate(self._req_fixture.sub_wids)
        }
        self._external_wids: tuple[str, ...] = tuple(self._req_fixture.external_wids)

        params_doc = self._load_parameters_fixture_doc(params_path)
        metabolism_params = params_doc.get("processes", {}).get("Metabolism", {})
        self._ngam_mmol_per_gdw_h = float(
            metabolism_params.get("nonGrowthAssociatedMaintenance", 0.0)
        )
        self._gam_mmol_per_mmol_biomass = float(
            metabolism_params.get("growthAssociatedMaintenance", 0.0)
        )
        self._include_growth_coupled_gam = bool(self.parameters.get("include_growth_coupled_gam", True))
        self._cell_dry_mass_g = self._resolve_cell_dry_mass_g(params_doc)
        self._growth_rate_per_s = self._resolve_growth_rate_per_s(params_doc)
        self._tick_s_default = max(
            0.0,
            float(getattr(self._m1_proc, "parameters", {}).get("time_step", 0.0)),
        )

    def ports_schema(self) -> dict[str, Any]:
        req_schema = {
            wid: {"_default": 0.0, "_updater": "set", "_emit": False}
            for wid in self._request_wids
        }
        for wid in self._external_wids:
            req_schema[f"{wid}[e]"] = {"_default": 0.0, "_updater": "set", "_emit": False}
        return {
            "metabolic_reaction": "**",
            "phenotype_observables": "**",
            "requests": {
                self._m1_proc.name: req_schema,
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        from opencell.m1.karr_metabolism_writeback import CYTOSOL, EXTRACELLULAR

        if not self._request_wids and not self._external_wids:
            return {"requests": {}}
        if not bool(self._m1_proc.use_allocator_budget):
            zeros = {wid: 0.0 for wid in self._request_wids}
            for wid in self._external_wids:
                zeros[f"{wid}[e]"] = 0.0
            return {"requests": {self._m1_proc.name: zeros}}

        dt = max(0.0, float(timestep))
        if dt <= 0.0:
            dt = self._tick_s_default
        if dt <= 0.0:
            dt = float(self._req_fixture.step_size_sec)

        live_dry_mass_g = self._cell_dry_mass_g
        obs = states.get("phenotype_observables") if isinstance(states, dict) else None
        if isinstance(obs, dict):
            raw_mass = obs.get("cell_dry_mass_g")
            if raw_mass is not None:
                mass_f = float(raw_mass)
                if np.isfinite(mass_f) and mass_f > 0.0:
                    live_dry_mass_g = mass_f

        live_growth_per_s = self._growth_rate_per_s
        met_rxn = states.get("metabolic_reaction") if isinstance(states, dict) else None
        if isinstance(met_rxn, dict):
            raw_growth = met_rxn.get("growth_per_s")
            if raw_growth is not None:
                growth_f = float(raw_growth)
                if np.isfinite(growth_f) and growth_f >= 0.0:
                    live_growth_per_s = growth_f

        req_585x3 = self._req_fixture.calc_resource_requirements_585x3(
            cell_dry_mass_g=live_dry_mass_g,
            growth_per_s=live_growth_per_s,
            step_size_sec=dt,
        )

        requests: dict[str, float] = {}
        for wid in self._request_wids:
            idx = self._sub_id_to_idx.get(wid)
            requests[wid] = float(req_585x3[idx, CYTOSOL]) if idx is not None else 0.0
        for wid in self._external_wids:
            idx = self._sub_id_to_idx[wid]
            requests[f"{wid}[e]"] = float(req_585x3[idx, EXTRACELLULAR])

        if self._atp_wid is not None and not self.karr_parity_mode:
            requests[self._atp_wid] = max(
                requests[self._atp_wid],
                self._atp_floor_request_for_tick(dt),
            )
        return {"requests": {self._m1_proc.name: requests}}

    @staticmethod
    def _default_parameters_fixture_path() -> Path:
        return Path(__file__).resolve().parents[2] / "data" / "karr_fixtures" / "parameters.json"

    @staticmethod
    def _default_metabolism_fixture_path() -> Path:
        return (
            Path(__file__).resolve().parents[2]
            / "data"
            / "karr_fixtures"
            / "per_process"
            / "Metabolism_flat.mat"
        )

    @classmethod
    def _load_parameters_fixture_doc(cls, fixture_path: str | Path | None) -> dict[str, Any]:
        path = Path(fixture_path) if fixture_path is not None else cls._default_parameters_fixture_path()
        payload = json.loads(path.read_text())
        if not isinstance(payload, dict):
            raise ValueError(f"Invalid parameters fixture payload at {path}")
        return payload

    def _resolve_cell_dry_mass_g(self, params_doc: dict[str, Any]) -> float:
        explicit = self.parameters.get("cell_dry_mass_g")
        if explicit is not None:
            return max(0.0, float(explicit))

        model = getattr(self._m1_proc, "model", None)
        if model is not None:
            stored_runtime = getattr(model, "stored_runtime", {})
            if isinstance(stored_runtime, dict):
                for key in ("cell_dry_total_mass_g", "cell_initial_dry_weight_g"):
                    if key in stored_runtime:
                        return max(0.0, float(stored_runtime[key]))

        mass_state = params_doc.get("states", {}).get("Mass", {})
        return max(0.0, float(mass_state.get("cellInitialDryWeight", 0.0)))

    def _resolve_growth_rate_per_s(self, params_doc: dict[str, Any]) -> float:
        explicit = self.parameters.get("growth_rate_per_s")
        if explicit is not None:
            return max(0.0, float(explicit))

        model = getattr(self._m1_proc, "model", None)
        if model is not None:
            stored_runtime = getattr(model, "stored_runtime", {})
            if isinstance(stored_runtime, dict):
                for key in ("meanInitialGrowthRate_per_s", "growth0_per_s", "growth_per_s"):
                    if key in stored_runtime:
                        return max(0.0, float(stored_runtime[key]))

        met_state = params_doc.get("states", {}).get("MetabolicReaction", {})
        return max(0.0, float(met_state.get("meanInitialGrowthRate", 0.0)))

    def _atp_floor_request_for_tick(self, timestep: float) -> float:
        tick = max(0.0, float(timestep))
        if tick <= 0.0:
            tick = self._tick_s_default
        ngam_mmol = (
            self._ngam_mmol_per_gdw_h
            * self._cell_dry_mass_g
            * tick
            / float(SECONDS_PER_HOUR)
        )
        gam_mmol = 0.0
        if self._include_growth_coupled_gam:
            gam_mmol = (
                self._gam_mmol_per_mmol_biomass
                * self._growth_rate_per_s
                * self._cell_dry_mass_g
                * tick
            )
        total_mmol = max(0.0, ngam_mmol + gam_mmol)
        return total_mmol * 1e-3 * float(AVOGADRO)


class RequestCalculatorRepInit(Step):
    """Compute ReplicationInitiation ATP/H2O requests via exact MATLAB formula."""

    name = "request_calculator_rep_init"
    defaults: dict[str, Any] = {"rep_init_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_replication_initiation import (
            KarrReplicationInitiationProcess,
        )

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"rep_init_proc": KarrReplicationInitiationProcess},
        )
        self._rep_init_proc = self.parameters["rep_init_proc"]

    def ports_schema(self) -> dict[str, Any]:
        return self._rep_init_proc.request_ports_schema()

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        return {
            "requests": {
                self._rep_init_proc.name: self._rep_init_proc.calculate_request(states)
            }
        }


class RequestCalculatorDNADamage(Step):
    """Compute pre-allocation DNADamage substrate requests via Karr's
    ``calcResourceRequirements_Current`` before ``KarrAllocationStep`` runs.

    Primary source: ``@Simulation/evolveState.m:28-38, 63-70`` and
    ``DNADamage.m:469-488``.
    """

    name = "request_calculator_dna_damage"
    defaults: dict[str, Any] = {"dna_damage_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_dna_damage import KarrDNADamageProcess

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"dna_damage_proc": KarrDNADamageProcess},
        )
        self._dna_damage_proc = self.parameters["dna_damage_proc"]

    def ports_schema(self) -> dict[str, Any]:
        from opencell.state.chromosome_store import sparse_triplet_schema
        from opencell.vivarium.karr_dna_damage import _SPARSE_DAMAGE_FIELDS

        shape = self._dna_damage_proc.chromosome_shape
        chromosome_schema = {
            field: sparse_triplet_schema(shape, emit=True)
            for field in _SPARSE_DAMAGE_FIELDS
        }
        chromosome_schema["polymerizedRegions"] = sparse_triplet_schema(shape, emit=False)
        return {
            "chromosome": chromosome_schema,
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._dna_damage_proc.substrate_wids
            },
            "requests": {
                self._dna_damage_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._dna_damage_proc.allocation_substrate_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        requirements = self._dna_damage_proc.calcResourceRequirements_Current(states)
        return {
            "requests": {
                self._dna_damage_proc.name: {
                    self._dna_damage_proc.substrate_wids[idx]: float(requirements[idx])
                    for idx in self._dna_damage_proc._allocation_substrate_indices
                    if 0 <= int(idx) < len(self._dna_damage_proc.substrate_wids)
                    and int(idx) < requirements.size
                }
            }
        }


class RequestCalculatorDNARepair(_SafeDtMixin, Step):
    """Compute allocator requests for DNARepair via MATLAB calcResourceRequirements_Current."""

    name = "request_calculator_dna_repair"
    defaults: dict[str, Any] = {"dna_repair_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_dna_repair import KarrDNARepairProcess

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"dna_repair_proc": KarrDNARepairProcess},
        )
        self._dna_repair_proc = self.parameters["dna_repair_proc"]
        self._proc = self._dna_repair_proc
        self._request_wids = list(self._dna_repair_proc.tracked_substrates)

    def ports_schema(self) -> dict[str, Any]:
        chrom_schema = self._dna_repair_proc.ports_schema()["chromosome"]
        return {
            "chromosome": {
                field: chrom_schema[field]
                for field in (
                    "polymerizedRegions",
                    "damagedBases",
                    "strandBreaks",
                    "gapSites",
                    "abasicSites",
                    "damagedSugarPhosphates",
                    "intrastrandCrossLinks",
                    "hollidayJunctions",
                )
            },
            "monomer_enzymes": {
                wid: {
                    "_default": self._dna_repair_proc.enzyme_defaults.get(wid, 0.0),
                    "_updater": "accumulate",
                    "_emit": False,
                }
                for wid in self._dna_repair_proc.protein_enzyme_wids
            },
            "complex_enzymes": {
                wid: {
                    "_default": self._dna_repair_proc.enzyme_defaults.get(wid, 0.0),
                    "_updater": "accumulate",
                    "_emit": False,
                }
                for wid in self._dna_repair_proc.complex_enzyme_wids
            },
            "requests": {
                self._dna_repair_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._request_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        dt = self._safe_dt(timestep)
        req = self._dna_repair_proc.calc_resource_requirements_current(states, dt=dt)
        return {"requests": {self._dna_repair_proc.name: req}}


class RequestCalculatorFtsZ(Step):
    """Compute FtsZPolymerization current-state GTP requirement before allocation.

    Literal port of Karr `FtsZPolymerization.calcResourceRequirements_Current`
    (`FtsZPolymerization.m:189-193`): requests `FtsZ + FtsZ_GDP` from current
    canonical `protein.counts` + `complex.counts` without peeking at next counts.
    """

    name = "request_calculator_ftsz"
    defaults: dict[str, Any] = {"ftsz_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_ftsz_polymerization import (
            KarrFtsZPolymerizationProcess,
        )

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"ftsz_proc": KarrFtsZPolymerizationProcess},
        )
        self._ftsz_proc = self.parameters["ftsz_proc"]

    def ports_schema(self) -> dict[str, Any]:
        return {
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._ftsz_proc.monomer_enzyme_wids
                }
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._ftsz_proc.complex_enzyme_wids
                }
            },
            "requests": {
                self._ftsz_proc.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self._ftsz_proc.substrate_wids
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        return {"requests": {self._ftsz_proc.name: self._ftsz_proc.calculate_request(states)}}


class RequestCalculatorCytokinesis(Step):
    """Compute per-tick H2O allocation request for Karr Cytokinesis.

    Delegates directly to ``KarrCytokinesisProcess.calculate_request``
    (exact transcription of ``Cytokinesis.m:166-170``).
    """

    name = "request_calculator_cytokinesis"
    defaults: dict[str, Any] = {"cytokinesis_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_cytokinesis import KarrCytokinesisProcess

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"cytokinesis_proc": KarrCytokinesisProcess},
        )
        self._cytokinesis_proc = self.parameters["cytokinesis_proc"]

    def ports_schema(self) -> dict[str, Any]:
        return {
            "ftsZRing": {
                "numFtsZSubunitsPerFilament": {
                    "_default": self._cytokinesis_proc.num_ftsz_subunits_per_filament,
                    "_updater": "set",
                    "_emit": False,
                },
            },
            "enzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._cytokinesis_proc.fixture_enzyme_wids
            },
            "requests": {
                self._cytokinesis_proc.name: {
                    self._cytokinesis_proc.water_wid: {
                        "_default": 0.0,
                        "_updater": "set",
                        "_emit": False,
                    }
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        return {
            "requests": {
                self._cytokinesis_proc.name: self._cytokinesis_proc.calculate_request(states)
            }
        }


class RequestCalculatorDNASupercoiling(Step):
    """Compute pre-allocation DNASupercoiling ATP/H2O requests via exact MATLAB
    ``calcResourceRequirements_Current`` (``DNASupercoiling.m:333-352``).
    """

    name = "request_calculator_dna_supercoiling"
    defaults: dict[str, Any] = {"dna_supercoiling_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_dna_supercoiling import KarrDNASupercoilingProcess

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"dna_supercoiling_proc": KarrDNASupercoilingProcess},
        )
        self._dna_supercoiling_proc = self.parameters["dna_supercoiling_proc"]

    def ports_schema(self) -> dict[str, Any]:
        chrom_schema = self._dna_supercoiling_proc.ports_schema()["chromosome"]
        return {
            "chromosome": {
                field: chrom_schema[field]
                for field in (
                    "polymerizedRegions",
                    "linkingNumbers",
                    "supercoil_density",
                )
            },
            "monomer_enzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._dna_supercoiling_proc.protein_enzyme_wids
            },
            "complex_enzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._dna_supercoiling_proc.complex_enzyme_wids
            },
            "boundEnzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self._dna_supercoiling_proc.enzyme_wids
            },
            "requests": {
                self._dna_supercoiling_proc.name: {
                    self._dna_supercoiling_proc.atp_wid: {
                        "_default": 0.0,
                        "_updater": "set",
                        "_emit": False,
                    },
                    self._dna_supercoiling_proc.h2o_wid: {
                        "_default": 0.0,
                        "_updater": "set",
                        "_emit": False,
                    },
                }
            },
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        req = self._dna_supercoiling_proc.calc_resource_requirements_current(states)
        return {"requests": {self._dna_supercoiling_proc.name: req}}


class RequestCalculatorRNADecay(Step):
    """Compute pre-allocation RNADecay H2O request via exact MATLAB formula.

    Delegates directly to `RnaDecayLightProcess.calculate_request`
    (`RNADecay.m:282-294`, deterministic and independent of Vivarium's
    `timestep=0.0` Step invocation).
    """

    name = "request_calculator_rna_decay"
    defaults: dict[str, Any] = {"rna_decay_proc": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        from opencell.vivarium.karr_rna_decay import RnaDecayLightProcess

        _require_process_dependencies(
            type(self).__name__,
            self.parameters,
            {"rna_decay_proc": RnaDecayLightProcess},
        )
        self._rna_decay_proc = self.parameters["rna_decay_proc"]

    def ports_schema(self) -> dict[str, Any]:
        return self._rna_decay_proc.request_ports_schema()

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        return {
            "requests": {
                self._rna_decay_proc.name: self._rna_decay_proc.calculate_request(states)
            }
        }


__all__ = [
    "RequestCalculatorCytokinesis",
    "RequestCalculatorD2",
    "RequestCalculatorDNADamage",
    "RequestCalculatorDNARepair",
    "RequestCalculatorDNASupercoiling",
    "RequestCalculatorFtsZ",
    "RequestCalculatorPD",
    "RequestCalculatorRibAsm",
    "RequestCalculatorRNADecay",
    "RequestCalculatorTRNA",
    "RequestCalculatorRNAPathway",
    "RequestCalculatorProteinPathway",
    "RequestCalculatorTranscription",
    "RequestCalculatorTranslation",
    "RequestCalculatorPTransloc",
    "RequestCalculatorMetabolism",
    "RequestCalculatorRepInit",
]
