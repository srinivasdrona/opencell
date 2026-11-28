"""Vivarium Step implementing Karr's proportional fair-share allocation."""

from __future__ import annotations

from typing import Any

import numpy as np
from vivarium.core.process import Step

from opencell.m1 import karr_metabolism as km
from opencell.vivarium.protein_state import COMPARTMENTS as KB_COMPARTMENTS

# Runtime correctness guards (CovertLab pattern; see
# CovertLab/WholeCellEcoliRelease/wholecell/states/bulk_molecules.py).
# Set to False ONLY for performance benchmarking; default-on in all
# normal sim runs so allocation bugs surface at the first offending tick.
ASSERT_POSITIVE_COUNTS = True

# Back-compat aliases observed in composition/allocator audits.
KEY_ALIASES: dict[str, str] = {
    "d2_real": "karr_macromolecular_complexation",
    "protein_decay_light": "karr_protein_decay_light",
}


class NegativeCountsError(RuntimeError):
    """Raised when the allocator detects a negative molecule count in
    requests, allocations, or the post-allocation unallocated pool.

    The exception message names the offending molecule index (or name,
    if available), the responsible process (if identifiable at the
    checkpoint), and which checkpoint fired (request / allocation /
    unallocated)."""


def _format_matrix_offenders(
    counts: np.ndarray,
    process_names: list[str],
    molecule_names: list[str],
) -> str:
    offender_indices = np.argwhere(counts < 0)
    offender_strings: list[str] = []
    for proc_idx, mol_idx in offender_indices[:5]:
        proc_name = process_names[int(proc_idx)]
        molecule_name = molecule_names[int(mol_idx)]
        value = float(counts[int(proc_idx), int(mol_idx)])
        offender_strings.append(f"{proc_name}/{molecule_name}={value:g}")
    if len(offender_indices) > 5:
        offender_strings.append(f"... (+{len(offender_indices) - 5} more)")
    return ", ".join(offender_strings)


def _format_unallocated_offenders(counts: np.ndarray, molecule_names: list[str]) -> str:
    offender_indices = np.where(counts < 0)[0]
    offender_strings: list[str] = []
    for mol_idx in offender_indices[:5]:
        molecule_name = molecule_names[int(mol_idx)]
        value = float(counts[int(mol_idx)])
        offender_strings.append(f"process=<aggregate>/{molecule_name}={value:g}")
    if len(offender_indices) > 5:
        offender_strings.append(f"... (+{len(offender_indices) - 5} more)")
    return ", ".join(offender_strings)


def _default_substrate_wids() -> list[str]:
    """Return Karr's full substrate WID universe (585 IDs in M1 fixtures)."""
    model = km.load_default()
    return [str(wid) for wid in model.raw["ids"]["substrate_wcm_585"]]


def _default_consumer_processes() -> list[tuple[str, list[str]]]:
    """Default consumers expected for A3.3 allocation integration."""
    return [
        ("karr_macromolecular_complexation", ["ATP", "GTP", "H2O"]),
        ("karr_protein_decay_light", ["ATP", "H2O", "AMP", "H", "PAP", "PPI"]),
        ("karr_rna_decay", ["H2O"]),
    ]


_L3_REQUIRED_VECTOR_MEMBERS: dict[str, tuple[str, ...]] = {
    # Track-A A4 / allocator_audit L3:
    # - DNASupercoiling must request/allocate ATP+H2O
    # - ProteinTranslocation must carry full ATP/GTP hydrolysis vector
    #   (ATP/GTP/ADP/GDP/Pi/H2O/H) in allocator request+allocation schemas.
    "karr_dna_supercoiling": ("ATP", "H2O"),
    "karr_protein_translocation": ("ATP", "GTP", "ADP", "GDP", "PI", "H2O", "H"),
}


def _dedupe_preserve_order(items: list[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        key = str(item)
        if key in seen:
            continue
        seen.add(key)
        out.append(key)
    return out


def _normalize_consumer_process_vectors(
    consumer_processes: list[tuple[str, list[str]]],
) -> list[tuple[str, list[str]]]:
    normalized: list[tuple[str, list[str]]] = []
    for proc_name_raw, raw_wids in consumer_processes:
        proc_name = str(proc_name_raw)
        wids = _dedupe_preserve_order([str(wid) for wid in raw_wids])
        required = _L3_REQUIRED_VECTOR_MEMBERS.get(proc_name, ())
        # Vector-completeness hardening (A4): only augments consumers already
        # present in this step; no process enrollment is performed here.
        for wid in required:
            if wid not in wids:
                wids.append(wid)
        normalized.append((proc_name, wids))
    return normalized


def _canonical_process_key(process_key: str) -> str:
    key = str(process_key)
    return KEY_ALIASES.get(key, key)


def _normalize_consumer_processes(
    consumers: list[tuple[str, list[str]]],
) -> list[tuple[str, list[str]]]:
    merged: dict[str, list[str]] = {}
    for proc_name, wids in consumers:
        canonical_name = _canonical_process_key(str(proc_name))
        canonical_wids = merged.setdefault(canonical_name, [])
        seen = set(canonical_wids)
        for wid in wids:
            wid_str = str(wid)
            if wid_str in seen:
                continue
            canonical_wids.append(wid_str)
            seen.add(wid_str)
    return list(merged.items())


def _normalize_requests(requests: dict[str, Any]) -> dict[str, dict[str, float]]:
    normalized: dict[str, dict[str, float]] = {}
    for proc_name, reqs_by_wid in requests.items():
        canonical_name = _canonical_process_key(str(proc_name))
        canonical_reqs = normalized.setdefault(canonical_name, {})
        if not isinstance(reqs_by_wid, dict):
            continue
        for wid, raw_value in reqs_by_wid.items():
            wid_str = str(wid)
            canonical_reqs[wid_str] = canonical_reqs.get(wid_str, 0.0) + float(raw_value)
    return normalized


class KarrAllocationStep(Step):
    """Allocate shared substrates by Karr's per-WID proportional fair share."""

    name = "karr_allocation_step"
    defaults: dict[str, Any] = {
        "consumer_processes": _default_consumer_processes(),
        "substrate_wids": _default_substrate_wids(),
        "compartmented_consumer_wids": {},
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        configured = list(self.parameters["consumer_processes"])
        self.parameters["consumer_processes"] = _normalize_consumer_process_vectors(configured)
        raw_comp = self.parameters.get("compartmented_consumer_wids") or {}
        self._compartmented_consumer_wids: dict[str, dict[str, tuple[str, ...]]] = {
            _canonical_process_key(str(proc_name)): {
                str(comp): tuple(str(w) for w in wids)
                for comp, wids in comp_map.items()
            }
            for proc_name, comp_map in raw_comp.items()
            if isinstance(comp_map, dict)
        }

    def ports_schema(self) -> dict[str, Any]:
        consumers = _normalize_consumer_processes(
            [
                (str(proc_name), [str(wid) for wid in wids])
                for proc_name, wids in self.parameters["consumer_processes"]
            ]
        )
        substrate_wids = self.parameters["substrate_wids"]
        req_schema: dict[str, dict[str, Any]] = {}
        alloc_schema: dict[str, dict[str, Any]] = {}
        for proc_name, wids in consumers:
            proc_req = {
                wid: {"_updater": "set", "_default": 0.0, "_emit": False}
                for wid in wids
            }
            proc_alloc = {
                wid: {"_updater": "set", "_default": 0.0, "_emit": False}
                for wid in wids
            }
            for comp, comp_wids in self._compartmented_consumer_wids.get(proc_name, {}).items():
                if comp == "c":
                    continue
                for wid in comp_wids:
                    tagged = f"{wid}[{comp}]"
                    proc_req[tagged] = {"_updater": "set", "_default": 0.0, "_emit": False}
                    proc_alloc[tagged] = {"_updater": "set", "_default": 0.0, "_emit": False}
            req_schema[proc_name] = proc_req
            alloc_schema[proc_name] = proc_alloc

        schema: dict[str, Any] = {
            "substrates": {
                wid: {
                    "_updater": "accumulate",
                    "_default": 0.0,
                    "_emit": False,
                }
                for wid in substrate_wids
            },
            "substrate_compartment_counts": "**",
            "requests": req_schema,
            # Sole-writer exception: this step exclusively writes allocations,
            # so set-updates are safe and replace each tick's values.
            "substrates_allocated": alloc_schema,
        }
        if self._compartmented_consumer_wids:
            consumer_map = dict(consumers)
            schema["substrates_allocated_compartments"] = {
                proc_name: {
                    wid: {
                        comp: {"_updater": "set", "_default": 0.0, "_emit": False}
                        for comp in KB_COMPARTMENTS
                    }
                    for wid in sorted(
                        set(consumer_map.get(proc_name, ()))
                        | {
                            w
                            for wids_in_c in comp_map.values()
                            for w in wids_in_c
                        }
                    )
                }
                for proc_name, comp_map in self._compartmented_consumer_wids.items()
            }
        else:
            schema["substrates_allocated_compartments"] = {}
        return schema

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep

        substrates = states.get("substrates", {})
        comp_substrates = states.get("substrate_compartment_counts", {})
        requests = _normalize_requests(states.get("requests", {}))

        process_names = list(requests.keys())
        all_requested_wids: set[str] = set()
        for reqs_by_wid in requests.values():
            all_requested_wids.update(reqs_by_wid.keys())
        molecule_names = sorted(all_requested_wids)

        if not process_names or not molecule_names:
            return {"substrates_allocated": {}}

        counts_requested = np.zeros((len(process_names), len(molecule_names)), dtype=np.float64)
        for proc_idx, proc_name in enumerate(process_names):
            reqs_by_wid = requests.get(proc_name, {})
            for mol_idx, molecule_name in enumerate(molecule_names):
                counts_requested[proc_idx, mol_idx] = float(reqs_by_wid.get(molecule_name, 0.0))

        if ASSERT_POSITIVE_COUNTS and np.any(counts_requested < 0):
            offenders = _format_matrix_offenders(
                counts_requested,
                process_names,
                molecule_names,
            )
            raise NegativeCountsError(
                f"Negative count(s) in counts_requested at checkpoint=request: {offenders}"
            )

        def _available_count(mol_key: str) -> float:
            if mol_key.endswith("]") and "[" in mol_key:
                base_wid, comp_code = mol_key[:-1].rsplit("[", 1)
                if isinstance(comp_substrates, dict):
                    by_comp = comp_substrates.get(base_wid)
                    if isinstance(by_comp, dict) and comp_code in by_comp:
                        return max(0.0, float(by_comp[comp_code]))
                return 0.0
            return max(0.0, float(substrates.get(mol_key, 0.0)))

        counts_available = np.array(
            [_available_count(wid) for wid in molecule_names],
            dtype=np.float64,
        )
        counts_requested_clamped = np.maximum(counts_requested, 0.0)
        total_demand = counts_requested_clamped.sum(axis=0)
        # Karr evolveState.m:36-37 computes the proportional share UNCAPPED:
        #   allocations = fix(requirements .* (pool ./ max(1, sum(requirements,2))))
        # In oversupply (pool > total demand) each process receives its full
        # proportional share, which EXCEEDS its request; the surplus is safe
        # because every downstream consumer enforces consumption <= allocation
        # (verified across all 24 consumers in
        # docs/phase_f/A1_ALLOCATOR_UNCAP_CONSUMPTION_AUDIT.md,
        # AMOUNT=0). A prior `np.minimum(1.0, counts_scale)` cap deviated from
        # Karr by starving oversupplied processes to their raw request, producing
        # the L2.0a oversupply-cap divergence fork. The `max(1, total_demand)`
        # denominator matches Karr exactly and avoids over-allocation on the
        # fractional sub-1 total-demand edge (where the raw `pool / total_demand`
        # form would hand the entire pool to a process requesting < 1 unit).
        counts_scale = counts_available / np.maximum(1.0, total_demand)
        counts_allocated = np.floor(counts_requested_clamped * counts_scale)

        if ASSERT_POSITIVE_COUNTS and np.any(counts_allocated < 0):
            offenders = _format_matrix_offenders(
                counts_allocated,
                process_names,
                molecule_names,
            )
            raise NegativeCountsError(
                f"Negative count(s) in counts_allocated at checkpoint=allocation: {offenders}"
            )

        counts_unallocated = counts_available - counts_allocated.sum(axis=0)
        if ASSERT_POSITIVE_COUNTS and np.any(counts_unallocated < 0):
            offenders = _format_unallocated_offenders(counts_unallocated, molecule_names)
            raise NegativeCountsError(
                f"Negative count(s) in counts_unallocated at checkpoint=unallocated: {offenders}"
            )

        allocations = {
            proc_name: {
                molecule_name: float(counts_allocated[proc_idx, mol_idx])
                for mol_idx, molecule_name in enumerate(molecule_names)
            }
            for proc_idx, proc_name in enumerate(process_names)
        }
        update: dict[str, Any] = {"substrates_allocated": allocations}
        if self._compartmented_consumer_wids:
            comp_allocations: dict[str, dict[str, dict[str, float]]] = {}
            for proc_name in self._compartmented_consumer_wids:
                proc_flat = allocations.get(proc_name, {})
                by_wid: dict[str, dict[str, float]] = {}
                for mol_key, amount in proc_flat.items():
                    if mol_key.endswith("]") and "[" in mol_key:
                        base_wid, comp_code = mol_key[:-1].rsplit("[", 1)
                        if comp_code in KB_COMPARTMENTS:
                            by_wid.setdefault(
                                base_wid, dict.fromkeys(KB_COMPARTMENTS, 0.0)
                            )[comp_code] = float(amount)
                    else:
                        by_wid.setdefault(
                            mol_key, dict.fromkeys(KB_COMPARTMENTS, 0.0)
                        )["c"] = float(amount)
                comp_allocations[proc_name] = by_wid
            update["substrates_allocated_compartments"] = comp_allocations
        return update
