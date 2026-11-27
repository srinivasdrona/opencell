"""Vivarium Process port of Karr's ProteinProcessingI flow."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat
from vivarium.core.process import Process, Step

from opencell.vivarium.karr_trna_aminoacylation import _parse_wid_array, _resolve_fixture_path
from opencell.vivarium.protein_state import COMPARTMENTS, MIGRATED_WIDS, compartment_counts_schema

_DEFAULT_FIXTURE_PATH = "data/karr_fixtures/per_process/ProteinProcessingI_flat.mat"
_D2_COMPLEX_FIXTURE_PATH = "data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat"
_RIBOSOME_ASSEMBLY_FIXTURE_PATH = "data/karr_fixtures/per_process/RibosomeAssembly_flat.mat"


@lru_cache(maxsize=1)
def _canonical_complex_wids() -> frozenset[str]:
    """Load canonical complex WIDs for process-side store classification."""
    complex_wids: set[str] = set()
    for fixture_path in (_D2_COMPLEX_FIXTURE_PATH, _RIBOSOME_ASSEMBLY_FIXTURE_PATH):
        resolved = _resolve_fixture_path(fixture_path)
        mat = loadmat(str(resolved))
        fx = mat["data"]["fixture"][0, 0]
        complex_wids.update(_parse_wid_array(fx["complexWholeCellModelIDs"]))
    complex_wids.update({"RNA_POLYMERASE", "RIBOSOME_70S"})
    return frozenset(complex_wids)


class KarrProteinProcessingIProcess(Process):
    """Karr Process_ProteinProcessingI (deformylation + N-Met cleavage)."""

    name = "karr_protein_processing_i"
    defaults: dict[str, Any] = {
        "fixture_path": _DEFAULT_FIXTURE_PATH,
        "rng_seed": 0,
        "time_step": 1.0,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        self._load_fixture(self.parameters["fixture_path"])
        self._rng = np.random.default_rng(int(self.parameters["rng_seed"]))
        canonical_complex_wids = _canonical_complex_wids()
        self.complex_enzyme_wids = [
            wid for wid in self.enzyme_wids if wid in canonical_complex_wids
        ]
        self.protein_enzyme_wids = [
            wid for wid in self.enzyme_wids if wid not in canonical_complex_wids
        ]
        self._enzyme_source_by_wid = {
            wid: ("complex" if wid in canonical_complex_wids else "protein")
            for wid in self.enzyme_wids
        }

        if len(self.unprocessed_monomer_wids) != len(self.processed_monomer_wids):
            raise ValueError("unprocessed and processed monomer WID lengths must match")
        if len(self.met_cleavage_mask) != len(self.unprocessed_monomer_wids):
            raise ValueError("methionine cleavage mask must match monomer length")
        if self.enzyme_idx_deformylase >= len(self.enzyme_wids):
            raise ValueError("deformylase index out of bounds for enzyme list")
        if self.enzyme_idx_methionine_aminopeptidase >= len(self.enzyme_wids):
            raise ValueError("methionine aminopeptidase index out of bounds for enzyme list")

    def _load_fixture(self, path: str | Path) -> None:
        resolved = _resolve_fixture_path(path)
        mat = loadmat(str(resolved))
        fx = mat["data"]["fixture"][0, 0]

        self.substrate_wids = _parse_wid_array(fx["substrateWholeCellModelIDs"])
        self.enzyme_wids = _parse_wid_array(fx["enzymeWholeCellModelIDs"])
        self._fixture_enzyme_counts = np.asarray(fx["enzymes"][0, 0], dtype=np.float64).reshape(-1)
        monomer_indices = np.asarray(
            fx["enzymeMonomerLocalIndexs"][0, 0], dtype=np.int64
        ).reshape(-1) - 1
        monomer_compartments = np.asarray(
            fx["enzymeMonomerCompartmentIndexs"][0, 0], dtype=np.int64
        ).reshape(-1) - 1
        self.enzyme_compartment_by_wid = {
            self.enzyme_wids[i]: COMPARTMENTS[c]
            for i, c in zip(monomer_indices, monomer_compartments, strict=True)
        }
        self.unprocessed_monomer_wids = _parse_wid_array(fx["unprocessedMonomerWholeCellModelIDs"])
        self.processed_monomer_wids = _parse_wid_array(fx["processedMonomerWholeCellModelIDs"])

        self.met_cleavage_mask = (
            np.asarray(
                fx["nascentMonomerNTerminalMethionineCleavages"][0, 0], dtype=np.uint8
            ).reshape(-1)
            > 0
        )

        self.deformylase_specific_rate = float(
            np.asarray(fx["deformylaseSpecificRate"][0, 0], dtype=np.float64).reshape(-1)[0]
        )
        self.methionine_aminopeptidase_specific_rate = float(
            np.asarray(fx["methionineAminoPeptidaseSpecificRate"][0, 0], dtype=np.float64).reshape(
                -1
            )[0]
        )

        self.substrate_idx_water = (
            int(np.asarray(fx["substrateIndexs_water"][0, 0], dtype=np.int64).reshape(-1)[0]) - 1
        )
        self.substrate_idx_hydrogen = (
            int(np.asarray(fx["substrateIndexs_hydrogen"][0, 0], dtype=np.int64).reshape(-1)[0]) - 1
        )
        self.substrate_idx_methionine = (
            int(np.asarray(fx["substrateIndexs_methionine"][0, 0], dtype=np.int64).reshape(-1)[0])
            - 1
        )
        self.substrate_idx_formate = (
            int(np.asarray(fx["substrateIndexs_formate"][0, 0], dtype=np.int64).reshape(-1)[0]) - 1
        )

        self.enzyme_idx_deformylase = (
            int(np.asarray(fx["enzymeIndexs_deformylase"][0, 0], dtype=np.int64).reshape(-1)[0]) - 1
        )
        self.enzyme_idx_methionine_aminopeptidase = (
            int(
                np.asarray(
                    fx["enzymeIndexs_methionineAminoPeptidase"][0, 0], dtype=np.int64
                ).reshape(-1)[0]
            )
            - 1
        )

    def ports_schema(self) -> dict[str, Any]:
        processed_schema = {
            wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
            for wid in self.processed_monomer_wids
            if wid not in MIGRATED_WIDS
        }
        protein_enzyme_schema = {
            wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
            for wid in self.protein_enzyme_wids
        }
        complex_enzyme_schema = {
            wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
            for wid in self.complex_enzyme_wids
        }
        authority_schema = compartment_counts_schema(MIGRATED_WIDS)

        return {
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
            "unprocessedMonomers": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.unprocessed_monomer_wids
            },
            "processedMonomers": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.processed_monomer_wids
            },
            "protein": {
                "unprocessed_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                    for wid in self.unprocessed_monomer_wids
                    if wid not in MIGRATED_WIDS
                },
                "processed_counts": processed_schema,
                "counts": protein_enzyme_schema,
                "enzyme_counts": protein_enzyme_schema,
                # Design 9.3/M02-M03: the 8 migrated terminal-organelle WIDs'
                # nascent->processedI transition (ProteinProcessingI.m
                # L163-164, both at cytosol) is source-correct at the
                # compartment authority; they are not written to the legacy
                # `unprocessed_counts`/`processed_counts` branches above.
                "compartment_counts": {
                    "nascent": authority_schema["nascent"],
                    "processed_i": authority_schema["processed_i"],
                },
            },
            "complex": {
                "counts": complex_enzyme_schema,
            },
            "requests": {
                self.name: {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self.substrate_wids
                }
            },
            "substrates_allocated": {
                self.name: {
                    wid: {"_default": 0.0, "_emit": False}
                    for wid in self.substrate_wids
                }
            },
        }

    def _read_nascent_counts(self, states: dict[str, Any]) -> np.ndarray:
        protein_state = states.get("protein", {})
        unprocessed_state = protein_state.get("unprocessed_counts", {})
        if not isinstance(unprocessed_state, dict):
            unprocessed_state = {}
        nascent_authority_state = protein_state.get("compartment_counts", {}).get("nascent", {})
        # ProteinProcessingI.m:153-165: nascent -> processed-I, cytosol.
        # An empty explicit nonmigrated queue is not a mature-protein pool.
        return np.asarray(
            [
                float(nascent_authority_state.get(wid, {}).get("c", 0.0))
                if wid in MIGRATED_WIDS
                else float(unprocessed_state.get(wid, 0.0))
                for wid in self.unprocessed_monomer_wids
            ],
            dtype=np.float64,
        )

    def calculate_request(self, states: dict[str, Any]) -> dict[str, float]:
        """ProteinProcessingI.m:218-233, before allocation or availability."""
        request = dict.fromkeys(self.substrate_wids, 0.0)
        nascent = self._read_nascent_counts(states)
        if not np.any(nascent > 0):
            return request
        enzymes = self._read_enzyme_counts(states)
        dt = float(self.parameters["time_step"])
        deformylase_limit = np.ceil(
            max(0.0, enzymes[self.enzyme_idx_deformylase]) * self.deformylase_specific_rate * dt
        )
        cleavage_limit = np.ceil(
            max(0.0, enzymes[self.enzyme_idx_methionine_aminopeptidase])
            * self.methionine_aminopeptidase_specific_rate * dt
        )
        request[self.substrate_wids[self.substrate_idx_water]] = float(
            min(deformylase_limit, nascent.sum())
            + min(cleavage_limit, nascent[self.met_cleavage_mask].sum())
        )
        return request

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        dt = float(self.parameters["time_step"])
        unprocessed = self._read_nascent_counts(states)
        if unprocessed.sum() <= 0.0:
            return {}

        substrates = self._read_allocated_or_baseline_substrates(states)
        enzymes = self._read_enzyme_counts(states)

        unprocessed_pool = np.floor(np.clip(unprocessed, a_min=0.0, a_max=None)).astype(np.int64)
        substrate_pool = np.floor(np.clip(substrates, a_min=0.0, a_max=None)).astype(np.int64)
        if not np.any(unprocessed_pool > 0):
            return {}

        deformylase_limit = (
            max(0.0, enzymes[self.enzyme_idx_deformylase]) * self.deformylase_specific_rate * dt
        )
        cleavage_limit = (
            max(0.0, enzymes[self.enzyme_idx_methionine_aminopeptidase])
            * self.methionine_aminopeptidase_specific_rate * dt
        )
        water_remaining = int(substrate_pool[self.substrate_idx_water])
        processed_events = np.zeros_like(unprocessed_pool)
        cleavage_count = 0
        # ProteinProcessingI.m:243-291 scales the entire vector, not a
        # cleavage-first capacity. Rounding includes every zero/integral row.
        if cleavage_limit > 0 and np.any(unprocessed_pool[self.met_cleavage_mask]):
            transformations = unprocessed_pool.astype(np.float64)
            transformations *= min(1.0, deformylase_limit / transformations.sum())
            cleavable_total = transformations[self.met_cleavage_mask].sum()
            if cleavable_total > 0:
                transformations[self.met_cleavage_mask] *= min(
                    1.0, cleavage_limit / cleavable_total
                )
            transformations = self._stochastic_round(transformations)
            cleavable_total = int(transformations[self.met_cleavage_mask].sum())
            water_demand = int(transformations.sum()) + cleavable_total
            if water_demand > water_remaining:
                water_cleavage = int(self._stochastic_round(np.asarray(
                    water_remaining * (1 + 1) * cleavable_total / water_demand
                )))
                water_deformylations = water_remaining - water_cleavage
                for mask, water in (
                    (self.met_cleavage_mask, water_cleavage // (1 + 1)),
                    (~self.met_cleavage_mask, water_deformylations),
                ):
                    if np.any(transformations[mask]):
                        transformations[mask] = np.minimum(
                            transformations[mask],
                            self._multinomial_allocation(water, transformations[mask]),
                        )
            processed_events += transformations
            unprocessed_pool -= transformations
            cleavage_count = int(transformations[self.met_cleavage_mask].sum())
            total = int(transformations.sum())
            deformylase_limit = max(0.0, deformylase_limit - total)
            water_remaining -= total + cleavage_count

        # ProteinProcessingI.m:298-322 continues plain deformylation with the
        # remaining activity/water. Clipped multinomial draws are not refilled.
        transformations = unprocessed_pool.astype(np.float64)
        transformations[self.met_cleavage_mask] = 0.0
        if deformylase_limit > 0 and np.any(transformations):
            transformations *= min(1.0, deformylase_limit / transformations.sum())
            transformations = self._stochastic_round(transformations)
            if transformations.sum() > water_remaining:
                transformations = np.minimum(
                    transformations,
                    self._multinomial_allocation(water_remaining, transformations),
                )
            processed_events += transformations

        total_processed = int(processed_events.sum())
        if total_processed <= 0:
            return {}

        substrate_delta = np.zeros(len(self.substrate_wids), dtype=np.int64)
        substrate_delta[self.substrate_idx_water] -= total_processed + cleavage_count
        substrate_delta[self.substrate_idx_hydrogen] += total_processed
        substrate_delta[self.substrate_idx_formate] += total_processed
        substrate_delta[self.substrate_idx_methionine] += cleavage_count

        update: dict[str, Any] = {}
        substrate_updates = {
            wid: float(substrate_delta[i])
            for i, wid in enumerate(self.substrate_wids)
            if substrate_delta[i] != 0
        }
        if substrate_updates:
            update["substrates"] = substrate_updates

        unprocessed_updates = {
            wid: -float(processed_events[i])
            for i, wid in enumerate(self.unprocessed_monomer_wids)
            if processed_events[i] > 0 and wid not in MIGRATED_WIDS
        }
        processed_updates = {
            wid: float(processed_events[i])
            for i, wid in enumerate(self.processed_monomer_wids)
            if processed_events[i] > 0 and wid not in MIGRATED_WIDS
        }
        # Design 9.3/M02-M03: migrated WIDs' nascent->processedI transition
        # (same cytosol compartment throughout, ProteinProcessingI.m
        # L163-164) routes through the authority instead.
        migrated_nascent_deltas = {
            wid: -float(processed_events[i])
            for i, wid in enumerate(self.unprocessed_monomer_wids)
            if processed_events[i] > 0 and wid in MIGRATED_WIDS
        }
        migrated_processed_i_deltas = {
            wid: float(processed_events[i])
            for i, wid in enumerate(self.processed_monomer_wids)
            if processed_events[i] > 0 and wid in MIGRATED_WIDS
        }
        if unprocessed_updates or processed_updates or migrated_nascent_deltas or migrated_processed_i_deltas:
            update["protein"] = {
                "unprocessed_counts": unprocessed_updates,
                "processed_counts": processed_updates,
            }
            if migrated_nascent_deltas or migrated_processed_i_deltas:
                update["protein"]["compartment_counts"] = {
                    "nascent": {wid: {"c": delta} for wid, delta in migrated_nascent_deltas.items()},
                    "processed_i": {
                        wid: {"c": delta} for wid, delta in migrated_processed_i_deltas.items()
                    },
                }
        return update

    def _read_enzyme_counts(self, states: dict[str, Any]) -> np.ndarray:
        protein_state = states.get("protein", {})
        enzyme_state = states.get("protein_enzyme_counts")
        if not isinstance(enzyme_state, dict):
            enzyme_state = protein_state.get("enzyme_counts")
        if not isinstance(enzyme_state, dict):
            # Standalone payloads may supply an explicit local enzyme vector;
            # absent that vector, counts is the existing mature monomer home.
            enzyme_state = protein_state.get("counts", {})
        if not isinstance(enzyme_state, dict):
            raise KeyError("karr_protein_processing_i requires protein.enzyme_counts (or protein.counts)")

        complex_state = states.get("complex", {}).get("counts", {})
        if not isinstance(complex_state, dict):
            raise KeyError("karr_protein_processing_i requires complex.counts")

        mature = protein_state.get("compartment_counts", {}).get("mature", {})
        missing_protein_wids = [
            wid for wid in self.protein_enzyme_wids
            if wid not in enzyme_state and wid not in mature
        ]
        if missing_protein_wids:
            raise KeyError(
                "karr_protein_processing_i missing protein enzyme counts for: "
                + ", ".join(missing_protein_wids)
            )

        missing_complex_wids = [wid for wid in self.complex_enzyme_wids if wid not in complex_state]
        if missing_complex_wids:
            raise KeyError(
                "karr_protein_processing_i missing complex enzyme counts for: "
                + ", ".join(missing_complex_wids)
            )

        out = np.zeros(len(self.enzyme_wids), dtype=np.float64)
        for i, wid in enumerate(self.enzyme_wids):
            if self._enzyme_source_by_wid[wid] == "complex":
                out[i] = float(complex_state[wid])
                continue

            out[i] = (
                float(mature[wid].get(self.enzyme_compartment_by_wid[wid], 0.0))
                if wid in mature else float(enzyme_state[wid])
            )
        return out

    def _read_allocated_or_baseline_substrates(self, states: dict[str, Any]) -> np.ndarray:
        allocated_state = states.get("substrates_allocated", {}).get(self.name, {})
        # Strict-zero allocator contract: do not fallback to global substrate pools.
        return np.asarray(
            [
                max(0.0, float(allocated_state.get(wid, 0.0)))
                for wid in self.substrate_wids
            ],
            dtype=np.float64,
        )

    def _stochastic_round(self, values: np.ndarray) -> np.ndarray:
        floors = np.floor(values)
        return floors.astype(np.int64) + (
            self._rng.random(values.shape) < values - floors
        ).astype(np.int64)

    def _multinomial_allocation(self, n: int, weights: np.ndarray) -> np.ndarray:
        return self._rng.multinomial(int(n), weights / weights.sum()).astype(np.int64)


PP1_PHASE_STORE_KEY = "_internal_protein_processing_i_phase"


def _phase_schema() -> dict[str, Any]:
    return {"request_ready": {"_default": False, "_updater": "set", "_emit": False}}


class KarrProteinProcessingIRequestProcess(Process):
    """Arm a real tick without advancing PP1 biology during construction."""

    name = "karr_protein_processing_i_request"

    def ports_schema(self) -> dict[str, Any]:
        return {"phase": _phase_schema()}

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        return {"phase": {"request_ready": True}}


class KarrProteinProcessingIEvolutionStep(KarrProteinProcessingIProcess, Step):
    """Read live nascent and the current grant once after allocation."""

    def ports_schema(self) -> dict[str, Any]:
        schema = super().ports_schema()
        schema["phase"] = _phase_schema()
        # Chassis-only view: standalone registered replay payloads retain
        # their existing explicit local enzyme-vector schema.
        schema["protein_enzyme_counts"] = schema["protein"]["counts"]
        return schema

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        if "phase" not in states:
            return super().next_update(timestep, states)
        if states["phase"].get("request_ready") is not True:
            return {}
        update = super().next_update(timestep, states)
        update["phase"] = {"request_ready": False}
        return update


__all__ = [
    "KarrProteinProcessingIProcess",
    "KarrProteinProcessingIRequestProcess",
    "KarrProteinProcessingIEvolutionStep",
    "PP1_PHASE_STORE_KEY",
]
