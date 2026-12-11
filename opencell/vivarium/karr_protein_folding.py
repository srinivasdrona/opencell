"""Vivarium Process port of Karr's ProteinFolding flow.

Matches primary MATLAB ``ProteinFolding.m``:
- ``calcResourceRequirements_Current`` (L507-515): prosthetic-group-only demand
  via ``proteinProstheticGroupMatrix`` gated by ``proteinChaperoneMatrix``.
- ``evolveState`` (L519-586): unconditional folding of ``complexIndexs_notFolding``
  followed by prosthetic-group-limited, catalytic-chaperone-gated (``enzymes * Inf``)
  stochastic folding of monomers and active complexes with zero ATP consumption.
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat
from vivarium.core.process import Process, Step

from opencell.vivarium.protein_state import COMPARTMENTS, MIGRATED_WIDS, compartment_counts_schema

_DEFAULT_FIXTURE_PATH = "data/karr_fixtures/per_process/ProteinFolding_flat.mat"
_D2_COMPLEX_FIXTURE_PATH = "data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat"
_RIBOSOME_ASSEMBLY_FIXTURE_PATH = "data/karr_fixtures/per_process/RibosomeAssembly_flat.mat"
_EXTRA_COMPLEX_WIDS = frozenset({"RNA_POLYMERASE", "RIBOSOME_70S"})
_MAX_STOCHASTIC_ITERATIONS = 200_000
PF_PHASE_STORE_KEY = "_internal_protein_folding_phase"


def _resolve_fixture_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.exists():
        return candidate

    repo_root = Path(__file__).resolve().parents[2]
    rooted = repo_root / candidate
    if rooted.exists():
        return rooted

    raise FileNotFoundError(f"Fixture not found: {path}")


def _parse_wid_array(cell_array: np.ndarray) -> list[str]:
    values = np.asarray(cell_array, dtype=object)
    if values.shape == (1, 1):
        values = np.asarray(values[0, 0], dtype=object)

    out: list[str] = []
    for raw in values.ravel():
        value: object = raw
        while isinstance(value, np.ndarray):
            if value.size == 0:
                value = ""
                break
            value = value.flat[0]
        out.append(str(value))
    return out


def _parse_zero_based_index(value: np.ndarray) -> int:
    scalar: object = np.asarray(value, dtype=object).ravel()[0]
    while isinstance(scalar, np.ndarray):
        if scalar.size == 0:
            raise ValueError("Cannot parse zero-based index from empty MATLAB array")
        scalar = scalar.flat[0]
    return int(scalar) - 1


def _parse_count_array(
    values: np.ndarray,
    *,
    expected_size: int,
    field_name: str,
) -> np.ndarray:
    array: object = np.asarray(values, dtype=object)
    while isinstance(array, np.ndarray) and array.dtype == object and array.size == 1:
        array = array.flat[0]
    flat = np.asarray(array, dtype=np.float64).reshape(-1)
    if flat.size != expected_size:
        raise ValueError(
            f"{field_name} size mismatch: expected {expected_size}, got {flat.size}"
        )
    return flat


def _load_complex_wids(path: str | Path) -> set[str]:
    resolved = _resolve_fixture_path(path)
    fx = loadmat(str(resolved))["data"]["fixture"][0, 0]
    if "complexWholeCellModelIDs" not in fx.dtype.names:
        return set()
    return set(_parse_wid_array(fx["complexWholeCellModelIDs"]))


@lru_cache(maxsize=1)
def _canonical_complex_wids() -> frozenset[str]:
    complex_wids = _load_complex_wids(_D2_COMPLEX_FIXTURE_PATH)
    complex_wids.update(_load_complex_wids(_RIBOSOME_ASSEMBLY_FIXTURE_PATH))
    complex_wids.update(_EXTRA_COMPLEX_WIDS)
    return frozenset(complex_wids)


class KarrProteinFoldingProcess(Process):
    """Karr Process_ProteinFolding (prosthetic-group complexation + chaperone folding)."""

    name = "karr_protein_folding"
    defaults: dict[str, Any] = {
        "fixture_path": _DEFAULT_FIXTURE_PATH,
        "rng_seed": 0,
        "time_step": 1.0,
        "max_stochastic_iterations": _MAX_STOCHASTIC_ITERATIONS,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        self._load_fixture(self.parameters["fixture_path"])
        self._rng = np.random.default_rng(int(self.parameters["rng_seed"]))

    def _load_fixture(self, path: str | Path) -> None:
        resolved = _resolve_fixture_path(path)
        mat = loadmat(str(resolved))
        fx = mat["data"]["fixture"][0, 0]

        self.substrate_wids = _parse_wid_array(fx["substrateWholeCellModelIDs"])
        self.enzyme_wids = _parse_wid_array(fx["enzymeWholeCellModelIDs"])
        enzyme_counts = _parse_count_array(
            fx["enzymes"],
            expected_size=len(self.enzyme_wids),
            field_name="enzymes",
        )
        self.enzyme_initial_counts_by_wid = {
            wid: float(enzyme_counts[idx]) for idx, wid in enumerate(self.enzyme_wids)
        }
        canonical_complex_wids = _canonical_complex_wids()
        self.complex_enzyme_wids = [
            wid for wid in self.enzyme_wids if wid in canonical_complex_wids
        ]
        self.protein_enzyme_wids = [
            wid for wid in self.enzyme_wids if wid not in canonical_complex_wids
        ]
        self._complex_enzyme_wid_set = set(self.complex_enzyme_wids)
        self.unfolded_monomer_wids = _parse_wid_array(fx["unfoldedMonomerWholeCellModelIDs"])
        self.folded_monomer_wids = _parse_wid_array(fx["foldedMonomerWholeCellModelIDs"])
        self.unfolded_complex_wids = _parse_wid_array(fx["unfoldedComplexWholeCellModelIDs"])
        self.folded_complex_wids = _parse_wid_array(fx["foldedComplexWholeCellModelIDs"])

        # Design 9.3/M09-M10: per-migrated-WID biological compartment (design
        # 4.2 -- ProteinFolding's `monomerCompartments` is the tc->c/tm->m
        # remapped KB compartment, same convention as ProteinProcessingII).
        # Decoded from the fixture, never hardcoded.
        monomer_compartments_kb = _parse_count_array(
            fx["monomerCompartments"],
            expected_size=len(self.unfolded_monomer_wids),
            field_name="monomerCompartments",
        ).astype(np.int64)
        self.migrated_compartment_by_wid: dict[str, str] = {
            wid: COMPARTMENTS[int(monomer_compartments_kb[i]) - 1]
            for i, wid in enumerate(self.unfolded_monomer_wids)
            if wid in MIGRATED_WIDS
        }

        n_monomers = len(self.unfolded_monomer_wids)
        n_complexes = len(self.unfolded_complex_wids)
        n_total = n_monomers + n_complexes

        self.full_protein_prosthetic_matrix = np.asarray(
            fx["proteinProstheticGroupMatrix"][0, 0], dtype=np.int64
        )[:n_total, : len(self.substrate_wids)]
        self.full_protein_chaperone_matrix = np.asarray(
            fx["proteinChaperoneMatrix"][0, 0], dtype=np.int64
        )[:n_total, : len(self.enzyme_wids)]

        self.substrate_idx_adp = _parse_zero_based_index(fx["substrateIndexs_adp"])
        self.substrate_idx_atp = _parse_zero_based_index(fx["substrateIndexs_atp"])
        self.substrate_idx_fe2 = _parse_zero_based_index(fx["substrateIndexs_fe2"])
        self.substrate_idx_hydrogen = _parse_zero_based_index(fx["substrateIndexs_hydrogen"])
        self.substrate_idx_water = _parse_zero_based_index(fx["substrateIndexs_water"])
        self.substrate_idx_k = _parse_zero_based_index(fx["substrateIndexs_k"])
        self.substrate_idx_mg = _parse_zero_based_index(fx["substrateIndexs_mg"])
        self.substrate_idx_mn = _parse_zero_based_index(fx["substrateIndexs_mn"])
        self.substrate_idx_sodium = _parse_zero_based_index(fx["substrateIndexs_sodium"])
        self.substrate_idx_phosphate = _parse_zero_based_index(fx["substrateIndexs_phosphate"])
        self.substrate_idx_zinc = _parse_zero_based_index(fx["substrateIndexs_zinc"])

        self.enzyme_idx_trigger_factor = _parse_zero_based_index(fx["enzymeIndexs_triggerFactor"])
        self.enzyme_idx_dnaK = _parse_zero_based_index(fx["enzymeIndexs_dnaK"])
        self.enzyme_idx_dnaJ = _parse_zero_based_index(fx["enzymeIndexs_dnaJ"])
        self.enzyme_idx_grpE = _parse_zero_based_index(fx["enzymeIndexs_grpE"])
        self.enzyme_idx_groELES = _parse_zero_based_index(fx["enzymeIndexs_groELES"])

        # ProteinFolding.m:324-326: trigger factor is required for all monomers,
        # never overwritten onto complexes.
        self.full_protein_chaperone_matrix[:n_monomers, self.enzyme_idx_trigger_factor] = 1
        self.protein_prosthetic_matrix = self.full_protein_prosthetic_matrix[:n_monomers, :]
        self.protein_chaperone_matrix = self.full_protein_chaperone_matrix[:n_monomers, :]

        self.active_prosthetic_substrate_indices = np.flatnonzero(
            np.sum(self.full_protein_prosthetic_matrix, axis=0) > 0
        )
        self.active_prosthetic_substrate_wids = [
            self.substrate_wids[int(idx)] for idx in self.active_prosthetic_substrate_indices
        ]

        self.ion_required_mask = np.sum(self.protein_prosthetic_matrix, axis=1) > 0
        self.chaperone_dependent_mask = (
            np.sum(self.protein_chaperone_matrix, axis=1)
            - self.protein_chaperone_matrix[:, self.enzyme_idx_trigger_factor]
        ) > 0

        # ProteinFolding.m:357-376 initializeSpeciesNetwork
        self.monomer_complex_indexs_folded = np.flatnonzero(
            (np.sum(self.full_protein_prosthetic_matrix, axis=1) > 0)
            | (np.sum(self.full_protein_chaperone_matrix, axis=1) > 0)
        )
        self.monomer_indexs_folding = self.monomer_complex_indexs_folded[
            self.monomer_complex_indexs_folded < n_monomers
        ]
        self.monomer_indexs_not_folding = np.setdiff1d(
            np.arange(n_monomers, dtype=np.int64),
            self.monomer_indexs_folding,
            assume_unique=True,
        )
        self.complex_indexs_folding = (
            self.monomer_complex_indexs_folded[self.monomer_complex_indexs_folded >= n_monomers]
            - n_monomers
        )
        self.complex_indexs_not_folding = np.setdiff1d(
            np.arange(n_complexes, dtype=np.int64),
            self.complex_indexs_folding,
            assume_unique=True,
        )
        self.species_indexs_monomers = np.flatnonzero(
            self.monomer_complex_indexs_folded < n_monomers
        )
        self.species_indexs_complexs = np.flatnonzero(
            self.monomer_complex_indexs_folded >= n_monomers
        )
        self._active_prosthetic_matrix = self.full_protein_prosthetic_matrix[
            self.monomer_complex_indexs_folded, :
        ]
        self._active_chaperone_matrix = self.full_protein_chaperone_matrix[
            self.monomer_complex_indexs_folded, :
        ]
        self._active_prosthetic_float = self._active_prosthetic_matrix.astype(np.float64)
        self._ignored_limit_substrate_cols = (
            self.substrate_idx_water,
            self.substrate_idx_hydrogen,
        )
        self._active_chaperone_required_cols: list[np.ndarray] = [
            np.flatnonzero(self._active_chaperone_matrix[r] > 0)
            for r in range(self._active_chaperone_matrix.shape[0])
        ]
        self._active_prosthetic_required_cols: list[np.ndarray] = [
            np.asarray(
                [
                    int(c)
                    for c in np.flatnonzero(self._active_prosthetic_matrix[r] > 0)
                    if int(c) not in self._ignored_limit_substrate_cols
                ],
                dtype=np.int64,
            )
            for r in range(self._active_prosthetic_matrix.shape[0])
        ]

    def ports_schema(self) -> dict[str, Any]:
        count_wids = [
            wid
            for wid in dict.fromkeys([*self.folded_monomer_wids, *self.protein_enzyme_wids])
            if wid not in MIGRATED_WIDS
        ]
        complex_count_wids = list(
            dict.fromkeys([*self.complex_enzyme_wids, *self.folded_complex_wids])
        )
        authority_schema = compartment_counts_schema(MIGRATED_WIDS)
        schema: dict[str, Any] = {
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.substrate_wids
            },
            "enzymes": {
                wid: {
                    "_default": self.enzyme_initial_counts_by_wid.get(wid, 0.0),
                    "_updater": "accumulate",
                    "_emit": False,
                }
                for wid in self.enzyme_wids
            },
            "boundEnzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "foldedMonomers": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.folded_monomer_wids
            },
            "unfoldedMonomers": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.unfolded_monomer_wids
            },
            "unfoldedComplexs": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.unfolded_complex_wids
            },
            "foldedComplexs": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.folded_complex_wids
            },
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in count_wids
                },
                "unfolded_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                    for wid in self.unfolded_monomer_wids
                    if wid not in MIGRATED_WIDS
                },
                # Design 9.3/M09-M10: migrated WIDs' processedII->folded
                # transition (ProteinFolding.m, this process's own
                # `foldedIndexs` output row) routes through the authority,
                # each at its own biological compartment.
                "compartment_counts": {
                    "processed_ii": authority_schema["processed_ii"],
                    "folded": authority_schema["folded"],
                },
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in complex_count_wids
                }
            },
            "substrates_allocated": {
                self.name: {
                    wid: {"_default": 0.0, "_emit": False}
                    for wid in self.substrate_wids
                }
            },
        }
        return schema

    def calculate_request(self, states: dict[str, Any]) -> dict[str, float]:
        """Exact MATLAB ProteinFolding.m:507-514 calcResourceRequirements_Current."""
        protein_state = states.get("protein", {})
        if not isinstance(protein_state, dict):
            protein_state = {}

        unfolded_monomers = self._read_unfolded_monomers(states, protein_state)
        unfolded_complexs = self._read_unfolded_complexs(states)
        if unfolded_monomers.sum() <= 0 and unfolded_complexs.sum() <= 0:
            return {wid: 0.0 for wid in self.substrate_wids}

        enzyme_pool = self._read_enzyme_pool(states, protein_state, strict=False).astype(
            np.float64
        )
        unfolded = np.concatenate([unfolded_monomers, unfolded_complexs]).astype(np.float64)

        if np.all(enzyme_pool > 0.0):
            req_vec = self.full_protein_prosthetic_matrix.T @ unfolded
        else:
            with np.errstate(divide="ignore", invalid="ignore"):
                ratios = enzyme_pool[np.newaxis, :] / self.full_protein_chaperone_matrix.astype(
                    np.float64
                )
            masked = np.ma.masked_array(ratios, mask=np.isnan(ratios), copy=False)
            row_mins = np.asarray(np.ma.min(masked, axis=1).filled(np.nan), dtype=np.float64)
            gate = (row_mins > 0.0).astype(np.float64)
            req_vec = self.full_protein_prosthetic_matrix.T @ (gate * unfolded)

        return {
            wid: float(max(0.0, req_vec[idx])) for idx, wid in enumerate(self.substrate_wids)
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep

        protein_state = states.get("protein", {})
        if not isinstance(protein_state, dict):
            protein_state = {}

        unfolded_monomers = self._read_unfolded_monomers(states, protein_state)
        unfolded_complexs = self._read_unfolded_complexs(states)

        monomer_fold_events = np.zeros(len(self.unfolded_monomer_wids), dtype=np.int64)
        complex_fold_events = np.zeros(len(self.unfolded_complex_wids), dtype=np.int64)
        substrate_consumed = np.zeros(len(self.substrate_wids), dtype=np.int64)

        # ProteinFolding.m:521-524: resource-free complexes fold unconditionally
        # without requiring chaperones or substrate grants.
        if self.complex_indexs_not_folding.size > 0:
            complex_fold_events[self.complex_indexs_not_folding] = unfolded_complexs[
                self.complex_indexs_not_folding
            ]
        if self.monomer_indexs_not_folding.size > 0:
            monomer_fold_events[self.monomer_indexs_not_folding] = unfolded_monomers[
                self.monomer_indexs_not_folding
            ]

        active_monomers = unfolded_monomers[self.monomer_indexs_folding]
        active_complexs = unfolded_complexs[self.complex_indexs_folding]

        if active_monomers.sum() > 0 or active_complexs.sum() > 0:
            allocated_state = states.get("substrates_allocated", {}).get(self.name, {})
            substrate_counts = np.asarray(
                [
                    self._allocated_or_free(wid, allocated_state=allocated_state)
                    for wid in self.substrate_wids
                ],
                dtype=np.float64,
            )
            substrate_pool = np.floor(
                np.clip(substrate_counts, a_min=0.0, a_max=None)
            ).astype(np.int64)
            enzyme_pool = self._read_enzyme_pool(states, protein_state, strict=True)

            unfolded_active = np.concatenate([active_monomers, active_complexs]).astype(np.int64)
            fluxes, substrate_consumed = self._evolve_active_folding(
                unfolded_active=unfolded_active,
                substrate_pool=substrate_pool,
                enzyme_pool=enzyme_pool,
            )
            if self.species_indexs_monomers.size > 0:
                monomer_fold_events[self.monomer_indexs_folding] += fluxes[
                    self.species_indexs_monomers
                ]
            if self.species_indexs_complexs.size > 0:
                complex_fold_events[self.complex_indexs_folding] += fluxes[
                    self.species_indexs_complexs
                ]

        update: dict[str, Any] = {}
        substrate_delta = -substrate_consumed
        substrate_update = {
            wid: float(substrate_delta[idx])
            for idx, wid in enumerate(self.substrate_wids)
            if substrate_delta[idx] != 0
        }
        if substrate_update:
            update["substrates"] = substrate_update

        unfolded_delta = -monomer_fold_events
        folded_delta = monomer_fold_events
        unfolded_update = {
            wid: float(unfolded_delta[idx])
            for idx, wid in enumerate(self.unfolded_monomer_wids)
            if unfolded_delta[idx] != 0 and wid not in MIGRATED_WIDS
        }
        folded_update = {
            wid: float(folded_delta[idx])
            for idx, wid in enumerate(self.folded_monomer_wids)
            if folded_delta[idx] != 0 and wid not in MIGRATED_WIDS
        }
        processed_ii_authority_update: dict[str, dict[str, float]] = {}
        folded_authority_update: dict[str, dict[str, float]] = {}
        for idx, wid in enumerate(self.unfolded_monomer_wids):
            if wid not in MIGRATED_WIDS:
                continue
            comp = self.migrated_compartment_by_wid[wid]
            if unfolded_delta[idx] != 0:
                processed_ii_authority_update[wid] = {comp: float(unfolded_delta[idx])}
            if folded_delta[idx] != 0:
                folded_authority_update[wid] = {comp: float(folded_delta[idx])}

        protein_update: dict[str, Any] = {}
        if unfolded_update or folded_update:
            protein_update["unfolded_counts"] = unfolded_update
            protein_update["counts"] = folded_update
        if processed_ii_authority_update or folded_authority_update:
            protein_update["compartment_counts"] = {
                "processed_ii": processed_ii_authority_update,
                "folded": folded_authority_update,
            }
        if protein_update:
            update["protein"] = protein_update

        unfolded_complex_update = {
            wid: float(-complex_fold_events[idx])
            for idx, wid in enumerate(self.unfolded_complex_wids)
            if complex_fold_events[idx] != 0
        }
        folded_complex_update = {
            wid: float(complex_fold_events[idx])
            for idx, wid in enumerate(self.folded_complex_wids)
            if complex_fold_events[idx] != 0
        }
        if unfolded_complex_update:
            update["unfoldedComplexs"] = unfolded_complex_update
        if folded_complex_update:
            update["complex"] = {"counts": folded_complex_update}

        return update

    def _read_unfolded_monomers(
        self,
        states: dict[str, Any],
        protein_state: dict[str, Any],
    ) -> np.ndarray:
        unfolded_store = protein_state.get("unfolded_counts", {})
        if not isinstance(unfolded_store, dict):
            unfolded_store = {}
        if not unfolded_store:
            unfolded_store = self._legacy_vector_to_wid_counts(
                states.get("unfoldedMonomers"),
                self.unfolded_monomer_wids,
            )
        processed_ii_authority_state = protein_state.get("compartment_counts", {}).get(
            "processed_ii", {}
        )
        unfolded_pool = np.asarray(
            [
                float(
                    processed_ii_authority_state.get(wid, {}).get(
                        self.migrated_compartment_by_wid[wid], 0.0
                    )
                )
                if wid in MIGRATED_WIDS
                else float(unfolded_store.get(wid, 0.0))
                for wid in self.unfolded_monomer_wids
            ],
            dtype=np.float64,
        )
        return np.floor(np.clip(unfolded_pool, a_min=0.0, a_max=None)).astype(np.int64)

    def _read_unfolded_complexs(self, states: dict[str, Any]) -> np.ndarray:
        raw_unfolded = states.get("unfoldedComplexs")
        unfolded_store: dict[str, float] = {}
        if isinstance(raw_unfolded, dict):
            unfolded_store = raw_unfolded
        elif raw_unfolded is not None:
            unfolded_store = self._legacy_vector_to_wid_counts(
                raw_unfolded,
                self.unfolded_complex_wids,
            )
        if not unfolded_store:
            complex_state = states.get("complex", {})
            if isinstance(complex_state, dict):
                nascent = complex_state.get("nascent_counts", {})
                if isinstance(nascent, dict):
                    unfolded_store = nascent
        if not unfolded_store:
            return np.zeros(len(self.unfolded_complex_wids), dtype=np.int64)
        pool = np.asarray(
            [float(unfolded_store.get(wid, 0.0)) for wid in self.unfolded_complex_wids],
            dtype=np.float64,
        )
        return np.floor(np.clip(pool, a_min=0.0, a_max=None)).astype(np.int64)

    def _read_enzyme_pool(
        self,
        states: dict[str, Any],
        protein_state: dict[str, Any],
        *,
        strict: bool = True,
    ) -> np.ndarray:
        protein_counts = protein_state.get("counts", {})
        if not isinstance(protein_counts, dict):
            protein_counts = {}
        protein_enzyme_counts = protein_state.get("enzyme_counts", {})
        if not isinstance(protein_enzyme_counts, dict):
            protein_enzyme_counts = {}

        complex_state = states.get("complex", {})
        if not isinstance(complex_state, dict):
            complex_state = {}
        complex_counts = complex_state.get("counts", {})
        if not isinstance(complex_counts, dict):
            complex_counts = {}

        missing_protein: list[str] = []
        missing_complex: list[str] = []
        enzyme_pool = np.zeros(len(self.enzyme_wids), dtype=np.float64)

        for idx, wid in enumerate(self.enzyme_wids):
            if wid in self._complex_enzyme_wid_set:
                if wid not in complex_counts:
                    if strict:
                        missing_complex.append(wid)
                    continue
                enzyme_pool[idx] = float(complex_counts[wid])
                continue

            if wid in protein_counts:
                enzyme_pool[idx] = float(protein_counts[wid])
                continue
            if wid in protein_enzyme_counts:
                enzyme_pool[idx] = float(protein_enzyme_counts[wid])
                continue
            if strict:
                missing_protein.append(wid)

        if strict and (missing_protein or missing_complex):
            parts: list[str] = []
            if missing_protein:
                parts.append(f"protein.counts={missing_protein}")
            if missing_complex:
                parts.append(f"complex.counts={missing_complex}")
            raise KeyError(
                "Missing required karr_protein_folding enzymes in state: "
                + "; ".join(parts)
            )

        return np.floor(np.clip(enzyme_pool, a_min=0.0, a_max=None)).astype(np.int64)

    @staticmethod
    def _allocated_or_free(
        wid: str,
        allocated_state: dict[str, Any],
    ) -> float:
        allocated_value = float(allocated_state.get(wid, 0.0))
        return max(0.0, allocated_value)

    @staticmethod
    def _legacy_vector_to_wid_counts(
        values: Any,
        wids: list[str],
    ) -> dict[str, float]:
        if values is None:
            return {}
        try:
            flat = np.asarray(values, dtype=np.float64).reshape(-1)
        except (TypeError, ValueError):
            return {}
        if flat.size != len(wids):
            return {}
        return {wid: float(flat[idx]) for idx, wid in enumerate(wids)}

    def _evolve_active_folding(
        self,
        *,
        unfolded_active: np.ndarray,
        substrate_pool: np.ndarray,
        enzyme_pool: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Exact MATLAB ProteinFolding.m:530-570 stochastic folding loop."""
        n_active = unfolded_active.size
        fluxes = np.zeros(n_active, dtype=np.int64)
        substrate_consumed = np.zeros(len(self.substrate_wids), dtype=np.int64)

        candidate_rows = [
            int(r)
            for r in np.flatnonzero(unfolded_active > 0)
            if not np.any(enzyme_pool[self._active_chaperone_required_cols[int(r)]] <= 0)
        ]
        if not candidate_rows:
            return fluxes, substrate_consumed

        cand_arr = np.asarray(candidate_rows, dtype=np.int64)
        total_demand = self._active_prosthetic_matrix[cand_arr, :].T @ unfolded_active[cand_arr]
        if np.all(total_demand <= substrate_pool):
            fluxes[cand_arr] = unfolded_active[cand_arr]
            return fluxes, total_demand.astype(np.int64, copy=False)

        remaining_unfolded = unfolded_active.copy()
        remaining_substrates = substrate_pool.copy()
        max_iters = int(self.parameters["max_stochastic_iterations"])
        if max_iters <= 0:
            return fluxes, substrate_consumed

        for _ in range(max_iters):
            limits = np.zeros(len(candidate_rows), dtype=np.float64)
            for pos, row in enumerate(candidate_rows):
                rem = int(remaining_unfolded[row])
                if rem < 1:
                    continue
                lim = float(rem)
                req_cols = self._active_prosthetic_required_cols[row]
                for sidx in req_cols:
                    req = float(self._active_prosthetic_float[row, sidx])
                    ratio = float(remaining_substrates[sidx]) / req
                    if ratio < lim:
                        lim = ratio
                if lim >= 1.0:
                    limits[pos] = lim

            total_weight = float(np.sum(limits))
            if total_weight <= 0.0:
                break

            chosen_pos = self._weighted_index_sample(limits, total_weight)
            chosen_row = candidate_rows[chosen_pos]
            fluxes[chosen_row] += 1
            remaining_unfolded[chosen_row] -= 1
            prosthetic_row = self._active_prosthetic_matrix[chosen_row]
            remaining_substrates -= prosthetic_row
            substrate_consumed += prosthetic_row

        return fluxes, substrate_consumed

    def _weighted_index_sample(self, weights: np.ndarray, total_weight: float) -> int:
        if total_weight <= 0.0:
            return 0
        edges = np.minimum(
            np.concatenate(([0.0], np.cumsum(weights / total_weight, dtype=np.float64))),
            1.0,
        )
        edges[-1] = 1.0
        return int(np.searchsorted(edges, float(self._rng.random()), side="right") - 1)


class KarrProteinFoldingRequestProcess(KarrProteinFoldingProcess):
    """Arm one post-allocation evolution; the shared calculator owns requests."""

    def ports_schema(self) -> dict[str, Any]:
        schema = super().ports_schema()
        schema["phase"] = {
            "request_ready": {"_default": False, "_updater": "set", "_emit": False},
        }
        return schema

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        if states.get("phase", {}).get("request_ready") is True:
            update = super().next_update(timestep, states)
            update["phase"] = {"request_ready": False}
            return update
        return {"phase": {"request_ready": True}}


class KarrProteinFoldingEvolutionStep(Step):
    """Consume the same-tick grant through the owner's public next_update."""

    name = "karr_protein_folding_evolution"
    defaults: dict[str, Any] = {"folding_process": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        process = self.parameters["folding_process"]
        if not isinstance(process, KarrProteinFoldingRequestProcess):
            raise ValueError("folding_process must be a request-phase ProteinFolding process")
        self._folding_process = process

    def ports_schema(self) -> dict[str, Any]:
        schema = self._folding_process.ports_schema()
        return {
            port: schema[port]
            for port in (
                "substrates",
                "protein",
                "complex",
                "unfoldedComplexs",
                "foldedComplexs",
                "substrates_allocated",
                "phase",
            )
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        if states.get("phase", {}).get("request_ready") is not True:
            return {}
        return self._folding_process.next_update(
            float(self._folding_process.parameters["time_step"]), states
        )


__all__ = [
    "PF_PHASE_STORE_KEY",
    "KarrProteinFoldingProcess",
    "KarrProteinFoldingRequestProcess",
    "KarrProteinFoldingEvolutionStep",
]
