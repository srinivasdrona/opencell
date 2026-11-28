"""Vivarium Process for Karr D.2 macromolecular complexation.

This ports the per-tick complex formation logic from Karr's
MacromolecularComplexation process into a Vivarium Process.

TODO (Phase B): ribosome-assembly specific enzyme/GTP coupling is deferred.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat
from vivarium.core.process import Process

from opencell.vivarium.protein_state import (
    COMPARTMENTS,
    MIGRATED_WIDS,
    compartment_counts_schema,
)

_DEFAULT_FIXTURE_PATH = "data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat"
_MC_ITERATION_LIMIT = 10_000


def _resolve_fixture_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.exists():
        return candidate

    repo_root = Path(__file__).resolve().parents[2]
    rooted = repo_root / candidate
    if rooted.exists():
        return rooted

    raise FileNotFoundError(f"Fixture not found: {path}")


def _extract_wids(cell_array: np.ndarray) -> list[str]:
    """Convert MATLAB cell-string arrays into plain Python string lists."""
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


def _extract_1d_array(raw: Any, *, dtype: Any) -> np.ndarray:
    """Extract a 1D NumPy array from a MATLAB struct field."""
    arr = np.asarray(raw, dtype=object)
    if arr.shape == (1, 1) and isinstance(arr[0, 0], np.ndarray):
        arr = arr[0, 0]
    return np.asarray(arr, dtype=dtype).reshape(-1)


def _compartment_symbol(one_based_idx: int, *, context: str) -> str:
    idx = int(one_based_idx) - 1
    if idx < 0 or idx >= len(COMPARTMENTS):
        raise ValueError(
            f"Out-of-range compartment index {one_based_idx} for {context}; "
            f"expected 1..{len(COMPARTMENTS)}"
        )
    return COMPARTMENTS[idx]


def _load_fixture(path: str | Path) -> dict[str, Any]:
    resolved = _resolve_fixture_path(path)
    mat = loadmat(str(resolved))
    fx = mat["data"]["fixture"][0, 0]

    substrate_wids = _extract_wids(fx["substrateWholeCellModelIDs"])
    enzyme_wids = _extract_wids(fx["enzymeWholeCellModelIDs"])
    complex_wids = _extract_wids(fx["complexWholeCellModelIDs"])
    complex_composition = np.asarray(fx["complexComposition"][0, 0], dtype=np.int64)

    cn_outer = fx["complexNetworks"][0, 0]
    networks = [np.asarray(cn_outer[idx, 0], dtype=np.int64) for idx in range(cn_outer.shape[0])]

    substrates2net = np.asarray(fx["substrates2complexNetworks"][0, 0], dtype=np.int64).reshape(-1)
    complexes2net = np.asarray(fx["complexs2complexNetworks"][0, 0], dtype=np.int64).reshape(-1)

    cpx_comp_idx = _extract_1d_array(fx["complexCompartmentIndexs"], dtype=np.int64)
    if cpx_comp_idx.size != len(complex_wids):
        raise ValueError(
            f"complexCompartmentIndexs length {cpx_comp_idx.size} != "
            f"complexWholeCellModelIDs length {len(complex_wids)}"
        )
    complex_compartments = tuple(
        _compartment_symbol(int(ci), context=f"complex {complex_wids[idx]}")
        for idx, ci in enumerate(cpx_comp_idx)
    )

    mon_lidx = _extract_1d_array(fx["substrateMonomerLocalIndexs"], dtype=np.int64) - 1
    mon_cidx = _extract_1d_array(fx["substrateMonomerCompartmentIndexs"], dtype=np.int64)
    rna_lidx = _extract_1d_array(fx["substrateRNALocalIndexs"], dtype=np.int64) - 1
    rna_cidx = _extract_1d_array(fx["substrateRNACompartmentIndexs"], dtype=np.int64)
    if mon_lidx.size != mon_cidx.size:
        raise ValueError(
            f"substrateMonomerLocalIndexs length {mon_lidx.size} != "
            f"substrateMonomerCompartmentIndexs length {mon_cidx.size}"
        )
    if rna_lidx.size != rna_cidx.size:
        raise ValueError(
            f"substrateRNALocalIndexs length {rna_lidx.size} != "
            f"substrateRNACompartmentIndexs length {rna_cidx.size}"
        )

    n_sub = len(substrate_wids)
    sub_comps: list[str | None] = [None] * n_sub
    sub_kinds: list[str | None] = [None] * n_sub
    for kind, local_indices, comp_indices in (
        ("monomer", mon_lidx, mon_cidx),
        ("rna", rna_lidx, rna_cidx),
    ):
        for local_i, ci in zip(local_indices, comp_indices, strict=True):
            idx = int(local_i)
            if idx < 0 or idx >= n_sub:
                raise ValueError(
                    f"Out-of-range substrate local index {idx + 1} for {kind}; expected 1..{n_sub}"
                )
            if sub_kinds[idx] is not None:
                raise ValueError(
                    f"Duplicate substrate classification for {substrate_wids[idx]} (index {idx})"
                )
            sub_kinds[idx] = kind
            sub_comps[idx] = _compartment_symbol(
                int(ci), context=f"{kind} substrate {substrate_wids[idx]}"
            )

    if any(c is None for c in sub_comps) or any(k is None for k in sub_kinds):
        missing = [substrate_wids[i] for i, k in enumerate(sub_kinds) if k is None]
        raise ValueError(f"Unclassified substrates in fixture: {missing}")

    substrate_molecular_weights = _extract_1d_array(
        fx["substrateMolecularWeights"], dtype=np.float64
    )
    if substrate_molecular_weights.size != n_sub:
        raise ValueError(
            f"substrateMolecularWeights length {substrate_molecular_weights.size} != "
            f"substrateWholeCellModelIDs length {n_sub}"
        )

    return {
        "substrate_wids": substrate_wids,
        "enzyme_wids": enzyme_wids,
        "complex_wids": complex_wids,
        "complex_composition": complex_composition,
        "substrates2net": substrates2net,
        "complexes2net": complexes2net,
        "networks": networks,
        "complex_compartments": complex_compartments,
        "substrate_compartments": tuple(str(c) for c in sub_comps),
        "substrate_kinds": tuple(str(k) for k in sub_kinds),
        "substrate_molecular_weights": substrate_molecular_weights,
    }


def _closed_form_bounds(sub_avail: np.ndarray, stoich: np.ndarray) -> np.ndarray:
    """Upper-bound formability per complex from current subunit availability."""
    n_cpx = stoich.shape[1]
    out = np.zeros(n_cpx, dtype=np.int64)
    for cidx in range(n_cpx):
        col = stoich[:, cidx]
        active = col > 0
        if not np.any(active):
            continue
        out[cidx] = int(np.min(sub_avail[active] // col[active]))
    return out


def _per_cluster_mc(
    sub_avail: np.ndarray,
    stoich: np.ndarray,
    rng: np.random.Generator,
    rate_constant: float,
) -> np.ndarray:
    """Collision-theory Monte Carlo assembly for one disconnected network."""
    available = np.asarray(sub_avail, dtype=np.int64).copy()
    n_cpx = stoich.shape[1]
    formed = np.zeros(n_cpx, dtype=np.int64)

    for _ in range(_MC_ITERATION_LIMIT):
        ub = _closed_form_bounds(available, stoich)
        if not np.any(ub > 0):
            break

        mean_sub = float(np.mean(available))
        if mean_sub <= 0.0:
            break
        rates = np.zeros(n_cpx, dtype=np.float64)
        for cidx in range(n_cpx):
            if ub[cidx] <= 0:
                continue
            col = stoich[:, cidx]
            active = col > 0
            if not np.any(active):
                continue
            norm = available[active] / mean_sub
            if np.any(norm <= 0.0):
                rates[cidx] = 0.0
                continue
            rates[cidx] = rate_constant * float(
                np.prod(np.power(norm, col[active], dtype=np.float64))
            )

        # Required Karr safety filter: if a complex has no feasible upper bound,
        # its rate must be forced to zero.
        rates[ub == 0] = 0.0

        total_rate = float(np.sum(rates))
        if total_rate <= 0.0:
            break

        chosen = int(rng.choice(n_cpx, p=(rates / total_rate)))
        formed[chosen] += 1
        available -= stoich[:, chosen]
    else:
        raise RuntimeError("D2 per-cluster Monte Carlo exceeded iteration limit")

    return formed


class MacromolecularComplexationProcess(Process):
    """Real D.2 process: complexation from free subunit pools."""

    name = "karr_macromolecular_complexation"
    defaults: dict[str, Any] = {
        "fixture_path": _DEFAULT_FIXTURE_PATH,
        "rng_seed": 0,
        "rng": None,
        "time_step": 1.0,
        "rate_constant": 0.05,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        explicit_rng = parameters.get("rng") if parameters is not None else None
        super().__init__(parameters)
        fixture = _load_fixture(self.parameters["fixture_path"])

        self.substrate_wids: list[str] = fixture["substrate_wids"]
        self.enzyme_wids: list[str] = fixture["enzyme_wids"]
        self.complex_wids: list[str] = fixture["complex_wids"]
        self.complex_composition: np.ndarray = fixture["complex_composition"]
        self.substrates2net: np.ndarray = fixture["substrates2net"]
        self.complexes2net: np.ndarray = fixture["complexes2net"]
        self.networks: list[np.ndarray] = fixture["networks"]
        self.complex_compartments: tuple[str, ...] = fixture["complex_compartments"]
        self.substrate_compartments: tuple[str, ...] = fixture["substrate_compartments"]
        self.substrate_kinds: tuple[str, ...] = fixture["substrate_kinds"]
        self.substrate_molecular_weights: np.ndarray = fixture["substrate_molecular_weights"]

        self._migrated_wids: frozenset[str] = frozenset(MIGRATED_WIDS)
        self._non_migrated_monomer_wids: tuple[str, ...] = tuple(
            wid
            for wid, kind in zip(self.substrate_wids, self.substrate_kinds, strict=True)
            if kind == "monomer" and wid not in self._migrated_wids
        )
        self._migrated_monomer_wids: tuple[str, ...] = tuple(
            wid
            for wid, kind in zip(self.substrate_wids, self.substrate_kinds, strict=True)
            if kind == "monomer" and wid in self._migrated_wids
        )
        self._rna_substrate_wids: tuple[str, ...] = tuple(
            wid
            for wid, kind in zip(self.substrate_wids, self.substrate_kinds, strict=True)
            if kind == "rna"
        )

        if explicit_rng is None:
            explicit_rng = self.parameters.get("rng")
        if explicit_rng is not None:
            if not isinstance(explicit_rng, np.random.Generator):
                raise TypeError(
                    "parameters['rng'] must be a numpy.random.Generator, "
                    f"got {type(explicit_rng).__name__}"
                )
            self._rng: np.random.Generator = explicit_rng
        else:
            self._rng = np.random.default_rng(self.parameters["rng_seed"])

    def ports_schema(self) -> dict[str, Any]:
        mature_authority_schema = compartment_counts_schema(MIGRATED_WIDS)["mature"]
        return {
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.substrate_wids
            },
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._non_migrated_monomer_wids
                },
                "compartment_counts": {
                    "mature": {
                        wid: mature_authority_schema[wid]
                        for wid in self._migrated_monomer_wids
                    }
                },
            },
            "rna": {
                "modified_counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self._rna_substrate_wids
                }
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                    for wid in self.complex_wids
                },
                "compartment_counts": {
                    wid: {
                        comp: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                        for comp in COMPARTMENTS
                    }
                    for wid in self.complex_wids
                },
            },
            "complexs": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.complex_wids
            },
            "enzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "boundEnzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "requests": {
                self.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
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

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep
        allocated_state = states.get("substrates_allocated", {}).get(self.name, {})

        sub_counts = np.array(
            [float(allocated_state.get(wid, 0.0)) for wid in self.substrate_wids],
            dtype=np.float64,
        )
        sub_counts = np.floor(np.clip(sub_counts, a_min=0.0, a_max=None)).astype(np.int64)
        if not np.any(sub_counts > 0):
            return {
                "substrates": {},
                "complex": {"counts": {}, "compartment_counts": {}},
            }

        new_complexes = np.zeros(len(self.complex_wids), dtype=np.int64)

        for cluster_idx, _ in enumerate(self.networks, start=1):
            sub_indices = np.flatnonzero(self.substrates2net == cluster_idx)
            cpx_indices = np.flatnonzero(self.complexes2net == cluster_idx)
            if cpx_indices.size == 0:
                continue

            stoich = self.complex_composition[np.ix_(sub_indices, cpx_indices)]
            sub_avail = sub_counts[sub_indices].copy()
            if cluster_idx == 1:
                if np.any(np.sum(stoich > 0, axis=1) > 1):
                    raise ValueError(
                        "Cluster 1 stoichiometry violates network-1 disjointness "
                        "(substrate overlap across multiple cluster-1 complexes)"
                    )
                in_cluster = _closed_form_bounds(sub_avail, stoich)
                if np.any((stoich @ in_cluster) > sub_avail):
                    raise ValueError(
                        "Cluster 1 closed-form bounds overconsumed available substrates; "
                        "network 1 must be strictly disjoint"
                    )
            else:
                in_cluster = _per_cluster_mc(
                    sub_avail, stoich, self._rng, self.parameters["rate_constant"]
                )

            consumed = stoich @ in_cluster
            sub_counts[sub_indices] -= consumed
            new_complexes[cpx_indices] = in_cluster

        delta_substrates = -(self.complex_composition @ new_complexes)

        flat_protein_delta: dict[str, float] = {}
        migrated_mature_delta: dict[str, dict[str, float]] = {}
        rna_modified_delta: dict[str, float] = {}
        for idx, wid in enumerate(self.substrate_wids):
            delta = int(delta_substrates[idx])
            if delta == 0:
                continue
            kind = self.substrate_kinds[idx]
            if kind == "rna":
                rna_modified_delta[wid] = float(delta)
            elif wid in self._migrated_wids:
                comp = self.substrate_compartments[idx]
                migrated_mature_delta[wid] = {comp: float(delta)}
            else:
                flat_protein_delta[wid] = float(delta)

        complex_counts_delta = {
            wid: float(new_complexes[idx])
            for idx, wid in enumerate(self.complex_wids)
            if new_complexes[idx] > 0
        }
        complex_compartment_delta = {
            wid: {self.complex_compartments[idx]: float(new_complexes[idx])}
            for idx, wid in enumerate(self.complex_wids)
            if new_complexes[idx] > 0
        }

        update: dict[str, Any] = {
            "substrates": {
                wid: float(delta_substrates[idx])
                for idx, wid in enumerate(self.substrate_wids)
                if delta_substrates[idx] != 0
            },
            "complex": {
                "counts": complex_counts_delta,
                "compartment_counts": complex_compartment_delta,
            },
        }
        protein_update: dict[str, Any] = {}
        if flat_protein_delta:
            protein_update["counts"] = flat_protein_delta
        if migrated_mature_delta:
            protein_update["compartment_counts"] = {"mature": migrated_mature_delta}
        if protein_update:
            update["protein"] = protein_update
        if rna_modified_delta:
            update["rna"] = {"modified_counts": rna_modified_delta}
        return update


__all__ = [
    "MacromolecularComplexationProcess",
    "_closed_form_bounds",
    "_load_fixture",
    "_per_cluster_mc",
]
