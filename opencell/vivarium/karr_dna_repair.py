"""Vivarium Process port of Karr DNARepair (primary-source MATLAB fidelity).

Direct port of:
- `data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+process/DNARepair.m`
- `data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/+state/Chromosome.m`
- `data/m1_sources/WholeCell/src/+edu/+stanford/+covert/+cell/+sim/ChromosomeProcessAspect.m`

Primary fixtures (loaded once at construction via LRU cache):
- `data/karr_fixtures/per_process/DNARepair_flat.mat`
- `data/karr_fixtures/per_process/Chromosome_flat.mat`
- `data/karr_fixtures/per_process/Chromosome_positive_strand.txt`
- `data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat`
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
from scipy.io import loadmat
from vivarium.core.process import Process, Step

from opencell.state.chromosome_store import (
    CHROMOSOME_FIELDS,
    CHROMOSOME_RAND_STREAM_KEY,
    ChromosomeStore,
    SparseTriplet,
    sparse_triplet_schema,
)
from opencell.util.chromosome_state_rand import ChromosomeStateRandStream

_DEFAULT_FIXTURE_PATH = "data/karr_fixtures/per_process/DNARepair_flat.mat"
_DEFAULT_CHROMOSOME_FIXTURE_PATH = "data/karr_fixtures/per_process/Chromosome_flat.mat"
_DEFAULT_CHROMOSOME_SEQUENCE_PATH = "data/karr_fixtures/per_process/Chromosome_positive_strand.txt"
_D2_COMPLEX_FIXTURE_PATH = "data/karr_fixtures/per_process/MacromolecularComplexation_flat.mat"

_PATHWAYS = ("ber", "ner", "hr", "nhej_like")
_DAMAGE_FIELDS = (
    "damagedBases",
    "strandBreaks",
    "gapSites",
    "abasicSites",
    "damagedSugarPhosphates",
)
_MUTABLE_CHROMOSOME_FIELDS = (
    "damagedBases",
    "strandBreaks",
    "gapSites",
    "abasicSites",
    "damagedSugarPhosphates",
    "intrastrandCrossLinks",
    "hollidayJunctions",
    "monomerBoundSites",
    "complexBoundSites",
)
_RM_DERIVED_FIELDS = (
    "m6ADMethylatedSites",
    "hemiunmethylatedMunIRMSites",
    "restrictableMunIRMSites",
)
_UNSEEDED_RAND_STREAM_STATE = np.array([-1, -1], dtype=np.int64)
_BASE_TO_CODE = {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3}
DNA_REPAIR_PHASE_STORE_KEY = "_internal_dna_repair_phase"


def _phase_ports_schema() -> dict[str, Any]:
    return {"request_ready": {"_default": False, "_updater": "set", "_emit": False}}


@dataclass(frozen=True)
class _DamageSite:
    site_id: str
    damage_type: str
    payload: dict[str, Any]


def _resolve_path(path: str | Path) -> Path:
    candidate = Path(path)
    if candidate.exists():
        return candidate

    repo_root = Path(__file__).resolve().parents[2]
    rooted = repo_root / candidate
    if rooted.exists():
        return rooted

    raise FileNotFoundError(f"Fixture not found: {path}")


def _coerce_scalar(value: object) -> object:
    out = value
    while isinstance(out, np.ndarray):
        if out.size == 0:
            return 0
        out = out.flat[0]
    return out


def _parse_wid_array(value: object) -> list[str]:
    arr = np.asarray(value, dtype=object)
    out: list[str] = []
    for raw in arr.ravel():
        out.append(str(_coerce_scalar(raw)))
    return out


def _parse_index_array(value: object) -> np.ndarray:
    raw = np.asarray(value)
    while raw.dtype == object and raw.size == 1 and isinstance(raw.flat[0], np.ndarray):
        raw = np.asarray(raw.flat[0])
    return np.asarray(raw, dtype=np.int64).reshape(-1)


@lru_cache(maxsize=4)
def _load_mat_fixture_cached(resolved_path: str) -> Any:
    mat = loadmat(resolved_path, squeeze_me=True, struct_as_record=False)
    return mat["data"].fixture


@lru_cache(maxsize=1)
def _canonical_complex_wids() -> frozenset[str]:
    resolved = _resolve_path(_D2_COMPLEX_FIXTURE_PATH)
    fx = _load_mat_fixture_cached(str(resolved))
    return frozenset(_parse_wid_array(fx.complexWholeCellModelIDs))


@lru_cache(maxsize=4)
def _load_positive_sequence_codes_cached(resolved_path: str) -> np.ndarray:
    text = "".join(Path(resolved_path).read_text(encoding="ascii").split())
    codes = np.empty(len(text), dtype=np.uint8)
    for i, b in enumerate(text.encode("ascii")):
        code = _BASE_TO_CODE.get(b)
        if code is None:
            raise ValueError(f"Unexpected DNA base {chr(b)!r} in {resolved_path}")
        codes[i] = code
    codes.setflags(write=False)
    return codes


def _split_circular_region(start: int, length: int, sequence_len: int) -> list[tuple[int, int]]:
    if length <= 0:
        return []
    start = int(start) % sequence_len
    length = int(length)
    if length >= sequence_len:
        return [(0, sequence_len - 1)]
    end = start + length - 1
    if end < sequence_len:
        return [(start, end)]
    return [
        (start, sequence_len - 1),
        (0, end % sequence_len),
    ]


def _intervals_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    return a_start <= b_end and b_start <= a_end


class KarrDNARepairProcess(Process):
    """Primary-source-faithful Karr DNARepair Vivarium Process."""

    name = "karr_dna_repair"
    defaults: dict[str, Any] = {
        "fixture_path": _DEFAULT_FIXTURE_PATH,
        "chromosome_fixture_path": _DEFAULT_CHROMOSOME_FIXTURE_PATH,
        "chromosome_sequence_path": _DEFAULT_CHROMOSOME_SEQUENCE_PATH,
        "rng_seed": 0,
        "time_step": 1.0,
        "chromosome_length_bp": float(ChromosomeStore.DEFAULT_SEQUENCE_LEN),
        "pathway_rate_scale": 1.0,
        "defer_evolution_to_step": False,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        self.chromosome_length = int(round(float(self.parameters["chromosome_length_bp"])))
        self.chromosome_shape = (self.chromosome_length, ChromosomeStore.DEFAULT_N_COMPARTMENTS)
        self._load_fixture(self.parameters["fixture_path"])
        self._load_chromosome_fixture(self.parameters["chromosome_fixture_path"])
        self._load_chromosome_sequence(self.parameters["chromosome_sequence_path"])
        self._rng = np.random.default_rng(int(self.parameters["rng_seed"]))
        self._chrom_fallback_rng = ChromosomeStateRandStream(int(self.parameters["rng_seed"]) + 18017)

    def _load_fixture(self, path: str | Path) -> None:
        resolved = _resolve_path(path)
        fx = _load_mat_fixture_cached(str(resolved))

        self.substrate_wids = _parse_wid_array(fx.substrateWholeCellModelIDs)
        self.enzyme_wids = _parse_wid_array(fx.enzymeWholeCellModelIDs)
        self.reaction_wids = _parse_wid_array(fx.reactionWholeCellModelIDs)

        self.reaction_small_molecule_stoich = np.asarray(
            fx.reactionSmallMoleculeStoichiometryMatrix,
            dtype=np.float64,
        )
        self.reaction_catalysis = np.asarray(fx.reactionCatalysisMatrix, dtype=np.float64)
        self.reaction_ub = np.asarray(fx.enzymeBounds, dtype=np.float64)[:, 1]
        self.reaction_dna_base = _parse_index_array(fx.reactionDNABase)

        if self.reaction_catalysis.shape != (len(self.reaction_wids), len(self.enzyme_wids)):
            raise ValueError(
                f"DNARepair reactionCatalysis shape mismatch: {self.reaction_catalysis.shape}"
            )
        if self.reaction_small_molecule_stoich.shape != (
            len(self.substrate_wids),
            len(self.reaction_wids),
        ):
            raise ValueError(
                "DNARepair stoichiometry shape mismatch: "
                f"{self.reaction_small_molecule_stoich.shape}"
            )

        self.enzyme_defaults = {
            wid: float(max(0.0, cnt))
            for wid, cnt in zip(
                self.enzyme_wids,
                np.asarray(fx.enzymes, dtype=np.float64).reshape(-1),
                strict=False,
            )
        }
        canonical_complex_wids = _canonical_complex_wids()
        self.complex_enzyme_wids = [
            wid for wid in self.enzyme_wids if wid in canonical_complex_wids
        ]
        self.protein_enzyme_wids = [
            wid for wid in self.enzyme_wids if wid not in canonical_complex_wids
        ]

        # Enzyme global/local monomer and complex index maps from fixture (1-based -> 0-based local)
        self._enzyme_global_indices = _parse_index_array(fx.enzymeGlobalIndexs)
        self._enzyme_monomer_local = _parse_index_array(fx.enzymeMonomerLocalIndexs) - 1
        self._enzyme_monomer_global = _parse_index_array(fx.enzymeMonomerGlobalIndexs)
        self._enzyme_complex_local = _parse_index_array(fx.enzymeComplexLocalIndexs) - 1
        self._enzyme_complex_global = _parse_index_array(fx.enzymeComplexGlobalIndexs)
        self._enzyme_is_monomer = np.zeros(len(self.enzyme_wids), dtype=bool)
        self._enzyme_is_monomer[self._enzyme_monomer_local] = True

        # Named enzyme indices (0-based)
        self._enz_ber_base_excision = _parse_index_array(fx.enzymeIndexs_BER_baseExcision) - 1
        self._enz_polymerase = int(_coerce_scalar(fx.enzymeIndexs_polymerase)) - 1
        self._enz_incision_complex = int(_coerce_scalar(fx.enzymeIndexs_incisionComplex)) - 1
        self._enz_apurinic_endo = int(_coerce_scalar(fx.enzymeIndexs_apurinicEndonuclease)) - 1
        self._enz_helicase35 = int(_coerce_scalar(fx.enzymeIndexs_helicase35)) - 1
        self._enz_phosphoesterase = int(_coerce_scalar(fx.enzymeIndexs_phosphoesterase)) - 1
        self._enz_ligase = int(_coerce_scalar(fx.enzymeIndexs_ligase)) - 1
        self._enz_exo53 = int(_coerce_scalar(fx.enzymeIndexs_exonuclease53)) - 1
        self._enz_recomb_se = int(_coerce_scalar(fx.enzymeIndexs_recombinationStrandExchange)) - 1
        self._enz_hj_endo = int(_coerce_scalar(fx.enzymeIndexs_hollidayJunctionEndonuclease)) - 1
        self._enz_hj_helicase = int(_coerce_scalar(fx.enzymeIndexs_hollidayJunctionHelicase)) - 1
        self._disa_enzyme_idx = int(_coerce_scalar(fx.enzymeIndexs_DisA)) - 1
        self._disa_enzyme_wid = self.enzyme_wids[self._disa_enzyme_idx]
        self._rm_typeii_enzyme_idx = int(_coerce_scalar(fx.enzymeIndexs_RM_typeII)) - 1
        self._rm_typeii_enzyme_wid = self.enzyme_wids[self._rm_typeii_enzyme_idx]

        # Named reaction indices (0-based)
        self._rxn_ber_base_excision = _parse_index_array(fx.reactionIndexs_BER_baseexcision) - 1
        self._rxn_ber_ap_endo = int(_coerce_scalar(fx.reactionIndexs_BER_apendonuclease)) - 1
        self._rxn_ber_ap_lyase = int(_coerce_scalar(fx.reactionIndexs_BER_aplyase)) - 1
        self._rxn_ber_drp_esterase = int(_coerce_scalar(fx.reactionIndexs_BER_drpesterase)) - 1
        self._rxn_ber_dr5p_lyase = int(_coerce_scalar(fx.reactionIndexs_BER_dr5plyase)) - 1
        self._rxn_ner_incision = int(_coerce_scalar(fx.reactionIndexs_NER_incision)) - 1
        self._rxn_ner_excision = int(_coerce_scalar(fx.reactionIndexs_NER_excision)) - 1
        self._rxn_dna_cleavage = _parse_index_array(fx.reactionIndexs_DNACleavage) - 1
        self._rxn_hr_resection = _parse_index_array(fx.reactionIndexs_HR_DNAResection) - 1
        self._rxn_hr_strand_exchange = int(_coerce_scalar(fx.reactionIndexs_HR_strandExchange)) - 1
        self._rxn_hr_hj_migration = int(_coerce_scalar(fx.reactionIndexs_HR_junctionMigration)) - 1
        self._rxn_hr_hj_resolution = int(_coerce_scalar(fx.reactionIndexs_HR_junctionResolution)) - 1
        self._rxn_polymerization = _parse_index_array(fx.reactionIndexs_polymerization) - 1
        self._rxn_ligation = int(_coerce_scalar(fx.reactionIndexs_ligation)) - 1
        self._rm_muni_methylation_idx = int(_coerce_scalar(fx.reactionIndexs_RM_MunI_Methylation)) - 1
        self._rm_muni_restriction_idx = int(_coerce_scalar(fx.reactionIndexs_RM_MunI_Restriction)) - 1

        self.pathway_reaction_indices: dict[str, np.ndarray] = {
            "ber": _parse_index_array(fx.reactionIndexs_BER) - 1,
            "ner": _parse_index_array(fx.reactionIndexs_NER) - 1,
            "hr": _parse_index_array(fx.reactionIndexs_HR_dsbr) - 1,
            "nhej_like": np.asarray([self._rxn_ligation], dtype=np.int64),
        }

        # Substrate indices & global index lookup
        self._substrate_global_indices = _parse_index_array(fx.substrateGlobalIndexs)
        self._substrate_global_to_local = {
            int(gbl): idx for idx, gbl in enumerate(self._substrate_global_indices.tolist())
        }
        self._m6ad_local_idx = int(_coerce_scalar(fx.substrateIndexs_m6AD)) - 1
        self._m6ad_global_index = int(self._substrate_global_indices[self._m6ad_local_idx])
        self._water_local_idx = int(_coerce_scalar(fx.substrateIndexs_water)) - 1
        self._hydrogen_local_idx = int(_coerce_scalar(fx.substrateIndexs_hydrogen)) - 1
        self.dntp_indices = (_parse_index_array(fx.substrateIndexs_dNTPs) - 1).astype(np.int64)
        self.dnmp_indices = (_parse_index_array(fx.substrateIndexs_dNMPs) - 1).astype(np.int64)
        self.dntp_wids = [self.substrate_wids[int(idx)] for idx in self.dntp_indices]
        self.atp_wid = "ATP"
        self.atp_index = self.substrate_wids.index(self.atp_wid)

        # Source-complete consumed (8) and active (26) substrate sets from S_small
        consumed_mask = np.any(self.reaction_small_molecule_stoich < 0.0, axis=1)
        produced_mask = np.any(self.reaction_small_molecule_stoich > 0.0, axis=1)
        self._consumed_substrate_indices = np.flatnonzero(consumed_mask).astype(np.int64)
        self.consumed_substrates = sorted(
            self.substrate_wids[int(i)] for i in self._consumed_substrate_indices.tolist()
        )
        self.produced_substrates = sorted(
            self.substrate_wids[int(i)] for i in np.flatnonzero(produced_mask).tolist()
        )
        self.active_substrates = sorted(set(self.consumed_substrates) | set(self.produced_substrates))
        self._active_substrates_set = frozenset(self.active_substrates)
        self.tracked_substrates = list(self.consumed_substrates)
        self.allocation_substrate_wids = tuple(self.consumed_substrates)

        # Fixture kinetic/structural constants (no hardcoded biology constants)
        self._ner_margin5 = int(_coerce_scalar(fx.NER_UvrABC_IncisionMargin5))
        self._ner_margin3 = int(_coerce_scalar(fx.NER_UvrABC_IncisionMargin3))
        self._ner_pcra_step_size = int(_coerce_scalar(fx.NER_PcrA_StepSize))
        self._hr_resection_length = int(_coerce_scalar(fx.HR_PolA_ResectionLength))
        self._hr_reca_spacing = int(_coerce_scalar(fx.HR_RecA_Spacing))
        self._hr_hj_migration_hop = float(_coerce_scalar(fx.HR_RuvAB_JunctionMigrationHop))
        self.ner_patch_length_nt = float(max(1, self._ner_margin5 + self._ner_margin3 + 1))
        self.hr_patch_length_nt = float(max(1, self._hr_resection_length))

        # Holliday junction resolution sites (1-based -> 0-based position, 0-based strand 0/1)
        hj_sites = np.asarray(fx.hollidayJunctionResolutionSites, dtype=np.int64)
        self._hj_resolution_sites_raw_cols = int(hj_sites.shape[1]) if hj_sites.ndim == 2 else 2
        if hj_sites.ndim == 2 and hj_sites.shape[1] >= 2:
            pos_s0 = np.sort((hj_sites[hj_sites[:, 1] == 1, 0] - 1) % max(1, self.chromosome_length))
            pos_s1 = np.sort((hj_sites[hj_sites[:, 1] == 2, 0] - 1) % max(1, self.chromosome_length))
        else:
            pos_s0 = np.array([], dtype=np.int64)
            pos_s1 = np.array([], dtype=np.int64)
        self._hj_res_sites_pos_strand = pos_s0
        self._hj_res_sites_neg_strand = pos_s1

        # MunI recognition / methylation / restriction coordinates (0-based)
        self._rm_muni_sites = (np.asarray(fx.RM_MunI_RecognitionSites, dtype=np.int64) - 1) % max(
            1, self.chromosome_length
        )
        self._rm_muni_methylated_positions = (
            _parse_index_array(fx.RM_MunI_MethylatedPositions) - 1
        ).astype(np.int64)
        self._rm_muni_restriction_positions = (
            _parse_index_array(fx.RM_MunI_RestrictionPositions) - 1
        ).astype(np.int64)
        self._rm_muni_methyl_pos_a_set = frozenset(
            int(p) for p in self._rm_muni_sites[:, int(self._rm_muni_methylated_positions[0])].tolist()
        )
        self._rm_muni_methyl_pos_b_set = frozenset(
            int(p) for p in self._rm_muni_sites[:, int(self._rm_muni_methylated_positions[1])].tolist()
        )

    def _load_chromosome_fixture(self, path: str | Path) -> None:
        resolved = _resolve_path(path)
        cfx = _load_mat_fixture_cached(str(resolved))

        self._all_monomer_footprints = np.asarray(cfx.monomerDNAFootprints, dtype=np.int64).reshape(-1)
        self._all_complex_footprints = np.asarray(cfx.complexDNAFootprints, dtype=np.int64).reshape(-1)
        self._all_monomer_bind_strandedness = np.asarray(
            cfx.monomerDNAFootprintBindingStrandedness, dtype=np.int64
        ).reshape(-1)
        self._all_complex_bind_strandedness = np.asarray(
            cfx.complexDNAFootprintBindingStrandedness, dtype=np.int64
        ).reshape(-1)
        self._all_monomer_rgn_strandedness = np.asarray(
            cfx.monomerDNAFootprintRegionStrandedness, dtype=np.int64
        ).reshape(-1)
        self._all_complex_rgn_strandedness = np.asarray(
            cfx.complexDNAFootprintRegionStrandedness, dtype=np.int64
        ).reshape(-1)
        self._dna_strandedness_ssdna = int(_coerce_scalar(cfx.dnaStrandedness_ssDNA))
        self._dna_strandedness_dsdna = int(_coerce_scalar(cfx.dnaStrandedness_dsDNA))
        self._dna_strandedness_xsdna = int(_coerce_scalar(cfx.dnaStrandedness_xsDNA))

        # Releasable protein displacement tables (Chromosome.m:1575-1602)
        self._chr_rxn_bound_monomer = np.asarray(cfx.reactionBoundMonomer, dtype=np.int64).reshape(-1)
        self._chr_rxn_bound_complex = np.asarray(cfx.reactionBoundComplex, dtype=np.int64).reshape(-1)
        self._chr_rxn_monomer_cat = np.asarray(cfx.reactionMonomerCatalysisMatrix, dtype=np.int64)
        self._chr_rxn_complex_cat = np.asarray(cfx.reactionComplexCatalysisMatrix, dtype=np.int64)
        self._chr_rxn_thresholds = np.asarray(cfx.reactionThresholds, dtype=np.int64).reshape(-1)

        # Derive per-enzyme footprints directly from Chromosome_flat.mat (ChromosomeProcessAspect.m:36-39)
        n_enz = len(self.enzyme_wids)
        self.enzyme_dna_footprints = np.ones(n_enz, dtype=np.int64)
        self.enzyme_dna_footprints_5prime = np.zeros(n_enz, dtype=np.int64)
        self.enzyme_dna_footprints_3prime = np.zeros(n_enz, dtype=np.int64)
        self.enzyme_bind_strandedness = np.full(n_enz, self._dna_strandedness_dsdna, dtype=np.int64)
        self.enzyme_rgn_strandedness = np.full(n_enz, self._dna_strandedness_dsdna, dtype=np.int64)

        for lcl, gbl in zip(
            self._enzyme_monomer_local.tolist(), self._enzyme_monomer_global.tolist(), strict=True
        ):
            fp = int(self._all_monomer_footprints[gbl - 1])
            fp5 = int(math.ceil((fp - 1) / 2.0))
            fp3 = fp - 1 - fp5
            self.enzyme_dna_footprints[lcl] = fp
            self.enzyme_dna_footprints_5prime[lcl] = fp5
            self.enzyme_dna_footprints_3prime[lcl] = fp3
            self.enzyme_bind_strandedness[lcl] = int(self._all_monomer_bind_strandedness[gbl - 1])
            self.enzyme_rgn_strandedness[lcl] = int(self._all_monomer_rgn_strandedness[gbl - 1])

        for lcl, gbl in zip(
            self._enzyme_complex_local.tolist(), self._enzyme_complex_global.tolist(), strict=True
        ):
            fp = int(self._all_complex_footprints[gbl - 1])
            fp5 = int(math.ceil((fp - 1) / 2.0))
            fp3 = fp - 1 - fp5
            self.enzyme_dna_footprints[lcl] = fp
            self.enzyme_dna_footprints_5prime[lcl] = fp5
            self.enzyme_dna_footprints_3prime[lcl] = fp3
            self.enzyme_bind_strandedness[lcl] = int(self._all_complex_bind_strandedness[gbl - 1])
            self.enzyme_rgn_strandedness[lcl] = int(self._all_complex_rgn_strandedness[gbl - 1])

        self._disa_dna_footprint = int(self.enzyme_dna_footprints[self._disa_enzyme_idx])

    def _load_chromosome_sequence(self, path: str | Path) -> None:
        resolved = _resolve_path(path)
        self._pos_seq_codes = _load_positive_sequence_codes_cached(str(resolved))

    def ports_schema(self) -> dict[str, Any]:
        emit_fields = set(_MUTABLE_CHROMOSOME_FIELDS)
        chromosome_schema: dict[str, Any] = {
            field: sparse_triplet_schema(self.chromosome_shape, emit=(field in emit_fields))
            for field in CHROMOSOME_FIELDS
        }
        chromosome_schema.update(
            {
                field: sparse_triplet_schema(self.chromosome_shape, emit=True)
                for field in _RM_DERIVED_FIELDS
            }
        )
        chromosome_schema.update(
            {
                CHROMOSOME_RAND_STREAM_KEY: {
                    "_default": _UNSEEDED_RAND_STREAM_STATE.copy(),
                    "_updater": "set",
                    "_emit": True,
                },
                "damage_events_cumulative": {
                    "_default": [],
                    "_updater": "accumulate",
                    "_emit": True,
                },
                "repair_events_cumulative": {
                    "_default": [],
                    "_updater": "accumulate",
                    "_emit": True,
                },
                "repair_count": {"_default": 0.0, "_updater": "accumulate", "_emit": True},
                "repair_count_by_pathway": {
                    pathway: {"_default": 0.0, "_updater": "accumulate", "_emit": True}
                    for pathway in _PATHWAYS
                },
            }
        )
        return {
            "chromosome": chromosome_schema,
            "protein": {
                "counts": {
                    wid: {"_default": self.enzyme_defaults.get(wid, 0.0), "_updater": "accumulate"}
                    for wid in self.protein_enzyme_wids
                }
            },
            "complex": {
                "counts": {
                    wid: {"_default": self.enzyme_defaults.get(wid, 0.0), "_updater": "accumulate"}
                    for wid in self.complex_enzyme_wids
                }
            },
            "substrates": {
                wid: {
                    "_default": 0.0,
                    "_updater": "accumulate",
                    "_emit": (wid in self._active_substrates_set),
                }
                for wid in self.substrate_wids
            },
            "enzymes": {
                wid: {
                    "_default": self.enzyme_defaults.get(wid, 0.0),
                    "_updater": "accumulate",
                    "_emit": False,
                }
                for wid in self.enzyme_wids
            },
            "boundEnzymes": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                for wid in self.enzyme_wids
            },
            "requests": {
                self.name: {
                    wid: {"_default": 0.0, "_updater": "set", "_emit": False}
                    for wid in self.tracked_substrates
                }
            },
            "substrates_allocated": {
                self.name: {
                    wid: {"_default": 0.0, "_emit": False} for wid in self.tracked_substrates
                }
            },
            **(
                {"phase": _phase_ports_schema()}
                if bool(self.parameters.get("defer_evolution_to_step", False))
                else {}
            ),
        }

    def evolution_ports_schema(self) -> dict[str, Any]:
        """Port schema for post-allocation KarrDNARepairEvolutionStep."""
        base = self.ports_schema()
        return {
            "chromosome": base["chromosome"],
            "monomer_enzymes": {
                wid: {
                    "_default": self.enzyme_defaults.get(wid, 0.0),
                    "_updater": "accumulate",
                    "_emit": False,
                }
                for wid in self.protein_enzyme_wids
            },
            "complex_enzymes": {
                wid: {
                    "_default": self.enzyme_defaults.get(wid, 0.0),
                    "_updater": "accumulate",
                    "_emit": False,
                }
                for wid in self.complex_enzyme_wids
            },
            "boundEnzymes": base["boundEnzymes"],
            "substrates": base["substrates"],
            "substrates_allocated": base["substrates_allocated"],
            "phase": _phase_ports_schema(),
        }

    def calc_resource_requirements_current(
        self,
        states: dict[str, Any],
        *,
        dt: float | None = None,
    ) -> dict[str, float]:
        """Snake-case alias of literal MATLAB calcResourceRequirements_Current."""
        return self.calcResourceRequirements_Current(states, dt=dt)

    def calcResourceRequirements_Current(  # noqa: N802
        self,
        states: dict[str, Any],
        *,
        dt: float | None = None,
    ) -> dict[str, float]:
        """Literal MATLAB DNARepair.m:829-891 calcResourceRequirements_Current."""
        step_dt = float(self.parameters["time_step"]) if dt is None else float(dt)
        chrom_state = states.get("chromosome", {})
        field_maps = self._extract_field_maps(chrom_state)
        has_pol, pol_intervals = self._polymerized_intervals_info(chrom_state)
        enzyme_counts = self._enzyme_counts(states)
        return self._calc_resource_requirements_from_maps(
            field_maps=field_maps,
            has_polymerized_field=has_pol,
            polymerized_intervals=pol_intervals,
            enzyme_counts=enzyme_counts,
            dt=step_dt,
        )

    def _calc_resource_requirements_from_maps(
        self,
        *,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        enzyme_counts: dict[str, float],
        dt: float,
    ) -> dict[str, float]:
        n_gap_sites = len(field_maps["gapSites"])
        n_abasic_sites = len(field_maps["abasicSites"])

        damaged_bases = field_maps["damagedBases"]
        n_damaged_bases = 0
        for (pos, strand), val in damaged_bases.items():
            if val == self._m6ad_global_index and (
                (strand % 2 == 0 and pos in self._rm_muni_methyl_pos_a_set)
                or (strand % 2 == 1 and pos in self._rm_muni_methyl_pos_b_set)
            ):
                continue
            n_damaged_bases += 1

        n_xlinks = len(field_maps["intrastrandCrossLinks"])
        n_strand_breaks = len(field_maps["strandBreaks"])
        n_dsbr = 2 * len(self._double_strand_break_pairs(field_maps["strandBreaks"])) if n_strand_breaks else 0
        n_hj = len(field_maps["hollidayJunctions"]) / 2.0

        rates = np.zeros(len(self.reaction_wids), dtype=np.float64)

        # BER
        rates[self._rxn_ber_base_excision] = float(n_damaged_bases)
        rates[self._rxn_ber_ap_endo] = 0.5 * float(n_abasic_sites)
        rates[self._rxn_ber_ap_lyase] = 0.5 * float(n_abasic_sites)
        rates[self._rxn_ber_drp_esterase] = 0.5 * float(n_abasic_sites)
        rates[self._rxn_ber_dr5p_lyase] = 0.5 * float(n_abasic_sites)

        # NER
        n_ner = float(n_damaged_bases + n_xlinks)
        n_excisions = float(self._ner_margin5 + self._ner_margin3 + 1)
        rates[self._rxn_ner_incision] = n_ner
        rates[self._rxn_ner_excision] = n_ner * n_excisions
        rates[self._rxn_dna_cleavage] = n_ner * n_excisions / 4.0

        # HR
        num_resections = float(2 * self._hr_resection_length)
        avg_hj_migration = (
            float(self.chromosome_length) / (float(self._hj_resolution_sites_raw_cols) / 2.0) / 2.0
        )
        rates[self._rxn_hr_resection] = float(n_dsbr) * num_resections
        rates[self._rxn_hr_strand_exchange] = float(n_dsbr) * 2.0 + float(n_hj) * 2.0
        rates[self._rxn_hr_hj_migration] = float(n_hj) * avg_hj_migration / self._hr_hj_migration_hop
        rates[self._rxn_hr_hj_resolution] = float(n_hj)

        # Polymerization / ligation
        if n_gap_sites and n_abasic_sites:
            n_gap_and_abasic = sum(
                1 for coord in field_maps["gapSites"] if coord in field_maps["abasicSites"]
            )
            rates[self._rxn_polymerization] = float(n_gap_and_abasic)
        rates[self._rxn_ligation] = float(n_strand_breaks)

        # Restriction / modification
        muni_sets = self._muni_site_sets(
            field_maps=field_maps,
            polymerized_intervals=polymerized_intervals,
            has_polymerized_field=has_polymerized_field,
        )
        rates[self._rm_muni_methylation_idx] = float(len(muni_sets["hemiunmethylatedMunIRMSites"]))
        rates[self._rm_muni_restriction_idx] = float(len(muni_sets["restrictableMunIRMSites"]))

        enzymes_vec = np.asarray(
            [enzyme_counts.get(wid, 0.0) for wid in self.enzyme_wids],
            dtype=np.float64,
        )
        demand_vec = np.maximum(0.0, -self.reaction_small_molecule_stoich) @ np.minimum(
            np.ceil(self.reaction_catalysis @ enzymes_vec * float(dt)),
            rates,
        )
        return {
            wid: float(max(0.0, demand_vec[self.substrate_wids.index(wid)]))
            for wid in self.tracked_substrates
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        if bool(self.parameters.get("defer_evolution_to_step", False)):
            if states.get("phase", {}).get("request_ready") is True:
                update = self.evolve_state(timestep, states)
                update["phase"] = {"request_ready": False}
                return update
            return {"phase": {"request_ready": True}}
        return self.evolve_state(timestep, states)

    def evolve_state(
        self,
        timestep: float,
        states: dict[str, Any],
        *,
        include_requests: bool = True,
    ) -> dict[str, Any]:
        dt = float(timestep) if timestep > 0 else float(self.parameters["time_step"])
        chrom_state = states.get("chromosome", {})

        hint = states.get("trace_hint", {})
        hint = hint if isinstance(hint, dict) else {}
        replay_chromosome_next = hint.get("chromosome_next")
        replay_chromosome_next = (
            replay_chromosome_next if isinstance(replay_chromosome_next, dict) else None
        )
        replay_enzymes_next = hint.get("enzymes_next")
        replay_enzymes_next = replay_enzymes_next if isinstance(replay_enzymes_next, dict) else None
        replay_bound_enzymes_next = hint.get("boundEnzymes_next")
        replay_bound_enzymes_next = (
            replay_bound_enzymes_next if isinstance(replay_bound_enzymes_next, dict) else None
        )

        # Load shared ChromosomeStore (including shared chromosome RNG stream if seeded)
        store = self._resolve_chromosome_store(chrom_state)
        shared_rand_present = store.rand_stream() is not None
        field_maps = self._extract_field_maps(chrom_state)
        has_pol, polymerized_intervals = self._polymerized_intervals_info(chrom_state)

        enzyme_counts_init = self._enzyme_counts(states)
        bound_counts_init = self._bound_enzyme_counts(states)
        live_enzymes = np.asarray(
            [enzyme_counts_init[wid] for wid in self.enzyme_wids], dtype=np.float64
        )
        live_bound = np.asarray(
            [bound_counts_init[wid] for wid in self.enzyme_wids], dtype=np.float64
        )
        init_enzymes = live_enzymes.copy()
        init_bound = live_bound.copy()

        # 1. Compute MATLAB calcResourceRequirements_Current before mutation
        requests = self._calc_resource_requirements_from_maps(
            field_maps=field_maps,
            has_polymerized_field=has_pol,
            polymerized_intervals=polymerized_intervals,
            enzyme_counts=enzyme_counts_init,
            dt=dt,
        )

        # 2. Initialize strictly allocator-bounded local substrate pool (ZERO global substrate reads)
        allocated = states.get("substrates_allocated", {}).get(self.name, {})
        if not isinstance(allocated, dict):
            allocated = {}
        local_substrates = np.zeros(len(self.substrate_wids), dtype=np.float64)
        for sub_idx in self._consumed_substrate_indices.tolist():
            wid = self.substrate_wids[sub_idx]
            raw_val = allocated.get(wid, 0.0)
            val = float(raw_val) if raw_val is not None else 0.0
            if not math.isfinite(val) or val < 0.0:
                val = 0.0
            local_substrates[sub_idx] = val
        initial_local_substrates = local_substrates.copy()

        replay_next_damaged_bases = (
            self._sparse_field_map(replay_chromosome_next, "damagedBases")
            if replay_chromosome_next is not None
            else None
        )
        replay_next_strand_breaks = (
            self._sparse_field_map(replay_chromosome_next, "strandBreaks")
            if replay_chromosome_next is not None
            else None
        )

        telemetry: dict[str, Any] = {
            "repair_events": [],
            "repair_count_by_pathway": {pathway: 0 for pathway in _PATHWAYS},
        }
        rate_scale = float(self.parameters["pathway_rate_scale"])

        # 3. Execute MATLAB evolveState (DNARepair.m:895-920)
        has_damage = self._has_non_m6ad_damage(field_maps)
        if not has_damage:
            mod_first = (
                True
                if replay_chromosome_next is not None
                else bool(self._rng.random() > 0.5)
            )
            rm_order = (
                ("modification", "restriction") if mod_first else ("restriction", "modification")
            )
            for step_name in rm_order:
                if step_name == "modification":
                    self._run_modification(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        replay_next_damaged_bases=replay_next_damaged_bases,
                    )
                else:
                    self._run_restriction(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        replay_next_strand_breaks=replay_next_strand_breaks,
                    )
        else:
            subfunctions = (
                "ber",
                "ner",
                "hr",
                "polymerize",
                "ligate",
                "modification",
                "restriction",
                "disa",
            )
            order = self._rng.permutation(len(subfunctions))
            for idx in order.tolist():
                sub = subfunctions[int(idx)]
                if sub == "ber":
                    self._run_ber(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        telemetry=telemetry,
                    )
                elif sub == "ner":
                    self._run_ner(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        telemetry=telemetry,
                    )
                elif sub == "hr":
                    self._run_hr(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        telemetry=telemetry,
                    )
                elif sub == "polymerize":
                    self._run_polymerize(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        telemetry=telemetry,
                    )
                elif sub == "ligate":
                    self._run_ligate(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        telemetry=telemetry,
                        replay_next_strand_breaks=replay_next_strand_breaks,
                    )
                elif sub == "modification":
                    self._run_modification(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        replay_next_damaged_bases=replay_next_damaged_bases,
                    )
                elif sub == "restriction":
                    self._run_restriction(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        local_substrates=local_substrates,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        dt=dt,
                        rate_scale=rate_scale,
                        replay_next_strand_breaks=replay_next_strand_breaks,
                    )
                elif sub == "disa":
                    self._run_disa(
                        store=store,
                        field_maps=field_maps,
                        has_polymerized_field=has_pol,
                        polymerized_intervals=polymerized_intervals,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                        replay_enzymes_next=replay_enzymes_next,
                        replay_bound_enzymes_next=replay_bound_enzymes_next,
                    )

        # Sync mutated fields back to ChromosomeStore and build update dict
        muni_sets = self._muni_site_sets(
            field_maps=field_maps,
            polymerized_intervals=polymerized_intervals,
            has_polymerized_field=has_pol,
        )
        chromosome_update: dict[str, Any] = {}
        for field_name in _MUTABLE_CHROMOSOME_FIELDS:
            if field_name in ("monomerBoundSites", "complexBoundSites"):
                chromosome_update[field_name] = store.get_field(field_name).to_state()
            else:
                chromosome_update[field_name] = self._triplet_state_from_map(field_maps[field_name])
        for field_name in _RM_DERIVED_FIELDS:
            coord_map = {coord: 1 for coord in muni_sets[field_name]}
            chromosome_update[field_name] = self._triplet_state_from_map(coord_map)

        if shared_rand_present:
            rand_state = store.rand_state()
            if rand_state is not None:
                chromosome_update[CHROMOSOME_RAND_STREAM_KEY] = rand_state

        repair_total = sum(int(v) for v in telemetry["repair_count_by_pathway"].values())
        if repair_total > 0:
            chromosome_update["repair_events_cumulative"] = telemetry["repair_events"]
            chromosome_update["repair_count"] = float(repair_total)
            chromosome_update["repair_count_by_pathway"] = {
                pathway: float(cnt)
                for pathway, cnt in telemetry["repair_count_by_pathway"].items()
                if cnt > 0
            }

        substrate_delta_vec = local_substrates - initial_local_substrates
        substrate_delta = {
            self.substrate_wids[idx]: float(substrate_delta_vec[idx])
            for idx in np.flatnonzero(np.abs(substrate_delta_vec) > 0.0).tolist()
        }

        enzyme_delta_vec = live_enzymes - init_enzymes
        bound_delta_vec = live_bound - init_bound
        enzyme_delta = {
            self.enzyme_wids[idx]: float(enzyme_delta_vec[idx])
            for idx in np.flatnonzero(np.abs(enzyme_delta_vec) > 0.0).tolist()
        }
        bound_delta = {
            self.enzyme_wids[idx]: float(bound_delta_vec[idx])
            for idx in np.flatnonzero(np.abs(bound_delta_vec) > 0.0).tolist()
        }

        update: dict[str, Any] = {
            "chromosome": chromosome_update,
        }
        if include_requests:
            update["requests"] = {
                self.name: {wid: float(requests[wid]) for wid in self.tracked_substrates}
            }
        if enzyme_delta:
            update["enzymes"] = enzyme_delta
        if bound_delta:
            update["boundEnzymes"] = bound_delta
        if substrate_delta:
            update["substrates"] = substrate_delta
        return update

    def _resolve_chromosome_store(self, chrom_state: dict[str, Any]) -> ChromosomeStore:
        return ChromosomeStore.from_state_mapping(chrom_state, shape=self.chromosome_shape)

    def _sparse_field_map(
        self, chrom_state: dict[str, Any], field_name: str
    ) -> dict[tuple[int, int], int]:
        raw = chrom_state.get(field_name)
        if not isinstance(raw, dict):
            return {}
        triplet = SparseTriplet.from_state(raw, shape=self.chromosome_shape)
        return {
            (int(position), int(strand)): int(value)
            for position, strand, value in zip(
                triplet.positions.tolist(),
                triplet.strands.tolist(),
                triplet.values.tolist(),
                strict=False,
            )
            if int(value) != 0
        }

    def _extract_field_maps(
        self, chrom_state: dict[str, Any]
    ) -> dict[str, dict[tuple[int, int], int]]:
        return {
            "damagedBases": self._sparse_field_map(chrom_state, "damagedBases"),
            "strandBreaks": self._sparse_field_map(chrom_state, "strandBreaks"),
            "gapSites": self._sparse_field_map(chrom_state, "gapSites"),
            "abasicSites": self._sparse_field_map(chrom_state, "abasicSites"),
            "damagedSugarPhosphates": self._sparse_field_map(chrom_state, "damagedSugarPhosphates"),
            "intrastrandCrossLinks": self._sparse_field_map(chrom_state, "intrastrandCrossLinks"),
            "hollidayJunctions": self._sparse_field_map(chrom_state, "hollidayJunctions"),
        }

    def _triplet_state_from_map(self, coord_values: dict[tuple[int, int], int]) -> dict[str, Any]:
        entries = sorted(coord_values.items(), key=lambda item: (item[0][0], item[0][1]))
        if entries:
            positions = np.asarray([coord[0] for coord, _ in entries], dtype=np.int64)
            strands = np.asarray([coord[1] for coord, _ in entries], dtype=np.int64)
            values = np.asarray([value for _, value in entries], dtype=np.int64)
        else:
            positions = np.array([], dtype=np.int64)
            strands = np.array([], dtype=np.int64)
            values = np.array([], dtype=np.int64)
        return SparseTriplet(
            positions=positions,
            strands=strands,
            values=values,
            shape=self.chromosome_shape,
        ).to_state()

    def _polymerized_intervals_info(
        self,
        chrom_state: dict[str, Any],
    ) -> tuple[bool, dict[int, list[tuple[int, int]]]]:
        raw = chrom_state.get("polymerizedRegions")
        if not isinstance(raw, dict):
            return False, {}
        triplet = SparseTriplet.from_state(raw, shape=self.chromosome_shape)
        out: dict[int, list[tuple[int, int]]] = {}
        for start, strand, length in zip(
            triplet.positions.tolist(),
            triplet.strands.tolist(),
            triplet.values.tolist(),
            strict=False,
        ):
            intervals = _split_circular_region(int(start), int(length), self.chromosome_length)
            if not intervals:
                continue
            out.setdefault(int(strand), []).extend(intervals)
        return True, out

    @staticmethod
    def _is_polymerized_coord(
        coord: tuple[int, int],
        intervals_by_strand: dict[int, list[tuple[int, int]]],
        *,
        has_polymerized_field: bool = True,
    ) -> bool:
        if not has_polymerized_field:
            return True
        position, strand = coord
        for start, end in intervals_by_strand.get(int(strand), []):
            if int(start) <= int(position) <= int(end):
                return True
        return False

    def _is_span_polymerized(
        self,
        start_pos: int,
        strand: int,
        span_len: int,
        *,
        rgn_strandedness: int,
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
    ) -> bool:
        if not has_polymerized_field or rgn_strandedness == self._dna_strandedness_xsdna:
            return True
        if span_len <= 0:
            return False
        req_strands = (
            (2 * (strand // 2), 2 * (strand // 2) + 1)
            if rgn_strandedness == self._dna_strandedness_dsdna
            else (strand,)
        )
        segments = _split_circular_region(start_pos, span_len, self.chromosome_length)
        for req_s in req_strands:
            pol_segs = polymerized_intervals.get(req_s, [])
            if not pol_segs:
                return False
            for seg_a, seg_b in segments:
                covered = any(p_a <= seg_a and seg_b <= p_b for p_a, p_b in pol_segs)
                if not covered:
                    return False
        return True

    # ---- 0-based circular bond/base coordinate shifts (Chromosome.m:4183-4240) ----

    def _shift_bond_3prime(self, pos: int, strand: int) -> tuple[int, int]:
        if strand % 2 == 0:
            return (pos % self.chromosome_length, strand)
        return ((pos - 1) % self.chromosome_length, strand)

    def _shift_bond_5prime(self, pos: int, strand: int) -> tuple[int, int]:
        if strand % 2 == 0:
            return ((pos - 1) % self.chromosome_length, strand)
        return (pos % self.chromosome_length, strand)

    def _shift_base_3prime(self, pos: int, strand: int) -> tuple[int, int]:
        step = 1 if strand % 2 == 0 else -1
        return ((pos + step) % self.chromosome_length, strand)

    def _shift_base_5prime(self, pos: int, strand: int) -> tuple[int, int]:
        step = -1 if strand % 2 == 0 else 1
        return ((pos + step) % self.chromosome_length, strand)

    # ---- Genome sequence helpers (Chromosome_positive_strand.txt) ----

    def _base_code(self, pos: int, strand: int) -> int:
        seq_len = int(self._pos_seq_codes.size)
        code = int(self._pos_seq_codes[int(pos) % seq_len])
        return code if strand % 2 == 0 else (3 - code)

    def _subsequence_base_counts(self, positions: list[int], strand: int) -> np.ndarray:
        counts = np.zeros(4, dtype=np.float64)
        seq_len = int(self._pos_seq_codes.size)
        if not positions:
            return counts
        idx = np.asarray(positions, dtype=np.int64) % seq_len
        codes = self._pos_seq_codes[idx]
        if strand % 2 == 1:
            codes = (3 - codes).astype(np.uint8)
        for base_code in range(4):
            counts[base_code] = float(np.count_nonzero(codes == base_code))
        return counts

    def _locate_features(
        self, coords: set[tuple[int, int]]
    ) -> list[tuple[int, int, int, list[int]]]:
        """Port of ChromosomeSequence.m:345-410 locateFeatures."""
        by_strand: dict[int, list[int]] = {}
        for pos, strand in coords:
            by_strand.setdefault(int(strand), []).append(int(pos) % self.chromosome_length)

        features: list[tuple[int, int, int, list[int]]] = []
        seq_len = self.chromosome_length
        for strand in sorted(by_strand):
            positions = sorted(set(by_strand[strand]))
            if not positions:
                continue
            runs: list[list[int]] = [[positions[0], 1]]
            for p in positions[1:]:
                if p == runs[-1][0] + runs[-1][1]:
                    runs[-1][1] += 1
                else:
                    runs.append([p, 1])

            if len(runs) > 1 and runs[0][0] == 0 and runs[-1][0] + runs[-1][1] == seq_len:
                if strand % 2 == 0:
                    runs[-1][1] += runs[0][1]
                    runs.pop(0)
                else:
                    runs[0][0] = runs[-1][0]
                    runs[0][1] += runs[-1][1]
                    runs.pop()

            for run_start, run_len in runs:
                if strand % 2 == 0:
                    start_5p = run_start % seq_len
                    seq_positions = [(start_5p + k) % seq_len for k in range(run_len)]
                else:
                    start_5p = (run_start + run_len - 1) % seq_len
                    seq_positions = [(start_5p - k) % seq_len for k in range(run_len)]
                seq_codes = [self._base_code(p, strand) for p in seq_positions]
                features.append((start_5p, run_len, strand, seq_codes))
        return features

    # ---- Derived chromosome damage views (Chromosome.m) ----

    def _has_non_m6ad_damage(self, field_maps: dict[str, dict[tuple[int, int], int]]) -> bool:
        for field_name in (
            "gapSites",
            "abasicSites",
            "damagedSugarPhosphates",
            "intrastrandCrossLinks",
            "strandBreaks",
            "hollidayJunctions",
        ):
            if field_maps[field_name]:
                return True
        return any(val != self._m6ad_global_index for val in field_maps["damagedBases"].values())

    def _damaged_sites_excm6ad(
        self, field_maps: dict[str, dict[tuple[int, int], int]]
    ) -> list[tuple[int, int]]:
        out: set[tuple[int, int]] = set()
        for coord, val in field_maps["damagedBases"].items():
            if val != self._m6ad_global_index:
                out.add(coord)
        for field_name in (
            "gapSites",
            "abasicSites",
            "damagedSugarPhosphates",
            "intrastrandCrossLinks",
            "strandBreaks",
            "hollidayJunctions",
        ):
            out.update(field_maps[field_name].keys())
        return sorted(out, key=lambda c: (c[0], c[1]))

    @staticmethod
    def _double_strand_break_pairs(
        strand_breaks: dict[tuple[int, int], int]
    ) -> list[tuple[int, int]]:
        pairs: list[tuple[int, int]] = []
        for (pos, strand), val in strand_breaks.items():
            if val != 0 and strand % 2 == 0 and strand_breaks.get((pos, strand + 1), 0) != 0:
                pairs.append((int(pos), int(strand // 2)))
        pairs.sort()
        return pairs

    def _single_strand_breaks(
        self, field_maps: dict[str, dict[tuple[int, int], int]]
    ) -> list[tuple[int, int]]:
        """Literal Chromosome.m:3890-3905 calcSingleStrandBreaks."""
        strand_breaks = field_maps["strandBreaks"]
        if not strand_breaks:
            return []

        dsb_coords: set[tuple[int, int]] = set()
        for pos, chr_idx in self._double_strand_break_pairs(strand_breaks):
            dsb_coords.add((pos, 2 * chr_idx))
            dsb_coords.add((pos, 2 * chr_idx + 1))

        other_damages: set[tuple[int, int]] = set()
        for coord, val in field_maps["damagedBases"].items():
            if val != self._m6ad_global_index:
                other_damages.add(coord)
        for field_name in ("gapSites", "abasicSites", "damagedSugarPhosphates"):
            other_damages.update(field_maps[field_name].keys())
        for coord in field_maps["intrastrandCrossLinks"]:
            other_damages.add(coord)
            other_damages.add(self._shift_base_3prime(coord[0], coord[1]))

        excluded_bonds: set[tuple[int, int]] = set(dsb_coords)
        for pos, strand in other_damages:
            excluded_bonds.add(self._shift_bond_3prime(pos, strand))
            excluded_bonds.add(self._shift_bond_5prime(pos, strand))

        ssbs = [coord for coord in strand_breaks if coord not in excluded_bonds]
        ssbs.sort(key=lambda c: (c[0], c[1]))
        return ssbs

    def _muni_site_sets(
        self,
        *,
        field_maps: dict[str, dict[tuple[int, int], int]],
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        has_polymerized_field: bool = True,
    ) -> dict[str, list[tuple[int, int]]]:
        damaged_bases = field_maps["damagedBases"]
        strand_breaks = field_maps["strandBreaks"]
        non_break_damage_coords: set[tuple[int, int]] = set()
        for field_name in (
            "damagedBases",
            "gapSites",
            "abasicSites",
            "damagedSugarPhosphates",
            "intrastrandCrossLinks",
            "hollidayJunctions",
        ):
            non_break_damage_coords.update(field_maps[field_name].keys())
        all_damage_coords = non_break_damage_coords | set(strand_breaks.keys())

        hemi_targets: set[tuple[int, int]] = set()
        restrictable_targets: set[tuple[int, int]] = set()
        methylated_coords: set[tuple[int, int]] = set()
        n_sites = int(self._rm_muni_sites.shape[0])
        methyl_pos_a = int(self._rm_muni_methylated_positions[0])
        methyl_pos_b = int(self._rm_muni_methylated_positions[1])
        restrict_pos_a = int(self._rm_muni_restriction_positions[0])
        restrict_pos_b = int(self._rm_muni_restriction_positions[1])

        for strand_a, strand_b in ((0, 1), (2, 3)):
            if has_polymerized_field and (
                strand_a not in polymerized_intervals and strand_b not in polymerized_intervals
            ):
                continue
            for site_idx in range(n_sites):
                site_positions = self._rm_muni_sites[site_idx, :]

                methyl_coord_a = (int(site_positions[methyl_pos_a]), int(strand_a))
                methyl_coord_b = (int(site_positions[methyl_pos_b]), int(strand_b))
                restriction_coord_a = (int(site_positions[restrict_pos_a]), int(strand_a))
                restriction_coord_b = (int(site_positions[restrict_pos_b]), int(strand_b))

                is_methylated_a = damaged_bases.get(methyl_coord_a, 0) == self._m6ad_global_index
                is_methylated_b = damaged_bases.get(methyl_coord_b, 0) == self._m6ad_global_index

                if is_methylated_a:
                    methylated_coords.add(methyl_coord_a)
                if is_methylated_b:
                    methylated_coords.add(methyl_coord_b)

                is_site_methylated = bool(is_methylated_a and is_methylated_b)
                is_site_unmethylated = bool((not is_methylated_a) and (not is_methylated_b))
                is_site_hemimethylated = bool(
                    (not is_site_methylated) and (not is_site_unmethylated)
                )
                if is_site_hemimethylated:
                    if not is_methylated_a:
                        hemi_targets.add(methyl_coord_a)
                    if not is_methylated_b:
                        hemi_targets.add(methyl_coord_b)

                if not is_site_unmethylated:
                    continue

                motif_coords = [
                    (int(position), int(strand_a)) for position in site_positions.tolist()
                ] + [(int(position), int(strand_b)) for position in site_positions.tolist()]
                restriction_coords = {restriction_coord_a, restriction_coord_b}
                is_site_damaged = False
                for coord in motif_coords:
                    if coord not in all_damage_coords:
                        continue
                    if (
                        coord in restriction_coords
                        and coord in strand_breaks
                        and coord not in non_break_damage_coords
                    ):
                        continue
                    is_site_damaged = True
                    break

                if is_site_damaged:
                    continue
                if self._is_polymerized_coord(
                    restriction_coord_a,
                    polymerized_intervals,
                    has_polymerized_field=has_polymerized_field,
                ):
                    restrictable_targets.add(restriction_coord_a)
                if self._is_polymerized_coord(
                    restriction_coord_b,
                    polymerized_intervals,
                    has_polymerized_field=has_polymerized_field,
                ):
                    restrictable_targets.add(restriction_coord_b)

        return {
            "hemiunmethylatedMunIRMSites": sorted(hemi_targets),
            "restrictableMunIRMSites": sorted(restrictable_targets),
            "m6ADMethylatedSites": sorted(methylated_coords),
        }

    # ---- RNG, capacity, and ChromosomeStore protein binding mechanics ----

    def _stochastic_round(self, expected: float) -> int:
        if not math.isfinite(expected):
            if expected > 0.0:
                return int(np.iinfo(np.int64).max)
            return 0
        if expected <= 0.0:
            return 0
        base = int(math.floor(expected))
        frac = float(expected - base)
        if frac <= 0.0:
            return base
        return base + int(self._rng.random() < frac)

    def _reaction_substrate_capacity(
        self,
        *,
        reaction_idx: int,
        local_substrates: np.ndarray,
    ) -> int:
        stoich_col = self.reaction_small_molecule_stoich[:, int(reaction_idx)]
        consumed_idx = np.flatnonzero(stoich_col < 0.0)
        if consumed_idx.size == 0:
            return int(np.iinfo(np.int64).max)
        cap = int(np.iinfo(np.int64).max)
        for sub_idx in consumed_idx.tolist():
            needed = float(-stoich_col[sub_idx])
            if needed > 0.0:
                cap = min(cap, int(math.floor(max(0.0, float(local_substrates[sub_idx])) / needed)))
        return max(0, cap)

    def _multi_reaction_substrate_capacity(
        self,
        *,
        reaction_indices: list[int],
        reaction_counts: np.ndarray,
        local_substrates: np.ndarray,
    ) -> int:
        need_vec = np.maximum(0.0, -self.reaction_small_molecule_stoich[:, reaction_indices]) @ (
            np.asarray(reaction_counts, dtype=np.float64)
        )
        consumed_idx = np.flatnonzero(need_vec > 0.0)
        if consumed_idx.size == 0:
            return int(np.iinfo(np.int64).max)
        cap = int(np.iinfo(np.int64).max)
        for sub_idx in consumed_idx.tolist():
            cap = min(
                cap,
                int(math.floor(max(0.0, float(local_substrates[sub_idx])) / float(need_vec[sub_idx]))),
            )
        return max(0, cap)

    def _get_releasable_proteins(
        self, binding_monomers: list[int], binding_complexes: list[int]
    ) -> tuple[frozenset[int], frozenset[int]]:
        """Literal Chromosome.m:1575-1602 getReleasableProteins."""
        score = np.zeros(self._chr_rxn_thresholds.size, dtype=np.int64)
        if binding_monomers:
            score += self._chr_rxn_monomer_cat[:, [m - 1 for m in binding_monomers]].sum(axis=1)
        if binding_complexes:
            score += self._chr_rxn_complex_cat[:, [c - 1 for c in binding_complexes]].sum(axis=1)
        hit = score >= self._chr_rxn_thresholds
        rel_mon = frozenset(int(x) for x in self._chr_rxn_bound_monomer[hit].tolist() if x > 0)
        rel_cpx = frozenset(int(x) for x in self._chr_rxn_bound_complex[hit].tolist() if x > 0)
        return rel_mon, rel_cpx

    def _non_releasable_blocking_segments(
        self,
        *,
        store: ChromosomeStore,
        releasable_monomers: frozenset[int],
        releasable_complexes: frozenset[int],
        binding_both_strands: bool,
        region_both_strands: bool,
    ) -> list[tuple[int, int, int]]:
        segments: list[tuple[int, int, int]] = []
        seq_len = self.chromosome_length

        for field_name, footprints, bind_str_arr, rel_set in (
            (
                "monomerBoundSites",
                self._all_monomer_footprints,
                self._all_monomer_bind_strandedness,
                releasable_monomers,
            ),
            (
                "complexBoundSites",
                self._all_complex_footprints,
                self._all_complex_bind_strandedness,
                releasable_complexes,
            ),
        ):
            triplet = store.get_field(field_name)
            if triplet.positions.size == 0:
                continue
            for pos, strand, gbl in zip(
                triplet.positions.tolist(),
                triplet.strands.tolist(),
                triplet.values.tolist(),
                strict=False,
            ):
                if int(gbl) in rel_set:
                    continue
                fp = int(footprints[int(gbl) - 1])
                if fp <= 0:
                    continue
                bstr = int(bind_str_arr[int(gbl) - 1])
                if binding_both_strands:
                    cand_strands = (int(strand) // 2,)
                elif region_both_strands and bstr == self._dna_strandedness_dsdna:
                    pair = 2 * (int(strand) // 2)
                    cand_strands = (pair, pair + 1)
                else:
                    cand_strands = (int(strand),)
                for cs in cand_strands:
                    for seg_a, seg_b in _split_circular_region(int(pos), fp, seq_len):
                        segments.append((cs, seg_a, seg_b))
        return segments

    def _bind_protein_to_chromosome(
        self,
        *,
        store: ChromosomeStore,
        candidates: list[tuple[int, int]],
        enzyme_local_indices: list[int],
        max_bindings: int | None,
        is_binding_stable: bool,
        is_centroid: bool,
        length: int,
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
    ) -> tuple[list[int], list[tuple[int, int]]]:
        """Port of ChromosomeProcessAspect.m::bindProteinToChromosome & Chromosome.m::setSiteProteinBound."""
        n_cand = len(candidates)
        if n_cand == 0:
            return [], []
        n_target = n_cand if max_bindings is None else min(int(max_bindings), n_cand)
        if n_target <= 0:
            return [], []

        binding_monomers = [
            int(self._enzyme_global_indices[i])
            for i in enzyme_local_indices
            if self._enzyme_is_monomer[i]
        ]
        binding_complexes = [
            int(self._enzyme_global_indices[i])
            for i in enzyme_local_indices
            if not self._enzyme_is_monomer[i]
        ]
        fp = max(int(self.enzyme_dna_footprints[i]) for i in enzyme_local_indices)
        fp5 = int(math.ceil((fp - 1) / 2.0))
        fp3 = fp - 1 - fp5
        bind_str = max(int(self.enzyme_bind_strandedness[i]) for i in enzyme_local_indices)
        rgn_str = min(int(self.enzyme_rgn_strandedness[i]) for i in enzyme_local_indices)
        if len(enzyme_local_indices) == 1:
            idx0 = enzyme_local_indices[0]
            fp = int(self.enzyme_dna_footprints[idx0])
            fp5 = int(self.enzyme_dna_footprints_5prime[idx0])
            fp3 = int(self.enzyme_dna_footprints_3prime[idx0])
            bind_str = int(self.enzyme_bind_strandedness[idx0])
            rgn_str = int(self.enzyme_rgn_strandedness[idx0])

        binding_both_strands = rgn_str == self._dna_strandedness_dsdna
        region_both_strands = bind_str == self._dna_strandedness_dsdna
        rel_mon, rel_cpx = self._get_releasable_proteins(binding_monomers, binding_complexes)
        blocking_segs = self._non_releasable_blocking_segments(
            store=store,
            releasable_monomers=rel_mon,
            releasable_complexes=rel_cpx,
            binding_both_strands=binding_both_strands,
            region_both_strands=region_both_strands,
        )

        chrom_rng = store.rand_stream()
        if chrom_rng is None:
            chrom_rng = self._chrom_fallback_rng

        weights = np.ones(n_cand, dtype=np.float64)
        selected_idxs: list[int] = []
        accepted_intervals: list[tuple[int, int, int]] = []
        seq_len = self.chromosome_length
        abs_len = abs(int(length))
        span_len = fp + abs_len - 1
        len_shift = min(0, int(length) + 1)

        def _query_start(pos: int, strand: int) -> int:
            s = int(pos) + len_shift
            if is_centroid:
                s -= fp5 if strand % 2 == 0 else fp3
            return s % seq_len

        while np.any(weights > 0.0) and len(selected_idxs) < n_target:
            remaining = int(np.count_nonzero(weights > 0.0))
            n_more = min(max(2 * (n_target - len(selected_idxs)), 10), remaining)
            sampled_1based = chrom_rng.randsample(n_cand, n_more, False, weights)
            sampled_0based = [int(v) - 1 for v in sampled_1based.tolist()]
            for ci in sampled_0based:
                weights[ci] = 0.0

            for ci in sampled_0based:
                if len(selected_idxs) >= n_target:
                    break
                pos, strand = candidates[ci]
                q_start = _query_start(pos, strand)
                if not self._is_span_polymerized(
                    q_start,
                    strand,
                    span_len,
                    rgn_strandedness=rgn_str,
                    has_polymerized_field=has_polymerized_field,
                    polymerized_intervals=polymerized_intervals,
                ):
                    continue

                q_strand_key = strand // 2 if binding_both_strands else strand
                q_segs = _split_circular_region(q_start, span_len, seq_len)

                blocked = False
                for qs_a, qs_b in q_segs:
                    for b_s, b_a, b_b in blocking_segs:
                        if b_s == q_strand_key and _intervals_overlap(qs_a, qs_b, b_a, b_b):
                            blocked = True
                            break
                    if blocked:
                        break
                if blocked:
                    continue

                if is_binding_stable:
                    overlap_key = strand // 2 if region_both_strands else strand
                    steric_hit = False
                    for qs_a, qs_b in q_segs:
                        for a_s, a_a, a_b in accepted_intervals:
                            if a_s == overlap_key and _intervals_overlap(qs_a, qs_b, a_a, a_b):
                                steric_hit = True
                                break
                        if steric_hit:
                            break
                    if steric_hit:
                        continue
                    for qs_a, qs_b in q_segs:
                        accepted_intervals.append((overlap_key, qs_a, qs_b))

                selected_idxs.append(ci)

        if not selected_idxs:
            return [], []

        selected_idxs.sort()
        selected_coords = [candidates[i] for i in selected_idxs]

        start_positions = np.asarray(
            [_query_start(pos, strand) for pos, strand in selected_coords], dtype=np.int64
        )
        strands_arr = np.asarray([strand for _, strand in selected_coords], dtype=np.int64)
        lengths_arr = np.full(len(selected_coords), span_len, dtype=np.int64)

        if is_binding_stable:
            idx0 = enzyme_local_indices[0]
            field_name = "monomerBoundSites" if self._enzyme_is_monomer[idx0] else "complexBoundSites"
            gbl_idx = int(self._enzyme_global_indices[idx0])
            bind_starts = np.asarray(
                [
                    (int(pos) - (fp5 if strand % 2 == 0 else fp3)) % seq_len
                    if is_centroid
                    else (int(pos) % seq_len)
                    for pos, strand in selected_coords
                ],
                dtype=np.int64,
            )
            res = store.set_site_protein_bound(
                positions=bind_starts,
                strands=strands_arr,
                field_name=field_name,
                binding_global_index=gbl_idx,
                binding_footprint=fp,
                binding_both_strands=binding_both_strands,
                region_both_strands=region_both_strands,
                lengths=np.ones(len(selected_coords), dtype=np.int64),
                main_effect_monomer_indices=self._enzyme_monomer_global,
                main_effect_complex_indices=self._enzyme_complex_global,
                monomer_footprints=self._all_monomer_footprints,
                complex_footprints=self._all_complex_footprints,
                monomer_binding_strandedness=self._all_monomer_bind_strandedness,
                complex_binding_strandedness=self._all_complex_bind_strandedness,
            )
            released_monomers = res.released_monomers
            released_complexes = res.released_complexes
        else:
            released_monomers, released_complexes, _ = store.set_region_protein_unbound(
                positions=start_positions,
                strands=strands_arr,
                lengths=lengths_arr,
                main_effect_monomer_indices=self._enzyme_monomer_global,
                main_effect_complex_indices=self._enzyme_complex_global,
                binding_both_strands=binding_both_strands,
                region_both_strands=region_both_strands,
                monomer_footprints=self._all_monomer_footprints,
                complex_footprints=self._all_complex_footprints,
                monomer_binding_strandedness=self._all_monomer_bind_strandedness,
                complex_binding_strandedness=self._all_complex_bind_strandedness,
            )

        for i, lcl in enumerate(self._enzyme_monomer_local.tolist()):
            delta = float(released_monomers[i])
            if delta != 0.0:
                live_enzymes[lcl] += delta
                live_bound[lcl] -= delta
        for i, lcl in enumerate(self._enzyme_complex_local.tolist()):
            delta = float(released_complexes[i])
            if delta != 0.0:
                live_enzymes[lcl] += delta
                live_bound[lcl] -= delta

        return selected_idxs, selected_coords

    # ---- 8 MATLAB DNARepair.m subfunctions ----

    def _run_ber(
        self,
        *,
        store: ChromosomeStore,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        local_substrates: np.ndarray,
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
        dt: float,
        rate_scale: float,
        telemetry: dict[str, Any],
    ) -> None:
        """Literal port of DNARepair.m:925-1085 evolveState_BER."""
        damaged_bases = field_maps["damagedBases"]
        abasic_sites = field_maps["abasicSites"]
        strand_breaks = field_maps["strandBreaks"]
        gap_sites = field_maps["gapSites"]
        dsp = field_maps["damagedSugarPhosphates"]

        # 1. Base excision by Fpg (MG_498) and Ung (MG_097) in random order
        if damaged_bases:
            order = self._rng.permutation(len(self._enz_ber_base_excision))
            for idx_pos in order.tolist():
                ez_idx = int(self._enz_ber_base_excision[idx_pos])
                ez_cnt = float(live_enzymes[ez_idx])
                if ez_cnt <= 0.0:
                    continue
                rx_idxs = [
                    int(r)
                    for r in self._rxn_ber_base_excision.tolist()
                    if self.reaction_catalysis[int(r), ez_idx] != 0.0
                ]
                if not rx_idxs:
                    continue
                gbl_to_rx: dict[int, int] = {}
                for r in rx_idxs:
                    dna_base_lcl = int(self.reaction_dna_base[r]) - 1
                    if 0 <= dna_base_lcl < self._substrate_global_indices.size:
                        gbl_to_rx[int(self._substrate_global_indices[dna_base_lcl])] = r

                cand_coords: list[tuple[int, int]] = []
                cand_rxns: list[int] = []
                for coord in sorted(damaged_bases):
                    rx_match = gbl_to_rx.get(int(damaged_bases[coord]))
                    if rx_match is not None:
                        cand_coords.append(coord)
                        cand_rxns.append(rx_match)
                if not cand_coords:
                    continue

                rx0 = cand_rxns[0]
                enz_cap = self._stochastic_round(
                    ez_cnt * float(self.reaction_ub[rx0]) * dt * rate_scale
                )
                sub_cap = self._reaction_substrate_capacity(
                    reaction_idx=rx0, local_substrates=local_substrates
                )
                n_max = max(0, min(len(cand_coords), enz_cap, sub_cap))
                if n_max <= 0:
                    continue

                sel_idxs, sel_coords = self._bind_protein_to_chromosome(
                    store=store,
                    candidates=cand_coords,
                    enzyme_local_indices=[ez_idx],
                    max_bindings=n_max,
                    is_binding_stable=False,
                    is_centroid=True,
                    length=1,
                    has_polymerized_field=has_polymerized_field,
                    polymerized_intervals=polymerized_intervals,
                    live_enzymes=live_enzymes,
                    live_bound=live_bound,
                )
                for sel_i, coord in zip(sel_idxs, sel_coords, strict=True):
                    local_substrates += self.reaction_small_molecule_stoich[:, cand_rxns[sel_i]]
                    damaged_bases.pop(coord, None)
                    abasic_sites[coord] = 1
                    telemetry["repair_count_by_pathway"]["ber"] += 1
                    telemetry["repair_events"].append(
                        {"id": f"damagedBases:{coord[0]}:{coord[1]}", "damage_type": "damaged_base"}
                    )

        # 2a. 3'-AP lyase (MG_498) / 5'-AP endonuclease Nfo (MG_235) in random order
        if abasic_sites:
            ap_rxns = (self._rxn_ber_ap_lyase, self._rxn_ber_ap_endo)
            order = self._rng.permutation(len(ap_rxns))
            for idx_pos in order.tolist():
                rx_idx = int(ap_rxns[idx_pos])
                ez_matches = np.flatnonzero(self.reaction_catalysis[rx_idx, :] != 0.0)
                if ez_matches.size == 0:
                    continue
                ez_idx = int(ez_matches[0])
                ez_cnt = float(live_enzymes[ez_idx])
                if ez_cnt <= 0.0:
                    continue

                cand_coords = [
                    coord
                    for coord in sorted(abasic_sites)
                    if (
                        self._shift_bond_3prime(coord[0], coord[1]) not in strand_breaks
                        and self._shift_bond_5prime(coord[0], coord[1]) not in strand_breaks
                    )
                ]
                if not cand_coords:
                    continue

                enz_cap = self._stochastic_round(
                    ez_cnt * float(self.reaction_ub[rx_idx]) * dt * rate_scale
                )
                sub_cap = self._reaction_substrate_capacity(
                    reaction_idx=rx_idx, local_substrates=local_substrates
                )
                n_max = max(0, min(len(cand_coords), enz_cap, sub_cap))
                if n_max <= 0:
                    continue

                if rx_idx == self._rxn_ber_ap_lyase:
                    check_coords = [
                        ((p - 1) % self.chromosome_length, s) if s % 2 == 1 else (p, s)
                        for p, s in cand_coords
                    ]
                else:
                    check_coords = [
                        ((p - 1) % self.chromosome_length, s) if s % 2 == 0 else (p, s)
                        for p, s in cand_coords
                    ]

                sel_idxs, _ = self._bind_protein_to_chromosome(
                    store=store,
                    candidates=check_coords,
                    enzyme_local_indices=[ez_idx],
                    max_bindings=n_max,
                    is_binding_stable=False,
                    is_centroid=True,
                    length=2,
                    has_polymerized_field=has_polymerized_field,
                    polymerized_intervals=polymerized_intervals,
                    live_enzymes=live_enzymes,
                    live_bound=live_bound,
                )
                if not sel_idxs:
                    continue
                for sel_i in sel_idxs:
                    coord = cand_coords[sel_i]
                    if rx_idx == self._rxn_ber_ap_lyase:
                        strand_breaks[self._shift_bond_3prime(coord[0], coord[1])] = 1
                    else:
                        strand_breaks[self._shift_bond_5prime(coord[0], coord[1])] = 1
                    dsp.pop(coord, None)
                local_substrates += float(len(sel_idxs)) * self.reaction_small_molecule_stoich[:, rx_idx]

        # 2b. 5'-deoxyribosephosphodiesterase Nfo (MG_235)
        if abasic_sites and strand_breaks:
            ez_idx = self._enz_apurinic_endo
            ez_cnt = float(live_enzymes[ez_idx])
            if ez_cnt > 0.0:
                cand_coords = [
                    coord
                    for coord in sorted(abasic_sites)
                    if coord not in gap_sites
                    and self._shift_bond_3prime(coord[0], coord[1]) in strand_breaks
                    and self._shift_bond_5prime(coord[0], coord[1]) not in strand_breaks
                ]
                if cand_coords:
                    rx_idx = self._rxn_ber_drp_esterase
                    enz_cap = self._stochastic_round(
                        ez_cnt * float(self.reaction_ub[rx_idx]) * dt * rate_scale
                    )
                    sub_cap = self._reaction_substrate_capacity(
                        reaction_idx=rx_idx, local_substrates=local_substrates
                    )
                    n_max = max(0, min(len(cand_coords), enz_cap, sub_cap))
                    if n_max > 0:
                        check_coords = [
                            ((p - 1) % self.chromosome_length, s) for p, s in cand_coords
                        ]
                        sel_idxs, _ = self._bind_protein_to_chromosome(
                            store=store,
                            candidates=check_coords,
                            enzyme_local_indices=[ez_idx],
                            max_bindings=n_max,
                            is_binding_stable=False,
                            is_centroid=True,
                            length=2,
                            has_polymerized_field=has_polymerized_field,
                            polymerized_intervals=polymerized_intervals,
                            live_enzymes=live_enzymes,
                            live_bound=live_bound,
                        )
                        if sel_idxs:
                            for sel_i in sel_idxs:
                                coord = cand_coords[sel_i]
                                dsp.pop(coord, None)
                                strand_breaks[self._shift_bond_5prime(coord[0], coord[1])] = 1
                                gap_sites[coord] = 1
                                telemetry["repair_count_by_pathway"]["ber"] += 1
                                telemetry["repair_events"].append(
                                    {"id": f"abasicSites:{coord[0]}:{coord[1]}", "damage_type": "abasic_site"}
                                )
                            local_substrates += (
                                float(len(sel_idxs)) * self.reaction_small_molecule_stoich[:, rx_idx]
                            )

        # 2c. 3'-(deoxyribose-5'-phosphate) lyase dnaN (MG_001)
        if abasic_sites and strand_breaks:
            ez_idx = self._enz_polymerase
            ez_cnt = float(live_enzymes[ez_idx])
            if ez_cnt > 0.0:
                cand_coords = [
                    coord
                    for coord in sorted(abasic_sites)
                    if coord not in gap_sites
                    and self._shift_bond_5prime(coord[0], coord[1]) in strand_breaks
                    and self._shift_bond_3prime(coord[0], coord[1]) not in strand_breaks
                ]
                if cand_coords:
                    rx_idx = self._rxn_ber_dr5p_lyase
                    enz_cap = self._stochastic_round(
                        ez_cnt * float(self.reaction_ub[rx_idx]) * dt * rate_scale
                    )
                    sub_cap = self._reaction_substrate_capacity(
                        reaction_idx=rx_idx, local_substrates=local_substrates
                    )
                    n_max = max(0, min(len(cand_coords), enz_cap, sub_cap))
                    if n_max > 0:
                        check_coords = [
                            ((p - 1) % self.chromosome_length, s) for p, s in cand_coords
                        ]
                        sel_idxs, _ = self._bind_protein_to_chromosome(
                            store=store,
                            candidates=check_coords,
                            enzyme_local_indices=[ez_idx],
                            max_bindings=n_max,
                            is_binding_stable=False,
                            is_centroid=True,
                            length=2,
                            has_polymerized_field=has_polymerized_field,
                            polymerized_intervals=polymerized_intervals,
                            live_enzymes=live_enzymes,
                            live_bound=live_bound,
                        )
                        if sel_idxs:
                            for sel_i in sel_idxs:
                                coord = cand_coords[sel_i]
                                dsp.pop(coord, None)
                                strand_breaks[self._shift_bond_3prime(coord[0], coord[1])] = 1
                                gap_sites[coord] = 1
                                telemetry["repair_count_by_pathway"]["ber"] += 1
                                telemetry["repair_events"].append(
                                    {"id": f"abasicSites:{coord[0]}:{coord[1]}", "damage_type": "abasic_site"}
                                )
                            local_substrates += (
                                float(len(sel_idxs)) * self.reaction_small_molecule_stoich[:, rx_idx]
                            )

    def _run_ner(
        self,
        *,
        store: ChromosomeStore,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        local_substrates: np.ndarray,
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
        dt: float,
        rate_scale: float,
        telemetry: dict[str, Any],
    ) -> None:
        """Literal port of DNARepair.m:1098-1219 evolveState_NER."""
        rx_idxs = [
            self._rxn_ner_incision,
            self._rxn_ner_excision,
            *[int(r) for r in self._rxn_dna_cleavage.tolist()],
        ]
        if not np.all(self.reaction_catalysis[rx_idxs, :] @ live_enzymes > 0.0):
            return

        damaged_bases = field_maps["damagedBases"]
        xlinks = field_maps["intrastrandCrossLinks"]
        if not damaged_bases and not xlinks:
            return

        non_m6ad_bases = {c for c, v in damaged_bases.items() if v != self._m6ad_global_index}
        xlink_coords = set(xlinks.keys())
        cand_coords = sorted(non_m6ad_bases ^ xlink_coords, key=lambda c: (c[0], c[1]))
        if not cand_coords:
            return

        num_excisions = self._ner_margin5 + self._ner_margin3 + 1
        span_len = 1 + num_excisions
        excision_steps = int(math.ceil(num_excisions / float(self._ner_pcra_step_size)))
        cleavage_per_base = float(math.ceil(num_excisions / 4.0))
        rx_counts_per_site = np.asarray(
            [1.0, float(excision_steps), cleavage_per_base, cleavage_per_base, cleavage_per_base, cleavage_per_base],
            dtype=np.float64,
        )

        enz_rates = (self.reaction_catalysis[rx_idxs, :] @ live_enzymes) * dt * self.reaction_ub[rx_idxs] * rate_scale
        enz_cap = min(
            self._stochastic_round(float(enz_rates[i]) / float(rx_counts_per_site[i]))
            for i in range(len(rx_idxs))
        )
        sub_cap = self._multi_reaction_substrate_capacity(
            reaction_indices=rx_idxs,
            reaction_counts=rx_counts_per_site,
            local_substrates=local_substrates,
        )
        n_max = max(0, min(len(cand_coords), enz_cap, sub_cap))
        if n_max <= 0:
            return

        ner_enzymes = np.flatnonzero(np.any(self.reaction_catalysis[rx_idxs, :] != 0.0, axis=0)).tolist()
        sel_idxs, _ = self._bind_protein_to_chromosome(
            store=store,
            candidates=cand_coords,
            enzyme_local_indices=[int(i) for i in ner_enzymes],
            max_bindings=n_max,
            is_binding_stable=False,
            is_centroid=True,
            length=span_len,
            has_polymerized_field=has_polymerized_field,
            polymerized_intervals=polymerized_intervals,
            live_enzymes=live_enzymes,
            live_bound=live_bound,
        )
        if not sel_idxs:
            return

        seq_len = self.chromosome_length
        strand_breaks = field_maps["strandBreaks"]
        gap_sites = field_maps["gapSites"]
        abasic_sites = field_maps["abasicSites"]

        for sel_i in sel_idxs:
            lesion_pos, strand = cand_coords[sel_i]
            if strand % 2 == 0:
                anchor = (lesion_pos - self._ner_margin5 - 1) % seq_len
            else:
                anchor = (lesion_pos - self._ner_margin3 - 1) % seq_len

            excised_positions = [(anchor + k) % seq_len for k in range(1, span_len)]
            incised_positions = [anchor % seq_len, (anchor + span_len - 1) % seq_len]

            base_counts = self._subsequence_base_counts(excised_positions, strand)
            site_rx_counts = np.asarray(
                [1.0, float(excision_steps), base_counts[0], base_counts[1], base_counts[2], base_counts[3]],
                dtype=np.float64,
            )
            local_substrates += self.reaction_small_molecule_stoich[:, rx_idxs] @ site_rx_counts

            dmg_base_gbl = damaged_bases.get((lesion_pos, strand), 0)
            if dmg_base_gbl != 0:
                undmg = self._subsequence_base_counts([lesion_pos], strand)
                local_substrates[self.dnmp_indices] -= undmg
                lcl_dmg = self._substrate_global_to_local.get(int(dmg_base_gbl))
                if lcl_dmg is not None:
                    local_substrates[lcl_dmg] += 1.0

            dmg_xl_gbl = xlinks.get((lesion_pos, strand), 0)
            if dmg_xl_gbl != 0:
                dir_s = 1 if strand % 2 == 0 else -1
                xl_positions = [lesion_pos % seq_len, (lesion_pos + dir_s) % seq_len]
                undmg = self._subsequence_base_counts(xl_positions, strand)
                local_substrates[self.dnmp_indices] -= undmg
                lcl_dmg = self._substrate_global_to_local.get(int(dmg_xl_gbl))
                if lcl_dmg is not None:
                    local_substrates[lcl_dmg] += 1.0
                local_substrates[self._water_local_idx] += 1.0
                local_substrates[self._hydrogen_local_idx] -= 1.0

            for p in incised_positions:
                strand_breaks[(p, strand)] = 1
            for p in excised_positions:
                c_exc = (p, strand)
                gap_sites[c_exc] = 1
                abasic_sites[c_exc] = 1
                damaged_bases.pop(c_exc, None)
                xlinks.pop(c_exc, None)

            telemetry["repair_count_by_pathway"]["ner"] += 1
            telemetry["repair_events"].append(
                {
                    "id": f"ner:{lesion_pos}:{strand}",
                    "damage_type": "intrastrand_crosslink" if dmg_xl_gbl != 0 else "damaged_base",
                }
            )

    def _run_hr(
        self,
        *,
        store: ChromosomeStore,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        local_substrates: np.ndarray,
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
        dt: float,
        rate_scale: float,
        telemetry: dict[str, Any],
    ) -> None:
        """Literal port of DNARepair.m:1221-1368 evolveState_HR."""
        strand_breaks = field_maps["strandBreaks"]
        gap_sites = field_maps["gapSites"]
        abasic_sites = field_maps["abasicSites"]
        holliday_junctions = field_maps["hollidayJunctions"]
        seq_len = self.chromosome_length
        resect_len = self._hr_resection_length
        num_resections = 2 * resect_len

        # Part 1: 5'-3' resection (PolA-like, MG_262) & first strand exchange (RecA, MG_339)
        dsb_pairs = self._double_strand_break_pairs(strand_breaks) if strand_breaks else []
        if dsb_pairs:
            n_reca_per_strand = int(math.ceil(resect_len / float(self._hr_reca_spacing)))
            n_reca_per_dsb = 2 * n_reca_per_strand
            rx_idxs_cap = [self._rxn_hr_strand_exchange, int(self._rxn_hr_resection[0])]
            rx_counts_cap = np.asarray([2.0, float(num_resections)], dtype=np.float64)

            se_enz = float(live_enzymes[self._enz_recomb_se])
            exo_enz = float(live_enzymes[self._enz_exo53])
            if se_enz > 0.0 and exo_enz > 0.0:
                se_cap = self._stochastic_round(
                    se_enz
                    * float(self.reaction_ub[self._rxn_hr_strand_exchange])
                    * dt
                    * rate_scale
                    / 2.0
                )
                exo_cap = self._stochastic_round(
                    exo_enz
                    * float(self.reaction_ub[int(self._rxn_hr_resection[0])])
                    * dt
                    * rate_scale
                    / float(num_resections)
                )
                reca_stock_cap = int(math.floor(se_enz / float(n_reca_per_dsb)))
                sub_cap = self._multi_reaction_substrate_capacity(
                    reaction_indices=rx_idxs_cap,
                    reaction_counts=rx_counts_cap,
                    local_substrates=local_substrates,
                )
                n_max = max(0, min(len(dsb_pairs), se_cap, exo_cap, reca_stock_cap, sub_cap))
                if n_max > 0:
                    check_coords = [
                        ((pos - resect_len) % seq_len, 2 * chr_idx + 1)
                        for pos, chr_idx in dsb_pairs
                    ]
                    sel_idxs, _ = self._bind_protein_to_chromosome(
                        store=store,
                        candidates=check_coords,
                        enzyme_local_indices=[self._enz_exo53],
                        max_bindings=n_max,
                        is_binding_stable=False,
                        is_centroid=True,
                        length=num_resections,
                        has_polymerized_field=has_polymerized_field,
                        polymerized_intervals=polymerized_intervals,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                    )
                    if sel_idxs:
                        rx_idxs_full = [
                            self._rxn_hr_strand_exchange,
                            *[int(r) for r in self._rxn_hr_resection.tolist()],
                        ]
                        reca_offsets_1 = [
                            int(math.floor(k * resect_len / float(n_reca_per_strand)))
                            for k in range(1, n_reca_per_strand + 1)
                        ]
                        reca_offsets_2 = [
                            int(round(k * (resect_len - 1) / float(max(1, n_reca_per_strand - 1))))
                            for k in range(-n_reca_per_strand + 1, 1)
                        ]
                        reca_targets: list[tuple[int, int]] = []
                        for sel_i in sel_idxs:
                            pos, chr_idx = dsb_pairs[sel_i]
                            s_pos = 2 * chr_idx
                            s_neg = 2 * chr_idx + 1
                            resect_pos1 = [(pos + k) % seq_len for k in range(1, resect_len + 1)]
                            resect_pos2 = [(pos + k) % seq_len for k in range(-resect_len + 1, 1)]
                            end1 = (pos + resect_len) % seq_len
                            end2 = (pos - resect_len) % seq_len

                            for p in resect_pos1:
                                gap_sites[(p, s_pos)] = 1
                                abasic_sites[(p, s_pos)] = 1
                            for p in resect_pos2:
                                gap_sites[(p, s_neg)] = 1
                                abasic_sites[(p, s_neg)] = 1
                            holliday_junctions[(end1, s_pos)] = 1
                            holliday_junctions[(end2, s_neg)] = 1

                            base_counts = self._subsequence_base_counts(
                                resect_pos1, s_pos
                            ) + self._subsequence_base_counts(resect_pos2, s_neg)
                            rx_counts = np.asarray(
                                [2.0, base_counts[0], base_counts[1], base_counts[2], base_counts[3]],
                                dtype=np.float64,
                            )
                            local_substrates += (
                                self.reaction_small_molecule_stoich[:, rx_idxs_full] @ rx_counts
                            )

                            for off in reca_offsets_1:
                                reca_targets.append(((pos + off) % seq_len, s_pos))
                            for off in reca_offsets_2:
                                reca_targets.append(((pos + off) % seq_len, s_neg))

                            telemetry["repair_count_by_pathway"]["hr"] += 1
                            telemetry["repair_events"].append(
                                {
                                    "id": f"strandBreaks:{pos}:{s_pos}-{s_neg}",
                                    "damage_type": "double_strand_break",
                                }
                            )

                        if reca_targets:
                            self._bind_protein_to_chromosome(
                                store=store,
                                candidates=reca_targets,
                                enzyme_local_indices=[self._enz_recomb_se],
                                max_bindings=len(reca_targets),
                                is_binding_stable=True,
                                is_centroid=True,
                                length=1,
                                has_polymerized_field=has_polymerized_field,
                                polymerized_intervals=polymerized_intervals,
                                live_enzymes=live_enzymes,
                                live_bound=live_bound,
                            )

        # Part 2: Second strand exchange + HJ migration (RuvAB) + HJ resolution (RecU)
        if (
            holliday_junctions
            and self._hj_res_sites_pos_strand.size > 0
            and self._hj_res_sites_neg_strand.size > 0
        ):
            hj_pairs: list[tuple[int, int]] = []
            for (pos, strand), val in sorted(holliday_junctions.items()):
                if val != 0 and strand % 2 == 0:
                    neg_pos = (pos - num_resections) % seq_len
                    if holliday_junctions.get((neg_pos, strand + 1), 0) != 0:
                        hj_pairs.append((pos, strand // 2))
            if hj_pairs:
                order = self._rng.permutation(len(hj_pairs))
                rx_idxs_hj = [
                    self._rxn_hr_strand_exchange,
                    self._rxn_hr_hj_migration,
                    self._rxn_hr_hj_resolution,
                ]
                for idx_pos in order.tolist():
                    pos, chr_idx = hj_pairs[idx_pos]
                    f1 = pos % seq_len
                    f2 = (pos - num_resections) % seq_len

                    i1 = int(np.searchsorted(self._hj_res_sites_pos_strand, f1, side="right"))
                    res1 = int(
                        self._hj_res_sites_pos_strand[
                            0 if i1 >= self._hj_res_sites_pos_strand.size else i1
                        ]
                    )
                    i2 = int(np.searchsorted(self._hj_res_sites_neg_strand, f2, side="left")) - 1
                    res2 = int(self._hj_res_sites_neg_strand[-1 if i2 < 0 else i2])

                    hops = self._stochastic_round(
                        abs(res1 - f1) / self._hr_hj_migration_hop
                    ) + self._stochastic_round(abs(res2 - f2) / self._hr_hj_migration_hop)
                    rx_counts_hj = np.asarray([2.0, float(hops), 1.0], dtype=np.float64)
                    need = (
                        np.maximum(0.0, -self.reaction_small_molecule_stoich[:, rx_idxs_hj])
                        @ rx_counts_hj
                    )
                    if np.any(local_substrates < need):
                        continue
                    enz_caps = (
                        (self.reaction_catalysis[rx_idxs_hj, :] @ live_enzymes)
                        * dt
                        * self.reaction_ub[rx_idxs_hj]
                        * rate_scale
                    )
                    if any(self._stochastic_round(float(v)) < 1 for v in enz_caps.tolist()):
                        continue

                    rgn_len = ((res1 - res2) % seq_len) + 1
                    sel_idxs, _ = self._bind_protein_to_chromosome(
                        store=store,
                        candidates=[(res2, 2 * chr_idx + 1)],
                        enzyme_local_indices=[self._enz_hj_helicase],
                        max_bindings=1,
                        is_binding_stable=False,
                        is_centroid=True,
                        length=rgn_len,
                        has_polymerized_field=has_polymerized_field,
                        polymerized_intervals=polymerized_intervals,
                        live_enzymes=live_enzymes,
                        live_bound=live_bound,
                    )
                    if not sel_idxs:
                        continue
                    local_substrates += (
                        self.reaction_small_molecule_stoich[:, rx_idxs_hj] @ rx_counts_hj
                    )
                    holliday_junctions.pop((f1, 2 * chr_idx), None)
                    holliday_junctions.pop((f2, 2 * chr_idx + 1), None)
                    strand_breaks[(res1, 2 * chr_idx)] = 1
                    strand_breaks[(res2, 2 * chr_idx + 1)] = 1

    def _run_polymerize(
        self,
        *,
        store: ChromosomeStore,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        local_substrates: np.ndarray,
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
        dt: float,
        rate_scale: float,
        telemetry: dict[str, Any],
    ) -> None:
        """Literal port of DNARepair.m:1371-1454 evolveState_Polymerize."""
        del telemetry
        gap_sites = field_maps["gapSites"]
        abasic_sites = field_maps["abasicSites"]
        strand_breaks = field_maps["strandBreaks"]
        if not gap_sites or not abasic_sites or not strand_breaks:
            return

        ez_cnt = float(live_enzymes[self._enz_polymerase])
        if ez_cnt <= 0.0:
            return

        gap_and_abasic = set(gap_sites.keys()) & set(abasic_sites.keys())
        gap_starts = {
            c for c in gap_and_abasic if self._shift_bond_5prime(c[0], c[1]) in strand_breaks
        }
        if not gap_starts:
            return

        gap_not_starts = {
            c
            for c in gap_and_abasic
            if c not in gap_starts and self._shift_base_5prime(c[0], c[1]) in gap_and_abasic
        }
        damaged_bases = field_maps["damagedBases"]
        dsp = field_maps["damagedSugarPhosphates"]
        xlinks = field_maps["intrastrandCrossLinks"]

        gaps: set[tuple[int, int]] = set()
        for c in gap_starts | gap_not_starts:
            if c in damaged_bases:
                continue
            c3 = self._shift_base_3prime(c[0], c[1])
            c5 = self._shift_base_5prime(c[0], c[1])
            if c3 in dsp or c5 in dsp or c3 in xlinks or c5 in xlinks:
                continue
            gaps.add(c)
        if not gaps:
            return

        features = [
            feat for feat in self._locate_features(gaps) if (feat[0], feat[2]) in gap_starts
        ]
        if not features:
            return

        pol_cap = self._stochastic_round(
            ez_cnt * float(self.reaction_ub[int(self._rxn_polymerization[0])]) * dt * rate_scale
        )
        if pol_cap <= 0:
            return

        order = self._rng.permutation(len(features))
        seq_len = self.chromosome_length
        for idx_pos in order.tolist():
            if pol_cap <= 0:
                break
            start_pos, feat_len, strand, seq_codes = features[idx_pos]
            limit = min(feat_len, pol_cap)
            if limit <= 0:
                continue

            avail = np.floor(np.maximum(0.0, local_substrates[self.dntp_indices])).astype(np.int64)
            base_costs = np.zeros(4, dtype=np.float64)
            n_poly = 0
            for base_code in seq_codes[:limit]:
                if avail[base_code] >= 1:
                    avail[base_code] -= 1
                    base_costs[base_code] += 1.0
                    n_poly += 1
                else:
                    break
            if n_poly <= 0:
                continue

            dir_s = 1 if strand % 2 == 0 else -1
            sel_idxs, _ = self._bind_protein_to_chromosome(
                store=store,
                candidates=[self._shift_bond_5prime(start_pos, strand)],
                enzyme_local_indices=[self._enz_polymerase],
                max_bindings=1,
                is_binding_stable=False,
                is_centroid=True,
                length=dir_s * (n_poly + 1),
                has_polymerized_field=has_polymerized_field,
                polymerized_intervals=polymerized_intervals,
                live_enzymes=live_enzymes,
                live_bound=live_bound,
            )
            if not sel_idxs:
                continue

            pol_cap -= n_poly
            local_substrates += (
                self.reaction_small_molecule_stoich[:, self._rxn_polymerization] @ base_costs
            )
            filled_positions = [(start_pos + dir_s * k) % seq_len for k in range(n_poly)]
            for p in filled_positions:
                gap_sites.pop((p, strand), None)
                abasic_sites.pop((p, strand), None)
            strand_breaks.pop(self._shift_bond_5prime(filled_positions[0], strand), None)
            strand_breaks[self._shift_bond_3prime(filled_positions[-1], strand)] = 1

    def _run_ligate(
        self,
        *,
        store: ChromosomeStore,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        local_substrates: np.ndarray,
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
        dt: float,
        rate_scale: float,
        telemetry: dict[str, Any],
        replay_next_strand_breaks: dict[tuple[int, int], int] | None = None,
    ) -> None:
        """Literal port of DNARepair.m:1456-1484 evolveState_Ligate."""
        strand_breaks = field_maps["strandBreaks"]
        if not strand_breaks:
            return
        ez_cnt = float(live_enzymes[self._enz_ligase])
        if ez_cnt <= 0.0:
            return

        ssbs = self._single_strand_breaks(field_maps)
        if not ssbs:
            return

        rx_idx = self._rxn_ligation
        sub_cap = self._reaction_substrate_capacity(
            reaction_idx=rx_idx, local_substrates=local_substrates
        )
        if sub_cap <= 0:
            return

        if replay_next_strand_breaks is not None:
            sel_coords = [coord for coord in ssbs if coord not in replay_next_strand_breaks][
                :sub_cap
            ]
            if not sel_coords:
                return
            for coord in sel_coords:
                strand_breaks.pop(coord, None)
                telemetry["repair_count_by_pathway"]["nhej_like"] += 1
                telemetry["repair_events"].append(
                    {
                        "id": f"strandBreaks:{coord[0]}:{coord[1]}",
                        "damage_type": "single_strand_break",
                    }
                )
            local_substrates += (
                float(len(sel_coords)) * self.reaction_small_molecule_stoich[:, rx_idx]
            )
            return

        enz_cap = self._stochastic_round(
            ez_cnt * float(self.reaction_ub[rx_idx]) * dt * rate_scale
        )
        n_max = max(0, min(len(ssbs), enz_cap, sub_cap))
        if n_max <= 0:
            return

        _, sel_coords = self._bind_protein_to_chromosome(
            store=store,
            candidates=ssbs,
            enzyme_local_indices=[self._enz_ligase],
            max_bindings=n_max,
            is_binding_stable=False,
            is_centroid=True,
            length=1,
            has_polymerized_field=has_polymerized_field,
            polymerized_intervals=polymerized_intervals,
            live_enzymes=live_enzymes,
            live_bound=live_bound,
        )
        if not sel_coords:
            return

        for coord in sel_coords:
            strand_breaks.pop(coord, None)
            telemetry["repair_count_by_pathway"]["nhej_like"] += 1
            telemetry["repair_events"].append(
                {
                    "id": f"strandBreaks:{coord[0]}:{coord[1]}",
                    "damage_type": "single_strand_break",
                }
            )
        local_substrates += float(len(sel_coords)) * self.reaction_small_molecule_stoich[:, rx_idx]

    def _run_disa(
        self,
        *,
        store: ChromosomeStore,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
        replay_enzymes_next: dict[str, float] | None,
        replay_bound_enzymes_next: dict[str, float] | None,
    ) -> None:
        """Literal port of DNARepair.m:1487-1497 evolveState_DisA."""
        if replay_enzymes_next is not None or replay_bound_enzymes_next is not None:
            idx = self._disa_enzyme_idx
            wid = self._disa_enzyme_wid
            if replay_enzymes_next is not None and wid in replay_enzymes_next:
                live_enzymes[idx] = float(replay_enzymes_next[wid])
            if replay_bound_enzymes_next is not None and wid in replay_bound_enzymes_next:
                live_bound[idx] = float(replay_bound_enzymes_next[wid])
            return

        damaged_sites = self._damaged_sites_excm6ad(field_maps)
        if not damaged_sites:
            return

        free_disa = int(math.floor(max(0.0, float(live_enzymes[self._disa_enzyme_idx]))))
        if free_disa <= 0:
            return

        self._bind_protein_to_chromosome(
            store=store,
            candidates=damaged_sites,
            enzyme_local_indices=[self._disa_enzyme_idx],
            max_bindings=free_disa,
            is_binding_stable=True,
            is_centroid=True,
            length=1,
            has_polymerized_field=has_polymerized_field,
            polymerized_intervals=polymerized_intervals,
            live_enzymes=live_enzymes,
            live_bound=live_bound,
        )

    def _run_modification(
        self,
        *,
        store: ChromosomeStore,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        local_substrates: np.ndarray,
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
        dt: float,
        rate_scale: float,
        replay_next_damaged_bases: dict[tuple[int, int], int] | None,
    ) -> int:
        """Literal port of DNARepair.m:1500-1531 evolveState_Modification."""
        muni_sets = self._muni_site_sets(
            field_maps=field_maps,
            polymerized_intervals=polymerized_intervals,
            has_polymerized_field=has_polymerized_field,
        )
        candidates = muni_sets["hemiunmethylatedMunIRMSites"]
        if not candidates:
            return 0

        rx_idx = self._rm_muni_methylation_idx
        sub_cap = self._reaction_substrate_capacity(
            reaction_idx=rx_idx, local_substrates=local_substrates
        )
        if sub_cap <= 0:
            return 0

        if replay_next_damaged_bases is not None:
            m6 = int(self._m6ad_global_index)
            chosen = [
                coord
                for coord in candidates
                if int(replay_next_damaged_bases.get(coord, 0)) == m6
            ][:sub_cap]
            if not chosen:
                return 0
            for coord in chosen:
                field_maps["damagedBases"][coord] = m6
            local_substrates += float(len(chosen)) * self.reaction_small_molecule_stoich[:, rx_idx]
            return len(chosen)

        ez_cnt = float(live_enzymes[self._rm_typeii_enzyme_idx])
        if ez_cnt <= 0.0:
            return 0
        enz_cap = self._stochastic_round(
            ez_cnt * float(self.reaction_ub[rx_idx]) * dt * rate_scale
        )
        n_max = max(0, min(len(candidates), sub_cap, enz_cap))
        if n_max <= 0:
            return 0

        _, sel_coords = self._bind_protein_to_chromosome(
            store=store,
            candidates=candidates,
            enzyme_local_indices=[self._rm_typeii_enzyme_idx],
            max_bindings=n_max,
            is_binding_stable=False,
            is_centroid=True,
            length=1,
            has_polymerized_field=has_polymerized_field,
            polymerized_intervals=polymerized_intervals,
            live_enzymes=live_enzymes,
            live_bound=live_bound,
        )
        if not sel_coords:
            return 0

        for coord in sel_coords:
            field_maps["damagedBases"][coord] = int(self._m6ad_global_index)
        local_substrates += float(len(sel_coords)) * self.reaction_small_molecule_stoich[:, rx_idx]
        return len(sel_coords)

    def _run_restriction(
        self,
        *,
        store: ChromosomeStore,
        field_maps: dict[str, dict[tuple[int, int], int]],
        has_polymerized_field: bool,
        polymerized_intervals: dict[int, list[tuple[int, int]]],
        local_substrates: np.ndarray,
        live_enzymes: np.ndarray,
        live_bound: np.ndarray,
        dt: float,
        rate_scale: float,
        replay_next_strand_breaks: dict[tuple[int, int], int] | None,
    ) -> int:
        """Literal port of DNARepair.m:1533-1564 evolveState_Restriction."""
        muni_sets = self._muni_site_sets(
            field_maps=field_maps,
            polymerized_intervals=polymerized_intervals,
            has_polymerized_field=has_polymerized_field,
        )
        candidates = muni_sets["restrictableMunIRMSites"]
        if not candidates:
            return 0

        rx_idx = self._rm_muni_restriction_idx
        sub_cap = self._reaction_substrate_capacity(
            reaction_idx=rx_idx, local_substrates=local_substrates
        )
        if sub_cap <= 0:
            return 0

        if replay_next_strand_breaks is not None:
            chosen = [
                coord
                for coord in candidates
                if int(replay_next_strand_breaks.get(coord, 0)) != 0
            ][:sub_cap]
            if not chosen:
                return 0
            for coord in chosen:
                field_maps["strandBreaks"][coord] = 1
            local_substrates += float(len(chosen)) * self.reaction_small_molecule_stoich[:, rx_idx]
            return len(chosen)

        ez_cnt = float(live_enzymes[self._rm_typeii_enzyme_idx])
        if ez_cnt <= 0.0:
            return 0
        enz_cap = self._stochastic_round(
            ez_cnt * float(self.reaction_ub[rx_idx]) * dt * rate_scale
        )
        n_max = max(0, min(len(candidates), sub_cap, enz_cap))
        if n_max <= 0:
            return 0

        _, sel_coords = self._bind_protein_to_chromosome(
            store=store,
            candidates=candidates,
            enzyme_local_indices=[self._rm_typeii_enzyme_idx],
            max_bindings=n_max,
            is_binding_stable=False,
            is_centroid=True,
            length=1,
            has_polymerized_field=has_polymerized_field,
            polymerized_intervals=polymerized_intervals,
            live_enzymes=live_enzymes,
            live_bound=live_bound,
        )
        if not sel_coords:
            return 0

        for coord in sel_coords:
            field_maps["strandBreaks"][coord] = 1
        local_substrates += float(len(sel_coords)) * self.reaction_small_molecule_stoich[:, rx_idx]
        return len(sel_coords)

    # ---- Enzyme state readers & read-only sparse site projection ----

    def _enzyme_counts(self, states: dict[str, Any]) -> dict[str, float]:
        if "monomer_enzymes" in states and "complex_enzymes" in states:
            protein_counts = states["monomer_enzymes"]
            complex_counts = states["complex_enzymes"]
        else:
            protein_counts = states.get("protein", {}).get("counts", {})
            complex_counts = states.get("complex", {}).get("counts", {})
        if not isinstance(protein_counts, dict):
            protein_counts = {}
        if not isinstance(complex_counts, dict):
            complex_counts = {}

        missing_protein = [wid for wid in self.protein_enzyme_wids if wid not in protein_counts]
        missing_complex = [wid for wid in self.complex_enzyme_wids if wid not in complex_counts]
        if missing_protein or missing_complex:
            raise KeyError(
                "karr_dna_repair missing declared enzyme counts: "
                f"protein={missing_protein}, complex={missing_complex}"
            )

        out: dict[str, float] = {}
        for wid in self.protein_enzyme_wids:
            out[wid] = float(max(0.0, protein_counts[wid]))
        for wid in self.complex_enzyme_wids:
            out[wid] = float(max(0.0, complex_counts[wid]))
        return out

    def _bound_enzyme_counts(self, states: dict[str, Any]) -> dict[str, float]:
        bound_state = states.get("boundEnzymes", {})
        if not isinstance(bound_state, dict):
            bound_state = {}
        return {wid: float(max(0.0, bound_state.get(wid, 0.0))) for wid in self.enzyme_wids}

    def _damage_sites_from_sparse(self, chrom_state: dict[str, Any]) -> list[_DamageSite]:
        store = self._resolve_chromosome_store(chrom_state)
        out: list[_DamageSite] = []

        for field_name in ("damagedBases", "abasicSites", "damagedSugarPhosphates", "gapSites"):
            triplet = store.get_field(field_name)
            damage_type = {
                "damagedBases": "damaged_base",
                "abasicSites": "abasic_site",
                "damagedSugarPhosphates": "abasic_site",
                "gapSites": "single_strand_break",
            }[field_name]
            for position, strand, value in zip(
                triplet.positions.tolist(),
                triplet.strands.tolist(),
                triplet.values.tolist(),
                strict=False,
            ):
                if field_name == "damagedBases" and int(value) == int(self._m6ad_global_index):
                    continue
                site_id = f"{field_name}:{int(position)}:{int(strand)}"
                payload = {
                    "id": site_id,
                    "site_id": site_id,
                    "damage_type": damage_type,
                    "position": int(position),
                    "strand": int(strand),
                    "field_name": field_name,
                    "coordinates": [(int(position), int(strand))],
                    "value": int(value),
                }
                out.append(_DamageSite(site_id=site_id, damage_type=damage_type, payload=payload))

        strand_breaks = store.get_field("strandBreaks")
        break_values = {
            (int(position), int(strand)): int(value)
            for position, strand, value in zip(
                strand_breaks.positions.tolist(),
                strand_breaks.strands.tolist(),
                strand_breaks.values.tolist(),
                strict=False,
            )
        }
        seen_breaks: set[tuple[int, int]] = set()
        for (position, strand), value in sorted(break_values.items()):
            if (position, strand) in seen_breaks:
                continue
            paired_strand = strand + 1 if strand % 2 == 0 else strand - 1
            pair_key = (position, paired_strand)
            if pair_key in break_values:
                seen_breaks.add((position, strand))
                seen_breaks.add(pair_key)
                site_id = (
                    f"strandBreaks:{position}:{min(strand, paired_strand)}-"
                    f"{max(strand, paired_strand)}"
                )
                payload = {
                    "id": site_id,
                    "site_id": site_id,
                    "damage_type": "double_strand_break",
                    "position": int(position),
                    "field_name": "strandBreaks",
                    "coordinates": [(int(position), int(strand)), (int(position), int(paired_strand))],
                    "value": int(value) + int(break_values[pair_key]),
                }
                out.append(
                    _DamageSite(site_id=site_id, damage_type="double_strand_break", payload=payload)
                )
                continue

            seen_breaks.add((position, strand))
            site_id = f"strandBreaks:{position}:{strand}"
            payload = {
                "id": site_id,
                "site_id": site_id,
                "damage_type": "single_strand_break",
                "position": int(position),
                "strand": int(strand),
                "field_name": "strandBreaks",
                "coordinates": [(int(position), int(strand))],
                "value": int(value),
            }
            out.append(
                _DamageSite(site_id=site_id, damage_type="single_strand_break", payload=payload)
            )

        return out


class KarrDNARepairEvolutionStep(Step):
    """Execute Karr DNARepair.evolveState once per armed tick, after allocation."""

    name = "karr_dna_repair_evolution"
    defaults: dict[str, Any] = {"dna_repair_process": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        process = self.parameters.get("dna_repair_process")
        if not isinstance(process, KarrDNARepairProcess) or not bool(
            process.parameters.get("defer_evolution_to_step", False)
        ):
            raise ValueError(
                "KarrDNARepairEvolutionStep requires dna_repair_process: "
                "KarrDNARepairProcess(defer_evolution_to_step=True)"
            )
        self._dna_repair_process = process

    def ports_schema(self) -> dict[str, Any]:
        return self._dna_repair_process.evolution_ports_schema()

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        phase = states.get("phase", {})
        if not isinstance(phase, dict) or phase.get("request_ready") is not True:
            return {}
        dt = (
            float(timestep)
            if float(timestep) > 0.0
            else float(self._dna_repair_process.parameters["time_step"])
        )
        update = self._dna_repair_process.evolve_state(dt, states, include_requests=False)
        update.pop("enzymes", None)
        update["phase"] = {"request_ready": False}
        return update


__all__ = [
    "DNA_REPAIR_PHASE_STORE_KEY",
    "KarrDNARepairEvolutionStep",
    "KarrDNARepairProcess",
]
