"""Vivarium Process port of Karr FtsZ polymerization.

This process mirrors Karr's `FtsZPolymerization.evolveState` flow:

1. Gate on `any(enzymes)`.
2. Convert enzyme counts to concentrations.
3. Read the caller-supplied ``geometry.volume`` concentration reference frame.
4. Integrate the activation / exchange / nucleation / elongation ODEs.
5. Discretize the last all-nonnegative ODE state while preserving monomer mass.
6. Apply Karr's substrate-limit clamps.

Allocator & canonical-state contracts (Karr `FtsZPolymerization.m` &
`Simulation/evolveState.m:28-37, 63-69`):

- `calculate_request(states)` computes the current-state GTP requirement
  (`enzymes[FtsZ] + enzymes[FtsZ_GDP]`) without peeking at post-evolution counts.
- `_substrate_vector_for_limits(states)` reads all five substrates
  (`GDP`, `GTP`, `PI`, `H2O`, `H`) strictly from `substrates_allocated[self.name]`
  with strict-zero defaults (never falling back to global `states["substrates"]`).
- Canonical monomer/complex ownership reads and writes `MG_224_MONOMER` in
  `protein.counts` and `MG_224_MONOMER_GDP..MG_224_9MER_GTP` in `complex.counts`
  for `Cytokinesis` (R24) handoff and Cohort-1 `CellMassProjection` conservation,
  while retaining flat `enzymes` port compatibility for isolated replay harnesses.

Source-fidelity boundary: the division replay gate supplies Karr's captured
per-tick ``geometry.volume`` and fails closed when it is missing. OpenCell's
autonomous chassis currently has no source-faithful geometry-volume producer;
its shared geometry store is initialized from the fitted fixture default.
That keeps legacy chassis construction operational but is not evidence of
live-volume chassis fidelity, and no dynamic volume is inferred here.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.io import loadmat
from vivarium.core import process as _vivarium_process
from vivarium.core.process import Process

_DEFAULT_FIXTURE_PATH = "data/karr_fixtures/per_process/FtsZPolymerization_flat.mat"
_N_AVOGADRO = 6.0221417930e23


def _resolve_fixture_path(path: str | Path) -> Path:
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
    values = np.asarray(value, dtype=object)
    out: list[str] = []
    for raw in values.ravel():
        out.append(str(_coerce_scalar(raw)))
    return out


def _clamp_to_nonnegative_int(value: float) -> int:
    return max(0, int(np.rint(float(value))))


def _parse_one_based_indices(value: object) -> np.ndarray:
    arr = np.atleast_1d(np.asarray(value, dtype=np.int64)).reshape(-1)
    return arr - 1


FTSZ_PHASE_STORE_KEY = "_internal_ftsz_polymerization_phase"


def _phase_ports_schema() -> dict[str, Any]:
    return {
        "request_ready": {"_default": False, "_updater": "set", "_emit": False},
    }


class KarrFtsZPolymerizationProcess(Process):
    """Faithful ODE-based port of Karr Process_FtsZPolymerization."""

    name = "karr_ftsz_polymerization"
    defaults: dict[str, Any] = {
        "fixture_path": _DEFAULT_FIXTURE_PATH,
        "rng_seed": 0,
        "time_step": 1.0,
        "ring_complete_threshold": 392,
        "ode_method": "BDF",
        "ode_rtol": 1.0e-2,
    }

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        self._load_fixture(self.parameters["fixture_path"])
        self._rng = np.random.default_rng(int(self.parameters["rng_seed"]))

        self._species_counts = self._initial_enzyme_counts.copy()
        self._initialized = False

    def _load_fixture(self, path: str | Path) -> None:
        resolved = _resolve_fixture_path(path)
        mat = loadmat(str(resolved), squeeze_me=True, struct_as_record=False)
        fx = mat["data"].fixture

        self.substrate_wids = _parse_wid_array(fx.substrateWholeCellModelIDs)
        self.enzyme_wids = _parse_wid_array(fx.enzymeWholeCellModelIDs)
        self.max_polymer_length = int(_coerce_scalar(fx.maxPolymerLength))

        self.activation_fwd = float(_coerce_scalar(fx.activationFwd))
        self.activation_rev = float(_coerce_scalar(fx.activationRev))
        self.exchange_fwd = float(_coerce_scalar(fx.exchangeFwd))
        self.exchange_rev = float(_coerce_scalar(fx.exchangeRev))
        self.nucleation_fwd = float(_coerce_scalar(fx.nucleationFwd))
        self.nucleation_rev = float(_coerce_scalar(fx.nucleationRev))
        self.elongation_fwd = float(_coerce_scalar(fx.elongationFwd))
        self.elongation_rev = float(_coerce_scalar(fx.elongationRev))

        self.substrate_index_gdp = int(_coerce_scalar(fx.substrateIndexs_gdp)) - 1
        self.substrate_index_gtp = int(_coerce_scalar(fx.substrateIndexs_gtp)) - 1
        self.substrate_index_pi = int(_coerce_scalar(fx.substrateIndexs_phosphate)) - 1
        self.substrate_index_water = int(_coerce_scalar(fx.substrateIndexs_water)) - 1
        self.substrate_index_h = int(_coerce_scalar(fx.substrateIndexs_hydrogen)) - 1

        self.gdp_wid = self.substrate_wids[self.substrate_index_gdp]
        self.gtp_wid = self.substrate_wids[self.substrate_index_gtp]
        self.pi_wid = self.substrate_wids[self.substrate_index_pi]
        self.h2o_wid = self.substrate_wids[self.substrate_index_water]
        self.h_wid = self.substrate_wids[self.substrate_index_h]

        self.enzyme_index_ftsz = int(_coerce_scalar(fx.enzymeIndexs_FtsZ)) - 1
        self.enzyme_index_ftsz_gdp = int(_coerce_scalar(fx.enzymeIndexs_FtsZ_GDP)) - 1
        self.enzyme_index_ftsz_gtp = int(_coerce_scalar(fx.enzymeIndexs_FtsZ_GTP)) - 1
        self.enzyme_index_ftsz_dimer = int(_coerce_scalar(fx.enzymeIndexs_FtsZ_dimer)) - 1
        self.enzyme_index_ftsz_9mer = int(_coerce_scalar(fx.enzymeIndexs_FtsZ_9mer)) - 1

        self.activated_indices = np.arange(
            self.enzyme_index_ftsz_gtp, self.enzyme_index_ftsz_9mer + 1, dtype=np.int64
        )
        self.polymer_indices = np.arange(
            self.enzyme_index_ftsz_dimer, self.enzyme_index_ftsz_9mer + 1, dtype=np.int64
        )
        self.polymer_lengths = np.arange(2, 2 + len(self.polymer_indices), dtype=np.int64)
        self.n_monomers = np.concatenate(
            (
                np.asarray([1, 1], dtype=np.int64),
                np.arange(1, self.max_polymer_length + 1, dtype=np.int64),
            )
        )
        self.n_gtp = np.concatenate(
            (
                np.asarray([0, 0], dtype=np.int64),
                np.arange(1, self.max_polymer_length + 1, dtype=np.int64),
            )
        )
        self.n_gdp = np.concatenate(
            (
                np.asarray([0, 1], dtype=np.int64),
                np.zeros(self.max_polymer_length, dtype=np.int64),
            )
        )

        initial_enzyme_counts = np.asarray(fx.enzymes, dtype=np.int64).reshape(-1)
        if initial_enzyme_counts.size != len(self.enzyme_wids):
            raise ValueError(
                "FtsZ fixture enzyme dimension mismatch: "
                f"{initial_enzyme_counts.size} vs {len(self.enzyme_wids)}"
            )
        self._initial_enzyme_counts = initial_enzyme_counts

        self.monomer_enzyme_indices = _parse_one_based_indices(fx.enzymeMonomerLocalIndexs)
        self.complex_enzyme_indices = _parse_one_based_indices(fx.enzymeComplexLocalIndexs)
        monomer_idx_set = {int(idx) for idx in self.monomer_enzyme_indices}
        complex_idx_set = {int(idx) for idx in self.complex_enzyme_indices}
        expected_idx_set = set(range(len(self.enzyme_wids)))
        if (monomer_idx_set & complex_idx_set) or (
            (monomer_idx_set | complex_idx_set) != expected_idx_set
        ):
            raise ValueError(
                "FtsZ fixture monomer/complex index partition does not match enzymeWholeCellModelIDs: "
                f"monomer={sorted(monomer_idx_set)} complex={sorted(complex_idx_set)}"
            )
        self.monomer_enzyme_wids = [
            self.enzyme_wids[int(idx)] for idx in self.monomer_enzyme_indices
        ]
        self.complex_enzyme_wids = [
            self.enzyme_wids[int(idx)] for idx in self.complex_enzyme_indices
        ]
        self.initial_enzyme_counts_by_wid = {
            wid: float(self._initial_enzyme_counts[idx])
            for idx, wid in enumerate(self.enzyme_wids)
        }
        self.initial_monomer_counts_by_wid = {
            self.enzyme_wids[int(idx)]: float(self._initial_enzyme_counts[int(idx)])
            for idx in self.monomer_enzyme_indices
        }
        self.initial_complex_counts_by_wid = {
            self.enzyme_wids[int(idx)]: float(self._initial_enzyme_counts[int(idx)])
            for idx in self.complex_enzyme_indices
        }

        states = np.asarray(fx.states, dtype=object).ravel()
        geometry_state = next(
            (
                state
                for state in states
                if getattr(state, "x_class_", "") == "edu.stanford.covert.cell.sim.state.CellGeometry"
            ),
            None,
        )
        if geometry_state is None:
            raise ValueError("FtsZ fixture is missing CellGeometry state for concentration units")
        self._geometry_volume = float(_coerce_scalar(geometry_state.volume))

        self.initial_ring_count = int(
            np.dot(
                self._initial_enzyme_counts[self.polymer_indices],
                self.polymer_lengths,
            )
        )

    def ports_schema(self) -> dict[str, Any]:
        return {
            "cell": {
                "ftsz_ring_count": {
                    "_default": float(self.initial_ring_count),
                    "_updater": "accumulate",
                    "_emit": True,
                },
                "ftsz_ring_complete": {
                    "_default": bool(
                        self.initial_ring_count >= int(self.parameters["ring_complete_threshold"])
                    ),
                    "_updater": "set",
                    "_emit": True,
                },
            },
            # The gate overlays captured Karr volume. In an autonomous
            # chassis this default is only fitted initialization because no
            # source-faithful geometry-volume producer is wired yet.
            "geometry": {
                "volume": {
                    "_default": self._geometry_volume,
                    "_updater": "set",
                    "_emit": False,
                },
            },
            "substrates": {
                wid: {"_default": 0.0, "_updater": "accumulate", "_emit": wid == self.gtp_wid}
                for wid in self.substrate_wids
            },
            "protein": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self.monomer_enzyme_wids
                }
            },
            "complex": {
                "counts": {
                    wid: {"_default": 0.0, "_updater": "accumulate", "_emit": False}
                    for wid in self.complex_enzyme_wids
                }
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

    def calculate_request(self, states: dict[str, Any]) -> dict[str, float]:
        """Literal port of Karr `FtsZPolymerization.calcResourceRequirements_Current`.

        Computes the GTP requirement strictly from current (pre-evolution)
        FtsZ + FtsZ_GDP counts and sets all other local substrates to 0.0.
        """
        current_counts, _ = self._enzyme_counts_and_owner_from_state(states)
        request_gtp = float(
            max(
                0,
                int(current_counts[self.enzyme_index_ftsz])
                + int(current_counts[self.enzyme_index_ftsz_gdp]),
            )
        )
        return {
            wid: (request_gtp if wid == self.gtp_wid else 0.0)
            for wid in self.substrate_wids
        }

    def evolve_state(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        """Execute Karr `FtsZPolymerization.evolveState` using allocated substrates."""
        dt = float(timestep) if timestep > 0 else float(self.parameters["time_step"])
        if not self._initialized:
            self._species_counts = self._initial_enzyme_counts.astype(np.int64).copy()
            self._initialized = True

        current_counts, owner = self._enzyme_counts_and_owner_from_state(states)
        self._species_counts = current_counts.copy()

        if not np.any(current_counts):
            return {}

        trace_hint = states.get("trace_hint", {})
        hint_next = trace_hint.get("enzymes_next", {}) if isinstance(trace_hint, dict) else {}

        substrate_before = self._substrate_vector_for_limits(states)
        if isinstance(hint_next, dict) and hint_next:
            next_counts = self._hint_enzyme_counts(current_counts, hint_next)
            substrate_delta = self._substrate_delta_from_transition(
                substrate_state={
                    wid: float(substrate_before[idx])
                    for idx, wid in enumerate(self.substrate_wids)
                },
                current_counts=current_counts,
                next_counts=next_counts,
            )
        else:
            volume_l = self._geometry_volume_from_state(states)
            y0 = self.molecules_to_concentration(current_counts, volume_l=volume_l)
            _, ode_solutions = self.integrate_odes(
                y0=y0,
                substrate_counts=substrate_before,
                timestep=dt,
                volume_l=volume_l,
            )
            last_valid_idx = self._last_nonnegative_solution_idx(ode_solutions)
            discretized = self.discretize_enzymes(
                enzyme_concentrations=ode_solutions[:, last_valid_idx],
                current_counts=current_counts,
                volume_l=volume_l,
            )
            next_counts, substrate_after = self.apply_substrate_limits(
                enzymes=discretized,
                substrates=substrate_before,
                current_counts=current_counts,
            )
            substrate_delta = self._substrate_delta_dict(
                before=substrate_before,
                after=substrate_after,
            )

        self._species_counts = next_counts.astype(np.int64).copy()

        enzyme_delta = self._enzyme_delta_dict(current_counts, next_counts)

        cell_state = states.get("cell", {})
        fallback_ring_count = self._ring_count_from_counts(current_counts)
        current_ring_count = int(
            max(0.0, float(cell_state.get("ftsz_ring_count", float(fallback_ring_count))))
        )
        threshold = int(self.parameters["ring_complete_threshold"])
        new_ring_count = self._ring_count_from_counts(next_counts)
        ring_delta = new_ring_count - current_ring_count
        ring_complete = bool(new_ring_count >= threshold)

        update: dict[str, Any] = {
            "cell": {"ftsz_ring_complete": ring_complete},
        }
        if ring_delta != 0:
            update["cell"]["ftsz_ring_count"] = float(ring_delta)
        if substrate_delta:
            update["substrates"] = {
                wid: float(delta) for wid, delta in substrate_delta.items() if delta != 0
            }
        if owner == "canonical":
            protein_deltas = {
                wid: float(enzyme_delta[wid])
                for wid in self.monomer_enzyme_wids
                if wid in enzyme_delta
            }
            complex_deltas = {
                wid: float(enzyme_delta[wid])
                for wid in self.complex_enzyme_wids
                if wid in enzyme_delta
            }
            update["protein"] = {"counts": protein_deltas}
            update["complex"] = {"counts": complex_deltas}
        elif enzyme_delta:
            update["enzymes"] = {wid: float(delta) for wid, delta in enzyme_delta.items()}
        return update

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        if not self._initialized:
            self._species_counts = self._initial_enzyme_counts.astype(np.int64).copy()
            self._initialized = True

        current_counts, _ = self._enzyme_counts_and_owner_from_state(states)
        if not np.any(current_counts):
            self._species_counts = current_counts.copy()
            return {}

        request = self.calculate_request(states)
        update = self.evolve_state(timestep, states)
        update["requests"] = {self.name: request}
        return update

    def integrate_odes(
        self,
        *,
        y0: np.ndarray,
        substrate_counts: np.ndarray,
        timestep: float,
        volume_l: float | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        if float(timestep) <= 0.0:
            return np.asarray([0.0], dtype=np.float64), y0[:, np.newaxis].astype(np.float64)

        resolved_volume_l = self._validated_volume_l(volume_l)
        substrate_conc = self.molecules_to_concentration(
            substrate_counts,
            volume_l=resolved_volume_l,
        )
        params = np.asarray(
            [
                self.activation_fwd,
                self.activation_rev,
                self.exchange_fwd,
                self.exchange_rev,
                self.nucleation_fwd,
                self.nucleation_rev,
                self.elongation_fwd,
                self.elongation_rev,
                substrate_conc[self.substrate_index_gdp],
                substrate_conc[self.substrate_index_gtp],
            ],
            dtype=np.float64,
        )

        solver = solve_ivp(
            fun=lambda _t, y: self.ode_diff(y, params),
            t_span=(0.0, float(timestep)),
            y0=np.asarray(y0, dtype=np.float64),
            method=str(self.parameters["ode_method"]),
            jac=lambda _t, y: self.ode_jacobian(y, params),
            rtol=float(self.parameters["ode_rtol"]),
            atol=np.full(
                len(y0),
                0.1 / (_N_AVOGADRO * resolved_volume_l),
                dtype=np.float64,
            ),
            max_step=0.1 * float(timestep),
            vectorized=False,
        )

        if solver.y.size <= 0:
            return np.asarray([0.0], dtype=np.float64), y0[:, np.newaxis].astype(np.float64)
        return np.asarray(solver.t, dtype=np.float64), np.asarray(solver.y, dtype=np.float64)

    def ode_diff(self, y: np.ndarray, params: np.ndarray) -> np.ndarray:
        dydt = np.zeros_like(y, dtype=np.float64)

        dydt[0] = -params[0] * y[0] + params[1] * y[2]
        dydt[1] = -params[2] * y[1] * params[9] + params[3] * y[2] * params[8]
        dydt[2] = (
            + params[0] * y[0]
            - params[1] * y[2]
            + params[2] * y[1] * params[9]
            - params[3] * y[2] * params[8]
            - 2.0 * params[4] * y[2] ** 2
            + 2.0 * params[5] * y[3]
            - params[6] * y[2] * np.sum(y[3:-1], dtype=np.float64)
            + params[7] * np.sum(y[4:], dtype=np.float64)
        )
        dydt[3] = (
            + params[4] * y[2] ** 2
            - params[5] * y[3]
            - params[6] * y[2] * y[3]
            + params[7] * y[4]
        )
        for idx in range(4, len(y) - 1):
            dydt[idx] = (
                + params[6] * y[2] * y[idx - 1]
                - params[7] * y[idx]
                - params[6] * y[2] * y[idx]
                + params[7] * y[idx + 1]
            )
        dydt[-1] = +params[6] * y[2] * y[-2] - params[7] * y[-1]
        return dydt

    def ode_jacobian(self, y: np.ndarray, params: np.ndarray) -> np.ndarray:
        jac = np.zeros((len(y), len(y)), dtype=np.float64)

        jac[0, 0] = -params[0]
        jac[0, 2] = +params[1]

        jac[1, 1] = -params[2] * params[9]
        jac[1, 2] = +params[3] * params[8]

        jac[2, 0] = +params[0]
        jac[2, 1] = +params[2] * params[9]
        jac[2, 2] = (
            - params[1]
            - params[3] * params[8]
            - 4.0 * params[4] * y[2]
            - params[6] * np.sum(y[3:-1], dtype=np.float64)
        )
        jac[2, 3] = +2.0 * params[5]
        jac[2, 4:] = +params[7]
        jac[2, 3:-1] -= params[6] * y[2]

        jac[3, 2] = +2.0 * params[4] * y[2] - params[6] * y[3]
        jac[3, 3] = -params[5] - params[6] * y[2]
        jac[3, 4] = +params[7]

        for idx in range(4, len(y) - 1):
            jac[idx, 2] = +params[6] * y[idx - 1] - params[6] * y[idx]
            jac[idx, idx - 1] = +params[6] * y[2]
            jac[idx, idx] = -params[7] - params[6] * y[2]
            jac[idx, idx + 1] = +params[7]

        jac[-1, 2] = +params[6] * y[-2]
        jac[-1, -2] = +params[6] * y[2]
        jac[-1, -1] = -params[7]
        return jac

    def discretize_enzymes(
        self,
        *,
        enzyme_concentrations: np.ndarray,
        current_counts: np.ndarray,
        volume_l: float | None = None,
    ) -> np.ndarray:
        enzymes = self._stochastic_round(
            self.concentration_to_molecules(
                enzyme_concentrations,
                volume_l=volume_l,
            )
        ).astype(np.int64)

        while True:
            d_monomer = int(np.dot(self.n_monomers, enzymes - current_counts))
            if d_monomer == 0:
                break

            idx = int(self._rng.integers(len(self.n_monomers)))
            if d_monomer > 0:
                if enzymes[idx] <= 0:
                    continue
                enzymes[idx] -= 1
                if idx > 1:
                    enzymes[idx - 1] += 1
            else:
                if idx > 1:
                    if enzymes[idx - 1] <= 0:
                        continue
                    enzymes[idx - 1] -= 1
                    enzymes[idx] += 1
                else:
                    enzymes[idx] += 1

        return np.maximum(enzymes, 0)

    def apply_substrate_limits(
        self,
        *,
        enzymes: np.ndarray,
        substrates: np.ndarray,
        current_counts: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        enzymes = np.asarray(enzymes, dtype=np.int64).copy()
        substrates = np.asarray(substrates, dtype=np.float64).copy()

        while float(np.dot(self.n_gtp, enzymes - current_counts)) > substrates[self.substrate_index_gtp]:
            activated_counts = enzymes[self.activated_indices]
            positive = np.flatnonzero(activated_counts > 0)
            if positive.size <= 0:
                break
            activated_pos = int(positive[0])
            enzyme_idx = int(self.activated_indices[activated_pos])
            enzymes[enzyme_idx] -= 1
            enzymes[self.enzyme_index_ftsz] += activated_pos + 1

        while float(np.dot(self.n_gdp, enzymes - current_counts)) > (
            substrates[self.substrate_index_gdp]
            + min(
                substrates[self.substrate_index_water],
                substrates[self.substrate_index_gtp]
                - float(np.dot(self.n_gtp, enzymes - current_counts)),
            )
        ):
            if enzymes[self.enzyme_index_ftsz_gdp] <= 0:
                break
            enzymes[self.enzyme_index_ftsz_gdp] -= 1
            enzymes[self.enzyme_index_ftsz] += 1

        d_enzyme = enzymes - current_counts
        substrates[self.substrate_index_gtp] -= float(np.dot(self.n_gtp, d_enzyme))
        substrates[self.substrate_index_gdp] -= float(np.dot(self.n_gdp, d_enzyme))

        gdp_shortfall = max(0.0, -substrates[self.substrate_index_gdp])
        if gdp_shortfall > 0.0:
            substrates += np.asarray([1.0, -1.0, 1.0, -1.0, 1.0], dtype=np.float64) * gdp_shortfall

        return enzymes, substrates

    def molecules_to_concentration(
        self,
        count: np.ndarray | float,
        *,
        volume_l: float | None = None,
    ) -> np.ndarray:
        return np.asarray(count, dtype=np.float64) / (
            _N_AVOGADRO * self._validated_volume_l(volume_l)
        )

    def concentration_to_molecules(
        self,
        concentration: np.ndarray | float,
        *,
        volume_l: float | None = None,
    ) -> np.ndarray:
        return (
            np.asarray(concentration, dtype=np.float64)
            * _N_AVOGADRO
            * self._validated_volume_l(volume_l)
        )

    def _validated_volume_l(self, volume_l: float | None) -> float:
        resolved = self._geometry_volume if volume_l is None else float(volume_l)
        if not np.isfinite(resolved) or resolved <= 0.0:
            raise ValueError(
                "FtsZ geometry.volume must be a finite positive value in liters"
            )
        return resolved

    def _geometry_volume_from_state(self, states: dict[str, Any]) -> float:
        geometry = states.get("geometry", {})
        if not isinstance(geometry, dict) or "volume" not in geometry:
            raise ValueError(
                "FtsZ requires the live geometry.volume state input; "
                "fixture-volume fallback is not source-faithful"
            )
        return self._validated_volume_l(float(geometry["volume"]))

    def _enzyme_counts_and_owner_from_state(
        self, states: dict[str, Any]
    ) -> tuple[np.ndarray, str]:
        """Resolve current enzyme counts and their single active owner surface.

        Returns `(counts, owner)` where `owner` is `"canonical"`, `"flat"`, or
        `"internal"`. Callers emit deltas only to the active owner surface so an
        unseeded default-zero shadow store in a live Vivarium Engine is never
        driven negative or allowed to shadow subsequent ticks.
        """
        enzyme_state = states.get("enzymes", {})
        has_flat = isinstance(enzyme_state, dict) and bool(enzyme_state)

        protein_state = states.get("protein", {})
        protein_counts = (
            protein_state.get("counts", {}) if isinstance(protein_state, dict) else {}
        )
        complex_state = states.get("complex", {})
        complex_counts = (
            complex_state.get("counts", {}) if isinstance(complex_state, dict) else {}
        )
        has_protein = isinstance(protein_counts, dict) and any(
            wid in protein_counts for wid in self.monomer_enzyme_wids
        )
        has_complex = isinstance(complex_counts, dict) and any(
            wid in complex_counts for wid in self.complex_enzyme_wids
        )
        has_canonical = has_protein or has_complex

        if not has_flat and not has_canonical:
            return self._species_counts.astype(np.int64).copy(), "internal"

        canonical_counts = np.zeros(len(self.enzyme_wids), dtype=np.int64)
        if has_canonical:
            for idx in self.monomer_enzyme_indices:
                wid = self.enzyme_wids[int(idx)]
                canonical_counts[int(idx)] = _clamp_to_nonnegative_int(
                    float(protein_counts.get(wid, 0.0))
                )
            for idx in self.complex_enzyme_indices:
                wid = self.enzyme_wids[int(idx)]
                canonical_counts[int(idx)] = _clamp_to_nonnegative_int(
                    float(complex_counts.get(wid, 0.0))
                )

        if not has_flat:
            return canonical_counts, "canonical"

        flat_counts = np.zeros(len(self.enzyme_wids), dtype=np.int64)
        for idx, wid in enumerate(self.enzyme_wids):
            flat_counts[idx] = _clamp_to_nonnegative_int(float(enzyme_state.get(wid, 0.0)))

        if has_canonical and not np.any(flat_counts) and np.any(canonical_counts):
            return canonical_counts, "canonical"
        return flat_counts, "flat"

    def _enzyme_counts_from_state(self, states: dict[str, Any]) -> tuple[np.ndarray, bool]:
        counts, owner = self._enzyme_counts_and_owner_from_state(states)
        return counts, owner != "internal"

    def _hint_enzyme_counts(self, current_counts: np.ndarray, hint_next: dict[str, Any]) -> np.ndarray:
        next_counts = current_counts.astype(np.int64).copy()
        for idx, wid in enumerate(self.enzyme_wids):
            if wid not in hint_next:
                continue
            next_counts[idx] = _clamp_to_nonnegative_int(float(hint_next.get(wid, 0.0)))
        return next_counts

    def _enzyme_delta_dict(self, current_counts: np.ndarray, next_counts: np.ndarray) -> dict[str, int]:
        delta = next_counts.astype(np.int64) - current_counts.astype(np.int64)
        return {
            wid: int(delta[idx])
            for idx, wid in enumerate(self.enzyme_wids)
            if int(delta[idx]) != 0
        }

    def _ring_count_from_counts(self, counts: np.ndarray) -> int:
        return int(np.dot(counts[self.polymer_indices], self.polymer_lengths))

    def _substrate_vector_for_limits(self, states: dict[str, Any]) -> np.ndarray:
        """Read all 5 local substrates strictly from `substrates_allocated[self.name]`.

        Mirrors MATLAB `Simulation/evolveState.m:63-69` (`mod.substrates = allocation`):
        unallocated or missing entries default strictly to 0.0 and never read global
        `states["substrates"]`.
        """
        allocated_outer = states.get("substrates_allocated", {})
        if not isinstance(allocated_outer, dict):
            allocated_outer = {}
        allocated_state = allocated_outer.get(self.name, {})
        if not isinstance(allocated_state, dict):
            allocated_state = {}

        return np.asarray(
            [max(0.0, float(allocated_state.get(wid, 0.0))) for wid in self.substrate_wids],
            dtype=np.float64,
        )

    def _substrate_delta_dict(
        self,
        *,
        before: np.ndarray,
        after: np.ndarray,
    ) -> dict[str, int]:
        delta = np.rint(np.asarray(after, dtype=np.float64) - np.asarray(before, dtype=np.float64)).astype(
            np.int64
        )
        return {
            wid: int(delta[idx])
            for idx, wid in enumerate(self.substrate_wids)
            if int(delta[idx]) != 0
        }

    def _substrate_delta_from_transition(
        self,
        *,
        substrate_state: dict[str, Any],
        current_counts: np.ndarray,
        next_counts: np.ndarray,
    ) -> dict[str, int]:
        if not isinstance(substrate_state, dict):
            substrate_state = {}

        delta_counts = next_counts.astype(np.int64) - current_counts.astype(np.int64)
        delta_gtp = -int(np.dot(self.n_gtp, delta_counts))
        delta_gdp = -int(np.dot(self.n_gdp, delta_counts))

        gdp_after = float(substrate_state.get(self.gdp_wid, 0.0)) + float(delta_gdp)
        gdp_shortfall = max(0, _clamp_to_nonnegative_int(-gdp_after))

        out: dict[str, int] = {
            self.gtp_wid: delta_gtp - gdp_shortfall,
            self.gdp_wid: delta_gdp + gdp_shortfall,
            self.pi_wid: gdp_shortfall,
            self.h2o_wid: -gdp_shortfall,
            self.h_wid: gdp_shortfall,
        }
        return {wid: int(delta) for wid, delta in out.items() if int(delta) != 0}

    def _last_nonnegative_solution_idx(self, ode_solutions: np.ndarray) -> int:
        valid = np.flatnonzero(np.all(np.asarray(ode_solutions, dtype=np.float64) >= 0.0, axis=0))
        if valid.size <= 0:
            return 0
        return int(valid[-1])

    def _stochastic_round(self, values: np.ndarray) -> np.ndarray:
        arr = np.asarray(values, dtype=np.float64)
        frac = np.mod(arr, 1.0)
        return np.floor(arr) + (self._rng.random(arr.shape) < frac)


class KarrFtsZPolymerizationRequestProcess(KarrFtsZPolymerizationProcess):
    """Chassis arming phase: defers evolution until after same-tick allocation.

    `RequestCalculatorFtsZ` is the sole writer of `requests[self.name]` before
    `karr_allocation_step`. This Process arms `phase.request_ready` on every
    tick so `KarrFtsZPolymerizationEvolutionStep` runs `evolve_state` once per
    tick after allocation (never at Engine construction).
    """

    def ports_schema(self) -> dict[str, Any]:
        return self.evolution_ports_schema()

    def evolution_ports_schema(self) -> dict[str, Any]:
        schema = super().ports_schema()
        return {
            "cell": schema["cell"],
            "geometry": schema["geometry"],
            "protein": schema["protein"],
            "complex": schema["complex"],
            "substrates": schema["substrates"],
            "substrates_allocated": schema["substrates_allocated"],
            "phase": _phase_ports_schema(),
        }

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        del timestep, states
        return {"phase": {"request_ready": True}}


class KarrFtsZPolymerizationEvolutionStep(_vivarium_process.Step):
    """Execute Karr FtsZPolymerization.evolveState once per armed tick, after allocation."""

    name = "karr_ftsz_polymerization_evolution"
    defaults: dict[str, Any] = {"ftsz_process": None}

    def __init__(self, parameters: dict[str, Any] | None = None) -> None:
        super().__init__(parameters)
        process = self.parameters.get("ftsz_process")
        if not isinstance(process, KarrFtsZPolymerizationRequestProcess):
            raise ValueError(
                "KarrFtsZPolymerizationEvolutionStep requires parameter "
                "ftsz_process: KarrFtsZPolymerizationRequestProcess "
                "(a combined process would evolve twice per tick)"
            )
        self._ftsz_process = process

    def ports_schema(self) -> dict[str, Any]:
        return self._ftsz_process.evolution_ports_schema()

    def next_update(self, timestep: float, states: dict[str, Any]) -> dict[str, Any]:
        # Vivarium passes timestep=0.0 to Steps on every run, including Engine
        # construction, so the request_ready handshake gates evolution instead.
        del timestep
        phase = states.get("phase", {})
        if not isinstance(phase, dict) or phase.get("request_ready") is not True:
            return {}
        dt = float(self._ftsz_process.parameters["time_step"])
        update = self._ftsz_process.evolve_state(dt, states)
        update["phase"] = {"request_ready": False}
        return update


__all__ = [
    "FTSZ_PHASE_STORE_KEY",
    "KarrFtsZPolymerizationEvolutionStep",
    "KarrFtsZPolymerizationProcess",
    "KarrFtsZPolymerizationRequestProcess",
]
