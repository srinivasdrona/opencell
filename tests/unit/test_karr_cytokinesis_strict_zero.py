from __future__ import annotations

from typing import Any

from opencell.vivarium.karr_cytokinesis import KarrCytokinesisProcess


class _GuardedSubstrates(dict[str, float]):
    def __init__(self, values: dict[str, float], blocked_wid: str) -> None:
        super().__init__(values)
        self._blocked_wid = blocked_wid

    def get(self, key: str, default: Any = None) -> Any:
        if key == self._blocked_wid:
            raise AssertionError(f"strict-zero violation: global substrate read for {key}")
        return super().get(key, default)


def test_karr_cytokinesis_strict_zero_no_global_fallback() -> None:
    process = KarrCytokinesisProcess(
        {
            "rate_filament_binding_membrane": 0.0,
            "rate_filament_dissociation": 0.0,
            "rate_ftsz_gtp_hydrolysis": 1.0,
        }
    )

    num_edges = process.calc_num_edges(
        process.initial_pinched_diameter, process.default_filament_length_nm
    )
    substrate_values = {wid: 0.0 for wid in process._substrate_wids}
    substrate_values[process.water_wid] = 10_000.0
    guarded_substrates = _GuardedSubstrates(substrate_values, process.water_wid)

    state = {
        "cell": {
            "ftsz_ring_complete": True,
            "division_progress": 0.0,
            "division_complete": False,
        },
        "chromosome": {"segregation_progress": 1.0, "segregated": True},
        "geometry": {
            "width": process.initial_width,
            "pinchedDiameter": process.initial_pinched_diameter,
            "pinched": False,
        },
        "ftsZRing": {
            "numEdges": num_edges,
            "numEdgesOneStraight": 0,
            "numEdgesTwoStraight": num_edges,
            "numEdgesTwoBent": 0,
            "numResidualBent": 0,
            "numFtsZSubunitsPerFilament": process.num_ftsz_subunits_per_filament,
            "filamentLengthInNm": process.default_filament_length_nm,
        },
        "enzymes": {wid: 0.0 for wid in process.fixture_enzyme_wids},
        "boundEnzymes": {
            process.fixture_enzyme_wids[process.enzyme_index_ftsz_gtp_polymer]: float(
                2 * num_edges
            ),
        },
        "substrates": guarded_substrates,
        "requests": {process.name: {process.water_wid: 0.0}},
        "substrates_allocated": {process.name: {process.water_wid: 0.0}},
    }

    update = process.next_update(1.0, state)

    assert abs(float(update.get("cell", {}).get("division_progress", 0.0))) <= 1.0e-12
    assert abs(float(update.get("substrates", {}).get(process.water_wid, 0.0))) <= 1.0e-12
    assert update["ftsZRing"]["numEdgesTwoStraight"] == num_edges
    assert update["ftsZRing"]["numEdgesTwoBent"] == 0
