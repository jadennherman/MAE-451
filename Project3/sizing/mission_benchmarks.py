"""Matched-route definitions and shared mission comparison metrics."""

from dataclasses import dataclass

from Project3.sizing.sizing_model import Mission, MissionModel, MissionSensitivity
from Project3.weights.weights_model import estimate_empty


KG_PER_US_GAL = 6.55 * 0.45359237
TARGET_SAVING = 0.05


@dataclass(frozen=True)
class Benchmark:
    route: str
    distance_nm: int
    alternate_nm: int
    a320neo_us_gal: int
    b737_8_us_gal: int
    a320neo_block_min: int
    b737_8_block_min: int

    def mission(self):
        return Mission(range_nm=self.distance_nm, alternate_nm=self.alternate_nm, passengers=150,
                       alternate_cruise_ft=6000, alternate_cruise_mach=.38)


BENCHMARKS = (
    Benchmark("BOS–CVG", 831, 57, 1454, 1500, 150, 156),
    Benchmark("BOS–MIA", 1272, 47, 2115, 2154, 208, 213),
    Benchmark("BOS–SEA", 2517, 64, 4182, 4218, 376, 379),
)
PRIMARY = BENCHMARKS[1]


def close_mission(geometry, mission, sensitivity=MissionSensitivity(), *, airframe_mass=None):
    model = MissionModel(geometry, mission, sensitivity, airframe_sizing_mass_kg=airframe_mass)
    # Seed near the fuel needed for the route. A full-tank cruise entry can
    # exceed the thrust rating even when the actual short mission can close.
    empty = sum(item.mass_kg for item in estimate_empty(geometry, model.weights))
    start = empty + model.payload_kg + sensitivity.empty_mass_allowance_kg + 5 * mission.range_nm
    summary, _, _ = model.close(initial_takeoff_kg=start)
    return model, summary


def block_metrics(benchmark, model, summary):
    fuel_kg = sum(summary[key] for key in ("primary_trip_fuel_kg", "taxi_out_fuel_kg", "taxi_in_fuel_kg"))
    fuel_gal = fuel_kg / KG_PER_US_GAL
    competitor = min(benchmark.a320neo_us_gal, benchmark.b737_8_us_gal)
    return {
        "block_fuel_kg": fuel_kg, "block_fuel_us_gal": fuel_gal,
        "block_minutes": summary["primary_block_min"],
        "saving_vs_better_incumbent_pct": 100 * (1 - fuel_gal / competitor),
        "meets_5pct_fuel_goal": fuel_gal <= (1 - TARGET_SAVING) * competitor,
        "block_fuel_us_gal_per_available_seat_nm": fuel_gal / (len(model.seats) * benchmark.distance_nm),
        "passenger_payload_kg": model.payload_kg, "installed_seats": len(model.seats),
        "takeoff_mass_kg": summary["takeoff_mass_kg"], "operating_empty_mass_kg": summary["operating_empty_mass_kg"],
        "primary_landing_mass_kg": summary["primary_landing_mass_kg"],
        "ramp_fuel_including_reserves_kg": summary["required_ramp_fuel_kg"],
        "cruise_entry_thrust_margin_n": summary["top_of_cruise_thrust_margin_n"],
    }
