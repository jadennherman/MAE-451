"""Compare matched-route block fuel and sweep the cruise and wing design variables."""

import argparse
import hashlib
import json
from dataclasses import asdict, dataclass, replace
from math import sqrt
from pathlib import Path

import numpy as np

from Project3.aerodynamics.aero_model import FT, G0, write_csv
from Project3.sizing.sizing_model import Mission, MissionModel, MissionSensitivity
from Project3.weights.weights_model import DEFAULT_CSM, estimate_empty, read_geometry

from .constraint_analysis import ConstraintModel, FIELDS, HIGH_LIFT


KG_PER_US_GAL = 6.55 * 0.45359237
BENCHMARK_EMPTY_KG = 44_300
SPAN_LIMIT_M = 118 * FT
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
FUEL_TARGET = PRIMARY.a320neo_us_gal * (1 - TARGET_SAVING)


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


def runway_screen(model, summary):
    performance = ConstraintModel(model.aero, model.engine)
    a = performance.a
    lift, field = HIGH_LIFT["nominal"], FIELDS["sea_level_isa"]
    evaluate, _ = performance.takeoff(summary["takeoff_wing_loading_n_m2"], lift, field)
    takeoff = evaluate(summary["static_takeoff_thrust_to_weight"])
    distance = takeoff["takeoff_field_m"]
    oei = takeoff["oei_second_segment_gradient_pct"]
    landing = performance.landing_distance(performance.landing_mass_kg * G0 / model.aero.area, lift, field)
    return {
        "takeoff_field_m": distance, "second_segment_oei_pct": oei, "dispatch_landing_at_69t_m": landing,
        "tank_margin_kg": summary["tank_fuel_margin_kg"],
        "minimum_static_margin_pct_mac": summary["minimum_primary_static_margin_pct_mac"],
        "airborne_screen": bool(summary["primary_clean_cl_screen"] and summary["alternate_clean_cl_screen"]
                                and summary["minimum_primary_static_margin_pct_mac"] > 0),
        "mass_limit_screen": bool(summary["within_provisional_mtow"] and summary["within_provisional_mlw"]
                                  and summary["within_provisional_mzfw"]),
        "runway_and_climb_screen": distance is not None and distance <= a.takeoff_limit_m
        and oei >= 100 * a.second_segment_gradient and landing <= a.landing_limit_m,
    }


def failed_screens(metrics, *, span):
    checks = (
        (span < SPAN_LIMIT_M, "span"), (metrics["tank_margin_kg"] >= 0, "tank volume"),
        (metrics["airborne_screen"], "clean lift or static stability"), (metrics["mass_limit_screen"], "mass limit"),
        (metrics["runway_and_climb_screen"], "sea-level field or climb"),
    )
    return [label for passes, label in checks if not passes]


def route_benchmarks(geometry, airframe_mass):
    for benchmark in BENCHMARKS:
        model, summary = close_mission(geometry, benchmark.mission(), airframe_mass=airframe_mass)
        yield {"route": benchmark.route, "equivalent_still_air_distance_nm": benchmark.distance_nm,
               "alternate_distance_nm": benchmark.alternate_nm, "passengers": 150,
               "a320neo_us_gal": benchmark.a320neo_us_gal, "b737_8_us_gal": benchmark.b737_8_us_gal,
               "a320neo_block_min": benchmark.a320neo_block_min, "b737_8_block_min": benchmark.b737_8_block_min,
               "a320neo_installed_seats": 160, "b737_8_installed_seats": 160,
               "a320neo_us_gal_per_available_seat_nm": benchmark.a320neo_us_gal / (160 * benchmark.distance_nm),
               "b737_8_us_gal_per_available_seat_nm": benchmark.b737_8_us_gal / (160 * benchmark.distance_nm),
               **block_metrics(benchmark, model, summary)}


def sensitivities(geometry, airframe_mass, base_empty_mass):
    mission = PRIMARY.mission()
    matching_allowance = BENCHMARK_EMPTY_KG - base_empty_mass
    cases = (
        ("Baseline", MissionSensitivity()),
        ("Empty mass +5 t allowance", MissionSensitivity(empty_mass_allowance_kg=5000)),
        ("44.3 t closed operating empty mass", MissionSensitivity(empty_mass_allowance_kg=matching_allowance)),
        ("Clean drag −5%", MissionSensitivity(clean_drag_factor=.95)),
        ("Clean drag +5%", MissionSensitivity(clean_drag_factor=1.05)),
        ("Airborne TSFC −5%", MissionSensitivity(airborne_fuel_flow_factor=.95)),
        ("Airborne TSFC +5%", MissionSensitivity(airborne_fuel_flow_factor=1.05)),
        ("44.3 t basis + drag and TSFC penalties",
         MissionSensitivity(empty_mass_allowance_kg=matching_allowance, clean_drag_factor=1.05,
                            airborne_fuel_flow_factor=1.05)),
    )
    for label, parameters in cases:
        model, summary = close_mission(geometry, mission, parameters, airframe_mass=airframe_mass)
        yield {"case": label, **asdict(parameters), **block_metrics(PRIMARY, model, summary)}


def cruise_sweep(geometry, airframe_mass):
    for altitude in (30_000, 32_000, 34_000, 35_000, 36_000, 38_000):
        for mach in (.76, .77, .78, .79, .80):
            mission = replace(PRIMARY.mission(), cruise_mach=mach, cruise_ft=altitude)
            row = {"cruise_mach": mach, "cruise_pressure_altitude_ft": altitude, "status": "closed"}
            try:
                model, summary = close_mission(geometry, mission, airframe_mass=airframe_mass)
            except (ValueError, RuntimeError) as error:
                yield {**row, "status": str(error)}
                continue
            if not (summary["primary_clean_cl_screen"] and summary["alternate_clean_cl_screen"]):
                row["status"] = "outside clean lift screen"
            yield {**row, **block_metrics(PRIMARY, model, summary)}


def wing_sweep(baseline):
    d = baseline.design
    baseline_ar = d.wingSpan**2 / d.wingArea
    for area in (114, 120, d.wingArea, 132, 138):
        for ar in (8.6, 9.3, 9.8, baseline_ar, 10.8):
            span = sqrt(area * ar)
            chord_scale = (area / d.wingArea) / (span / d.wingSpan)
            root, tip = d.rootChord * chord_scale, d.tipChord * chord_scale
            is_baseline = area == d.wingArea and ar == baseline_ar
            overrides = {"wingArea": area, "wingSpan": span, "rootChord": root, "tipChord": tip,
                         "tankChordFraction": (baseline.outputs.centerTankX - d.wingRootX) / root}
            geometry = baseline if is_baseline else read_geometry(design_overrides=overrides)
            assert abs(geometry.design.wingSpan - span) < 1e-8 and abs(geometry.design.wingArea - area) < 1e-8
            assert abs(geometry.outputs.centerTankX - baseline.outputs.centerTankX) < 1e-8
            row = {
                "wing_area_m2": area, "aspect_ratio": ar, "wing_span_m": span, "baseline": is_baseline,
                "root_chord_m": root, "tip_chord_m": tip, "center_tank_chord_fraction": overrides["tankChordFraction"],
                "gross_wing_tanks_m3": geometry.outputs.grossWingTankVolume,
                "gross_center_tank_m3": geometry.outputs.grossCenterTankVolume,
            }
            airframe_mass = None
            for distance in (3500, 3300):
                prefix = f"design_{distance}_"
                try:
                    model, summary = close_mission(geometry, Mission(range_nm=distance), airframe_mass=airframe_mass)
                    if distance == 3500:
                        airframe_mass = summary["takeoff_mass_kg"]
                    metrics = runway_screen(model, summary)
                    failures = failed_screens(metrics, span=span)
                    row.update({prefix + k: v for k, v in metrics.items()})
                    row.update({prefix + "takeoff_mass_kg": summary["takeoff_mass_kg"],
                                prefix + "required_ramp_fuel_kg": summary["required_ramp_fuel_kg"],
                                prefix + "status": ", ".join(failures) if failures else "passes"})
                except (ValueError, RuntimeError) as error:
                    row[prefix + "status"] = str(error)
            row["bos_mia_status"] = "no stretch-mission structural sizing mass"
            if airframe_mass is not None:
                try:
                    model, summary = close_mission(geometry, PRIMARY.mission(), airframe_mass=airframe_mass)
                    metrics = block_metrics(PRIMARY, model, summary)
                    row.update({"bos_mia_status": "closed", **{f"bos_mia_{k}": v for k, v in metrics.items()}})
                    if not summary["primary_clean_cl_screen"] or not summary["alternate_clean_cl_screen"]:
                        row["bos_mia_status"] = "outside clean lift screen"
                except (ValueError, RuntimeError) as error:
                    row["bos_mia_status"] = str(error)
            yield row


def write_row_table(path, rows):
    # Failed closures remain visible with blank numerical outputs.
    fields = dict.fromkeys(key for row in rows for key in row)
    write_csv(path, [{key: row.get(key) for key in fields} for row in rows])


def plot(path, sensitivity, cruise, wing):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D

    fig, (s_ax, c_ax, w_ax) = plt.subplots(1, 3, figsize=(15.6, 5.3), layout="constrained",
                                          gridspec_kw={"width_ratios": [1.26, 1, 1.12]})
    labels = [row["case"] for row in sensitivity]
    values = [row["block_fuel_us_gal"] for row in sensitivity]
    colors = ["#255878" if val <= FUEL_TARGET else "#ab5335" for val in values]
    s_ax.scatter(values, range(len(values)), c=colors, s=48, zorder=3)
    s_ax.set(xlim=(min(values) * .91, max(values) * 1.07), yticks=range(len(labels)), yticklabels=labels,
             xlabel="Block fuel (US gal)", title="Fuel sensitivity")
    s_ax.invert_yaxis()
    s_ax.axvline(FUEL_TARGET, color="#172e3c", ls="--", lw=1, label=f"5% goal · {FUEL_TARGET:,.0f} US gal")
    s_ax.legend(frameon=False, loc="lower left", fontsize=8)

    for index, altitude in enumerate(sorted({row["cruise_pressure_altitude_ft"] for row in cruise})):
        rows = [row for row in cruise if row["cruise_pressure_altitude_ft"] == altitude and row["status"] == "closed"]
        c_ax.plot([row["block_minutes"] for row in rows], [row["block_fuel_us_gal"] for row in rows],
                  marker="o", ms=3, lw=1, color=plt.get_cmap("viridis")(.10 + .15 * index),
                  label=f"FL{altitude // 100:03d}")
    base = next(row for row in cruise if row["cruise_pressure_altitude_ft"] == 35_000 and row["cruise_mach"] == .78)
    c_ax.plot(base["block_minutes"], base["block_fuel_us_gal"], "D", ms=6, color="#172e3c", label="Baseline")
    for mach, offset in ((.76, (5, -9)), (.80, (-5, 5))):
        end = next(row for row in cruise if row["cruise_pressure_altitude_ft"] == 35_000
                   and row["cruise_mach"] == mach and row["status"] == "closed")
        c_ax.annotate(f"M {mach:.2f}", (end["block_minutes"], end["block_fuel_us_gal"]),
                      xytext=offset, textcoords="offset points", fontsize=8,
                      ha="left" if offset[0] > 0 else "right")
    c_ax.axhline(FUEL_TARGET, color="#172e3c", ls="--", lw=1, label="5% goal")
    c_ax.set(xlabel="Block time (min)", ylabel="Block fuel (US gal)", title="Cruise speed and altitude")
    c_ax.legend(frameon=False, fontsize=8, ncol=2)

    candidates = [row for row in wing if row["bos_mia_status"] == "closed"]
    dots = w_ax.scatter([row["aspect_ratio"] for row in candidates], [row["wing_area_m2"] for row in candidates],
                        c=[row["bos_mia_block_fuel_us_gal"] for row in candidates], cmap="viridis_r",
                        s=105, marker="s")
    fig.colorbar(dots, ax=w_ax, label="Block fuel (US gal)")
    for key, marker, size in (("design_3300_status", "o", 5), ("design_3500_status", "+", 10)):
        feasible = [row for row in candidates if row[key] == "passes"]
        w_ax.plot([row["aspect_ratio"] for row in feasible], [row["wing_area_m2"] for row in feasible],
                  marker, color="white", ms=size, markeredgewidth=1.35)
    base_wing = next(row for row in wing if row["baseline"])
    w_ax.plot(base_wing["aspect_ratio"], base_wing["wing_area_m2"], "s", mfc="none",
              mec="#243b4a", ms=13, mew=1.4)
    w_ax.set(xlabel="Wing aspect ratio", ylabel="Wing area (m²)", title="Wing planform")
    areas = np.linspace(min(row["wing_area_m2"] for row in wing), max(row["wing_area_m2"] for row in wing))
    w_ax.plot(SPAN_LIMIT_M**2 / areas, areas, "--", color="#243b4a", lw=1)
    legend = [
        Line2D([], [], marker="o", color="#243b4a", ls="none", ms=5, label="3,300 nmi pass"),
        Line2D([], [], marker="+", color="#243b4a", ls="none", ms=9, label="3,500 nmi pass"),
        Line2D([], [], marker="s", color="#243b4a", mfc="none", ls="none", ms=8, label="Baseline"),
        Line2D([], [], color="#243b4a", ls="--", lw=1, label="118 ft span limit"),
    ]
    w_ax.legend(handles=legend, frameon=False, fontsize=8, loc="upper center",
                bbox_to_anchor=(.5, -.16), ncol=2)
    w_ax.set_ylim(110, 142)
    w_ax.set_xlim(min(row["aspect_ratio"] for row in wing) - .2, max(row["aspect_ratio"] for row in wing) + .2)
    for ax in (s_ax, c_ax, w_ax):
        ax.grid(alpha=.18)
        ax.set_axisbelow(True)
    fig.suptitle("Block fuel on the matched Boston–Miami mission")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent / "results" / "fuel")
    args = parser.parse_args()
    geometry = read_geometry()
    _, airframe = close_mission(geometry, Mission(range_nm=3500))
    airframe_mass = airframe["takeoff_mass_kg"]
    routes = list(route_benchmarks(geometry, airframe_mass))
    sensitivity = list(sensitivities(geometry, airframe_mass, airframe["operating_empty_mass_kg"]))
    cruise = list(cruise_sweep(geometry, airframe_mass))
    baseline = routes[1]
    print(f"Baseline BOS–MIA: {baseline['block_fuel_us_gal']:,.0f} US gal, {baseline['block_minutes']:.1f} min", flush=True)
    wing = list(wing_sweep(geometry))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, rows in (("route_benchmarks", routes), ("sensitivity", sensitivity),
                       ("cruise_sweep", cruise), ("wing_sweep", wing)):
        write_row_table(args.output_dir / f"{name}.csv", rows)
    inputs = {
        "csm_sha256": hashlib.sha256(DEFAULT_CSM.read_bytes()).hexdigest(),
        "primary_mission": asdict(PRIMARY.mission()), "benchmarks": [asdict(b) for b in BENCHMARKS],
        "kg_per_us_gal": KG_PER_US_GAL, "fuel_goal_bos_mia_us_gal": FUEL_TARGET,
        "benchmark_operating_empty_mass_kg": BENCHMARK_EMPTY_KG, "span_limit_m": SPAN_LIMIT_M,
        "baseline_airframe_sizing_mass_kg": airframe_mass, "baseline_operating_empty_mass_kg": airframe["operating_empty_mass_kg"],
    }
    (args.output_dir / "inputs.json").write_text(json.dumps(inputs, indent=2) + "\n")
    plot(args.output_dir / "fuel_trades.png", sensitivity, cruise, wing)
    print(f"Completed {len(sensitivity)} sensitivity cases, {len(cruise)} cruise conditions and {len(wing)} wing variants")


if __name__ == "__main__":
    main()
