"""Payload–range limits for the selected geometry and fixed airframe mass."""

import argparse
import hashlib
import json
from dataclasses import replace
from pathlib import Path

from scipy.optimize import brentq

from Project3.aerodynamics.aero_model import write_csv
from Project3.sizing.sizing_model import Mission, MissionModel
from Project3.weights.weights_model import DEFAULT_CSM, read_geometry


SIZING = Path(__file__).resolve().parent
TANK_DEDUCTIONS = (0, .02, .03)


def assess(geometry, reference):
    sizing_mass = reference["takeoff_mass_kg"]
    empty_mass = reference["operating_empty_mass_kg"]
    gross_fuel = reference["gross_cad_fuel_kg"]
    trapped = gross_fuel - reference["usable_fuel_upper_bound_kg"]
    taxi_out = reference["taxi_out_fuel_kg"]
    rows = []
    short_routes = []
    seats = len(geometry.premium_seat_x_m) + len(geometry.economy_seat_x_m)
    for deduction in TANK_DEDUCTIONS:
        usable_ramp_fuel = gross_fuel * (1 - deduction) - trapped
        # Evaluate whole-passenger loads near the change from weight to tank limited.
        passenger_mass = MissionModel(geometry, Mission()).weights.passengers_kg_each
        crossover = (sizing_mass - empty_mass - usable_ramp_fuel + taxi_out) / passenger_mass
        transition = (int(crossover), int(crossover) + 1)
        payloads = sorted(set(range(0, seats, 25)) | {seats} | {n for n in transition if 0 <= n <= seats})
        for passengers in payloads:
            zero_fuel = empty_mass + passengers * passenger_mass
            tank_limited_takeoff = zero_fuel + usable_ramp_fuel - taxi_out
            takeoff_mass = min(sizing_mass, tank_limited_takeoff)
            takeoff_fuel = takeoff_mass - zero_fuel
            aircraft = MissionModel(geometry, Mission(passengers=passengers), airframe_sizing_mass_kg=sizing_mass)

            def evaluate(distance_nm):
                aircraft.m = replace(aircraft.m, range_nm=distance_nm)
                summary, trajectory = aircraft.run(takeoff_mass)
                return summary, trajectory

            def residual(distance_nm):
                summary, _ = evaluate(distance_nm)
                return summary["required_takeoff_fuel_kg"] - takeoff_fuel

            distance = brentq(residual, 500, 8000, xtol=.01)
            summary, trajectory = evaluate(distance)
            if (not all(r["clean_cl_screen"] for r in trajectory)
                    or summary["primary_landing_mass_kg"] > aircraft.weights.mlw_kg
                    or summary["zero_fuel_mass_kg"] > aircraft.weights.mzfw_kg):
                raise ValueError(f"Payload–range endpoint leaves the modeled flight or mass limits at {passengers} passengers")
            rows.append({
                "additional_gross_tank_deduction_pct": 100 * deduction,
                "passengers": passengers, "range_nm": distance,
                "payload_mass_kg": summary["payload_mass_kg"], "takeoff_mass_kg": takeoff_mass,
                "ramp_fuel_kg": takeoff_fuel + taxi_out, "operating_empty_mass_kg": summary["operating_empty_mass_kg"],
                "primary_landing_mass_kg": summary["primary_landing_mass_kg"],
                "usable_ramp_fuel_limit_kg": usable_ramp_fuel,
                "fuel_residual_kg": summary["required_takeoff_fuel_kg"] - takeoff_fuel,
                "limiting_case": "takeoff mass cap" if sizing_mass <= tank_limited_takeoff else "tank volume",
            })
        if deduction == 0:
            full = next(r for r in rows if r["passengers"] == seats)
            filled_ranges = [d for d in (500, 1000, 1500, 2000, 2500, 3000, 3300) if d < full["range_nm"]]
            aircraft = MissionModel(geometry, Mission(), airframe_sizing_mass_kg=sizing_mass)
            for distance in filled_ranges:
                aircraft.m = replace(aircraft.m, range_nm=distance)
                summary, _, _ = aircraft.close(initial_takeoff_kg=empty_mass + seats * passenger_mass + 5 * distance)
                short_routes.append({
                    "range_nm": distance, "payload_mass_kg": summary["payload_mass_kg"],
                    "takeoff_mass_kg": summary["takeoff_mass_kg"],
                    "ramp_fuel_kg": summary["required_ramp_fuel_kg"],
                    "limiting_case": "installed seats",
                })
    return rows, short_routes


def plot(path, rows, short_routes, sizing_mass):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (payload_ax, mass_ax) = plt.subplots(1, 2, figsize=(11, 4.9), layout="constrained")
    colors = {0: "#254f70", 2: "#48875a", 3: "#a35b42"}
    nominal = sorted((r for r in rows if r["additional_gross_tank_deduction_pct"] == 0), key=lambda r: r["range_nm"])
    for deduction, color in colors.items():
        edge = sorted((r for r in rows if r["additional_gross_tank_deduction_pct"] == deduction),
                      key=lambda r: r["range_nm"])
        payload = edge[0]["payload_mass_kg"] / 1000
        payload_ax.plot([short_routes[0]["range_nm"], *[r["range_nm"] for r in edge]],
                        [payload, *[r["payload_mass_kg"] / 1000 for r in edge]],
                        color=color, lw=1.6, label="CAD usable-fuel upper bound" if not deduction
                        else f"{deduction}% further gross-volume deduction")
        payload_ax.scatter([r["range_nm"] for r in edge], [r["payload_mass_kg"] / 1000 for r in edge],
                           s=13, facecolor="white", edgecolor=color, linewidth=.8, zorder=3)
    for distance, name in ((3300, "3,300 nmi design"), (3500, "3,500 nmi stretch")):
        payload_ax.axvline(distance, color="#7f8590", ls="--" if distance == 3300 else ":", lw=.95, label=name)
    path_rows = sorted((*short_routes, *nominal), key=lambda r: r["range_nm"])
    for key, color, label in (("takeoff_mass_kg", "#254f70", "Takeoff mass"),
                              ("payload_mass_kg", "#48875a", "Payload mass"),
                              ("ramp_fuel_kg", "#a35b42", "Ramp fuel including reserves")):
        mass_ax.plot([r["range_nm"] for r in path_rows], [r[key] / 1000 for r in path_rows],
                     "o-", color=color, lw=1.5, ms=3, label=label)
    mass_ax.axhline(sizing_mass / 1000, color="#7f8590", ls=":", lw=.95, label=f"Study takeoff cap · {sizing_mass / 1000:.2f} t")
    payload_ax.set(title="Payload and range", xlabel="Still-air range (nmi)", ylabel="Payload (t)")
    mass_ax.set(title="Mass breakdown along the nominal envelope", xlabel="Still-air range (nmi)", ylabel="Mass (t)")
    for ax in (payload_ax, mass_ax):
        ax.set_ylim(bottom=0)
        ax.grid(alpha=.22)
        ax.legend(frameon=False, fontsize=8)
    fig.suptitle("124 m² wing · Mach 0.78 at FL350")
    fig.savefig(path, dpi=190)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=SIZING / "results" / "payload-range")
    args = parser.parse_args()
    folder = SIZING / "results" / "stretch"
    inputs = json.loads((folder / "inputs.json").read_text())
    if inputs["csm_sha256"] != hashlib.sha256(DEFAULT_CSM.read_bytes()).hexdigest():
        raise ValueError("The stretch closure must match the working geometry")
    reference = json.loads((folder / "summary.json").read_text())
    rows, short_routes = assess(read_geometry(), reference)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "payload_range.csv", rows)
    write_csv(args.output_dir / "short_full_payload_routes.csv", short_routes)
    plot(args.output_dir / "payload_range.png", rows, short_routes, reference["takeoff_mass_kg"])
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "stretch_summary": "sizing/results/stretch/summary.json", "csm_sha256": inputs["csm_sha256"],
        "study_takeoff_cap_kg": reference["takeoff_mass_kg"],
        "fixed_operating_empty_mass_kg": reference["operating_empty_mass_kg"],
        "additional_tank_volume_deductions": TANK_DEDUCTIONS, "flight_conditions": inputs["mission"],
    }, indent=2) + "\n")
    for deduction in TANK_DEDUCTIONS:
        group = [r for r in rows if r["additional_gross_tank_deduction_pct"] == 100 * deduction]
        print(f"{deduction:.0%} deduction: full payload {group[-1]['range_nm']:,.0f} nmi; "
              f"ferry {group[0]['range_nm']:,.0f} nmi")


if __name__ == "__main__":
    main()
