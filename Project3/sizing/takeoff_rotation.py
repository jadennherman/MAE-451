"""Screen V1.01 takeoff rotation about the main-wheel contact line."""

import argparse
from csv import DictReader
from dataclasses import asdict
import hashlib
from pathlib import Path
import json

from Project3.aerodynamics.aero_model import write_csv
from Project3.geometry.nose_gear_study import V101
from Project3.sizing import field_performance as FIELD
from Project3.sizing.loading import COMPRESSION_M
from Project3.sizing.rotation_physics import (
    CG_HEIGHT_M, CONTROLS, END_S, LIFTOFF_STALL_RATIO, PITCH_GYRATION_LENGTH_FRACTION,
    ROTATION_STALL_RATIO, RotationModel, takeoff_cg,
)
from Project3.sizing.sizing_model import Mission, MissionModel
from Project3.weights.weights_model import read_geometry


SIZING = Path(__file__).resolve().parent


def plot(path, rows, trajectories, contact_deg):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (angle_ax, speed_ax) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    colors = {"favorable": "#33795f", "nominal": "#255b79", "adverse": "#a65b3f"}
    for row in rows:
        if row["loading"] != "Full-payload stretch":
            continue
        name = row["takeoff_case"]
        line = [t for t in trajectories if t["loading"] == row["loading"] and t["takeoff_case"] == name]
        if not line:
            continue
        time = [t["time_s"] for t in line]
        angle_ax.plot(time, [t["pitch_deg"] for t in line], color=colors[name], label=name.capitalize())
        speed_ax.plot(time, [t["speed_kt"] / row["scheduled_liftoff_kt"] for t in line],
                      color=colors[name], label=name.capitalize())
    angle_ax.axhline(contact_deg, color="#333333", ls="--", label="Tail contact")
    speed_ax.axhline(1, color="#333333", ls="--", label="Scheduled liftoff speed")
    angle_ax.set(title="Pitch during takeoff rotation", ylabel="Pitch angle (deg)")
    speed_ax.set(title="Speed during takeoff rotation", ylabel="Speed / scheduled liftoff speed")
    for ax in (angle_ax, speed_ax):
        ax.set_xlabel("Time after nose-wheel unload (s)")
        ax.grid(alpha=.2)
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(path, dpi=190)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=SIZING / "results" / "takeoff-rotation")
    args = parser.parse_args()
    gear_dir = V101.parent / "results" / "nose-gear"
    provenance = json.loads((gear_dir / "inputs.json").read_text())
    csm_hash = hashlib.sha256(V101.read_bytes()).hexdigest()
    if provenance["v101_csm_sha256"] != csm_hash:
        raise ValueError("Refresh the nose-gear study for the current V1.01 CSM")
    with (gear_dir / "layouts.csv").open(newline="") as table:
        gear = next(row for row in DictReader(table)
                    if float(row["nose_wheel_station_m"]) == provenance["v101_nose_station_m"])
    mass = float(gear["stretch_takeoff_mass_kg"])
    contact = float(gear["compressed_pitch_contact_deg"])
    aircraft = MissionModel(read_geometry(V101), Mission(range_nm=3500), airframe_sizing_mass_kg=mass)
    loads = {"Full-payload stretch": (mass, takeoff_cg(aircraft, mass))}
    empty_mass = float(gear["operating_empty_mass_kg"])
    loads["Forward CG stress case"] = (empty_mass + float(gear["forward_cg_fuel_kg"])
                                       + int(gear["forward_cg_passengers"]) * aircraft.weights.passengers_kg_each,
                                       float(gear["forward_cg_x_m"]))
    rows, trajectories = [], []
    for loading, (takeoff_mass, cg) in loads.items():
        for name, controls in CONTROLS.items():
            model = RotationModel(aircraft, takeoff_mass, cg, controls, FIELD.HIGH_LIFT[name])
            summary, trajectory = model.simulate(contact)
            labels = {"loading": loading, "takeoff_case": name}
            rows.append({**labels, "takeoff_mass_kg": takeoff_mass, "cg_x_m": cg, **summary})
            trajectories.extend({**labels, **point} for point in trajectory)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "summary.csv", rows)
    if trajectories:
        write_csv(args.output_dir / "trajectory.csv", trajectories)
    plot(args.output_dir / "rotation.png", rows, trajectories, contact)
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "csm_sha256": csm_hash, "compression_m": COMPRESSION_M, "pitch_contact_deg": contact,
        "cg_height_m": CG_HEIGHT_M, "pitch_gyration_length_fraction": PITCH_GYRATION_LENGTH_FRACTION,
        "rotation_stall_ratio": ROTATION_STALL_RATIO, "liftoff_stall_ratio": LIFTOFF_STALL_RATIO,
        "controls": {name: asdict(control) for name, control in CONTROLS.items()},
        "high_lift": {name: asdict(lift) for name, lift in FIELD.HIGH_LIFT.items()},
        "limits": {"tail_cl_magnitude": 1.05, "max_rotation_time_s": END_S},
    }, indent=2) + "\n")
    for row in rows:
        print(row["loading"], row["takeoff_case"], row["status"], row["end_pitch_deg"], row["end_speed_kt"])


if __name__ == "__main__":
    main()
