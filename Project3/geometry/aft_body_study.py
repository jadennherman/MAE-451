"""Check the tapered hold and revised aft body against mission and gear constraints."""

import argparse
from csv import DictReader
import hashlib
import json
from pathlib import Path

import numpy as np

from Project3.aerodynamics.aero_model import write_csv
from Project3.geometry.gear_audit import PITCH_GUIDELINE_DEG, exterior_samples
from Project3.sizing.gear_sizing import COMPRESSION_M, RESOLUTION, SIZING, assess, gear_settings, profile_fit
from Project3.sizing.sizing_model import Mission
from Project3.weights.weights_model import DEFAULT_CSM, read_geometry


CANDIDATE = Path(__file__).with_name("transport-aft-body.csm")
MAIN_SHIFTS_M = (-.50, -.25, 0.)
RIDE_RISES_M = (0., .30, .45, .55, .60, .65, .75, .90)
SELECTED_RIDE_RISE_M = .60


def check_interior(d, outputs, bodies):
    fuselage = bodies["Fuselage"][0]
    floor_fit = all(fuselage.inTopology((x, y, z))
                    for x in np.linspace(d.cabinStart, d.cabinEnd, 81)
                    for y in (-d.cabinWidth / 2, d.cabinWidth / 2)
                    for z in (d.cabinFloorZ - .06, d.cabinFloorZ))
    # The working layout reserves 0.94 m wide galley and lavatory envelopes
    # on either side of a 0.84 m aisle from cabinEnd to the rear bulkhead.
    service_fit = all(fuselage.inTopology((x, y, z))
                      for x in np.linspace(d.cabinEnd, d.pressurizedEnd, 13)
                      for y in (-1.36, -.42, .42, 1.36)
                      for z in (d.cabinFloorZ, d.cabinFloorZ + 1.34))
    # At the skin attachment plane the local fin root spans this x interval.
    fin_root_chord = 2 * d.verticalArea / (d.verticalSpan * (1 + d.verticalTaper))
    fin_root_fit = all(fuselage.inTopology((x, 0, d.verticalRootZ))
                       for x in np.linspace(d.verticalRootX, d.verticalRootX + fin_root_chord, 17))
    return {**profile_fit(d, outputs, bodies), "cabin_floor_fit": floor_fit,
            "aft_service_fit": service_fit, "fin_root_fit": fin_root_fit}


def plot(path, rows, points, geometry, baseline_angle):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (body_ax, angle_ax) = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    d = geometry.design
    body = points["Fuselage"]
    edges = np.linspace(20, d.fuselageLength + .001, 125)
    bins = np.searchsorted(edges, body[:, 0], side="right") - 1
    valid = (bins >= 0) & (bins < len(edges) - 1)
    lower = np.full(len(edges) - 1, np.inf)
    upper = np.full(len(edges) - 1, -np.inf)
    np.minimum.at(lower, bins[valid], body[valid, 2])
    np.maximum.at(upper, bins[valid], body[valid, 2])
    centers = (edges[1:] + edges[:-1]) / 2
    sampled = np.isfinite(lower)
    body_ax.fill_between(centers[sampled], lower[sampled], upper[sampled],
                         color="#5c8497", alpha=.28, label="Revised fuselage")
    body_ax.plot([20, d.cabinEnd], [d.cabinFloorZ] * 2, "--", color="#255b79", label="Cabin floor")
    body_ax.fill_between([d.aftHoldStart, d.aftHoldTaperStart, d.aftHoldEnd],
                         [d.baggageBottomZ, d.baggageBottomZ, d.aftHoldEndBottomZ], d.baggageTopZ,
                         color="#45836b", alpha=.45, label="Aft hold")
    body_ax.set(title="Revised aft fuselage and hold", xlabel="Fuselage station (m)",
                ylabel="Height relative to fuselage datum (m)")
    group = [r for r in rows if r["main_shift_m"] == 0]
    rides = [r["ride_height_increase_m"] for r in group]
    angle_ax.plot(rides, [r["compressed_pitch_contact_deg"] for r in group], "o-", color="#255b79",
                  label=f"Touchdown contact · {COMPRESSION_M:.2f} m clearance loss")
    angle_ax.plot(rides, [r["tipback_deg"] for r in group], "s-", color="#a65b3f",
                  label="Static tip-back · aft controlled CG")
    angle_ax.axhline(PITCH_GUIDELINE_DEG, color="#263947", ls="--", lw=1,
                     label=f"{PITCH_GUIDELINE_DEG}° course criteria")
    angle_ax.scatter(0, baseline_angle, marker="*", s=80, color="#252525", label="Working body · touchdown contact")
    selected = next(r for r in group if r["ride_height_increase_m"] == SELECTED_RIDE_RISE_M)
    angle_ax.scatter(SELECTED_RIDE_RISE_M, selected["compressed_pitch_contact_deg"], marker="D", s=55,
                     facecolor="white", edgecolor="#255b79", zorder=4, label="Selected V1")
    angle_ax.set(title="Gear angles at the baseline main-wheel station",
                 xlabel="Static ride height increase (m)", ylabel="Angle (deg)")
    for ax in (body_ax, angle_ax):
        ax.grid(alpha=.22)
        ax.legend(frameon=False, fontsize=8, loc="best")
    fig.savefig(path, dpi=190)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent / "results" / "aft-body")
    args = parser.parse_args()
    baseline_hash = hashlib.sha256(DEFAULT_CSM.read_bytes()).hexdigest()
    stretch = SIZING / "results" / "stretch"
    primary_inputs = json.loads((stretch.parent / "inputs.json").read_text())
    stretch_inputs = json.loads((stretch / "inputs.json").read_text())
    if {primary_inputs["csm_sha256"], stretch_inputs["csm_sha256"]} != {baseline_hash}:
        raise ValueError("Refresh the working mission closures before comparing the revised body")
    initial = json.loads((stretch / "summary.json").read_text())["takeoff_mass_kg"]
    primary_mission = Mission(**primary_inputs["mission"])
    stretch_mission = Mission(**stretch_inputs["mission"])
    baseline = read_geometry()
    fit = {}
    nominal = read_geometry(CANDIDATE, inspect_exterior=lambda d, o, b: fit.update(check_interior(d, o, b)))
    expected = gear_settings(baseline.design, 0, SELECTED_RIDE_RISE_M)
    if any(not np.isclose(getattr(nominal.design, name), value) for name, value in expected.items()):
        raise ValueError("The V1 CSM gear defaults must match the selected layout")
    # Keep sweep coordinates referenced to the original ride height.
    geometry = read_geometry(CANDIDATE, design_overrides=gear_settings(baseline.design, 0, 0))
    if any(revised < original for revised, original in
           zip(geometry.outputs.baggageHoldVolume, baseline.outputs.baggageHoldVolume, strict=True)):
        raise ValueError("Revised gross hold volumes leave less volume for the existing hold mass allowances")
    if not all(fit[key] for key in ("aft_hold_fit", "aft_deck_fit", "cabin_floor_fit", "aft_service_fit", "fin_root_fit")):
        raise ValueError(f"The revised body fails an interior or tail fit screen: {fit}")
    print(f"Aft hold: {baseline.outputs.baggageHoldVolume[1]:.2f} to "
          f"{geometry.outputs.baggageHoldVolume[1]:.2f} m³ gross. Interior fit checks passed.", flush=True)

    points = exterior_samples(RESOLUTION, CANDIDATE)
    rows = []
    for shift in MAIN_SHIFTS_M:
        for ride in RIDE_RISES_M:
            row = assess(geometry, fit, points, shift, ride, 0., primary_mission, stretch_mission, initial)
            row.pop("aft_belly_rise_m")
            rows.append(row)
        print(f"Finished main-wheel shift {shift:+.2f} m.", flush=True)
    audit = Path(__file__).parent / "results" / "gear"
    if json.loads((audit / "inputs.json").read_text())["csm_sha256"] != baseline_hash:
        raise ValueError("Refresh the working geometry gear audit")
    with (audit / "surface_clearances.csv").open(newline="") as file:
        baseline_angle = next(float(row["pitch_contact_deg"]) for row in DictReader(file)
                              if float(row["ground_clearance_loss_m"]) == COMPRESSION_M)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "gear_layouts.csv", rows)
    plot(args.output_dir / "aft_body.png", rows, points, geometry, baseline_angle)
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "csm_sha256": hashlib.sha256(CANDIDATE.read_bytes()).hexdigest(), "baseline_csm_sha256": baseline_hash,
        "baseline_hold_volumes_m3": baseline.outputs.baggageHoldVolume,
        "revised_hold_volumes_m3": geometry.outputs.baggageHoldVolume,
        "baseline_hold_x_m": baseline.outputs.baggageHoldX, "revised_hold_x_m": geometry.outputs.baggageHoldX,
        "baseline_fuselage_wetted_area_m2": baseline.areas_m2["Fuselage"],
        "revised_fuselage_wetted_area_m2": geometry.areas_m2["Fuselage"],
        "main_shifts_m": MAIN_SHIFTS_M, "ride_height_increases_m": RIDE_RISES_M,
        "selected_ride_height_increase_m": SELECTED_RIDE_RISE_M,
    }, indent=2) + "\n")
    print(f"{sum(r['sweep_screen_pass'] for r in rows)} of {len(rows)} layouts pass the preliminary sweep.")


if __name__ == "__main__":
    main()
