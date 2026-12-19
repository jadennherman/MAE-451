"""Sweep landing gear and aft fuselage geometry with mission weight closure inside each trial."""

import argparse
import hashlib
import json
from dataclasses import asdict, replace
from importlib import import_module
from itertools import product
from math import atan2, degrees, hypot, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

from Project3.aerodynamics.aero_model import G0, write_csv
from Project3.geometry.gear_audit import (
    NOSE_LOAD_GUIDELINE, OVERTURN_MAX_DEG, PITCH_GUIDELINE_DEG, ROLL_GUIDELINE_DEG,
    clearance_at_angle, contact_angle, exterior_samples, rotation_screen,
)
from Project3.sizing.sizing_model import Mission, MissionModel
from Project3.weights.weights_model import DEFAULT_CSM, estimate_empty, read_geometry


SIZING = Path(__file__).resolve().parent
MAIN_SHIFTS_M = (-.50, -.25, 0., .25, .50, .75)
RIDE_RISES_M = (0., .30, .60, .90, 1.20, 1.50, 1.65)
BELLY_RISES_M = (0., .30, .60, .90, 1.20)
COMPRESSION_M = .15
BASE_CG_HEIGHT_RANGE_M = (2.50, 4.50)
PASSENGER_MEAN_TOLERANCE_M = .50
FORWARD_BAG_FRACTIONS = (.40, .60)
RESOLUTION = (.20, .002, 12)
FIELD = import_module("Project3.trade-studies.constraint_analysis")
TAKEOFF_SCREEN_INPUTS = {"high_lift_cases": {"nominal": asdict(FIELD.HIGH_LIFT["nominal"])}}


def study_csm(path):
    """Raise the lower points of three loft sections while retaining their crowns."""
    source = DEFAULT_CSM.read_text()
    for old, new in (
        ("despmtr fuselageLength 39.3", "despmtr fuselageLength 39.3\ndespmtr aftBellyRise 0.0"),
        ("udprim ellipse ry fuseRadius rz fuseRadius\ntranslate 0.794*fuselageLength 0 0",
         "udprim ellipse ry fuseRadius rz fuseRadius-0.375*aftBellyRise\n"
         "translate 0.794*fuselageLength 0 0.375*aftBellyRise"),
        ("udprim ellipse ry 0.68*fuseRadius rz 0.76*fuseRadius\ntranslate 0.878*fuselageLength 0 0.10",
         "udprim ellipse ry 0.68*fuseRadius rz 0.76*fuseRadius-0.5*aftBellyRise\n"
         "translate 0.878*fuselageLength 0 0.10+0.5*aftBellyRise"),
        ("udprim ellipse ry 0.32*fuseRadius rz 0.45*fuseRadius\ntranslate 0.953*fuselageLength 0 0.35",
         "udprim ellipse ry 0.32*fuseRadius rz 0.45*fuseRadius-0.225*aftBellyRise\n"
         "translate 0.953*fuselageLength 0 0.35+0.225*aftBellyRise"),
    ):
        if source.count(old) != 1:
            raise ValueError(f"Update the upsweep study template for the current CSM near {old!r}")
        source = source.replace(old, new)
    path.write_text(source)


def profile_fit(d, _outputs, bodies):
    """Check which pivots and fixed interior envelopes fit this ESP loft."""
    pivot_z = d.groundZ + d.mainTireRadius + sqrt(d.mainGearLength**2 - d.mainGearPivotOffset**2)
    pivot_y = d.mainGearTrack / 2
    attached = {}
    for shift in MAIN_SHIFTS_M:
        pivot_x = d.mainGearX + shift - d.mainGearPivotOffset
        attached[shift] = all(any(wing.inTopology((pivot_x, side * pivot_y, pivot_z)) for wing in bodies["Wing"])
                              for side in (-1, 1))
    fuselage = bodies["Fuselage"][0]
    deck_fit = all(fuselage.inTopology((x, y, z))
                   for x in np.linspace(d.aftHoldEnd, d.cabinEnd, 9)
                   for y in (-d.cabinWidth / 2, d.cabinWidth / 2)
                   for z in (d.cabinFloorZ - .06, d.cabinFloorZ))
    def hold_corners(x):
        taper_start = getattr(d, "aftHoldTaperStart", d.aftHoldEnd)
        fraction = (x - taper_start) / (d.aftHoldEnd - taper_start) if x > taper_start else 0
        width = d.baggageBottomWidth
        bottom = d.baggageBottomZ
        width += fraction * (getattr(d, "aftHoldEndBottomWidth", width) - width)
        bottom += fraction * (getattr(d, "aftHoldEndBottomZ", bottom) - bottom)
        return (d.baggageTopWidth, d.baggageTopZ), (width, bottom)

    hold_fit = all(fuselage.inTopology((x, side * width / 2, z))
                   for x in np.linspace(d.aftHoldStart, d.aftHoldEnd, 31)
                   for side in (-1, 1) for width, z in hold_corners(x))
    return {"pivot_in_wing": attached, "aft_deck_fit": deck_fit, "aft_hold_fit": hold_fit}


def gear_settings(d, shift, ride):
    vertical_main = sqrt(d.mainGearLength**2 - d.mainGearPivotOffset**2)
    return {"mainGearX": d.mainGearX + shift, "groundZ": d.groundZ - ride,
            "mainGearLength": hypot(vertical_main + ride, d.mainGearPivotOffset),
            "noseGearLength": d.noseGearLength + ride}


def cg_bounds(aircraft, sizing_mass, *, controlled):
    """Bound CG from empty to stretch mass, including fuel tank transitions."""
    geometry, a = aircraft.geometry, aircraft.weights
    o = geometry.outputs
    assumptions = aircraft.weight_assumptions(sizing_mass)
    items = estimate_empty(geometry, assumptions)
    empty = sum(item.mass_kg for item in items)
    empty_moment = sum(item.moment_kg_m for item in items)
    seats = np.sort(aircraft.seats)
    count = np.arange(seats.size + 1)
    zero_fuel = empty + count * a.passengers_kg_each
    if np.any(zero_fuel > assumptions.mzfw_kg):
        raise ValueError("Sweep loading model expects full passenger capacity below zero-fuel mass limit")
    bags = count * a.checked_bags_kg_each
    seat_mass = count * (a.passengers_kg_each - a.checked_bags_kg_each)
    prefix = np.r_[0, seats.cumsum()]
    min_seat_moment = (a.passengers_kg_each - a.checked_bags_kg_each) * prefix[count]
    max_seat_moment = (a.passengers_kg_each - a.checked_bags_kg_each) * (prefix[-1] - prefix[seats.size - count])
    fwd_bags_min = np.maximum(0, bags - a.aft_hold_kg)
    fwd_bags_max = np.minimum(bags, a.forward_hold_kg)
    if controlled:
        mean = seats.mean()
        min_seat_moment = np.maximum(min_seat_moment, seat_mass * (mean - PASSENGER_MEAN_TOLERANCE_M))
        max_seat_moment = np.minimum(max_seat_moment, seat_mass * (mean + PASSENGER_MEAN_TOLERANCE_M))
        fwd_bags_min = np.maximum(fwd_bags_min, bags * FORWARD_BAG_FRACTIONS[0])
        fwd_bags_max = np.minimum(fwd_bags_max, bags * FORWARD_BAG_FRACTIONS[1])
    hold_lever = o.baggageHoldX[0] - o.baggageHoldX[1]
    aft_hold_moment = bags * o.baggageHoldX[1]
    min_payload_moment = min_seat_moment + aft_hold_moment + fwd_bags_max * hold_lever
    max_payload_moment = max_seat_moment + aft_hold_moment + fwd_bags_min * hold_lever

    # CG varies monotonically with fuel within either tank segment.
    available = np.minimum(aircraft.wing_capacity + aircraft.center_capacity, sizing_mass - zero_fuel)
    wing_full = np.minimum(available, aircraft.wing_capacity)
    fuel = np.stack((np.zeros_like(available), wing_full, available))
    fuel_moment = np.minimum(fuel, aircraft.wing_capacity) * o.wingTankX
    fuel_moment += np.maximum(0, fuel - aircraft.wing_capacity) * o.centerTankX
    common = empty_moment + fuel_moment
    mass = zero_fuel + fuel
    fwd = (common + min_payload_moment) / mass
    aft = (common + max_payload_moment) / mass
    i, j = np.unravel_index(fwd.argmin(), fwd.shape)
    k, l = np.unravel_index(aft.argmax(), aft.shape)
    return {"forward_cg_x_m": float(fwd[i, j]), "aft_cg_x_m": float(aft[k, l]),
            "forward_cg_passengers": int(j), "aft_cg_passengers": int(l),
            "forward_cg_fuel_kg": float(fuel[i, j]), "aft_cg_fuel_kg": float(fuel[k, l])}


def ground_checks(d, bounds, ride, rigid_pitch, compressed_pitch):
    fwd, aft = bounds["forward_cg_x_m"], bounds["aft_cg_x_m"]
    wheelbase = d.mainGearX - d.noseGearX
    cg_height = BASE_CG_HEIGHT_RANGE_M[1] + ride
    aft_arm = d.mainGearX - aft
    forward_load = 100 * (d.mainGearX - fwd) / wheelbase
    aft_load = 100 * aft_arm / wheelbase
    tipback = degrees(atan2(aft_arm, cg_height))
    compressed_tipback = degrees(atan2(aft_arm, cg_height - COMPRESSION_M))
    tipback_gap = min(tipback - rigid_pitch, compressed_tipback - compressed_pitch)
    tread = (d.mainGearTrack + d.mainTireSpacing) / 2
    support_distance = tread * (fwd - d.noseGearX) / hypot(wheelbase, tread)
    overturn = degrees(atan2(cg_height, support_distance))
    return {"forward_nose_load_pct": forward_load, "aft_nose_load_pct": aft_load,
            "tipback_deg": tipback, "tipback_over_contact_deg": tipback_gap, "overturn_deg": overturn,
            "nose_load_pass": NOSE_LOAD_GUIDELINE[0] <= aft_load <= forward_load <= NOSE_LOAD_GUIDELINE[1],
            "tipback_pass": tipback >= PITCH_GUIDELINE_DEG and tipback_gap > 0,
            "overturn_pass": overturn <= OVERTURN_MAX_DEG}


def field_checks(aircraft, stretch_summary):
    model = FIELD.ConstraintModel(aircraft.aero, aircraft.engine)
    high_lift, field = FIELD.HIGH_LIFT["nominal"], FIELD.FIELDS["sea_level_isa"]
    takeoff, minimum_tw = model.takeoff(stretch_summary["takeoff_wing_loading_n_m2"], high_lift, field)
    tw = stretch_summary["static_takeoff_thrust_to_weight"]
    result = takeoff(tw)
    distance = result["takeoff_field_m"]
    landing_loading = model.landing_mass_kg * G0 / aircraft.aero.area
    landing_distance = model.landing_distance(landing_loading, high_lift, field)
    return {"nominal_stretch_takeoff_field_m": distance, "nominal_dispatch_landing_field_m": landing_distance,
            "nominal_oei_gradient_pct": result["oei_second_segment_gradient_pct"],
            "nominal_field_pass": (distance is not None and distance <= model.a.takeoff_limit_m
                                   and tw >= minimum_tw and landing_distance <= model.a.landing_limit_m)}


def assess(profile, fit, points, main_shift, ride, belly, primary, stretch, initial):
    # These four gear parameters affect display solids and mass inputs only.
    # Retain the measured ESP exterior, fuel tanks, baggage holds and seat stations.
    d = SimpleNamespace(**(vars(profile.design) | gear_settings(profile.design, main_shift, ride)))
    geometry = replace(profile, design=d)
    bay_start, bay_end = d.mainGearX - 1.25, d.mainGearX + 1.55
    package = {**fit, "pivot_in_wing": fit["pivot_in_wing"][main_shift],
               "main_bay_longitudinal_gap_m": min(bay_start - (geometry.outputs.centerTankX + d.centerTankLength / 2),
                                                  bay_start - d.forwardHoldEnd, d.aftHoldStart - bay_end)}
    stretch_aircraft = MissionModel(geometry, stretch)
    stretch_summary, stretch_rows, stretch_iterations = stretch_aircraft.close(initial_takeoff_kg=initial)
    sizing_mass = stretch_summary["takeoff_mass_kg"]
    primary_aircraft = MissionModel(geometry, primary, airframe_sizing_mass_kg=sizing_mass)
    primary_summary, primary_rows, primary_iterations = primary_aircraft.close(initial_takeoff_kg=sizing_mass)

    pitch_pivot = (d.mainGearX, 0, d.groundZ)
    roll_pivot = (d.mainGearX, (d.mainGearTrack + d.mainTireSpacing) / 2, d.groundZ)
    rigid, _, _ = contact_angle(points, pitch_pivot, 0, 0)
    compressed, contact_body, _ = contact_angle(points, pitch_pivot, 0, COMPRESSION_M)
    roll_clearance = min(clearance_at_angle(v, roll_pivot, 1, COMPRESSION_M, ROLL_GUIDELINE_DEG)
                         for v in points.values())

    bounds = cg_bounds(stretch_aircraft, sizing_mass, controlled=True)
    ground = ground_checks(d, bounds, ride, rigid, compressed)
    raw_bounds = cg_bounds(stretch_aircraft, sizing_mass, controlled=False)
    raw_ground = ground_checks(d, raw_bounds, ride, rigid, compressed)
    aero = stretch_aircraft.aero
    cg_forward_pct = 100 * (bounds["forward_cg_x_m"] - aero.mac_le) / aero.mac
    cg_aft_pct = 100 * (bounds["aft_cg_x_m"] - aero.mac_le) / aero.mac
    low_speed = aero.at_lift(.20, 0, .5)
    np_low = stretch_aircraft.neutral_point(.20, low_speed["wing_lift_slope_per_rad"])
    static_margin = min(100 * (np_low - aero.mac_le) / aero.mac,
                        *(row["neutral_point_pct_mac"] for row in (*primary_rows, *stretch_rows))) - cg_aft_pct

    rotation = rotation_screen(aero, sizing_mass, cg_forward_pct, TAKEOFF_SCREEN_INPUTS,
                               [{"ground_clearance_loss_m": COMPRESSION_M, "pitch_contact_deg": compressed}])[0]
    packaging_pass = (package["pivot_in_wing"] and package["aft_deck_fit"] and package["aft_hold_fit"]
                      and package["main_bay_longitudinal_gap_m"] >= d.baggageGearGap - 1e-7)
    pitch_pass = compressed >= PITCH_GUIDELINE_DEG
    mission_pass = all(
        summary[key] for summary in (primary_summary, stretch_summary)
        for key in ("primary_clean_cl_screen", "alternate_clean_cl_screen", "within_provisional_mtow",
                    "within_provisional_mlw", "within_provisional_mzfw")
    ) and min(primary_summary["tank_fuel_margin_kg"], stretch_summary["tank_fuel_margin_kg"]) >= 0
    field = field_checks(stretch_aircraft, stretch_summary)
    ground_static_pass = (pitch_pass and roll_clearance >= 0 and ground["nose_load_pass"]
                          and ground["tipback_pass"] and ground["overturn_pass"] and static_margin > 0)
    return {
        "main_shift_m": main_shift, "ride_height_increase_m": ride, "aft_belly_rise_m": belly,
        "main_gear_x_m": d.mainGearX, "main_strut_length_m": d.mainGearLength,
        "nose_strut_length_m": d.noseGearLength, "status": "closed",
        "stretch_takeoff_mass_kg": sizing_mass, "operating_empty_mass_kg": stretch_summary["operating_empty_mass_kg"],
        "design_takeoff_mass_kg": primary_summary["takeoff_mass_kg"],
        "design_block_fuel_kg": sum(primary_summary[key] for key in
                                   ("primary_trip_fuel_kg", "taxi_out_fuel_kg", "taxi_in_fuel_kg")),
        "stretch_tank_margin_kg": stretch_summary["tank_fuel_margin_kg"],
        "design_closure_residual_kg": primary_summary["closure_residual_kg"],
        "stretch_closure_residual_kg": stretch_summary["closure_residual_kg"],
        "design_iterations": len(primary_iterations), "stretch_iterations": len(stretch_iterations),
        "rigid_pitch_contact_deg": rigid, "compressed_pitch_contact_deg": compressed,
        "compressed_contact_body": contact_body, "compressed_5deg_roll_clearance_m": roll_clearance,
        "compressed_pitch_pass": pitch_pass, **bounds, **ground,
        **{f"unrestricted_{key}": value for key, value in {**raw_bounds, **raw_ground}.items()},
        "minimum_preliminary_static_margin_pct_mac": static_margin,
        "additional_trimmed_cl_needed_at_contact": rotation["additional_trimmed_cl_needed_at_contact"],
        "rotation_liftoff_kt_tas": rotation["liftoff_speed_kt_tas"],
        "clean_cl_extrapolated_past_screen": rotation["clean_cl_extrapolated_past_screen"],
        "rotation_authority": "unresolved",
        **package, "packaging_pass": packaging_pass, "mission_pass": mission_pass, **field,
        "ground_static_pass": ground_static_pass,
        "sweep_screen_pass": ground_static_pass and packaging_pass and mission_pass and field["nominal_field_pass"],
        "error": "",
    }


def plot(path, rows, baseline):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (pitch_ax, load_ax) = plt.subplots(1, 2, figsize=(11, 4.8), layout="constrained")
    at_baseline_station = [r for r in rows if r["main_shift_m"] == 0]
    for belly in BELLY_RISES_M:
        group = [r for r in at_baseline_station if r["aft_belly_rise_m"] == belly]
        pitch_ax.plot([r["ride_height_increase_m"] for r in group],
                      [r["compressed_pitch_contact_deg"] for r in group],
                      marker=".", label=f"{belly:.2f} m belly rise")
    pitch_ax.axhline(PITCH_GUIDELINE_DEG, color="#263947", lw=1, ls="--", label="15° touchdown guideline")
    pitch_ax.set(title="Touchdown clearance at the baseline main-wheel station",
                 xlabel="Static ride height increase (m)", ylabel="Pitch contact with 0.15 m clearance loss (deg)")

    for selected, label, color in (
        ([r for r in rows if not r["packaging_pass"]], "Static packaging screen missed", "#a8a8a8"),
        ([r for r in rows if r["packaging_pass"] and not r["sweep_screen_pass"]],
         "Packaging passed, another screen missed", "#2b6390"),
        ([r for r in rows if r["sweep_screen_pass"]], "All preliminary screens passed", "#32865f"),
    ):
        if selected:
            load_ax.scatter([r["forward_nose_load_pct"] for r in selected],
                            [r["compressed_pitch_contact_deg"] for r in selected],
                            color=color, s=14, alpha=.65, label=label)
    load_ax.scatter(baseline["forward_nose_load_pct"], baseline["compressed_pitch_contact_deg"],
                    color="#252525", marker="*", s=100, zorder=5, label="Baseline")
    load_ax.axhline(PITCH_GUIDELINE_DEG, color="#263947", lw=1, ls="--", label="15° touchdown guideline")
    load_ax.axvline(NOSE_LOAD_GUIDELINE[1], color="#8f4938", lw=1, ls=":", label="15% forward nose-load limit")
    load_ax.set(title="Touchdown clearance and forward nose load",
                xlabel="Forward controlled-envelope nose load (%)",
                ylabel="Pitch contact with 0.15 m clearance loss (deg)")
    for ax in (pitch_ax, load_ax):
        ax.grid(alpha=.22)
    pitch_ax.legend(frameon=False, fontsize=8, loc="lower right")
    load_ax.legend(facecolor="white", framealpha=.92, edgecolor="none", fontsize=8, loc="lower right")
    fig.savefig(path, dpi=190)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=SIZING / "results" / "gear-sizing")
    args = parser.parse_args()
    mission_inputs = {}
    csm_hash = hashlib.sha256(DEFAULT_CSM.read_bytes()).hexdigest()
    for name, folder in (("primary", SIZING / "results"), ("stretch", SIZING / "results" / "stretch")):
        inputs = json.loads((folder / "inputs.json").read_text())
        if inputs["csm_sha256"] != csm_hash:
            raise ValueError(f"Refresh the {name} closure for the working CSM")
        mission_inputs[name] = Mission(**inputs["mission"])
    initial = json.loads((SIZING / "results/stretch/summary.json").read_text())["takeoff_mass_kg"]
    closed, failed = [], []
    with TemporaryDirectory(prefix="project3-gear-sizing-") as scratch:
        csm = Path(scratch) / "gear-study.csm"
        study_csm(csm)
        study_source = csm.read_text()
        for belly in BELLY_RISES_M:
            overrides = {"aftBellyRise": belly}
            fit = {}
            profile = read_geometry(csm, design_overrides=overrides,
                                    inspect_exterior=lambda d, o, bodies: fit.update(profile_fit(d, o, bodies)))
            points = exterior_samples(RESOLUTION, csm, design_overrides=overrides)
            for shift, ride in product(MAIN_SHIFTS_M, RIDE_RISES_M):
                try:
                    closed.append(assess(profile, fit, points, shift, ride, belly,
                                         mission_inputs["primary"], mission_inputs["stretch"], initial))
                except (ValueError, RuntimeError) as error:
                    failed.append({"main_shift_m": shift, "ride_height_increase_m": ride,
                                   "aft_belly_rise_m": belly, "status": "failed", "error": str(error)})
            print(f"Finished {belly:.2f} m belly rise · {len(closed)} closures, {len(failed)} errors", flush=True)
    baseline = next(r for r in closed if all(r[key] == 0 for key in
                    ("main_shift_m", "ride_height_increase_m", "aft_belly_rise_m")))
    passing = sorted((r for r in closed if r["sweep_screen_pass"]), key=lambda r: r["design_block_fuel_kg"])
    for row in closed:
        row["design_block_fuel_delta_kg"] = row["design_block_fuel_kg"] - baseline["design_block_fuel_kg"]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fieldnames = tuple(baseline)
    write_csv(args.output_dir / "candidates.csv",
              [{key: row.get(key, "") for key in fieldnames} for row in (*closed, *failed)])
    plot(args.output_dir / "gear_sizing.png", closed, baseline)
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "baseline_csm_sha256": csm_hash,
        "study_csm_sha256": hashlib.sha256(study_source.encode()).hexdigest(),
        "missions": {key: asdict(mission) for key, mission in mission_inputs.items()},
        "main_shifts_m": MAIN_SHIFTS_M, "ride_height_increases_m": RIDE_RISES_M, "aft_belly_rises_m": BELLY_RISES_M,
        "compression_m": COMPRESSION_M, "base_cg_height_range_m": BASE_CG_HEIGHT_RANGE_M,
        "preliminary_static_margin_minimum_pct_mac": 0, "controlled_cabin_mean_tolerance_m": PASSENGER_MEAN_TOLERANCE_M,
        "controlled_forward_baggage_mass_fractions": FORWARD_BAG_FRACTIONS, "rotation": TAKEOFF_SCREEN_INPUTS,
        "field_assumptions": asdict(FIELD.FieldAssumptions()), "field": asdict(FIELD.FIELDS["sea_level_isa"]),
        "touchdown_and_tipback_minimum_deg": PITCH_GUIDELINE_DEG, "nose_load_limits_pct": NOSE_LOAD_GUIDELINE,
        "roll_clearance_check_deg": ROLL_GUIDELINE_DEG, "overturn_maximum_deg": OVERTURN_MAX_DEG,
    }, indent=2) + "\n")
    print(f"{len(passing)} of {len(closed)} closed layouts pass the preliminary sweep screens.")
    if passing:
        best = passing[0]
        print(f"Lowest modeled design block fuel among passes: {best['design_block_fuel_kg']:.1f} kg "
              f"at main shift {best['main_shift_m']:+.2f} m, ride height +{best['ride_height_increase_m']:.2f} m, "
              f"belly rise +{best['aft_belly_rise_m']:.2f} m.")


if __name__ == "__main__":
    main()
