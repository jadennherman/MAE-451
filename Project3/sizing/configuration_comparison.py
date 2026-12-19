"""Recompute matched conceptual checks for V1.01, V1.02 and the independent twinjet."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import hashlib
import json
from math import cos, inf, radians, sin
from pathlib import Path

import numpy as np

from Project3.aerodynamics.aero_model import FT, G0, write_csv
from Project3.geometry.ground_geometry import clearance_at_angle, contact_angle, exterior_samples
from Project3.sizing.field_performance import ConstraintModel, FIELDS, HIGH_LIFT, FieldAssumptions
from Project3.sizing.loading import COMPRESSION_M, cg_bounds, ground_checks
from Project3.sizing.mission_benchmarks import BENCHMARKS, PRIMARY, block_metrics, close_mission
from Project3.sizing.rotation_physics import CONTROLS, RotationModel, takeoff_cg
from Project3.sizing.sizing_model import Mission, MissionSensitivity
from Project3.weights.weights_model import read_geometry


PROJECT = Path(__file__).resolve().parents[1]
CONFIGURATIONS = (
    ("V1.01", PROJECT / "geometry" / "transport-v1.01.csm"),
    ("V1.02", PROJECT / "geometry" / "transport-v1.02.csm"),
    ("Independent twinjet", PROJECT / "optimization/clean_sheet/results/optimized-twinjet.csm"),
)


def root_cowl_coverage(d, pylon, cowl):
    """Check the fitted root cap and its tessellated interior against the cowl wall."""
    from pyEGADS import egads

    x0 = d.nacelleX + d.pylonLowerXOffset
    z0 = d.nacelleZ + d.pylonLowerZOffset
    tilt = radians(d.pylonLowerTilt)
    tess = pylon.makeTessBody((.075, .0008, 7))
    for i, _ in enumerate(pylon.getBodyTopos(egads.FACE), 1):
        xyz, _, _, _, faces, _ = tess.getTessFace(i)
        vertices = np.asarray(xyz)
        plane = (vertices[:, 0] - x0) * sin(tilt) + (vertices[:, 2] - z0) * cos(tilt)
        if np.max(np.abs(plane)) < 2e-6:
            centers = vertices[np.array(faces) - 1].mean(axis=1)
            points = np.concatenate((vertices, centers))
            return 100 * sum(bool(cowl.inTopology(tuple(p))) for p in points) / len(points)
    raise ValueError("Could not locate the inclined pylon root cap")


def inspect_pylons(d, o, bodies):
    from pyEGADS import egads

    max_z = max(body.getBoundingBox()[1][2] for group in bodies.values() for body in group)
    overlap = {}
    for side, sign in (("port", -1), ("starboard", 1)):
        def body_on_side(name):
            return next(body for body in bodies[name] if body.getMassProperties()[2][1] * sign > 0)
        pylon = body_on_side("Pylon")
        for name in ("Wing", "Nacelle"):
            intersect = pylon.generalBoolean(body_on_side(name), egads.INTERSECTION)
            overlap[f"{side}_pylon_{name.lower()}_overlap_m3"] = sum(
                abs(child.getMassProperties()[0]) for child in intersect.getTopology()[4])
        overlap[f"{side}_pylon_root_cowl_coverage_pct"] = (
            root_cowl_coverage(d, pylon, body_on_side("Nacelle")) if hasattr(d, "pylonLowerTilt") else None)
    return {"airport_height_m": max_z - d.groundZ, **overlap}


def compare(configuration):
    label, csm = configuration
    packaging = {}
    geometry = read_geometry(csm, inspect_exterior=lambda d, o, b: packaging.update(inspect_pylons(d, o, b)))
    d, o = geometry.design, geometry.outputs
    surface = exterior_samples((.20, .002, 12), csm)
    pivot = (d.mainGearX, 0., d.groundZ)
    rigid = contact_angle(surface, pivot, 0, 0)[0]
    pitch, controlling, _ = contact_angle(surface, pivot, 0, COMPRESSION_M)
    roll_pivot = (d.mainGearX, (d.mainGearTrack + d.mainTireSpacing) / 2, d.groundZ)
    roll = min(clearance_at_angle(points, roll_pivot, 1, COMPRESSION_M, 5.) for points in surface.values())
    stretch, stretched = close_mission(geometry, Mission(range_nm=3500))
    sizing_mass = stretched["takeoff_mass_kg"]
    _, required = close_mission(geometry, Mission(range_nm=3300), airframe_mass=sizing_mass)
    approved = cg_bounds(stretch, sizing_mass, controlled=True)
    raw = cg_bounds(stretch, sizing_mass, controlled=False)
    gear = ground_checks(d, approved, 0., rigid, pitch, cg_height_m=-d.groundZ + .75)
    raw_gear = ground_checks(d, raw, 0., rigid, pitch, cg_height_m=-d.groundZ + .75)
    aft_mac = 100 * (approved["aft_cg_x_m"] - stretch.aero.mac_le) / stretch.aero.mac
    low_speed = stretch.aero.at_lift(.20, 0, .5)
    low_np = stretch.neutral_point(.20, low_speed["wing_lift_slope_per_rad"])
    static_margin = min(100 * (low_np - stretch.aero.mac_le) / stretch.aero.mac,
                        *(s["minimum_primary_static_margin_pct_mac"] + s["minimum_primary_cg_pct_mac"]
                          for s in (required, stretched))) - aft_mac
    performance = ConstraintModel(stretch.aero, stretch.engine)
    high_lift = HIGH_LIFT["nominal"]
    fields = []
    for name, field in FIELDS.items():
        takeoff, _ = performance.takeoff(stretched["takeoff_wing_loading_n_m2"], high_lift, field)
        run = takeoff(stretched["static_takeoff_thrust_to_weight"])
        landing = performance.landing_distance(performance.landing_mass_kg * G0 / stretch.aero.area, high_lift, field)
        fields.append({"configuration": label, "field": name, "takeoff_m": run["takeoff_field_m"],
                       "dispatch_landing_m": landing, "oei_gradient_pct": run["oei_second_segment_gradient_pct"]})
    nominal = fields[0]
    benchmark_results = []
    for benchmark in BENCHMARKS:
        airplane, summary = close_mission(geometry, benchmark.mission(), airframe_mass=sizing_mass)
        benchmark_results.append({"configuration": label, "route": benchmark.route,
                                  **block_metrics(benchmark, airplane, summary)})
    bos_mia = next(row for row in benchmark_results if row["route"] == PRIMARY.route)
    sensitivity = [{"configuration": label, "case": "Nominal", **bos_mia}]
    for name, inputs in (("Clean drag +5%", MissionSensitivity(clean_drag_factor=1.05)),
                         ("Airborne fuel flow +5%", MissionSensitivity(airborne_fuel_flow_factor=1.05))):
        airplane, summary = close_mission(geometry, PRIMARY.mission(), inputs, airframe_mass=sizing_mass)
        sensitivity.append({"configuration": label, "case": name, "route": PRIMARY.route,
                            **block_metrics(PRIMARY, airplane, summary)})
    representative_cg_height = -d.groundZ
    rotation = RotationModel(stretch, sizing_mass, takeoff_cg(stretch, sizing_mass),
                             CONTROLS["nominal"], high_lift, cg_height_m=representative_cg_height)
    result, _ = rotation.simulate(pitch)
    adjusted = None
    if result["liftoff_kt"] is not None:
        adjusted_model = ConstraintModel(stretch.aero, stretch.engine,
                                         replace(FieldAssumptions(), rotation_allowance_s=result["rotation_time_s"]))
        adjusted_field, _ = adjusted_model.takeoff(stretched["takeoff_wing_loading_n_m2"], high_lift,
                                                  FIELDS["sea_level_isa"])
        adjusted = adjusted_field(stretched["static_takeoff_thrust_to_weight"])["takeoff_field_m"]
    check_keys = ("primary_clean_cl_screen", "alternate_clean_cl_screen", "within_provisional_mtow",
                  "within_provisional_mlw", "within_provisional_mzfw")
    row = {
        "configuration": label, "csm": str(csm.relative_to(PROJECT)),
        "csm_sha256": hashlib.sha256(csm.read_bytes()).hexdigest(),
        "seats": len(stretch.seats), "payload_kg": stretched["payload_mass_kg"],
        "fuselage_length_m": d.fuselageLength, "fuselage_diameter_m": d.fuselageDiameter,
        "wing_area_m2": d.wingArea, "aspect_ratio": d.wingSpan**2 / d.wingArea,
        "wing_span_m": d.wingSpan, "wing_sweep_deg": d.wingSweep, "wing_root_x_m": d.wingRootX,
        "horizontal_tail_area_m2": d.horizontalArea, "vertical_tail_area_m2": d.verticalArea,
        "nose_gear_x_m": d.noseGearX, "main_gear_x_m": d.mainGearX, "ground_z_m": d.groundZ,
        "pylon_lower_chord_m": d.pylonLowerChord, "pylon_upper_chord_m": d.pylonUpperChord,
        "pylon_thickness_ratio": d.pylonThickness, "pylon_total_wetted_area_m2": geometry.areas_m2["Pylon"],
        "gross_wing_tank_volume_m3": o.grossWingTankVolume, "gross_center_tank_volume_m3": o.grossCenterTankVolume,
        "operating_empty_mass_kg": stretched["operating_empty_mass_kg"], "design_takeoff_mass_kg": required["takeoff_mass_kg"],
        "stretch_takeoff_mass_kg": sizing_mass, "design_tank_margin_kg": required["tank_fuel_margin_kg"],
        "stretch_tank_margin_kg": stretched["tank_fuel_margin_kg"],
        "design_cruise_thrust_margin_n": required["top_of_cruise_thrust_margin_n"],
        "stretch_cruise_thrust_margin_n": stretched["top_of_cruise_thrust_margin_n"],
        "design_clean_and_mass_checks": all(required[k] for k in check_keys),
        "stretch_clean_and_mass_checks": all(stretched[k] for k in check_keys),
        "bos_mia_block_fuel_kg": bos_mia["block_fuel_kg"], "bos_mia_block_fuel_us_gal": bos_mia["block_fuel_us_gal"],
        "bos_mia_saving_pct": bos_mia["saving_vs_better_incumbent_pct"], "bos_mia_block_min": bos_mia["block_minutes"],
        "nominal_takeoff_m": nominal["takeoff_m"], "nominal_landing_m": nominal["dispatch_landing_m"],
        "nominal_oei_gradient_pct": nominal["oei_gradient_pct"], "compressed_touchdown_deg": pitch,
        "pitch_controlling_body": controlling, "roll_clearance_at_5_deg_m": roll,
        "static_tipback_deg": gear["tipback_deg"], "lateral_overturn_deg": gear["overturn_deg"],
        "minimum_controlled_nose_load_pct": gear["aft_nose_load_pct"],
        "maximum_controlled_nose_load_pct": gear["forward_nose_load_pct"],
        "minimum_unrestricted_nose_load_pct": raw_gear["aft_nose_load_pct"],
        "maximum_unrestricted_nose_load_pct": raw_gear["forward_nose_load_pct"],
        "preliminary_minimum_static_margin_pct_mac": static_margin,
        "rotation_time_s": result["rotation_time_s"], "rotation_pitch_margin_deg": result["pitch_clearance_at_end_deg"],
        "rotation_liftoff_kt": result["liftoff_kt"], "rotation_scheduled_liftoff_kt": result["scheduled_liftoff_kt"],
        "nominal_takeoff_using_rotation_time_only_m": adjusted,
        **packaging,
    }
    row["nominal_comparison_checks_pass"] = bool(
        row["seats"] == 175 and row["wing_span_m"] < 118 * FT and row["airport_height_m"] < 45 * FT
        and all(row[k] for k in ("design_clean_and_mass_checks", "stretch_clean_and_mass_checks"))
        and min(row["design_tank_margin_kg"], row["stretch_tank_margin_kg"]) >= 0
        and min(row["design_cruise_thrust_margin_n"], row["stretch_cruise_thrust_margin_n"]) >= 0
        and row["bos_mia_saving_pct"] >= 5 and (nominal["takeoff_m"] or inf) <= 2300
        and nominal["dispatch_landing_m"] <= 1800 and nominal["oei_gradient_pct"] >= 2.4
        and pitch >= 15 and roll > 0 and static_margin > 0 and result["liftoff_kt"] is not None
        and all(gear[k] for k in ("nose_load_pass", "tipback_pass", "overturn_pass"))
        and all(v > 0 for k, v in packaging.items() if k.endswith("_overlap_m3"))
        and all(v is None or v == 100 for k, v in packaging.items() if k.endswith("_coverage_pct"))
    )
    return row, fields, benchmark_results, sensitivity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "sizing/results/configuration-comparison")
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=3) as pool:
        results = list(pool.map(compare, CONFIGURATIONS))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for file, rows in (("configurations", [r[0] for r in results]),
                       ("field_sensitivity", [row for r in results for row in r[1]]),
                       ("matched_routes", [row for r in results for row in r[2]]),
                       ("fuel_sensitivity", [row for r in results for row in r[3]])):
        write_csv(args.output_dir / f"{file}.csv", rows)
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "design_mission_nm": 3300, "stretch_mission_nm": 3500,
        "wing_span_limit_m": 118 * FT, "airport_height_limit_m": 45 * FT,
        "compressed_clearance_loss_m": COMPRESSION_M,
        "field_comparison_mass": "3500 nmi closure for takeoff; 69 t for dispatch landing",
    }, indent=2) + "\n")
    for design, *_ in results:
        print(design["configuration"], design["nominal_comparison_checks_pass"], design["bos_mia_block_fuel_kg"])


if __name__ == "__main__":
    main()
