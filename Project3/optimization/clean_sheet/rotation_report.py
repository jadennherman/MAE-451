"""Run the shared rotation physics on the independent winning geometry."""

import argparse
from dataclasses import replace
import hashlib
import json
from pathlib import Path

from Project3.aerodynamics.aero_model import write_csv
from Project3.optimization.clean_sheet.geometry import ROOT
from Project3.sizing.field_performance import ConstraintModel, FIELDS, HIGH_LIFT, FieldAssumptions
from Project3.sizing.loading import cg_bounds
from Project3.sizing.mission_benchmarks import close_mission
from Project3.sizing.rotation_physics import CONTROLS, RotationModel, takeoff_cg
from Project3.sizing.sizing_model import Mission
from Project3.weights.weights_model import read_geometry


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    folder = args.results
    csm = folder / "optimized-twinjet.csm"
    summary = json.loads((folder / "summary.json").read_text())
    csm_hash = hashlib.sha256(csm.read_bytes()).hexdigest()
    if summary.get("selected_csm_sha256", csm_hash) != csm_hash:
        raise ValueError("The ESP file differs from the verified independent candidate")
    selected = summary["verified"]
    geometry = read_geometry(csm)
    aircraft, stretch = close_mission(geometry, Mission(range_nm=3500))
    mass = stretch["takeoff_mass_kg"]
    if abs(mass - selected["stretch_takeoff_kg"]) > .20:
        raise ValueError("Saved ESP shape and independent verified mass disagree")
    cg = cg_bounds(aircraft, mass, controlled=True)
    forward_mass = (stretch["operating_empty_mass_kg"] + cg["forward_cg_fuel_kg"]
                    + cg["forward_cg_passengers"] * aircraft.weights.passengers_kg_each)
    loads = {"Full-payload stretch": (mass, takeoff_cg(aircraft, mass)),
             "Forward controlled CG": (forward_mass, cg["forward_cg_x_m"])}
    rows = []
    for loading, (takeoff_mass, x) in loads.items():
        for case, controls in CONTROLS.items():
            model = RotationModel(aircraft, takeoff_mass, x, controls, HIGH_LIFT[case],
                                  cg_height_m=-geometry.design.groundZ)
            result, _ = model.simulate(selected["touchdown_deg"])
            rows.append({"loading": loading, "case": case, "takeoff_mass_kg": takeoff_mass, "cg_x_m": x, **result})
    write_csv(folder / "rotation.csv", rows)
    nominal = next(r for r in rows if r["loading"] == "Full-payload stretch" and r["case"] == "nominal")
    field_sensitivity_m = None
    if nominal["liftoff_kt"] is not None:
        assumptions = replace(FieldAssumptions(), rotation_allowance_s=nominal["rotation_time_s"])
        field = ConstraintModel(aircraft.aero, aircraft.engine, assumptions)
        evaluate, _ = field.takeoff(stretch["takeoff_wing_loading_n_m2"], HIGH_LIFT["nominal"], FIELDS["sea_level_isa"])
        field_sensitivity_m = evaluate(stretch["static_takeoff_thrust_to_weight"])["takeoff_field_m"]
    (folder / "rotation_inputs.json").write_text(json.dumps({
        "csm_sha256": csm_hash,
        "compressed_touchdown_deg": selected["touchdown_deg"],
        "representative_cg_height_m": -geometry.design.groundZ,
        "nominal_field_with_rotation_time_only_m": field_sensitivity_m,
    }, indent=2) + "\n")
    for row in rows:
        print(row["loading"], row["case"], row["status"], row["pitch_clearance_at_end_deg"])


if __name__ == "__main__":
    main()
