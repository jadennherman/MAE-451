"""Evaluate a forward nose-wheel station on the selected V1 airframe."""

from csv import DictReader
import hashlib
import json
from pathlib import Path

from Project3.aerodynamics.aero_model import write_csv
from Project3.geometry.aft_body_study import CANDIDATE, SELECTED_RIDE_RISE_M
from Project3.geometry.gear_audit import exterior_samples
from Project3.sizing.gear_sizing import RESOLUTION, assess, gear_settings, profile_fit
from Project3.sizing.sizing_model import Mission
from Project3.weights.weights_model import read_geometry


GEOMETRY = Path(__file__).resolve().parent
STATIONS_M = (4.65, 3.55, 3.40, 3.30, 3.20, 3.10, 3.00)
PACKAGING_ALLOWANCE_M = .025
V101_NOSE_STATION_M = 3.30
RELOCATED_BAY_LENGTH_M = 3.22
V101 = GEOMETRY / "transport-v1.01.csm"


def nose_bay_fit(fuselage, bay, cabin_floor_z):
    """Check physical bay containment and a 25 mm skin and floor allowance."""
    from pyEGADS import egads

    low, high = bay.getBoundingBox()
    gap = PACKAGING_ALLOWANCE_M
    clearance_box = fuselage.context.makeSolidBody(
        egads.BOX, [*[v - gap for v in low], *[b - a + 2 * gap for a, b in zip(low, high)]],
    )

    def outside_volume(solid):
        model = fuselage.generalBoolean(solid, egads.INTERSECTION)
        inside = sum(body.getMassProperties()[0] for body in model.getTopology()[4])
        return max(0., solid.getMassProperties()[0] - inside)

    outside = outside_volume(bay)
    outside_with_allowance = outside_volume(clearance_box)
    floor_gap = cabin_floor_z - .06 - high[2]
    return {
        "nose_bay_outside_skin_m3": outside,
        "nose_bay_with_allowance_outside_skin_m3": outside_with_allowance,
        "nose_bay_vertical_gap_to_floor_m": floor_gap,
        "nose_bay_fit": outside_with_allowance <= 1e-6 and floor_gap >= gap,
    }


def main():
    output = GEOMETRY / "results" / "nose-gear"
    previous = GEOMETRY / "results" / "aft-body"
    v1_hash = hashlib.sha256(CANDIDATE.read_bytes()).hexdigest()
    if json.loads((previous / "inputs.json").read_text())["csm_sha256"] != v1_hash:
        raise ValueError("Refresh the V1 sizing study before testing gear stations")
    with (previous / "gear_layouts.csv").open(newline="") as source:
        selected = next(r for r in DictReader(source) if float(r["main_shift_m"]) == 0
                        and float(r["ride_height_increase_m"]) == SELECTED_RIDE_RISE_M)
    initial = float(selected["stretch_takeoff_mass_kg"])
    baseline = read_geometry()
    original_ride = gear_settings(baseline.design, 0, 0)
    v101 = read_geometry(V101)
    if (v101.design.noseGearX, v101.design.noseBayLength) != (V101_NOSE_STATION_M, RELOCATED_BAY_LENGTH_M):
        raise ValueError("V1.01 gear settings must match the selected study layout")
    points = exterior_samples(RESOLUTION, CANDIDATE)
    rows = []
    for station in STATIONS_M:
        fit, bay_fit = {}, {}

        def inspect(d, o, bodies):
            from pyEGADS import egads

            fit.update(profile_fit(d, o, bodies))
            fuselage = bodies["Fuselage"][0]
            bay = fuselage.context.makeSolidBody(
                egads.BOX, [d.noseGearX - .25, -d.noseBayWidth / 2, d.noseBayBottomZ,
                            d.noseBayLength, d.noseBayWidth, d.noseBayHeight],
            )
            bay_fit.update(nose_bay_fit(fuselage, bay, d.cabinFloorZ))

        overrides = original_ride | {"noseGearX": station}
        if station != STATIONS_M[0]:
            overrides["noseBayLength"] = RELOCATED_BAY_LENGTH_M
        geometry = read_geometry(CANDIDATE, design_overrides=overrides,
                                 inspect_exterior=inspect)
        row = assess(geometry, fit, points, 0., SELECTED_RIDE_RISE_M, 0.,
                     Mission(), Mission(range_nm=3500), initial)
        d = geometry.design
        bay_aft = station - .25 + d.noseBayLength
        stow_aft_gap = bay_aft - station - row["nose_strut_length_m"] - d.noseTireRadius
        stow_width_gap = d.noseBayWidth - d.noseTireSpacing - d.noseTireWidth
        stow_height_gap = d.noseBayHeight - 2 * d.noseTireRadius
        stow_dimensions_pass = (stow_aft_gap >= PACKAGING_ALLOWANCE_M
                                and min(stow_width_gap, stow_height_gap) >= 2 * PACKAGING_ALLOWANCE_M - 1e-8)
        row.update(bay_fit, nose_wheel_station_m=station, nose_bay_aft_station_m=bay_aft,
                   nose_bay_length_m=d.noseBayLength, stow_aft_gap_m=stow_aft_gap,
                   stow_total_width_gap_m=stow_width_gap, stow_total_height_gap_m=stow_height_gap,
                   stow_dimensions_pass=stow_dimensions_pass,
                   forward_hold_gross_m3=geometry.outputs.baggageHoldVolume[0],
                   forward_hold_cg_m=geometry.outputs.baggageHoldX[0],
                   nose_bay_gap_to_forward_hold_m=d.forwardHoldStart - bay_aft,
                   three_gear_guidelines_pass=all(row[k] for k in
                                                  ("compressed_pitch_pass", "tipback_pass", "nose_load_pass")))
        # V1's original bay recess already removes its overlap with the hold.
        # A relocated bay must retain the modeled hold volume as well.
        v1_hold_m3 = rows[0]["forward_hold_gross_m3"] if rows else row["forward_hold_gross_m3"]
        row["layout_pass"] = (row["sweep_screen_pass"] and row["nose_bay_fit"] and stow_dimensions_pass
                              and row["forward_hold_gross_m3"] >= v1_hold_m3 - 1e-6)
        rows.append(row)
        print(f"x = {station:.2f} m · nose load {row['forward_nose_load_pct']:.2f}% · "
              f"bay pass {row['nose_bay_fit']} · guidelines pass {row['three_gear_guidelines_pass']}", flush=True)

    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "layouts.csv", rows)
    (output / "inputs.json").write_text(json.dumps({
        "v1_csm_sha256": v1_hash, "nose_wheel_stations_m": STATIONS_M,
        "v101_csm_sha256": hashlib.sha256(V101.read_bytes()).hexdigest(),
        "v101_nose_station_m": V101_NOSE_STATION_M, "relocated_bay_length_m": RELOCATED_BAY_LENGTH_M,
        "ride_height_increase_m": SELECTED_RIDE_RISE_M, "bay_packaging_allowance_m": PACKAGING_ALLOWANCE_M,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
