"""Screen NASA section geometry against the existing V1.02 wing and cruise loads."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.special import comb

from Project3.aerodynamics.aero_model import FT, G0, standard_atmosphere, write_csv
from Project3.sizing.field_performance import ConstraintModel, FIELDS, HIGH_LIFT
from Project3.sizing.mission_benchmarks import close_mission
from Project3.sizing.sizing_model import Mission, MissionModel
from Project3.weights.weights_model import read_geometry


AERO = Path(__file__).resolve().parent
GEOMETRY = AERO.parent / "geometry"
V102 = GEOMETRY / "transport-v1.02.csm"
PROFILES = {"sc20412": (.40, .12), "sc20612": (.60, .12),
            "sc20610": (.60, .10), "sc20714": (.70, .14)}
SECTIONS = {"root": "sc20612", "kink": "sc20612", "tip": "sc20610"}
ORDER = 9


def read_coordinates(code):
    file = AERO / "airfoils" / f"{code}.dat"
    lines = [line.strip() for line in file.read_text().splitlines() if line.strip() and not line.startswith("#")]
    upper_count, lower_count = (int(float(value)) for value in lines[1].split())
    coordinates = np.array([[float(value) for value in line.split()] for line in lines[2:]])
    if len(coordinates) != upper_count + lower_count:
        raise ValueError(f"Unexpected ordinate count in {file.name}")
    return coordinates[:upper_count], coordinates[upper_count:]


def kulfan_basis(x):
    x = np.atleast_1d(x)
    n = np.arange(ORDER + 1)
    shape = comb(ORDER, n) * x[:, None]**n * (1-x[:, None])**(ORDER-n)
    return np.sqrt(x[:, None]) * (1-x[:, None]) * shape


def fit_section(coordinates):
    weights, endpoints = [], []
    for surface in coordinates:
        x, z = surface.T
        ztail = z[-1]
        weights.append(np.linalg.lstsq(kulfan_basis(x), z - x * ztail, rcond=None)[0])
        endpoints.append(ztail)
    return np.array(weights), np.array(endpoints)


def ordinate(cst, x):
    weights, endpoints = cst
    return kulfan_basis(x) @ weights.T + np.outer(x, endpoints)


def scale_thickness(cst, target):
    x = (1-np.cos(np.linspace(0., np.pi, 1801)))/2
    z = ordinate(cst, x)
    factor = target / max(z[:, 0] - z[:, 1])
    weights, endpoints = cst
    # Retain the donor camber line and resize only the half-thickness.
    weights = weights.mean(axis=0) + factor * (weights - weights.mean(axis=0))
    endpoints = endpoints.mean() + factor * (endpoints - endpoints.mean())
    return weights, endpoints


def write_candidate(path, cst, geometry):
    text = V102.read_text().replace(
        "# V1.02 optimized-style pylons on the V1.01 airframe.",
        "# V2 airfoil geometry candidate on the V1.02 planform.",
    ).replace(
        "# The NACA sections provide placeholder loft thickness and camber.",
        "# NASA SC(2) donor contours fitted with ESP's Kulfan primitive.",
    )

    def params(array):
        return '"' + "; ".join(f"{value:.10g}" for value in array) + '"'

    for name, donor in SECTIONS.items():
        weights, endpoints = scale_thickness(cst[donor], getattr(geometry.design, f"{name}Thickness"))
        old = f"    udprim naca Thickness {name}Thickness Camber 0.015"
        new = (f'    udparg kulfan class "0.5; 1" ztail {params(endpoints)}\n'
               f"    udparg kulfan aupper {params(weights[0])} numpts 161\n"
               f"    udprim kulfan alower {params(weights[1])}")
        if text.count(old) != 1:
            raise ValueError(f"Expected one V1.02 placeholder section at {name}")
        text = text.replace(old, new)
    path.write_text(text)


def attachment_probe(d, _, groups):
    from pyEGADS import egads
    volumes = []
    mains = []
    clearances = []
    z = d.groundZ + d.mainTireRadius + np.sqrt(d.mainGearLength**2 - d.mainGearPivotOffset**2)
    for side in (-1., 1.):
        def body(name):
            return next(item for item in groups[name] if item.getMassProperties()[2][1] * side > 0)
        wing = body("Wing")
        overlap = body("Pylon").generalBoolean(wing, egads.INTERSECTION)
        volumes.append(sum(abs(c.getMassProperties()[0]) for c in overlap.getTopology()[4]))
        pivot = (d.mainGearX - d.mainGearPivotOffset, side * d.mainGearTrack / 2, z)
        inside = wing.inTopology(pivot)
        distance = min(np.linalg.norm(np.subtract(face.invEvaluate(pivot)[1], pivot))
                       for face in wing.getBodyTopos(egads.FACE))
        mains.append(inside)
        clearances.append(distance if inside else -distance)
    return {"minimum_pylon_wing_overlap_m3": min(volumes), "both_main_pivots_in_wing": all(mains),
            "minimum_signed_pivot_skin_distance_mm": 1000 * min(clearances)}


def section_targets(aircraft, trajectory):
    points = [row for row in trajectory if row["phase"] == "Primary cruise"]
    altitude = aircraft.m.cruise_ft * FT
    mach = aircraft.m.cruise_mach
    _, density, sound, viscosity = standard_atmosphere(altitude)
    aero = aircraft.aero
    result = []
    for position in (.20, .35, .50, .65, .80):
        f = aero.wing.span_fraction
        chord = np.interp(position, f, aero.wing.chord)
        re = density * sound * mach * chord / viscosity
        for label, row in (("Cruise entry", points[0]), ("Cruise exit", points[-1])):
            solution = aero.at_lift(mach, altitude, row["cl"], row["cg_pct_mac"], include_wing_strips=True)
            strips = solution["wing_strips"]
            result.append({"semispan_fraction": position, "condition": label, "mach": mach,
                           "aircraft_cl": row["cl"], "chord_m": chord, "reynolds_number": re,
                           "thickness_ratio": np.interp(position, f, aero.wing.thickness),
                           "section_cl": np.interp(position, f, strips["section_cl"]),
                           "korn_drag_divergence_mach": np.interp(position, f, strips["section_mdd"])})
    return result


def closure_checks(path, geometry, fit):
    aircraft, stretch = close_mission(geometry, Mission(range_nm=3500))
    _, design = close_mission(geometry, Mission(), airframe_mass=stretch["takeoff_mass_kg"])
    field, lift = FIELDS["sea_level_isa"], HIGH_LIFT["nominal"]
    model = ConstraintModel(aircraft.aero, aircraft.engine)
    evaluate, _ = model.takeoff(stretch["takeoff_wing_loading_n_m2"], lift, field)
    result = evaluate(stretch["static_takeoff_thrust_to_weight"])
    return {"configuration": path.stem, "wing_gross_tank_m3": geometry.outputs.grossWingTankVolume,
            "wing_wetted_area_m2": geometry.areas_m2["Wing"],
            "design_takeoff_mass_kg": design["takeoff_mass_kg"],
            "stretch_takeoff_mass_kg": stretch["takeoff_mass_kg"],
            "design_tank_margin_kg": design["tank_fuel_margin_kg"],
            "stretch_tank_margin_kg": stretch["tank_fuel_margin_kg"],
            "nominal_takeoff_m": result["takeoff_field_m"],
            "nominal_dispatch_landing_m": model.landing_distance(model.landing_mass_kg * G0 / aircraft.aero.area, lift, field),
            **fit}


def render(path, candidates, loads):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (shape, span) = plt.subplots(1, 2, figsize=(10.7, 4.1), layout="constrained")
    x = (1-np.cos(np.linspace(0., np.pi, 401)))/2
    for (code, cst), color in zip(candidates.items(), ("#76818a", "#235d83", "#308260", "#a46249")):
        z = ordinate(cst, x)
        shape.plot(x, z[:, 0], color=color, label=f"SC(2)-{code[3:]}")
        shape.plot(x, z[:, 1], color=color)
    shape.set(title="NASA donor section shapes", xlabel="Chord fraction", ylabel="Height / chord", aspect="equal")
    shape.set_ylim(-.095, .095)
    lo = [r for r in loads if r["condition"] == "Cruise exit"]
    hi = [r for r in loads if r["condition"] == "Cruise entry"]
    stations = [r["semispan_fraction"] * 100 for r in lo]
    span.fill_between(stations, [r["section_cl"] for r in lo], [r["section_cl"] for r in hi],
                      color="#317095", alpha=.23, label="V1.02 cruise lift range")
    for target, color in ((.40, "#76818a"), (.60, "#235d83"), (.70, "#a46249")):
        span.axhline(target, color=color, lw=.85, ls="--", label=f"Donor design lift {target:.2f}")
    span.set(title="V1.02 cruise section loading", xlabel="Semispan (%)", ylabel="Section lift coefficient")
    for ax in (shape, span):
        ax.grid(alpha=.2)
    shape.legend(frameon=False, fontsize=8, ncol=2, loc="upper center", bbox_to_anchor=(.5, -.54))
    span.legend(frameon=False, fontsize=8, ncol=2, loc="upper center", bbox_to_anchor=(.5, -.18))
    fig.savefig(path, dpi=185)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=AERO / "results/airfoil-screen")
    args = parser.parse_args()
    folder = args.output_dir
    folder.mkdir(parents=True, exist_ok=True)
    fits, sections = {}, []
    for code, (design_cl, nominal_tc) in PROFILES.items():
        coordinates = read_coordinates(code)
        cst = fit_section(coordinates)
        fits[code] = cst
        error = max(float(np.max(np.abs(ordinate(cst, a[:, 0])[:, side] - a[:, 1])))
                    for side, a in enumerate(coordinates))
        if error > .001:
            raise ValueError(f"{code} contour fit misses its published ordinates by {error:.5f} chord")
        at_spars = np.diff(ordinate(cst, [.18, .69]), axis=1).ravel() * -1
        sections.append({"section": f"SC(2)-{code[3:]}", "design_section_cl": design_cl,
                         "nominal_thickness_ratio": nominal_tc, "front_spar_depth_ratio": at_spars[0],
                         "rear_spar_depth_ratio": at_spars[1], "max_fit_error_chord_fraction": error})
    write_csv(folder / "donor_sections.csv", sections)
    vfit, cfit = {}, {}
    v102 = read_geometry(V102, inspect_exterior=lambda *a: vfit.update(attachment_probe(*a)))
    candidate = folder / "transport-v2-airfoil-candidate.csm"
    write_candidate(candidate, fits, v102)
    v2 = read_geometry(candidate, inspect_exterior=lambda *a: cfit.update(attachment_probe(*a)))
    rows = [closure_checks(V102, v102, vfit), closure_checks(candidate, v2, cfit)]
    write_csv(folder / "geometry_and_closure.csv", rows)
    aircraft = MissionModel(v102, Mission(), airframe_sizing_mass_kg=rows[0]["stretch_takeoff_mass_kg"])
    _, trajectory, _ = aircraft.close(initial_takeoff_kg=rows[0]["design_takeoff_mass_kg"])
    targets = section_targets(aircraft, trajectory)
    write_csv(folder / "cruise_section_targets.csv", targets)
    render(folder / "airfoil_screen.png", fits, targets)
    (folder / "inputs.json").write_text(json.dumps({
        "v102_csm_sha256": hashlib.sha256(V102.read_bytes()).hexdigest(),
        "candidate_csm_sha256": hashlib.sha256(candidate.read_bytes()).hexdigest(),
        "sections": SECTIONS, "cst_order": ORDER, "mission": "3300 nmi, Mach 0.78, FL350",
        "section_data": {code: f"https://m-selig.ae.illinois.edu/ads/coord/{code}.dat" for code in PROFILES},
        "aero_scope": "Existing conceptual model; no airfoil-specific transonic polars imposed",
    }, indent=2) + "\n")
    for row in rows:
        print(row)


if __name__ == "__main__":
    main()
