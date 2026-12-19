"""Size the V1.01 wing with LCsolver and verify candidate designs in ESP."""

import argparse
import hashlib
import json
from math import dist, sqrt
from pathlib import Path
import re

import lcsolver
from lcsolver import Formulation
import numpy as np

from Project3.aerodynamics.aero_model import FT, G0, write_csv
from Project3.geometry.ground_geometry import clearance_at_angle, contact_angle, exterior_samples
from Project3.geometry.wing_planform import wing_overrides
from Project3.sizing.field_performance import FIELDS, HIGH_LIFT, ConstraintModel
from Project3.sizing.loading import COMPRESSION_M, cg_bounds, ground_checks
from Project3.sizing.mission_benchmarks import PRIMARY, block_metrics, close_mission
from Project3.sizing.sizing_model import Mission
from Project3.weights.weights_model import DEFAULT_CSM, read_geometry


CSM = DEFAULT_CSM.with_name("transport-v1.01.csm")
AREAS = (121.5, 123.0, 124.0, 126.0)
ASPECT_RATIOS = (10.10, 10.40, 10.65)
SPAN_LIMIT_M = 118 * FT
RESOLUTION = (.20, .002, 12)
METRICS = {
    "takeoff_margin_m": 100, "landing_margin_m": 30, "oei_margin_pct": 1, "tank_margin_kg": 500,
    "minimum_static_margin_pct_mac": 30, "forward_nose_load_margin_pct": .5,
    "aft_nose_load_margin_pct": 2, "tipback_margin_deg": 2, "tipback_contact_margin_deg": 1,
    "overturn_margin_deg": 6, "main_pivot_skin_margin_m": .10,
}


def pivot_margin(d, _outputs, bodies):
    from pyEGADS import egads

    x = d.mainGearX - d.mainGearPivotOffset
    z = d.groundZ + d.mainTireRadius + sqrt(d.mainGearLength**2 - d.mainGearPivotOffset**2)
    result = []
    for side in (-1, 1):
        p = (x, side * d.mainGearTrack / 2, z)
        wing = min(bodies["Wing"], key=lambda b: abs(p[1] - b.getMassProperties()[2][1]))
        distance = min(dist(p, f.invEvaluate(p)[1]) for f in wing.getBodyTopos(egads.FACE))
        result.append(distance if wing.inTopology(p) else -distance)
    return min(result)


def gear_angles(d, surfaces):
    pivot = (d.mainGearX, 0., d.groundZ)
    rigid = contact_angle(surfaces, pivot, 0, 0)[0]
    compressed = contact_angle(surfaces, pivot, 0, COMPRESSION_M)[0]
    roll = (d.mainGearX, (d.mainGearTrack + d.mainTireSpacing) / 2, d.groundZ)
    return rigid, compressed, min(clearance_at_angle(v, roll, 1, COMPRESSION_M, 5) for v in surfaces.values())


def evaluate(reference, area, ar, angles, *, verify_exterior=False):
    mounting = []
    overrides = wing_overrides(reference, area, ar)
    geometry = read_geometry(CSM, design_overrides=overrides,
                             inspect_exterior=lambda *args: mounting.append(pivot_margin(*args)))
    if verify_exterior:
        angles = gear_angles(geometry.design, exterior_samples(RESOLUTION, CSM, design_overrides=overrides))
    aircraft, stretch = close_mission(geometry, Mission(range_nm=3500))
    mass = stretch["takeoff_mass_kg"]
    _, design = close_mission(geometry, Mission(), airframe_mass=mass)
    benchmark, route = close_mission(geometry, PRIMARY.mission(), airframe_mass=mass)
    comparison = block_metrics(PRIMARY, benchmark, route)
    performance = ConstraintModel(aircraft.aero, aircraft.engine)
    lift, field = HIGH_LIFT["nominal"], FIELDS["sea_level_isa"]
    takeoff, _ = performance.takeoff(stretch["takeoff_wing_loading_n_m2"], lift, field)
    takeoff = takeoff(stretch["static_takeoff_thrust_to_weight"])
    landing = performance.landing_distance(performance.landing_mass_kg * G0 / area, lift, field)
    bounds = cg_bounds(aircraft, mass, controlled=True)
    ground = ground_checks(geometry.design, bounds, .60, *angles[:2])
    aft_cg_pct = 100 * (bounds["aft_cg_x_m"] - aircraft.aero.mac_le) / aircraft.aero.mac
    static_margin = min(s["minimum_primary_static_margin_pct_mac"] + s["minimum_primary_cg_pct_mac"]
                        for s in (stretch, design)) - aft_cg_pct
    model_checks_pass = all(summary[key] for summary in (stretch, design, route) for key in (
        "primary_clean_cl_screen", "alternate_clean_cl_screen", "within_provisional_mtow",
        "within_provisional_mlw", "within_provisional_mzfw",
    ))
    row = {
        "wing_area_m2": area, "aspect_ratio": ar, "wing_span_m": geometry.design.wingSpan,
        "block_fuel_kg": comparison["block_fuel_kg"], "block_fuel_us_gal": comparison["block_fuel_us_gal"],
        "block_minutes": comparison["block_minutes"],
        "stretch_takeoff_kg": mass, "design_takeoff_kg": design["takeoff_mass_kg"],
        "takeoff_field_m": takeoff["takeoff_field_m"], "landing_field_m": landing,
        "oei_gradient_pct": takeoff["oei_second_segment_gradient_pct"],
        "nose_load_forward_pct": ground["forward_nose_load_pct"], "nose_load_aft_pct": ground["aft_nose_load_pct"],
        "tipback_deg": ground["tipback_deg"], "compressed_touchdown_deg": angles[1],
        "clearance_at_5deg_roll_m": angles[2],
        "takeoff_margin_m": performance.a.takeoff_limit_m - (takeoff["takeoff_field_m"] or 1e5),
        "landing_margin_m": performance.a.landing_limit_m - landing,
        "oei_margin_pct": takeoff["oei_second_segment_gradient_pct"] - 100 * performance.a.second_segment_gradient,
        "tank_margin_kg": min(stretch["tank_fuel_margin_kg"], design["tank_fuel_margin_kg"]),
        "minimum_static_margin_pct_mac": static_margin,
        "forward_nose_load_margin_pct": 15 - ground["forward_nose_load_pct"],
        "aft_nose_load_margin_pct": ground["aft_nose_load_pct"] - 8,
        "tipback_margin_deg": ground["tipback_deg"] - 15,
        "tipback_contact_margin_deg": ground["tipback_over_contact_deg"],
        "overturn_margin_deg": 63 - ground["overturn_deg"], "main_pivot_skin_margin_m": mounting[0],
        "model_checks_pass": model_checks_pass,
    }
    row["feasible"] = (model_checks_pass and row["wing_span_m"] < SPAN_LIMIT_M
                       and all(row[k] >= 0 for k in METRICS)
                       and angles[1] >= 15 and angles[2] > 0)
    return row


def terms(x, y):
    u, v = (x - 124.) / 2, (y - 10.4) / .3
    return 1, u, v, u * u, u * v, v * v


def fit(grid):
    matrix = np.array([terms(r["wing_area_m2"], r["aspect_ratio"]) for r in grid])
    return {key: np.linalg.lstsq(matrix, [r[key] for r in grid], rcond=None)[0]
            for key in ("block_fuel_kg", *METRICS)}


def solve(coefficients, margins, start):
    f = Formulation()
    s = f.Variable(name="area", guess=start["wing_area_m2"], units="-", description="Wing area in m²")
    ar = f.Variable(name="ar", guess=start["aspect_ratio"], units="-", description="Aspect ratio")
    basis = terms(s, ar)

    def response(key):
        return sum(float(c) * t for c, t in zip(coefficients[key], basis))

    f.Objective(response("block_fuel_kg") / 5700)
    constraints = [s >= AREAS[0], s <= AREAS[-1], ar >= ASPECT_RATIOS[0], ar <= ASPECT_RATIOS[-1],
                   s * ar <= (SPAN_LIMIT_M - .001)**2]
    constraints.extend(response(k) / scale >= margins[k] / scale for k, scale in METRICS.items())
    f.ConstraintList(constraints)
    result = lcsolver.solve(f, solver="ipopt", sensitivities=False)
    termination = result.get("termination_condition")
    if not result.optimality_status and termination not in ("optimal", "locallyOptimal"):
        raise RuntimeError(f"LCsolver wing fit did not converge: {termination or result.get('status')}")
    return float(result.variables("area")), float(result.variables("ar"))


def write_candidate(path, reference, row):
    source = CSM.read_text()
    for name, value in wing_overrides(reference, row["wing_area_m2"], row["aspect_ratio"]).items():
        source, count = re.subn(rf"(?m)^despmtr {name} [^\n]+", f"despmtr {name} {value:.12g}", source)
        if count != 1:
            raise ValueError(f"Expected exactly one {name} design parameter")
    path.write_text("# LCsolver wing sizing candidate derived from V1.01.\n" + source)


def plot(path, grid, reference, candidate):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    coefficients = fit(grid)
    area, ar = np.meshgrid(np.linspace(AREAS[0], AREAS[-1], 101),
                           np.linspace(ASPECT_RATIOS[0], ASPECT_RATIOS[-1], 101))
    basis = (np.ones_like(area), *terms(area, ar)[1:])
    fuel = sum(c * t for c, t in zip(coefficients["block_fuel_kg"], basis))
    fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
    filled = ax.contourf(area, ar, fuel, levels=14, cmap="viridis_r")
    fig.colorbar(filled, ax=ax, label="Fitted BOS–MIA block fuel (kg)")
    ax.plot(area[0], SPAN_LIMIT_M**2 / area[0], "--", color="white", lw=1.5, label="118 ft span limit")
    landing = sum(c * t for c, t in zip(coefficients["landing_margin_m"], basis))
    ax.contour(area, ar, landing, levels=[0], colors=["#253849"], linestyles=["-."])
    ax.plot([], [], "-.", color="#253849", label="Fitted 1,800 m landing limit")
    ax.scatter([r["wing_area_m2"] for r in grid], [r["aspect_ratio"] for r in grid],
               facecolor="none", edgecolor="white", s=28, label="Direct model samples")
    ax.scatter(reference["wing_area_m2"], reference["aspect_ratio"], marker="s", s=52,
               color="white", edgecolor="#223345", label="V1.01")
    ax.scatter(candidate["wing_area_m2"], candidate["aspect_ratio"], marker="*", s=160,
               color="white", edgecolor="#223345", label="Verified sizing candidate")
    ax.set(xlabel="Wing area (m²)", ylabel="Wing aspect ratio", title="Constrained wing sizing",
           xlim=(AREAS[0], AREAS[-1]), ylim=(ASPECT_RATIOS[0], ASPECT_RATIOS[-1]))
    ax.legend(loc="lower left", fontsize=8, framealpha=.92)
    fig.savefig(path, dpi=185)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent / "results" / "lcsolver-wing")
    args = parser.parse_args()
    folder = args.output_dir
    folder.mkdir(parents=True, exist_ok=True)
    reference = read_geometry(CSM)
    angles = gear_angles(reference.design, exterior_samples(RESOLUTION, CSM))
    grid = []
    for area in AREAS:
        for ar in ASPECT_RATIOS:
            row = evaluate(reference, area, ar, angles)
            grid.append(row)
            print(f"{area:.2f} m², AR {ar:.3f} · {row['block_fuel_kg']:.1f} kg · passes {row['feasible']}", flush=True)
    write_csv(folder / "wing_grid.csv", grid)
    base = next(r for r in grid if r["wing_area_m2"] == 124 and r["aspect_ratio"] == 10.4)
    best_grid = min((r for r in grid if r["feasible"]), key=lambda r: r["block_fuel_kg"])
    coefficients = fit(grid)
    margins = dict.fromkeys(METRICS, 0.)
    trials = []
    for _ in range(4):
        area, ar = solve(coefficients, margins, best_grid)
        row = evaluate(reference, area, ar, angles)
        trials.append(row)
        print(f"LCsolver trial {area:.4f} m², AR {ar:.5f} · {row['block_fuel_kg']:.1f} kg · passes {row['feasible']}", flush=True)
        if row["feasible"]:
            break
        failed = [k for k in METRICS if row[k] < 0]
        if not failed:
            break
        for key in failed:
            margins[key] += -row[key] + .002 * METRICS[key]

    # Validate the lowest-fuel feasible trial against its own ESP exterior.
    candidate = min([best_grid, *(r for r in trials if r["feasible"])], key=lambda r: r["block_fuel_kg"])
    checked = evaluate(reference, candidate["wing_area_m2"], candidate["aspect_ratio"], angles,
                       verify_exterior=True)
    if not checked["feasible"]:
        raise ValueError("Provisional wing optimum missed a direct ESP screening check")
    write_csv(folder / "optimizer_trials.csv", trials)
    write_csv(folder / "comparison.csv", [{"case": "V1.01", **base}, {"case": "Best grid", **best_grid},
                                          {"case": "Verified candidate", **checked}])
    write_candidate(folder / "transport-wing-candidate.csm", reference, checked)
    plot(folder / "wing_sizing.png", grid, base, checked)
    (folder / "inputs.json").write_text(json.dumps({
        "reference_csm_sha256": hashlib.sha256(CSM.read_bytes()).hexdigest(),
        "area_grid_m2": AREAS, "aspect_ratio_grid": ASPECT_RATIOS, "span_limit_m": SPAN_LIMIT_M,
        "surrogate_method": "quadratic response surfaces checked with direct mission and ESP evaluations",
        "span_allowance_m": .001, "final_response_margins": margins,
        "sizing_range_nm": 3500, "required_design_range_nm": 3300,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
