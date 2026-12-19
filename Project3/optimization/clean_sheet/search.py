"""Search an independent ESP twinjet family with LCsolver and direct checks."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
import hashlib
from itertools import combinations_with_replacement
import json
from math import dist
from pathlib import Path
from tempfile import TemporaryDirectory

import lcsolver
from lcsolver import Formulation
import numpy as np
from scipy.stats import qmc

from Project3.aerodynamics.aero_model import FT, G0, write_csv
from Project3.geometry.ground_geometry import clearance_at_angle, contact_angle, exterior_samples
from Project3.optimization.clean_sheet.geometry import Design, ROOT, TEMPLATE, write_geometry
from Project3.sizing.field_performance import ConstraintModel, FIELDS, HIGH_LIFT
from Project3.sizing.loading import COMPRESSION_M, cg_bounds, ground_checks
from Project3.sizing.mission_benchmarks import PRIMARY, block_metrics, close_mission
from Project3.sizing.sizing_model import Mission
from Project3.weights.weights_model import read_geometry


SPAN_LIMIT = 118 * FT
HEIGHT_LIMIT = 45 * FT
GROSS_HOLD_MIN_M3 = 15.  # 1,800 kg per hold at 120 kg/m³ gross packing assumption.
BOUNDS = {
    "area": (121.9, 128.5),
    "aspect_ratio": (9.95, 10.62),
    "wing_station": (12.55, 13.28),
    "sweep_deg": (24.5, 29.5),
    "tail_area": (26.8, 34.0),
    "center_height": (.48, .82),
    "main_offset": (6.18, 6.58),
}
SEED = Design()
P = len(BOUNDS)
QUADRATIC = tuple(combinations_with_replacement(range(P), 2))
MARGINS = {
    "takeoff_margin_m": 75., "landing_margin_m": 30., "oei_margin_pct": 1.,
    "fuel_margin_kg": 500., "cruise_thrust_margin_n": 5000., "static_margin_pct_mac": 15.,
    "forward_nose_margin_pct": 1., "aft_nose_margin_pct": 1., "tipback_margin_deg": 1.,
    "tipback_contact_margin_deg": 1., "overturn_margin_deg": 5., "pivot_margin_m": .03,
    "touchdown_margin_deg": 1., "longitudinal_bay_gap_m": .25, "aft_hold_volume_margin_m3": 1.,
}
TESS = (.24, .0025, 12)


def vector(design):
    values = asdict(design) | {"main_offset": design.main_station - design.wing_station}
    return np.asarray([(values[name] - low) / (high - low) for name, (low, high) in BOUNDS.items()])


def geometry_design(x):
    p = {name: low + float(v) * (high - low) for v, (name, (low, high)) in zip(x, BOUNDS.items(), strict=True)}
    p["main_station"] = p["wing_station"] + p.pop("main_offset")
    return replace(SEED, **p)


def bases(x):
    y = [2 * v - 1 for v in x]
    return [1, *y, *(y[i] * y[j] for i, j in QUADRATIC)]


def mount_margin(d, bodies):
    from pyEGADS import egads

    margin = []
    for side in (-1, 1):
        pivot = (d.mainGearX - d.mainGearPivotOffset, side * d.mainGearTrack / 2, d.mainPivotZ)
        wing = min(bodies["Wing"], key=lambda b: abs(b.getMassProperties()[2][1] - pivot[1]))
        depth = min(dist(pivot, face.invEvaluate(pivot)[1]) for face in wing.getBodyTopos(egads.FACE))
        margin.append(depth if wing.inTopology(pivot) else -depth)
    return min(margin)


def interior_checks(d, o, bodies):
    fuselage = bodies["Fuselage"][0]
    probe = {
        "nose_bay": [(x, y, z) for x in np.linspace(d.noseGearX - .245, d.noseGearX - .195 + d.noseBayLength, 25)
                     for y in (-.465, .465) for z in (-1.575, -.685)],
        "main_bay": [(x, y, z) for x in np.linspace(d.mainGearX - 1.45, d.mainGearX + 1.33, 23)
                     for y in (-1.08, 1.08) for z in (-1.55, -.76)],
        "center_tank": [(x, y, z) for x in np.linspace(o.centerTankX - d.centerTankLength / 2,
                                                     o.centerTankX + d.centerTankLength / 2, 23)
                        for y in (-d.centerTankWidth / 2, d.centerTankWidth / 2)
                        for z in (-.53 - d.centerTankHeight, -.53)],
        "cabin_floor": [(x, y, z) for x in np.linspace(d.cabinStart, d.cabinEnd, 81)
                        for y in (-1.80, 1.80) for z in (d.cabinFloorZ - .06, d.cabinFloorZ)],
        "flight_deck": [(x, y, z) for x in np.linspace(2.6, 4.85, 19)
                        for y in (-.98, .98) for z in (d.cabinFloorZ, d.cabinFloorZ + 1.2)],
        "aft_services": [(x, y, z) for x in np.linspace(d.cabinEnd, 30.77, 19)
                         for y in (-1.25, 1.25) for z in (d.cabinFloorZ, d.cabinFloorZ + 1.4)],
        "forward_hold": [(x, y, z) for x in np.linspace(d.forwardHoldStart, d.forwardHoldEnd, 40)
                         for y in (-1.02, 1.02) for z in (-1.56, -.52)],
        "aft_hold": [(x, side * width, z) for x in np.linspace(d.aftHoldStart, d.aftHoldEnd, 40)
                     for side in (-1, 1) for width, z in
                     ((1.41, -.53), (.89, np.interp(x, [25.6, d.aftHoldEnd], [-1.67, -.93])))],
        "fin_root": [(x, 0., d.verticalRootZ) for x in np.linspace(d.verticalRootX,
                                                               d.verticalRootX + o.verticalRootChord, 25)],
    }
    checks = {key: all(fuselage.inTopology(p) for p in pts) for key, pts in probe.items()}
    from pyEGADS import egads

    def intersects(pylon, component):
        result = pylon.generalBoolean(component, egads.INTERSECTION)
        return sum(abs(b.getMassProperties()[0]) for b in result.getTopology()[4]) > 1e-6

    for side in (-1, 1):
        def half(name):
            return next(b for b in bodies[name] if b.getMassProperties()[2][1] * side > 0)
        checks[f"pylon_to_wing_{side}"] = intersects(half("Pylon"), half("Wing"))
        checks[f"pylon_to_cowl_{side}"] = intersects(half("Pylon"), half("Nacelle"))
    return checks


def field(model, summary, field_name):
    a = ConstraintModel(model.aero, model.engine)
    lift, airport = HIGH_LIFT["nominal"], FIELDS[field_name]
    takeoff, _ = a.takeoff(summary["takeoff_wing_loading_n_m2"], lift, airport)
    result = takeoff(summary["static_takeoff_thrust_to_weight"])
    landing = a.landing_distance(a.landing_mass_kg * G0 / model.aero.area, lift, airport)
    return result["takeoff_field_m"], landing, result["oei_second_segment_gradient_pct"]


def optional_angles(d, o, surfaces):
    # For candidate screening include tail trailing points explicitly.
    # The finalist receives full-body tessellation rather than this estimate.
    pivot = (d.mainGearX, 0., d.groundZ)
    if "HorizontalTail" not in surfaces:
        semispan = (d.horizontalArea * d.horizontalAR)**.5 / 2
        tip_x = d.horizontalRootX + semispan * np.tan(np.deg2rad(d.horizontalSweep)) + (
            o.horizontalRootChord - o.horizontalTipChord) / 4
        tail = np.array([[d.horizontalRootX + o.horizontalRootChord, 0, d.horizontalRootZ],
                         [tip_x + o.horizontalTipChord, semispan, d.horizontalRootZ + .06 * semispan]])
        surfaces = {**surfaces, "HorizontalTail": tail}
    rigid = contact_angle(surfaces, pivot, 0, 0)[0]
    compressed = contact_angle(surfaces, pivot, 0, COMPRESSION_M)[0]
    roll_pivot = (d.mainGearX, (d.mainGearTrack+d.mainTireSpacing)/2, d.groundZ)
    roll = min(clearance_at_angle(v, roll_pivot, 1, COMPRESSION_M, 5) for v in surfaces.values())
    return rigid, compressed, roll


def evaluate(x, fuselage_surfaces, *, export=None):
    design = geometry_design(x)
    with TemporaryDirectory(prefix="mae451-independent-esp-") as tmp:
        csm = Path(tmp) / "candidate.csm"
        write_geometry(csm, design)
        fit = {}

        def inspect(d, o, bodies):
            fit["pivot"] = mount_margin(d, bodies)
            if export:
                fit["interior"] = interior_checks(d, o, bodies)
                fit["height"] = max(b.getBoundingBox()[1][2] for group in bodies.values() for b in group) - d.groundZ

        g = read_geometry(csm, inspect_exterior=inspect)
        d, o = g.design, g.outputs
        surfaces = exterior_samples(TESS, csm) if export else fuselage_surfaces
        rigid, touchdown, roll = optional_angles(d, o, surfaces)
        aircraft, stretch = close_mission(g, Mission(range_nm=3500))
        mass = stretch["takeoff_mass_kg"]
        _, design_mission = close_mission(g, Mission(), airframe_mass=mass)
        comparison, route = close_mission(g, PRIMARY.mission(), airframe_mass=mass)
        metrics = block_metrics(PRIMARY, comparison, route)
        takeoff, landing, climb = field(aircraft, stretch, "sea_level_isa")
        if takeoff is None:
            raise ValueError("Nominal field model could not complete the takeoff")
        cg = cg_bounds(aircraft, mass, controlled=True)
        ground = ground_checks(d, cg, 0., rigid, touchdown, cg_height_m=d.groundZ*-1 + .75)
        static_margin = min(s["minimum_primary_static_margin_pct_mac"] + s["minimum_primary_cg_pct_mac"]
                            for s in (stretch, design_mission)) - 100 * (cg["aft_cg_x_m"] - aircraft.aero.mac_le) / aircraft.aero.mac
        checks = all(s[k] for s in (stretch, design_mission, route) for k in
                     ("primary_clean_cl_screen", "alternate_clean_cl_screen", "within_provisional_mtow",
                      "within_provisional_mlw", "within_provisional_mzfw"))
        bay_gap = min(d.forwardHoldStart - (d.noseGearX - .22 + d.noseBayLength),
                      d.aftHoldStart - (d.mainGearX + 1.33),
                      d.mainGearX - 1.45 - (o.centerTankX + d.centerTankLength / 2),
                      o.centerTankX - d.centerTankLength / 2 - d.forwardHoldEnd)
        height = fit.get("height", d.verticalRootZ + d.verticalSpan - d.groundZ)
        row = {
            **asdict(design), "main_offset": d.mainGearX - d.wingRootX, "span_m": d.wingSpan,
            "height_m": height, "passengers": len(aircraft.seats),
            "block_fuel_kg": metrics["block_fuel_kg"], "block_fuel_us_gal": metrics["block_fuel_us_gal"],
            "block_minutes": metrics["block_minutes"], "saving_vs_incumbent_pct": metrics["saving_vs_better_incumbent_pct"],
            "design_takeoff_kg": design_mission["takeoff_mass_kg"], "stretch_takeoff_kg": mass,
            "stretch_empty_kg": stretch["operating_empty_mass_kg"],
            "design_tank_margin_kg": design_mission["tank_fuel_margin_kg"],
            "stretch_tank_margin_kg": stretch["tank_fuel_margin_kg"],
            "gross_wing_tank_m3": o.grossWingTankVolume, "gross_center_tank_m3": o.grossCenterTankVolume,
            "forward_hold_m3": o.baggageHoldVolume[0], "aft_hold_m3": o.baggageHoldVolume[1],
            "takeoff_m": takeoff, "landing_m": landing, "oei_gradient_pct": climb, "roll_clearance_m": roll,
            "touchdown_deg": touchdown, "rigid_pitch_deg": rigid, "tipback_deg": ground["tipback_deg"],
            "forward_nose_pct": ground["forward_nose_load_pct"], "aft_nose_pct": ground["aft_nose_load_pct"],
            "takeoff_margin_m": 2300-takeoff, "landing_margin_m": 1800-landing, "oei_margin_pct": climb-2.4,
            "fuel_margin_kg": min(stretch["tank_fuel_margin_kg"], design_mission["tank_fuel_margin_kg"]),
            "cruise_thrust_margin_n": min(stretch["top_of_cruise_thrust_margin_n"],
                                         design_mission["top_of_cruise_thrust_margin_n"]),
            "static_margin_pct_mac": static_margin, "forward_nose_margin_pct": 15-ground["forward_nose_load_pct"],
            "aft_nose_margin_pct": ground["aft_nose_load_pct"]-8, "tipback_margin_deg": ground["tipback_deg"]-15,
            "tipback_contact_margin_deg": ground["tipback_over_contact_deg"],
            "overturn_margin_deg": 63-ground["overturn_deg"], "pivot_margin_m": fit["pivot"],
            "touchdown_margin_deg": touchdown-15, "longitudinal_bay_gap_m": bay_gap-.025,
            "aft_hold_volume_margin_m3": o.baggageHoldVolume[1] - GROSS_HOLD_MIN_M3,
            "analytic_checks": checks,
        }
        row["feasible"] = bool(checks and len(aircraft.seats) == 175 and height < HEIGHT_LIMIT
                               and row["span_m"] < SPAN_LIMIT and roll > 0
                               and o.baggageHoldVolume[0] >= GROSS_HOLD_MIN_M3
                               and all(row[k] >= 0 for k in MARGINS))
        if export:
            row["verified_packaging"] = fit["interior"]
            row["feasible"] &= all(fit["interior"].values())
            row["airport_sensitivity"] = {label: field(aircraft, stretch, label)
                                          for label in ("sea_level_isa_plus_15", "5000_ft_isa")}
            if row["feasible"]:
                export.write_text(csm.read_text())
        return row


def sample(task):
    x, surfaces = task
    try:
        return evaluate(x, surfaces), ""
    except (ValueError, RuntimeError) as error:
        return None, str(error)


def fit(samples):
    x = np.array([bases(vector(Design(**{k: r[k] for k in asdict(SEED)}))) for r in samples])
    if np.linalg.matrix_rank(x) < x.shape[1]:
        raise RuntimeError("Too few independent successful designs for the quadratic response model")
    return {key: np.linalg.lstsq(x, [r[key] for r in samples], rcond=None)[0]
            for key in ("block_fuel_kg", *MARGINS)}


def optimizer(coefficients, padding, start):
    f = Formulation()
    x = [f.Variable(name=k, guess=.35 + v, units="-") for k, v in zip(BOUNDS, start)]
    u = [v - .35 for v in x]
    basis = bases(u)

    def predict(key):
        return sum(float(c) * term for c, term in zip(coefficients[key], basis))

    f.Objective(predict("block_fuel_kg") / 5800)
    area = BOUNDS["area"][0] + (BOUNDS["area"][1] - BOUNDS["area"][0]) * u[0]
    ar = BOUNDS["aspect_ratio"][0] + (BOUNDS["aspect_ratio"][1] - BOUNDS["aspect_ratio"][0]) * u[1]
    equations = [term >= .35 for term in x] + [term <= 1.35 for term in x]
    equations += [area * ar <= (SPAN_LIMIT - .003)**2]
    equations.extend(predict(k) / scale >= padding[k] / scale for k, scale in MARGINS.items())
    f.ConstraintList(equations)
    result = lcsolver.solve(f, solver="ipopt", sensitivities=False)
    if not result.optimality_status and result.get("termination_condition") not in ("optimal", "locallyOptimal"):
        raise RuntimeError(f"LCsolver did not find a response-surface optimum ({result.get('termination_condition')})")
    return np.array([float(result.variables(name)) - .35 for name in BOUNDS]).clip(0., 1.)


def search(args, surfaces):
    rng_seed = 451
    coords = [vector(SEED), *qmc.Sobol(d=P, scramble=True, seed=rng_seed).random_base2(6)]
    samples, errors = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, (row, err) in enumerate(pool.map(sample, ((x, surfaces) for x in coords)), 1):
            if row:
                samples.append(row)
            else:
                errors.append({"sample": i, "error": err, **asdict(geometry_design(coords[i-1]))})
            if i == len(coords) or i % 8 == 0:
                print(f"{i}/{len(coords)} direct runs · {sum(r['feasible'] for r in samples)} preliminary passes", flush=True)
    write_csv(args.output_dir / "direct_samples.csv", samples)
    if errors:
        write_csv(args.output_dir / "failed_samples.csv", errors)
    return samples


def load_samples(path):
    from csv import DictReader
    with path.open(newline="") as stream:
        return [{k: (v == "True" if v in ("True", "False") else float(v)) for k, v in r.items()}
                for r in DictReader(stream)]


def local_neighbors(row):
    design = Design(**{key: row[key] for key in asdict(SEED)})
    offset = design.main_station - design.wing_station
    wider = design.area + .15
    return (
        replace(design, center_height=BOUNDS["center_height"][0]),
        replace(design, center_height=(design.center_height + BOUNDS["center_height"][0])/2),
        replace(design, area=wider, aspect_ratio=design.area * design.aspect_ratio / wider),
        replace(design, sweep_deg=design.sweep_deg + .25),
        replace(design, tail_area=design.tail_area + .4),
        replace(design, main_station=design.wing_station + offset - .075),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--reuse-samples", action="store_true", help="Reuse only this study's own direct-sample CSV")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="mae451-independent-seed-") as tmp:
        path = Path(tmp) / "seed.csm"
        write_geometry(path, SEED)
        bodies = exterior_samples(TESS, path)
    # Fuselage and nacelle roll envelope is fixed except for longitudinal
    # engine translation. Pitch-tip coordinates are added per candidate.
    common = {name: bodies[name] for name in ("Fuselage", "Nacelle")}
    template_hash = hashlib.sha256(TEMPLATE.read_bytes()).hexdigest()
    if args.reuse_samples:
        previous = json.loads((args.output_dir / "summary.json").read_text())
        if previous["template_sha256"] != template_hash or previous["bounds"] != {
            key: list(bounds) for key, bounds in BOUNDS.items()
        }:
            raise ValueError("The saved independent samples use a different template or design space")
        samples = load_samples(args.output_dir / "direct_samples.csv")
    else:
        samples = search(args, common)
    feasible = sorted((r for r in samples if r["feasible"]), key=lambda r: r["block_fuel_kg"])
    if not feasible:
        raise RuntimeError("No feasible direct starting point in the independent family")
    coeff = fit(samples)
    padding = {key: .002 * scale for key, scale in MARGINS.items()}
    trials = []
    for iteration in range(5):
        starts = [feasible[0], feasible[len(feasible)//2], feasible[-1]]
        seen = []
        for seed in starts:
            x = optimizer(coeff, padding, vector(Design(**{key: seed[key] for key in asdict(SEED)})))
            if any(np.linalg.norm(x - previous) < 1e-4 for previous in seen):
                continue
            seen.append(x)
            row, err = sample((x, common))
            if row is None:
                print(f"LCsolver point outside model range: {err}", flush=True)
                continue
            trials.append(row)
            print(f'LCsolver {iteration+1}: {row["block_fuel_kg"]:.2f} kg · passes {row["feasible"]}', flush=True)
        passed = [r for r in trials if r["feasible"]]
        if passed:
            break
        if not trials:
            break
        last = min(trials[-len(seen):], key=lambda r: r["block_fuel_kg"])
        for k in MARGINS:
            if last[k] < 0:
                padding[k] += -last[k] + .005 * MARGINS[k]
    if trials:
        write_csv(args.output_dir / "optimizer_trials.csv", trials)
    ordered = sorted([*feasible, *(r for r in trials if r["feasible"])], key=lambda r: r["block_fuel_kg"])
    neighbors = [vector(d) for d in local_neighbors(ordered[0])]
    local = []
    for x in neighbors:
        if np.all((0 <= x) & (x <= 1)):
            row, _ = sample((x, common))
            if row:
                local.append(row)
    if local:
        write_csv(args.output_dir / "local_checks.csv", local)
        ordered = sorted([*ordered, *(r for r in local if r["feasible"])], key=lambda r: r["block_fuel_kg"])
    for proposed in ordered:
        x = vector(Design(**{key: proposed[key] for key in asdict(SEED)}))
        verified = evaluate(x, common, export=args.output_dir / "optimized-twinjet.csm")
        if verified["feasible"]:
            break
        print(f'Direct exterior verification failed at {proposed["block_fuel_kg"]:.2f} kg: '
              f'{verified["verified_packaging"]}', flush=True)
    else:
        raise RuntimeError("No candidate passed the independent direct packaging and clearance checks")
    summary = {
        "template_sha256": template_hash,
        "selected_csm_sha256": hashlib.sha256((args.output_dir / "optimized-twinjet.csm").read_bytes()).hexdigest(),
        "bounds": BOUNDS, "sobol_seed": 451, "successful_samples": len(samples),
        "preliminary_feasible_samples": len(feasible), "optimizer_trials": len(trials),
        "optimizer_selected": proposed in trials, "local_checks": len(local),
        "local_refinement_selected": proposed in local, "search_padding": padding,
        "direct_grid_best": feasible[0], "verified": verified,
    }
    (args.output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(verified, indent=2), flush=True)


if __name__ == "__main__":
    main()
