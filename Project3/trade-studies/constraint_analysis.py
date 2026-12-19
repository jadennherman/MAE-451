"""Screen takeoff wing loading and static thrust loading for the transport."""

import argparse
import csv
import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import bisect

from Project3.aerodynamics.aero_model import FT, G0, CleanAero, write_csv
from Project3.sizing.field_performance import (
    CLEAN_SEA_LEVEL_REFERENCE_MACH, FIELDS, HIGH_LIFT, ConstraintModel, Field, FieldAssumptions, HighLift,
    ground_distance,
)
from Project3.propulsion.propulsion_model import Turbofan
from Project3.weights.weights_model import DEFAULT_CSM, Assumptions, read_geometry


PROJECT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class MissionPoint:
    name: str
    takeoff_kg: float
    cruise_mass_fraction: float
    cruise_cg_pct_mac: float
    cruise_mach: float
    cruise_altitude_m: float


def mission_point(name, folder, csm_hash):
    inputs = json.loads((folder / "inputs.json").read_text())
    if inputs["csm_sha256"] != csm_hash:
        raise ValueError(f"{name} closure was generated with a different CSM")
    summary = json.loads((folder / "summary.json").read_text())
    with (folder / "mission.csv").open(newline="") as table:
        cruise = next(row for row in csv.DictReader(table) if row["phase"] == "Primary cruise")
    takeoff = summary["takeoff_mass_kg"]
    return MissionPoint(name, takeoff, summary["top_of_climb_mass_kg"] / takeoff, float(cruise["cg_pct_mac"]),
                        inputs["mission"]["cruise_mach"], inputs["mission"]["cruise_ft"] * FT)


def curve_rows(model, missions):
    a = model.a
    rows = []
    for ws in np.linspace(3500, 7500, 81):
        row = {"takeoff_wing_loading_n_m2": float(ws)}
        for mission in missions:
            row[f"cruise_tw_{mission.name}"] = model.cruise_requirement(ws, mission)
        for label, lift in HIGH_LIFT.items():
            evaluate, climb_tw = model.takeoff(ws, lift, FIELDS["sea_level_isa"])

            def excess_distance(tw):
                distance = evaluate(tw)["takeoff_field_m"]
                return distance - a.takeoff_limit_m if distance is not None else 1e6

            row[f"takeoff_tw_{label}"] = bisect(excess_distance, .05, .85, xtol=1e-7)
            row[f"oei_tw_{label}"] = climb_tw
        rows.append(row)
    return rows


def landing_limits(model, missions):
    return {label: max_loading(model, lift) / max(model.landing_mass_kg / m.takeoff_kg for m in missions)
            for label, lift in HIGH_LIFT.items()}


def max_loading(model, lift):
    return bisect(lambda ws: model.landing_distance(ws, lift, FIELDS["sea_level_isa"])
                  - model.a.landing_limit_m, 2000, 10_000)


def point_rows(model, missions):
    a = model.a
    points = [(m.name, m.takeoff_kg, m) for m in missions]
    points.append(("provisional_structural_limit", Assumptions().mtow_kg, None))
    rows = []
    for name, takeoff_kg, mission in points:
        ws = takeoff_kg * G0 / model.aero.area
        tw = 2 * model.engine.a.takeoff_static_thrust_n / (takeoff_kg * G0)
        cruise_tw = model.cruise_requirement(ws, mission) if mission else None
        for field_name, field in FIELDS.items():
            for lift_name, lift in HIGH_LIFT.items():
                evaluate, _ = model.takeoff(ws, lift, field)
                takeoff = evaluate(tw)
                takeoff_field = takeoff["takeoff_field_m"]
                landing = model.landing_distance(model.landing_mass_kg * G0 / model.aero.area, lift, field)
                rows.append({
                    "case": name, "field": field_name, "high_lift": lift_name,
                    "takeoff_mass_kg": takeoff_kg, "landing_check_mass_kg": model.landing_mass_kg,
                    "takeoff_wing_loading_n_m2": ws, "takeoff_static_tw": tw,
                    "cruise_required_tw": cruise_tw,
                    "cruise_tw_margin": tw - cruise_tw if cruise_tw is not None else None,
                    "cruise_screen": tw >= cruise_tw if cruise_tw is not None else None,
                    **takeoff, "dispatch_landing_m": landing,
                    "takeoff_screen": takeoff_field is not None and takeoff_field <= a.takeoff_limit_m,
                    "oei_climb_screen": takeoff["oei_second_segment_gradient_pct"] >= 100 * a.second_segment_gradient,
                    "landing_screen": landing <= a.landing_limit_m,
                })
    return rows


def plot(path, curves, limits, points, assumptions):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (ax, landing_ax) = plt.subplots(1, 2, figsize=(12, 5), layout="constrained",
                                         gridspec_kw={"width_ratios": [2, 1]})
    ws = np.array([p["takeoff_wing_loading_n_m2"] / 1000 for p in curves])
    to = [p["takeoff_tw_nominal"] for p in curves]
    oei = [p["oei_tw_nominal"] for p in curves]
    cruise = [max(p["cruise_tw_3300_nmi"], p["cruise_tw_3500_nmi"]) for p in curves]
    nominal_limit = limits["nominal"] / 1000
    lower_bound = np.maximum.reduce([to, oei, cruise])
    ymax = .53
    # Insert the landing boundary in the fill so the feasible region ends at its exact limit.
    feasible_ws = np.append(ws[ws < nominal_limit], min(nominal_limit, ws[-1]))
    ax.fill_between(feasible_ws, np.interp(feasible_ws, ws, lower_bound), ymax,
                    where=np.interp(feasible_ws, ws, lower_bound) <= ymax,
                    color="#5b9b71", alpha=.16, label="Passes all nominal screens")
    for key, color, label in (("takeoff", "#af563a", "Takeoff field with sensitivity"),
                              ("oei", "#805f99", "Engine-out climb with sensitivity")):
        low = [p[f"{key}_tw_favorable"] for p in curves]
        high = [p[f"{key}_tw_adverse"] for p in curves]
        ax.fill_between(ws, np.minimum(low, high), np.maximum(low, high), color=color, alpha=.15)
        ax.plot(ws, [p[f"{key}_tw_nominal"] for p in curves], color=color, label=label)
    ax.plot(ws, cruise, color="#285d82", label="Cruise · governing mission")
    ax.axvspan(limits["adverse"] / 1000, limits["favorable"] / 1000, color="#a3833f", alpha=.12,
               label="Landing sensitivity")
    ax.axvline(nominal_limit, color="#967324", ls="--", label="Landing · governing limit")
    nominal_points = [p for p in points if p["field"] == "sea_level_isa" and p["high_lift"] == "nominal"
                      and p["cruise_required_tw"] is not None]
    for row, marker, label, offset in zip(nominal_points, ("o", "D"), ("3,300 nmi", "3,500 nmi"),
                                          ((-6, 12), (7, -14))):
        x = row["takeoff_wing_loading_n_m2"] / 1000
        y = row["takeoff_static_tw"]
        ax.plot(x, y, marker=marker, color="#182934", ms=6, linestyle="none")
        ax.annotate(label, (x, y), xytext=offset, textcoords="offset points",
                    ha="right" if offset[0] < 0 else "left", fontsize=8)
    ax.set(xlim=(ws[0], ws[-1]), ylim=(.18, ymax), xlabel="Takeoff wing loading, W/S (kN/m²)",
           ylabel="Sea-level static takeoff T/W · both engines", title="Performance constraints · sea-level ISA")
    ax.legend(loc="upper left", frameon=False, fontsize=8)
    ax.grid(alpha=.2)

    for lift_label, color, label in (("favorable", "#468568", "Favorable"),
                                    ("nominal", "#967324", "Nominal"),
                                    ("adverse", "#af563a", "Adverse")):
        rows = [p for p in points if p["case"] == "3500_nmi" and p["high_lift"] == lift_label]
        landing_ax.plot(range(len(rows)), [p["dispatch_landing_m"] for p in rows],
                        "o-", color=color, label=label)
    limit = assumptions.landing_limit_m
    landing_ax.axhline(limit, color="#182934", linestyle="--", lw=1, label=f"{limit:,.0f} m limit")
    landing_ax.set(xticks=[0, 1, 2], xticklabels=["Sea level\nISA", "Sea level\nISA +15°C", "5,000 ft\nISA"],
                   ylabel="Dispatch landing distance (m)", title="Landing sensitivity · 69 t")
    landing_ax.legend(loc="upper left", frameon=False, fontsize=8)
    landing_ax.grid(axis="y", alpha=.2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent / "results")
    args = parser.parse_args()
    csm_hash = hashlib.sha256(DEFAULT_CSM.read_bytes()).hexdigest()
    sizing = PROJECT / "sizing" / "results"
    missions = (mission_point("3300_nmi", sizing, csm_hash),
                mission_point("3500_nmi", sizing / "stretch", csm_hash))
    model = ConstraintModel(CleanAero(read_geometry()), Turbofan())
    curves = curve_rows(model, missions)
    limits = landing_limits(model, missions)
    points = point_rows(model, missions)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "constraint_curves.csv", curves)
    write_csv(args.output_dir / "design_points.csv", points)
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "csm_sha256": csm_hash, "missions": [asdict(p) for p in missions],
        "reference_wing_area_m2": model.aero.area, "reference_wing_aspect_ratio": model.aero.wing_ar,
        "aero_assumptions": asdict(model.aero.a), "engine_assumptions": asdict(model.engine.a),
        "field_assumptions": asdict(model.a), "high_lift_cases": {k: asdict(v) for k, v in HIGH_LIFT.items()},
        "fields": {k: asdict(v) for k, v in FIELDS.items()}, "landing_check_mass_kg": model.landing_mass_kg,
        "clean_cd0_at_mach_0_20_sea_level": model.clean_cd0,
        "governing_landing_limits_n_m2": limits,
    }, indent=2) + "\n")
    plot(args.output_dir / "matching_diagram.png", curves, limits, points, model.a)
    for row in points:
        if row["field"] == "sea_level_isa" and row["high_lift"] == "nominal":
            field_length = (f"{row['takeoff_field_m']:,.0f} m" if row["takeoff_field_m"] is not None
                            else row["takeoff_governing_path"])
            print(f"{row['case']}: takeoff {field_length}, "
                  f"OEI climb {row['oei_second_segment_gradient_pct']:.2f}%, "
                  f"dispatch landing {row['dispatch_landing_m']:,.0f} m")


if __name__ == "__main__":
    main()
