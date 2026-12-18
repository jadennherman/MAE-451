"""Screen takeoff wing loading and static thrust loading for the transport."""

import argparse
import csv
import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from math import asin, atan, cos, pi, radians, sin, sqrt, tan

import numpy as np
from scipy.optimize import bisect

from Project3.aerodynamics.aero_model import FT, G0, CleanAero, standard_atmosphere, write_csv
from Project3.propulsion.propulsion_model import Turbofan
from Project3.weights.weights_model import DEFAULT_CSM, Assumptions, read_geometry


PROJECT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class HighLift:
    takeoff_cl_max: float
    landing_cl_max: float
    takeoff_flap_cd: float


HIGH_LIFT = {
    "favorable": HighLift(2.2, 2.8, .014),
    "nominal": HighLift(2.0, 2.5, .022),
    "adverse": HighLift(1.8, 2.2, .030),
}


@dataclass(frozen=True)
class FieldAssumptions:
    takeoff_limit_m: float = 2300
    landing_limit_m: float = 1800
    dispatch_landing_fraction: float = .60
    second_segment_gradient: float = .024
    rolling_friction: float = .02
    braking_friction: float = .38
    takeoff_ground_cl: float = .65
    spoilers_ground_cl: float = .15
    gear_cd: float = .018
    oei_cd: float = .010
    landing_flap_cd: float = .050
    takeoff_oswald: float = .75
    landing_oswald: float = .72
    ground_induced_factor: float = .60
    rotation_allowance_s: float = 2
    rejection_allowance_s: float = 2
    failure_to_decision_speed_m_s: float = 3 * 1852 / 3600
    landing_brake_delay_s: float = 1
    landing_flare_load_factor: float = 1.15
    ground_steps: int = 160
    decision_speed_samples: int = 25


@dataclass(frozen=True)
class Field:
    altitude_ft: float = 0
    delta_isa_k: float = 0

    def air(self):
        pressure, rho_isa, sound_isa, _ = standard_atmosphere(self.altitude_ft * FT)
        rho = pressure / (pressure / rho_isa + 287.05287 * self.delta_isa_k)
        return rho, sound_isa * sqrt(rho_isa / rho)


FIELDS = {
    "sea_level_isa": Field(),
    "sea_level_isa_plus_15": Field(delta_isa_k=15),
    "5000_ft_isa": Field(5000),
}
CLEAN_SEA_LEVEL_REFERENCE_MACH = .20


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


def ground_distance(speed, acceleration):
    """Cumulative integral of V/a over the speed grid."""
    integrand = speed / acceleration
    return np.concatenate(([0.], np.cumsum(np.diff(speed) * (integrand[:-1] + integrand[1:]) / 2)))


class ConstraintModel:
    def __init__(self, aero, engine, assumptions=FieldAssumptions()):
        self.aero = aero
        self.engine = engine
        self.a = assumptions
        self.landing_mass_kg = Assumptions().mlw_kg
        self.rating_ratio = engine.a.continuous_static_thrust_n / engine.a.takeoff_static_thrust_n
        self.clean_cd0 = aero.at_lift(CLEAN_SEA_LEVEL_REFERENCE_MACH, 0, .5)["cd_parasite"]
        self.takeoff_k = 1 / (pi * aero.wing_ar * assumptions.takeoff_oswald)
        self.landing_k = 1 / (pi * aero.wing_ar * assumptions.landing_oswald)

    def cruise_requirement(self, ws, mission):
        # Effective mass on the reference wing produces the candidate loading.
        mass = mission.cruise_mass_fraction * ws * self.aero.area / G0
        point = self.aero.level_flight(mission.cruise_mach, mission.cruise_altitude_m, mass,
                                       mission.cruise_cg_pct_mac)
        if not point["within_clean_cl_screen"]:
            raise ValueError("Cruise constraint left the clean lift-coefficient screen")
        lapse = self.engine.thrust_lapse(mission.cruise_mach, mission.cruise_altitude_m)
        return float(point["drag_n"] / (ws * self.aero.area) / (lapse * self.rating_ratio))

    def takeoff(self, ws, high_lift, field):
        """Prepare the velocity grid and force ratios once for a takeoff loading."""
        a = self.a
        rho, sound = field.air()
        stall = sqrt(2 * ws / (rho * high_lift.takeoff_cl_max))
        liftoff, v2 = 1.10 * stall, 1.13 * stall
        speed = np.linspace(0, liftoff, a.ground_steps + 1)
        q_over_ws = .5 * rho * speed**2 / ws
        lapse = np.array([self.engine.thrust_lapse(v / sound, field.altitude_ft * FT, field.delta_isa_k)
                          for v in speed])
        flap_cd0 = self.clean_cd0 + high_lift.takeoff_flap_cd
        ground_cd = flap_cd0 + a.gear_cd + a.ground_induced_factor * self.takeoff_k * a.takeoff_ground_cl**2
        ground_resistance = q_over_ws * ground_cd + a.rolling_friction * (1 - q_over_ws * a.takeoff_ground_cl)
        wheel_braking = a.braking_friction * (1 - q_over_ws * a.spoilers_ground_cl)
        reject_cd = flap_cd0 + a.gear_cd + self.takeoff_k * a.spoilers_ground_cl**2
        braking_distance = ground_distance(speed, G0 * (q_over_ws * reject_cd + wheel_braking))

        v1 = liftoff * np.linspace(.70, .98, a.decision_speed_samples)
        vef = v1 - a.failure_to_decision_speed_m_s
        v_air = (liftoff + v2) / 2
        airborne_gain_m = 35 * FT + (v2**2 - liftoff**2) / (2 * G0)
        rotation_m = a.rotation_allowance_s * liftoff

        def airborne(speed_m_s, cd_increment):
            q_ws = .5 * rho * speed_m_s**2 / ws
            drag_over_weight = q_ws * (flap_cd0 + cd_increment + self.takeoff_k / q_ws**2)
            thrust_lapse = self.engine.thrust_lapse(speed_m_s / sound, field.altitude_ft * FT, field.delta_isa_k)
            return drag_over_weight, thrust_lapse

        aeo_drag, airborne_lapse = airborne(v_air, a.gear_cd)
        oei_drag, _ = airborne(v_air, a.gear_cd + a.oei_cd)
        segment_drag, segment_lapse = airborne(v2, a.oei_cd)
        required_sine = sin(atan(a.second_segment_gradient))
        second_segment_tw = 2 * (segment_drag + required_sine) / segment_lapse

        def evaluate(tw):
            aeo_accel = G0 * (tw * lapse - ground_resistance)
            oei_accel = G0 * (.5 * tw * lapse - ground_resistance - q_over_ws * a.oei_cd)
            aeo_excess = tw * airborne_lapse - aeo_drag
            oei_excess = .5 * tw * airborne_lapse - oei_drag
            climb_sine = .5 * tw * segment_lapse - segment_drag
            gradient_pct = 100 * tan(asin(min(.999, max(-.999, climb_sine))))
            if min(aeo_accel.min(), oei_accel.min(), aeo_excess, oei_excess) <= 0:
                reason = ("Insufficient acceleration on the runway" if min(aeo_accel.min(), oei_accel.min()) <= 0
                          else "Insufficient climb thrust to 35 ft")
                return {"takeoff_field_m": None, "takeoff_governing_path": reason,
                        "aeo_accelerate_stop_m": None, "oei_accelerate_stop_m": None,
                        "factored_aeo_takeoff_m": None, "oei_takeoff_m": None,
                        "v1_kt_tas": None, "v2_kt_tas": v2 * 3600 / 1852,
                        "oei_second_segment_gradient_pct": gradient_pct}
            aeo_ground = ground_distance(speed, aeo_accel)
            oei_ground = ground_distance(speed, oei_accel)
            before_failure = np.interp(vef, speed, aeo_ground)
            oei_to_failure = np.interp(vef, speed, oei_ground)
            aeo_to_35 = aeo_ground[-1] + rotation_m + airborne_gain_m / aeo_excess
            oei_to_35 = before_failure + oei_ground[-1] - oei_to_failure + rotation_m + airborne_gain_m / oei_excess
            stop = np.interp(v1, speed, braking_distance) + a.rejection_allowance_s * v1
            aeo_stop = np.interp(v1, speed, aeo_ground) + stop
            oei_stop = before_failure + np.interp(v1, speed, oei_ground) - oei_to_failure + stop
            distances = np.array([aeo_stop, oei_stop, np.full_like(v1, 1.15 * aeo_to_35), oei_to_35])
            field_lengths = distances.max(axis=0)
            i = int(field_lengths.argmin())
            return {
                "takeoff_field_m": float(field_lengths[i]),
                "takeoff_governing_path": ("AEO accelerate-stop", "OEI accelerate-stop",
                                           "115% AEO to 35 ft", "OEI to 35 ft")[distances[:, i].argmax()],
                "aeo_accelerate_stop_m": float(aeo_stop[i]),
                "oei_accelerate_stop_m": float(oei_stop[i]),
                "factored_aeo_takeoff_m": float(1.15 * aeo_to_35),
                "oei_takeoff_m": float(oei_to_35[i]),
                "v1_kt_tas": float(v1[i] * 3600 / 1852),
                "v2_kt_tas": v2 * 3600 / 1852,
                "oei_second_segment_gradient_pct": gradient_pct,
            }

        return evaluate, second_segment_tw

    def landing_distance(self, landing_ws, high_lift, field):
        a = self.a
        rho, _ = field.air()
        stall = sqrt(2 * landing_ws / (rho * high_lift.landing_cl_max))
        approach, touchdown = 1.23 * stall, 1.15 * stall
        angle = radians(3)
        radius = ((approach + touchdown) / 2)**2 / (G0 * (a.landing_flare_load_factor - 1))
        flare_height = radius * (1 - cos(angle))
        air_m = max(0, 50 * FT - flare_height) / tan(angle) + radius * sin(angle)
        speed = np.linspace(0, touchdown, a.ground_steps + 1)
        q_ws = .5 * rho * speed**2 / landing_ws
        cd = self.clean_cd0 + a.landing_flap_cd + a.gear_cd + self.landing_k * a.spoilers_ground_cl**2
        decel = G0 * (q_ws * cd + a.braking_friction * (1 - q_ws * a.spoilers_ground_cl))
        raw = air_m + a.landing_brake_delay_s * touchdown + ground_distance(speed, decel)[-1]
        return float(raw / a.dispatch_landing_fraction)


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
