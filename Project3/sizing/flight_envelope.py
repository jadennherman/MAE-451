"""Generate conceptual performance and control comparisons for the two final airframes."""

import argparse
import hashlib
import json
from math import asin, atan, degrees, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from Project3.aerodynamics.aero_model import FT, G0, finite_lift_slope, standard_atmosphere, write_csv
from Project3.geometry.ground_geometry import contact_angle, exterior_samples
from Project3.sizing.field_performance import HIGH_LIFT, FieldAssumptions
from Project3.sizing.loading import COMPRESSION_M, cg_bounds
from Project3.sizing.mission_benchmarks import close_mission
from Project3.sizing.rotation_physics import CONTROLS, KNOTS_PER_M_S, RotationModel, TakeoffControls, takeoff_cg
from Project3.sizing.sizing_model import Mission, MissionModel
from Project3.weights.weights_model import read_geometry


PROJECT = Path(__file__).resolve().parents[1]
DESIGNS = {
    "V1.03": PROJECT / "geometry/transport-v1.03.csm",
    "Independent twinjet": PROJECT / "optimization/clean_sheet/results/optimized-twinjet.csm",
}
ALTITUDES_FT = (0, 10_000, 35_000)
MACH_LIMIT = .82
KEAS_LIMIT = 330
LIMIT_N = (-1., 2.5)
CLEAN_STALL_CL = (-.75, 1.35)
SERVICE_CLIMB_FPM = 100
RHO_SL = standard_atmosphere(0)[1]
FIELD = FieldAssumptions()
APPROACH = TakeoffControls(.95, -.15, 5., .45)
TAIL_CL_LIMIT = 1.05
RUDDER_LIMIT_DEG = 25.


def trim_point(aircraft, configuration, mach, altitude_m, cl, cg, controls):
    aero, d = aircraft.aero, aircraft.geometry.design
    high = HIGH_LIFT["nominal"]
    settings = {
        "Clean": (0., None, aero.a.clean_cl_screen),
        "Takeoff": (high.takeoff_flap_cd, FIELD.takeoff_oswald, high.takeoff_cl_max),
        "Landing": (FIELD.landing_flap_cd + FIELD.gear_cd, FIELD.landing_oswald, high.landing_cl_max),
    }
    drag, oswald, cl_limit = settings[configuration]
    point = aero.at_lift(mach, altitude_m, cl, cg, flap_delta_cl=controls.flap_delta_cl,
                         flap_delta_cm=controls.flap_delta_cm, wing_oswald=oswald, cd0_increment=drag)
    tail_slope = finite_lift_slope(d.horizontalAR, mach, aero.horizontal.thickness_sweep[0],
                                   aero.a.section_lift_efficiency, 1.)
    elevator = (point["alpha_deg"] * (1 - aircraft.m.downwash_gradient)
                + controls.stabilizer_incidence_deg - controls.flap_downwash_deg
                - degrees(point["tail_cl_local"] / tail_slope)) / controls.elevator_effectiveness
    return {
        "configuration": configuration, "mach": mach, "altitude_ft": altitude_m / FT,
        "ktas": point["speed_m_s"] * KNOTS_PER_M_S, "cg_pct_mac": cg, "cl": cl,
        "alpha_deg": point["alpha_deg"], "cd": point["cd"], "cd_parasite": point["cd_parasite"],
        "cd_induced": point["cd_induced"], "cd_trim": point["cd_trim_induced"], "cd_wave": point["cd_wave"],
        "drag_kn": point["drag_n"] / 1000, "tail_lift_kn": point["tail_lift_n"] / 1000,
        "pitch_moment_before_tail_kn_m": point["moment_before_tail_nm"] / 1000,
        "trim_drag_n": point["q_pa"] * aero.area * point["cd_trim_induced"],
        "tail_cl": point["tail_cl_local"], "elevator_up_deg": elevator,
        "inside_lift_screen": bool(0 < cl <= cl_limit),
        "inside_assumed_pitch_control_screen": bool(abs(elevator) <= controls.elevator_up_deg
                                                     and abs(point["tail_cl_local"]) <= TAIL_CL_LIMIT),
    }


def aero_reporting(aircraft, sizing_mass, design, trajectory, forward):
    clean = TakeoffControls(0., 0., 0., .45)
    aero = aircraft.aero
    cruise = next(row for row in trajectory if row["phase"] == "Primary cruise")
    cg = cruise["cg_pct_mac"]
    high = HIGH_LIFT["nominal"]
    cases = (
        ("Clean", 35_000, design["top_of_climb_mass_kg"], cg, clean, None, None),
        ("Takeoff", 0, sizing_mass, forward, CONTROLS["nominal"], high.takeoff_cl_max, 1.13),
        ("Landing", 0, aircraft.weights.mlw_kg,
         forward, APPROACH, high.landing_cl_max, 1.23),
    )
    sweeps, reference = [], []
    for name, altitude, mass, cg, controls, clmax, ratio in cases:
        h = altitude * FT
        p, rho, sound, _ = standard_atmosphere(h)
        weight = mass * G0
        if clmax is None:
            mach_ref, mach_range = aircraft.m.cruise_mach, np.linspace(.60, .84, 49)
        else:
            stall = sqrt(2 * weight / (rho * aero.area * clmax))
            mach_ref = ratio * stall / sound
            mach_range = np.linspace(max(.15, stall / sound), 1.65 * stall / sound, 49)

        def at_mach(mach):
            cl = weight / (.7 * p * mach**2 * aero.area)
            return trim_point(aircraft, name, mach, h, cl, cg, controls)

        reference.append({"case_mass_kg": mass, **at_mach(mach_ref)})
        sweeps.extend({"case_mass_kg": mass, **at_mach(mach)} for mach in mach_range)

    trace = [{"phase": row["phase"], "distance_nm": row["distance_mid_nm"], "mass_kg": row["mass_mid_kg"],
              **trim_point(aircraft, "Clean", row["mach_mid"], row["altitude_mid_ft"] * FT,
                           row["cl"], row["cg_pct_mac"], clean)}
             for row in trajectory]
    return sweeps, reference, trace


def rotation_screen(aircraft, path, stretch, bounds):
    d = aircraft.geometry.design
    surface = exterior_samples((.20, .002, 12), path)
    pitch, _, _ = contact_angle(surface, (d.mainGearX, 0., d.groundZ), 0, COMPRESSION_M)
    sizing = stretch["takeoff_mass_kg"]
    forward_mass = (stretch["operating_empty_mass_kg"] + bounds["forward_cg_fuel_kg"]
                    + bounds["forward_cg_passengers"] * aircraft.weights.passengers_kg_each)
    loads = (("Full-payload stretch", sizing, takeoff_cg(aircraft, sizing)),
             ("Forward controlled CG", forward_mass, bounds["forward_cg_x_m"]))
    rows = []
    for load, mass, cg_x in loads:
        for case, controls in CONTROLS.items():
            model = RotationModel(aircraft, mass, cg_x, controls, HIGH_LIFT[case], cg_height_m=-d.groundZ)
            result, _ = model.simulate(pitch)
            rows.append({"loading": load, "case": case, "takeoff_mass_kg": mass, "cg_x_m": cg_x,
                         "compressed_contact_angle_deg": pitch, **result})
    return rows


def rudder_screen(aircraft, mass, aft_cg_pct):
    aero, d, o = aircraft.aero, aircraft.geometry.design, aircraft.geometry.outputs
    field_cl = HIGH_LIFT["nominal"].takeoff_cl_max
    height = 0.
    _, rho, sound, _ = standard_atmosphere(height)
    cg_x = aero.mac_le + aft_cg_pct * aero.mac / 100
    v2 = 1.13 * sqrt(2 * mass * G0 / (rho * aero.area * field_cl))
    rows = []
    for ratio in (.90, 1., 1.10):
        speed = ratio * v2
        mach = speed / sound
        q = .5 * rho * speed**2
        remaining = aircraft.engine.at_command(mach, height, 1, rating="takeoff", operating_engines=1)
        yaw = remaining.thrust_n * d.nacelleY
        tail_sideforce = yaw / (o.verticalQuarterX - cg_x)
        tail_area = aero.vertical.area.sum()
        tail_ar = d.verticalSpan**2 / d.verticalArea
        slope = finite_lift_slope(tail_ar, mach, aero.vertical.thickness_sweep[0], .95, 1.)
        for effectiveness in (.35, .45, .55):
            rudder = degrees(tail_sideforce / (.90 * q * tail_area * slope * effectiveness))
            rows.append({"speed_ratio_to_v2": ratio, "ktas": speed * KNOTS_PER_M_S, "cg_pct_mac": aft_cg_pct,
                         "rudder_effectiveness": effectiveness, "one_engine_thrust_kn": remaining.thrust_n / 1000,
                         "engine_yaw_kn_m": yaw / 1000, "tail_sideforce_kn": tail_sideforce / 1000,
                         "zero_sideslip_rudder_deg": rudder,
                         "bank_to_offset_tail_sideforce_deg": degrees(asin(tail_sideforce / (mass * G0))),
                         "inside_assumed_rudder_limit": rudder <= RUDDER_LIMIT_DEG})
    return rows


def transonic_sensitivity(aircraft, mass, cg):
    rows = []
    altitude = aircraft.m.cruise_ft * FT
    for mach in (.76, .78, .80):
        for korn in (.93, .95, .97):
            point = aircraft.aero.level_flight(mach, altitude, mass, cg, korn)
            thrust = aircraft.engine.at_command(mach, altitude, 1).thrust_n
            rows.append({"altitude_ft": aircraft.m.cruise_ft, "mass_kg": mass, "mach": mach,
                         "wing_korn_factor": korn, "aircraft_cl": point["cl"],
                         "min_strip_drag_divergence_mach": point["minimum_wing_section_mdd"],
                         "wave_drag_counts": 10_000 * point["cd_wave"],
                         "drag_kn": point["drag_n"] / 1000,
                         "max_continuous_thrust_margin_kn": (thrust - point["drag_n"]) / 1000})
    return rows


def speed_grid(altitude_ft, count=151):
    h = altitude_ft * FT
    _, rho, sound, _ = standard_atmosphere(h)
    eas_factor = KNOTS_PER_M_S * sqrt(rho / RHO_SL)
    max_mach = min(MACH_LIMIT, KEAS_LIMIT / (sound * eas_factor))
    return h, sound, eas_factor, np.linspace(.15, max_mach, count)


def climb_curve(aircraft, mass, cg):
    rows = []
    for altitude in range(0, 60_001, 1000):
        h, sound, eas_factor, machs = speed_grid(altitude)
        points = []
        for mach in machs:
            aero = aircraft.aero.level_flight(mach, h, mass, cg)
            if aero["within_clean_cl_screen"]:
                thrust = aircraft.engine.at_command(mach, h, 1).thrust_n
                climb_fpm = (thrust - aero["drag_n"]) * mach * sound / (mass * G0) * (60 / FT)
                points.append((climb_fpm, mach))
        if points:
            maximum, mach = max(points)
            rows.append({"altitude_ft": altitude, "max_rate_fpm": maximum, "mach_at_max": mach,
                         "keas_at_max": mach * sound * eas_factor})
    return rows


def ceiling(curve, target):
    for below, above in zip(curve, curve[1:]):
        lower_rate, upper_rate = below["max_rate_fpm"], above["max_rate_fpm"]
        if lower_rate >= target > upper_rate:
            fraction = (lower_rate - target) / (lower_rate - upper_rate)
            return below["altitude_ft"] + fraction * (above["altitude_ft"] - below["altitude_ft"])
    return None


def turns(aircraft, mass, cg):
    aero = aircraft.aero
    rows = []
    for altitude in ALTITUDES_FT:
        h, sound, eas_factor, machs = speed_grid(altitude)
        rho = standard_atmosphere(h)[1]
        for mach in machs:
            speed = mach * sound
            cl_1g = mass * G0 / (.5 * rho * speed**2 * aero.area)
            n_lo = max(LIMIT_N[0], CLEAN_STALL_CL[0] / cl_1g)
            n_hi = min(LIMIT_N[1], CLEAN_STALL_CL[1] / cl_1g)
            n_screen = min(n_hi, aero.a.clean_cl_screen / cl_1g)
            thrust = aircraft.engine.at_command(mach, h, 1).thrust_n

            def surplus(n):
                return thrust - aero.at_lift(mach, h, n * cl_1g, cg)["drag_n"]

            n, radius, rate, limiting = None, None, None, "No 1g solution inside clean screen"
            if n_screen >= 1 and surplus(1) >= 0:
                if surplus(n_screen) >= 0:
                    n = n_screen
                    limiting = "Clean CL screen" if n_screen < n_hi else "Assumed structural / lift limit"
                else:
                    n, limiting = brentq(surplus, 1, n_screen), "Thrust available"
                if n > 1:
                    acceleration = G0 * sqrt(n**2 - 1)
                    radius, rate = speed**2 / acceleration, degrees(acceleration / speed)
            rows.append({"altitude_ft": altitude, "mach": mach, "ktas": speed * KNOTS_PER_M_S,
                         "keas": speed * eas_factor, "n_min_assumed": n_lo, "n_max_assumed": n_hi,
                         "n_max_aero_screen": n_screen, "n_max_sustained_screened": n,
                         "turn_radius_m": radius, "turn_rate_deg_s": rate, "limiting": limiting})
    return rows


def plots(folder, data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def legends(axes):
        for ax in axes.flat:
            ax.grid(alpha=.2)
            ax.legend(fontsize=8, frameon=False)

    fig, axes = plt.subplots(2, 3, figsize=(13, 7), layout="constrained", sharex="col")
    for name, data_set in data.items():
        for j, config in enumerate(("Clean", "Takeoff", "Landing")):
            rows = [r for r in data_set["aero_sweeps"] if r["configuration"] == config]
            speed = [r["ktas"] for r in rows]
            axes[0, j].plot(speed, [r["cl"] for r in rows], label=name)
            axes[1, j].plot(speed, [r["cd"] for r in rows], label=name)
            axes[0, j].set(title=config, ylabel="Aircraft lift coefficient")
            axes[1, j].set(xlabel="True airspeed (kt)", ylabel="Trimmed drag coefficient")
    legends(axes)
    fig.savefig(folder / "configuration_polars.png", dpi=165)
    plt.close(fig)

    fig, axes = plt.subplots(3, 1, figsize=(9, 8), sharex=True, layout="constrained")
    for name, data_set in data.items():
        rows = [r for r in data_set["mission_trim"] if r["phase"].startswith("Primary")]
        distance = [r["distance_nm"] for r in rows]
        for ax, field, label in zip(axes,
            ("pitch_moment_before_tail_kn_m", "tail_lift_kn", "trim_drag_n"),
            ("Moment before tail (kN·m)", "Tail lift (kN)", "Incremental trim drag (N)")):
            ax.plot(distance, [r[field] for r in rows], label=name)
            ax.set_ylabel(label)
    axes[0].set_title("Design mission pitch trim")
    axes[-1].set_xlabel("Primary mission distance (nmi)")
    legends(axes)
    fig.savefig(folder / "mission_trim.png", dpi=165)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 4.7), layout="constrained")
    for color, (name, data_set) in zip(("C0", "C1"), data.items()):
        for condition, style in (("Cruise entry", "-"), ("Stretch takeoff", "--")):
            rows = [r for r in data_set["climb"] if r["mass_case"] == condition]
            ax.plot([r["altitude_ft"] / 1000 for r in rows], [r["max_rate_fpm"] for r in rows],
                    style, color=color, label=f"{name}, {condition.lower()}")
    ax.axhline(SERVICE_CLIMB_FPM, color=".5", linestyle=":", label="100 ft/min screening criterion")
    ax.axhline(0, color=".65", linewidth=.7)
    ax.set(title="Maximum clean rate of climb", xlabel="Pressure altitude (thousand ft)",
           ylabel="Rate of climb (ft/min)")
    ax.grid(alpha=.2)
    ax.legend(fontsize=8, frameon=False)
    fig.savefig(folder / "climb_ceiling.png", dpi=165)
    plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7), layout="constrained", sharex="col")
    for j, altitude in enumerate(ALTITUDES_FT):
        for color, (name, data_set) in zip(("C0", "C1"), data.items()):
            rows = [r for r in data_set["turns"] if r["altitude_ft"] == altitude]
            speed = [r["keas"] for r in rows]
            ax = axes[0, j]
            ax.plot(speed, [r["n_max_sustained_screened"] for r in rows],
                    color=color, label=f"{name} sustained")
            for key, label in (("n_max_assumed", f"{name} assumed limits"), ("n_min_assumed", None)):
                ax.plot(speed, [r[key] for r in rows], "--", color=color, alpha=.5, label=label)
            ax.set(title=f"{altitude:,} ft ISA", ylabel="Load factor")
            ax.axhline(1, color=".75", linewidth=.65)
            ax = axes[1, j]
            radius = [r["turn_radius_m"] / 1000 if r["turn_radius_m"] else np.nan for r in rows]
            ax.semilogy(speed, radius, color=color, label=name)
            ax.set(ylabel="Sustained turn radius (km)", xlabel="Equivalent airspeed (kt)")
    legends(axes)
    fig.savefig(folder / "turn_envelope.png", dpi=165)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path,
                        default=PROJECT / "sizing/results/flight-envelope")
    folder = parser.parse_args().output_dir
    folder.mkdir(parents=True, exist_ok=True)
    data, summaries, turn_summaries = {}, [], []
    for name, path in DESIGNS.items():
        g = read_geometry(path)
        aircraft, stretch = close_mission(g, Mission(range_nm=3500))
        sizing = stretch["takeoff_mass_kg"]
        design_aircraft = MissionModel(g, Mission(), airframe_sizing_mass_kg=sizing)
        design, trace, _ = design_aircraft.close(initial_takeoff_kg=sizing)
        bounds = cg_bounds(aircraft, sizing, controlled=True)
        fwd = 100 * (bounds["forward_cg_x_m"] - aircraft.aero.mac_le) / aircraft.aero.mac
        aft = 100 * (bounds["aft_cg_x_m"] - aircraft.aero.mac_le) / aircraft.aero.mac
        aero, reference, trim = aero_reporting(design_aircraft, sizing, design, trace, fwd)
        first = next(r for r in trace if r["phase"] == "Primary cruise")
        cruise_mass, cg = design["top_of_climb_mass_kg"], first["cg_pct_mac"]
        climbs = []
        for case, mass, case_cg in (("Cruise entry", cruise_mass, cg), ("Stretch takeoff", sizing, fwd)):
            curve = climb_curve(aircraft, mass, case_cg)
            climbs.extend({"mass_case": case, "mass_kg": mass, **r} for r in curve)
            at_fl350 = next(r for r in curve if r["altitude_ft"] == 35_000)
            summaries.append({"design": name, "mass_case": case, "mass_kg": mass,
                              "fl350_best_rate_fpm": at_fl350["max_rate_fpm"],
                              "service_ceiling_ft": ceiling(curve, SERVICE_CLIMB_FPM),
                              "absolute_ceiling_ft": ceiling(curve, 0)})
        turn_rows = turns(aircraft, cruise_mass, cg)
        for h in ALTITUDES_FT:
            eligible = [r for r in turn_rows if r["altitude_ft"] == h and r["turn_radius_m"]]
            tightest = min(eligible, key=lambda r: r["turn_radius_m"])
            fastest = max(eligible, key=lambda r: r["turn_rate_deg_s"])
            turn_summaries.append({"design": name, "mass_kg": cruise_mass, "altitude_ft": h,
                                   "min_radius_m": tightest["turn_radius_m"], "min_radius_keas": tightest["keas"],
                                   "load_factor_at_min_radius": tightest["n_max_sustained_screened"],
                                   "limit_at_min_radius": tightest["limiting"], "max_turn_rate_deg_s": fastest["turn_rate_deg_s"]})
        data[name] = {"aero_sweeps": aero, "reference_trim": reference, "mission_trim": trim,
                      "rotation": rotation_screen(aircraft, path, stretch, bounds),
                      "rudder_sensitivity": rudder_screen(aircraft, sizing, aft),
                      "transonic_sensitivity": transonic_sensitivity(aircraft, cruise_mass, cg),
                      "climb": climbs, "turns": turn_rows}
    for key in next(iter(data.values())):
        write_csv(folder / f"{key}.csv", [{"design": name, **row}
                  for name, results in data.items() for row in results[key]])
    write_csv(folder / "climb_summary.csv", summaries)
    write_csv(folder / "turn_summary.csv", turn_summaries)
    (folder / "inputs.json").write_text(json.dumps({
        "geometry": {name: {"path": str(path.relative_to(PROJECT)),
                            "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                     for name, path in DESIGNS.items()},
        "assumed_speed_limit_keas": KEAS_LIMIT, "assumed_mach_limit": MACH_LIMIT,
        "assumed_limit_load_factors": LIMIT_N, "illustrative_clean_stall_cl": CLEAN_STALL_CL,
        "service_ceiling_criterion_fpm": SERVICE_CLIMB_FPM,
        "assumed_rudder_limit_deg": RUDDER_LIMIT_DEG, "assumed_tail_cl_limit": TAIL_CL_LIMIT,
        "approach_pitch_assumptions": vars(APPROACH),
    }, indent=2) + "\n")
    plots(folder, data)


if __name__ == "__main__":
    main()
