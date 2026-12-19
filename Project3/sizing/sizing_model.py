"""Close the design mission on the working transport geometry."""

import argparse
import hashlib
import json
from dataclasses import asdict, dataclass, replace
from math import ceil, isfinite, sqrt
from pathlib import Path

from Project3.aerodynamics.aero_model import (
    FT, G0, CleanAero, finite_lift_slope, standard_atmosphere, write_csv,
)
from Project3.propulsion.propulsion_model import Turbofan
from Project3.weights.weights_model import DEFAULT_CSM, Assumptions, estimate_empty, read_geometry


NM = 1852


@dataclass(frozen=True)
class Mission:
    range_nm: float = 3300
    alternate_nm: float = 100
    reserve_min: float = 45
    cruise_mach: float = 0.78
    cruise_ft: float = 35_000
    taxi_out_min: float = 20
    taxi_in_min: float = 10
    takeoff_min: float = 1
    climb_fpm: float = 1500
    descent_fpm: float = 1500
    altitude_step_ft: float = 1000
    distance_step_nm: float = 25
    downwash_gradient: float = 0.35
    passengers: int | None = None
    alternate_cruise_ft: float = 10_000
    alternate_cruise_mach: float = 0.42


@dataclass(frozen=True)
class MissionSensitivity:
    empty_mass_allowance_kg: float = 0
    clean_drag_factor: float = 1
    airborne_fuel_flow_factor: float = 1

    def __post_init__(self):
        if not isfinite(self.empty_mass_allowance_kg) or self.empty_mass_allowance_kg < 0:
            raise ValueError("Empty mass allowance must be finite and nonnegative")
        if not all(isfinite(v) and v > 0 for v in (self.clean_drag_factor, self.airborne_fuel_flow_factor)):
            raise ValueError("Drag and fuel flow factors must be finite and positive")


def altitude_steps(profile, step_ft):
    for (h1, m1), (h2, m2) in zip(profile, profile[1:]):
        count = ceil(abs(h2 - h1) / step_ft)
        for i in range(count):
            yield ((h1 + (h2 - h1) * i / count) * FT,
                   (h1 + (h2 - h1) * (i + 1) / count) * FT,
                   m1 + (m2 - m1) * i / count, m1 + (m2 - m1) * (i + 1) / count)


class MissionModel:
    def __init__(self, geometry, mission, sensitivity=MissionSensitivity(), *, airframe_sizing_mass_kg=None):
        self.aero = CleanAero(geometry)
        self.engine = Turbofan()
        self.m = mission
        self.sensitivity = sensitivity
        self.airframe_sizing_mass_kg = airframe_sizing_mass_kg
        self.weights = Assumptions()
        self.geometry = geometry
        o, a = geometry.outputs, self.weights
        self.wing_capacity = o.grossWingTankVolume * a.fuel_density_kg_m3 - a.unusable_fuel_kg
        self.center_capacity = o.grossCenterTankVolume * a.fuel_density_kg_m3
        if min(self.wing_capacity, self.center_capacity) <= 0:
            raise ValueError("Mission requires positive wing and center usable tank volume")
        self.seats = geometry.premium_seat_x_m + geometry.economy_seat_x_m
        count = len(self.seats) if mission.passengers is None else mission.passengers
        if type(count) is not int or not 0 <= count <= len(self.seats):
            raise ValueError("Passenger count must be a whole number within the installed seating capacity")
        self.payload_kg = count * a.passengers_kg_each
        bags = count * a.checked_bags_kg_each
        holds = (a.forward_hold_kg, a.aft_hold_kg)
        if bags > sum(holds):
            raise ValueError("Passenger baggage exceeds hold mass allowances")
        self.payload_moment = ((a.passengers_kg_each - a.checked_bags_kg_each) * sum(self.seats)
                               * (count / len(self.seats))
                               + bags * sum(x * limit for x, limit in zip(o.baggageHoldX, holds)) / sum(holds))

    def neutral_point(self, mach, wing_slope):
        d, o, a = self.geometry.design, self.geometry.outputs, self.aero.a
        tail_slope = finite_lift_slope(d.horizontalAR, mach, self.aero.horizontal.thickness_sweep[0],
                                       a.section_lift_efficiency, 1.0)
        tail_slope_ref = (tail_slope * a.tail_q_ratio * d.horizontalArea / self.aero.area
                          * (1 - self.m.downwash_gradient))
        return o.wingQuarterX + self.aero.tail_arm * tail_slope_ref / (wing_slope + tail_slope_ref)

    def weight_assumptions(self, takeoff_kg):
        """Use the same Raymer sizing and tank inputs in the mission and loading checks."""
        sizing_mass = takeoff_kg if self.airframe_sizing_mass_kg is None else self.airframe_sizing_mass_kg
        mlw = min(self.weights.mlw_kg, sizing_mass)
        capacity = self.wing_capacity + self.center_capacity
        return replace(self.weights, mtow_kg=sizing_mass, mlw_kg=mlw, mzfw_kg=min(self.weights.mzfw_kg, mlw),
                       usable_fuel_kg=capacity, center_tank_fraction=self.center_capacity / capacity)

    def run(self, takeoff_kg):
        """Fly a trial mass and return the next mass implied by fuel burn."""
        m, o = self.m, self.geometry.outputs
        factors = self.sensitivity
        items = estimate_empty(self.geometry, self.weight_assumptions(takeoff_kg))
        raw_oew = sum(item.mass_kg for item in items)
        oew = raw_oew + factors.empty_mass_allowance_kg
        zero_fuel = oew + self.payload_kg
        empty_moment = sum(item.moment_kg_m for item in items) * (oew / raw_oew)
        zero_fuel_moment = self.payload_moment + empty_moment
        if takeoff_kg <= zero_fuel:
            raise ValueError("Takeoff mass must exceed estimated zero-fuel mass")

        def cg(mass):
            # Trials can fall short of required fuel. Use dry CG once trial fuel is exhausted.
            fuel = max(0, mass - zero_fuel)
            wing_fuel = min(fuel, self.wing_capacity)
            moment = zero_fuel_moment + wing_fuel * o.wingTankX + (fuel - wing_fuel) * o.centerTankX
            return 100 * (moment / (zero_fuel + fuel) - self.aero.mac_le) / self.aero.mac

        rows = []
        mass, time, distance = takeoff_kg, 0.0, 0.0

        def fly(phase, h1, h2, mach1, mach2, *, distance_m=None):
            nonlocal mass, time, distance
            altitude = (h1 + h2) / 2
            mach = (mach1 + mach2) / 2
            speed = mach * standard_atmosphere(altitude)[2]
            dh = h2 - h1
            if dh:
                v1 = mach1 * standard_atmosphere(h1)[2]
                v2 = mach2 * standard_atmosphere(h2)[2]
                force_per_kg = G0 + (v2**2 - v1**2) / (2 * dh)
                target_rate = (m.climb_fpm if dh > 0 else -m.descent_fpm) * FT / 60

            def evaluate(trial_mass):
                aero = self.aero.level_flight(mach, altitude, trial_mass, cg(trial_mass))
                drag = float(aero["drag_n"]) * factors.clean_drag_factor
                rate = 0.0
                if dh:
                    rate = target_rate
                    if dh > 0:
                        t_max = self.engine.at_command(mach, altitude, 1).thrust_n
                        rate = min(rate, .90 * (t_max - drag) * speed / (trial_mass * force_per_kg))
                        if rate <= 0:
                            raise ValueError(f"{phase}: insufficient continuous thrust at {altitude / FT:.0f} ft")
                    drag += trial_mass * force_per_kg * rate / speed
                match = self.engine.match_thrust(mach, altitude, drag)
                if match.status == "above_rating" or (match.status == "below_idle" and dh >= 0):
                    raise ValueError(f"{phase}: {match.status} at Mach {mach:.3f}, {altitude / FT:.0f} ft")
                seconds = dh / rate if dh else distance_m / speed
                return aero, match, seconds, rate

            _, start, first_seconds, _ = evaluate(mass)
            midpoint_mass = mass - .5 * start.point.fuel_flow_kg_s * factors.airborne_fuel_flow_factor * first_seconds
            aero, match, seconds, rate = evaluate(midpoint_mass)
            fuel = match.point.fuel_flow_kg_s * factors.airborne_fuel_flow_factor * seconds
            mass -= fuel
            time += seconds
            step_distance = seconds * sqrt(speed**2 - rate**2) if dh else distance_m
            distance += step_distance
            cg_pct = aero["cg_pct_mac"]
            np_x = self.neutral_point(mach, aero["wing_lift_slope_per_rad"])
            np_pct = 100 * (np_x - self.aero.mac_le) / self.aero.mac
            rows.append({
                "phase": phase, "time_end_min": time / 60, "distance_end_nm": distance / NM,
                "distance_mid_nm": (distance - step_distance / 2) / NM,
                "altitude_mid_ft": altitude / FT, "mach_mid": mach, "mass_mid_kg": midpoint_mass,
                "mass_end_kg": mass, "fuel_burn_kg": fuel, "fuel_remaining_kg": mass - zero_fuel,
                "cg_pct_mac": cg_pct, "neutral_point_pct_mac": np_pct, "static_margin_pct_mac": np_pct - cg_pct,
                "cl": aero["cl"], "clean_cl_screen": bool(aero["within_clean_cl_screen"]),
                "lift_to_drag": aero["lift_to_drag"] / factors.clean_drag_factor, "thrust_required_n": match.demand_n,
                "thrust_available_n": match.maximum_n, "thrust_delivered_n": match.point.thrust_n,
                "extra_descent_drag_n": max(0, match.point.thrust_n - match.demand_n),
                "fuel_flow_kg_h": match.point.fuel_flow_kg_h * factors.airborne_fuel_flow_factor,
            })

        def route(label, range_nm, profile):
            start_distance = distance
            for step in altitude_steps(profile, m.altitude_step_ft):
                fly(f"{label} climb", *step)
            toc_mass = mass
            cruise_ft, mach = profile[-1]
            altitude = cruise_ft * FT
            toc_drag = float(self.aero.level_flight(mach, altitude, mass, cg(mass))["drag_n"])
            toc_match = self.engine.match_thrust(mach, altitude, toc_drag * factors.clean_drag_factor)
            if toc_match.status != "matched":
                raise ValueError(f"{label}: {toc_match.status} at cruise entry")
            descent = list(altitude_steps(profile[::-1], m.altitude_step_ft))
            descent_distance = 0.0
            rate = m.descent_fpm * FT / 60
            for h1, h2, m1, m2 in descent:
                speed = (m1 + m2) / 2 * standard_atmosphere((h1 + h2) / 2)[2]
                descent_distance += (h1 - h2) / rate * sqrt(speed**2 - rate**2)
            cruise_m = range_nm * NM - (distance - start_distance) - descent_distance
            if cruise_m <= 0:
                raise ValueError(f"{label} distance is shorter than the climb and descent profile")
            count = ceil(cruise_m / (m.distance_step_nm * NM))
            for _ in range(count):
                fly(f"{label} cruise", altitude, altitude, mach, mach, distance_m=cruise_m / count)
            cruise_end_drag = float(self.aero.level_flight(mach, altitude, mass, cg(mass))["drag_n"])
            cruise_end = self.engine.match_thrust(mach, altitude, cruise_end_drag * factors.clean_drag_factor)
            if cruise_end.status != "matched":
                raise ValueError(f"{label}: {cruise_end.status} at cruise exit")
            for step in descent:
                fly(f"{label} descent", *step)
            return toc_mass, toc_match.margin_n, cruise_end.point.fuel_flow_kg_h * factors.airborne_fuel_flow_factor

        takeoff_flow = self.engine.at_command(.18, 0, 1, rating="takeoff").fuel_flow_kg_s
        takeoff_fuel = takeoff_flow * m.takeoff_min * 60
        mass -= takeoff_fuel
        time += 60 * m.takeoff_min
        primary = ((0, .36), (10_000, .40), (25_000, .65), (m.cruise_ft, m.cruise_mach))
        top_of_climb, cruise_thrust_margin, cruise_end_flow = route("Primary", m.range_nm, primary)
        landing = mass
        primary_time_min = time / 60
        primary_steps = len(rows)
        cruise_reserve = cruise_end_flow * m.reserve_min / 60
        route("Alternate", m.alternate_nm, ((0, .36), (m.alternate_cruise_ft, m.alternate_cruise_mach)))
        alternate_fuel = landing - mass
        idle = self.engine.at_command(0, 0, 0).fuel_flow_kg_s
        taxi_out = idle * m.taxi_out_min * 60
        taxi_in = idle * m.taxi_in_min * 60
        required_takeoff_fuel = takeoff_kg - mass + cruise_reserve + taxi_in
        return {
            "takeoff_mass_kg": takeoff_kg, "ramp_mass_kg": takeoff_kg + taxi_out,
            "operating_empty_mass_kg": oew, "payload_mass_kg": self.payload_kg,
            "zero_fuel_mass_kg": zero_fuel, "top_of_climb_mass_kg": top_of_climb,
            "top_of_cruise_thrust_margin_n": cruise_thrust_margin,
            "primary_landing_mass_kg": landing, "primary_flight_min": primary_time_min,
            "primary_block_min": primary_time_min + m.taxi_out_min + m.taxi_in_min,
            "primary_trip_fuel_kg": takeoff_kg - landing, "takeoff_fuel_kg": takeoff_fuel,
            "alternate_fuel_kg": alternate_fuel, "normal_cruise_reserve_kg": cruise_reserve,
            "taxi_out_fuel_kg": taxi_out, "taxi_in_fuel_kg": taxi_in,
            "required_ramp_fuel_kg": required_takeoff_fuel + taxi_out,
            "required_takeoff_fuel_kg": required_takeoff_fuel,
            "predicted_takeoff_mass_kg": zero_fuel + required_takeoff_fuel,
            "primary_steps": primary_steps,
        }, rows

    def close(self, *, initial_takeoff_kg=None):
        capacity = self.wing_capacity + self.center_capacity
        takeoff = initial_takeoff_kg
        if takeoff is None:
            empty = sum(item.mass_kg for item in estimate_empty(self.geometry, self.weights))
            takeoff = empty + self.sensitivity.empty_mass_allowance_kg + self.payload_kg + capacity
        iterations = []
        for i in range(1, 31):
            result, rows = self.run(takeoff)
            error = result["predicted_takeoff_mass_kg"] - takeoff
            iterations.append({"iteration": i, "trial_takeoff_mass_kg": takeoff,
                               "operating_empty_mass_kg": result["operating_empty_mass_kg"],
                               "required_takeoff_fuel_kg": result["required_takeoff_fuel_kg"],
                               "mass_residual_kg": error})
            if abs(error) < .1:
                break
            takeoff += error
        else:
            raise RuntimeError("Takeoff mass did not close within 30 iterations")

        primary = rows[:result.pop("primary_steps")]
        fuel_margin = capacity - result["required_ramp_fuel_kg"]
        result.update({
            "range_nm": self.m.range_nm, "closure_residual_kg": error,
            "gross_cad_fuel_kg": capacity + self.weights.unusable_fuel_kg,
            "usable_fuel_upper_bound_kg": capacity, "tank_fuel_margin_kg": fuel_margin,
            "required_gross_tank_volume_m3": (result["required_ramp_fuel_kg"] + self.weights.unusable_fuel_kg)
            / self.weights.fuel_density_kg_m3,
            "tank_volume_screen": "within_upper_bound" if fuel_margin >= 0 else "exceeds_upper_bound",
            "takeoff_wing_loading_n_m2": takeoff * G0 / self.aero.area,
            "static_takeoff_thrust_to_weight": self.engine.at_command(0, 0, 1, rating="takeoff").thrust_n / (takeoff * G0),
            "minimum_primary_static_margin_pct_mac": min(row["static_margin_pct_mac"] for row in primary),
            "minimum_primary_cg_pct_mac": min(row["cg_pct_mac"] for row in primary),
            "maximum_primary_cg_pct_mac": max(row["cg_pct_mac"] for row in primary),
            "maximum_primary_extra_descent_drag_n": max(row["extra_descent_drag_n"] for row in primary),
            "primary_clean_cl_screen": all(row["clean_cl_screen"] for row in primary),
            "alternate_clean_cl_screen": all(row["clean_cl_screen"] for row in rows[len(primary):]),
            "within_provisional_mtow": takeoff <= self.weights.mtow_kg,
            "within_provisional_mlw": result["primary_landing_mass_kg"] <= self.weights.mlw_kg,
            "within_provisional_mzfw": result["zero_fuel_mass_kg"] <= self.weights.mzfw_kg,
        })
        return result, rows, iterations


def plot_mission(path, summary, rows):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    primary = [row for row in rows if row["phase"].startswith("Primary")]
    fig, (fuel_ax, stability_ax) = plt.subplots(2, 1, figsize=(8, 6), sharex=True, layout="constrained")
    fuel_ax.plot([0, *[row["distance_end_nm"] for row in primary]],
                 [(summary["takeoff_mass_kg"] - summary["zero_fuel_mass_kg"]) / 1000,
                  *[row["fuel_remaining_kg"] / 1000 for row in primary]],
                 color="#255574", label="Usable fuel remaining")
    reserve = (summary["alternate_fuel_kg"] + summary["normal_cruise_reserve_kg"] + summary["taxi_in_fuel_kg"])
    fuel_ax.axhline(reserve / 1000, color="#a46149", ls="--", label="Alternate, cruise reserve and taxi-in")
    distance = [row["distance_mid_nm"] for row in primary]
    for key, label, color, style in (
        ("cg_pct_mac", "Center of gravity", "#255574", "-"),
        ("neutral_point_pct_mac", "Estimated neutral point", "#806293", "--"),
        ("static_margin_pct_mac", "Static margin", "#468d82", ":"),
    ):
        stability_ax.plot(distance, [row[key] for row in primary], color=color, ls=style, label=label)
    fuel_ax.set_ylabel("Fuel mass (t)")
    stability_ax.set(xlabel="Primary mission distance (nmi)", ylabel="Percent of MAC")
    stability_ax.set_ylim(bottom=min(0, stability_ax.get_ylim()[0]))
    fig.suptitle(f"Design mission fuel and longitudinal stability · {summary['range_nm']:,.0f} nmi")
    for ax in (fuel_ax, stability_ax):
        ax.grid(alpha=.22)
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csm", type=Path, default=DEFAULT_CSM)
    parser.add_argument("--range-nm", type=float, default=3300)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    if not isfinite(args.range_nm) or args.range_nm <= 0:
        parser.error("--range-nm must be finite and positive")
    geometry = read_geometry(args.csm)
    mission = Mission(range_nm=args.range_nm)
    model = MissionModel(geometry, mission)
    summary, rows, iterations = model.close()
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "mission.csv", rows)
    write_csv(output / "closure_iterations.csv", iterations)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    csm = args.csm.resolve()
    (output / "inputs.json").write_text(json.dumps({
        "csm": str(csm.relative_to(DEFAULT_CSM.parents[1]))
        if csm.is_relative_to(DEFAULT_CSM.parents[1]) else str(csm),
        "csm_sha256": hashlib.sha256(csm.read_bytes()).hexdigest(),
        "mission": asdict(mission), "weights_defaults": asdict(model.weights),
        "aero": asdict(model.aero.a), "propulsion": asdict(model.engine.a),
    }, indent=2) + "\n")
    plot_mission(output / "mission.png", summary, rows)
    print(f"{summary['range_nm']:g} nmi: {summary['takeoff_mass_kg'] / 1000:.2f} t takeoff mass, "
          f"{summary['required_ramp_fuel_kg'] / 1000:.2f} t ramp fuel, "
          f"{summary['tank_fuel_margin_kg'] / 1000:+.2f} t margin to tank upper bound")
    print(f"Minimum primary static margin: {summary['minimum_primary_static_margin_pct_mac']:.1f}% MAC")


if __name__ == "__main__":
    main()
