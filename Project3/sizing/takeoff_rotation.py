"""Screen V1.01 takeoff rotation about the main-wheel contact line."""

import argparse
from csv import DictReader
from dataclasses import asdict, dataclass
import hashlib
from math import cos, degrees, pi, radians, sin, sqrt
from pathlib import Path
import json

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from Project3.aerodynamics.aero_model import G0, finite_lift_slope, write_csv
from Project3.geometry.gear_audit import LIFTOFF_STALL_RATIO
from Project3.geometry.nose_gear_study import V101
from Project3.sizing.gear_sizing import COMPRESSION_M, FIELD
from Project3.sizing.sizing_model import Mission, MissionModel
from Project3.weights.weights_model import estimate_empty, read_geometry


SIZING = Path(__file__).resolve().parent
KNOTS_PER_M_S = 3600 / 1852


@dataclass(frozen=True)
class TakeoffControls:
    flap_delta_cl: float
    flap_delta_cm: float
    flap_downwash_deg: float
    elevator_effectiveness: float
    elevator_up_deg: float = 25.
    stabilizer_incidence_deg: float = 0.


CONTROLS = {
    "adverse": TakeoffControls(.55, -.16, 4., .35),
    "nominal": TakeoffControls(.75, -.10, 3., .45),
    "favorable": TakeoffControls(.95, -.06, 2., .55),
}
CG_HEIGHT_M = 4.35  # 3.75 m representative baseline CG + 0.60 m ride height
PITCH_GYRATION_LENGTH_FRACTION = .25
ROTATION_STALL_RATIO = 1.03
END_S = 5.


class RotationModel:
    def __init__(self, aircraft, mass, cg_x, controls, high_lift):
        self.aircraft = aircraft
        self.mass = mass
        self.cg_x = cg_x
        self.controls = controls
        self.high_lift = high_lift
        self.field = FIELD.FIELDS["sea_level_isa"]
        self.rho, self.sound = self.field.air()
        self.settings = FIELD.FieldAssumptions()
        d = aircraft.geometry.design
        self.pitch_inertia = mass * ((PITCH_GYRATION_LENGTH_FRACTION * d.fuselageLength)**2
                                     + (d.mainGearX - cg_x)**2 + CG_HEIGHT_M**2)
        stall = sqrt(2 * mass * G0 / (self.rho * aircraft.aero.area * high_lift.takeoff_cl_max))
        self.rotation_speed = ROTATION_STALL_RATIO * stall
        self.scheduled_liftoff = LIFTOFF_STALL_RATIO * stall
        self.clean_cd0 = aircraft.aero.at_lift(.20, 0, .5)["cd_parasite"]

    def forces(self, speed, pitch, pitch_rate, elevator_deg):
        d, o = self.aircraft.geometry.design, self.aircraft.geometry.outputs
        aero, control = self.aircraft.aero, self.controls
        mach = speed / self.sound
        q = .5 * self.rho * speed**2

        def arm(x, z):
            x, z = x - d.mainGearX, z - d.groundZ
            return x * cos(pitch) + z * sin(pitch), z * cos(pitch) - x * sin(pitch)

        wing_x, _ = arm(o.wingQuarterX, d.wingRootZ)
        tail_x, _ = arm(o.horizontalQuarterX, d.horizontalRootZ)
        thrust_x, thrust_z = arm(o.engineCGX, d.nacelleZ)
        cg_x, cg_z = arm(self.cg_x, d.groundZ + CG_HEIGHT_M)
        wing_slope = finite_lift_slope(aero.wing_ar, mach, aero.wing_sweep,
                                       aero.a.section_lift_efficiency, aero.wing_body_factor)
        wing_cl = min(self.high_lift.takeoff_cl_max,
                      wing_slope * (pitch - radians(aero.a.wing_zero_lift_deg - aero.washout_deg))
                      + control.flap_delta_cl)
        tail_slope = finite_lift_slope(d.horizontalAR, mach, aero.horizontal.thickness_sweep[0],
                                       aero.a.section_lift_efficiency, 1.0)
        tail_alpha = (pitch * (1 - self.aircraft.m.downwash_gradient)
                      + radians(control.stabilizer_incidence_deg - control.flap_downwash_deg
                                - control.elevator_effectiveness * elevator_deg)
                      + pitch_rate * (o.horizontalQuarterX - self.cg_x) / speed)
        tail_cl = max(-1.05, min(1.05, tail_slope * tail_alpha))
        wing_lift = q * aero.area * wing_cl
        tail_lift = q * aero.a.tail_q_ratio * d.horizontalArea * tail_cl
        thrust = self.aircraft.engine.at_command(mach, 0, 1, rating="takeoff").thrust_n
        vertical = wing_lift + tail_lift + thrust * sin(pitch)
        normal = self.mass * G0 - vertical
        lift_coefficient = (wing_lift + tail_lift) / (q * aero.area)
        drag = q * aero.area * (self.clean_cd0 + self.high_lift.takeoff_flap_cd + self.settings.gear_cd
                                + self.settings.ground_induced_factor * lift_coefficient**2
                                / (pi * aero.wing_ar * self.settings.takeoff_oswald))
        acceleration = (thrust * cos(pitch) - drag - self.settings.rolling_friction * max(normal, 0)) / self.mass

        # Nose-up moments about the translating main-wheel contact line.
        # The last two terms represent drag applied at the CG and the
        # inertial moment due to the horizontal acceleration of the pivot.
        moment = (q * aero.area * aero.mac * (aero.a.wingbody_cm_ac + control.flap_delta_cm)
                  - wing_x * wing_lift - tail_x * tail_lift + cg_x * self.mass * G0
                  - thrust_z * thrust * cos(pitch) - thrust_x * thrust * sin(pitch)
                  + cg_z * (drag + self.mass * acceleration))
        return acceleration, moment, normal, lift_coefficient, tail_cl

    def simulate(self, contact_deg):
        elevator = self.controls.elevator_up_deg
        vr, vlo = self.rotation_speed, self.scheduled_liftoff

        def pitch_moment(speed, command):
            return self.forces(speed, 0, 0, command)[1]

        moment_at_vr = pitch_moment(vr, elevator)
        if pitch_moment(vr, 0.) >= 0:
            elevator_required = 0.
        elif moment_at_vr >= 0:
            elevator_required = brentq(lambda command: pitch_moment(vr, command), 0, elevator)
        else:
            elevator_required = None

        result = {
            "scheduled_rotation_kt": vr * KNOTS_PER_M_S, "scheduled_liftoff_kt": vlo * KNOTS_PER_M_S,
            "moment_at_scheduled_rotation_kNm": moment_at_vr / 1000,
            "min_elevator_to_unload_nose_at_vr_deg": elevator_required,
            "actual_nose_unload_kt": None, "liftoff_kt": None, "end_speed_kt": None,
            "rotation_time_s": None, "rotation_distance_m": None, "end_pitch_deg": None,
            "pitch_clearance_at_end_deg": None, "end_cl": None, "end_tail_cl": None,
            "status": "nose remains loaded through scheduled liftoff speed",
        }
        if moment_at_vr < 0 and pitch_moment(vlo, elevator) <= 0:
            return result, []
        start = vr if moment_at_vr >= 0 else brentq(lambda v: pitch_moment(v, elevator), vr, vlo)

        def rhs(_, state):
            speed, pitch, pitch_rate, _ = state
            acceleration, moment, _, _, _ = self.forces(speed, pitch, pitch_rate, elevator)
            return acceleration, pitch_rate, moment / self.pitch_inertia, speed

        def liftoff(_, state):
            return self.forces(*state[:3], elevator)[2]

        def tail_contact(_, state):
            return radians(contact_deg) - state[1]

        for event in (liftoff, tail_contact):
            event.terminal = True
            event.direction = -1
        flight = solve_ivp(rhs, (0, END_S), (start, 0, 0, 0), events=(liftoff, tail_contact),
                           rtol=1e-7, atol=1e-8, max_step=.04)
        if not flight.success:
            raise RuntimeError(flight.message)
        speed, pitch, pitch_rate, distance = flight.y[:, -1]
        _, _, _, cl, tail_cl = self.forces(speed, pitch, pitch_rate, elevator)
        airborne = bool(flight.t_events[0].size)
        if airborne:
            status = "liftoff above scheduled speed" if speed >= vlo else "liftoff below scheduled speed"
        elif flight.t_events[1].size:
            status = "tail contact before liftoff"
        else:
            status = "no liftoff within analysis duration"
        result.update(actual_nose_unload_kt=start * KNOTS_PER_M_S,
                      liftoff_kt=speed * KNOTS_PER_M_S if airborne else None, end_speed_kt=speed * KNOTS_PER_M_S,
                      rotation_time_s=float(flight.t[-1]), rotation_distance_m=float(distance),
                      end_pitch_deg=degrees(pitch), pitch_clearance_at_end_deg=contact_deg - degrees(pitch),
                      end_cl=cl, end_tail_cl=tail_cl, status=status)
        trajectory = [{"time_s": t, "speed_kt": v * KNOTS_PER_M_S, "pitch_deg": degrees(theta),
                       "pitch_rate_deg_s": degrees(rate)} for t, (v, theta, rate, _) in zip(flight.t, flight.y.T)]
        return result, trajectory


def takeoff_cg(aircraft, mass):
    items = estimate_empty(aircraft.geometry, aircraft.weight_assumptions(mass))
    fuel = mass - sum(i.mass_kg for i in items) - aircraft.payload_kg
    wing = min(fuel, aircraft.wing_capacity)
    o = aircraft.geometry.outputs
    moment = (sum(i.moment_kg_m for i in items) + aircraft.payload_moment
              + wing * o.wingTankX + (fuel - wing) * o.centerTankX)
    return moment / mass


def plot(path, rows, trajectories, contact_deg):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (angle_ax, speed_ax) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    colors = {"favorable": "#33795f", "nominal": "#255b79", "adverse": "#a65b3f"}
    for row in rows:
        if row["loading"] != "Full-payload stretch":
            continue
        name = row["takeoff_case"]
        line = [t for t in trajectories if t["loading"] == row["loading"] and t["takeoff_case"] == name]
        if not line:
            continue
        time = [t["time_s"] for t in line]
        angle_ax.plot(time, [t["pitch_deg"] for t in line], color=colors[name], label=name.capitalize())
        speed_ax.plot(time, [t["speed_kt"] / row["scheduled_liftoff_kt"] for t in line],
                      color=colors[name], label=name.capitalize())
    angle_ax.axhline(contact_deg, color="#333333", ls="--", label="Tail contact")
    speed_ax.axhline(1, color="#333333", ls="--", label="Scheduled liftoff speed")
    angle_ax.set(title="Pitch during takeoff rotation", ylabel="Pitch angle (deg)")
    speed_ax.set(title="Speed during takeoff rotation", ylabel="Speed / scheduled liftoff speed")
    for ax in (angle_ax, speed_ax):
        ax.set_xlabel("Time after nose-wheel unload (s)")
        ax.grid(alpha=.2)
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(path, dpi=190)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=SIZING / "results" / "takeoff-rotation")
    args = parser.parse_args()
    gear_dir = V101.parent / "results" / "nose-gear"
    provenance = json.loads((gear_dir / "inputs.json").read_text())
    csm_hash = hashlib.sha256(V101.read_bytes()).hexdigest()
    if provenance["v101_csm_sha256"] != csm_hash:
        raise ValueError("Refresh the nose-gear study for the current V1.01 CSM")
    with (gear_dir / "layouts.csv").open(newline="") as table:
        gear = next(row for row in DictReader(table)
                    if float(row["nose_wheel_station_m"]) == provenance["v101_nose_station_m"])
    mass = float(gear["stretch_takeoff_mass_kg"])
    contact = float(gear["compressed_pitch_contact_deg"])
    aircraft = MissionModel(read_geometry(V101), Mission(range_nm=3500), airframe_sizing_mass_kg=mass)
    loads = {"Full-payload stretch": (mass, takeoff_cg(aircraft, mass))}
    empty_mass = float(gear["operating_empty_mass_kg"])
    loads["Forward CG stress case"] = (empty_mass + float(gear["forward_cg_fuel_kg"])
                                       + int(gear["forward_cg_passengers"]) * aircraft.weights.passengers_kg_each,
                                       float(gear["forward_cg_x_m"]))
    rows, trajectories = [], []
    for loading, (takeoff_mass, cg) in loads.items():
        for name, controls in CONTROLS.items():
            model = RotationModel(aircraft, takeoff_mass, cg, controls, FIELD.HIGH_LIFT[name])
            summary, trajectory = model.simulate(contact)
            labels = {"loading": loading, "takeoff_case": name}
            rows.append({**labels, "takeoff_mass_kg": takeoff_mass, "cg_x_m": cg, **summary})
            trajectories.extend({**labels, **point} for point in trajectory)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "summary.csv", rows)
    if trajectories:
        write_csv(args.output_dir / "trajectory.csv", trajectories)
    plot(args.output_dir / "rotation.png", rows, trajectories, contact)
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "csm_sha256": csm_hash, "compression_m": COMPRESSION_M, "pitch_contact_deg": contact,
        "cg_height_m": CG_HEIGHT_M, "pitch_gyration_length_fraction": PITCH_GYRATION_LENGTH_FRACTION,
        "rotation_stall_ratio": ROTATION_STALL_RATIO, "liftoff_stall_ratio": LIFTOFF_STALL_RATIO,
        "controls": {name: asdict(control) for name, control in CONTROLS.items()},
        "high_lift": {name: asdict(lift) for name, lift in FIELD.HIGH_LIFT.items()},
        "limits": {"tail_cl_magnitude": 1.05, "max_rotation_time_s": END_S},
    }, indent=2) + "\n")
    for row in rows:
        print(row["loading"], row["takeoff_case"], row["status"], row["end_pitch_deg"], row["end_speed_kt"])


if __name__ == "__main__":
    main()
