"""Shared conceptual takeoff, landing, and climb performance models."""

from dataclasses import dataclass
from math import asin, atan, cos, pi, radians, sin, sqrt, tan

import numpy as np

from Project3.aerodynamics.aero_model import FT, G0, standard_atmosphere
from Project3.weights.weights_model import Assumptions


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
LIFTOFF_STALL_RATIO = 1.10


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
        liftoff, v2 = LIFTOFF_STALL_RATIO * stall, 1.13 * stall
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
