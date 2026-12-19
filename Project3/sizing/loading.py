"""Shared aircraft loading extremes and longitudinal ground stability."""

from math import atan2, degrees, hypot

import numpy as np

from Project3.geometry.ground_geometry import NOSE_LOAD_GUIDELINE, OVERTURN_MAX_DEG, PITCH_GUIDELINE_DEG
from Project3.weights.weights_model import estimate_empty


COMPRESSION_M = .15
BASE_CG_HEIGHT_RANGE_M = (2.50, 4.50)
PASSENGER_MEAN_TOLERANCE_M = .50
FORWARD_BAG_FRACTIONS = (.40, .60)


def cg_bounds(aircraft, sizing_mass, *, controlled):
    """Bound CG from empty to stretch mass, including fuel tank transitions."""
    geometry, a = aircraft.geometry, aircraft.weights
    o = geometry.outputs
    assumptions = aircraft.weight_assumptions(sizing_mass)
    items = estimate_empty(geometry, assumptions)
    empty = sum(item.mass_kg for item in items)
    empty_moment = sum(item.moment_kg_m for item in items)
    seats = np.sort(aircraft.seats)
    count = np.arange(seats.size + 1)
    zero_fuel = empty + count * a.passengers_kg_each
    if np.any(zero_fuel > assumptions.mzfw_kg):
        raise ValueError("Sweep loading model expects full passenger capacity below zero-fuel mass limit")
    bags = count * a.checked_bags_kg_each
    seat_mass = count * (a.passengers_kg_each - a.checked_bags_kg_each)
    prefix = np.r_[0, seats.cumsum()]
    min_seat_moment = (a.passengers_kg_each - a.checked_bags_kg_each) * prefix[count]
    max_seat_moment = (a.passengers_kg_each - a.checked_bags_kg_each) * (prefix[-1] - prefix[seats.size - count])
    fwd_bags_min = np.maximum(0, bags - a.aft_hold_kg)
    fwd_bags_max = np.minimum(bags, a.forward_hold_kg)
    if controlled:
        mean = seats.mean()
        min_seat_moment = np.maximum(min_seat_moment, seat_mass * (mean - PASSENGER_MEAN_TOLERANCE_M))
        max_seat_moment = np.minimum(max_seat_moment, seat_mass * (mean + PASSENGER_MEAN_TOLERANCE_M))
        fwd_bags_min = np.maximum(fwd_bags_min, bags * FORWARD_BAG_FRACTIONS[0])
        fwd_bags_max = np.minimum(fwd_bags_max, bags * FORWARD_BAG_FRACTIONS[1])
    hold_lever = o.baggageHoldX[0] - o.baggageHoldX[1]
    aft_hold_moment = bags * o.baggageHoldX[1]
    min_payload_moment = min_seat_moment + aft_hold_moment + fwd_bags_max * hold_lever
    max_payload_moment = max_seat_moment + aft_hold_moment + fwd_bags_min * hold_lever

    # CG varies monotonically with fuel within either tank segment.
    available = np.minimum(aircraft.wing_capacity + aircraft.center_capacity, sizing_mass - zero_fuel)
    wing_full = np.minimum(available, aircraft.wing_capacity)
    fuel = np.stack((np.zeros_like(available), wing_full, available))
    fuel_moment = np.minimum(fuel, aircraft.wing_capacity) * o.wingTankX
    fuel_moment += np.maximum(0, fuel - aircraft.wing_capacity) * o.centerTankX
    common = empty_moment + fuel_moment
    mass = zero_fuel + fuel
    fwd = (common + min_payload_moment) / mass
    aft = (common + max_payload_moment) / mass
    i, j = np.unravel_index(fwd.argmin(), fwd.shape)
    k, l = np.unravel_index(aft.argmax(), aft.shape)
    return {"forward_cg_x_m": float(fwd[i, j]), "aft_cg_x_m": float(aft[k, l]),
            "forward_cg_passengers": int(j), "aft_cg_passengers": int(l),
            "forward_cg_fuel_kg": float(fuel[i, j]), "aft_cg_fuel_kg": float(fuel[k, l])}


def ground_checks(d, bounds, ride, rigid_pitch, compressed_pitch, *, cg_height_m=None):
    fwd, aft = bounds["forward_cg_x_m"], bounds["aft_cg_x_m"]
    wheelbase = d.mainGearX - d.noseGearX
    cg_height = BASE_CG_HEIGHT_RANGE_M[1] + ride if cg_height_m is None else cg_height_m
    aft_arm = d.mainGearX - aft
    forward_load = 100 * (d.mainGearX - fwd) / wheelbase
    aft_load = 100 * aft_arm / wheelbase
    tipback = degrees(atan2(aft_arm, cg_height))
    compressed_tipback = degrees(atan2(aft_arm, cg_height - COMPRESSION_M))
    tipback_gap = min(tipback - rigid_pitch, compressed_tipback - compressed_pitch)
    tread = (d.mainGearTrack + d.mainTireSpacing) / 2
    support_distance = tread * (fwd - d.noseGearX) / hypot(wheelbase, tread)
    overturn = degrees(atan2(cg_height, support_distance))
    return {"forward_nose_load_pct": forward_load, "aft_nose_load_pct": aft_load,
            "tipback_deg": tipback, "tipback_over_contact_deg": tipback_gap, "overturn_deg": overturn,
            "nose_load_pass": NOSE_LOAD_GUIDELINE[0] <= aft_load <= forward_load <= NOSE_LOAD_GUIDELINE[1],
            "tipback_pass": tipback >= PITCH_GUIDELINE_DEG and tipback_gap > 0,
            "overturn_pass": overturn <= OVERTURN_MAX_DEG}
