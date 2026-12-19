"""Project 3 SI mass and longitudinal CG model using Raymer §15.3.2."""

import argparse
import csv
import hashlib
import json
from dataclasses import asdict, dataclass, replace
from math import cos, inf, isfinite, pi, radians, tan
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace


LB_PER_KG = 1 / 0.45359237
FT_PER_M = 1 / 0.3048
DEFAULT_CSM = Path(__file__).resolve().parents[1] / "geometry" / "transport.csm"


@dataclass(frozen=True)
class Assumptions:
    mtow_kg: float = 81_000
    mlw_kg: float = 69_000
    mzfw_kg: float = 65_000
    usable_fuel_kg: float = 21_000
    center_tank_fraction: float = 0.20
    fuel_density_kg_m3: float = 800
    ultimate_flight_load: float = 3.75
    ultimate_landing_load: float = 4.50
    landing_stall_kt: float = 112
    engine_kg_each: float = 2_990
    apu_uninstalled_kg: float = 250
    avionics_uninstalled_kg: float = 500
    electrical_kva: float = 60
    passengers_kg_each: float = 104.8
    checked_bags_kg_each: float = 18
    forward_hold_kg: float = 1_800
    aft_hold_kg: float = 1_800
    crew_kg_each: float = 95
    premium_seat_kg: float = 22
    economy_seat_kg: float = 13
    service_kg: float = 500
    unusable_fuel_kg: float = 100
    wing_controls_fraction: float = 0.20
    elevator_fraction: float = 0.28
    rudder_fraction: float = 0.32
    pressure_volume_factor: float = 0.90

    def __post_init__(self):
        for name, value in asdict(self).items():
            if not isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be finite and positive")
        for name in ("center_tank_fraction", "wing_controls_fraction",
                     "elevator_fraction", "rudder_fraction", "pressure_volume_factor"):
            if getattr(self, name) > 1:
                raise ValueError(f"{name} cannot exceed 1")
        if not self.mzfw_kg <= self.mlw_kg <= self.mtow_kg:
            raise ValueError("Mass limits must satisfy MZFW ≤ MLW ≤ MTOW")
        if self.checked_bags_kg_each > self.passengers_kg_each:
            raise ValueError("Checked bags cannot exceed total mass per passenger")


@dataclass(frozen=True)
class MassItem:
    name: str
    group: str
    mass_kg: float
    x_m: float
    source: str

    @property
    def moment_kg_m(self):
        return self.mass_kg * self.x_m


@dataclass(frozen=True)
class Geometry:
    design: SimpleNamespace
    outputs: SimpleNamespace
    areas_m2: dict
    centroids_x_m: dict
    nacelle_width_m: float
    tail_fuselage_width_m: float
    premium_seat_x_m: tuple
    economy_seat_x_m: tuple


def read_geometry(csm_path=DEFAULT_CSM, *, design_overrides=None, inspect_exterior=None):
    """Read the working CSM through pyCAPS. Keep only numeric data after close."""
    import numpy as np
    import pyCAPS
    from pyEGADS import egads

    with TemporaryDirectory(prefix="project3-weights-") as scratch:
        problem = pyCAPS.Problem(str(Path(scratch) / "transport"),
                                capsFile=str(Path(csm_path).resolve()), outLevel=0)
        try:
            geometry = problem.geometry
            if design_overrides:
                for name, value in design_overrides.items():
                    geometry.despmtr[name].value = value
            for flag in ("showCabin", "showBaggage", "showFuelTanks", "showExtendedGear", "showGearBays"):
                geometry.cfgpmtr[flag].value = 0
            bodies, units = geometry.bodies()
            if str(units) != "m":
                raise ValueError(f"Expected the transport CSM in meters, got {units}")
            d = SimpleNamespace(**{key: geometry.despmtr[key].value for key in geometry.despmtr.keys()})
            o = SimpleNamespace(**{key: geometry.outpmtr[key].value for key in geometry.outpmtr.keys()})
            groups = {}
            for body in bodies.values():
                groups.setdefault(body.attributeRet("_name"), []).append(body)
            expected = {"Fuselage": 1, "Wing": 2, "HorizontalTail": 2,
                        "VerticalTail": 1, "Nacelle": 2, "Pylon": 2}
            for name, count in expected.items():
                if len(groups.get(name, ())) != count:
                    raise ValueError(f"Expected {count} ESP bodies tagged {name}")
            if inspect_exterior is not None:
                inspect_exterior(d, o, groups)
            areas = {}
            centroids = {}
            for name in expected:
                props = [body.getMassProperties() for body in groups[name]]
                areas[name] = sum(p[1] for p in props)
                centroids[name] = sum(p[0] * p[2][0] for p in props) / sum(p[0] for p in props)

            # On the flow-through cowl, exterior normals point away from the
            # duct centerline and the inner wall normals point toward it.
            areas["Nacelle"] = 0.0
            for body in groups["Nacelle"]:
                _, center_y, center_z = body.getMassProperties()[2]
                outer_area = 0.0
                for face in body.getBodyTopos(egads.FACE):
                    (u_min, u_max, v_min, v_max), _ = face.getRange()
                    (_, y, z), (du, dv), _ = face.evaluate(
                        ((u_min + u_max) / 2, (v_min + v_max) / 2)
                    )
                    orientation = face.getTopology()[1]
                    radial = (0, y - center_y, z - center_z)
                    if np.dot(orientation * np.cross(du, dv), radial) > 0:
                        outer_area += face.getMassProperties()[1]
                if outer_area <= 0:
                    raise ValueError("No outward-facing skin found on the ESP nacelle")
                areas["Nacelle"] += outer_area
            nacelle_width = max(body.getBoundingBox()[1][1] - body.getBoundingBox()[0][1]
                                for body in groups["Nacelle"])
            fuselage = groups["Fuselage"][0]
            x, z = d.horizontalRootX, d.horizontalRootZ
            low, high = 0.0, d.fuselageDiameter
            if not fuselage.inTopology((x, low, z)):
                raise ValueError("Horizontal tail root must intersect the fuselage")
            for _ in range(32):
                mid = (low + high) / 2
                if fuselage.inTopology((x, mid, z)):
                    low = mid
                else:
                    high = mid
            tail_width = 2 * low
        finally:
            problem.close()

    premium = tuple(d.premiumFirstRowX + row * d.premiumPitch + d.rowSeatDepth / 2
                    for row in range(int(d.premiumRows)) for _ in range(int(d.premiumSeatsPerRow)))
    economy = []
    for row in range(int(d.economyRows) + 1):
        seats = d.economySeatsPerRow if row < d.economyRows else d.economyPartialRowSeats
        gap = d.exitPitchIncrement if row >= d.exitGapAfterRow else 0
        x = d.economyFirstRowX + row * d.economyPitch + gap + d.rowSeatDepth / 2
        economy.extend([x] * int(seats))
    return Geometry(d, o, areas, centroids, nacelle_width, tail_width, premium, tuple(economy))


def estimate_empty(geometry, a=Assumptions()):
    """Return basic-empty and operating items for a candidate dry aircraft."""
    d, o = geometry.design, geometry.outputs
    x = geometry.centroids_x_m
    n_engines, n_crew = 2, 6
    passengers = len(geometry.premium_seat_x_m) + len(geometry.economy_seat_x_m)
    # These conversions are local to the empirical correlations.
    ft, lb = FT_PER_M, LB_PER_KG
    wdg, wl = a.mtow_kg * lb, a.mlw_kg * lb
    nz, nl = a.ultimate_flight_load, a.ultimate_landing_load
    span, length = d.wingSpan * ft, d.fuselageLength * ft
    sw, sht, svt = (area * ft**2 for area in (d.wingArea, d.horizontalArea, d.verticalArea))
    sf = geometry.areas_m2["Fuselage"] * ft**2
    sn = geometry.areas_m2["Nacelle"] / n_engines * ft**2
    structural_length = (d.structuralEnd - d.structuralStart) * ft
    horizontal_arm = (o.horizontalQuarterX - o.wingQuarterX) * ft
    vertical_arm = (o.verticalQuarterX - o.wingQuarterX) * ft
    if min(horizontal_arm, vertical_arm, structural_length) <= 0:
        raise ValueError("Transport correlations require positive structural length and aft tail arms")
    wing_ar = d.wingSpan**2 / d.wingArea
    vertical_ar = d.verticalSpan**2 / d.verticalArea
    wing_taper = d.tipChord / d.rootChord
    horizontal_span = (d.horizontalArea * d.horizontalAR)**0.5 * ft
    sweep = radians(d.wingSweep)
    taper_sweep = 0.75 * (1 + 2 * wing_taper) / (1 + wing_taper) * span / structural_length * tan(sweep)
    wing_controls = sw * a.wing_controls_fraction
    elevator = sht * a.elevator_fraction
    control_area = wing_controls + elevator + svt * a.rudder_fraction
    yaw_inertia = wdg * vertical_arm**2
    # Use the tank-system volume, including trapped/unusable fuel.
    tank_gal = (a.usable_fuel_kg + a.unusable_fuel_kg) / a.fuel_density_kg_m3 / 0.003785411784
    engine_lb, avionics_lb = a.engine_kg_each * lb, a.avionics_uninstalled_kg * lb
    engine_and_contents = 2.331 * engine_lb**0.901 * 1.18
    routing_length = ((d.nacelleX - d.cockpitX)**2 + d.nacelleY**2)**0.5 * ft
    pressure_volume = (a.pressure_volume_factor * pi * (d.fuselageDiameter / 2)**2
                       * (d.pressurizedEnd - d.pressurizedStart) * ft**3)
    cabin_x = (d.premiumFirstRowX + geometry.economy_seat_x_m[-1]) / 2
    mid_hold_x = sum(o.baggageHoldX) / len(o.baggageHoldX)
    components = []

    def raymer(name, pounds, station, equation):
        components.append(MassItem(name, "Basic empty", pounds / lb, station, f"Raymer {equation}"))

    raymer("Wing", 0.0051 * (wdg * nz)**0.557 * sw**0.649 * wing_ar**0.5
           * d.rootThickness**-0.4 * (1 + wing_taper)**0.1 / cos(sweep) * wing_controls**0.1,
           x["Wing"], "15.25")
    raymer("Horizontal tail", 0.0379 * 1.143
           * (1 + geometry.tail_fuselage_width_m * ft / horizontal_span)**-0.25
           * wdg**0.639 * nz**0.10 * sht**0.75 * (0.3 * horizontal_arm)**0.704
           / (horizontal_arm * cos(radians(d.horizontalSweep))) * d.horizontalAR**0.166
           * (1 + elevator / sht)**0.1, x["HorizontalTail"], "15.26")
    raymer("Vertical tail", 0.0026 * wdg**0.556 * nz**0.536
           * vertical_arm**(-0.5 + 0.875) * svt**0.5 / cos(radians(d.verticalSweep))
           * vertical_ar**0.35 * d.verticalRootThickness**-0.5, x["VerticalTail"], "15.27")
    raymer("Fuselage", 0.3280 * 1.12 * (wdg * nz)**0.5 * structural_length**0.25
           * sf**0.302 * (1 + taper_sweep)**0.04 * (structural_length / (d.fuselageDiameter * ft))**0.10,
           x["Fuselage"], "15.28")
    raymer("Main landing gear", 0.0106 * wl**0.888 * nl**0.25 * (d.mainGearLength * ft * 12)**0.4
           * 4**0.321 * 2**-0.5 * a.landing_stall_kt**0.1, d.mainGearX, "15.29")
    raymer("Nose landing gear", 0.032 * wl**0.646 * nl**0.2 * (d.noseGearLength * ft * 12)**0.5
           * 2**0.45, d.noseGearX, "15.30")
    raymer("Nacelles and pylons", 0.6724 * 1.017 * (d.nacelleLength * ft)**0.10
           * (geometry.nacelle_width_m * ft)**0.294 * nz**0.119 * engine_and_contents**0.611
           * n_engines**0.984 * sn**0.224, (x["Nacelle"] + x["Pylon"]) / 2, "15.31")
    raymer("Engine controls", 5 * n_engines + 0.80 * n_engines * routing_length,
           (d.cockpitX + x["Nacelle"]) / 2, "15.32")
    raymer("Fuel system", 2.405 * tank_gal**0.606 / 2 * 3**0.5, o.centerTankX, "15.34")
    raymer("Flight controls", 145.9 * 7**0.554 * control_area**0.20 * (yaw_inertia * 1e-6)**0.07,
           o.wingQuarterX, "15.35")
    raymer("Installed APU", 2.2 * a.apu_uninstalled_kg * lb, d.apuX, "15.36")
    raymer("Instruments", 4.509 * n_crew**0.541 * n_engines * (length + span)**0.5,
           d.cockpitX, "15.37")
    raymer("Hydraulics", 0.2673 * 7 * (length + span)**0.937, o.centerTankX, "15.38")
    raymer("Electrical", 7.291 * a.electrical_kva**0.782 * routing_length**0.346 * n_engines**0.10,
           (d.cockpitX + x["Nacelle"]) / 2, "15.39")
    raymer("Avionics", 1.73 * avionics_lb**0.983, d.cockpitX, "15.40")
    cargo_allowance_lb = (a.forward_hold_kg + a.aft_hold_kg) * lb
    raymer("Furnishings excluding seats", 0.0577 * n_crew**0.1 * cargo_allowance_lb**0.393 * sf**0.75,
           cabin_x, "15.41")
    raymer("Air conditioning", 62.36 * (passengers + n_crew)**0.25
           * (pressure_volume / 1000)**0.604 * avionics_lb**0.10, cabin_x, "15.42")
    raymer("Anti-ice", 0.002 * wdg, x["Wing"], "15.43")
    raymer("Handling gear", 3.0e-4 * wdg, mid_hold_x, "15.44")

    components.append(MassItem("Basic engines including fluids", "Basic empty",
                               a.engine_kg_each * n_engines, o.engineCGX, "EASA.E.110 p. 7"))
    for label, stations, mass in (
        ("Premium seats", geometry.premium_seat_x_m, a.premium_seat_kg),
        ("Economy seats", geometry.economy_seat_x_m, a.economy_seat_kg),
    ):
        if stations:
            components.append(MassItem(label, "Basic empty", len(stations) * mass,
                                       sum(stations) / len(stations), "Seat allowance"))
    components.extend((
        MassItem("Unusable fuel", "Basic empty", a.unusable_fuel_kg, o.wingTankX, "Allowance"),
        MassItem("Flight crew and bags", "Operating", 2 * a.crew_kg_each, d.cockpitX, "Allowance"),
        MassItem("Forward cabin crew and bags", "Operating", 2 * a.crew_kg_each,
                 d.premiumFirstRowX, "Allowance"),
        MassItem("Aft cabin crew and bags", "Operating", 2 * a.crew_kg_each,
                 geometry.economy_seat_x_m[-1], "Allowance"),
        MassItem("Cabin service supplies", "Operating", a.service_kg, cabin_x, "Allowance"),
    ))
    return components


def loading_envelope(geometry, components, a=Assumptions()):
    """At each sampled gross mass, bound CG over feasible passenger counts."""
    d, o = geometry.design, geometry.outputs
    oew = sum(item.mass_kg for item in components)
    empty_moment = sum(item.moment_kg_m for item in components)
    seats = sorted(geometry.premium_seat_x_m + geometry.economy_seat_x_m)
    baggage_limit = a.forward_hold_kg + a.aft_hold_kg
    if len(seats) * a.checked_bags_kg_each > baggage_limit:
        raise ValueError("Allocated baggage mass exceeds hold allowances at full occupancy")
    if oew > a.mzfw_kg:
        raise ValueError("Operating empty mass exceeds the assumed maximum zero-fuel mass")

    wing_capacity = a.usable_fuel_kg * (1 - a.center_tank_fraction)
    forward_hold_x, aft_hold_x = o.baggageHoldX
    payload_cases = []
    weights = set()
    for n in range(len(seats) + 1):
        zero_fuel = oew + n * a.passengers_kg_each
        if zero_fuel > a.mzfw_kg:
            break
        bag_mass = n * a.checked_bags_kg_each
        cabin_mass_each = a.passengers_kg_each - a.checked_bags_kg_each
        forward_bags = min(bag_mass, a.forward_hold_kg)
        aft_bags = min(bag_mass, a.aft_hold_kg)
        fwd = (cabin_mass_each * sum(seats[:n]) + forward_bags * forward_hold_x
               + (bag_mass - forward_bags) * aft_hold_x)
        aft = (cabin_mass_each * sum(seats[len(seats) - n:]) + aft_bags * aft_hold_x
               + (bag_mass - aft_bags) * forward_hold_x)
        payload_cases.append((zero_fuel, fwd, aft))
        # Include start, tank transition, and end of every payload case.
        weights.update(min(a.mtow_kg, zero_fuel + fuel)
                       for fuel in (0, wing_capacity, a.usable_fuel_kg))
    max_weight = min(a.mtow_kg, payload_cases[-1][0] + a.usable_fuel_kg)
    weights.update(range(int(oew) + 1, int(max_weight), 100))
    if oew <= a.mlw_kg <= max_weight:
        weights.add(a.mlw_kg)

    mac_le = o.wingQuarterX - o.wingMeanChord / 4
    rows = []
    for mass in sorted(weights):
        minimum, maximum = inf, -inf
        for n, (zero_fuel, fwd, aft) in enumerate(payload_cases):
            fuel = mass - zero_fuel
            if fuel < -1e-7 or fuel > a.usable_fuel_kg + 1e-7:
                continue
            wing_fuel = min(max(fuel, 0), wing_capacity)
            center_fuel = max(0, fuel - wing_capacity)
            common = empty_moment + wing_fuel * o.wingTankX + center_fuel * o.centerTankX
            x_forward, x_aft = (common + fwd) / mass, (common + aft) / mass
            if x_forward < minimum:
                minimum, min_count = x_forward, n
            if x_aft > maximum:
                maximum, max_count = x_aft, n
        if minimum < inf:
            rows.append({
                "mass_kg": mass,
                "forward_cg_x_m": minimum,
                "aft_cg_x_m": maximum,
                "forward_cg_pct_mac": 100 * (minimum - mac_le) / o.wingMeanChord,
                "aft_cg_pct_mac": 100 * (maximum - mac_le) / o.wingMeanChord,
                "passengers_forward_bound": min_count,
                "passengers_aft_bound": max_count,
                "within_landing_mass_limit": mass <= a.mlw_kg,
            })
    return rows


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: round(value, 6) if isinstance(value, float) else value
                             for key, value in row.items()})


def plot_envelope(path, rows, assumptions):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    mass = [row["mass_kg"] / 1000 for row in rows]
    fig, ax = plt.subplots(figsize=(7.5, 4.8), layout="constrained")
    ax.fill_betweenx(mass, [row["forward_cg_pct_mac"] for row in rows],
                     [row["aft_cg_pct_mac"] for row in rows], color="#5c879c", alpha=0.7,
                     label="Calculated loading envelope")
    ax.axhline(assumptions.mlw_kg / 1000, color="#875f48", linestyle="--", label="Assumed MLW")
    ax.set(xlabel="Longitudinal CG (% MAC)", ylabel="Aircraft mass (t)",
           title="Preliminary loading envelope")
    ax.grid(alpha=0.23)
    ax.legend(loc="best")
    fig.savefig(path, dpi=170)
    plt.close(fig)


def plot_component_weights(path, components):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    named_groups = {
        "Fuselage": ("Fuselage",),
        "Wing": ("Wing",),
        "Propulsion and APU": ("Basic engines including fluids", "Nacelles and pylons",
                               "Engine controls", "Installed APU"),
        "Landing gear": ("Main landing gear", "Nose landing gear"),
        "Seats and furnishings": ("Premium seats", "Economy seats", "Furnishings excluding seats"),
        "Empennage": ("Horizontal tail", "Vertical tail"),
    }
    category_by_name = {name: group for group, names in named_groups.items() for name in names}
    totals = dict.fromkeys((*named_groups, "Aircraft systems and other", "Crew and supplies"), 0.0)
    for item in components:
        category = ("Crew and supplies" if item.group == "Operating"
                    else category_by_name.get(item.name, "Aircraft systems and other"))
        totals[category] += item.mass_kg

    total_mass = sum(totals.values())
    ordered = sorted(totals, key=totals.get, reverse=True)
    colors = ["#1c4c66", "#3b827e", "#76a9c3", "#b78145",
              "#725995", "#c898a9", "#718052", "#9daeb6"]
    fig, ax = plt.subplots(figsize=(9, 5.4), layout="constrained")
    fig.suptitle("Operating empty weight by component", fontsize=16)
    slices, _ = ax.pie([totals[group] for group in ordered], colors=colors,
                       startangle=90, counterclock=False,
                       wedgeprops={"edgecolor": "white", "linewidth": 1.2})
    labels = [f"{group}   {totals[group] / 1000:.2f} t  ({100 * totals[group] / total_mass:.1f}%)"
              for group in ordered]
    ax.legend(slices, labels, loc="center left", bbox_to_anchor=(1, 0.5),
              title=f"Operating empty mass · {total_mass / 1000:.2f} t",
              frameon=False, labelspacing=1.05)
    fig.savefig(path, dpi=180, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csm", type=Path, default=DEFAULT_CSM)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    for flag in ("mtow", "mlw", "mzfw", "usable-fuel"):
        parser.add_argument(f"--{flag}-kg", type=float)
    args = parser.parse_args()
    overrides = {key: getattr(args, key) for key in ("mtow_kg", "mlw_kg", "mzfw_kg", "usable_fuel_kg")
                 if getattr(args, key) is not None}
    assumptions = replace(Assumptions(), **overrides)
    geometry = read_geometry(args.csm)
    components = estimate_empty(geometry, assumptions)
    envelope = loading_envelope(geometry, components, assumptions)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "weight_statement.csv",
              [dict(asdict(item), moment_kg_m=item.moment_kg_m) for item in components])
    write_csv(args.output_dir / "cg_envelope.csv", envelope)
    plot_envelope(args.output_dir / "cg_envelope.png", envelope, assumptions)
    plot_component_weights(args.output_dir / "component_weights.png", components)
    source = args.csm.resolve()
    provenance = {
        "csm": str(source.relative_to(DEFAULT_CSM.parents[1]))
        if source.is_relative_to(DEFAULT_CSM.parents[1]) else str(source),
        "csm_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "assumptions": asdict(assumptions),
        "aircraft_geometry": {
            "wing_area_m2": geometry.design.wingArea,
            "wing_span_m": geometry.design.wingSpan,
            "wing_mac_m": geometry.outputs.wingMeanChord,
            "wing_quarter_chord_x_m": geometry.outputs.wingQuarterX,
            "wing_tank_x_m": geometry.outputs.wingTankX,
            "center_tank_x_m": geometry.outputs.centerTankX,
            "gross_wing_tank_volume_m3": geometry.outputs.grossWingTankVolume,
            "gross_center_tank_volume_m3": geometry.outputs.grossCenterTankVolume,
            "baggage_hold_volumes_m3": geometry.outputs.baggageHoldVolume,
            "fuselage_wetted_area_m2": geometry.areas_m2["Fuselage"],
            "nacelle_wetted_area_each_m2": geometry.areas_m2["Nacelle"] / 2,
            "engine_cg_x_m": geometry.outputs.engineCGX,
            "premium_seats": len(geometry.premium_seat_x_m),
            "economy_seats": len(geometry.economy_seat_x_m),
        },
    }
    (args.output_dir / "inputs.json").write_text(json.dumps(provenance, indent=2) + "\n")
    empty = sum(item.mass_kg for item in components if item.group == "Basic empty")
    oew = sum(item.mass_kg for item in components)
    pax = len(geometry.premium_seat_x_m) + len(geometry.economy_seat_x_m)
    zero_fuel = oew + pax * assumptions.passengers_kg_each
    raw_fuel_margin = min(assumptions.usable_fuel_kg, assumptions.mtow_kg - zero_fuel)
    fwd = min(envelope, key=lambda row: row["forward_cg_pct_mac"])
    aft = max(envelope, key=lambda row: row["aft_cg_pct_mac"])
    print(f"Basic empty {empty:,.0f} kg | Operating empty {oew:,.0f} kg")
    print(f"Full passenger zero-fuel mass ({pax} passengers): {zero_fuel:,.0f} kg")
    if zero_fuel <= assumptions.mzfw_kg and raw_fuel_margin >= 0:
        print(f"Usable fuel allowed at full passenger payload: {raw_fuel_margin:,.0f} kg")
    else:
        print("Full passenger payload exceeds a provisional structural mass limit")
    gross_tank_fuel = ((geometry.outputs.grossWingTankVolume + geometry.outputs.grossCenterTankVolume)
                       * assumptions.fuel_density_kg_m3)
    if gross_tank_fuel < assumptions.usable_fuel_kg + assumptions.unusable_fuel_kg:
        print(f"Tank packaging shortfall: {gross_tank_fuel:,.0f} kg gross CAD ceiling "
              f"versus {assumptions.usable_fuel_kg:,.0f} kg assumed usable fuel")
    print(f"Loading CG bounds: {fwd['forward_cg_pct_mac']:.1f} to {aft['aft_cg_pct_mac']:.1f}% MAC")
    print(f"Outputs in {args.output_dir}")


if __name__ == "__main__":
    main()
