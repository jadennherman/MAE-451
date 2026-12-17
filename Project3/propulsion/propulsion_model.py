"""Conceptual installed thrust and fuel flow for a LEAP-1A26-class twinjet."""

import argparse
import hashlib
import json
from bisect import bisect_right
from dataclasses import asdict, dataclass
from math import isfinite, sqrt
from pathlib import Path

from Project3.aerodynamics.aero_model import (
    DEFAULT_CSM, FT, G0, CleanAero, read_geometry, standard_atmosphere, write_csv,
)


@dataclass(frozen=True)
class EngineAssumptions:
    takeoff_static_thrust_n: float = 120_640
    continuous_static_thrust_n: float = 118_680
    # Mattingly's conceptual high-bypass temperature break.
    temperature_break_ratio: float = 1.035
    # ICAO LTO thrust fractions and averaged LEAP-1A26/26E1 fuel flows (kg/s).
    lto_thrust_fractions: tuple = (0.07, 0.30, 0.85, 1.00)
    lto_fuel_flow_kg_s: tuple = (0.090, 0.2433333333, 0.7083333333, 0.859)
    # FAST Table 12, kg/(kN s m), used with a normalized Mach correction.
    altitude_fuel_coefficient: float = 6.8249e-7
    fuel_correction_reference_mach: float = 0.78

    def __post_init__(self):
        if not 0 < self.continuous_static_thrust_n <= self.takeoff_static_thrust_n:
            raise ValueError("Static thrust ratings must be positive with continuous ≤ takeoff")
        if not isfinite(self.takeoff_static_thrust_n):
            raise ValueError("Takeoff thrust must be finite")
        if not isfinite(self.temperature_break_ratio) or self.temperature_break_ratio < 1:
            raise ValueError("Temperature break must be finite and at least 1")
        x, y = self.lto_thrust_fractions, self.lto_fuel_flow_kg_s
        if (len(x) != len(y) or len(x) < 2 or x[-1] != 1 or x[0] <= 0 or y[0] <= 0
                or not all(isfinite(v) for v in (*x, *y))
                or any(b <= a for a, b in zip(x, x[1:])) or any(b < a for a, b in zip(y, y[1:]))):
            raise ValueError("LTO inputs must give increasing thrust fractions and nondecreasing fuel flow")
        if not 0 <= self.fuel_correction_reference_mach < 0.9:
            raise ValueError("Fuel correction reference Mach must be between 0 and 0.9")
        if not isfinite(self.altitude_fuel_coefficient) or self.altitude_fuel_coefficient < 0:
            raise ValueError("Altitude fuel coefficient must be finite and nonnegative")


@dataclass(frozen=True)
class EnginePoint:
    mach: float
    altitude_m: float
    delta_isa_k: float
    rating: str
    operating_engines: int
    thrust_command: float
    lapse: float
    thrust_n: float
    fuel_flow_kg_s: float

    @property
    def fuel_flow_kg_h(self):
        return 3600 * self.fuel_flow_kg_s

    @property
    def tsfc_kg_per_kn_s(self):
        return 1000 * self.fuel_flow_kg_s / self.thrust_n if self.thrust_n > 0 else None

    @property
    def tsfc_lb_per_lbf_h(self):
        return G0 * self.fuel_flow_kg_h / self.thrust_n if self.thrust_n > 0 else None


@dataclass(frozen=True)
class ThrustMatch:
    demand_n: float
    idle_n: float
    maximum_n: float
    status: str
    point: EnginePoint

    @property
    def margin_n(self):
        return self.maximum_n - self.demand_n


class Turbofan:
    """Steady operating points. Command 0 is running idle and 1 is the selected rating."""

    def __init__(self, assumptions=EngineAssumptions()):
        self.a = assumptions

    def thrust_lapse(self, mach, altitude_m, delta_isa_k=0.0):
        """Mattingly Eq. 2.53 at pressure altitude, on the selected static rating."""
        if not isfinite(mach) or not 0 <= mach < 0.9:
            raise ValueError("High-bypass lapse model requires 0 ≤ Mach < 0.9")
        pressure, density, _, _ = standard_atmosphere(altitude_m)
        temperature = pressure / (density * 287.05287) + delta_isa_k
        if not isfinite(temperature) or temperature <= 0:
            raise ValueError("Ambient temperature must be finite and positive")
        ram = 1 + 0.2 * mach**2
        theta_total = temperature / 288.15 * ram
        delta_total = pressure / 101_325 * ram**3.5
        hot = max(0, theta_total - self.a.temperature_break_ratio)
        lapse = delta_total * (1 - 0.49 * sqrt(mach) - 3 * hot / (1.5 + mach))
        if lapse <= 0:
            raise ValueError("Condition is outside the positive-thrust range of the lapse correlation")
        return lapse

    def _thrust_bounds(self, mach, altitude_m, rating, operating_engines, delta_isa_k):
        if type(operating_engines) is not int or not 0 <= operating_engines <= 2:
            raise ValueError("Operating engine count must be 0, 1, or 2")
        ratings = {"takeoff": self.a.takeoff_static_thrust_n,
                   "continuous": self.a.continuous_static_thrust_n}
        if rating not in ratings:
            raise ValueError("Rating must be 'takeoff' or 'continuous'")
        lapse = self.thrust_lapse(mach, altitude_m, delta_isa_k)
        static_idle = self.a.lto_thrust_fractions[0] * self.a.takeoff_static_thrust_n
        if static_idle >= ratings[rating]:
            raise ValueError("Selected thrust rating must exceed running idle")
        scale = lapse * operating_engines
        return static_idle * scale, ratings[rating] * scale, lapse

    def _fuel_flow(self, engine_thrust_n, mach, altitude_m):
        # Use a monotone LTO interpolation. The origin only extends the
        # equivalent-static-thrust table below the measured idle point.
        fraction = min(engine_thrust_n / self.a.takeoff_static_thrust_n, 1)
        thrusts = (0, *self.a.lto_thrust_fractions)
        flows = (0, *self.a.lto_fuel_flow_kg_s)
        upper = min(bisect_right(thrusts, fraction), len(thrusts) - 1)
        lower = upper - 1
        proportion = (fraction - thrusts[lower]) / (thrusts[upper] - thrusts[lower])
        static_flow = flows[lower] + proportion * (flows[upper] - flows[lower])
        # FAST-style altitude increment with a cruise-normalized Mach shape.
        speed_factor = ((0.45 + 0.54 * mach)
                        / (0.45 + 0.54 * self.a.fuel_correction_reference_mach))
        altitude_flow = self.a.altitude_fuel_coefficient * (engine_thrust_n / 1000) * altitude_m
        return static_flow + altitude_flow * speed_factor

    def _operating_point(self, mach, altitude_m, command, rating, count, delta_isa_k, bounds):
        idle, maximum, lapse = bounds
        thrust = idle + command * (maximum - idle)
        flow = count * self._fuel_flow(thrust / count, mach, altitude_m) if count else 0.0
        return EnginePoint(mach, altitude_m, delta_isa_k, rating, count, command, lapse, thrust, flow)

    def at_command(self, mach, altitude_m, command, *, rating="continuous",
                   operating_engines=2, delta_isa_k=0.0):
        """Evaluate a command normalized over installed idle-to-rated thrust."""
        if not isfinite(command) or not 0 <= command <= 1:
            raise ValueError("Normalized thrust command must be between 0 and 1")
        bounds = self._thrust_bounds(mach, altitude_m, rating, operating_engines, delta_isa_k)
        return self._operating_point(mach, altitude_m, command, rating, operating_engines,
                                     delta_isa_k, bounds)

    def match_thrust(self, mach, altitude_m, demand_n, *, rating="continuous",
                     operating_engines=2, delta_isa_k=0.0):
        """Match total installed thrust or explicitly flag a demand outside the range."""
        if not isfinite(demand_n):
            raise ValueError("Thrust demand must be finite")
        bounds = self._thrust_bounds(mach, altitude_m, rating, operating_engines, delta_isa_k)
        idle, maximum, _ = bounds
        if demand_n < idle:
            command, status = 0.0, "below_idle"
        elif demand_n > maximum:
            command, status = 1.0, "above_rating"
        else:
            command, status = (demand_n - idle) / (maximum - idle) if maximum > idle else 0.0, "matched"
        point = self._operating_point(mach, altitude_m, command, rating, operating_engines,
                                      delta_isa_k, bounds)
        return ThrustMatch(demand_n, idle, maximum, status, point)


def cruise_row(aero_point, match, wing_case):
    feasible = match.status == "matched"
    return {
        "wing_case": wing_case,
        "mass_kg": aero_point["mass_kg"],
        "mach": aero_point["mach"],
        "altitude_m": aero_point["altitude_m"],
        "cg_pct_mac": aero_point["cg_pct_mac"],
        "required_thrust_n": match.demand_n,
        "available_idle_thrust_n": match.idle_n,
        "available_continuous_thrust_n": match.maximum_n,
        "thrust_margin_n": match.margin_n,
        "match_status": match.status,
        "thrust_command": match.point.thrust_command if feasible else None,
        "fuel_flow_kg_s": match.point.fuel_flow_kg_s if feasible else None,
        "fuel_flow_kg_h": match.point.fuel_flow_kg_h if feasible else None,
        "tsfc_lb_per_lbf_h": match.point.tsfc_lb_per_lbf_h if feasible else None,
        "within_clean_cl_screen": aero_point["within_clean_cl_screen"],
    }


def plot_engine(path, engine, cruise_mach, cruise_ft):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.ticker import MultipleLocator

    mach_values = [i / 100 for i in range(89)]
    altitudes_kft = [i / 2 for i in range(81)]
    points = [[engine.at_command(mach, altitude * 1000 * FT, 1, rating="continuous")
               for mach in mach_values] for altitude in altitudes_kft]
    thrust_kn = [[point.thrust_n / 1000 for point in row] for row in points]
    tsfc = [[point.tsfc_lb_per_lbf_h for point in row] for row in points]

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5), sharey=True, layout="constrained")
    panels = (
        (thrust_kn, "Twin-engine installed thrust", "Thrust (kN)", "viridis", 25, "%d"),
        (tsfc, "Thrust-specific fuel consumption", "TSFC (lb/(lbf·h))", "cividis", .04, "%.2f"),
    )
    for ax, (values, title, units, cmap, interval, label_format) in zip(axes, panels):
        bands = ax.contourf(mach_values, altitudes_kft, values, levels=24, cmap=cmap)
        lines = ax.contour(mach_values, altitudes_kft, values, locator=MultipleLocator(interval),
                           colors="#172023", linewidths=.65, alpha=.65)
        labels = ax.clabel(lines, fmt=label_format, fontsize=8)
        for label in labels:
            label.set_bbox({"facecolor": "white", "edgecolor": "none", "alpha": .85, "pad": 1.2})
        fig.colorbar(bands, ax=ax, label=units, ticks=MultipleLocator(interval), format=label_format)
        cruise_marker, = ax.plot(cruise_mach, cruise_ft / 1000, marker="D", markersize=5,
                                 markerfacecolor="white", markeredgecolor="#172023",
                                 linestyle="none", zorder=3)
        ax.set(title=title, xlabel="Mach number")
    axes[0].set_ylabel("Pressure altitude (1,000 ft)")
    fig.suptitle("LEAP-1A26-class engines · Maximum continuous rating · ISA")
    fig.legend([cruise_marker], [f"Cruise condition · Mach {cruise_mach:.2f} · {cruise_ft:,.0f} ft"],
               loc="outside lower center", frameon=False, fontsize=9)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_cruise(path, rows, cruise_mach, cruise_ft, mass_kg):
    from matplotlib import pyplot as plt

    fig, ax = plt.subplots(figsize=(7.3, 4.5), layout="constrained")
    for name, color in (("supercritical", "#255574"), ("conventional", "#a46149")):
        case = [r for r in rows if r["wing_case"] == name and r["within_clean_cl_screen"]]
        ax.plot([r["mach"] for r in case], [r["required_thrust_n"] / 1000 for r in case],
                color=color, label=f"Drag demand · {name} wing")
    supercritical = [r for r in rows if r["wing_case"] == "supercritical"]
    ax.plot([r["mach"] for r in supercritical], [r["available_continuous_thrust_n"] / 1000 for r in supercritical],
            color="#468d82", label="Twin-engine continuous thrust")
    ax.axvline(cruise_mach, color="#818992", ls=":", lw=1, label=f"Cruise Mach {cruise_mach:.2f}")
    ax.set(title=f"Cruise thrust match · {mass_kg / 1000:g} t · {cruise_ft:,.0f} ft ISA",
           xlabel="Mach", ylabel="Total aircraft thrust or drag (kN)")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=.22)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csm", type=Path, default=DEFAULT_CSM)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    args = parser.parse_args()
    engine = Turbofan()
    aero = CleanAero(read_geometry(args.csm))
    cruise_mach, cruise_ft, nominal_mass, cg = .78, 35_000, 70_000, 25
    altitude = cruise_ft * FT
    cases = (("supercritical", aero.a.supercritical_korn_factor, (60_000, 70_000, 75_000)),
             ("conventional", aero.a.standard_korn_factor, (70_000,)))
    design_rows = []
    sweep = []
    for name, korn, masses in cases:
        for mass in masses:
            p = aero.level_flight(cruise_mach, altitude, mass, cg, korn)
            match = engine.match_thrust(cruise_mach, altitude, p["drag_n"])
            design_rows.append(cruise_row(p, match, name))
        for i in range(60, 87):
            mach = i / 100
            p = aero.level_flight(mach, altitude, nominal_mass, cg, korn)
            sweep.append(cruise_row(p, engine.match_thrust(mach, altitude, p["drag_n"]), name))

    deck_rows = []
    for altitude_ft in (0, 5_000, 15_000, 25_000, 35_000, 40_000):
        for mach in (0, .1, .2, .3, .4, .5, .6, .7, .75, .78, .82, .86, .88):
            for rating in ("takeoff", "continuous"):
                for command in (0, .25, .5, .75, 1):
                    p = engine.at_command(mach, altitude_ft * FT, command, rating=rating)
                    deck_rows.append({"altitude_ft": altitude_ft, **asdict(p),
                                      "fuel_flow_kg_h": p.fuel_flow_kg_h,
                                      "tsfc_lb_per_lbf_h": p.tsfc_lb_per_lbf_h})
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "engine_deck.csv", deck_rows)
    write_csv(args.output_dir / "cruise_match.csv", design_rows)
    write_csv(args.output_dir / "cruise_sweep.csv", sweep)
    plot_engine(args.output_dir / "engine_performance.png", engine, cruise_mach, cruise_ft)
    plot_cruise(args.output_dir / "cruise_match.png", sweep, cruise_mach, cruise_ft, nominal_mass)
    csm = args.csm.resolve()
    provenance = {
        "csm": str(csm.relative_to(DEFAULT_CSM.parents[1]))
        if csm.is_relative_to(DEFAULT_CSM.parents[1]) else str(csm),
        "csm_sha256": hashlib.sha256(csm.read_bytes()).hexdigest(),
        "cruise_altitude_ft": cruise_ft, "cruise_mach": cruise_mach,
        "cruise_cg_pct_mac": cg, "engine_assumptions": asdict(engine.a),
        "aero_assumptions": asdict(aero.a),
    }
    (args.output_dir / "inputs.json").write_text(json.dumps(provenance, indent=2) + "\n")
    for row in design_rows:
        fuel = row["fuel_flow_kg_h"]
        print(f"{row['mass_kg'] / 1000:g} t {row['wing_case']}: "
              f"{row['required_thrust_n'] / 1000:.1f} kN required, "
              f"{row['available_continuous_thrust_n'] / 1000:.1f} kN available"
              + (f", {fuel:,.0f} kg/h" if fuel is not None else ", exceeds continuous rating"))


if __name__ == "__main__":
    main()
