"""Clean, attached-flow aerodynamics for the Project 3 transport."""

import argparse
import csv
import hashlib
import json
from dataclasses import asdict, dataclass
from math import degrees, exp, isfinite, pi, radians, sqrt, tan
from pathlib import Path

import numpy as np

from Project3.weights.weights_model import DEFAULT_CSM, read_geometry


G0 = 9.80665
FT = 0.3048


@dataclass(frozen=True)
class AeroAssumptions:
    wing_oswald: float = 0.80
    tail_oswald: float = 0.80
    section_lift_efficiency: float = 0.95
    tail_q_ratio: float = 0.90
    wingbody_cm_ac: float = -0.055
    wing_zero_lift_deg: float = -1.5
    max_thickness_chord_fraction: float = 0.30
    standard_korn_factor: float = 0.87
    supercritical_korn_factor: float = 0.95
    wing_interference: float = 1.10
    tail_interference: float = 1.05
    nacelle_interference: float = 1.30
    pylon_interference: float = 1.15
    excrescence_fraction: float = 0.05
    clean_cl_screen: float = 0.90


@dataclass(frozen=True)
class Strips:
    area: np.ndarray
    chord: np.ndarray
    thickness: np.ndarray
    span_fraction: np.ndarray
    thickness_sweep: np.ndarray


def standard_atmosphere(altitude_m):
    """ISA pressure, density, sound speed, and dynamic viscosity in SI."""
    if not isfinite(altitude_m) or not 0 <= altitude_m <= 20_000:
        raise ValueError("ISA supports geopotential altitudes from 0 to 20,000 m")
    gas_constant = 287.05287
    lapse = 0.0065
    tropopause = 11_000
    temperature = 288.15 - lapse * min(altitude_m, tropopause)
    pressure = (101_325 * (temperature / 288.15)**(G0 / (gas_constant * lapse))
                * exp(-G0 * max(0, altitude_m - tropopause) / (gas_constant * temperature)))
    density = pressure / (gas_constant * temperature)
    sound_speed = sqrt(1.4 * gas_constant * temperature)
    viscosity = 1.716e-5 * (temperature / 273.15)**1.5 * 383.55 / (temperature + 110.4)
    return pressure, density, sound_speed, viscosity


def make_strips(stations, chords, thicknesses, exposed_from, copies, quarter_sweep_deg, x_t):
    """Integrate each non-buried straight-taper panel with midpoint strips."""
    stations = np.asarray(stations, dtype=float)
    chords = np.asarray(chords, dtype=float)
    ends = np.r_[exposed_from, stations[stations > exposed_from]]
    if exposed_from < 0 or len(ends) < 2 or min(chords) <= 0:
        raise ValueError("A lifting surface needs positive exposed span and chords")
    boundaries = np.concatenate([np.linspace(y0, y1, 41)[:-1] for y0, y1 in zip(ends, ends[1:])]
                                + [ends[-1:]])
    midpoint = (boundaries[1:] + boundaries[:-1]) / 2
    chord = np.interp(midpoint, stations, chords)
    panel = np.searchsorted(stations, midpoint) - 1
    slopes = np.diff(chords) / np.diff(stations)
    sweep = np.arctan(tan(radians(quarter_sweep_deg)) + (x_t - 0.25) * slopes[panel])
    return Strips(copies * chord * np.diff(boundaries), chord,
                  np.interp(midpoint, stations, thicknesses), midpoint / stations[-1], sweep)


def turbulent_cf(reynolds, mach):
    """Raymer Eq. 12.27 for a smooth turbulent flat plate."""
    return 0.455 / (np.log10(reynolds)**2.58 * (1 + 0.144 * mach**2)**0.65)


def finite_lift_slope(ar, mach, thickness_sweep, efficiency, fuselage_factor):
    """Raymer Eq. 12.6 in radians."""
    return (2 * pi * ar * fuselage_factor
            / (2 + sqrt(4 + (ar / efficiency)**2 * (1 - mach**2 + tan(thickness_sweep)**2))))


def korn_wave(mach, section_cl, thickness, sweep, technology):
    """Lecture L6-11 slide 28. Convert drag-divergence Mach to critical Mach."""
    cosine = np.cos(sweep)
    mdd = technology / cosine - thickness / cosine**2 - np.abs(section_cl) / (10 * cosine**3)
    mcrit = mdd - (0.1 / 80)**(1 / 3)
    return 20 * np.maximum(0.0, mach - mcrit)**4, mcrit, mdd


class CleanAero:
    def __init__(self, geometry, assumptions=AeroAssumptions()):
        self.geometry = geometry
        self.a = assumptions
        d, o = geometry.design, geometry.outputs
        self.area = d.wingArea
        self.mac = o.wingMeanChord
        self.wing_ar = d.wingSpan**2 / self.area
        self.mac_le = o.wingQuarterX - self.mac / 4
        self.tail_arm = o.horizontalQuarterX - o.wingQuarterX
        if self.tail_arm <= 0:
            raise ValueError("The clean trim model requires a conventional aft tail")

        x_t = self.a.max_thickness_chord_fraction
        wing_buried_y = sqrt(max(0, (d.fuselageDiameter / 2)**2 - d.wingRootZ**2))
        self.wing = make_strips(
            (0, d.kinkFraction * d.wingSpan / 2, d.wingSpan / 2),
            (d.rootChord, o.kinkChord, d.tipChord),
            (d.rootThickness, d.kinkThickness, d.tipThickness), wing_buried_y, 2, d.wingSweep, x_t,
        )
        self.horizontal = make_strips(
            (0, sqrt(d.horizontalArea * d.horizontalAR) / 2),
            (o.horizontalRootChord, o.horizontalTipChord),
            (d.horizontalRootThickness, d.horizontalTipThickness),
            geometry.tail_fuselage_width_m / 2, 2, d.horizontalSweep, x_t,
        )
        self.vertical = make_strips(
            (0, d.verticalSpan), (o.verticalRootChord, o.verticalTipChord),
            (d.verticalRootThickness, d.verticalTipThickness),
            max(0, d.fuselageDiameter / 2 - d.verticalRootZ), 1, d.verticalSweep, x_t,
        )
        self.wing_body_factor = min(0.98, self.wing.area.sum() / self.area
                                    * 1.07 * (1 + d.fuselageDiameter / d.wingSpan)**2)
        self.wing_sweep = float(np.average(self.wing.thickness_sweep, weights=self.wing.area))
        self.washout_deg = -d.tipWashout * float(np.average(self.wing.span_fraction, weights=self.wing.area))

    def surface_form_factor(self, thickness, sweep, mach):
        mach_factor = np.maximum(1, 1.34 * mach**0.18 * np.cos(sweep)**0.28)
        return (1 + 0.6 / self.a.max_thickness_chord_fraction * thickness + 100 * thickness**4) * mach_factor

    def parasite(self, mach, unit_reynolds):
        """Component clean parasite CD contributions on the gross wing area."""
        g, a = self.geometry, self.a
        d = g.design
        fineness = d.fuselageLength / d.fuselageDiameter
        fuse_ff = 0.9 + 5 / fineness**1.5 + fineness / 400
        nacelle_ff = 1 + 0.35 * g.nacelle_width_m / d.nacelleLength
        cd = {
            "fuselage": turbulent_cf(unit_reynolds * d.fuselageLength, mach)
            * fuse_ff * g.areas_m2["Fuselage"] / self.area,
            "nacelles": turbulent_cf(unit_reynolds * d.nacelleLength, mach)
            * nacelle_ff * a.nacelle_interference * g.areas_m2["Nacelle"] / self.area,
        }
        for key, body, surface, ref_area, interference in (
            ("wing", "Wing", self.wing, self.area, a.wing_interference),
            ("horizontal_tail", "HorizontalTail", self.horizontal, d.horizontalArea, a.tail_interference),
            ("vertical_tail", "VerticalTail", self.vertical, d.verticalArea, a.tail_interference),
        ):
            # Approximate the exposed CAD wetted area using the local planform area fraction.
            wetted = g.areas_m2[body] * surface.area / ref_area
            ff = self.surface_form_factor(surface.thickness, surface.thickness_sweep, mach)
            cf = turbulent_cf(unit_reynolds * surface.chord, mach)
            cd[key] = float(np.sum(cf * ff * wetted) * interference / self.area)

        # Pylons retain the full small CAD area and use a zero-sweep form factor.
        pylon_chord = (d.pylonLowerChord + d.pylonUpperChord) / 2
        cd["pylons"] = (turbulent_cf(unit_reynolds * pylon_chord, mach)
                        * self.surface_form_factor(d.pylonThickness, 0, mach)
                        * a.pylon_interference * g.areas_m2["Pylon"] / self.area)
        cd["excrescences"] = a.excrescence_fraction * sum(cd.values())
        return cd

    def at_lift(self, mach, altitude_m, cl, cg_pct_mac=25, wing_korn_factor=None,
                *, include_wing_strips=False, flap_delta_cl=0., flap_delta_cm=0.,
                wing_oswald=None, cd0_increment=0.):
        """Evaluate a trimmed point with optional conceptual configuration increments."""
        if not all(isfinite(v) for v in (mach, cl, cg_pct_mac)) or not 0.15 <= mach <= 0.86:
            raise ValueError("Clean model supports finite CL and CG inputs and Mach 0.15–0.86")
        korn = self.a.supercritical_korn_factor if wing_korn_factor is None else wing_korn_factor
        if not isfinite(korn) or not 0.80 <= korn <= 1.0:
            raise ValueError("Wing Korn technology factor must be in the range 0.80–1.0")

        d, o, a = self.geometry.design, self.geometry.outputs, self.a
        pressure, rho, sound, viscosity = standard_atmosphere(altitude_m)
        speed = mach * sound
        q = 0.7 * pressure * mach**2
        cg_x = self.mac_le + cg_pct_mac / 100 * self.mac
        # Positive moments are nose-up; x increases aft.
        cm_ac = a.wingbody_cm_ac + flap_delta_cm
        tail_cl_ref = (cm_ac * self.mac + cl * (cg_x - o.wingQuarterX)) / self.tail_arm
        wing_cl = cl - tail_cl_ref
        tail_scale = a.tail_q_ratio * d.horizontalArea / self.area
        tail_cl = tail_cl_ref / tail_scale
        wing_slope = finite_lift_slope(self.wing_ar, mach, self.wing_sweep,
                                       a.section_lift_efficiency, self.wing_body_factor)
        alpha = a.wing_zero_lift_deg - self.washout_deg + degrees((wing_cl - flap_delta_cl) / wing_slope)

        # Elliptical span loading with a washout perturbation normalized to conserve lift.
        wing = self.wing
        shape = np.sqrt(1 - wing.span_fraction**2) * self.mac / wing.chord
        loading_weight = shape * wing.area
        twist = -radians(d.tipWashout) * wing.span_fraction
        twist -= np.average(twist, weights=loading_weight)
        section_cl = shape * (wing_cl * self.area / loading_weight.sum() + wing_slope * twist)
        wing_wave, mcrit, mdd = korn_wave(mach, section_cl, wing.thickness, wing.thickness_sweep, korn)
        h_wave, _, _ = korn_wave(mach, tail_cl, self.horizontal.thickness,
                                 self.horizontal.thickness_sweep, a.standard_korn_factor)
        v_wave, _, _ = korn_wave(mach, 0, self.vertical.thickness,
                                 self.vertical.thickness_sweep, a.standard_korn_factor)
        cd_wave_wing = float(wing_wave @ wing.area / self.area)
        cd_wave_tail = float((a.tail_q_ratio * (h_wave @ self.horizontal.area)
                              + v_wave @ self.vertical.area) / self.area)
        wing_efficiency = a.wing_oswald if wing_oswald is None else wing_oswald
        cd_induced = cl**2 / (pi * wing_efficiency * self.wing_ar)
        trimmed_induced = (wing_cl**2 / (pi * wing_efficiency * self.wing_ar)
                           + tail_scale * tail_cl**2 / (pi * a.tail_oswald * d.horizontalAR))
        cd_trim = trimmed_induced - cd_induced
        components = self.parasite(mach, rho * speed / viscosity)
        if cd0_increment:
            components["flaps_and_gear"] = cd0_increment
        cd_parasite = sum(components.values())
        cd_wave = cd_wave_wing + cd_wave_tail
        cd = cd_parasite + cd_induced + cd_trim + cd_wave
        result = {
            "mach": mach, "altitude_m": altitude_m, "cg_pct_mac": cg_pct_mac,
            "wing_korn_factor": korn, "speed_m_s": speed, "q_pa": q,
            "alpha_deg": alpha, "cl": cl, "wingbody_cl": wing_cl, "tail_cl_local": tail_cl,
            "tail_lift_n": q * self.area * tail_cl_ref,
            "moment_before_tail_nm": q * self.area * self.tail_arm * tail_cl_ref,
            "wing_lift_slope_per_rad": wing_slope,
            "cd_parasite": cd_parasite, "cd_induced": cd_induced, "cd_trim_induced": cd_trim,
            "cd_wave_wing": cd_wave_wing, "cd_wave_tail": cd_wave_tail, "cd_wave": cd_wave,
            "minimum_wing_section_mcrit": float(mcrit.min()), "minimum_wing_section_mdd": float(mdd.min()),
            "wing_area_above_mdd_fraction": float(wing.area[mach > mdd].sum() / wing.area.sum()),
            "cd": cd, "lift_to_drag": cl / cd, "drag_n": q * self.area * cd,
            "within_clean_cl_screen": 0 <= cl <= a.clean_cl_screen,
            **{f"cd0_{name}": value for name, value in components.items()},
        }
        if include_wing_strips:
            result["wing_strips"] = {
                "span_fraction": wing.span_fraction,
                "chord_m": wing.chord,
                "section_cl": section_cl,
                "section_cd_wave": wing_wave,
                "section_mdd": mdd,
            }
        return result

    def level_flight(self, mach, altitude_m, mass_kg, cg_pct_mac=25, wing_korn_factor=None):
        """Set lift equal to weight and return the drag or along-path thrust demand."""
        if not isfinite(mass_kg) or mass_kg <= 0 or not isfinite(mach) or not 0.15 <= mach <= 0.86:
            raise ValueError("Level flight needs a positive finite mass and Mach 0.15–0.86")
        pressure, _, _, _ = standard_atmosphere(altitude_m)
        cl = mass_kg * G0 / (0.7 * pressure * mach**2 * self.area)
        return {"mass_kg": mass_kg, **self.at_lift(mach, altitude_m, cl, cg_pct_mac, wing_korn_factor)}


def write_csv(path, rows):
    with path.open("w", newline="") as table:
        writer = csv.DictWriter(table, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def plot_sweep(path, rows, altitude_ft, nominal_mass, clean_cl_screen):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (drag_ax, buildup_ax) = plt.subplots(1, 2, figsize=(11.2, 4.7), layout="constrained")
    screened = [row for row in rows if row["within_clean_cl_screen"]]
    masses = sorted({row["mass_kg"] for row in rows})
    for mass, color in zip(masses, ("#468d82", "#255574", "#a46149")):
        series = [r for r in screened if r["mass_kg"] == mass and r["wing_case"] == "supercritical"]
        drag_ax.plot([r["mach"] for r in series], [r["drag_n"] / 1000 for r in series],
                     label=f"{mass / 1000:g} t · supercritical", color=color)
    standard = [r for r in screened if r["wing_case"] == "standard"]
    drag_ax.plot([r["mach"] for r in standard], [r["drag_n"] / 1000 for r in standard],
                 ls="--", color="#444654", label=f"{nominal_mass / 1000:g} t · conventional")
    nominal = [r for r in screened if r["mass_kg"] == nominal_mass and r["wing_case"] == "supercritical"]
    for key, title, color in (
        ("cd_parasite", "Parasite", "#255574"), ("cd_induced", "Untrimmed induced", "#468d82"),
        ("cd_trim_induced", "Trim induced increment", "#a46149"), ("cd_wave", "Wave", "#806293"),
    ):
        buildup_ax.plot([r["mach"] for r in nominal], [10_000 * r[key] for r in nominal],
                        label=title, color=color)
    drag_ax.set(title="Thrust required", ylabel="Drag (kN)")
    buildup_ax.set(title=f"Coefficient buildup · {nominal_mass / 1000:g} t · supercritical",
                  ylabel="Drag coefficient (1 count = 0.0001)")
    for ax in (drag_ax, buildup_ax):
        ax.set_xlabel("Mach")
        ax.axvline(0.78, color="#818992", ls=":", linewidth=1, label="Cruise Mach 0.78")
        ax.grid(alpha=0.20)
        ax.legend(fontsize=8, frameon=False)
    fig.suptitle(f"Clean level flight · {altitude_ft:,.0f} ft ISA")
    fig.supxlabel(f"Each curve holds mass fixed. Points with $C_L$ above {clean_cl_screen:g} are omitted.",
                  fontsize=9)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csm", type=Path, default=DEFAULT_CSM)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "results")
    parser.add_argument("--altitude-ft", type=float, default=35_000)
    parser.add_argument("--cg-pct-mac", type=float, default=25.0)
    args = parser.parse_args()
    model = CleanAero(read_geometry(args.csm))
    altitude = args.altitude_ft * FT
    masses = (60_000, 70_000, 75_000)
    nominal_mass = masses[1]
    cases = (("supercritical", model.a.supercritical_korn_factor, masses),
             ("standard", model.a.standard_korn_factor, (nominal_mass,)))
    rows = [
        {"wing_case": label, **model.level_flight(step / 100, altitude, mass, args.cg_pct_mac, korn)}
        for label, korn, case_masses in cases for mass in case_masses for step in range(60, 87)
    ]
    design = [row for row in rows if row["mach"] == 0.78]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "cruise_sweep.csv", rows)
    write_csv(args.output_dir / "design_point.csv", design)
    plot_sweep(args.output_dir / "cruise_drag.png", rows, args.altitude_ft, nominal_mass,
               model.a.clean_cl_screen)
    from Project3.aerodynamics.diagnostic_plots import plot_diagnostics
    plot_diagnostics(args.output_dir, model, design, altitude, args.altitude_ft, args.cg_pct_mac,
                     nominal_mass)
    csm = args.csm.resolve()
    provenance = {
        "csm": str(csm.relative_to(DEFAULT_CSM.parents[1]))
        if csm.is_relative_to(DEFAULT_CSM.parents[1]) else str(csm),
        "csm_sha256": hashlib.sha256(csm.read_bytes()).hexdigest(),
        "isa_altitude_ft": args.altitude_ft, "cg_pct_mac": args.cg_pct_mac,
        "mass_cases_kg": masses, "gross_wing_area_m2": model.area,
        "exposed_wing_area_m2": float(model.wing.area.sum()), "assumptions": asdict(model.a),
    }
    (args.output_dir / "inputs.json").write_text(json.dumps(provenance, indent=2) + "\n")
    for r in design:
        print(f"{r['mass_kg'] / 1000:g} t {r['wing_case']}: CL {r['cl']:.3f}, "
              f"CD {r['cd']:.4f}, L/D {r['lift_to_drag']:.1f}, drag {r['drag_n'] / 1000:.1f} kN")


if __name__ == "__main__":
    main()
