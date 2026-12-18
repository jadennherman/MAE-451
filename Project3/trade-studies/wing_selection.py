"""Compare landing and tank-volume sensitivity around the selected wing."""

import csv
import hashlib
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from Project3.aerodynamics.aero_model import G0, CleanAero, write_csv
from Project3.propulsion.propulsion_model import Turbofan
from Project3.weights.weights_model import DEFAULT_CSM, Assumptions, read_geometry

from .constraint_analysis import ConstraintModel, FIELDS, HIGH_LIFT
from .fuel_trade import TRADE_REFERENCE_CSM


def read_rows(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def selection_data(folder):
    working = read_geometry()
    archive_hash = hashlib.sha256(TRADE_REFERENCE_CSM.read_bytes()).hexdigest()
    if json.loads((folder / "inputs.json").read_text())["csm_sha256"] != archive_hash:
        raise ValueError("The wing sweep and the archived reference geometry differ")
    baseline = next(row for row in read_rows(folder / "wing_sweep.csv") if row["baseline"] == "True")
    refined = {float(row["wing_area_m2"]): row for row in read_rows(folder / "wing_refinement.csv")}
    weight_assumptions = Assumptions()
    field = FIELDS["sea_level_isa"]
    nominal = HIGH_LIFT["nominal"]
    cl_values = np.round(np.linspace(2.2, 2.8, 31), 3)
    deduction_values = np.round(np.linspace(0, 5, 26), 3)
    choice_rows, landing_rows, tank_rows = [], [], []

    for case in (refined[122.1], refined[123.0], refined[124.0], baseline):
        area = float(case["wing_area_m2"])
        span = float(case["wing_span_m"])
        ar = float(case["aspect_ratio"])
        label = f"{area:g} m² · AR {ar:.2f}"
        if area == 124:
            geometry = working
            assert np.isclose(geometry.design.wingArea, area) and np.isclose(geometry.design.wingSpan, span)
            label += " · selected"
        elif area == 126:
            geometry = read_geometry(TRADE_REFERENCE_CSM)
            label += " · prior"
        else:
            geometry = read_geometry(TRADE_REFERENCE_CSM, design_overrides={
                "wingArea": area, "wingSpan": span, "rootChord": float(case["root_chord_m"]),
                "tipChord": float(case["tip_chord_m"]),
                "tankChordFraction": float(case["center_tank_chord_fraction"]),
            })

        model = ConstraintModel(CleanAero(geometry), Turbofan())
        landing_ws = model.landing_mass_kg * G0 / geometry.design.wingArea

        def landing(cl_max):
            return model.landing_distance(landing_ws, replace(nominal, landing_cl_max=cl_max), field)

        gross_volume = geometry.outputs.grossWingTankVolume + geometry.outputs.grossCenterTankVolume
        gross_fuel = gross_volume * weight_assumptions.fuel_density_kg_m3
        ramp_fuel = float(case["design_3500_required_ramp_fuel_kg"])
        tank_margin = gross_fuel - weight_assumptions.unusable_fuel_kg - ramp_fuel
        assert abs(tank_margin - float(case["design_3500_tank_margin_kg"])) < .1
        assert abs(landing(nominal.landing_cl_max) - float(case["design_3500_dispatch_landing_at_69t_m"])) < .1
        cl_required = brentq(lambda cl: landing(cl) - model.a.landing_limit_m, cl_values[0], cl_values[-1])
        fuel = float(case["bos_mia_block_fuel_us_gal"])
        choice_rows.append({
            "case": label, "wing_area_m2": area, "aspect_ratio": ar, "wing_span_m": span,
            "bos_mia_block_fuel_us_gal": fuel, "stretch_takeoff_mass_kg": float(case["design_3500_takeoff_mass_kg"]),
            "nominal_dispatch_landing_m": landing(nominal.landing_cl_max),
            "landing_margin_m": model.a.landing_limit_m - landing(nominal.landing_cl_max),
            "required_landing_cl_max": cl_required, "gross_tank_volume_m3": gross_volume,
            "nominal_stretch_tank_margin_kg": tank_margin,
            "break_even_additional_tank_deduction_pct_gross": 100 * tank_margin / gross_fuel,
        })
        landing_rows.extend({"case": label, "landing_cl_max": float(cl), "dispatch_landing_m": landing(cl)}
                            for cl in cl_values)
        tank_rows.extend({"case": label, "additional_tank_deduction_pct_gross": float(deduction),
                          "stretch_tank_margin_kg": tank_margin - gross_fuel * deduction / 100}
                         for deduction in deduction_values)
    return choice_rows, landing_rows, tank_rows


def plot(path, choices, landing, tanks):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.9), layout="constrained")
    handles = []
    for choice, color in zip(choices, ("#805e88", "#a37339", "#17654e", "#315b7a")):
        case = choice["case"]
        selected = case.endswith("selected")
        style = dict(color=color, lw=2.6 if selected else 1.25, zorder=3 if selected else 2)
        subset = [r for r in landing if r["case"] == case]
        handle, = left.plot([r["landing_cl_max"] for r in subset], [r["dispatch_landing_m"] for r in subset],
                            label=f"{case} · {choice['bos_mia_block_fuel_us_gal']:,.0f} US gal BOS–MIA", **style)
        handles.append(handle)
        subset = [r for r in tanks if r["case"] == case]
        right.plot([r["additional_tank_deduction_pct_gross"] for r in subset],
                   [r["stretch_tank_margin_kg"] / 1000 for r in subset], **style)

    left.axhline(1800, color="#354653", linestyle="--", lw=.9)
    left.axvline(HIGH_LIFT["nominal"].landing_cl_max, color="#71818c", linestyle=":", lw=1)
    left.annotate("1,800 m limit", (.03, 1800), xytext=(0, 5), textcoords="offset points",
                  xycoords=("axes fraction", "data"), fontsize=8)
    left.annotate("Nominal lift", (2.5, .96), xytext=(4, 0), textcoords="offset points",
                  xycoords=("data", "axes fraction"), va="top", fontsize=8)
    right.axhline(0, color="#354653", linestyle="--", lw=.9)
    right.annotate("Fuel just fits", (.03, 0), xytext=(0, -5), textcoords="offset points",
                   xycoords=("axes fraction", "data"), va="top", fontsize=8)
    left.set(title="Landing at 69 t · Sea-level ISA", xlabel="Landing maximum lift coefficient",
             ylabel="Dispatch landing distance (m)")
    right.set(title="Fuel capacity · 3,500 nmi", xlabel="Additional deduction from gross tank volume (%)",
              ylabel="Fuel margin (t)")
    for ax in (left, right):
        ax.grid(alpha=.18)
        ax.set_axisbelow(True)
    fig.suptitle("Wing selection sensitivity")
    fig.legend(handles=handles, loc="outside lower center", frameon=False, ncol=2, fontsize=8)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    folder = Path(__file__).resolve().parent / "results" / "fuel"
    choices, landing, tanks = selection_data(folder)
    write_csv(folder / "wing_selection.csv", choices)
    write_csv(folder / "wing_landing_sensitivity.csv", landing)
    write_csv(folder / "wing_tank_sensitivity.csv", tanks)
    plot(folder / "wing_selection.png", choices, landing, tanks)
    selected = next(row for row in choices if row["case"].endswith("selected"))
    print(f"Selected wing: {selected['landing_margin_m']:.1f} m nominal landing margin, "
          f"break-even landing CLmax {selected['required_landing_cl_max']:.3f}, "
          f"break-even tank deduction {selected['break_even_additional_tank_deduction_pct_gross']:.2f}% gross")
    print(f"Working CSM SHA-256 {hashlib.sha256(DEFAULT_CSM.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
