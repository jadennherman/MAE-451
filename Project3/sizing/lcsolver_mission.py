"""Run LCsolver against the existing V1.01 BOS–MIA mission at fixed FL350."""

import argparse
from csv import DictReader
from dataclasses import replace
from functools import lru_cache
import hashlib
from importlib import import_module
import json
from pathlib import Path

import lcsolver
from lcsolver import BlackBoxFunctionModel, Formulation

from Project3.aerodynamics.aero_model import write_csv
from Project3.geometry.nose_gear_study import V101
from Project3.weights.weights_model import read_geometry


LOWER_MACH = .76
UPPER_MACH = .80
BASELINE_MACH = .78
MACH_STEP = .0005


class MissionFuel(BlackBoxFunctionModel):
    def __init__(self, evaluate):
        super().__init__()
        self.description = "BOS–MIA block fuel from the V1.01 mission closure"
        self.inputs.append(name="mach", units="-", description="Cruise Mach")
        self.outputs.append(name="fuel", units="kg", description="Block fuel")
        self.availableDerivative = 1
        self.evaluate = evaluate

    def BlackBox(self, mach):
        mach = float(self.sanitizeInputs(mach, strip_units=True))
        fuel = self.evaluate(mach)["block_fuel_kg"]
        slope = (self.evaluate(mach + MACH_STEP)["block_fuel_kg"]
                 - self.evaluate(mach - MACH_STEP)["block_fuel_kg"]) / (2 * MACH_STEP)
        return self.packOutputs(fuel, [slope])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path,
                        default=Path(__file__).parent / "results" / "lcsolver")
    args = parser.parse_args()
    trade = import_module("Project3.trade-studies.fuel_trade")
    folder = V101.parent / "results" / "nose-gear"
    inputs = json.loads((folder / "inputs.json").read_text())
    if hashlib.sha256(V101.read_bytes()).hexdigest() != inputs["v101_csm_sha256"]:
        raise ValueError("Refresh the V1.01 stretch closure before running the LCsolver comparison")
    with (folder / "layouts.csv").open(newline="") as source:
        selected = next(row for row in DictReader(source)
                        if float(row["nose_wheel_station_m"]) == inputs["v101_nose_station_m"])
    sizing_mass = float(selected["stretch_takeoff_mass_kg"])
    geometry = read_geometry(V101)

    def evaluate_direct(mach):
        mission = replace(trade.PRIMARY.mission(), cruise_mach=mach)
        aircraft, summary = trade.close_mission(geometry, mission, airframe_mass=sizing_mass)
        if summary["tank_fuel_margin_kg"] < 0 or not all(summary[k] for k in (
            "primary_clean_cl_screen", "alternate_clean_cl_screen", "within_provisional_mtow",
            "within_provisional_mlw", "within_provisional_mzfw",
        )):
            raise ValueError(f"The benchmark mission is infeasible at Mach {mach:.5f}")
        return {"cruise_mach": mach, **trade.block_metrics(trade.PRIMARY, aircraft, summary)}

    evaluate = lru_cache(maxsize=256)(evaluate_direct)
    baseline = evaluate(BASELINE_MACH)
    f = Formulation()
    mach = f.Variable(name="mach", guess=BASELINE_MACH, units="-", description="Cruise Mach")
    fuel = f.Variable(name="fuel", guess=baseline["block_fuel_kg"], units="kg", description="Block fuel")
    f.Objective(fuel)
    f.ConstraintList([mach >= LOWER_MACH, mach <= UPPER_MACH,
                      [fuel, "==", [mach], MissionFuel(evaluate)]])
    solution = lcsolver.solve(f)
    print(solution.summary())

    optimum = float(solution.variables("mach"))
    if not LOWER_MACH - 1e-6 <= optimum <= UPPER_MACH + 1e-6:
        raise ValueError(f"Optimizer returned Mach {optimum:.5f} outside the comparison bounds")
    direct = evaluate_direct(optimum)
    optimizer_fuel = solution.variables("fuel").to("kg").magnitude
    if abs(optimizer_fuel - direct["block_fuel_kg"]) > .5:
        raise ValueError("LCsolver fuel disagrees with the direct mission by more than 0.5 kg")
    rows = [{"case": "direct grid", **evaluate(m)} for m in (.76, .77, .78, .79, .80)]
    rows.extend({"case": "neighbor check", **evaluate(m)}
                for m in (optimum - .002, optimum + .002) if LOWER_MACH <= m <= UPPER_MACH)
    if direct["block_fuel_kg"] > min(row["block_fuel_kg"] for row in rows) + .5:
        raise ValueError("LCsolver result is worse than the direct grid")
    rows.append({"case": "LCsolver Mach independently rerun", **direct})
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_csv(args.output_dir / "mission_comparison.csv", rows)
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "csm_sha256": inputs["v101_csm_sha256"], "sizing_mass_kg": sizing_mass,
        "cruise_mach_bounds": [LOWER_MACH, UPPER_MACH], "mach_derivative_step": MACH_STEP,
        "mission": trade.PRIMARY.route, "cruise_altitude_ft": trade.PRIMARY.mission().cruise_ft,
        "solver_status": str(solution.get("status")), "solver_report": solution.report,
        "optimizer_fuel_kg": optimizer_fuel,
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
