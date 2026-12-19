# LCsolver integration study

The existing Python workflow already solves the coupled analysis for a given aircraft. An LCsolver driver would choose which aircraft to evaluate. A bounded design vector would feed ESP through `read_geometry(..., design_overrides=...)`. The evaluator would return numerical outputs from the existing Raymer weights, clean aerodynamics, turbofan, field performance, CG, and `MissionModel.close()`. The existing trade grid and the optimizer could call this same evaluator. The inner solver would still close takeoff mass and fuel, so each comparison would use one internally consistent aircraft. [LCsolver README](https://github.com/codykarcher/lcsolver)

## First comparable optimization

Start with wing area and aspect ratio near the existing wing trade. Add wing or gear stations once the first two-variable comparison reproduces the direct sweep. Minimize BOS–MIA block fuel with 150 passengers, the same equivalent still-air distance and taxis, and the same reserve basis as the incumbent comparison. Keep the 3,300 nmi full-payload mission, installed seating, span, fuel volume, takeoff and landing fields, and second-segment climb as constraints. Run 3,500 nmi as a separate stretch scenario, or require it explicitly for both workflows when comparing their results against that target. Gear clearance and CG margins can join the constraints when the station variables enter. Keep missing flap and elevator authority visible in the direct validation. [Market and design requirements](../market-requirements/market-and-requirements.md)

Use LCsolver's `BlackBoxFunctionModel` for analysis outputs that depend on external code, and express relations such as `span² = area × aspect ratio` directly in the formulation where practical. The upstream Hoburg example wraps profile drag, defines the mass and mission equations separately, and returns a Jacobian for the external model. For this project, a single cached evaluator could return block fuel, capacity and required fuel, and field or gear metrics so the optimizer can reuse one mission and CAD evaluation per design point. [Hoburg black-box sizing example](https://github.com/codykarcher/lcsolver/blob/main/examples/hoburg_blackbox.py)

A direct wrapper is plausible for smooth responses. For the current CAD and mission code, benchmark derivative repeatability before relying on finite differences. Small parameter changes can cross a tessellated contact surface, switch a governing field condition, or change the number of mission integration steps. Prefer numerical clearance margins over Boolean pass flags in the optimizer. If the direct responses have unreliable derivatives or become too slow, fit local smooth responses to the existing direct design grid, apply LCsolver within the sampled region, and rerun every proposed optimum in the actual ESP and mission models. Compare fuel and individual constraint margins against the corresponding direct-grid design.

LCsolver uses IPOPT for the black-box route, which the current documentation routes through sequential implicit approximation (SIA). Test those dependencies in an isolated environment and confirm pyCAPS can run there, or keep the ESP process in its existing interpreter behind a deterministic interface. A solution would be a local optimum of the chosen models, variable bounds, and requirements. It should reproduce at nearby starts and pass the direct analysis before it is used as a design point. [LCsolver installation and solver requirements](https://github.com/codykarcher/lcsolver#dependencies)

## Installed pilot

The repo-local `.venv-lcsolver` uses ESP Python 3.12.10 and shares its pyCAPS and numerical packages. LCsolver 0.1.0 is pinned to its tested Git revision in [requirements-lcsolver.txt](requirements-lcsolver.txt). IPOPT 3.14.20 with MUMPS, CyIpopt 1.8.0, and PyNumero ASL live inside the same ignored environment directory. The baseline workflows still use their existing ESP environment.

From the repo root, run the pilot through the local environment:

```zsh
source ~/software/ESP129/EngSketchPad/ESPenv.sh
export PATH="$PWD/.venv-lcsolver/native/bin:$PATH"
export PYOMO_CONFIG_DIR="$PWD/.venv-lcsolver/pyomo"
.venv-lcsolver/bin/python -B -m Project3.sizing.lcsolver_mission
```

The pilot varies cruise Mach between 0.76 and 0.80 at FL350 on the matched BOS–MIA mission, with V1.01 geometry and its closed 3,500 nmi structural sizing mass fixed. It wraps the current mission implementation directly, supplies a centered finite-difference derivative, and compares the proposed point with the direct five-point grid, adjacent points, and an independent mission rerun. The pilot optimizes one operating variable. It establishes interoperability before adding aircraft design variables.

The optimizer and traditional analysis scripts are independent entry points over the shared geometry, aircraft models, mission closure, and [benchmark definitions](mission_benchmarks.py). The optimizer computes its own stretch closure from the selected CSM and writes its own results. It has no dependency on trade-study drivers, the gear study, or their generated files. The shared code and traditional analysis paths can run in ESP Python without LCsolver. Use `--csm` to evaluate a different geometry with the same benchmark.

LCsolver returned Mach 0.7675 and 5,739.60 kg of block fuel. The independent rerun reproduced that fuel within 0.01 kg, and both Mach neighbors and the five grid points gave slightly higher fuel. The result saves 3.28 kg (about 1.10 US gal) against Mach 0.78 and adds 2.30 minutes on the modeled route. The run emitted LC-W302 about recovered constraint sensitivities. The direct mission checks support the local operating comparison, and the reported sensitivities are unused. [Mission comparison](results/lcsolver/mission_comparison.csv)

## Wing sizing on V1.01

Use the same LCsolver environment with `.venv-lcsolver/bin/python -B -m Project3.sizing.lcsolver_wing`. This is a separate study from the cruise-Mach pilot. It holds the V1.01 fuselage, engines, gear stations, wing root station, sweep, taper, and thickness ratios fixed. It compares wings at Mach 0.78 and FL350. Wing area and aspect ratio vary over 121.5–126 m² and 10.10–10.65. ESP derives the resized chords while holding the center tank at the original station.

The driver generates its own 12-point ESP and mission grid and fits local quadratic responses. LCsolver minimizes matched BOS–MIA block fuel with the span, 3,500 nmi tank fuel, nominal field and engine-out climb, longitudinal stability, controlled nose load, tip-back, and wing-pivot fit screens. It validates the selected point against the direct ESP geometry and the 3,300 nmi and 3,500 nmi mission closures. Final tail and roll clearance are recalculated from the candidate surface. The runway limits use the same preliminary high-lift coefficients and rotation convention as the traditional sizing studies. The two-variable bounded optimum is a comparison with V1.01 under those assumptions. No airfoil-specific polars enter either sizing path.

The verified candidate uses 122.034 m² of wing area and 10.5996 aspect ratio. It burns 5,716.26 kg on BOS–MIA, 26.61 kg (0.46%) less than V1.01. The stretch mass is 69.743 t. The candidate has about 1 mm of span allowance, effectively zero nominal landing-field margin, and 161 kg of additional usable tank fuel. It also has a peak controlled nose load of 14.99%. The difference in fuel and the small constraint margins are useful for comparing wing sizing choices. V1.01 remains the traditional airfoil-screening reference. [Sizing figure](results/lcsolver-wing/wing_sizing.png) · [Verified comparison](results/lcsolver-wing/comparison.csv) · [ESP candidate](results/lcsolver-wing/transport-wing-candidate.csm)
