# Turbofan propulsion

From the repository root with the ESP Python interpreter selected, run `python3 -m Project3.propulsion.propulsion_model`. The script reads the working CSM through the aero model and writes the [engine deck](results/engine_deck.csv), [engine performance plot](results/engine_performance.png), [cruise design points](results/cruise_match.csv), [Mach sweep](results/cruise_sweep.csv), [cruise thrust plot](results/cruise_match.png), and [input record](results/inputs.json). It accepts `--csm` and `--output-dir`.

The engine performance contours show installed thrust and thrust-specific fuel consumption (TSFC) over Mach and pressure altitude at the maximum continuous rating in ISA. TSFC is fuel mass flow divided by net thrust, so it shows fuel use per unit thrust as the available thrust varies. The marker locates the design cruise Mach and altitude on both maps. The cruise table evaluates fuel flow and TSFC at the thrust required for level flight.

## Level cruise at Mach 0.78 and FL350

All cases use ISA, two engines, continuous thrust, and the clean aero model at 25% MAC. Steady level flight requires total net thrust equal to drag. The model estimates 47.35 kN of maximum continuous thrust for the pair at this flight condition.

| Wing assumption | Mass | Thrust required | Continuous thrust margin | Total fuel flow |
| --- | ---: | ---: | ---: | ---: |
| Supercritical | 60 t | 37.19 kN | +10.16 kN | 2,027 kg/h |
| Supercritical | 70 t | 41.30 kN | +6.05 kN | 2,216 kg/h |
| Supercritical | 75 t | 43.64 kN | +3.72 kN | 2,324 kg/h |
| Conventional | 70 t | 52.02 kN | −4.67 kN | — |

At 70 t with the supercritical assumption, thrust-specific fuel consumption (TSFC) is 0.526 lb/(lbf·h), about 3.5% above the 0.508 lb/(lbf·h) LEAP-1A26 cruise reference in FAST Table 12. This compares a single modeled cruise point with a published reference value. The conventional case exceeds the continuous rating, so no matched fuel flow is reported. Both wing assumptions use the same CAD geometry and engine model. [FAST, Table 12](https://www.gokcincinar.com/publication/j-2025-joaircraft-fast/j-2025-JoAircraft-FAST.pdf#page=36)

## Model inputs and equations

- **Static thrust.** LEAP-1A26 sea-level static ratings are 120.64 kN takeoff and 118.68 kN maximum continuous per engine. Takeoff is a time-limited rating. The cruise check uses continuous thrust. [EASA Type Certificate Data Sheet E.110, p. 8](https://www.easa.europa.eu/en/downloads/20086/en#page=8)
- **Thrust lapse.** Each rating and the assumed idle thrust are scaled by Mattingly’s high-bypass correlation, `δt × [1 − 0.49√M − 3 max(0, θt − 1.035)/(1.5 + M)]`. The pressure and temperature ratios use inlet total conditions relative to ISA sea level. Ram pressure recovery can increase the upper-Mach portion of a fixed-altitude thrust curve. The correlation represents a generic installed engine. The aero model carries exterior nacelle and pylon drag. See *Propulsion* (L12–13, slides 17 and 26–33) and Raymer, *Aircraft Design: A Conceptual Approach*, §13.3, pp. 472–475. [Mattingly et al., *Aircraft Engine Design*, Eq. 2.53, p. 38](https://ftp.idu.ac.id/wp-content/uploads/ebook/tdg/DESIGN%20SISTEM%20DAYA%20GERAK/Aircraft%20Engine%20Design%20Second%20Edition.pdf#page=58)
- **Fuel flow.** At a given net thrust per engine, the model interpolates a sea-level static fuel schedule using the published LEAP-1A26/26E1 group averages at 7%, 30%, 85%, and 100% of takeoff thrust. The respective flows are 0.090, 0.243, 0.708, and 0.859 kg/s per engine. A linear extension to zero supports the lookup at net thrust below the sea-level idle point. The model adds the FAST altitude correction, `6.8249e−7 × thrust_kN × altitude_m`, multiplied by `(0.45 + 0.54M)/(0.45 + 0.54 × 0.78)`. Applying the generic Mach trend to only the altitude term preserves the static anchors. This is a project-specific approximation. [ICAO Engine Emissions Databank](https://www.easa.europa.eu/en/domains/environment/icao-aircraft-engine-emissions-databank), [published group averages](https://aircraftdetective.readthedocs.io/en/stable/theory/engines/), [FAST, Table 12](https://www.gokcincinar.com/publication/j-2025-joaircraft-fast/j-2025-JoAircraft-FAST.pdf#page=36), [AAE 451 engine modeling notes](https://thiagopurdue.github.io/AAE451_Advanced_Design_Notes/engine-models/#tsfc-with-altitude-and-mach-number)

`Turbofan.at_command` evaluates thrust and fuel flow for a selected rating and count of operating engines. Its command is the fraction of the calculated idle-to-rated thrust span. `Turbofan.match_thrust` returns the demand, thrust limits, operating point, and match status. Cruise fuel is reported only when demand lies within the thrust limits. The Mach sweep retains the aero model’s clean-lift screen flag, and the plot shows drag demand only where the screen is satisfied.

The model estimates steady propulsion performance using public rating and fuel data. In-flight idle, detailed installation effects, bleed and shaft offtakes, and engine-out aircraft performance remain unvalidated. The nonstandard-temperature input affects thrust lapse at fixed pressure altitude. The fuel-flow correlation has no independent temperature correction.
