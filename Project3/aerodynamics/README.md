# Clean aerodynamics

From the repository root with the ESP Python interpreter selected:

```zsh
python3 -m Project3.aerodynamics.aero_model
```

The model reads the ten clean exterior bodies and the reference geometry from the working CSM through pyCAPS. It writes the [Mach sweep](results/cruise_sweep.csv), [Mach 0.78 results](results/design_point.csv), [drag plots](results/cruise_drag.png), and [assumptions and geometry provenance](results/inputs.json). The CLI accepts a compatible `--csm`, `--altitude-ft`, `--cg-pct-mac`, and `--output-dir`. `CleanAero.at_lift` evaluates a specified aircraft lift coefficient. `CleanAero.level_flight` calculates that lift coefficient from flight mass and returns total drag in newtons.

## Baseline at Mach 0.78 and FL350

All cases use ISA, a CG at 25% MAC, and the selected 124 m² CAD wing. Flight masses are sensitivity cases. The 75 t case is above the present full-passenger mass with the gross CAD fuel ceiling. The closed 3,500 nmi mission reaches cruise at 68.25 t with the mission loading CG.

| Mass | Wing technology assumption | Lift coefficient | Drag coefficient | Lift-to-drag ratio | Total drag |
| --- | --- | ---: | ---: | ---: | ---: |
| 60 t | Supercritical | 0.467 | 0.0294 | 15.9 | 37.0 kN |
| 70 t | Supercritical | 0.545 | 0.0326 | 16.7 | 41.1 kN |
| 75 t | Supercritical | 0.584 | 0.0345 | 16.9 | 43.4 kN |
| 70 t | Conventional | 0.545 | 0.0413 | 13.2 | 52.0 kN |

At 70 t, the supercritical-wing case has about 204 parasite drag counts, 114 untrimmed induced counts, 6 incremental trim counts, and 3 wave counts. One count is 0.0001 in drag coefficient. Changing only the Korn technology factor from 0.95 to 0.87 adds about 10.9 kN of drag. The lowest predicted sectional drag-divergence Mach shifts from 0.819 to 0.729. These are empirical technology cases. The NACA loft sections in CAD supply geometry and thickness, and the clean model continues to use generic supercritical technology assumptions. See the [V1.02 airfoil screening](airfoil-selection.md) for the provisional donor selection and separate ESP candidate. See *Aerodynamics* (L6–11, slides 25–28).

## Diagnostic plots

- [Drag at fixed lift coefficient](results/fixed_lift_drag.png) shows parasite and wave coefficients versus Mach for lift coefficients of 0.45, 0.55, and 0.65. The two wing technology cases use the same axes.
- [Spanwise cruise results](results/spanwise_cruise.png) show sectional lift, lift per unit span, local drag-divergence Mach, and sectional wave drag at Mach 0.78 and 70 t. Both technology cases use the same spanwise lift distribution.
- [Clean drag polar](results/cruise_polar.png) shows the two trimmed polars and lift-to-drag ratios at Mach 0.78. Markers identify the 70 t level-flight point. The parasite-only line displays the existing model value.

The figures reuse the same aero and trim equations as the cruise sweep.

## How the model works

- **Lift.** ISA supplies density, sound speed, viscosity, and dynamic pressure. Level flight sets total lift equal to weight. Raymer's subsonic finite-wing slope estimates the angle of attack from wing-body lift, with a −1.5° zero-lift assumption, the ESP washout distribution, and an exposed-area and fuselage correction. The angle is relative to the wing root chord. See Raymer, *Aircraft Design: A Conceptual Approach*, pp. 397–400, Eq. 12.6.
- **Parasite drag.** Each clean component uses turbulent skin friction, a form factor, an interference factor, and CAD wetted area. Wing and tail strip areas estimate the fraction of each lifting surface exposed beyond the fuselage. The model uses outer nacelle wetted area and a 5% excrescence allowance. The empirical form-factor Mach multiplier has a floor of 1 at low speed. See *Aerodynamics* (L6–11, slides 13–23) and Raymer, pp. 416–425, Eqs. 12.24, 12.27, and 12.30–12.32.
- **Trim and induced drag.** Wing-body and tail lift satisfy force and moment balance about the chosen CG. The model uses the wing and horizontal-tail quarter-chord stations, an assumed wing-body moment coefficient of −0.055, and a tail dynamic-pressure ratio of 0.90. At the 70 t reference point, the tail supplies 16.1 kN of downforce. The trim entry is the difference between the separate wing-body and tail induced drag and the induced drag if the wing-body carries all lift. The trim solution estimates required tail lift without resolving a control deflection or checking available authority. See *Aerodynamics* (L6–11, slide 23) and *Stability, Control & Empennage Design* (L19, slides 5 and 19–21).
- **Wave drag.** The model distributes wing-body lift on exposed strips with an elliptical load and a washout perturbation. The distribution is normalized to conserve the wing-body lift found by trim. Strip technology factor, local thickness, local lift coefficient, and local maximum-thickness-line sweep enter the Korn calculation. The horizontal and vertical tails use a conventional technology factor, with zero vertical-tail side force in symmetric flight. The model applies the fourth-power drag rise above critical Mach and sums the strip contributions on the gross wing area. See *Aerodynamics* (L6–11, slides 25–28).

The sweep covers a clean, symmetric configuration over Mach 0.60–0.86. Each curve holds altitude and mass fixed and changes lift coefficient to maintain level flight. The CSV retains points flagged by the clean lift-coefficient screen, including the 70 t Mach 0.60 case at a lift coefficient of 0.921. The plots omit flagged points. The tabulated fraction of exposed wing area above local drag divergence helps distinguish weak drag rise from extrapolation. Separate fuselage and nacelle wave drag, high-lift surfaces, stall, buffet, and detailed installation interference are outside this model. Drag is the aircraft's thrust demand for level flight. Installed thrust, fuel flow, and range require the propulsion and mission models.
