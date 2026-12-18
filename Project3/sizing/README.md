# Mission, weight closure, and sizing

From the repository root with the ESP Python interpreter selected, run `python3 -m Project3.sizing.sizing_model`. The run writes the [summary](results/summary.json), [closure iterations](results/closure_iterations.csv), [mission trajectory](results/mission.csv), [fuel and stability figure](results/mission.png), and [inputs](results/inputs.json). Use `--csm` to evaluate a compatible ESP geometry. The [stretch-case results](results/stretch/summary.json) use `--range-nm 3500 --output-dir Project3/sizing/results/stretch`.

## Fixed-geometry results

| Quantity | 3,300 nmi design mission | 3,500 nmi stretch case |
| --- | ---: | ---: |
| Operating empty mass | 33.38 t | 33.53 t |
| Passenger payload | 18.34 t | 18.34 t |
| Takeoff mass | 68.47 t | 69.60 t |
| Top-of-climb mass | 67.16 t | 68.25 t |
| Primary landing mass | 53.67 t | 53.82 t |
| Primary trip fuel | 14.80 t | 15.78 t |
| Required ramp fuel | 16.97 t | 17.95 t |
| Margin to CAD usable-fuel upper bound | +1.51 t | +0.53 t |
| Top-of-climb continuous thrust margin | +8.29 kN | +7.79 kN |
| Minimum preliminary primary static margin | 33.0% MAC | 32.9% MAC |

The [selected wing and center tank](../geometry/geometry.md#internal-arrangement-and-ground-clearance) give 23.22 m³ gross tank volume. At 800 kg/m³, the 100 kg trapped-fuel allowance leaves an upper bound of 18.48 t usable. The design case requires 21.33 m³ including trapped fuel. The stretch case requires 22.56 m³ and leaves 0.66 m³, or 2.84% of gross volume, for further deductions such as expansion space and internal structure. Both results are sensitive to the low Raymer operating empty estimate flagged in the [design log](../history/design-log.md#first-transport-weight-statement). The design point gives 5.41 kN/m² wing loading and 0.359 static takeoff thrust-to-weight ratio. The provisional takeoff, landing, and zero-fuel mass limits are checked separately.

## Mission and closure equations

The calculation starts with a trial takeoff mass, evaluates the Raymer empty weight, and flies the mission at that mass. The next trial is the sum of operating empty mass, payload, and required takeoff fuel. It converges when the mass residual is within 0.1 kg. Taxi-out fuel is added at the ramp. The Raymer fuel-system mass uses CAD tank capacity, while the landing-weight input retains the provisional 69 t value capped at the trial takeoff mass. See *Weight Closure & Sizing* (L14–15, slides 22–27 and 30–36).

Each airborne step uses the clean aerodynamic model at its midpoint mass and CG. Cruise satisfies thrust equal to drag. Climb and descent use the small-flight-path-angle approximation `T = D + mg sin(γ) + m dV/dt`, where the change in prescribed true airspeed follows the Mach schedule. The climb targets 1,500 ft/min and slows when the available excess thrust requires it. The descent targets 1,500 ft/min, with excess idle thrust recorded as additional drag required to hold that profile. The simulation updates mass from the matched fuel flow and duration. Climb and descent distances count toward the primary and alternate route lengths. This is a stepwise mission integration using the varying drag and fuel flow that enter the Breguet relation. See *Aircraft Performance* (L4–5, slides 11–16) and *Weight Closure & Sizing* (L14–15, slides 25–27).

The design mission uses full seating, ISA and still air, a one-minute takeoff fuel allowance, and fixed Mach 0.78 cruise at FL350. The 100 nmi alternate uses a climb and descent to and from 10,000 ft and Mach 0.42 cruise. The 45-minute reserve uses normal cruise fuel flow at the primary cruise exit. Taxi-out and taxi-in use 20 and 10 minutes of static idle fuel, respectively. The scheduled primary descent calls for up to 15.8 kN of additional drag at idle. Available speedbrake drag was not evaluated. Takeoff distance, high-lift approach and landing, engine-out climb, and step-climb optimization require separate analyses. The closure can estimate a fuel requirement above tank capacity by assigning hypothetical overflow to the center tank in the CG calculation. Such a solution quantifies the volume shortfall.

## Static margin along the mission

The full-payload CG sums Raymer operating items, occupied seats, baggage apportioned by hold allowance, and remaining fuel. Fuel burns from the center tank first, then from the wings. The neutral point comes from the wing-body and tail lift-curve slopes weighted by their quarter-chord stations. The tail contribution is scaled by dynamic pressure ratio, tail-to-wing area ratio, and `1 − dε/dα`, with `dε/dα = 0.35` as a preliminary constant. Static margin is `(neutral point − CG) / MAC`. See *Stability, Control & Empennage Design* (L19, slides 8–9 and 19–21).

The design mission has a sampled midpoint CG of 34.3–37.9% MAC. The estimated minimum margin is positive for that loading trajectory. This estimate uses the wing quarter chord for the wing-body aerodynamic center and omits a separate destabilizing fuselage pitching-moment slope, propulsion moments, and elevator authority. The reported margin applies to the modeled full-payload mission and may overstate stability. The [loading envelope](../weights/results/cg_envelope.png) includes extreme loading cases beyond this trajectory.

The [fuel trade study](../trade-studies/README.md#matched-route-fuel-trades) uses the same mission solver with a reduced passenger count, route-specific alternate distance, and a short alternate cruise profile. It holds the Raymer structural sizing mass at the closed stretch-mission value when flying shorter routes with the same airframe. An optional sensitivity input adds operating mass at the existing empty CG, scales clean-airframe drag, or scales airborne fuel flow at matched thrust. The default design-mission inputs use full seating and unit drag and fuel-flow factors.
