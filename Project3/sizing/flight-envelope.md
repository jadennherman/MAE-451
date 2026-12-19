# Aerodynamics, controls, and flight envelope

The comparison uses [V1.03](../geometry/transport-v1.03.csm) and the [independent twinjet](../optimization/clean_sheet/results/optimized-twinjet.csm). Each design closes the 3,500 nmi stretch mission for its weight correlation inputs and then flies the full-payload 3,300 nmi mission on that same airframe. The clean mission, propulsion, and weight models retain their existing assumptions. The new calculations use those models to evaluate trim, available control, and excess thrust at additional conditions.

## Clean, takeoff, and landing aerodynamics

The [configuration curves](results/flight-envelope/configuration_polars.png) give required lift coefficient and trimmed drag coefficient across speed. The [aero data](results/flight-envelope/aero_sweeps.csv) separate parasite, induced, incremental trim, and wave drag and include angle of attack and tail load. Clean curves use FL350 and the design mission's cruise-entry mass. Takeoff uses stretch takeoff mass and takeoff flap with gear up, representative of the second segment. Landing uses the 69 t dispatch check mass, landing flap, and gear down. The low-speed reference points use 1.13 and 1.23 times the modeled stall speed, respectively.

Takeoff retains the field model's nominal $C_{L,\max}=2.0$, $\Delta C_{D0}=0.022$, and $e=0.75$. Landing uses $C_{L,\max}=2.5$, $\Delta C_{D0}=0.050$ plus 0.018 for extended gear, and $e=0.72$. Flaps add 0.75 or 0.95 to wing-body lift coefficient at a given angle of attack and add −0.10 or −0.15 to pitching-moment coefficient, respectively. The landing pitch increments and 5° additional downwash are explicit preliminary assumptions. The low-speed curves use attached-flow equations with those high-lift limits as bounds. See *Aerodynamics* (L6–11, slides 12–30) and *Aircraft Performance* (L4–5, slides 64–77). [Field assumptions](../trade-studies/README.md#constraint-models)

The [transonic sensitivity](results/flight-envelope/transonic_sensitivity.csv) varies wing Korn factor between 0.93 and 0.97 at Mach 0.76, 0.78, and 0.80. At Mach 0.78 and FL350, nominal Korn 0.95 gives about 2.0 wing-plus-tail wave-drag counts on V1.03 and 7.1 on the independent design. The sensitivity ranges are 0.3–7.2 and 2.1–18.2 counts respectively. The independent geometry has less sweep and lower predicted drag-divergence Mach. Both designs retain positive modeled thrust margin at the sampled cruise points. These are geometry and technology comparisons. The provisional NASA sections still lack a section-specific drag-rise and pitching-moment comparison at the cruise conditions. See *Aerodynamics* (L6–11, slides 24–28). [Airfoil screening](../aerodynamics/airfoil-selection.md)

## Pitch and yaw checks

The [mission trim plot](results/flight-envelope/mission_trim.png) shows the pitch moment that must be balanced by the tail, tail force, and the induced drag increment relative to the same total lift carried by the wing-body alone. Positive pitch moment is nose-up, positive tail force is upward, and the moment about the CG after adding the tail is zero by construction. Negative trim increments can occur when the tail's small positive load lowers the wing's induced drag by more than the tail adds. The [trim data](results/flight-envelope/mission_trim.csv) contain primary and alternate airborne points. The mission holds the clean trim model, including its constant wing-body aerodynamic-center moment assumption. See *Aerodynamics* (L6–11, slide 23) and *Stability, Control & Empennage Design* (L19, slides 5–9 and 19–21).

The steady [pitch reference points](results/flight-envelope/reference_trim.csv) convert required tail lift to an equivalent elevator angle at zero stabilizer incidence. The calculation uses the finite-tail lift slope, existing downwash gradient plus flap downwash, and an assumed 0.45 elevator effectiveness. It omits thrust-line moment and local flow separation. The forward-CG takeoff and approach points combine the controlled forward CG limit with the respective high mass for screening.

| Equivalent elevator up | V1.03 | Independent twinjet |
| --- | ---: | ---: |
| Cruise entry, FL350 and Mach 0.78 | 7.0° | 8.8° |
| Forward-CG takeoff, gear up at V2 | 17.2° | 20.5° |
| Forward-CG landing reference | 12.8° | 16.6° |

All three paired points remain within the assumed ±25° elevator and ±1.05 tail lift-coefficient screens. The [ground rotation rerun](results/flight-envelope/rotation.csv) separately includes the thrust moment, pitch inertia, and measured compressed ESP clearance for full payload and the actual loading case that produces the forward controlled CG. All twelve combinations reached liftoff without geometric contact under the prescribed controls. At the forward controlled CG, nominal elevator required to unload the nose at scheduled rotation speed was 13.4° on V1.03 and 15.7° on the independent twinjet. The adverse cases required 18.9° and 22.6°. See *Aircraft Performance* (L4–5, slides 64–73) and *Landing Gear* (L20, slides 7–10).

The [engine-out yaw screen](results/flight-envelope/rudder_sensitivity.csv) balances the operating engine's thrust times its lateral offset against vertical-tail side force times the aft-CG moment arm. It uses the exposed tail area, its swept finite-wing lift slope, a 0.90 tail dynamic-pressure ratio, and rudder effectiveness from 0.35 to 0.55. At V2 and nominal effectiveness 0.45 the estimated zero-sideslip demand is **32.1° for V1.03 and 33.3° for the independent twinjet**, above the assumed 25° limit. The modeled tail side force alone corresponds to about 2.5° of balancing bank on each. The calculation omits failed-engine drag moment, fuselage side force, sidewash, roll coupling, and control nonlinearities. This leaves engine-out directional control open even where the second-segment climb gradient passes. It gives no minimum control speed. See *Stability, Control & Empennage Design* (L19, slides 11–12 and 19–24).

## Climb and maneuvers

The [climb figure](results/flight-envelope/climb_ceiling.png) sweeps ISA altitude and speed at fixed cruise-entry and stretch takeoff masses. It maximizes $V(T-D)/W$ at maximum continuous thrust inside the clean $C_L\leq0.90$ model screen and the assumed 330 KEAS and Mach 0.82 caps. The [ceilings](results/flight-envelope/climb_summary.csv) interpolate between 1,000 ft altitude stations. Service ceiling uses the lecture's 100 ft/min criterion and absolute ceiling uses zero. Buffet, pressurization, and operating limits could impose a lower usable altitude. See *Aircraft Performance* (L4–5, slides 87–95).

| Cruise-entry mass results | V1.03 | Independent twinjet |
| --- | ---: | ---: |
| Fixed mass | 67.56 t | 66.89 t |
| Maximum modeled climb at FL350 | 573 ft/min | 561 ft/min |
| Service ceiling | 38,700 ft | 38,500 ft |
| Absolute ceiling | 39,500 ft | 39,300 ft |
| Minimum screened sustained turn radius, sea level | 1.08 km | 1.09 km |
| Minimum screened sustained turn radius, 10,000 ft | 1.46 km | 1.47 km |
| Minimum screened sustained turn radius, FL350 | 5.91 km | 6.02 km |

The [V–n and turn-radius plots](results/flight-envelope/turn_envelope.png) distinguish the assumed instantaneous stall and load bounds from the sustained positive-g result. The illustrative bounds use $C_{L,\max}=1.35$, $C_{L,\min}=-0.75$, and −1.0/+2.5 limit load factors. The sustained calculation increases lift from $W$ to $nW$, using thrust equal to or greater than drag and the clean model limit of $C_L=0.90$. It converts the available load factor to radius and rate using $r=V^2/[g\sqrt{n^2-1}]$ and $\omega=V/r$. The low-altitude minima approach the assumed load limit within the clean screen. At FL350 the minima occur around 209 KEAS and 1.18–1.19 g. Structural substantiation and a transonic buffet envelope are outside these results. See *Aircraft Performance* (L4–5, slides 96–108). [Turn summary](results/flight-envelope/turn_summary.csv)

Run `python3 -m Project3.sizing.flight_envelope` with ESP Python at the repository root. The [input manifest](results/flight-envelope/inputs.json) records geometry hashes and screening assumptions.
