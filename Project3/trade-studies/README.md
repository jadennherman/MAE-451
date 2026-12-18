# Thrust and wing loading constraints

The [matching diagram](results/matching_diagram.png) uses takeoff wing loading, \(W_0/S\), on the horizontal axis and total sea-level static takeoff thrust divided by takeoff weight, \(T_{\mathrm{SL,TO}}/W_0\), on the vertical axis. A candidate must sit above the cruise, takeoff-field, and engine-out climb curves and to the left of the landing limit. The shaded green region passes all nominal screens. The other shaded bands show the effect of the high-lift assumptions. See *Trade Studies* (L18, slides 5–6, PDF pp. 24–25) and *Weight Closure & Sizing* (L14–15, slide 36).

Run `python3 -m Project3.trade-studies.constraint_analysis` from the repository root using ESP Python. The script checks that the two [closure runs](../sizing/README.md) use the working CSM. It writes the [constraint sweep](results/constraint_curves.csv), [point checks](results/design_points.csv), [model inputs](results/inputs.json), and diagram. The sweep retains the baseline aspect ratio, drag model, thrust lapse, and mission mass fractions. The sweep varies loading ratios without resizing CAD or rerunning weight closure at each point.

## Results

| Sea-level ISA, nominal high lift | 3,300 nmi mission | 3,500 nmi mission | 81 t provisional takeoff limit |
| --- | ---: | ---: | ---: |
| Takeoff \(W/S\) | 5.34 kN/m² | 5.43 kN/m² | 6.30 kN/m² |
| Static takeoff \(T/W\) | 0.359 | 0.353 | 0.304 |
| Cruise minimum static takeoff \(T/W\) | 0.298 | 0.297 | — |
| Takeoff field length, target ≤ 2,300 m | 2,129 m | 2,246 m | 4,782 m |
| Second-segment climb, target ≥ 2.4% | 4.46% | 4.22% | 2.18% |
| Dispatch landing at 69 t, target ≤ 1,800 m | 1,760 m | 1,760 m | 1,760 m |

The engine-out path to 35 ft governs the nominal takeoff result. The stretch mission has 54 m of estimated takeoff margin and 40 m of dispatch landing margin at the common 69 t landing check mass. With the adverse high-lift inputs, its takeoff and landing estimates rise to 2,658 m and 1,923 m. At sea-level ISA+15 °C with nominal high lift they rise to 2,783 m and 1,824 m. At 5,000 ft ISA the stretch case also misses the second-segment screen. The 81 t point is a separate field check at the provisional structural takeoff mass. Its long takeoff estimate reflects weak engine-out excess thrust with the gear down, where the simplified airborne distance is especially sensitive to drag and thrust assumptions.

## Constraint models

- **Cruise.** At Mach 0.78 and FL350, the clean model uses each mission’s top-of-climb mass fraction and first cruise-step CG. The code converts drag to required static takeoff thrust using the Mattingly lapse and the continuous-to-takeoff rating ratio. The plot shows the more demanding of the two cruise curves. See *Aircraft Performance* (L4–5, slides 78–80) and *Propulsion* (L12–13, slides 27–33).
- **Takeoff field.** The ground integration uses \(ds=V\,dV/a\) with \(a=[T-D-\mu_r(W-L)]/m\). Thrust varies with speed. The model adds a two-second rotation equivalent and uses excess thrust at a representative speed to climb to 35 ft and accelerate from \(1.10V_S\) to \(1.13V_S\). It samples \(V_1\) between 70% and 98% of lift-off speed, approximates engine failure 3 kt before \(V_1\), and minimizes the longest of all-engines and engine-out accelerate-stop, 115% of all-engines takeoff to 35 ft, and engine-out takeoff to 35 ft. There is no reverse-thrust credit. These speed ratios and decision-speed samples are preliminary assumptions. Minimum control speeds, brake energy, transient thrust, and detailed rotation and gear schedules are outside this screen. See *Aircraft Performance* (L4–5, slides 64–73). [14 CFR §§25.107](https://www.law.cornell.edu/cfr/text/14/25.107), [25.109](https://www.law.cornell.edu/cfr/text/14/25.109), and [25.113](https://www.law.cornell.edu/cfr/text/14/25.113)
- **Second segment.** At \(V_2=1.13V_S\), the operating engine supplies one half of total rated static thrust times the speed and atmospheric lapse. The drag polar uses takeoff flaps, gear up, and an assumed \(\Delta C_D=0.010\) for failed-engine drag and asymmetric trim. The gradient follows \(\sin\gamma=(T-D)/W\). See *Aircraft Performance* (L4–5, slides 85–87). [14 CFR §25.121(b)](https://www.law.cornell.edu/cfr/text/14/25.121)
- **Landing.** At the provisional 69 t landing mass, the model flies a 3° approach from 50 ft, estimates the flare with a constant-radius arc, then integrates deceleration with spoilers and an effective dry braking coefficient of 0.38. It divides unfactored distance by 0.60 for dispatch. The plot converts the landing wing-loading limit to the takeoff axes using the more restrictive landing-to-takeoff mass ratio. An independent empirical jet-transport sizing correlation from Scholz gives about **2,050 m** at the same wing loading and nominal landing lift coefficient. That spread is larger than the nominal 40 m margin. See *Aircraft Performance* (L4–5, slides 74–77). [14 CFR §25.125](https://www.law.cornell.edu/cfr/text/14/25.125), [14 CFR §121.195(b)](https://www.law.cornell.edu/cfr/text/14/121.195), and [Scholz, *Aircraft Design*, Eq. 5.5](https://www.fzt.haw-hamburg.de/pers/Scholz/HOOU/AircraftDesign_5_PreliminarySizing.pdf#page=5)

| High-lift case | Takeoff \(C_{L,\max}\) | Landing \(C_{L,\max}\) | Takeoff flap \(\Delta C_{D0}\) |
| --- | ---: | ---: | ---: |
| Favorable | 2.2 | 2.8 | 0.014 |
| Nominal | 2.0 | 2.5 | 0.022 |
| Adverse | 1.8 | 2.2 | 0.030 |

The lift assumptions lie within published jet-transport conceptual ranges. The drag increments, effective braking, and lift on the ground are project assumptions. The favorable and adverse cases combine uncertainty in lift and takeoff drag. Detailed flap performance and manufacturer planning-chart calibration are still open. [Scholz, *Aircraft Design*, Table 5.1](https://www.fzt.haw-hamburg.de/pers/Scholz/HOOU/AircraftDesign_5_PreliminarySizing.pdf#page=5)
