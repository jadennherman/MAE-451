# Thrust and wing loading constraints

The [matching diagram](results/matching_diagram.png) uses takeoff wing loading, \(W_0/S\), on the horizontal axis and total sea-level static takeoff thrust divided by takeoff weight, \(T_{\mathrm{SL,TO}}/W_0\), on the vertical axis. A candidate must sit above the cruise, takeoff-field, and engine-out climb curves and to the left of the landing limit. The shaded green region passes all nominal screens. The other shaded bands show the effect of the high-lift assumptions. See *Trade Studies* (L18, slides 5–6, PDF pp. 24–25) and *Weight Closure & Sizing* (L14–15, slide 36).

Run `python3 -m Project3.trade-studies.constraint_analysis` from the repository root using ESP Python. The script checks that the two [closure runs](../sizing/README.md) use the working CSM. It writes the [constraint sweep](results/constraint_curves.csv), [point checks](results/design_points.csv), [model inputs](results/inputs.json), and diagram. The sweep retains the baseline aspect ratio, drag model, thrust lapse, and mission mass fractions. The sweep varies loading ratios without resizing CAD or rerunning weight closure at each point.

## Results

| Sea-level ISA, nominal high lift | 3,300 nmi mission | 3,500 nmi mission | 81 t provisional takeoff limit |
| --- | ---: | ---: | ---: |
| Takeoff \(W/S\) | 5.41 kN/m² | 5.50 kN/m² | 6.41 kN/m² |
| Static takeoff \(T/W\) | 0.359 | 0.354 | 0.304 |
| Cruise minimum static takeoff \(T/W\) | 0.296 | 0.295 | — |
| Takeoff field length, target ≤ 2,300 m | 2,116 m | 2,229 m | 4,515 m |
| Second-segment climb, target ≥ 2.4% | 4.60% | 4.36% | 2.31% |
| Dispatch landing at 69 t, target ≤ 1,800 m | 1,780 m | 1,780 m | 1,780 m |

For the selected 124 m² wing, the engine-out path to 35 ft governs the nominal takeoff result. The stretch mission has 71 m of estimated takeoff margin and 20 m of dispatch landing margin at the common 69 t landing check mass. With the adverse high-lift inputs, its takeoff and landing estimates rise to 2,634 m and 1,945 m. At sea-level ISA+15 °C with nominal high lift they rise to 2,735 m and 1,844 m. At 5,000 ft ISA the stretch case also misses the second-segment screen. The 81 t point is a separate field check at the provisional structural takeoff mass. Its long takeoff estimate reflects weak engine-out excess thrust with the gear down, where the simplified airborne distance is especially sensitive to drag and thrust assumptions.

## Denver takeoff check

The Denver sensitivity below used the prior 126 m² wing at 5,434 ft pressure altitude, dry pavement, zero wind, and zero runway slope. The FAA publishes 12,000 ft for takeoff run, takeoff distance, and accelerate-stop distance on 16L. On 16R/34L it publishes 16,000 ft for all three. The analysis varies takeoff mass at fixed wing area and engine rating, then takes the lower mass limit imposed by available distance and by the 2.4% engine-out second-segment gradient. See *Aircraft Performance* (L4–5, slides 64–73 and 85–87). [FAA Aeronautical Information Publication, KDEN AD 2.13](https://www.faa.gov/air_traffic/publications/atpubs/aip_html/part3_ad_2.0_colorado.html)

| Nominal high lift | ISA | ISA +15 °C |
| --- | ---: | ---: |
| Takeoff mass limit on 12,000 ft, runway distance governs | 64.19 t | 63.76 t |
| Takeoff mass limit on 16,000 ft, engine-out climb governs | 65.18 t | 65.18 t |
| Engine-out climb at 68.59 t design mission takeoff mass | 1.77% | 1.77% |
| Engine-out climb at 69.72 t stretch mission takeoff mass | 1.57% | 1.57% |

At 69.72 t, the nominal estimate also exceeds 16,000 ft of runway in both temperature cases. The favorable and adverse high-lift inputs move the ISA+15 °C limit on the long runway from 63.52 to 66.00 t. The identical climb limits across temperatures come from the current engine lapse model. The speed schedule sets the same Mach at a given loading and pressure, and neither case reaches the model’s temperature break. Warmer air still raises true airspeed and increases runway distance. These results are a relative sizing check using the current engine model. Runway-slope effects, net obstacle clearance along the departure track, and comparison to an engine deck or manufacturer takeoff data remain open.

At fixed stretch-mission mass and wing loading, scaling static takeoff thrust with the same lapse correlation gives a minimum \(T/W\) of **0.378** on 16,000 ft at ISA+15 °C, governed by second-segment climb. That is about 129.4 kN per engine, up 7.2% from the baseline. On 12,000 ft the runway screen raises the minimum to **0.393**, or 134.4 kN per engine. These lower bounds precede the departure-specific obstacle check and any changes to engine mass or drag. For a twin, the net one-engine-inoperative path used in the obstacle check reduces the gross climb gradient by 0.8 percentage points. [14 CFR §25.115](https://www.law.cornell.edu/cfr/text/14/25.115) · [FAA AC 120-91A, Airport Obstacle Analysis](https://www.faa.gov/documentLibrary/media/Advisory_Circular/AC_120-91A.pdf)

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

## Matched-route fuel trades

Run `python3 -m Project3.trade-studies.fuel_trade` from the repository root with ESP Python. The script uses the [archived 126 m² reference CSM](../history/transport-126m2.csm) and writes [route comparisons](results/fuel/route_benchmarks.csv), [mass and performance sensitivities](results/fuel/sensitivity.csv), [cruise cases](results/fuel/cruise_sweep.csv), [wing cases](results/fuel/wing_sweep.csv), [corner checks](results/fuel/wing_refinement.csv), the [trade figure](results/fuel/fuel_trades.png), and an [input record](results/fuel/inputs.json). See *Trade Studies* (L18, slides 6–10, PDF pp. 25–29) and *Weight Closure & Sizing* (L14–15, slides 22–27 and 36).

### Comparison basis

The comparison uses 150 passengers at the project's 104.8 kg per passenger, or 15.72 t including bags, with the occupied load spread across the 175-seat cabin. Flights use the published equivalent still-air distances, so the model applies no second wind correction. It retains the published 20-minute taxi out, 10-minute taxi in, two engines at taxi idle, route-specific alternate distances, and 45-minute cruise reserve. The modeled alternates use a short FL060/Mach 0.38 profile. The project uses a fixed primary cruise altitude and Mach per run, while the published comparisons use long-range cruise and optimized altitude profiles. Block time accompanies fuel to show that profile difference. Each wing's closed 3,500 nmi takeoff mass sets its Raymer structural sizing input for the shorter missions. The airframe empty mass and empty CG are therefore fixed across routes for a given wing and empty-mass allowance. [Aircraft Commerce, issue 137, pp. 19–23](https://www.aircraft-commerce.com/wp-content/uploads/aircraft-commerce-docs/General%20Articles/2021/137_FLTOPS.pdf#page=4)

Block fuel is the primary trip fuel plus taxi-out and taxi-in fuel. Reserves contribute to takeoff and flight mass and are accounted for separately as ramp fuel. The reported gallons use the source's 6.55 lb/US gal conversion. The tank-capacity calculation retains its separate 800 kg/m³ density assumption. The available-seat distances use 175 installed seats for our aircraft and 160 in each published comparison cabin. The primary objective compares total gate-to-gate fuel at the matched carried payload. On BOS–MIA the A320neo's 2,115 US gal sets the 5% target at 2,009.25 US gal. [Aircraft Commerce, issue 137, pp. 19, 21, and 23](https://www.aircraft-commerce.com/wp-content/uploads/aircraft-commerce-docs/General%20Articles/2021/137_FLTOPS.pdf#page=6)

### Fuel and cruise results

| BOS–MIA case | Block fuel (US gal) | Savings vs. A320neo |
| --- | ---: | ---: |
| Baseline, 33.55 t operating empty mass | 1,945 | 8.05% |
| Add 5 t of operating empty mass | 2,023 | 4.36% |
| 44.3 t operating empty mass | 2,124 | −0.44% |
| Clean drag +5% | 2,021 | 4.47% |
| Airborne TSFC +5% | 2,039 | 3.61% |
| 44.3 t operating empty mass, drag and TSFC both +5% | 2,318 | −9.61% |

The fixed-geometry baseline clears the goal by about 65 US gal, but each upward perturbation shown is enough to miss it. At the incumbent-scale empty mass, the modeled fuel saving disappears. The short and long route checks show nominal savings of 10.1% on BOS–CVG and 9.1% on BOS–SEA, also using the 33.55 t empty estimate.

The lowest fuel in the cruise grid is **1,941 US gal at Mach 0.76 and FL320**, versus 1,945 US gal at Mach 0.78 and FL350. Block time increases from 213.2 to 214.8 minutes. Among runs at or below the A320neo's 208-minute block time, Mach 0.80 at FL320 gives **1,958 US gal in 207.5 minutes**. The speed and altitude sweep yields small fuel differences compared with the empty-mass, drag, and TSFC sensitivities.

### Wing results

Of the 25 ESP planforms, four pass the nominal 3,300 nmi performance screens. The **126 m², AR 10.17** baseline has the lowest BOS–MIA block fuel of those four, and it is the only sampled planform that also passes the 3,500 nmi screens. The unrestricted fuel minimum in the grid is **1,905 US gal** at **114 m² and AR 10.8**. For the 3,300 nmi design mission that wing needs 0.31 t more fuel than its tank ceiling allows, and its estimated dispatch landing distance is 1,888 m at 69 t. A smaller wing improves the comparison-route fuel result in this neighborhood at the expense of performance on the design mission.

The [wing fuel contours](results/fuel/wing_planform.png) and [closed takeoff mass contours](results/fuel/wing_takeoff_mass.png) share the constraint overlays, following *Trade Studies* (L18, slide 7, PDF p. 26). The dots identify the original 25 cases used for interpolation. The hatched region passes the interpolated 3,300 nmi screens and the orange outline encloses the corresponding 3,500 nmi region. The dashed 118 ft span boundary follows the geometric equation directly. Takeoff mass is the converged 3,500 nmi mission mass. It is a sizing diagnostic for comparing the structural-weight and fuel trade, while BOS–MIA block fuel is the objective.

### Lower-right corner checks

The interpolated fuel minimum within the nominal design and stretch screens is near **122.1 m² and AR 10.59**, at the landing-distance and span limits. Five additional ESP runs checked that neighborhood. Four pass both nominal mission screens. The best passing follow-up, marked by a diamond, uses **1,926.5 US gal** on BOS–MIA, saving **18.1 US gal (0.93%)** relative to the baseline. Its 3,500 nmi takeoff mass is **69.48 t**, versus **69.72 t** for the baseline.

That point is only **7.5 mm** below the 118 ft span limit and **0.87 m** below the 1,800 m dispatch landing target. The stretch fuel margin is **0.17 t** before additional tank-volume deductions. The adjacent 122.0 m² point exceeds the nominal landing target by about 0.15 m. These differences are smaller than the uncertainty in the field and tank assumptions. The **123 m², AR 10.50** case uses **1,930.5 US gal** and raises the landing and tank margins to about **10 m** and **0.34 t**. [Refined ESP cases](results/fuel/wing_refinement.csv)

### Selected 124 m² wing

The [working ESP geometry](../geometry/transport.csm) uses **124 m², AR 10.40**, and **35.91 m span**. It retains about 20 m of nominal dispatch landing margin at 69 t and 0.53 t of stretch-mission tank margin before additional deductions. BOS–MIA block fuel is about **1,935 US gal**, roughly 4.5 gal above the 123 m² candidate and 9.7 gal below the 126 m² reference. The chosen wing gains about 10 m of landing margin and 0.19 t of stretch fuel margin compared with the 123 m² wing.

The [selection sensitivity plot](results/fuel/wing_selection.png) compares the four shortlisted wings. At fixed braking and approach assumptions, the selected wing meets the 1,800 m landing target down to **\(C_{L,\max}=2.460\)**, compared with **2.480** for the 123 m² wing. It can also absorb a further **2.84% deduction from gross tank volume** after the modeled trapped fuel, compared with **1.84%** for the 123 m² wing. The fuel-volume calculation holds required mission fuel fixed, and the landing curves vary the maximum lift coefficient only. Run `python3 -m Project3.trade-studies.wing_selection` to regenerate the figure and [break-even table](results/fuel/wing_selection.csv).

### Trade assumptions

- **Mass, drag, and TSFC.** The empty-mass allowance acts at the calculated empty CG. Each case recloses the route with the same structural sizing inputs. The 44.3 t case adds the difference between that benchmark and the baseline's design-sized operating empty mass. The clean-drag sensitivity scales total clean drag by ±5%. The TSFC sensitivity scales airborne fuel flow by ±5% at matched thrust, including the alternate and cruise reserve. Taxi and the timed takeoff fuel allowance retain their baseline flows. The combined case applies both penalties using the benchmark-derived empty-mass allowance.
- **Cruise.** The grid varies Mach 0.76–0.80 and pressure altitude FL300–FL380. Each point closes at its own mission mass and keeps the climb, descent, and time penalties. The 3300 nmi and 3500 nmi design missions retain the Mach 0.78/FL350 requirement for the wing sweep. The 208-minute A320neo benchmark gives a reference for the time trade, with no added schedule constraint.
- **Wing.** Each area and aspect ratio pair sets span by \(b=\sqrt{AR\,S}\). Root and tip chords scale with \(S/b\), preserving the relative taper and kink location. ESP rebuilds the wing and its tanks with the existing spar planes. The center tank station and dimensions, fuselage, empennage, sweep, thickness ratios, and engine ratings remain fixed. The script closes BOS–MIA and both full-payload design ranges for each configuration. It checks tank capacity, span, clean lift, static stability, and nominal dry sea-level runway and engine-out performance at the resulting design weights. The landing check uses the provisional 69 t design landing mass. The wing sweep screens a fixed-engine family with common high-lift assumptions. Detailed flap design, pylon and gear installation checks, structural sizing, and actual usable tank volume remain open.
