# Project 3 design log

The design log records decisions, supporting evidence, model revisions, and verification for the written report. The [approved baseline](transport-baseline.csm) captures the geometry accepted after the fin revision. The [working model](../geometry/transport.csm) started as an identical copy and is the input for subsequent iterations.

## December 16, 2026

### Assignment and course precedent

Project 3 calls for a transonic transport that competes with the Boeing 737 and Airbus A320. The assignment leaves the numerical requirements to the designer and explicitly calls for compressibility and drag rise, high-bypass turbofan thrust and fuel consumption as functions of altitude and speed, and a quantitative comparison with the competitors. The Project 1 and 2 assignment briefs provide course precedent for trades, feasibility, mission modeling, and report coverage. This project uses its own geometry and analysis implementation.

The confirmed course references cover market requirements, aircraft geometry, performance, aerodynamics, propulsion, weight closure, trade studies, stability, landing gear, and transport design. Raymer’s *Aircraft Design: A Conceptual Approach*, §15.3.2, pp. 574–575 provides the cargo/transport component weight equations. Definitions and native units are on pp. 576–579.

### Market and requirements

The [market study](../market-requirements/market-and-requirements.md) selected the 737-8 and A320neo as direct benchmarks. The proposed aircraft carries 175 passengers and 18.34 t of design payload over 3,300 nmi still air with project reserves. Nominal cruise is Mach 0.78 at FL350. Preliminary dry field limits are 2,300 m at maximum takeoff weight and 1,800 m at maximum landing weight with the landing dispatch factor. The objective is 5% lower block fuel than the better incumbent on the matched Boston–Miami comparison mission. Published planning estimates support the initial comparison, and the field limits are provisional.

Course basis includes *The Aircraft Industry, Markets, and Requirements* (L1, slides 35–39 and 43–48), *Aircraft Performance* (L4–5, slides 48–49 and 64–76), and *Subsonic Transport Aircraft: Design, Regulation, and Cost* (L25–26, slides 3–5, 23–28, and 51–53).

### Geometry and approval

The initial configuration is a conventional low-wing twinjet with underwing nacelles. The 39.30 m fuselage houses a 175-seat single-aisle cabin with 16 premium and 159 economy seats. The wing has a 35.80 m span, a 126.0 m² gross reference area, 27° quarter-chord sweep, and 2° tip washout. ESP built both the baseline geometry and a test variant with modified wing span, area, sweep, and thickness.

The initial fin appeared too far forward. Its root leading edge moved from station 28.65 to 30.80 m and the root plane dropped from 1.40 to 1.00 m above fuselage centerline. The fin area is 24.5 m². The aft move increased the moment arm from 14.62 to 16.77 m and the volume coefficient from 0.079 to 0.091. ESP built the revised assembly, and 21 samples along the fin root chord line fell within the fuselage solid. The revised geometry was accepted as the project baseline. The [geometry notes](../geometry/geometry.md) and [drawing set](../geometry/geometry-layout.pdf) capture the dimensions and packaging assumptions at approval. Aerodynamic sections, gear placement, usable holds, and loaded-CG clearance remain preliminary.

Course basis includes *Aircraft Geometry* (L3, slides 19–23), *Aerodynamics* (L6–11, slides 24–28), *Stability, Control & Empennage Design* (L19, slides 19–21 and 25), and *Landing Gear* (L20, slides 6–14).

### Geometry and weights interface

ESP defines the geometry. Python consumes the CSM’s design parameters, derived outputs, and measured properties through pyCAPS. Weight-model inputs such as engine dry mass and systems assumptions belong with the analysis. The planned component statement pairs each weight with a station for the loaded CG calculation. Empirical component weights use provisional takeoff and landing weights until a mission fuel model supports closure. See *Weight Closure & Sizing* (L14–15, slides 14–20 and 22–27).

### Verified local Python

ESP 1.29 ships with Python 3.12.10 at `/Users/jadenherman/software/ESP129/Python-3.12.10/bin/python3`. The local `ESPenv.sh` adds the ESP bindings to `PYTHONPATH`. This interpreter imported pyCAPS, NumPy, SciPy, and Matplotlib. A temporary CAPS problem opened the approved geometry and returned a 35.8 m span, 126.0 m² wing area, and fin root at 30.8 m. The bare `python3` command in the checked shell resolved to Anaconda, so the verification used the explicit ESP executable.

### Project directories

The [project index](../README.md) records the discipline folders and the working ESP launch location. Market and geometry artifacts moved into their discipline folders. The baseline snapshot stays with the design history.

### First transport weight statement

The [weights model and results](../weights/README.md) implement Raymer §15.3.2 using geometry from pyCAPS. The working CSM now exports reference chord and tank-arm outputs and carries the cabin, baggage, and gear layout inputs. The baseline snapshot captures the original approved exterior. The initial limits are 81 t maximum takeoff, 69 t maximum landing, and 65 t maximum zero fuel. The calculation gives 33.62 t basic empty, 34.69 t operating empty, and 53.03 t zero fuel with 175 passengers. The empty CG is 25.7% MAC. Extreme partial loading gives 0.7–66.2% MAC, which defines the range to be screened by subsequent stability and loading analysis.

The raw operating empty estimate is about 22% below the matched-class aircraft in the comparison study. The discrepancy remains visible in the results. The 21 t usable fuel capacity is a provisional input. At 44.3 t operating empty, 18.34 t passenger payload and an 81 t takeoff limit would leave 18.36 t for usable fuel. [Aircraft Commerce, issue 137, p. 19](https://www.aircraft-commerce.com/wp-content/uploads/aircraft-commerce-docs/General%20Articles/2021/137_FLTOPS.pdf#page=2)

### Three-dimensional packaging

The working ESP model gained extended gear, fixed retracted gear reservations, seat and service solids, baggage holds, and wing and center tank envelopes. The forward hold was recessed around an initial 0.41 m³ overlap with the nose bay. The main strut length increased to 2.58 m to connect the gear pivots to the wing at the same ground datum and wheel stations. Static nacelle clearance is 0.56 m. The aft belly meets the ground at approximately 8.2° in a rigid pitch check about the main-wheel contact station, below the 15° guideline in *Landing Gear* (L20, slides 8–9).

The gross CAD tanks enclose 22.05 m³, equivalent to 17.64 t of fuel at 800 kg/m³ before deductions. This is about 3.36 t short of the assumed usable capacity. The weights model now reads the measured tank and baggage centroid stations and flags the volume discrepancy. The revised geometry produces 34.75 t operating empty and a loaded CG range of 0.9–66.3% MAC for the prior fuel input. The [geometry notes](../geometry/geometry.md) and [packaging views](../geometry/packaging-layout.png) record the findings.

### Native ESP nacelles

Replaced the lofted nacelle envelopes with the installed ESP `nacelle` UDF, following the manual and the shipped `nacelle_udf_1` example. The cowls are open through the bore and intersect the pylon envelopes. Static nacelle clearance is 0.54 m. The weights script measures 28.03 m² of exterior cowl area per side and locates each basic engine at an assumed station of 13.64 m instead of using the cowl centroid. The regenerated results give 34.76 t operating empty and 0.8–66.1% MAC for the same provisional loading case. [ESP User’s Manual, nacelle UDF](https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html#nacelle-udf)

### Clean cruise aerodynamics

The [clean aero model](../aerodynamics/README.md) combines ESP geometry, a Raymer parasite buildup, wing-body and tail moment balance, induced drag, and the course Korn strip wave-drag model. Existing CSM section dimensions are now named parameters or outputs for analysis. The 60, 70, and 75 t flight masses bracket reference cruise points. At Mach 0.78, FL350, 70 t, and 25% MAC, the supercritical technology assumption gives 41.3 kN drag and lift-to-drag ratio 16.6. The conventional wing sensitivity gives 52.0 kN and lift-to-drag ratio 13.2. The technology cases use the same geometry and do not establish measured airfoil performance. See *Aerodynamics* (L6–11, slides 13–28) and Raymer, *Aircraft Design: A Conceptual Approach*, pp. 397–400 and 416–425.

The cruise sweep was checked at fixed mass and altitude. The induced coefficient varies with the fourth inverse power of Mach because the required lift coefficient varies with the second inverse power of Mach. At 70 t the numerical Mach 0.60 result exceeds the preliminary clean lift-coefficient screen. That point remains in the CSV with its screen flag, and the plots show only points within the screen.

The [aero diagnostic figures](../aerodynamics/README.md#diagnostic-plots) add a fixed-lift Mach sweep, a spanwise cruise view, and a fixed-Mach drag polar using the existing model and assumptions.

### Turbofan thrust and fuel flow

The [propulsion model](../propulsion/README.md) represents two LEAP-1A26-class engines with public sea-level ratings of 120.64 kN takeoff and 118.68 kN maximum continuous per engine. It uses a generic high-bypass lapse correlation for altitude and Mach, a fuel schedule anchored to ICAO emissions test points, and a published altitude correction with a project-specific Mach multiplier. The course basis is *Propulsion* (L12–13, slides 17 and 26–33). The model notes record the detailed sources and limits.

At Mach 0.78, FL350, and 25% MAC, the supercritical-wing model requires 41.30 kN at 70 t. The estimated 47.35 kN of continuous thrust leaves 6.05 kN of margin, with 2,216 kg/h total fuel flow and TSFC of 0.526 lb/(lbf·h). Margin narrows to 3.72 kN at 75 t. The 70 t conventional-wing sensitivity requires 52.02 kN, exceeding the continuous rating by 4.67 kN. These are point-performance estimates with the current drag model and a generic thrust lapse.

The [engine performance figure](../propulsion/results/engine_performance.png) maps twin-engine thrust and TSFC against Mach and pressure altitude at maximum continuous rating. The plotted cruise marker identifies Mach 0.78 and FL350. The matched 70 t cruise value comes from the lower thrust setting required for level flight.

### Design mission weight closure and static margin

The [sizing model](../sizing/README.md) iterates Raymer operating empty mass against the simulated fuel needed for the primary route, 100 nmi alternate, 45-minute cruise reserve, and taxi. At 3,300 nmi and 18.34 t payload, the current geometry closes at 68.58 t takeoff mass with 17.06 t ramp fuel. The 17.54 t capacity ceiling after the trapped-fuel allowance leaves 0.48 t before further volume deductions. At 3,500 nmi the closure asks for 18.04 t ramp fuel, exceeding that ceiling by 0.50 t. The weight inputs remain preliminary, particularly the low predicted operating empty mass. See *Weight Closure & Sizing* (L14–15, slides 22–27 and 30–36).

The [primary mission plot](../sizing/results/mission.png) tracks fuel, CG, and preliminary longitudinal static margin. The full-payload CG travels from approximately 34.4 to 37.4% MAC across the sampled trajectory, and the minimum predicted margin is 32.1% MAC. The estimate includes wing-body and tail lift slopes with an assumed downwash gradient of 0.35. A separate fuselage pitching-moment slope and elevator authority remain unmodeled. See *Stability, Control & Empennage Design* (L19, slides 8–9 and 19–21).

## December 18, 2026

### Center tank enlargement for 3,500 nmi

Raised the center tank height from 0.500 to 0.745 m at the same station, footprint, and bottom elevation. ESP measured 5.42 m³ in the center tank, an increase of 1.78 m³. The full volume fits inside the fuselage and clears the modeled floor, holds, and gear bays. Comparison with the prior CSM found identical exterior wetted areas and centroid stations, wing tank volumes, and baggage geometry.

The [3,500 nmi closure](../sizing/results/stretch/summary.json) now gives 69.72 t at takeoff and 18.05 t ramp fuel, leaving 0.92 t below the 18.97 t usable upper bound. The [3,300 nmi closure](../sizing/results/summary.json) uses 17.06 t at the ramp and leaves 1.91 t below the same bound. The stretch case leaves 1.15 m³ for further volume deductions. Structural installation and expansion space remain preliminary. See *Weight Closure & Sizing* (L14–15, slides 30–35).

### Thrust and wing loading constraints

The [matching diagram](../trade-studies/README.md) screens both closed missions for cruise thrust, takeoff field, second-segment engine-out climb, and dispatch landing at 69 t. The 3,500 nmi mission passes the nominal sea-level ISA screen at 5.43 kN/m² and 0.353 static takeoff thrust-to-weight. The estimates are 2,246 m takeoff, 4.22% second-segment climb, and 1,760 m landing. The adverse high-lift case and the nominal ISA+15 °C case exceed takeoff and landing field targets. The separate provisional 81 t takeoff check exceeds the runway target and falls below 2.4% climb. The estimates use assumed flap lift and drag, fixed dry braking performance, and preliminary takeoff speed schedules. See *Trade Studies* (L18, slides 5–6) and *Aircraft Performance* (L4–5, slides 64–77 and 85–87).

The [Denver sensitivity](../trade-studies/README.md#denver-takeoff-check) uses 5,434 ft and the FAA’s 12,000 ft and 16,000 ft declared takeoff distances. The nominal high-lift case is runway-limited to 63.76 t on 12,000 ft at ISA+15 °C and climb-limited to 65.18 t on 16,000 ft. Both closed missions exceed the modeled Denver takeoff limits at full design fuel and payload. The check uses the installed conceptual thrust model and excludes a route-specific obstacle analysis.

### Matched-route fuel, cruise, and wing trades

The [BOS–MIA comparison](../trade-studies/README.md#matched-route-fuel-trades) uses 150 passengers, 1,272 nmi equivalent still-air distance, the source's 47 nmi alternate, and matched taxi times. The same airframe carries the same operating empty mass on every benchmark route. Its structural sizing mass comes from the closed 3,500 nmi mission. At 33.55 t operating empty mass the model burns 1,945 US gal, an 8.05% reduction from the A320neo estimate of 2,115 US gal. Independent increases of 5 t in empty mass, 5% in clean drag, or 5% in airborne TSFC each erase enough of that saving to miss the 5% goal. At the incumbent-scale 44.3 t operating empty mass the model burns 2,124 US gal. See *Trade Studies* (L18, slides 6–10) and *Weight Closure & Sizing* (L14–15, slides 22–27).

The lowest modeled fuel in the cruise grid is 1,941 US gal at Mach 0.76 and FL320, saving about 4 gal relative to the baseline at the expense of 1.5 minutes of block time. Mach 0.80 at FL320 gives 1,958 US gal in 207.5 minutes, close to the published benchmark's 208 minutes. The cruise trend is smaller than the fuel and empty-mass uncertainty.

ESP rebuilt a 25-point wing-area and aspect-ratio grid. Four combinations pass the nominal 3,300 nmi screens, and the 126 m², AR 10.17 baseline has the lowest comparison-route fuel among those four. It is the only sampled point that also passes the 3,500 nmi screens. The 114 m², AR 10.8 case uses less comparison-route fuel but misses the tank and landing limits for the design mission.

Five additional ESP cases bracketed the interpolated wing minimum near 122.1 m² and AR 10.59. That point passes both nominal mission screens and saves 18.1 US gal of BOS–MIA block fuel relative to the baseline. Its stretch-mission takeoff mass is 69.48 t. The landing margin is 0.87 m, span margin is 7.5 mm, and the remaining margin to the tank fuel ceiling is 0.17 t. The [takeoff mass contours and local checks](../trade-studies/README.md#lower-right-corner-checks) capture the weight benefit and the sensitivity to the active constraints.

### Selected 124 m² wing

Adopted 124 m² and AR 10.40 in the working ESP geometry. The span is 35.911 m, and the rescaled root and tip chords preserve taper. The center tank remains at station 15.004 m. Both main-gear pivots are inside the wing and both pylons intersect it. The [126 m² reference](transport-126m2.csm) preserves the pre-selection geometry for reproducing the trades.

The [selection sensitivity](../trade-studies/results/fuel/wing_selection.png) shows that the selected wing gives up 4.5 US gal on BOS–MIA relative to the 123 m² candidate and gains about 10 m of nominal landing margin and 0.19 t of fuel headroom. The 3,500 nmi mission closes at 69.60 t with 17.95 t ramp fuel. The modeled landing limit is met at sea-level ISA down to a landing lift coefficient of 2.460. The remaining 0.53 t of stretch fuel headroom corresponds to a 2.84% additional deduction from gross tank volume, after trapped fuel. The wing choice balances the nominal fuel result against the available margins, which still depend on the high-lift and tank assumptions.

### Gear audit and payload–range

The [gear audit](../geometry/geometry.md#landing-gear-and-rotation-audit) uses tessellated ESP surfaces and the existing wheel contacts. The aft fuselage first touches at 8.24° rigid pitch, falling to 7.56° under a 0.15 m clearance loss. The 5° roll check leaves 0.45 m at static extension. The primary mission CG gives 10.9–11.8% nose-wheel load, while raw partial-loading cases span 3.2–20.7%. At the nominal lift-off schedule the takeoff configuration would need about 0.96 additional trimmed lift coefficient at the rigid pitch limit. Rotation and elevator authority remain open. See *Landing Gear* (L20, slides 6–14) and *Aircraft Performance* (L4–5, slides 65–72).

The [payload–range diagram](../sizing/README.md#payloadrange-for-the-selected-wing) uses fixed operating empty mass and the closed 69.60 t stretch takeoff mass as a study cap. Full-payload range is 3,500 nmi at the CAD upper bound and with a further 2% gross tank-volume deduction. A 3% deduction reduces full-payload range to 3,494 nmi. The nominal zero-payload endpoint is 4,158 nmi with the same reserves. The 175-seat limit, takeoff cap, and usable tank volume shape the envelope. See *Weight Closure & Sizing* (L14–15, slide 23).

### Coupled gear layout and weight closure

The [gear sizing sweep](../sizing/README.md#coupled-landing-gear-sizing-sweep) kept the 124 m² wing station fixed and varied the main-wheel station, ride height, and aft fuselage loft. All 210 layouts closed the 3,500 nmi stretch case and the 3,300 nmi design mission using the resulting airframe sizing weight. The partial-loading analysis covers every passenger count and includes both controlled and unrestricted seating and baggage envelopes. Under the controlled loading policy, the baseline forward nose load reaches 15.25% in the zero-passenger, zero-usable-fuel case.

Two layouts reached the 15° compressed touchdown target while passing the static packaging checks. The lower-nose-load case reached 15.03° with the existing main station, +1.65 m ride height, and +0.30 m belly rise. It reached 15.53% nose load, had 13.44° tip-back clearance, and called for 2,336 m of nominal takeoff field length. The best touchdown clearance with both valid static packaging and compliant nose-load and tip-back geometry was 8.49°. Static margin stayed positive in this preliminary model. No layout passed all screens. The working geometry was retained and flap lift and elevator authority remain unresolved. *Landing Gear* (L20, slides 7–14) and *Stability, Control & Empennage Design* (L19, slides 8–9 and 19–21).

### Revised aft fuselage with tapered baggage hold

Built a separate [ESP candidate](../geometry/transport-aft-body.csm) using asymmetric superellipse sections and a higher tailcone closure. Kept the barrel cylindrical through the forward cabin and held the wing, engine, and tail stations. The aft hold starts 0.76 m farther forward and tapers toward the same aft wall. Its gross volume increased from 16.29 to 16.40 m³, retaining the existing 1,800 kg study allowance. Sampled cabin floor, aft service, aft hold, and fin-root positions fit the new skin. The lower-contour change raised compressed touchdown clearance from 7.56° to 12.57° at the original gear height.

The [24-layout follow-up](../geometry/geometry.md#aft-fuselage-and-tapered-hold-candidate) closed both missions for each layout. With 0.60 m more ride height, unchanged main-wheel station gave 15.01° of touchdown clearance and 17.08° of static tip-back, with 16.09% forward nose load. A 0.25 m forward main-wheel shift with 0.75 m more ride height gave 15.33° touchdown and 14.78% forward nose load, with 14.28° tip-back. All layouts passed the nominal sea-level field screen and the static packaging screen. None passed the combined ground and loading limits. The working CSM remains the reference. The conceptual aero model updates fuselage wetted area without modeling the separate drag of the upsweep. *Landing Gear* (L20, slides 7–14).

### V1 aft loft smoothing

Rounded the lower cross-sections by reducing the peak superellipse exponent from 5 to 2.7. Redistributed the section widths and crown and belly heights to smooth the transition into the tailcone. The tapered hold and attachment stations were retained. The [rerun](../geometry/results/aft-body/gear_layouts.csv) passed the same interior fit, static packaging, and nominal field checks. Across the 24 matching layouts, compressed touchdown clearance changed by at most 0.21° and the stretch closure masses varied by about 10 kg. At the original main-wheel station and 0.60 m higher ride height, the rounded body gives 15.16° compressed touchdown, 17.11° static tip-back, and 16.10% forward nose load. No layout passed the combined ground and loading screens.

Designated the rounded [aft-body model](../geometry/transport-aft-body.csm) **V1** because it revises the outer mold line. The original [124 m² configuration](../geometry/transport.csm) is the baseline for this comparison. V1 identifies the geometry revision while gear sizing remains open.

### V1 ride height selected

Set the V1 ESP model to open with 0.60 m more static ride height, using a 2.55 m nose strut and a 3.146 m main strut while retaining the baseline wheel stations and attachment heights. The selected geometry gives 15.16° of compressed touchdown clearance, 17.11° of static tip-back, and a modeled 2,250 m nominal sea-level takeoff field length. The working design carries 16.10% peak forward nose load as a provisional trade against the course's 15% guideline. The controlling modeled case is zero passengers with full usable tanks. With the wheel stations fixed, 15% would require the forward CG to be at or aft of station 17.40 m, about 0.17 m aft of the controlling case. The dry zero-passenger case is also forward of that target, so a fuel cap alone would leave some ground loading cases above 15%. See *Landing Gear* (L20, slides 7–10 and 14).

### V1.01 forward nose gear

Preserved the V1 outer mold line and ride height. Moved the nose wheels 1.35 m forward to station 3.30 m and lengthened the bay to 3.22 m. Verified that the actual ESP bay solid and its 25 mm clearance box fit the nose. The bay terminates 0.23 m ahead of the forward hold and the gross forward hold volume is 17.75 m³. The aft-folded strut and tire dimensions fit the static envelope. Retraction motion and loads remain open.

The [nose gear sweep](../geometry/results/nose-gear/layouts.csv) gives 15.16° compressed touchdown clearance, 17.29° static tip-back, and 9.71–14.87% nose loading for the controlled case. V1.01 closes the stretch mission at 69.86 t and calls for 2,252 m of nominal sea-level takeoff field length. The unrestricted load cases still exceed the course limits. See *Landing Gear* (L20, slides 7–14).

Reviewed [LCsolver integration](../sizing/lcsolver.md) as a parallel comparison to the direct trades, using the same geometry, weights, aero, propulsion, sizing, and mission evaluator.

### V1.01 takeoff rotation screen

Integrated the pitch moment about the main tires using the measured V1.01 clearance, closed aircraft mass, CG and thrust deck. Bracketed the unmeasured takeoff flap lift, flap pitching moment, downwash, and elevator effectiveness. The [nominal full-payload result](../sizing/results/takeoff-rotation/summary.csv) is 2.09 s to modeled liftoff at 143.4 kt and 10.75° pitch, with 4.42° remaining to tail contact. The forward-CG full-fuel ferry case needs 13.6° nominal up elevator to unload the nose at its scheduled rotation speed and lifts off about 5.5 kt above its scheduled liftoff speed. All six assumed cases clear first contact. The field calculation retains its two-second rotation convention. Takeoff flap and elevator data and pitch inertia remain preliminary. Gear retraction is outside the conceptual project scope. See *Aircraft Performance* (L4–5, slides 64–70) and *Landing Gear* (L20, slides 7–10).

### LCsolver mission pilot

Installed the pinned LCsolver package and IPOPT with CyIpopt and PyNumero ASL into the local ESP-compatible environment. Ran its black-box solver against the existing V1.01 BOS–MIA mission closure for Mach 0.76–0.80 at FL350. The solver returned Mach 0.7675, and an independent mission rerun gave 5,739.60 kg of block fuel, about 3.28 kg below Mach 0.78 with 2.30 minutes of additional block time. The nearby direct evaluations support the local comparison. LCsolver reported a sensitivity warning. The pilot leaves geometry and its structural sizing mass fixed. [Setup and results](../sizing/lcsolver.md)

### Airfoil screening and LCsolver wing sizing

Extracted [V1.01 section design targets](../aerodynamics/airfoil-selection.md) from the full-payload 3,300 nmi cruise. The sampled stations span section lift coefficients of about 0.48–0.69 and Reynolds numbers of 13–29 million. Started the transonic shortlist with NASA SC(2)-0612 and SC(2)-0610, with SC(2)-0412 as a same-thickness lower-lift comparison inboard. The geometry and airfoil performance model continue to use the original sections for this sizing comparison. See *Aerodynamics* (L6–11, slide 28) and [NASA TP-2969](https://ntrs.nasa.gov/citations/19900007394).

The independent [LCsolver wing sizing study](../sizing/lcsolver.md#wing-sizing-on-v101) generated a 12-point grid from V1.01 and optimized wing area and aspect ratio with the same shared physics and mission code. A direct ESP and mission rerun verified the 122.034 m², AR 10.5996 candidate at 5,716.26 kg matched-route block fuel, a 26.61 kg saving relative to V1.01. Its stretch mass is 69.743 t and nominal takeoff is 2,243 m. Its span is 1 mm under the airport limit, landing is essentially at the 1,800 m limit, and remaining tank fuel is 161 kg. The ESP candidate is a separate comparison geometry.

### Independent twinjet optimization

Created a separate [clean-sheet ESP and LCsolver study](../optimization/clean_sheet/README.md) driven by the project requirements and shared aircraft physics. Its geometry and input sweep use no traditional CSM, generated study results, or prior optimizer point. The 65 direct designs gave 13 preliminary passes, followed by LCsolver and six neighboring direct checks. The verified result used 122.056 m² wing area and AR 10.5965, closed at 69.17 t for 3,500 nmi, and burned 1,935 US gal on the matched route. Span and nominal landing were nearly at their limits. The optimized model and all generated results remain in the independent study folder.

### V1.02 pylon revision and comparison

Scaled the V1.01 installation to the independent twinjet's pylon section dimensions and 1.65 m stagger, with offsets set for the V1.01 wing and nacelles. Saved the resulting [V1.02 CSM](../geometry/transport-v1.02.csm). ESP confirmed wing and cowl intersection on both sides and built the full display model. The pylon wetted area fell from 9.83 to 8.16 m². The shared mission model predicts 1,928.07 US gal on BOS–MIA, 4.89 US gal below V1.01.

The [matched comparison](../sizing/configuration-comparison.md) includes both traditional geometry revisions and the exported independent design. The independent twinjet passes the nominal modeled sizing, field, and controlled gear checks with 3 mm of span margin and effectively zero nominal landing margin. Hot/high performance, unrestricted loading, and fuel-model sensitivity remain material qualifications. The independent optimization inputs and outputs remain separate.

### V1.02 pylon root fit

Shortened the V1.02 lower pylon chord to 2.01 m and inclined it 7.2° down toward the nacelle exit. Blended the widened lower section through an intermediate section into the existing upper attachment. ESP found positive wing and cowl overlap on both sides, and every sampled root vertex and triangle centroid was inside the cowl wall. The [rerun](../sizing/configuration-comparison.md) retains the nominal sizing checks and gives 1,929.17 US gal of BOS–MIA block fuel. The airframe geometry outside the pylons was retained.

### V1.02 airfoil screening

Retained the clean-sheet optimizer as an independent sizing cross-check for the report. The similar matched-route fuel and wing sizing support the traditional design under the shared physics and mission assumptions. The direct fuel comparison is smaller than changes in the drag and fuel-flow sensitivity cases.

Screened V1.02 at Mach 0.78 and FL350 across the full-payload 3,300 nmi cruise. Provisionally selected NASA SC(2)-0612 for the root and kink and SC(2)-0610 for the tip. Built a separate ESP candidate with fitted Kulfan sections at the existing thickness targets and kept V1.02 active. The candidate adds 0.465 m³ of gross wing tank volume and retains positive pylon overlap. Both main-gear pivots fall about 18 mm outside the wing skin. The gear fit and section-specific transonic and low-speed aerodynamics remain open. See *Aerodynamics* (L6–11, slides 25–28) and the [airfoil screening results](../aerodynamics/airfoil-selection.md).

### V1.03 wing airfoil loft

Saved the screened NASA SC(2) loft as [V1.03](../geometry/transport-v1.03.csm). The revision carries forward the gear fit result from the screening study, with both main-gear pivots roughly 18 mm outside the wing skin.

### Aero, controls, and flight envelope

Compared V1.03 and the independent twinjet using each airframe's closed cruise-entry and stretch mass. Added clean and high-lift speed sweeps, design-mission tail force and trim drag, an airspeed and rudder-effectiveness sensitivity for one-engine yaw balance, updated takeoff rotation, and the clean climb and maneuver envelopes. At cruise-entry mass, service ceilings are about 38,700 ft and 38,500 ft. The screened minimum sustained radius grows from about 1.1 km at sea level to about 6 km at FL350.

Both nominal forward-CG rotation cases and steady pitch screens pass their assumed limits. The aft-CG engine-out yaw screen at V2 asks for 32.1° on V1.03 and 33.3° on the independent twinjet against a 25° nominal rudder travel assumption. The result leaves directional control open while the field model continues to report separate climb-gradient estimates. The NASA donor loft remains provisional in section aerodynamics. [Methods and results](../sizing/flight-envelope.md).
