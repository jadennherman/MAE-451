# Working geometry

The working transport is a low-wing twinjet with underwing nacelles, a conventional tail, and a 175-seat single-aisle cabin. The [ESP model](transport.csm) contains the selected 124 m² wing, exterior, extended gear, and internal packaging solids. The [three-view drawing](geometry-layout.pdf) records the original 126 m² baseline. The [packaging views](packaging-layout.png) predate the center-tank enlargement and wing selection. Coordinates are in meters, with fuselage station measured aft from the nose, lateral position positive to starboard, and height positive above the fuselage centerline.

## Outer geometry

| Item | Baseline |
| --- | --- |
| Fuselage | 39.30 m long, 4.02 m outside diameter, 3.70 m assumed clear cabin width |
| Wing | 124.0 m² gross reference area, 35.91 m span, aspect ratio 10.40 |
| Wing planform | 27° quarter-chord sweep, 5° dihedral, kink at 35% semispan |
| Wing chords | 6.08 m root, 3.85 m kink, 1.42 m tip |
| Wing sections | 13%, 11.5%, and 10% thickness-to-chord from root to tip, with 2° tip washout |
| Wing mean aerodynamic chord | 3.95 m, with quarter-chord at fuselage station 17.51 m |
| Horizontal tail | 34.0 m², 12.51 m span, 32° quarter-chord sweep |
| Vertical tail | 24.5 m², 6.15 m above its root, 38° quarter-chord sweep, root leading edge at station 30.80 m |
| Nacelles | 4.30 m long, approximately 2.32 m maximum exterior diameter, centers at ±5.10 m spanwise |
| Airport envelope | 35.91 m span, 10.90 m overall height with the assumed static ground plane |

The wing uses two trapezoidal panels per side. The model derives the kink chord from the gross reference area, span, kink location, and endpoint chords. The quarter-chord line defines sweep, and the mean aerodynamic chord is calculated by integrating the squared local chord across both panels. The sweep and thickness distribution are initial transonic design choices. The NACA sections provide CAD surfaces for the loft until the transonic airfoil and drag-rise analysis is available. See *Aircraft Geometry* (L3, slides 19–23) and *Aerodynamics* (L6–11, slides 24–28).

Using quarter-chord-to-quarter-chord moment arms, the horizontal and vertical tail arms are approximately 16.99 m and 16.79 m. The corresponding tail volume coefficients are 1.18 and 0.092. The fin root runs from station 30.80 to 36.84 m, with its chord line inside the fuselage at the attachment plane. Areas and tail stations are first estimates for the subsequent trim, static-margin, and engine-out control checks. See *Stability, Control & Empennage Design* (L19, slides 19–21 and 25).

Each cowl is generated with ESP's `UDPRIM nacelle` from a NACA section and circular inlet and exit stations. The bore runs through the cowl. The projected outside diameter is 2.32 m and the outer wetted area is 28.03 m² per nacelle. A solid-intersection check confirmed contact at both pylon-to-cowl joints. The 4.30 m nacelle length and engine installation stations are conceptual inputs. [ESP User’s Manual, nacelle UDF](https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html#nacelle-udf)

## Internal arrangement and ground clearance

- **Main deck.** The CAD model has 175 individual seat envelopes, a floor, a flight-deck envelope, and forward and aft service blocks. Four 2–2 premium rows at 38 in pitch give 16 seats. Twenty-six 3–3 economy rows at 31 in pitch and a final three-seat row give 159 economy seats. All seat and service-envelope corners sampled in the fit check were inside the fuselage. The seat solids preserve aisle width and the overwing exit gap. Exit sizing and interior certification remain outside the packaging check.
- **Lower deck.** The forward and aft baggage solids have gross volumes of **17.27 m³** and **16.29 m³**. The original nose gear bay overlapped the forward hold by 0.41 m³. The revised hold has a recess around the bay with a 25 mm packaging allowance. A Boolean check found no volume overlap between the revised hold and bay. The gross hold volumes do not establish usable baggage capacity.
- **Landing gear.** The extended model includes struts, axles, and two nose and four main tires. Wheel stations are 4.65 m and 19.65 m, with a 7.60 m main track. The main strut length is **2.58 m**. The tires touch the z = −3.75 m plane and the lowest point on the nacelle lies **0.54 m** above it. The orange bay solids reserve space for stowage. See the [gear audit](#landing-gear-and-rotation-audit) for pitch, roll, and loading results. Detailed retraction motion remains outside the packaging check.
- **Fuel tanks.** The selected wing tanks enclose **17.81 m³** between the wing skin and the 18% and 69% chord spar planes, from the fuselage edge to 80% semispan. The center tank remains **5.42 m³** at station 15.004 m and 25 mm below the modeled floor underside. In total, the **23.22 m³ gross envelope** holds the equivalent of **18.58 t** at 800 kg/m³, or an **18.48 t** usable upper bound after the 100 kg trapped allowance. Structure and expansion space remain to be deducted. See *Weight Closure & Sizing* (L14–15, slides 30–31).

ESP verified that the selected wing encloses both main-gear pivots. Each pylon intersects its wing by approximately 0.102 m³. These checks verify contact in the CAD layout. Structural attachment and gear motion remain to be resolved.

The display switches `showCabin`, `showBaggage`, `showFuelTanks`, `showExtendedGear`, and `showGearBays` are in ESP’s configuration parameters. A value of 1 includes that set of solids when the model is built. Hide the fuselage body in ESP to inspect the interior. Setting all five switches to 0 leaves the ten exterior bodies while retaining tank and baggage measurements as output parameters. To rebuild with ESP, run `serveESP transport.csm -batch` from the geometry directory.

## Landing gear and rotation audit

Run `python3 -m Project3.geometry.gear_audit` from the repository root using ESP Python. The [gear figure](results/gear/gear_audit.png) uses the exterior CAD surfaces and the wheel-contact stations. Pitch rotates about the main-gear ground line, and roll uses the outboard main tire tread center on the lowered side. The 0.15 m and 0.30 m cases offset the airframe toward the ground to show clearance sensitivity. They are illustrative clearance losses. A landing or rotation simulation would also need strut dynamics and the actual height and orientation of the airframe. See *Landing Gear* (L20, slides 6–14).

| Assumed clearance loss | First pitch contact | First roll contact | Minimum clearance at 5° roll |
| --- | ---: | ---: | ---: |
| 0 m | 8.24° · fuselage | 16.96° · wing | 0.446 m |
| 0.15 m | 7.56° · fuselage | 16.39° · wing | 0.296 m |
| 0.30 m | 6.88° · fuselage | 12.00° · nacelle | 0.147 m |

The pitch clearance falls below the lecture’s 15° touchdown guideline. At the stretch takeoff mass the nominal field model assumes \(C_{L,\max,TO}=2.0\) and \(V_{LO}=1.10V_S\), so the implied lift coefficient at lift-off is **1.65**. The clean trimmed lift relation gives **0.70** at the rigid contact angle and **0.64** with 0.15 m of lost clearance. Achieving the scheduled lift-off speed before contact would require about **0.96–1.01** additional trimmed lift coefficient in those two cases. This is the required increment to check against flap and elevator performance. The actual takeoff flap lift-to-pitch relation, elevator authority, and wheel-unloading dynamics remain open, so the nominal runway screen alone leaves rotation feasibility unresolved. [Rotation lift screen](results/gear/rotation_lift_screen.csv). See *Aircraft Performance* (L4–5, slides 65–72).

The [nose load check](results/gear/nose_loading.csv) gives **10.9–11.8%** for the 3,300 nmi mission CG range and **3.2–20.7%** for the existing raw partial-loading envelope. The course guideline is 8–15%. The raw envelope uses the standalone weights assumptions, including its provisional fuel input. It screens loading extremes rather than allowed dispatch cases. The [CG height sensitivity](results/gear/cg_height_sensitivity.csv) varies assumed CG height from 2.5 to 4.5 m above ground because the weights model provides longitudinal CG only. At a representative 3.75 m height, the aft mission CG has **23.6°** tip-back clearance. The raw aft CG has **7.3°**, below both the 15° guideline and the rigid pitch-contact angle. The largest overturn angle in the tested height and loading bracket stays below the diagram’s 63° criterion. The report should carry these as static geometric screens. See *Landing Gear* (L20, slides 7–14).

## V1 aft fuselage and tapered hold

V1 is the first revised outer mold line (OML) in the 124 m² gear-layout study. [transport.csm](transport.csm) is the comparison baseline for that study, and [transport-aft-body.csm](transport-aft-body.csm) is the V1 model. The earlier 126 m² layouts remain part of the wing-selection history.

ESP's `supell` primitive lets the V1 loft raise the belly independently of the crown and retain width near the cabin floor. Lower-section exponents peak at 2.7 to keep the cross-sections closer to elliptical, and the crown and belly stations progress gradually through the upsweep. The tailcone closes higher while the wing, engine, and empennage stations retain their working values. The aft hold starts at 21.24 m, 0.76 m farther forward, and its floor rises toward the original aft wall at 28.70 m. Gross aft hold volume is 16.40 m³ versus 16.29 m³ before the change. The forward hold remains at 17.27 m³. The sizing model retains the assumed 1,800 kg allowance per hold. Gross geometric volume alone leaves usable baggage capacity and loading access unverified.

Sampled ESP containment checks covered the cabin floor, aft galley and lavatory envelopes, tapered hold, and fin root. The model builds with the gear bays, fuel envelopes, cabin, and extended gear visible. Run `python3 -m Project3.geometry.aft_body_study` with ESP Python to regenerate the [shape and gear-angle figure](results/aft-body/aft_body.png) and [coupled sizing table](results/aft-body/gear_layouts.csv). **The V1 CSM opens at the selected 0.60 m higher ride height and original wheel stations.** Sweep coordinates remain relative to the baseline ride height. The 24 evaluated layouts vary ride height and the main-wheel station. The study uses the same loading policy, closure, high-lift, and static stability assumptions as the [gear sizing sweep](../sizing/README.md#coupled-landing-gear-sizing-sweep). The mission model updates wetted area and mass moments. It has no separate upsweep drag correlation. *Landing Gear* (L20, slides 7–14).

At the original gear stations and height, compressed touchdown clearance increased from 7.56° to 12.78°. The selected configuration reaches 15.16° at touchdown and 17.11° static tip-back. Its forward nose load of 16.10% is a provisional design trade above the course guideline. Moving the mains 0.25 m forward and raising ride height 0.75 m gave 15.46° at touchdown and 14.80% forward nose load, with tip-back falling to 14.31°. All 24 layouts passed the static packaging and nominal field screens. None met all the ground-angle and loading checks together. The selected case closes at 69.85 t for the 3,500 nmi mission and gives a preliminary minimum controlled-envelope static margin of 31.3% MAC. Takeoff flap lift and elevator authority are open.

## V1.01 forward nose gear

The V1 family uses the rounded aft-body outer mold line. Minor revisions record changes to the layout within that geometry family. [V1.01](transport-v1.01.csm) retains V1 and its 0.60 m ride-height increase as the reference, moves the nose wheels from station 4.65 to 3.30 m, and lengthens the nose bay from 2.67 to 3.22 m. The main wheels stay at station 19.65 m.

Run `python3 -m Project3.geometry.nose_gear_study` with ESP Python for the [station sweep](results/nose-gear/layouts.csv). The analysis recalculates the nose-gear CG moment, forward hold geometry and mass station, weight closure, and CG envelopes for each trial. The bay check uses EGADS solid intersections with a 25 mm clearance box. The station, axle and strut lengths, and tire dimensions also screen a simple aft-folded envelope. This is an envelope check. Detailed retraction is outside the conceptual scope. *Landing Gear* (L20, slides 7–14).

V1.01 passes the three course guidelines for the controlled loading envelope. Compressed touchdown clearance is 15.16°, static tip-back is 17.29°, and nose gear load ranges from 9.71% to 14.87%. Station 3.40 m also passes at 14.95% peak nose load. Station 3.30 m was selected for a little more margin while retaining 0.23 m between the enlarged bay and the forward hold. Recovering the nose recess increases forward hold gross volume from 17.27 to 17.75 m³. The unrestricted seating and baggage extremes still fall outside the nose-load limits. Stretch takeoff mass closes at 69.86 t, with a nominal sea-level takeoff field estimate of 2,252 m. Takeoff flap and elevator assumptions are tracked in the rotation analysis.

## V1.02 pylons

[V1.02](transport-v1.02.csm) retains the optimized-style upper pylon section and uses a 2.01 m, 7.2° inclined lower section sized to the V1 nacelle. ESP blends three airfoil sections from the slightly wider foot to the wing. The lower cap stops ahead of the cowl exit and the cowl contains every sampled vertex and triangle centroid on both root caps. The remaining exterior bodies, tank outputs, and seating coordinates match V1.01. See the [matched configuration comparison](../sizing/configuration-comparison.md) for the mission and field screens.

## V1.03 wing airfoil loft

[V1.03](transport-v1.03.csm) installs the screened NASA SC(2)-0612 root and kink sections and SC(2)-0610 tip sections. The loft preserves V1.02's planform, twist, and section thickness targets. Both main-gear pivot points lie about 18 mm outside the revised lower wing skin. The [airfoil screening notes](../aerodynamics/airfoil-selection.md) record the geometry checks and provisional aerodynamic assumptions.
