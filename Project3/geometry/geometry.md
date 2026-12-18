# Baseline geometry

The first sizing candidate is a low-wing twinjet with underwing nacelles, a conventional tail, and a 175-seat single-aisle cabin. The [ESP model](transport.csm) contains the exterior, extended gear, and internal packaging solids. The [three-view drawing](geometry-layout.pdf) records the exterior baseline. The [packaging views](packaging-layout.png) show the cabin, holds, tanks, and gear before the center tank height revision. Coordinates are in meters, with fuselage station measured aft from the nose, lateral position positive to starboard, and height positive above the fuselage centerline.

## Outer geometry

| Item | Baseline |
| --- | --- |
| Fuselage | 39.30 m long, 4.02 m outside diameter, 3.70 m assumed clear cabin width |
| Wing | 126.0 m² gross reference area, 35.80 m span, aspect ratio 10.17 |
| Wing planform | 27° quarter-chord sweep, 5° dihedral, kink at 35% semispan |
| Wing chords | 6.20 m root, 3.93 m kink, 1.45 m tip |
| Wing sections | 13%, 11.5%, and 10% thickness-to-chord from root to tip, with 2° tip washout |
| Wing mean aerodynamic chord | 4.02 m, with quarter-chord at fuselage station 17.52 m |
| Horizontal tail | 34.0 m², 12.51 m span, 32° quarter-chord sweep |
| Vertical tail | 24.5 m², 6.15 m above its root, 38° quarter-chord sweep, root leading edge at station 30.80 m |
| Nacelles | 4.30 m long, approximately 2.32 m maximum exterior diameter, centers at ±5.10 m spanwise |
| Airport envelope | 35.80 m span, 10.90 m overall height with the assumed static ground plane |

The wing uses two trapezoidal panels per side. The model derives the kink chord from the gross reference area, span, kink location, and endpoint chords. The quarter-chord line defines sweep, and the mean aerodynamic chord is calculated by integrating the squared local chord across both panels. The sweep and thickness distribution are initial transonic design choices. The NACA sections provide CAD surfaces for the loft until the transonic airfoil and drag-rise analysis is available. See *Aircraft Geometry* (L3, slides 19–23) and *Aerodynamics* (L6–11, slides 24–28).

Using quarter-chord-to-quarter-chord moment arms, the horizontal and vertical tail arms are 16.97 m and 16.77 m. The corresponding tail volume coefficients are 1.14 and 0.091. The fin root runs from station 30.80 to 36.84 m, with its chord line inside the fuselage at the attachment plane. Areas and tail stations are first estimates for the subsequent trim, static-margin, and engine-out control checks. See *Stability, Control & Empennage Design* (L19, slides 19–21 and 25).

Each cowl is generated with ESP's `UDPRIM nacelle` from a NACA section and circular inlet and exit stations. The bore runs through the cowl. The projected outside diameter is 2.32 m and the outer wetted area is 28.03 m² per nacelle. A solid-intersection check confirmed contact at both pylon-to-cowl joints. The 4.30 m nacelle length and engine installation stations are conceptual inputs. [ESP User’s Manual, nacelle UDF](https://flexcompute.github.io/EngineeringSketchPad/EngSketchPad/ESP/ESP-help.html#nacelle-udf)

## Internal arrangement and ground clearance

- **Main deck.** The CAD model has 175 individual seat envelopes, a floor, a flight-deck envelope, and forward and aft service blocks. Four 2–2 premium rows at 38 in pitch give 16 seats. Twenty-six 3–3 economy rows at 31 in pitch and a final three-seat row give 159 economy seats. All seat and service-envelope corners sampled in the fit check were inside the fuselage. The seat solids preserve aisle width and the overwing exit gap. Exit sizing and interior certification remain outside the packaging check.
- **Lower deck.** The forward and aft baggage solids have gross volumes of **17.27 m³** and **16.29 m³**. The original nose gear bay overlapped the forward hold by 0.41 m³. The revised hold has a recess around the bay with a 25 mm packaging allowance. A Boolean check found no volume overlap between the revised hold and bay. The gross hold volumes do not establish usable baggage capacity.
- **Landing gear.** The extended model includes struts, axles, and two nose and four main tires. Wheel stations are 4.65 m and 19.65 m, with a 7.60 m main track. The main strut length increased from 2.45 m to **2.58 m** to put both modeled pivot points inside the wing while keeping the wheel stations and the z = −3.75 m ground plane. The tires touch that plane and the lowest point on the revised nacelle is **0.54 m** above it. A pitch sweep of the fuselage outline about the fixed main-wheel contact station gives first aft-belly contact at approximately **8.2°**, below the 15° course guideline. The orange bay solids reserve space for stowage. Retraction motion, working clearances, and strut compression are outside this check. See *Landing Gear* (L20, slides 6–14).
- **Fuel tanks.** The wing tanks enclose **18.42 m³** between the wing skin and the 18% and 69% chord spar planes, from the fuselage edge to 80% semispan. The center tank retains its 2.36 m by 3.08 m footprint and grows from 0.500 to **0.745 m** tall, increasing its volume from 3.63 to **5.42 m³**. Its top lies 25 mm below the modeled floor underside. A solid intersection verified that the tank is inside the fuselage. Its bounding box clears the forward hold by 24 mm and is separate from the other hold, both gear bays, and both wing tanks. The **23.83 m³ gross envelope** gives a **19.07 t** gross fuel equivalent at 800 kg/m³, or an **18.97 t** usable upper bound after the 100 kg trapped allowance. Structure and expansion space remain to be deducted. See *Weight Closure & Sizing* (L14–15, slides 30–31).

The display switches `showCabin`, `showBaggage`, `showFuelTanks`, `showExtendedGear`, and `showGearBays` are in ESP’s configuration parameters. A value of 1 includes that set of solids when the model is built. Hide the fuselage body in ESP to inspect the interior. Setting all five switches to 0 leaves the ten exterior bodies while retaining tank and baggage measurements as output parameters. To rebuild with ESP, run `serveESP transport.csm -batch` from the geometry directory.
