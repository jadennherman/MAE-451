# Baseline geometry

The first sizing candidate is a low-wing twinjet with underwing nacelles, a conventional tail, and a 175-seat single-aisle cabin. The [ESP model](transport.csm) contains the exterior bodies. The [geometry and cabin drawings](geometry-layout.pdf) show the model in three views and the preliminary internal arrangement. Coordinates are in meters, with fuselage station measured aft from the nose, lateral position positive to starboard, and height positive above the fuselage centerline.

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
| Nacelles | 4.30 m long, approximately 2.29 m maximum exterior diameter, centers at ±5.10 m spanwise |
| Airport envelope | 35.80 m span, 10.90 m overall height with the assumed static ground plane |

The wing uses two trapezoidal panels per side. The model derives the kink chord from the gross reference area, span, kink location, and endpoint chords. The quarter-chord line defines sweep, and the mean aerodynamic chord is calculated by integrating the squared local chord across both panels. The sweep and thickness distribution are initial transonic design choices. The NACA sections provide CAD surfaces for the loft until the transonic airfoil and drag-rise analysis is available. See *Aircraft Geometry* (L3, slides 19–23) and *Aerodynamics* (L6–11, slides 24–28).

Using quarter-chord-to-quarter-chord moment arms, the horizontal and vertical tail arms are 16.97 m and 16.77 m. The corresponding tail volume coefficients are 1.14 and 0.091. The fin root runs from station 30.80 to 36.84 m, with its chord line inside the fuselage at the attachment plane. Areas and tail stations are first estimates for the subsequent trim, static-margin, and engine-out control checks. See *Stability, Control & Empennage Design* (L19, slides 19–21 and 25).

## Internal arrangement and ground clearance

- **Main deck.** Four 2–2 premium rows at 38 in pitch give 16 seats. Twenty-six 3–3 economy rows at 31 in pitch and a final three-seat row give 159 economy seats. The schematic reserves forward and aft galley and lavatory zones and an overwing exit zone. The cabin clear width is an assumed interior dimension.
- **Lower deck.** Forward and aft baggage holds flank the center wing box and main gear bay. The arrangement allocates space for passenger bags. Usable baggage volume, exit sizing, pressure bulkheads, and structural and systems packaging still need to be checked.
- **Landing gear.** The drawing places the nose and main gear stations at 4.65 m and 19.65 m. The assumed ground plane at z = −3.75 m gives 0.56 m of static nacelle clearance in the CAD envelope. Verify that margin with strut compression and roll, and determine gear track, rotation clearance, and nose loading from the loaded CG envelope. See *Landing Gear* (L20, slides 6–14).

The ESP model is a multi-body assembly for layout and geometric trades. Nacelles are outer envelopes, and high-lift devices, controls, gear solids, and flow-through ducts are future geometry. Edit the `despmtr` entries in `transport.csm` for geometry trades. To rebuild with ESP, run `serveCSM transport.csm -batch` from the geometry directory.
