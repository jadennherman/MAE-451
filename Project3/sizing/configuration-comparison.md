# V1.01, V1.02, and independent twinjet comparison

[V1.02](../geometry/transport-v1.02.csm) retains the V1.01 wing, fuselage, tail, engine positions, cabin, tanks, and landing gear. Its pylon uses a 2.01 m lower chord pitched 7.2° down toward the cowl exit, a wider root section and an intermediate section blended to the 2.26 m upper chord. ESP built all display bodies and returned about 0.070 m³ of wing overlap and 0.029 m³ of cowl overlap per pylon. The complete sampled root caps are inside the cowl walls. Total pylon wetted area is 8.41 m², compared with 9.83 m² on V1.01. Structural loads and aerodynamic interference at the joints remain uncertain.

| Quantity | V1.01 | V1.02 | Independent twinjet |
| --- | ---: | ---: | ---: |
| Fuselage length (m) | 39.30 | 39.30 | 38.15 |
| Wing area (m²) | 124.00 | 124.00 | 122.06 |
| Wing aspect ratio | 10.40 | 10.40 | 10.60 |
| Wing quarter-chord sweep (deg) | 27.00 | 27.00 | 24.50 |
| Wing span (m) | 35.911 | 35.911 | 35.963 |
| Ground-to-tail height (m) | 11.50 | 11.50 | 11.41 |
| Horizontal tail area (m²) | 34.00 | 34.00 | 26.80 |
| Vertical tail area (m²) | 24.50 | 24.50 | 23.50 |
| Nose and main wheel stations (m) | 3.30 / 19.65 | 3.30 / 19.65 | 3.28 / 19.13 |
| Gross wing and center tank volumes (m³) | 17.81 / 5.42 | 17.81 / 5.42 | 19.45 / 4.02 |
| Operating empty mass (t) | 33.80 | 33.79 | 32.98 |
| Takeoff mass for 3,300 nmi (t) | 68.90 | 68.86 | 68.20 |
| Takeoff mass for 3,500 nmi (t) | 69.86 | 69.82 | 69.17 |
| Stretch usable tank margin (kg) | 534 | 571 | 607 |
| Stretch top-of-climb thrust margin (kN) | 7.76 | 7.86 | 7.23 |
| Matched BOS–MIA block fuel (US gal) | 1,932.96 | 1,929.17 | 1,934.98 |
| Matched BOS–MIA reduction from incumbent (%) | 8.61 | 8.79 | 8.51 |
| Nominal takeoff field (m) | 2,252 | 2,246 | 2,182 |
| Nominal dispatch landing field (m) | 1,780.20 | 1,780.23 | 1,799.96 |
| Nominal second-segment OEI climb gradient (%) | 4.32 | 4.34 | 4.58 |
| Compressed touchdown clearance (deg) | 15.16 | 15.16 | 15.90 |
| Static tip-back (deg) | 17.29 | 17.24 | 19.08 |
| Nose load over controlled envelope (%) | 9.71–14.87 | 9.68–14.84 | 11.19–14.34 |
| Minimum estimated static margin over controlled envelope (% MAC) | 28.09 | 27.98 | 32.25 |

All three fit 175 passengers and close the 3,300 nmi design and 3,500 nmi stretch missions with reserves at Mach 0.78 and FL350 under the shared models. The nominal sea-level ISA field comparison uses each aircraft's stretch takeoff mass and the same 69 t dispatch landing mass. The independent twinjet passes those nominal checks and the controlled-loading gear screens, but comes within about 3 mm of the airport span limit and 0.04 m of the modeled landing limit. The comparison uses the project requirement limits and the preliminary field equations. See *Aircraft Performance* (L4–5, slides 64–77), *Weight Closure & Sizing* (L14–15, slides 22–35), and *Landing Gear* (L20, slides 7–14).

For the independent twinjet, the ISA+15 °C sea-level model gives 2,644 m takeoff and 1,865 m dispatch landing. At 5,000 ft ISA it gives 5,123 m takeoff, 2,002 m dispatch landing, and 2.12% second-segment climb. These sensitivity cases exceed the nominal distance targets. The unrestricted seat and bag cases also fall outside the course nose-load guideline, at 4.78–21.36%. With assumed nominal flap and elevator data, the modeled full-payload rotation clears the tail. Substituting the 2.59 s rotation time for the fixed two-second field allowance gives a nominal takeoff sensitivity of 2,225 m while retaining the field model's speed schedule. High-lift and elevator authority and the structural installation have preliminary support only.

The independent design’s nominal BOS–MIA fuel result clears the 5% objective. Increasing clean drag by 5% yields a 4.95% modeled saving. Increasing airborne fuel flow by 5% yields 4.09%. V1.02 saves about 3.79 US gal relative to V1.01 and 5.81 US gal relative to the independent design in the nominal model. Those differences are small against the fuel sensitivities.

Run `python3 -m Project3.sizing.configuration_comparison` with ESP Python to regenerate the results. This report reads the exported independent airframe as a comparison case. The independent optimizer and its results stay in their separate project directory.

[Configuration data](results/configuration-comparison/configurations.csv) · [Airport sensitivities](results/configuration-comparison/field_sensitivity.csv) · [Matched routes](results/configuration-comparison/matched_routes.csv) · [Fuel sensitivities](results/configuration-comparison/fuel_sensitivity.csv)
