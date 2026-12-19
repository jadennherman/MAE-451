# Independent twinjet optimization

This study begins with the [Project 3 requirements](../../market-requirements/market-and-requirements.md) and an original ESP template. It uses no traditional geometry, prior trade data, or previous solver results. Its only project imports are the common weights, aero, propulsion, mission, field, loading, and geometric clearance models. The study directory contains its template, search code, and outputs. The existing geometry and traditional study directories retain their role as the separate design record.

## Geometry and bounds

The airplane family is a single-aisle low-wing twinjet with underwing nacelles, conventional tail, and tricycle gear. The cabin has 29 six-seat rows and one additional seat, 175 in all, with 0.785 m seat pitch plus an exit gap. The pressure shell, tapered tailcone, 38.15 m length, 4.08 m outside diameter, vertical tail, representative engine installation, nose station, and ground datum are fixed family assumptions. The same turbofan deck, Raymer weights, clean strip/Korn aero, field model, and mission integration used elsewhere in the project evaluate each candidate. The wing has generic section shapes and a fixed taper and thickness distribution. A native ESP intersection measures fuel volume between the wing skin and spar boundaries. The selected ESP model contains gear, bay, fuel, baggage, and cabin display solids.

| Design variable | Search range |
| --- | ---: |
| Wing area | 121.9–128.5 m² |
| Aspect ratio | 9.95–10.62 |
| Wing leading-edge root station | 12.55–13.28 m |
| Wing quarter-chord sweep | 24.5–29.5° |
| Horizontal tail area | 26.8–34.0 m² |
| Center-tank height | 0.48–0.82 m |
| Main-wheel station aft of wing root leading edge | 6.18–6.58 m |

The run closes the 3,500 nmi stretch case to set structural sizing mass, checks the required 3,300 nmi full-payload mission on the same aircraft, and minimizes BOS–MIA block fuel for 150 passengers. It checks nominal sea-level takeoff, dispatch landing, second-segment climb, both mission fuel loads, span and height, positive preliminary static margin, the controlled loading gear constraints, and packaging. The hot-day and 5,000 ft field cases are sensitivities under the same field physics. Baggage volume uses a gross 120 kg/m³ packing assumption for the existing 1,800 kg allowance per hold. The gear model uses 0.15 m of compression and a conservative CG height 0.75 m above the fuselage datum. The controlled seating and hold policy is the same shared loading model used for the traditional screens. See *Weight Closure & Sizing* (L14–15, slides 22–35), *Aircraft Performance* (L4–5, slides 64–77), and *Landing Gear* (L20, slides 7–14).

## Run

From the repo root using the [local LCsolver setup](../../sizing/lcsolver.md#installed-pilot):

```zsh
.venv-lcsolver/bin/python -B -m Project3.optimization.clean_sheet.search
python3 -B -m Project3.optimization.clean_sheet.rotation_report
```

The search evaluates 64 seeded Sobol samples plus one independent reference layout. It fits quadratic responses, runs LCsolver from several direct candidates, and evaluates the optimizer's proposals with the direct mission model. Finalists are rebuilt with full ESP exterior sampling, interior containment, and pylon attachment checks, and the lowest-fuel passing proposal found is exported separately. This is a bounded search using preliminary flight and loading models. No airfoil-specific polar, flap validation, or certification-level control analysis enters the sizing objective.

## Best verified design

The 65 direct designs returned 13 preliminary passes. Multiple LCsolver starts produced one distinct passing proposal. Six direct neighbors were then checked. The lowest-fuel verified candidate retains the solver's 122.056 m² wing, 10.5965 aspect ratio, and 24.5° sweep, with center tank height reduced from 0.554 to 0.480 m in the direct refinement.

| Quantity | Independent design |
| --- | ---: |
| Matched BOS–MIA block fuel | 5,748.9 kg / 1,935.0 US gal |
| Reduction from the 2,115 US gal incumbent estimate | 8.51% |
| 3,300 nmi takeoff mass | 68.20 t |
| 3,500 nmi takeoff mass | 69.17 t |
| Stretch usable fuel headroom | 607 kg |
| Nominal takeoff / dispatch landing | 2,182 / 1,799.96 m |
| Nominal engine-out second segment | 4.58% |
| Compressed touchdown / static tip-back | 15.90° / 19.08° |
| Controlled nose load | 11.19–14.34% |

The winner is 3 mm under the span limit, and its modeled landing margin is only 0.04 m. Sweep, wing station, horizontal tail area, center tank height, and main-wheel offset also reach their search bounds. The solver's direct-rerun proposal used 0.18 kg more block fuel and retained 1.11 t of stretch tank headroom. That difference in block fuel is smaller than the modeling uncertainty. The nominal field result applies to sea-level ISA. Modeled takeoff distances are about 2,644 m at sea-level ISA+15 and 5,123 m at 5,000 ft ISA, both at stretch takeoff mass. The field assumptions and the limited design space govern the comparison.

[ESP model](results/optimized-twinjet.csm) · [Search plot](results/design_search.png) · [Full check results](results/summary.json) · [Direct samples](results/direct_samples.csv) · [LCsolver proposals](results/optimizer_trials.csv) · [Local checks](results/local_checks.csv) · [Rotation sensitivity](results/rotation.csv)

The nominal full-payload rotation check reaches liftoff in 2.59 s at 146.1 kt, versus 144.0 kt scheduled, with 5.82° of pitch clearance remaining. All six assumed control and loading cases reach liftoff before geometric contact. Substituting just the nominal rotation duration for the original two-second field allowance gives 2,225 m at sea-level ISA. Flap lift and elevator authority are still model assumptions, and this sensitivity retains the field model's speeds and climb method.
