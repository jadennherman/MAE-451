# V1.02 airfoil screening

The traditional V1.02 airframe is the design reference. The [independent twinjet study](../optimization/clean_sheet/README.md) used its own geometry and design search with the same physics and mission model. The [matched comparison](../sizing/configuration-comparison.md) shows two feasible designs under the nominal model, with similar wing sizing and BOS–MIA block fuel. This corroborates the traditional sizing choices within the scope of those assumptions. The small fuel difference is below the shifts in the drag and fuel-flow sensitivity cases. The independent study serves as a report cross-check while the airfoil screen uses V1.02 geometry and loading.

## Cruise targets and section selection

The [section targets](results/airfoil-screen/cruise_section_targets.csv) come from the start and end of FL350 cruise at Mach 0.78 on the full-payload 3,300 nmi mission. The existing trimmed model gives aircraft lift coefficients of about 0.52 and 0.42. Section Reynolds number uses freestream speed and local chord. These are screening targets from the existing spanwise load estimate. See *Aerodynamics* (L6–11, slides 25–28).

| Semispan station | Local thickness | Section lift coefficient, cruise exit to entry | Reynolds number |
| ---: | ---: | ---: | ---: |
| 20% | 12.1% | 0.48–0.58 | 29.5 million |
| 35% | 11.5% | 0.54–0.67 | 23.6 million |
| 50% | 11.2% | 0.56–0.69 | 20.2 million |
| 65% | 10.8% | 0.55–0.70 | 16.7 million |
| 80% | 10.5% | 0.52–0.66 | 13.3 million |

Selected NASA SC(2)-0612 as the provisional donor at the root and kink, and SC(2)-0610 at the tip. Both were designed around a section lift coefficient of 0.60. In the ESP candidate, the NASA contours retain their normalized camber lines and use the existing 13%, 11.5%, and 10% root, kink, and tip thickness targets. The V1.02 planform, twist, and gear stations stay fixed for this comparison. SC(2)-0412 is the lower design-lift comparison at 12% thickness. The 14%-thick SC(2)-0714 has wind-tunnel data from Mach 0.60 to 0.76 and gives a benchmark for evaluating a transonic method. Those tests characterize SC(2)-0714 and end below the freestream design Mach. [NASA TP-2969](https://ntrs.nasa.gov/citations/19900007394) · [NASA TP-2890](https://ntrs.nasa.gov/citations/19890008197) · [UIUC Airfoil Coordinates Database](https://m-selig.ae.illinois.edu/ads/coord_database.html)

The [donor comparison](results/airfoil-screen/donor_sections.csv) includes section depth at 18% and 69% chord, the tank's chordwise cut locations. The Kulfan fits reproduce the published ordinates to within 0.00042 chord before thickness scaling. The [section plot](results/airfoil-screen/airfoil_screen.png) compares the original donor contours and the modeled range of cruise loading.

## ESP results

| Geometry or model output | V1.02 | Airfoil candidate |
| --- | ---: | ---: |
| Gross wing tank volume | 17.805 m³ | 18.270 m³ |
| Stretch mission tank margin | 571 kg | 928 kg |
| 3,500 nmi takeoff mass | 69.820 t | 69.840 t |
| Minimum pylon overlap with wing | 0.070 m³ | 0.077 m³ |
| Both main-gear pivot points inside wing solid | Yes | No |

The screened loft, now saved as [V1.03](../geometry/transport-v1.03.csm), preserves nominal field and mission closure in the shared models. Both main-gear pivots lie below the aft lower surface, about 18 mm outside the wing skin at the nearest point. Three alternative inboard combinations using SC(2)-0412 or SC(2)-0714 also left the pivots outside. Gear support and tank usable volume retain the project's conceptual fidelity.

The [closure comparison](results/airfoil-screen/geometry_and_closure.csv) reflects changes in CAD-derived area and tank capacity under the existing clean aero, trim, and high-lift assumptions. The Korn model uses a common supercritical technology factor and provides no section-specific ranking. The selection remains provisional for transonic drag rise, pitching moment, buffet and low-speed lift. There are no matched-condition polars for these donors in this screen. See *Aerodynamics* (L6–11, slides 25–28).

With ESP Python active at the repository root, regenerate the screen using `python3 -m Project3.aerodynamics.airfoil_screen`. The candidate is a standalone CSM. The [input manifest](results/airfoil-screen/inputs.json) records the source geometry hash and donor files.
