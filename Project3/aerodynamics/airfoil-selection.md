# V1.01 airfoil screening

The wing's NACA loft sections are geometry placeholders. Hold the V1.01 planform fixed for the first airfoil comparison so changes in section drag and pitching moment can be compared at the same loading. The targets below come from the beginning and end of FL350 cruise on the closed 3,300 nmi mission, using the existing Mach 0.78 trim and section-loading model. Section Reynolds number uses flight speed and local chord. The total aircraft lift coefficient drops from 0.525 to 0.422 over cruise.

| Fraction of semispan | Thickness ratio at station | Section lift coefficient, cruise end to entry | Reynolds number |
| ---: | ---: | ---: | ---: |
| 20% | 12.1% | 0.48–0.58 | 29.5 million |
| 50% | 11.2% | 0.56–0.69 | 20.2 million |
| 80% | 10.5% | 0.52–0.66 | 13.3 million |

NASA's SC(2)-0612 and SC(2)-0610 are starting points near the thickness and lift targets for the inner and outer panels. Include SC(2)-0412 as a lower design-lift comparison at the same 12% thickness. The 14%-thick SC(2)-0714 has published transonic pressure and drag data and provides a reference for the effect of a thicker inner section. Its measured Mach range and thickness differ from the design point, so use it to check the method while retaining a separate comparison at the design conditions. [NASA TP-2969 airfoil matrix](https://ntrs.nasa.gov/citations/19900007394) · [NASA SC(2)-0714 wind-tunnel report](https://ntrs.nasa.gov/citations/19880015196)

Compare transonic drag rise, section pitching moment, and acceptable lift range across the cruise conditions. Preserve thickness at the spar stations and confirm that a new loft still has the needed wing tank volume. Review low-speed and flap performance separately. The existing Korn model provides a planform-level estimate of drag divergence for a supercritical technology factor. It cannot rank specific sections with the same thickness and technology factor. Use published transonic polars where the conditions match or a transonic analysis checked against wind-tunnel data. XFOIL and NeuralFoil can help screen low-speed section behavior. *Aerodynamics* (L6–11, slide 28).
