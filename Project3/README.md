# Project 3 transonic transport

The project uses one folder per design discipline. ESP defines the aircraft geometry. The weights, aerodynamics, and propulsion models supply inputs to aircraft sizing and closure. Trade studies evaluate multiple configurations using those same analyses.

| Directory | Contents |
| --- | --- |
| [Market and requirements](market-requirements/market-and-requirements.md) | Competitor benchmarks, mission requirements, and performance objectives |
| [Geometry](geometry/geometry.md) | Working ESP model, geometry notes, and layout drawings |
| [Weights](weights/README.md) | Component weight and center-of-gravity analysis |
| [Aerodynamics](aerodynamics/README.md) | Clean aerodynamic and trim model, transonic drag buildup, and cruise sweep |
| [Propulsion](propulsion/README.md) | Turbofan thrust lapse, fuel flow, and cruise thrust matching |
| [Sizing](sizing/README.md) | Design mission, takeoff mass closure, tank volume, and static margin |
| [Trade studies](trade-studies/README.md) | Performance constraints, block fuel, cruise schedule, and wing planform |
| [Independent twinjet optimization](optimization/clean_sheet/README.md) | Separate ESP twinjet family, LCsolver search, and verified results |
| [History](history/design-log.md) | Report notes, design decisions, verification, and the accepted geometry snapshot |

Open the working geometry in ESP from the MAE-451 root.

```zsh
cd Project3/geometry
serveESP transport.csm
```
