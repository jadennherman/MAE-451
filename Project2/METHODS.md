# Methods and scope of the submission workflow

## Source requirements

Project 2 Instructions pp. 1–3 require four occupants including the pilot, 500 nmi,
175 kt dash, 1000 ft takeoff/landing, nonlinear finite-wing aerodynamics, a 2DOF
mission, airfoil selection and wing-area/AR/airfoil trades. The report also covers
weight statement, loading CG, aero/drag/trim, performance/V-n, gear and a proposed
wing structure. The selected interpretation of runway distance is **ground roll
only**, and the 30-minute reserve is an additional editable assumption.

Course sources: L03 geometry; L04 equations of motion/runway performance; L06
nonlinear finite-wing aero and drag; L12–13 propulsion; L14–15 weight closure and
sizing; L16 trades; L19 stability; L20 landing gear; L21 structures/materials.
Raymer supplied section 15.3.3, printed pp. 575–579, general-aviation equations
15.46–15.59 supply component weight estimates.

## Geometry, weights and frames

Geometry comes from Project2.csm via pyCAPS; dimensions are feet. The source CAD
frame is x aft, y right, z up. Component positions and CG tables use that fixed
CAD station frame. Forces and moments use body x forward, y right, z down with
the origin at loaded CG. Mission distance and altitude are positive forward/up.

Raymer correlations are evaluated in their specified British units and returned
as component weights/CG stations. A mass-balance solve is nested inside fuel
closure. Every distinct candidate's fuel demand comes from its integrated mission
plus the specified reserve allowance. Component CG stations and tank packing
remain explicit preliminary assumptions. Full capacity is not automatically the
fuel load needed for the mission.

## Aerodynamics and propulsion

NeuralFoil generates section cl, cd and cm versus alpha, Re and flap for each
actual candidate airfoil geometry. Nonlinear Fourier lifting-line analysis
solves section lift/circulation/downwash consistency. Mission wing coefficients
are interpolated from reusable alpha/log(unit-Re)/Mach tables; invalid table
cells are not filled or extrapolated. Section profile drag and moment are
integrated from solved stations, separately across flap regions, avoiding
Fourier ringing at unsolved flap-edge quadrature points.

The preliminary tail has a finite-wing attached-flow lift/moment fit and
quadratic profile drag. Downwash, tail lift, induced/wake drag and pitching moment
remain in the model; accepted trim is limited to its stated domain. Aircraft
profile drag includes wing, tail, fin, fuselage, gear and cooling/misc allowances.
The fuselage friction/pressure expression follows L06. A generic algebraic
actuator-disk/constant-speed propeller with power lapse and BSFC supplies thrust
and fuel flow. It is not a reproduced fixed-pitch Cherokee installation.

The current concept's high-speed result is optimistic relative to the published
stock PA-28-180. This discrepancy is retained as a model limitation. No coefficient
was fitted to make a stock Cherokee pass 175 kt or to force handbook agreement.
The reference handbook in the optional comparison utility is 753-683, PA-28-180
column; it lists about 132 kt top speed, rather than the project's 175 kt target.

## Mission, sizing and selection

The integrated state is [x, h, V, gamma, usable fuel mass]. It solves

- x_dot = V cos(gamma), h_dot = V sin(gamma).
- V_dot = (T cos(alpha) - D)/m - g sin(gamma).
- gamma_dot = (L + T sin(alpha))/(m V) - g cos(gamma)/V.
- fuel_dot = -modeled fuel flow.

Alpha/stabilator/thrust follow algebraic force/moment balance and bounded segment
guidance; speed and flight path remain dynamic states. Available power limits
throttle. Ground roll integrates speed-dependent thrust/drag, tire reaction and
rolling/braking friction. Actual touchdown speed is integrated, not reset to a
favorable commanded value. Near zero speed, aerodynamic coefficients use the
specified reference Re while forces scale with actual speed squared.

Sizing repairs area/power/capacity violations, retaining actual physics failures.
The report workflow treats confidence as advisory while displaying its raw
minimum and context. This is an explicit workflow policy, not a claim that low
confidence is experimentally validated. Individual diagnostic modes retain the
original strict screening behavior.

Studies vary wing area, AR and airfoil sequentially. Each candidate has a full
fuel/weight closure and the same mission/requirement checks. Wing-area changes
approximately preserve tail volume coefficients; AR studies otherwise keep the
chosen layout, and airfoil studies use separate generated polar data. Failed or
invalid candidates are retained. Selection minimizes closed gross weight among
feasible candidates encountered, not over an exhaustive multidimensional space.
Initial completed closure and repeated candidates are reused to save time.

## Report analyses

CG cases include all four-seat occupancy combinations at zero, dispatch,
full-capacity and maximum-gross-compatible fuel. The plot distinguishes pilot-
present/gross-weight-legal cases; this is a loading envelope, not an established
allowable stability envelope.

Trim moment is reported across the mission and speed/flap sweeps. Trim drag is
the signed difference from a same-speed/same-normal-force zero-tail-lift reference,
including wing reloading; it is not simply total tail profile drag.

Climb/ceiling use quasi-steady excess power at sampled speed/altitude, with a
100-ft/min service-ceiling criterion. A missing valid crossing is reported as
unbracketed. Sustainable turns check lift/load factor and full-throttle force
support. The maneuver V-n diagram uses nonlinear positive usable CL, assumed
negative CL and negative load factor, and an assumed design dive speed. Gust,
flutter and full control-authority envelopes are outside this preliminary scope.

Gear metrics include actual fore/aft/lateral CG variation, nose-load fraction,
forward tip-back angle, overturn angle to the nose/main support edge, lateral
tip angle, prop clearance and tail touchdown clearance. The tail contact point
is a stated layout assumption. Reference L20 guidance is 15 degrees for forward
margin/touchdown clearance, 8–15% nose load, and a selected overturn limit in the
55–65 degree range (smaller overturn angle is more resistant to overturning).
Unmet guidance is not relabeled a successful design.

## Proposed wing structure

A two-spar aluminum box has four caps, webs, skins and ribs. An elliptic lift
load is integrated to shear and bending at ultimate load. The report applies a
wing/aircraft load ratio from a tail-trimmed limit-load case, with no beneficial
tail unloading or wing/fuel inertial relief. If that trim is unavailable, the
explicit fallback load ratio is identified.

Cap/web thickness varies along the span. Bending and shear stress, outstand-cap
local buckling and web shear buckling are screened using assumed material
properties. The thin-box section inertia gives elastic deflection. Skin,
secondary structure and rib/attachment mass allowances are included explicitly.
The proposed wing weight is compared with Raymer's wing estimate without
silently replacing it in the closure loop. Detailed torsion, joints, fatigue,
skin-panel buckling, fuel-bay details and aeroelasticity remain limitations.

## Verification

36 automated tests cover independent physical limits, conservation, nonlinear
wing limits/grid behavior, interpolation/cache bounds, trim force/moment balance,
coupled closure, event handling, reporting and confidence provenance. Added
submission tests check analytic elliptic wing root loads, box strength/buckling
screens, triangular landing-gear support geometry, partial-fuel loading at gross,
and that advisory confidence never exempts an actual runway violation.

A full 500-nmi synthetic software run completed sizing, all three trade studies
and figure/report export in about 5.4 minutes here. A separate short end-to-end
check verifies the current standalone HTML, PDF, CSV, selected CSM/Python inputs,
structure load ratio, mission trim figure and runtime report. Synthetic results
are watermarked and are not aircraft predictions. ESP/NeuralFoil execution still
belongs in the user's configured ESP environment; no new local native aircraft
results are claimed from this execution environment.
