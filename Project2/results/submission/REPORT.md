# MAE 451 Project 2 — conceptual design analysis

Model predictions for the selected conceptual design.

Objective: Minimum closed gross weight among feasible candidates examined. Selection uses sequential one-variable trades, not a global optimum.

Selected geometry: S=168.00 ft²; AR=5.625; NACA 0015; engine=180.0 hp.

Modeled mission/runway/dash/fuel checks met: **True**. Weight/fuel closure: **True**.

| Metric | Prediction |
|---|---:|
| Gross weight [lb] | 2294.87 |
| Dispatch usable fuel [gal] | 26.91 |
| Mission fuel burned [gal] | 24.56 |
| Route [nmi] | 500.84 |
| Takeoff ground roll [ft] | 764.90 |
| Landing ground roll [ft] | 939.69 |
| Axial force margin at 175 kt [N] | 58.51 |
| Raw minimum section confidence | 0.74 |

## Requirement checks

| Requirement | Modeled result | Pass |
|---|---:|---:|
| Four occupants including pilot | 4 | True |
| 500 nmi range | 500.84434683470266 nmi | True |
| 175 kt dash | 58.5086897580959 N force margin | True |
| 1000 ft takeoff ground roll | 764.9042055855417 ft | True |
| 1000 ft landing ground roll | 939.6925279761394 ft | True |

## Methods and assumptions

Geometry is imported from ESP. Raymer general-aviation component weights feed coupled fuel/gross-weight closure. Every evaluated trade uses the same 2DOF mission model and nonlinear finite-wing coefficients from NeuralFoil-driven lifting-line tables. Tail trim is quasi-steady and uses the documented attached-flow approximation. The mission trim plot shows the tail counter-moment balancing wing, fuselage and thrust moments. The speed-sweep trim-drag increment uses a same-speed/same-normal-force reference with zero tail lift; it is not the total tail profile drag. Forces, fuel and CG change throughout the mission.

Four occupants: [190, 190, 190, 190] lb; baggage 20.0 lb. ISA, sea-level departure/arrival, no wind. The 1,000-ft limits are **ground roll only**. Reserve: 30 min, an added design assumption. Brake friction 0.3, brake delay 1 s; flap settings 10/25 deg. No brake or drag constants were fitted to make the baseline pass.

The starting concept is a low-wing, four-seat, single-engine tricycle-gear configuration. Area, aspect ratio and airfoil alternatives are evaluated quantitatively in trade_studies.csv. Rejected/invalid candidates remain in that file. The selected aircraft minimizes closed gross weight among feasible candidates encountered; one-variable sequential trades do not establish the global optimum.

The stock PA-28-180 handbook top speed is about 132 kt, while the project asks for 175 kt. This is a Cherokee-like concept with provisional airfoil, generic propeller and preliminary component drag, not a calibrated reconstruction of that aircraft. In particular, the current high-speed prediction is optimistic relative to the stock aircraft and requires refinement. Do not present agreement of area/span/power as validation of the complete drag model.

Raw section confidence is 0.737; it is model support, not percent accuracy. It is advisory in this submission workflow, with confidence_by_context.csv preserving where the minimum occurs. Failed aerodynamic queries, mission failure and unmet range/runway/dash/fuel constraints remain failures.

Performance altitude curves use quasi-steady excess-power climb estimates. The final mission uses the 2DOF equations. Turn calculations require both lift/load-factor and full-throttle power support. The V-n diagram is a maneuver envelope with an assumed negative CL, negative load limit and dive-speed factor; it does not include a gust envelope. Invalid operating points are retained in CSV tables.

Maximum level speed, interpolated from the sampled sea-level excess-force curve: 178.20016089496644 kt.

Sampled service ceiling at 100 ft/min: 26536.04558802983 ft. This is an interpolated preliminary estimate.

CG tables enumerate every seat combination at empty/full tank, dispatch fuel and the maximum fuel compatible with design gross weight. Combinations above design gross and without a pilot are shown but excluded from operational gear screening. No certified allowable CG limits or full neutral-point/stability envelope are claimed.

## Structure and landing gear

Wing structure: 6061-T6-like aluminum, assumed properties; two spars at [0.2, 0.65] chord, four tapered caps, two webs, skins and ribs. Elliptic lift at ultimate load factor 5.70, with wing/aircraft load ratio 1.005 (Tail-trimmed limit-load case at 125.5 kt; no beneficial tail unloading credited); no beneficial wing/fuel inertia relief. Beam bending/shear and preliminary cap/web local-buckling screens determine thickness. Rib/attachment and secondary mass allowances are explicit inputs.

Proposed structural wing weight: 226.9 lb; Raymer wing weight: 237.7 lb. At or below empirical estimate: **True**. Ultimate normal/shear margins: 0.624/2.282; cap/web local-buckling margins: 5.575/0.000.

Ultimate elastic tip deflection: 0.164 m. This is a preliminary wing-box study, not a complete strength substantiation: torsion, skin-panel buckling, fatigue, joints, fuel-bay details, controls and aeroelasticity remain to be designed. The structure is not iterated back into Raymer closure; its weight comparison is reported separately.

Gear metrics use the actual loading combinations: forward tip-back margin, nose load fraction, overturn angle to the nose/main contact edge and lateral tip angle. Tail-strike clearance uses the explicitly assumed tail contact point in REPORT_INPUTS. Compare forward margin and touchdown clearance with the 15-degree lecture guidance, overturn angle with 55–65 degrees, and nose load with 8–15%. Unmet guidelines remain design limitations, not hidden passes. See landing_gear.csv.

### Landing gear summary

| Metric | Value |
|---|---:|
| Minimum forward margin [deg] | 31.98 |
| Tail touchdown clearance [deg] | 12.22 |
| Maximum overturn angle [deg] | 60.33 |
| Minimum lateral tip angle [deg] | 29.67 |
| Nose load fraction range | 0.341 to 0.479 |

## Figures

### Concept Geometry
![concept_geometry](concept_geometry.png)

### Internal Arrangement
![internal_arrangement](internal_arrangement.png)

### Mission Profile
![mission_profile](mission_profile.png)

### Mission Trim Moment
![mission_trim_moment](mission_trim_moment.png)

### Weights
![weights](weights.png)

### Cg Envelope
![cg_envelope](cg_envelope.png)

### Nonlinear Aerodynamics
![nonlinear_aerodynamics](nonlinear_aerodynamics.png)

### Trim And Drag
![trim_and_drag](trim_and_drag.png)

### Drag Components Vs Speed
![drag_components_vs_speed](drag_components_vs_speed.png)

### Performance
![performance](performance.png)

### Vn Envelope
![vn_envelope](vn_envelope.png)

### Turn Performance
![turn_performance](turn_performance.png)

### Landing Gear
![landing_gear](landing_gear.png)

### Wing Structure
![wing_structure](wing_structure.png)

### Wing Box Layout
![wing_box_layout](wing_box_layout.png)

### Trade Studies
![trade_studies](trade_studies.png)

### Airfoils
![airfoils](airfoils.png)

## Sources and submission notes

MAE 451 L03 geometry; L04 equations of motion and runway performance; L06 nonlinear finite-wing aerodynamics/drag; L12–13 propulsion; L14–15 weight closure/sizing; L16 trades; L19 stability; L20 landing gear; L21 structures. Raymer supplied general-aviation weight equations 15.46–15.59. Project 2 Instructions pp. 1–3 define the requirements and report coverage.

The figures PDF and tables are analysis artifacts for the written report. Review requirement failures, choose and explain the final concept in your own report, and use selected_design.csm for an ESP rendering if desired. The geometry figures here are schematic concept/arrangement drawings. The JSON is output only; edit inputs in Project2.py.

Useful next improvements: validate component drag/propeller performance, refine flap/stall data and flare guidance, move the gear if loading metrics require it, taper/reinforce the box efficiently, and close the empirical-versus-structural wing weight loop.
