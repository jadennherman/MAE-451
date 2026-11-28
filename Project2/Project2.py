"""MAE 451 Project 2: one-run conceptual design and report generation.

Place this script beside Project2.csm. Run with the Python environment configured
for your ESP installation: python Project2.py
Normal runs require NumPy, SciPy, Matplotlib, NeuralFoil, and ESP's pyCAPS.
pyCAPS comes with ESP; it is not an unrelated PyPI package named pycaps.

Sources used in this starter:
  L03 Aircraft Geometry, slides 20-21: reference area, aspect ratio and MAC.
  L14+15 Weight Closure & Sizing, slides 15-18, 24-27, 34-36:
      imperial empirical weights, component CG, weight closure and sizing.
  Raymer_weights.pdf, section 15.3.3, printed pp. 575-579:
      general-aviation weights, Eqs. 15.46-15.59 and variable definitions.
  Project 2 Instructions.pdf, pp. 1-3: requirements and analysis scope.
  MIT CAPS Training 2021, Session 2, slides 9, 12-13, 18, 22-25:
      pyCAPS.Problem, geometry.despmtr, geometry.bodies, geometry.outpmtr.
      https://acdl.mit.edu/ESP/archive/Training2021/CAPS/lectures/session02.pdf

This version connects geometry to Raymer weights, nonlinear finite-wing
aerodynamics, trim and a piston/propeller model. See README.md and METHODS.md.
The default report workflow sizes the concept, performs the required trades,
and writes results/submission/REPORT.html plus PDF figures and CSV tables.
Mission integration, weight closure and bounded sizing are in project2_mission.py.
Geometry alone does NOT provide component weights, actual CG, aerodynamic
coefficients, usable fuel capacity, or verified performance.
"""

from time import perf_counter
_PROGRAM_STARTED_AT = perf_counter()
_RUNTIME = {}

from pathlib import Path
from datetime import datetime
from copy import deepcopy
import math
import numpy as np

# %% 1. Units and coordinate conventions
# ESP construction frame: x aft, y right, z up; fixed ground/nose datum.
# Keep the original CSM orientation (no final GROUP / ROTATEY 180).
# Body axes: x forward, y right, z down; origin at the CURRENT loaded CG.
# Mission frame later: horizontal range and altitude, with altitude positive up.
# Use SI for equations of motion; preserve explicit imperial inputs for Raymer.
FT_TO_M = 0.3048
LBF_TO_N = 4.4482216152605
NM_TO_M = 1852.0
KT_TO_MPS = NM_TO_M / 3600.0
G0_MPS2 = 9.80665
CAD_TO_BODY = np.diag([-1.0, 1.0, -1.0])

# %% 2. Assignment requirements (not performance predictions)
REQUIREMENTS = {
    "people_including_pilot": 4,
    "range_m": 500.0 * NM_TO_M,
    "dash_speed_mps": 175.0 * KT_TO_MPS,
    "takeoff_distance_max_m": 1000.0 * FT_TO_M,
    "landing_distance_max_m": 1000.0 * FT_TO_M,
}
# Clarify whether the 1000-ft distances mean ground roll or obstacle clearance
# before choosing the takeoff/landing acceptance calculations.

# %% EDITABLE ANALYSIS INPUTS -- change assumptions here, then run this file.
# Geometry dimensions still come from Project2.csm via pyCAPS.
# Python dict(...) groups related settings; True/False are Python booleans.
# All values here are trial assumptions except the assignment targets above.
PROFILE_RUN = False  # True: also save cProfile hot spots; profiling adds overhead.
ESP_OUTPUT_LEVEL = 0  # Quiet geometry build; set 1 for ESP diagnostics.
RUN_SWEEPS = False  # True: also produce the alpha/flap and speed/altitude CSVs.
CSM_FILE = Path(__file__).with_name("Project2.csm")
OUTPUT_FOLDER = Path(__file__).with_name("results")

# L14+15 slide 16: an INITIAL gross-weight guess, not weight closure.
# Occupants are pilot, front passenger, rear left, rear right.
DESIGN_INPUTS = dict(
    trial_MTOW_lbf=2400,
    cruise_altitude_ft=6000,
    cruise_speed_kt=125,
    dash_speed_kt=175,
    baseline_throttle=0.75,
    occupant_weights_lbf=[190, 190, 190, 190],
    trial_usable_fuel_gal=40,
)

# Raymer GA weight inputs (British units specified in names).
# Nz/Nl are computed internally as 1.5 times the selected limit factors.
# Update engine weight here together with engine power below.
WEIGHT_INPUTS = dict(
    flight_limit_load_factor=3.8,
    landing_limit_load_factor=2.0,
    landing_weight_fraction=1.0,
    usable_fuel_gal=48,
    unusable_fuel_gal=2,
    fuel_density_lbf_per_gal=6.0,
    wing_fuel_fraction=1.0,
    integral_tank_volume_fraction=1.0,
    fuel_tank_count=2,
    engine_count=1,
    engine_dry_weight_lbf=285,
    htail_tc=0.1,
    vtail_tc=0.1,
    Ht_over_Hv=0.0,
    fuselage_structural_length_ft_at_baseline=17.0,
    fuselage_structural_depth_ft=3.3,
    pressurization_weight_lbf=0.0,
    main_gear_extended_length_in=22.0,
    nose_gear_extended_length_in=24.0,
    retractable_gear=False,
    Kh=0.013,
    uninstalled_avionics_lbf=35.0,
    air_conditioning=False,
    instruments_allowance_lbf=25.0,
    operating_fluids_lbf=15.0,
    engine_cg_x_ft=3.0,
    fuel_cg_root_chord_fraction=0.42,
    front_occupant_x_ft=8.1,
    rear_occupant_x_ft=10.65,
    occupant_cg_z_ft=3.8,
    baggage_lbf=20.0,
    baggage_x_ft=12.3,
)

# Section data + finite-wing, drag and trim assumptions.
# NeuralFoil remains the default real-run section-data backend.
AERO_INPUTS = dict(
    # Mission tables retain nonlinear wing LLT; baseline remains direct for validation.
    use_wing_tables=True,
    use_preliminary_tail=True,
    wing_table_alpha_deg=list(range(-7, 20)),  # Wing angle of attack = body alpha + incidence
    wing_table_unit_re_per_m=[0.5e6, 1e6, 2e6, 4e6, 8e6],
    wing_table_mach=[0.0, 0.175, 0.35],
    wing_table_cache_directory="aero_cache",
    tail_oswald_efficiency=0.85,
    tail_effective_alpha_limit_deg=12.0,
    fourier_terms=15,
    flap_start_semispan=0.13,
    flap_end_semispan=0.6,
    flap_hinge_xc=0.75,
    flap_settings_deg=[0.0, 10.0, 25.0, 40.0],
    htail_buried_width_ft=0.4,
    tail_q_ratio=0.9,
    wing_interference_factor=1.05,
    tail_interference_factor=1.05,
    fuselage_interference_factor=1.0,
    gear_flat_plate_area_ft2=0.6,
    cooling_excrescence_flat_plate_area_ft2=0.3,
    fuselage_CM0=0.0,
    trim_alpha_min_deg=-7.0,
    trim_alpha_max_deg=16.0,
    stabilator_min_deg=-15.0,
    stabilator_max_deg=15.0,
)

# Generic piston + constant-speed propeller; BSFC is lb/(hp*h).
PROPULSION_INPUTS = dict(
    description='Generic 180 hp normally aspirated piston + constant-speed propeller, NOT an exact Cherokee fixed-pitch installation.',
    rated_power_hp=180.0,
    governed_rpm=2700.0,
    disk_power_efficiency=0.85,
    bsfc_power_fractions=[0.0, 0.35, 0.55, 0.75, 1.0],
    bsfc_lb_per_hp_hr=[0.65, 0.55, 0.46, 0.45, 0.52],
    idle_fuel_lb_hr=4.5,
)

# Default: one report run. Individual analysis modes remain optional debugging tools.
# Sizing changes wing area, tail dimensions, power and tank capacity within bounds.
ANALYSIS_MODE = "report"

MISSION_INPUTS = dict(
    range_nmi=500.0,                    # Assignment route; taxi/reserve not credited.
    reserve_time_min=30.0,              # Added design assumption, not in assignment.
    reserve_speed_kt=100.0,
    reserve_altitude_ft=1500.0,
    taxi_time_s=300.0,
    initial_climb_speed_kt=80.0,
    climb_speed_kt=95.0,
    climb_gamma_deg=2.5,
    flap_retraction_altitude_ft=300.0,
    descent_speed_kt=105.0,
    descent_gamma_deg=-3.0,
    approach_altitude_ft=1000.0,
    approach_speed_factor=1.30,
    touchdown_speed_factor=1.15,         # L04 slide 75; speed remains an ODE state.
    flare_altitude_ft=50.0,
    flare_gamma_target_deg=-0.4,        # Simple prescribed flare guidance.
    takeoff_flap_deg=10.0,
    landing_flap_deg=25.0,
    takeoff_speed_factor=1.10,          # L04 slide 66.
    rotation_time_s=2.0,
    ground_alpha_deg=0.0,
    rolling_friction=0.03,              # Assumed dry paved runway.
    braking_friction=0.30,              # Assumed braking; no reverse thrust.
    brake_delay_s=1.0,
    ground_coefficient_reference_speed_mps=20.0,
    ground_record_step_s=1.0,          # Resolve braking and low-speed confidence.
    usable_clmax_fraction=0.90,         # Margin on sampled nonlinear trimmed limit.
    stall_alpha_min_deg=4.0,
    stall_alpha_step_deg=1.0,
    speed_time_constant_s=30.0,
    gamma_time_constant_s=20.0,
    altitude_time_constant_s=80.0,
    max_acceleration_mps2=0.30,
    max_deceleration_mps2=0.30,
    max_gamma_rate_deg_s=0.30,
    minimum_airborne_speed_mps=15.0,
    trim_residual_tolerance=2e-4,
    max_step_s=30.0,
    record_step_s=30.0,
    phase_time_limit_s=25000.0,
    rtol=2e-4,
    print_phase_progress=True,
)

CLOSURE_INPUTS = dict(
    max_iterations=15,
    weight_tolerance_lbf=1.0,
    fuel_tolerance_gal=0.05,
    relaxation=0.70,
    min_gross_weight_lbf=1200.0,
    max_gross_weight_lbf=5000.0,
)

SIZING_INPUTS = dict(
    distance_interpretation="ground_roll_only",  # User-selected assumption.
    takeoff_ground_roll_limit_ft=1000.0,
    landing_ground_roll_limit_ft=1000.0,
    dash_altitude_ft=0.0,               # Sea-level dash at dispatch gross weight.
    dash_force_tolerance_N=1.0,
    max_iterations=6,
    maximum_wing_area_ft2=260.0,
    maximum_engine_hp=350.0,
    maximum_usable_fuel_gal=80.0,
    engine_weight_power_exponent=0.90,  # Conceptual scaling; select a real engine later.
    tank_start_semispan=0.13,
    tank_end_semispan=0.55,
    airfoil_section_area_factor=0.60,    # Airfoil area / ((t/c)*chord^2).
    tank_packing_fraction=0.25,         # Space remaining for tank inside selected bays.
    minimum_section_confidence=0.80,
)

# Optional in-memory ESP design changes for a trial/trade.
# Leave empty to use every geometry input from Project2.csm.
# Example: GEOMETRY_OVERRIDES = {"wing_area": 170.0, "wing_AR": 6.5}
# Overrides do not rewrite the source CSM.
GEOMETRY_OVERRIDES = {}

# Submission workflow: one run, all required analysis figures/tables.
REPORT_INPUTS = dict(
    objective="Minimum closed gross weight among feasible candidates examined",
    run_trades=True,
    area_factors=[0.90, 1.0, 1.10],
    aspect_ratios=[5.625, 7.0, 8.5],
    airfoils=["0015", "2415", "4415"],
    performance_speeds_kt=[60, 75, 90, 105, 125, 145, 160, 175, 190],
    performance_altitudes_ft=[0, 3000, 6000, 9000, 12000, 16000, 20000, 24000, 28000, 32000],
    service_ceiling_roc_ft_min=100.0,
    maneuver_dive_speed_factor=1.25,
    negative_CL_limit=-1.0,  # Preliminary negative-stall assumption for V-n.
    # Preliminary aluminum wing-box assumptions; SI material properties.
    material="6061-T6-like aluminum, assumed properties",
    density_kg_m3=2700.0,
    elastic_modulus_Pa=69e9,
    poisson_ratio=0.33,
    normal_allowable_Pa=240e6,
    shear_allowable_Pa=140e6,
    spar_locations_xc=[0.20, 0.65],
    box_depth_fraction_of_airfoil=0.70,
    cap_width_m=0.040,
    minimum_cap_thickness_m=0.0015,
    minimum_web_thickness_m=0.0010,
    skin_thickness_m=0.0010,
    rib_pitch_m=0.45,
    rib_and_attachment_mass_kg=12.0,
    secondary_structure_mass_fraction=0.25,
    tail_contact_station_fraction=0.98,
    tail_contact_height_ft=2.8,
    fallback_wing_load_ratio=1.10,  # Used only if the limit-load trim check fails.
)


# Published comparison data; never used to tune the model automatically.
VALIDATION_INPUTS = dict(
    reference_name="Piper PA-28-180 handbook 753-683 (reference variant)",
    source_url="https://data.ntsb.gov/Docket/Document/docBLOB?FileExtension=pdf&FileName=pa-28-150%2C160%2C180+753-683+Handbook-Rel.pdf&ID=16459495",
    source_sections="Section I specifications; Section IV landing chart",
    gross_weight_lbf=2400.0,
    wing_area_ft2=160.0,
    wing_span_ft=30.0,
    engine_hp=180.0,
    top_speed_mph=152.0,
    standard_empty_weight_lbf=1230.0,
    fuel_flow_75_percent_gal_hr=10.0,
    takeoff_ground_roll_ft=720.0,
    landing_ground_roll_ft=600.0,
    landing_stall_speed_mph=57.0,
    takeoff_flap_deg=25.0,
    landing_flap_deg=40.0,
    touchdown_speed_factors=[1.15, 1.30],  # Sensitivity cases, NOT POH instructions.
    speed_scan_kt=[60.0, 190.0, 27],
)


def make_configuration():
    """Fresh model input snapshot; calculations cannot mutate editable defaults."""
    return deepcopy({"design": DESIGN_INPUTS, "weights": WEIGHT_INPUTS,
                     "aero": AERO_INPUTS, "propulsion": PROPULSION_INPUTS,
                     "demo": _DEMO_INPUTS, "mission": MISSION_INPUTS,
                     "closure": CLOSURE_INPUTS, "sizing": SIZING_INPUTS,
                     "validation": VALIDATION_INPUTS, "report": REPORT_INPUTS})

# %% 3. Read the actual DESPMTR values, avoiding duplicate geometry inputs
CSM_PARAMETERS = (
    "wing_area", "wing_AR", "wing_taper", "wing_dihedral", "wing_incidence",
    "wing_tc", "wing_camber", "wing_x", "wing_z", "fuse_length", "cabin_width",
    "tail_span", "tail_chord", "tail_x", "tail_z", "tail_incidence",
    "fin_height", "fin_root_chord", "fin_tip_chord", "fin_x", "fin_sweep", "fin_z",
    "gear_track", "gear_wheelbase", "gear_main_x", "wheel_radius",
    "prop_diameter", "prop_z",
)


def read_design_parameters(geometry):
    """Read scalar CSM inputs through the documented pyCAPS value interface."""
    available = set(geometry.despmtr.keys())
    missing = set(CSM_PARAMETERS) - available
    if missing:
        raise ValueError(
            f"Project2.csm is missing expected DESPMTRs: {sorted(missing)}. "
            "Update CSM_PARAMETERS and derive_geometry if names were changed. "
            f"Available names: {sorted(available)}"
        )
    p = {name: float(geometry.despmtr[name].value) for name in CSM_PARAMETERS}
    if not all(math.isfinite(value) for value in p.values()):
        raise ValueError("All geometry parameters must be finite scalars.")
    positive = (
        "wing_area", "wing_AR", "wing_taper", "wing_tc", "fuse_length",
        "cabin_width", "tail_span", "tail_chord", "fin_height",
        "fin_root_chord", "fin_tip_chord", "gear_track", "gear_wheelbase",
        "wheel_radius", "prop_diameter",
    )
    if any(p[name] <= 0 for name in positive):
        raise ValueError("Areas, dimensions, AR, taper and thickness must be positive.")
    return p


def derive_geometry(p):
    """Derive reference geometry for the supplied Cherokee-like CSM recipe.

    DESPMTRs are accessible directly. CSM SET variables such as span are not
    exposed through geometry.outpmtr unless declared OUTPMTR in the CSM.
    Therefore derive those values here; no CSM edits are required.

    These formulas assume the current model: straight wing leading edge,
    linear taper/dihedral, rectangular horizontal tail, and trapezoidal fin.
    Update them if the CSM construction changes (sweep, twist, extra panels).
    """
    S = p["wing_area"]                 # ft^2, gross reference planform area
    AR = p["wing_AR"]
    taper = p["wing_taper"]
    b = math.sqrt(S * AR)              # ft, full projected span
    cr = 2.0 * S / (b * (1.0 + taper))
    ct = taper * cr
    mac = (2.0 / 3.0) * cr * (1 + taper + taper**2) / (1 + taper)
    y_mac = (b / 6.0) * (1 + 2 * taper) / (1 + taper)
    iw = math.radians(p["wing_incidence"])
    dih = math.radians(p["wing_dihedral"])

    # Match the CSM's station scaling exactly: tail/fin/gear stations use lx;
    # wing_x and wing_z are independent and are NOT multiplied by lx.
    lx = p["fuse_length"] / 23.5
    wing_mac_le = np.array([p["wing_x"], y_mac,
                            p["wing_z"] + y_mac * math.tan(dih)])
    wing_qc = wing_mac_le + np.array([0.25 * mac * math.cos(iw), 0.0,
                                      -0.25 * mac * math.sin(iw)])
    # Symmetry-plane representative quarter-MAC station, not a measured AC.
    wing_qc[1] = 0.0
    ih = math.radians(p["tail_incidence"])
    htail_qc = np.array([p["tail_x"] * lx + 0.25 * p["tail_chord"] * math.cos(ih),
                        0.0,
                        p["tail_z"] - 0.25 * p["tail_chord"] * math.sin(ih)])
    Sh = p["tail_span"] * p["tail_chord"]
    Sv = 0.5 * p["fin_height"] * (p["fin_root_chord"] + p["fin_tip_chord"])
    fin_taper = p["fin_tip_chord"] / p["fin_root_chord"]
    z_fin_mac = p["fin_height"] / 3 * (1 + 2 * fin_taper) / (1 + fin_taper)
    fin_mac = (2 / 3) * p["fin_root_chord"] * (
        1 + fin_taper + fin_taper**2) / (1 + fin_taper)
    fin_qc = np.array([p["fin_x"] * lx
                      + p["fin_sweep"] * lx * z_fin_mac / p["fin_height"]
                      + 0.25 * fin_mac,
                      0.0, p["fin_z"] + z_fin_mac])

    return {
        "wing_area_ft2": S,
        "wing_AR": AR,
        "wing_span_ft": b,
        "wing_root_chord_ft": cr,
        "wing_tip_chord_ft": ct,
        "wing_MAC_ft": mac,
        "wing_y_MAC_ft": y_mac,
        "wing_taper": taper,
        "wing_tc": p["wing_tc"],
        # Reference-planform sweep, before applying whole-section incidence.
        # Straight LE does not imply zero quarter-chord sweep if taper != 1.
        "wing_sweep_c4_deg": math.degrees(math.atan2(0.25 * (ct - cr), b / 2)),
        "wing_MAC_LE_cad_ft": wing_mac_le,
        "wing_quarter_MAC_cad_ft": wing_qc,
        "htail_area_ft2": Sh,
        "htail_AR": p["tail_span"]**2 / Sh,
        "htail_quarter_MAC_cad_ft": htail_qc,
        "vtail_area_ft2": Sv,
        "vtail_AR": p["fin_height"]**2 / Sv,  # fin height, not twice its height
        "vtail_taper": fin_taper,
        "vtail_sweep_c4_deg": math.degrees(math.atan2(
            p["fin_sweep"] * lx + 0.25 * (p["fin_tip_chord"] - p["fin_root_chord"]),
            p["fin_height"])),
        "vtail_quarter_MAC_cad_ft": fin_qc,
        "wing_to_htail_c4_dx_ft": htail_qc[0] - wing_qc[0],
        "wing_to_vtail_c4_dx_ft": fin_qc[0] - wing_qc[0],
        "gear_main_cad_ft": np.array([p["gear_main_x"] * lx,
                                      p["gear_track"] / 2, p["wheel_radius"]]),
        "gear_nose_cad_ft": np.array([(p["gear_main_x"] - p["gear_wheelbase"]) * lx,
                                      0.0, p["wheel_radius"]]),
        "gear_wheelbase_ft": p["gear_wheelbase"] * lx,
        "prop_ground_clearance_ft": p["prop_z"] - p["prop_diameter"] / 2,
        "wing_area_m2": S * FT_TO_M**2,
        "wing_span_m": b * FT_TO_M,
        "wing_MAC_m": mac * FT_TO_M,
    }


# %% 4. Reusable CG and coordinate operations (L14+15 slide 18)
def loaded_cg_cad_ft(weights_lbf, positions_cad_ft):
    """Fixed-datum CG of one loading case from component WEIGHTS and CG stations.

    Supply actual estimated component CGs, not CAD solid centroids or seat-box
    centers. Engine, airframe, equipment, fuel and people all need entries.
    Zero weights allow an absent occupant or empty fuel tank in a loading case.
    """
    weights = np.asarray(weights_lbf, dtype=float)
    positions = np.asarray(positions_cad_ft, dtype=float)
    if weights.ndim != 1 or positions.shape != (weights.size, 3):
        raise ValueError("Use N weights and an N-by-3 array of CAD CG positions.")
    if (not np.all(np.isfinite(weights)) or not np.all(np.isfinite(positions))
            or np.any(weights < 0) or weights.sum() <= 0):
        raise ValueError("Weights/positions must be finite, weights nonnegative, total positive.")
    return np.average(positions, axis=0, weights=weights)


def cad_position_to_body_m(position_cad_ft, cg_cad_ft):
    """Translate a CAD point to current CG, rotate axes, and convert ft to m.

    Accepts a single length-3 point or an N-by-3 array. Use only for positions;
    a force or free vector is rotated without subtracting the CG.
    """
    relative = np.asarray(position_cad_ft, dtype=float) - np.asarray(cg_cad_ft, dtype=float)
    return (relative @ CAD_TO_BODY.T) * FT_TO_M


# %% Demo reference data -- used only with --demo, never a real-run fallback.
# These are the ORIGINAL model dimensions, not another set of design controls.
_DEMO_INPUTS = {'description': 'Geometry snapshot of ORIGINAL supplied CSM; used ONLY by --demo, never as a '
                'fallback for Project2.csm.',
 'baseline_DESPMTR': {'wing_area': 160.0,
                      'wing_AR': 5.625,
                      'wing_taper': 1.0,
                      'wing_dihedral': 7.0,
                      'wing_incidence': 2.0,
                      'wing_tc': 0.15,
                      'wing_camber': 0.02,
                      'wing_x': 6.8,
                      'wing_z': 2.7,
                      'fuse_length': 23.5,
                      'cabin_width': 3.5,
                      'tail_span': 10.0,
                      'tail_chord': 2.5,
                      'tail_x': 20.8,
                      'tail_z': 3.35,
                      'tail_incidence': 0.0,
                      'fin_height': 3.95,
                      'fin_root_chord': 4.5,
                      'fin_tip_chord': 2.15,
                      'fin_x': 19.0,
                      'fin_sweep': 2.1,
                      'fin_z': 3.35,
                      'gear_track': 10.0,
                      'gear_wheelbase': 6.2,
                      'gear_main_x': 10.1,
                      'wheel_radius': 0.7,
                      'wheel_width': 0.5,
                      'prop_diameter': 6.3333333333,
                      'prop_z': 3.9,
                      'show_fuselage': 1.0,
                      'show_payload': 0.0,
                      'show_details': 1.0},
 'fuselage_wetted_area_ft2': 160.0}


# %% 5. Run discipline models for one design trial

def _main():
    import argparse
    import csv
    import json
    import warnings
    from project2_models import (raymer_weights, AircraftAerodynamics,
        PistonPropulsion, NeuralFoilSection, TabulatedSection, DemoSection,
        atmosphere, FT, KNOT)

    parser = argparse.ArgumentParser(description="MAE 451 Project 2 conceptual design and submission report")
    parser.add_argument("--profile", action="store_true", default=PROFILE_RUN)
    parser.add_argument("--mode", choices=["baseline","mission","closure","sizing","validation","report"], default=ANALYSIS_MODE)
    parser.add_argument("--csm", type=Path, default=CSM_FILE)
    parser.add_argument("--demo", action="store_true", help="Synthetic polars and saved geometry: SOFTWARE CHECK ONLY")
    parser.add_argument("--polar-dir", type=Path, help="Directory with wing.csv and tail.csv; otherwise NeuralFoil")
    parser.add_argument("--sweeps", action="store_true", default=RUN_SWEEPS, help="Also write alpha/flap and speed/altitude sweeps")
    parser.add_argument("--output", type=Path, default=OUTPUT_FOLDER)
    args = parser.parse_args()
    _RUNTIME['output_folder'] = args.output.resolve()
    _RUNTIME['mode'] = args.mode
    if args.profile:
        import cProfile
        profiler=cProfile.Profile()
        profiler.enable()
        _RUNTIME['profiler']=profiler
    cfg = make_configuration()
    folder = Path(__file__).resolve().parent
    args.output.mkdir(parents=True, exist_ok=True)

    # Keep the Problem alive while using its geometry and EGADS bodies.
    geometry_started=perf_counter()
    problem = None
    geometry = None
    if args.demo:
        warnings.warn("DEMO: synthetic section curves + original geometry snapshot. "
                      "Results are NOT aircraft predictions.", stacklevel=1)
        p = cfg["demo"]["baseline_DESPMTR"]
        g = derive_geometry(p)
        g["fuselage_wetted_area_ft2"] = cfg["demo"]["fuselage_wetted_area_ft2"]
    else:
        try:
            import pyCAPS
        except ImportError as exc:
            raise SystemExit("Use your ESP-configured Python environment for pyCAPS. "
                             "--demo checks the software without ESP.") from exc
        if not args.csm.is_file():
            raise FileNotFoundError(f"CSM file not found: {args.csm}")
        run_dir = folder / "caps_runs" / datetime.now().strftime("run_%Y%m%d_%H%M%S_%f")
        run_dir.parent.mkdir(parents=True, exist_ok=True)
        problem = pyCAPS.Problem(problemName=str(run_dir), capsFile=str(args.csm.resolve()), outLevel=ESP_OUTPUT_LEVEL)
        geometry = problem.geometry
        for name, value in GEOMETRY_OVERRIDES.items():
            if name not in geometry.despmtr.keys():
                raise ValueError(f"Geometry override is not a DESPMTR: {name}")
            geometry.despmtr[name].value = value
        p = read_design_parameters(geometry)
        g = derive_geometry(p)
        bodies, units = geometry.bodies()  # Forces actual ESP build.
        print(f"Imported {args.csm.name}; CAPS length units={units}; expected feet.")
        if "Fuselage" not in bodies:
            raise ValueError("Expected a body named Fuselage. Restore show_fuselage=1 "
                             "and keep the original body attributes/orientation.")
        # pyEGADS returns (volume, area, CG, inertia); item 1 is area.
        # Use only the fuselage envelope here, never all cosmetic/overlapping bodies.
        g["fuselage_wetted_area_ft2"] = float(bodies["Fuselage"].getMassProperties()[1])
        bbox = np.asarray(bodies["Fuselage"].getBoundingBox(), dtype=float).reshape(-1)
        if np.min(bbox[[0,2]]) < -1e-4:
            raise ValueError("The model appears rotated or translated from its original "
                             "x-aft/z-up CAD frame. Remove the final body-axis conversion "
                             "from CSM or update the import/position conventions.")

    _RUNTIME['geometry_load_build_s']=perf_counter()-geometry_started
    if not np.isclose(cfg["weights"]["htail_tc"], .10) or not np.isclose(cfg["weights"]["vtail_tc"], .10):
        raise ValueError("Current CSM hardcodes NACA0010 tails: update CSM and section model together.")
    w = cfg["weights"]
    total_gal = w["usable_fuel_gal"] + w["unusable_fuel_gal"]
    if min(w["usable_fuel_gal"],w["unusable_fuel_gal"]) < 0 or total_gal <= 0:
        raise ValueError("Positive total fuel capacity and nonnegative usable/unusable split required.")
    if not 0 <= w["integral_tank_volume_fraction"] <= 1 or not 0 <= w["wing_fuel_fraction"] <= 1:
        raise ValueError("Fuel fractions must lie between zero and one.")

    weights = raymer_weights(p,g,cfg,cfg["design"]["trial_MTOW_lbf"])
    loading = weights.loading(cfg["design"]["occupant_weights_lbf"],
                              cfg["design"]["trial_usable_fuel_gal"],p,g,cfg)
    polar_started=perf_counter()
    if args.demo:
        wing_section,tail_section = DemoSection(p["wing_camber"]),DemoSection(0.)
        polar_source = "DEMO SYNTHETIC CURVES - NOT AIRFOIL DATA"
    elif args.polar_dir:
        wing_section = TabulatedSection(args.polar_dir / "wing.csv")
        tail_section = TabulatedSection(args.polar_dir / "tail.csv")
        polar_source = str(args.polar_dir.resolve())
    else:
        wing_section = NeuralFoilSection(p["wing_camber"],p["wing_tc"],
            flaps=cfg["aero"]["flap_settings_deg"],hinge=cfg["aero"]["flap_hinge_xc"])
        tail_section = NeuralFoilSection(0.,.10,flaps=(0.,))
        polar_source = wing_section.label

    _RUNTIME['section_polar_setup_s']=perf_counter()-polar_started
    if args.mode == "validation":
        from project2_validation import run_validation
        validation_started=perf_counter()
        result=run_validation(p,g,cfg,wing_section,tail_section,args.output/"validation",demo=args.demo)
        _RUNTIME['analysis_wall_time_s']=perf_counter()-validation_started
        _RUNTIME['analysis_status']='validation_comparison_written'
        return
    if args.mode != "baseline":
        from project2_mission import run_project_workflow
        def rebuild(candidate):
            if geometry is not None:
                for name,value in candidate.items():
                    if name in geometry.despmtr.keys():
                        geometry.despmtr[name].value=value
                imported=read_design_parameters(geometry)
                derived=derive_geometry(imported)
                bodies,_=geometry.bodies()
                derived["fuselage_wetted_area_ft2"]=float(bodies["Fuselage"].getMassProperties()[1])
                return derived
            # --demo has a fixed fuselage; wing/tail formula changes are explicit.
            derived=derive_geometry(candidate)
            derived["fuselage_wetted_area_ft2"]=g["fuselage_wetted_area_ft2"]
            return derived
        analysis_started=perf_counter()
        if args.mode == "report":
            from project2_report import run_report
            section_cache={(p['wing_camber'],p['wing_tc']):wing_section}
            def section_for(candidate):
                key=(candidate['wing_camber'],candidate['wing_tc'])
                if key not in section_cache:
                    if args.demo:section_cache[key]=DemoSection(candidate['wing_camber'])
                    elif args.polar_dir:
                        name=(f"wing_{round(100*candidate['wing_camber']):1d}4{round(100*candidate['wing_tc']):02d}.csv"
                            if candidate['wing_camber'] else f"wing_00{round(100*candidate['wing_tc']):02d}.csv")
                        path=args.polar_dir/name
                        if not path.exists():raise ValueError(f"Airfoil trade needs {path}; one wing.csv cannot represent every airfoil.")
                        section_cache[key]=TabulatedSection(path)
                    else:section_cache[key]=NeuralFoilSection(*key,
                        flaps=cfg['aero']['flap_settings_deg'],hinge=cfg['aero']['flap_hinge_xc'])
                return section_cache[key]
            run_report(p,g,cfg,section_for,tail_section,derive_geometry,rebuild,args.output/'submission',
                       csm_path=args.csm,demo=args.demo)
            _RUNTIME['analysis_wall_time_s']=perf_counter()-analysis_started
            _RUNTIME['output_folder']=(args.output/'submission').resolve()
            _RUNTIME['analysis_status']='report_written'
            return
        analysis = run_project_workflow(args.mode,p,g,cfg,wing_section,tail_section,
            derive_geometry,rebuild,args.output,demo=args.demo)
        _RUNTIME['analysis_wall_time_s']=perf_counter()-analysis_started
        _RUNTIME['analysis_status']=(analysis['mission'].reason if analysis['mission'] else 'not_started')
        if not args.sweeps:
            return
        closed=analysis["closure"]
        if closed is not None and not closed.converged:
            print("Skipping extra sweeps: weight closure did not converge.")
            return
        p,g,cfg=analysis["geometry"],analysis["derived_geometry"],analysis["configuration"]
        if closed is not None:
            weights=closed.weights
            dispatch=closed.required_fuel_gal
        else:
            weights=raymer_weights(p,g,cfg,cfg["design"]["trial_MTOW_lbf"])
            dispatch=cfg["design"]["trial_usable_fuel_gal"]
        loading=weights.loading(cfg["design"]["occupant_weights_lbf"],dispatch,p,g,cfg)

    baseline_started=perf_counter()
    aero = AircraftAerodynamics(p,g,cfg,wing_section,tail_section)
    propulsion = PistonPropulsion(p["prop_diameter"]*FT,cfg)
    V = cfg["design"]["cruise_speed_kt"]*KNOT
    h = cfg["design"]["cruise_altitude_ft"]*FT
    prop = propulsion.evaluate(V,h,cfg["design"]["baseline_throttle"])
    trim = aero.trim(V,h,loading["weight_N"],loading["cg_cad_ft"],thrust_N=prop["thrust_N"])
    trim["axial_force_residual_N"] = prop["thrust_N"]*math.cos(math.radians(trim["alpha_body_deg"]))-trim["drag_N"]
    # This force residual is acceleration potential, NOT a steady-cruise solution.
    print(f"\nTrial gross weight: {weights.trial_gross_weight_lbf:.1f} lbf")
    print(f"Empty weight: {weights.empty_weight_lbf:.1f} lbf; loaded: {loading['weight_lbf']:.1f} lbf")
    print(f"Gross-weight margin: {loading['gross_weight_margin_lbf']:.1f} lbf (not weight closure)")
    print(f"Loaded CG station: {loading['cg_cad_ft'][0]:.3f} ft; {loading['cg_percent_MAC']:.1f}% MAC")
    print(f"Trim: alpha={trim['alpha_body_deg']:.3f} deg, stabilator={trim['stabilator_deg']:.3f} deg")
    print(f"CL={trim['CL']:.4f}, CDprofile={trim['CD_profile']:.4f}, CDinduced={trim['CD_induced']:.4f}")
    print(f"T-D axial residual: {trim['axial_force_residual_N']:.1f} N; polar source: {polar_source}")
    if trim["section_confidence_min"] < .8:
        warnings.warn("Low section-model confidence: inspect polars before using this result.")

    def serializable(obj):
        if isinstance(obj,np.ndarray):return obj.tolist()
        if hasattr(obj,"__dict__"):return obj.__dict__
        if isinstance(obj,np.generic):return obj.item()
        raise TypeError(type(obj).__name__)
    report = {"demo_only":args.demo,"polar_source":polar_source,"geometry":g,
              "configuration":cfg,"weights":weights,"loading":loading,
              "cruise_condition_pitch_and_normal_trim":trim,"propulsion":prop,
              "limitations":["Mission/closure results are reported separately when requested", "Assumed component CG stations",
                "Generic constant-speed propeller, not a measured CT/CP map",
                "Wing-tail downwash approximate; no propwash or ground effect",
                "Polars/stall/flap performance require validation"]}
    (args.output/"baseline_report.json").write_text(json.dumps(report,default=serializable,indent=2)+"\n")

    def write_csv(filename,rows):
        # Preserve failed operating points as explicit rows, not silent omission.
        fields=list(dict.fromkeys(k for row in rows for k in row))
        with (args.output/filename).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    write_csv("weight_statement.csv",[dict(component=c.name,weight_lbf=c.weight_lbf,
        x_cad_ft=c.cg_cad_ft[0],y_cad_ft=c.cg_cad_ft[1],z_cad_ft=c.cg_cad_ft[2],
        method=c.basis,cg_basis="Initial engineering station assumption") for c in weights.components])

    # Enumerate all seat occupancy combinations and empty/full usable fuel.
    import itertools
    loading_cases=[]
    for seats in itertools.product((0,1),repeat=4):
        for gallons in [0.,w["usable_fuel_gal"]]:
            case=weights.loading(np.array(cfg["design"]["occupant_weights_lbf"])*seats,gallons,p,g,cfg)
            loading_cases.append({"seats_occupied":"".join(map(str,seats)),"usable_fuel_gal":gallons,
                "weight_lbf":case["weight_lbf"],"cg_station_ft":case["cg_cad_ft"][0],
                "cg_percent_MAC":case["cg_percent_MAC"],"gross_weight_margin_lbf":case["gross_weight_margin_lbf"],
                "pilot_present":bool(seats[0]),"note":"Fixed baggage; not a certified allowable CG envelope"})
    write_csv("cg_loading_cases.csv",loading_cases)
    if args.sweeps:
        rows=[]
        for flap in cfg["aero"]["flap_settings_deg"]:
            for alpha in np.arange(-4.,18.01,1.):
                row={"alpha_body_deg":alpha,"flap_deg":flap,"V_kt":V/KNOT,"altitude_ft":h/FT,
                     "stabilator_deg":0.,"demo_only":args.demo}
                try:
                    row.update(aero.evaluate(alpha,V,h,loading["cg_cad_ft"],flap_deg=flap))
                    row["status"]="converged";row["note"]="Untrimmed; flap-speed limits not established"
                except (ValueError,RuntimeError) as exc:row.update(status="failed",error=str(exc))
                rows.append(row)
        write_csv("aerodynamic_alpha_flap_sweep.csv",rows)
        rows=[]
        for altitude_ft in [0.,6000.,10000.]:
            for speed_kt in [55.,70.,85.,100.,115.,130.,145.,160.,175.]:
                row={"V_kt":speed_kt,"altitude_ft":altitude_ft,"demo_only":args.demo}
                pr=propulsion.evaluate(speed_kt*KNOT,altitude_ft*FT,1.)
                row.update({"thrust_available_N":pr["thrust_N"],"power_available_W":pr["shaft_power_W"],
                            "fuel_flow_kg_s":pr["fuel_flow_kg_s"],"prop_efficiency":pr["propulsive_efficiency"],
                            "prop_tip_mach":pr["tip_mach"]})
                try:
                    r=aero.trim(speed_kt*KNOT,altitude_ft*FT,loading["weight_N"],loading["cg_cad_ft"],thrust_N=pr["thrust_N"])
                    row.update(r)
                    row["axial_force_residual_N"]=pr["thrust_N"]*math.cos(math.radians(r["alpha_body_deg"]))-r["drag_N"]
                    row["status"]="normal_and_pitch_trim_only"
                except (ValueError,RuntimeError) as exc:row.update(status="failed",error=str(exc))
                rows.append(row)
        write_csv("speed_altitude_sweep.csv",rows)
    _RUNTIME["baseline_analysis_s"]=perf_counter()-baseline_started
    print(f"Wrote model outputs to {args.output.resolve()}")


def main():
    """Always report real execution time, including failed/interrupted runs."""
    import json
    started=_PROGRAM_STARTED_AT if __name__ == "__main__" else perf_counter()
    _RUNTIME.clear()
    _RUNTIME['execution_status']='completed'
    try:
        return _main()
    except KeyboardInterrupt:
        _RUNTIME['execution_status']='interrupted'
        raise
    except SystemExit as exc:
        _RUNTIME['execution_status']='completed' if exc.code in (None,0) else 'error'
        raise
    except BaseException as exc:
        _RUNTIME['execution_status']='error'
        _RUNTIME['exception']=f"{type(exc).__name__}: {exc}"
        raise
    finally:
        profiler=_RUNTIME.pop('profiler',None)
        if profiler is not None:
            profiler.disable()
        elapsed=perf_counter()-started
        _RUNTIME['total_wall_time_s']=elapsed
        _RUNTIME['total_wall_time_min']=elapsed/60
        out=Path(_RUNTIME.pop('output_folder',OUTPUT_FOLDER))
        hours,rem=divmod(elapsed,3600);minutes,seconds=divmod(rem,60)
        label=f"{int(hours):02d}:{int(minutes):02d}:{seconds:04.1f}"
        message=f"Actual computer runtime: {label} ({elapsed:.2f} s)"
        print("\n"+message,flush=True)
        # Reporting must not hide the original exception or interrupt.
        try:
            out.mkdir(parents=True,exist_ok=True)
            (out/'runtime_report.json').write_text(json.dumps(_RUNTIME,indent=2)+"\n")
            (out/'runtime_summary.txt').write_text(message+"\n"+"\n".join(
                f"{key}: {value:.3f} s" for key,value in _RUNTIME.items()
                if key.endswith('_s') and isinstance(value,(int,float)))+"\n")
            summary=out/'mission_summary.txt'
            if summary.exists() and 'analysis_wall_time_s' in _RUNTIME and _RUNTIME.get('mode') in ('mission','closure','sizing'):
                with summary.open('a') as handle:handle.write("\n"+message+"\n")
            if profiler is not None:
                import io,pstats
                profiler.dump_stats(str(out/'run_profile.prof'))
                stream=io.StringIO()
                pstats.Stats(profiler,stream=stream).sort_stats('cumulative').print_stats(35)
                (out/'profile_summary.txt').write_text(stream.getvalue())
        except OSError as exc:
            print(f"Could not save runtime report: {exc}",flush=True)


if __name__ == "__main__":
    main()
