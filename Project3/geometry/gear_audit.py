"""Screen tricycle-gear placement and rotation against the working ESP geometry."""

import argparse
import csv
import hashlib
import json
from math import atan2, cos, degrees, hypot, radians, sin, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from Project3.aerodynamics.aero_model import G0, CleanAero, standard_atmosphere, write_csv
from Project3.weights.weights_model import DEFAULT_CSM, read_geometry


PROJECT = Path(__file__).resolve().parents[1]
COMPRESSION_M = (0, .15, .30)
CG_HEIGHTS_M = (2.5, 3.0, 3.5, 3.75, 4.0, 4.5)
PITCH_GUIDELINE_DEG = 15
ROLL_GUIDELINE_DEG = 5
NOSE_LOAD_GUIDELINE = (8, 15)
OVERTURN_MAX_DEG = 63
LIFTOFF_STALL_RATIO = 1.10
BODY_GROUPS = ("Fuselage", "Wing", "HorizontalTail", "VerticalTail", "Nacelle", "Pylon")


def exterior_samples(resolution, csm_path=DEFAULT_CSM, *, design_overrides=None):
    """Tessellate the ESP exterior and hold only the vertex coordinates."""
    import pyCAPS
    from pyEGADS import egads

    points = {name: [] for name in BODY_GROUPS}
    with TemporaryDirectory(prefix="project3-gear-") as scratch:
        problem = pyCAPS.Problem(str(Path(scratch) / "gear"), capsFile=str(csm_path), outLevel=0)
        try:
            geometry = problem.geometry
            for name, value in (design_overrides or {}).items():
                geometry.despmtr[name].value = value
            for flag in ("showCabin", "showBaggage", "showFuelTanks", "showExtendedGear", "showGearBays"):
                geometry.cfgpmtr[flag].value = 0
            bodies, _ = geometry.bodies()
            for body in bodies.values():
                name = body.attributeRet("_name")
                if name not in points:
                    continue
                tess = body.makeTessBody(resolution)
                count = len(body.getBodyTopos(egads.FACE))
                points[name].extend(np.asarray(tess.getTessFace(i)[0]) for i in range(1, count + 1))
                del tess
        finally:
            problem.close()
    return {name: np.concatenate(samples) for name, samples in points.items()}


def contact_angle(points, pivot, axis, compression):
    """First surface point to reach the ground during one positive rotation."""
    results = []
    for name, vertices in points.items():
        arm = vertices[:, axis] - pivot[axis]
        outboard = arm > 0
        if not np.any(outboard):
            continue
        eligible = vertices[outboard]
        height = eligible[:, 2] - pivot[2] - compression
        angles = np.arctan2(height, arm[outboard])
        index = int(angles.argmin())
        results.append((degrees(angles[index]), name, eligible[index]))
    return min(results, key=lambda r: r[0])


def clearance_at_angle(vertices, pivot, axis, compression, angle_deg):
    angle = radians(angle_deg)
    return float(np.min((vertices[:, 2] - pivot[2] - compression) * cos(angle)
                        - (vertices[:, axis] - pivot[axis]) * sin(angle)))


def cg_screens(geometry, mission, envelope):
    d, o = geometry.design, geometry.outputs
    mac_le = o.wingQuarterX - .25 * o.wingMeanChord
    wheelbase = d.mainGearX - d.noseGearX
    tread_y = (d.mainGearTrack + d.mainTireSpacing) / 2
    bounds = (
        ("Primary mission CG", mission["minimum_primary_cg_pct_mac"], mission["maximum_primary_cg_pct_mac"]),
        ("Raw loading envelope", min(float(r["forward_cg_pct_mac"]) for r in envelope),
         max(float(r["aft_cg_pct_mac"]) for r in envelope)),
    )
    rows, angles = [], []
    for label, forward, aft in bounds:
        for end, fraction in (("forward", forward), ("aft", aft)):
            x = mac_le + fraction / 100 * o.wingMeanChord
            arm = d.mainGearX - x
            nose_load_pct = 100 * arm / wheelbase
            support_distance = tread_y * (x - d.noseGearX) / hypot(wheelbase, tread_y)
            rows.append({"loading_case": label, "cg_end": end, "cg_pct_mac": fraction, "cg_x_m": x,
                         "nose_load_pct": nose_load_pct,
                         "nose_load_screen": NOSE_LOAD_GUIDELINE[0] <= nose_load_pct <= NOSE_LOAD_GUIDELINE[1],
                         "tipback_cg_height_limit_m": arm / np.tan(radians(PITCH_GUIDELINE_DEG))})
            for height in CG_HEIGHTS_M:
                angles.append({
                    "loading_case": label, "cg_end": end, "assumed_cg_height_above_ground_m": height,
                    "tipback_angle_deg": degrees(atan2(arm, height)),
                    "overturn_angle_deg": degrees(atan2(height, support_distance)),
                })
    return rows, angles


def rotation_screen(aero, takeoff_mass, cg_pct_mac, screen_inputs, contact_rows):
    _, rho, sound, _ = standard_atmosphere(0)
    results = []
    for high_lift, parameters in screen_inputs["high_lift_cases"].items():
        target_cl = parameters["takeoff_cl_max"] / LIFTOFF_STALL_RATIO**2
        speed = sqrt(2 * takeoff_mass * G0 / (rho * aero.area * target_cl))
        # Invert the existing linear clean trim/lift relation using points within its tested CL interval.
        low = aero.at_lift(speed / sound, 0, .25, cg_pct_mac)["alpha_deg"]
        high = aero.at_lift(speed / sound, 0, .75, cg_pct_mac)["alpha_deg"]
        for case in contact_rows:
            angle = case["pitch_contact_deg"]
            clean_cl = .25 + (angle - low) * .50 / (high - low)
            results.append({
                "high_lift_case": high_lift, "ground_clearance_loss_m": case["ground_clearance_loss_m"],
                "takeoff_mass_kg": takeoff_mass, "takeoff_cg_pct_mac": cg_pct_mac,
                "liftoff_speed_kt_tas": speed * 3600 / 1852,
                "pitch_contact_deg": angle, "lift_coefficient_needed": target_cl,
                "estimated_clean_cl_at_contact": clean_cl,
                "additional_trimmed_cl_needed_at_contact": target_cl - clean_cl,
                "clean_cl_extrapolated_past_screen": clean_cl > aero.a.clean_cl_screen,
            })
    return results


def plot(path, d, points, rows, angles, contacts, roll_pivot):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    fig, ((pitch_ax, roll_ax), (nose_ax, angle_ax)) = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    ground = d.groundZ
    body = points["Fuselage"]
    x_edges = np.linspace(body[:, 0].min(), body[:, 0].max(), 190)
    bins = np.clip(np.searchsorted(x_edges, body[:, 0]) - 1, 0, len(x_edges) - 2)
    lower, upper = np.full(len(x_edges) - 1, np.inf), np.full(len(x_edges) - 1, -np.inf)
    np.minimum.at(lower, bins, body[:, 2])
    np.maximum.at(upper, bins, body[:, 2])
    sampled = np.isfinite(lower)
    x_centers = (x_edges[1:] + x_edges[:-1]) / 2
    pitch_ax.fill_between(x_centers[sampled], lower[sampled], upper[sampled], color="#5c8497", alpha=.26,
                          label="Fuselage outline")
    pitch_ax.plot([d.noseGearX, d.mainGearX], [ground, ground], "o", color="#263947", label="Wheel contacts")
    pitch_ax.axhline(ground, color="#72838d", lw=.8, ls=":", label="Ground plane")
    x_ray = np.array([d.mainGearX, max(body[:, 0])])
    pitch_ax.plot(x_ray, ground + (x_ray - d.mainGearX) * np.tan(radians(PITCH_GUIDELINE_DEG)),
                  "--", color="#a65b3f", label="15° clearance guideline")
    first = contacts[0]
    pitch_ax.plot([d.mainGearX, first["pitch_contact_x_m"]], [ground, first["pitch_contact_z_m"]],
                  color="#263947", label=f"First contact · {first['pitch_contact_deg']:.1f}°")
    pitch_ax.set(title="Pitch about the main tires", xlabel="Fuselage station (m)",
                 ylabel="Height (m) · expanded scale", ylim=(ground - .6, upper[sampled].max() + 2.5))

    banks = np.linspace(0, 20, 81)
    for name, color in (("Nacelle", "#a65b3f"), ("Wing", "#255b79")):
        clearances = [clearance_at_angle(points[name], roll_pivot, 1, 0, angle) for angle in banks]
        roll_ax.plot(banks, clearances, color=color, label=name)
    roll_ax.axhline(0, color="#263947", ls="--", lw=.8, label="Ground contact")
    roll_ax.axvline(ROLL_GUIDELINE_DEG, color="#72838d", ls=":", lw=1, label="5° roll check")
    roll_ax.set(title="Roll clearance · static extension", xlabel="Bank toward outboard main tire (deg)",
                ylabel="Minimum clearance (m)")

    for label, color in (("Raw loading envelope", "#a65b3f"), ("Primary mission CG", "#255b79")):
        matching = [r for r in rows if r["loading_case"] == label]
        nose_ax.plot([r["cg_pct_mac"] for r in matching], [r["nose_load_pct"] for r in matching],
                     "o-", color=color, label=label)
    nose_ax.axhspan(*NOSE_LOAD_GUIDELINE, color="#4a8c62", alpha=.18, label="8–15% guideline")
    nose_ax.set(title="Static nose-wheel load", xlabel="CG (% MAC)", ylabel="Nose gear share of aircraft weight (%)")

    for label, color in (("Raw loading envelope", "#a65b3f"), ("Primary mission CG", "#255b79")):
        aft = [r for r in angles if r["loading_case"] == label and r["cg_end"] == "aft"]
        forward = [r for r in angles if r["loading_case"] == label and r["cg_end"] == "forward"]
        angle_ax.plot(CG_HEIGHTS_M, [r["tipback_angle_deg"] for r in aft], color=color,
                      label=f"{label} · tip-back")
        angle_ax.plot(CG_HEIGHTS_M, [r["overturn_angle_deg"] for r in forward], color=color, ls="--",
                      label=f"{label} · overturn")
    angle_ax.axhline(PITCH_GUIDELINE_DEG, color="#263947", ls=":", lw=.8, label="15° minimum tip-back")
    angle_ax.axhline(OVERTURN_MAX_DEG, color="#72838d", ls=":", lw=.8, label="63° overturn check")
    angle_ax.set(title="Gear angles versus CG height", xlabel="Assumed vertical CG above ground (m)", ylabel="Angle (deg)")
    for ax in (pitch_ax, roll_ax, nose_ax, angle_ax):
        ax.grid(alpha=.2)
        ax.legend(frameon=False, fontsize=7)
    fig.suptitle("Landing gear geometry and loading checks")
    fig.savefig(path, dpi=190)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "geometry" / "results" / "gear")
    args = parser.parse_args()
    geometry = read_geometry()
    d = geometry.design
    csm_hash = hashlib.sha256(DEFAULT_CSM.read_bytes()).hexdigest()
    mission_folder = PROJECT / "sizing" / "results"
    trade_inputs = json.loads((PROJECT / "trade-studies" / "results" / "inputs.json").read_text())
    for inputs in (trade_inputs, json.loads((mission_folder / "inputs.json").read_text()),
                   json.loads((mission_folder / "stretch" / "inputs.json").read_text()),
                   json.loads((PROJECT / "weights" / "results" / "inputs.json").read_text())):
        if inputs["csm_sha256"] != csm_hash:
            raise ValueError("Refresh weights, both mission closures, and constraint inputs for the working CSM")
    mission = json.loads((mission_folder / "summary.json").read_text())
    stretch = json.loads((mission_folder / "stretch" / "summary.json").read_text())
    with (mission_folder / "stretch" / "mission.csv").open(newline="") as source:
        takeoff_cg = float(next(csv.DictReader(source))["cg_pct_mac"])
    with (PROJECT / "weights" / "results" / "cg_envelope.csv").open(newline="") as source:
        loads, angles = cg_screens(geometry, mission, list(csv.DictReader(source)))

    resolution = (.20, .002, 12)
    points = exterior_samples(resolution)
    pitch_pivot = (d.mainGearX, 0, d.groundZ)
    roll_pivot = (d.mainGearX, (d.mainGearTrack + d.mainTireSpacing) / 2, d.groundZ)
    contacts = []
    for compression in COMPRESSION_M:
        pitch, pitch_body, vertex = contact_angle(points, pitch_pivot, 0, compression)
        roll, roll_body, _ = contact_angle(points, roll_pivot, 1, compression)
        five_degree_clearance = min(clearance_at_angle(vertices, roll_pivot, 1, compression, ROLL_GUIDELINE_DEG)
                                    for vertices in points.values())
        contacts.append({
            "ground_clearance_loss_m": compression, "pitch_contact_deg": pitch,
            "pitch_controlling_body": pitch_body, "pitch_contact_x_m": float(vertex[0]),
            "pitch_contact_z_m": float(vertex[2] - compression), "roll_contact_deg": roll,
            "roll_controlling_body": roll_body, "minimum_clearance_at_5_deg_roll_m": five_degree_clearance,
        })

    rotation = rotation_screen(CleanAero(geometry), stretch["takeoff_mass_kg"], takeoff_cg, trade_inputs, contacts)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, rows in (("surface_clearances", contacts), ("nose_loading", loads),
                       ("cg_height_sensitivity", angles), ("rotation_lift_screen", rotation)):
        write_csv(args.output_dir / f"{name}.csv", rows)
    (args.output_dir / "inputs.json").write_text(json.dumps({
        "csm_sha256": csm_hash, "tessellation_edge_sag_angle": resolution, "pitch_pivot_m": pitch_pivot,
        "roll_pivot_m": roll_pivot, "nose_contact_x_m": d.noseGearX, "cg_heights_above_ground_m": CG_HEIGHTS_M,
        "guidelines": {"pitch_deg": PITCH_GUIDELINE_DEG, "roll_deg": ROLL_GUIDELINE_DEG,
                       "nose_load_pct": NOSE_LOAD_GUIDELINE, "overturn_max_deg": OVERTURN_MAX_DEG},
    }, indent=2) + "\n")
    plot(args.output_dir / "gear_audit.png", d, points, loads, angles, contacts, roll_pivot)
    print(f"Rigid pitch contact {contacts[0]['pitch_contact_deg']:.2f}°, "
          f"roll contact {contacts[0]['roll_contact_deg']:.2f}°; "
          f"minimum clearance at 5° roll {contacts[0]['minimum_clearance_at_5_deg_roll_m']:.3f} m")


if __name__ == "__main__":
    main()
