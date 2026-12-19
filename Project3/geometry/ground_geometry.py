"""Shared ESP surface sampling and ground clearance calculations."""

from math import cos, degrees, radians, sin
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from Project3.weights.weights_model import DEFAULT_CSM


COMPRESSION_M = (0, .15, .30)
PITCH_GUIDELINE_DEG = 15
ROLL_GUIDELINE_DEG = 5
NOSE_LOAD_GUIDELINE = (8, 15)
OVERTURN_MAX_DEG = 63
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
