"""Dimension the independent twinjet geometry written to ESP."""

from dataclasses import dataclass
from math import hypot, radians, sqrt, tan
from pathlib import Path


ROOT = Path(__file__).resolve().parent
TEMPLATE = ROOT / "twinjet.csm.in"


@dataclass(frozen=True)
class Design:
    area: float = 124.
    aspect_ratio: float = 10.25
    wing_station: float = 12.85
    sweep_deg: float = 27.
    tail_area: float = 30.
    center_height: float = .76
    nose_station: float = 3.28
    main_station: float = 19.20
    ground_depth: float = 4.38


def dimensions(design):
    span = sqrt(design.area * design.aspect_ratio)
    taper = .30
    root = 2 * design.area / (span * (1 + taper))
    tip = root * taper

    def mean_chord(c, t):
        return 2 * c * (1 + t + t*t) / (3 * (1 + t))

    def span_centroid(halfspan, t):
        return halfspan * (1 + 2*t) / (3 * (1 + t))

    horizontal_ar, horizontal_taper, horizontal_x, horizontal_z = 4.5, .39, 31.75, .52
    hspan = sqrt(design.tail_area * horizontal_ar) / 2
    hr = design.tail_area / (hspan * (1 + horizontal_taper))
    vertical_area, vertical_span, vertical_taper, vertical_x, vertical_z = 23.5, 5.8, .33, 30.95, 1.23
    vr = 2 * vertical_area / (vertical_span * (1 + vertical_taper))
    eng_y = 5.30
    sweep = tan(radians(design.sweep_deg))
    leading = design.wing_station + eng_y * sweep + root * (1 - taper) * eng_y / (2 * span)
    engine_x = leading - 2.05
    main_y, offset, main_tire = 3.56, .95, .61
    mount_z = -1.01 + main_y * tan(radians(5.3))
    return {
        "fuselageLength": 38.15, "fuselageDiameter": 4.08, "cabinStart": 5.5, "cabinEnd": 29.42,
        "cabinFloorZ": -.42, "pressurizedStart": 2.60, "pressurizedEnd": 30.77,
        "structuralStart": .95, "structuralEnd": 36.8, "apuX": 36.4, "cockpitX": 3.52,
        "premiumRows": 0, "premiumSeatsPerRow": 4, "premiumFirstRowX": 5.75, "premiumPitch": .95,
        "economyRows": 29, "economySeatsPerRow": 6, "economyPartialRowSeats": 1,
        "economyFirstRowX": 5.75, "economyPitch": .785, "exitGapAfterRow": 12, "exitPitchIncrement": .27,
        "rowSeatDepth": .42, "wingArea": design.area, "wingSpan": span, "wingRootX": design.wing_station,
        "wingRootZ": -1.01, "wingSweep": design.sweep_deg, "wingDihedral": 5.3, "kinkFraction": .40,
        "rootChord": root, "tipChord": tip, "rootThickness": .145, "kinkThickness": .121,
        "tipThickness": .103, "tipWashout": 2.25,
        "horizontalArea": design.tail_area, "horizontalAR": horizontal_ar, "horizontalSweep": 31.,
        "horizontalRootX": horizontal_x, "horizontalRootZ": horizontal_z, "horizontalRootThickness": .105,
        "horizontalTipThickness": .09, "horizontalHalfSpan": hspan,
        "horizontalTipX": horizontal_x + hspan*tan(radians(31.)) + hr*(1-horizontal_taper)/4,
        "verticalArea": vertical_area, "verticalSpan": vertical_span, "verticalSweep": 37.,
        "verticalRootX": vertical_x, "verticalRootZ": vertical_z, "verticalRootThickness": .112,
        "verticalTipThickness": .091,
        "verticalTipX": vertical_x + vertical_span*tan(radians(37.)) + vr*(1-vertical_taper)/4,
        "nacelleLength": 4.35, "nacelleY": eng_y, "nacelleX": engine_x, "nacelleZ": -2.12,
        "pylonLowerChord": 2.55, "pylonUpperChord": 2.26, "pylonThickness": .115,
        "pylonTopX": leading + .62, "forwardHoldStart": 6.76, "forwardHoldEnd": 13.87,
        "aftHoldStart": max(21.0, design.main_station + 1.43), "aftHoldEnd": 28.50,
        "centerTankLength": 2.95, "centerTankWidth": 2.84, "centerTankHeight": design.center_height,
        "groundZ": -design.ground_depth, "noseGearX": design.nose_station, "mainGearX": design.main_station,
        "mainGearTrack": 2*main_y, "mainGearPivotOffset": offset, "mainPivotZ": mount_z,
        "mainTireRadius": main_tire, "mainTireSpacing": .58, "noseTireRadius": .37,
        "noseTireSpacing": .31, "noseTireWidth": .22, "noseGearLength": design.ground_depth - .37 - 1.19,
        "mainGearLength": hypot(mount_z + design.ground_depth - main_tire, offset),
        "noseBayLength": design.ground_depth - .37 - 1.19 + .37 + .22 + .055,
    }, {
        "wingMeanChord": mean_chord(root, taper),
        "wingQuarterX": design.wing_station + root/4 + span_centroid(span/2, taper)*sweep,
        "horizontalQuarterX": horizontal_x + hr/4 + span_centroid(hspan, horizontal_taper)*tan(radians(31.)),
        "verticalQuarterX": vertical_x + vr/4 + span_centroid(vertical_span, vertical_taper)*tan(radians(37.)),
        "centerTankX": 15.52, "engineCGX": engine_x+1.91, "kinkChord": root+(tip-root)*.40,
        "horizontalRootChord": hr, "horizontalTipChord": hr*horizontal_taper,
        "verticalRootChord": vr, "verticalTipChord": vr*vertical_taper,
    }


def write_geometry(path, design):
    parameters, outputs = dimensions(design)
    header = [f"despmtr {name} {value:.14g}" for name, value in parameters.items()]
    header.extend(f"set {name} {value:.14g}" for name, value in outputs.items())
    path.write_text("\n".join(header) + "\n\n" + TEMPLATE.read_text())
