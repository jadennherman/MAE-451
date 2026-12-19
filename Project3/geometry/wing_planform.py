"""Shared ESP wing resizing parameters at fixed taper and center-tank station."""

from math import sqrt


def wing_overrides(geometry, area, ar):
    d = geometry.design
    span = sqrt(area * ar)
    scale = area / d.wingArea * d.wingSpan / span
    root = d.rootChord * scale
    return {"wingArea": area, "wingSpan": span, "rootChord": root, "tipChord": d.tipChord * scale,
            "tankChordFraction": (geometry.outputs.centerTankX - d.wingRootX) / root}
