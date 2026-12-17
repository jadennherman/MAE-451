"""Diagnostic views of the existing clean aero model."""

from matplotlib import pyplot as plt
import numpy as np


TECH_COLORS = {"Supercritical": "#255574", "Conventional": "#a46149"}
LIFT_COLORS = ("#468d82", "#255574", "#806293")
REFERENCE_COLOR = "#77818b"


def finish(fig, path, title):
    fig.suptitle(title)
    for ax in fig.axes:
        ax.grid(alpha=0.23)
        ax.set_axisbelow(True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def plot_diagnostics(output_dir, model, design, altitude_m, altitude_ft, cg, mass_kg):
    technology = (
        ("Supercritical", model.a.supercritical_korn_factor),
        ("Conventional", model.a.standard_korn_factor),
    )
    condition = f"{altitude_ft:,.0f} ft ISA · {cg:g}% MAC"
    mach_values = np.arange(60, 87) / 100

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3), layout="constrained", sharey=True)
    for ax, (name, factor) in zip(axes, technology):
        for cl, color in zip((0.45, 0.55, 0.65), LIFT_COLORS):
            points = [model.at_lift(mach, altitude_m, cl, cg, factor) for mach in mach_values]
            ax.plot(mach_values, [1e4 * p["cd_wave"] for p in points],
                    label=f"Wave · $C_L$ {cl:.2f}", color=color)
        # The current model gives the same parasite term for all CL and wing technology inputs.
        ax.plot(mach_values, [1e4 * p["cd_parasite"] for p in points],
                label="Parasite · all cases", color=REFERENCE_COLOR, ls="--")
        ax.axvline(0.78, color=REFERENCE_COLOR, ls=":", lw=1)
        ax.annotate("Cruise Mach 0.78", xy=(0.78, 0.96), xycoords=("data", "axes fraction"),
                    xytext=(5, 0), textcoords="offset points",
                    fontsize=8, color="#515b65", va="top")
        ax.set(title=f"{name} wing · Korn factor {factor:.2f}", xlabel="Mach")
    axes[0].set_ylabel("Drag coefficient (1 count = 0.0001)")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left")
    finish(fig, output_dir / "fixed_lift_drag.png", f"Drag at fixed lift coefficient · {condition}")

    cruise = {name: next(r for r in design if r["mass_kg"] == mass_kg and r["wing_korn_factor"] == factor)
              for name, factor in technology}
    fig, ((cl_ax, mdd_ax), (load_ax, wave_ax)) = plt.subplots(
        2, 2, figsize=(10.8, 6.4), layout="constrained", sharex=True)
    for name, factor in technology:
        point = model.at_lift(0.78, altitude_m, cruise[name]["cl"], cg, factor, include_wing_strips=True)
        strips = point["wing_strips"]
        span = 100 * strips["span_fraction"]
        if name == "Supercritical":
            cl_ax.plot(span, strips["section_cl"], color=TECH_COLORS[name])
            load_ax.plot(span, point["q_pa"] * strips["chord_m"] * strips["section_cl"] / 1000,
                         color=TECH_COLORS[name])
        mdd_ax.plot(span, strips["section_mdd"], color=TECH_COLORS[name], label=name)
        wave_ax.plot(span, 1e4 * strips["section_cd_wave"], color=TECH_COLORS[name], label=name)
    cl_ax.set(title="Section lift coefficient", ylabel="$c_l$")
    load_ax.set(title="Lift per unit span", ylabel="kN/m", xlabel="Semispan from centerline (%)")
    mdd_ax.axhline(0.78, color=REFERENCE_COLOR, ls="--", lw=1, label="Cruise Mach 0.78")
    mdd_ax.set(title="Local drag-divergence Mach", ylabel="$M_{DD}$")
    wave_ax.set(title="Section wave drag", ylabel="Local $c_{d,w}$ (counts)",
                xlabel="Semispan from centerline (%)")
    for ax in fig.axes:
        ax.axvline(span[0], color=REFERENCE_COLOR, ls="--", lw=1)
        ax.axvline(100 * model.geometry.design.kinkFraction, color=REFERENCE_COLOR, ls=":", lw=1)
        ax.set_xlim(0, 100)
    for ax in (mdd_ax, wave_ax):
        ax.legend(frameon=False, fontsize=8)
    kink_pct = 100 * model.geometry.design.kinkFraction
    fig.supxlabel(f"Vertical markers show the first exposed strip (dashed, {span[0]:.1f}% semispan)"
                  f" and the wing kink (dotted, {kink_pct:g}%).", fontsize=9)
    finish(fig, output_dir / "spanwise_cruise.png",
           f"Wing section results · Mach 0.78 · {mass_kg / 1000:g} t · {condition}")

    fig, (polar_ax, efficiency_ax) = plt.subplots(1, 2, figsize=(10.8, 4.3), layout="constrained")
    lift_values = np.linspace(0, model.a.clean_cl_screen, 46)
    for name, factor in technology:
        points = [model.at_lift(0.78, altitude_m, cl, cg, factor) for cl in lift_values]
        cd = [p["cd"] for p in points]
        efficiency = [p["lift_to_drag"] for p in points]
        color = TECH_COLORS[name]
        polar_ax.plot(cd, lift_values, label=name, color=color)
        efficiency_ax.plot(lift_values, efficiency, label=name, color=color)
        polar_ax.scatter(cruise[name]["cd"], cruise[name]["cl"], color=color, s=27, zorder=3)
        efficiency_ax.scatter(cruise[name]["cl"], cruise[name]["lift_to_drag"], color=color, s=27, zorder=3)
    polar_ax.axvline(cruise["Supercritical"]["cd_parasite"], color=REFERENCE_COLOR, ls="--",
                     lw=1, label="Parasite only")
    polar_ax.set(title="Trimmed drag polar", xlabel="$C_D$", ylabel="$C_L$")
    efficiency_ax.set(title="Lift-to-drag ratio", xlabel="$C_L$", ylabel="$L/D$")
    polar_ax.legend(frameon=False, fontsize=8)
    efficiency_ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.supxlabel(f"Markers show the {mass_kg / 1000:g} t level-flight point.", fontsize=9)
    finish(fig, output_dir / "cruise_polar.png", f"Clean polar · Mach 0.78 · {condition}")
