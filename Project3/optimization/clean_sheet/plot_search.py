"""Plot the independent twinjet design search and verified design."""

from csv import DictReader
import json

from Project3.optimization.clean_sheet.geometry import ROOT


def main():
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    results = ROOT / "results"
    with (results / "direct_samples.csv").open(newline="") as file:
        rows = list(DictReader(file))
    summary = json.loads((results / "summary.json").read_text())
    winner = summary["verified"]
    fig, (wing_ax, fuel_ax) = plt.subplots(1, 2, figsize=(10, 4.3), layout="constrained")
    for passed, color, label in (
        (False, "#a2a7ab", "Missed a preliminary screen"),
        (True, "#236182", "Passed preliminary screens"),
    ):
        sub = [r for r in rows if (r["feasible"] == "True") == passed]
        wing_ax.scatter([float(r["area"]) for r in sub], [float(r["aspect_ratio"]) for r in sub],
                        s=20, color=color, alpha=.85, label=label)
        fuel_ax.scatter([float(r["stretch_takeoff_kg"])/1000 for r in sub],
                        [float(r["block_fuel_kg"]) for r in sub], s=20, color=color, alpha=.85, label=label)
    wing_ax.scatter(winner["area"], winner["aspect_ratio"], s=128, marker="*", color="#8e4a29",
                    zorder=5, label="Verified candidate")
    fuel_ax.scatter(winner["stretch_takeoff_kg"]/1000, winner["block_fuel_kg"], s=128, marker="*",
                    color="#8e4a29", zorder=5, label="Verified candidate")
    a, b = summary["bounds"]["area"]
    points = [a + (b-a)*i/100 for i in range(101)]
    wing_ax.plot(points, [(118*.3048)**2 / x for x in points], color="#333333", ls="--", label="118 ft span limit")
    wing_ax.set(xlabel="Wing area (m²)", ylabel="Wing aspect ratio", title="Sampled wing geometries",
                ylim=summary["bounds"]["aspect_ratio"])
    fuel_ax.set(xlabel="3,500 nmi takeoff mass (t)", ylabel="BOS–MIA block fuel (kg)",
                title="Closed aircraft and route fuel")
    for ax in (wing_ax, fuel_ax):
        ax.grid(alpha=.2)
        ax.legend(frameon=False, fontsize=8, loc="best")
    fig.savefig(results / "design_search.png", dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    main()
