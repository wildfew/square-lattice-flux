"""Regenerate the manuscript figure with Matplotlib and the decimal Bloch sums."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from check_square_rate import square_sums

ROOT = Path(__file__).resolve().parents[1]


def main():
    from math import pi, sqrt
    fig, (lattice, curve) = plt.subplots(
        1, 2, figsize=(9.1, 3.6), gridspec_kw={"width_ratios": [1, 1.5]},
        constrained_layout=True)
    colors = ["#c4ddeb", "#f6d1a6"]
    for x in range(6):
        for y in range(6):
            lattice.add_patch(Rectangle((x, y), 1, 1, facecolor=colors[x % 2],
                                        edgecolor="#425058", linewidth=0.65))
    lattice.set(xlim=(-0.03, 6.03), ylim=(-0.03, 6.03), aspect="equal")
    lattice.set_axis_off()
    lattice.set_title("A   Trial plaquette flux", loc="left", fontsize=12)
    lattice.legend(handles=[Rectangle((0, 0), 1, 1, facecolor=c, label=lab)
                            for c, lab in zip(colors, [r"$\pi/2-2\epsilon$", r"$\pi/2+2\epsilon$"])],
                   ncol=2, loc="upper center", bbox_to_anchor=(0.5, 0), frameon=False)
    sizes = [3, 5, 7, 9, 15, 25, 41, 63]
    ratios = [float(square_sums(m, m+40)[2]) for m in sizes]
    curve.plot([2*m for m in sizes], ratios, "o-", color="#236080",
               markersize=4, linewidth=1.3, label="Finite Bloch sums")
    curve.axhline(2*sqrt(6)/pi, color="#aa541b", linestyle="--",
                  label=r"Limit $2\sqrt{6}/\pi$")
    curve.axhline(1, color="#55595f", linewidth=1, linestyle=":",
                  label="Threshold for strict lowering")
    curve.set(xlabel="Side length L", ylabel=r"$j_m^2/\delta_m$", ylim=(0.9, 2.35))
    curve.set_title("B   Energy comparison", loc="left", fontsize=12)
    curve.spines[["top", "right"]].set_visible(False)
    curve.legend(frameon=False, fontsize=8, loc="upper right")
    output = ROOT / "figures" / "square-flux.png"
    output.parent.mkdir(exist_ok=True)
    fig.savefig(output, dpi=185)
    plt.close(fig)


if __name__ == "__main__":
    main()
