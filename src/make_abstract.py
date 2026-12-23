"""Draw the graphical abstract from the files in results/. Usage: python src/make_abstract.py"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle

from make_figures import BLUE, CHEMICAL_ACCURACY, EXPERIMENT, GREEN, GREY, ORANGE, RESULTS, gaps

INK, CARD, PURPLE = "#14213D", "#F6F3EC", "#6A4C93"
ATOMS = {"Fe": ("#E06633", 0.21), "C": ("#8A8F96", 0.14), "O": ("#E8200E", 0.13)}   # Jmol colours, radius in inches
BLUES = ["#16406F", "#3F78B5", "#7FA8D3", "#BDD3EA"]                               # orbitals added at each size
SPACES = [(12, "Fe 3d, 4s"), (20, "+ CO π, π*"), (24, "+ two CO σ"), (28, "all valence")]


def card(ax, x, y, width, height, title):
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle="round,pad=0,rounding_size=0.1", fc=CARD, ec="#DDD6C6", lw=0.8))
    ax.text(x + 0.17, y + height - 0.17, title, va="top", size=12, weight="bold", color=INK)


def arrow(ax, start, end):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=16, lw=2, color=INK, shrinkA=0, shrinkB=0))


def ball(ax, x, y, symbol):
    """A sphere with soft light from the upper left."""
    colour, radius = ATOMS[symbol]
    dark, bright = 0.55 * np.array(to_rgb(colour)), 0.35 * np.array(to_rgb(colour)) + 0.65
    for t in np.linspace(0, 1, 40):
        shade = np.array(to_rgb(colour))
        shade = dark + (shade - dark) * min(1, 2 * t) if t < 0.5 else shade + (bright - shade) * (2 * t - 1)
        ax.add_patch(Circle((x - 0.32 * radius * t, y + 0.32 * radius * t), radius * (1 - 0.93 * t), fc=shade, lw=0, zorder=5))


def molecule(ax, x, y, mult, scale=0.4):
    """Draw the optimized geometry to scale."""
    lines = (RESULTS / f"feco_m{mult}-pos-1.xyz").read_text().strip().splitlines()[-3:]
    symbols = [line.split()[0] for line in lines]
    z = np.array([[float(v) for v in line.split()[1:4]] for line in lines])
    along = np.linalg.norm(z - z[symbols.index("Fe")], axis=1)
    place = {s: x + scale * d for s, d in zip(symbols, along)}
    ax.plot([place["Fe"], place["C"]], [y, y], color="#7C8088", lw=6, solid_capstyle="butt", zorder=3)
    for shift in (-0.045, 0, 0.045):
        ax.plot([place["C"], place["O"]], [y + shift] * 2, color="#7C8088", lw=2, solid_capstyle="butt", zorder=3)
    for s in symbols:
        ball(ax, place[s], y, s)
        ax.text(place[s], y - 0.25, s, ha="center", va="top", size=10, color=INK)
    ax.text((place["Fe"] + place["C"]) / 2 + 0.04, y + 0.19, f"{along[symbols.index('C')]:.2f} Å", ha="center", size=10, color=INK)


def gap_plot(ax):
    data = gaps("tz")[0]
    ax.axhline(0, color=GREY, lw=0.8, ls=":")
    ax.axhline(EXPERIMENT, color="black", lw=1.4)
    for method, colour, marker in (("CASSCF", BLUE, "o"), ("NEVPT2", ORANGE, "s")):
        ax.plot(data.index, data[method], color=colour, marker=marker, ms=6, lw=2)
    last = data.index[-1]
    ax.text(last + 0.6, data.NEVPT2[last], "with\nNEVPT2", color=ORANGE, va="center", size=10, weight="bold")
    ax.text(last + 0.6, data.CASSCF[last], "active\nspace only", color=BLUE, va="center", size=10, weight="bold")
    ax.text(11.4, EXPERIMENT + 350, "experiment", size=10)
    ax.text(last, -250, "quintet lower: wrong", size=10, color=GREY, va="top", ha="right")
    ax.set(xticks=data.index, xlim=(11, last + 0.4), ylim=(-8600, 3300), yticks=[-8000, -4000, 0], xlabel="qubits")
    ax.set_ylabel("spin gap (cm$^{-1}$)")


def error_plot(ax):
    vqe = pd.read_csv(RESULTS / "quantum_vqe_cc-pvtz-dk_20q.csv").assign(kind="VQE")
    sqd = pd.read_csv(RESULTS / "quantum_sqd_cc-pvtz-dk_20q.csv")
    sqd = sqd[sqd.kind != "random"].replace({"kind": {"circuit": "SQD", "noisy circuit": "SQD"}})
    data = pd.concat([vqe, sqd])
    data["error"] = (data.e - data.exact) * 1e3
    best = data.groupby(["kind", "mult"]).error.min()
    ax.axvline(CHEMICAL_ACCURACY, color=GREY, lw=1, ls=":")
    ax.text(CHEMICAL_ACCURACY * 1.08, 2.62, "chemical accuracy", size=10, color=GREY, va="center")
    for y, (kind, label, colour) in enumerate((("selected CI", "selected CI\n(classical)", GREEN), ("SQD", "SQD", PURPLE), ("VQE", "VQE", PURPLE))):
        ax.plot(best[kind], [y, y], color=colour, lw=2, zorder=2)
        ax.plot(best[kind, 3], y, "o", ms=9, color=colour)
        ax.plot(best[kind, 5], y, "D", ms=8, mfc="white", mec=colour, mew=2)
        ax.text(0.31, y, label, color=colour, size=10, weight="bold", va="center", ha="right")
    ax.plot([], [], "o", ms=8, color=GREY, label="triplet")
    ax.plot([], [], "D", ms=7, mfc="white", mec=GREY, mew=2, label="quintet")
    ax.legend(loc="lower right", fontsize=10, handletextpad=0.2, borderaxespad=0.1)
    ax.set(xscale="log", xlim=(0.35, 40), ylim=(-0.5, 2.85), yticks=[], xticks=[0.5, 1, 2, 5, 10, 20],
           xticklabels=["0.5", "1", "2", "5", "10", "20"], xlabel="smallest error, 20 qubits (mHa)")
    ax.minorticks_off()
    ax.spines["left"].set_visible(False)
    return best


def graphical_abstract():
    fig = plt.figure(figsize=(10, 6))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 10), ylim=(0, 6), aspect="equal")
    ax.axis("off")
    ax.text(0.2, 5.78, "How many qubits does an iron–CO bond need?", size=19, weight="bold", color=INK, va="top")
    ax.text(0.2, 5.37, "Qubits alone are not enough: the electrons outside the active space matter too.", size=12, color=INK, va="top")

    card(ax, 0.2, 3.05, 2.95, 2.0, "1  Two spin states")
    for mult, y, name, spins, note in ((3, 4.3, "triplet", "↑↑", "ground state"),
                                       (5, 3.5, "quintet", "↑↑↑↑", f"+{EXPERIMENT} cm$^{{-1}}$\n(measured)")):
        molecule(ax, 0.55, y, mult)
        ax.text(1.98, y + 0.08, f"{name} {spins}", size=10, weight="bold", color=INK, va="center")
        ax.text(1.98, y - 0.05, note, size=10, color=INK, va="top")
    arrow(ax, (3.18, 4.05), (3.47, 4.05))

    card(ax, 3.5, 3.05, 3.45, 2.0, "2  Choose the active space")
    ax.text(3.67, 4.55, "1 orbital = 2 qubits", size=10, color=GREY, va="center")
    for row, (qubits, label) in enumerate(SPACES):
        y = 4.2 - 0.29 * row
        ax.text(3.95, y, qubits, size=11, weight="bold", color=INK, ha="right", va="center")
        for i in range(qubits // 2):
            group = sum(2 * i >= size for size, _ in SPACES[:3])
            ax.add_patch(Rectangle((4.05 + 0.125 * i, y - 0.085), 0.105, 0.17, fc=BLUES[group], lw=0))
        ax.text(4.05 + 0.125 * qubits / 2 + 0.06, y, label, size=10, color=INK, va="center")
    arrow(ax, (6.98, 4.05), (7.27, 4.05))

    card(ax, 7.3, 3.05, 2.5, 2.0, "3  Solve it")
    for y, colour, text in ((4.4, BLUE, "Exact: CASSCF"), (4.05, ORANGE, "Correction: NEVPT2"),
                            (3.7, PURPLE, "Quantum: VQE, SQD"), (3.35, GREEN, "Classical: selected CI")):
        ax.add_patch(FancyBboxPatch((7.47, y - 0.13), 2.16, 0.26, boxstyle="round,pad=0,rounding_size=0.13", fc=colour, lw=0))
        ax.text(8.55, y, text, size=10, color="white", ha="center", va="center", weight="bold")
    ax.plot([8.55, 8.55, 2.55], [3.045, 2.94, 2.94], color=INK, lw=2, solid_joinstyle="miter", solid_capstyle="butt")
    for x in (2.55, 7.45):
        arrow(ax, (x, 2.94), (x, 2.73))

    card(ax, 0.2, 0.2, 4.7, 2.53, "The active space alone gives the wrong order")
    gap_plot(fig.add_axes([0.105, 0.115, 0.265, 0.27]))
    card(ax, 5.1, 0.2, 4.7, 2.53, "No quantum advantage")
    error_plot(fig.add_axes([0.635, 0.115, 0.325, 0.27]))
    for a in fig.axes[1:]:
        a.set_facecolor("none")
        a.tick_params(labelsize=10)
        a.xaxis.label.set_size(10)
        a.yaxis.label.set_size(10)
    fig.savefig(RESULTS / "graphical_abstract.png", facecolor="white")
    return fig


if __name__ == "__main__":
    graphical_abstract()
