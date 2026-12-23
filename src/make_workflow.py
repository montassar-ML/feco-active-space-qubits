"""Draw the workflow of the project. Usage: python src/make_workflow.py"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle

from make_figures import BLUE, GREEN, GREY, ORANGE, RESULTS

INK, PURPLE = "#14213D", "#6A4C93"
ATOMS = {"Fe": ("#E06633", 0.21), "C": ("#8A8F96", 0.14), "O": ("#E8200E", 0.13)}   # Jmol colours, radius in inches
BLUES = ["#16406F", "#3F78B5", "#7FA8D3", "#BDD3EA"]                               # orbitals added at each size
SPACES = [(12, "Fe 3d and 4s"), (20, "+ CO π and π*"), (24, "+ two CO σ"), (28, "all valence orbitals")]


def card(ax, x, y, width, height, number, title, note):
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle="round,pad=0,rounding_size=0.1", fc="white", ec="#AEB4BF", lw=1.2))
    top = y + height - 0.28
    ax.add_patch(Circle((x + 0.29, top), 0.15, fc=INK, lw=0))
    ax.text(x + 0.29, top - 0.005, number, size=11, weight="bold", color="white", ha="center", va="center")
    ax.text(x + 0.53, top, title, size=13, weight="bold", color=INK, va="center")
    ax.text(x + 0.17, top - 0.32, note, size=10, color=GREY, va="center")


def arrow(ax, start, end, style="-|>", colour=INK):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle=style, mutation_scale=16 if colour == INK else 10,
                                 lw=2 if colour == INK else 1.4, color=colour, shrinkA=0, shrinkB=0))


def ball(ax, x, y, symbol):
    """A sphere with soft light from the upper left."""
    colour, radius = ATOMS[symbol]
    base = np.array(to_rgb(colour))
    dark, bright = 0.55 * base, 0.35 * base + 0.65
    for t in np.linspace(0, 1, 40):
        shade = dark + (base - dark) * 2 * t if t < 0.5 else base + (bright - base) * (2 * t - 1)
        ax.add_patch(Circle((x - 0.32 * radius * t, y + 0.32 * radius * t), radius * (1 - 0.93 * t), fc=shade, lw=0, zorder=5))


def molecule(ax, x, y, mult, scale=0.42):
    """Draw the optimized geometry to scale, from its iron atom at x."""
    lines = (RESULTS / f"feco_m{mult}-pos-1.xyz").read_text().strip().splitlines()[-3:]
    symbols = [line.split()[0] for line in lines]
    xyz = np.array([[float(v) for v in line.split()[1:4]] for line in lines])
    along = np.linalg.norm(xyz - xyz[symbols.index("Fe")], axis=1)
    place = {s: x + scale * d for s, d in zip(symbols, along)}
    ax.plot([place["Fe"], place["C"]], [y, y], color="#7C8088", lw=6, solid_capstyle="butt", zorder=3)
    for shift in (-0.045, 0, 0.045):
        ax.plot([place["C"], place["O"]], [y + shift] * 2, color="#7C8088", lw=2, solid_capstyle="butt", zorder=3)
    for s in symbols:
        ball(ax, place[s], y, s)
        ax.text(place[s], y - 0.26, s, ha="center", va="top", size=11, color=INK)


def pills(ax, x, y, rows, width=2.3, step=0.4):
    for colour, name, note in rows:
        ax.add_patch(FancyBboxPatch((x, y - 0.15), width, 0.3, boxstyle="round,pad=0,rounding_size=0.08", fc=colour, lw=0))
        ax.text(x + 0.12, y, name, size=11, color="white", va="center", weight="bold")
        ax.text(x + width - 0.12, y, note, size=10, color="white", ha="right", va="center")
        y -= step


def levels(ax, x, y, title, upper, lower, note):
    """Two energy levels and the distance between them. A sketch, not to scale."""
    ax.text(x, y, title, size=11, weight="bold", color=INK, va="center")
    for height, label in ((y - 0.34, upper), (y - 0.74, lower)):
        ax.plot([x, x + 0.75], [height] * 2, color=INK, lw=2.2, solid_capstyle="butt")
        ax.text(x + 0.85, height, label, size=10, color=INK, va="center")
    arrow(ax, (x + 0.37, y - 0.73), (x + 0.37, y - 0.35), "<|-|>", GREY)
    ax.text(x, y - 0.94, note, size=10, color=GREY, va="top", linespacing=1.35)


def workflow():
    fig = plt.figure(figsize=(11, 5.3))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, 11), ylim=(0, 5.3), aspect="equal")
    ax.axis("off")
    ax.text(0.2, 4.88, "How many qubits does an iron–CO bond need?", size=18, weight="bold", color=INK, va="center")

    card(ax, 0.2, 0.3, 2.2, 4.1, 1, "Geometry", "DFT (PBE) in CP2K")
    for mult, y, name in ((3, 2.78, "triplet ↑↑"), (5, 1.23, "quintet ↑↑↑↑")):
        ax.text(0.45, y + 0.42, name, size=11, weight="bold", color=INK, va="center")
        molecule(ax, 0.66, y, mult)

    card(ax, 2.7, 0.3, 2.8, 4.1, 2, "Active space", "1 orbital = 2 qubits")
    ax.text(3.32, 3.38, "qubits", size=10, color=GREY, ha="right", va="center")
    ax.text(3.45, 3.38, "orbitals", size=10, color=GREY, va="center")
    for row, (qubits, label) in enumerate(SPACES):
        y = 3.08 - 0.68 * row
        ax.text(3.32, y, qubits, size=12, weight="bold", color=INK, ha="right", va="center")
        for i in range(qubits // 2):
            group = sum(2 * i >= size for size, _ in SPACES[:3])
            ax.add_patch(Rectangle((3.45 + 0.134 * i, y - 0.1), 0.112, 0.2, fc=BLUES[group], lw=0))
        ax.text(3.45, y - 0.25, label, size=10, color=INK, va="center")

    card(ax, 5.8, 2.7, 2.6, 1.7, 3, "Exact solution", "PySCF, for both spin states")
    pills(ax, 5.95, 3.42, ((BLUE, "CASSCF", "exact"), (ORANGE, "NEVPT2", "+ correction")))
    card(ax, 5.8, 0.3, 2.6, 2.0, 4, "Quantum methods", "simulated: ffsim, Qiskit SQD")
    pills(ax, 5.95, 1.37, ((PURPLE, "VQE", "12, 20 qubits"), (PURPLE, "SQD", "20, 24, 28 qubits"),
                          (GREEN, "Selected CI", "classical")), step=0.37)

    card(ax, 8.7, 0.3, 2.1, 4.1, 5, "Compare", "both spin states")
    levels(ax, 8.87, 3.42, "Spin gap", "quintet", "triplet", "with experiment,\nPBE and CCSD(T)")
    levels(ax, 8.87, 1.74, "Energy error", "method", "exact", "with the exact\nenergy of step 3")

    arrow(ax, (2.43, 2.35), (2.68, 2.35))
    arrow(ax, (5.53, 3.4), (5.78, 3.4))
    arrow(ax, (8.43, 3.4), (8.68, 3.4))
    arrow(ax, (8.43, 1.25), (8.68, 1.25))
    arrow(ax, (6.6, 2.67), (6.6, 2.33))
    ax.text(6.75, 2.51, "Hamiltonian", size=10, color=INK, va="center")
    fig.savefig(RESULTS / "workflow.png", facecolor="white")
    return fig


if __name__ == "__main__":
    workflow()
