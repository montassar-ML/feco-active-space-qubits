"""Draw both figures from the files in results/. Usage: python src/make_figures.py"""
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

RESULTS = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "results"
EXPERIMENT, UNCERTAINTY = 1135, 25                 # cm-1, doi:10.1063/1.464580
CHEMICAL_ACCURACY = 1.6                            # mHa
GREY, BLUE, ORANGE, GREEN = "#5F6670", "#1F5FA8", "#C4580A", "#2E7D5B"
BASES = {"dz": "cc-pVDZ-DK", "tz": "cc-pVTZ-DK"}
plt.rcParams.update({"font.family": "sans-serif", "font.size": 10, "axes.labelsize": 11,
                     "axes.titlesize": 11, "axes.titlelocation": "left",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "savefig.dpi": 200})


def gaps(basis):
    """The gap of each active space, in cm-1, and the NEVPT2 gaps of the spaces with a core orbital."""
    text = (RESULTS / f"active_{basis}.txt").read_text()
    core = re.findall(r"(\d+) qubits  NEVPT2 gap with the core orbital in the space: (-?\d+)", text)
    rows = re.findall(r"^\s*(\d+) qubits\s+CASSCF\s+(-?\d+)\s+NEVPT2\s+(-?\d+)", text, re.M)
    table = pd.DataFrame({int(q): (int(a), int(b)) for q, a, b in rows}, index=["CASSCF", "NEVPT2"])
    return table.T.sort_index(), [(int(q), int(gap)) for q, gap in core]


def gap_against_qubits():
    fig, ax = plt.subplots(figsize=(7, 4.4), layout="constrained")
    ax.axhspan(EXPERIMENT - UNCERTAINTY, EXPERIMENT + UNCERTAINTY, color="black", lw=0)
    ax.axhline(0, color=GREY, lw=0.8, ls=":")
    styles = {"CASSCF": (BLUE, "o", "active space only"),
              "NEVPT2": (ORANGE, "s", "with NEVPT2")}
    for method, (colour, marker, label) in styles.items():
        for basis, name in BASES.items():
            data = gaps(basis)[0][method]
            ax.plot(data.index, data, color=colour, marker=marker, ms=6, lw=1.6,
                    ls="--" if basis == "dz" else "-", mfc="white" if basis == "dz" else colour,
                    label=f"{label}, {name}")
        core = gaps("dz")[1] + gaps("tz")[1]
        if method == "CASSCF" and core:
            ax.plot([q for q, _ in core], [gap for _, gap in core], ls="", marker="x", ms=7, mew=1.6,
                    color=GREY, label="with NEVPT2, core orbital in the space")
    ax.annotate("experiment", (12, EXPERIMENT), xytext=(0, 5), textcoords="offset points")
    ax.text(21, 120, "triplet lower", va="bottom", color=GREY, fontsize=9)
    ax.text(21, -120, "quintet lower", va="top", color=GREY, fontsize=9)
    ax.set(xlabel="qubits (two for each active orbital)", xticks=[12, 20, 24, 28],
           ylabel="gap, quintet minus triplet (cm$^{-1}$)", xlim=(11.4, 28.6))
    ax.grid(axis="y", color="#E6E8EB", lw=0.7)
    ax.set_axisbelow(True)
    fig.legend(loc="outside lower center", ncols=2)
    fig.savefig(RESULTS / "gap.png")
    return fig


def quantum_errors(basis="tz", qubits=28):
    data = pd.read_csv(RESULTS / f"quantum_sqd_cc-pv{basis}-dk_{qubits}q.csv")
    data["error"] = (data.e - data.exact) * 1e3
    styles = {"random": (GREY, "x", ":", "random bitstrings"),
              "circuit": (BLUE, "o", "-", "SQD, perfect circuit"),
              "noisy circuit": (ORANGE, "s", "-", "SQD, 1% bit flips"),
              "selected CI": (GREEN, "^", "--", "selected CI (classical)")}
    fig, axes = plt.subplots(1, 2, figsize=(8, 4), sharey=True, layout="constrained")
    for ax, mult, name in zip(axes, (3, 5), ("Triplet", "Quintet")):
        for kind, (colour, marker, line, label) in styles.items():
            d = data[(data.mult == mult) & (data.kind == kind)].sort_values("size")
            ax.plot(d["size"], d.error, color=colour, marker=marker, ls=line, ms=6, lw=1.5, label=label)
        ax.axhline(CHEMICAL_ACCURACY, color=GREY, lw=1, ls=":", zorder=0)
        ax.set(xscale="log", yscale="log", title=name, xlabel="configurations in the subspace",
               yticks=[1, 10, 100], yticklabels=["1", "10", "100"])
        ax.grid(color="#E6E8EB", lw=0.7)
        ax.margins(0.08)
    axes[0].annotate("chemical accuracy (1.6 mHa)", (0.02, CHEMICAL_ACCURACY), xytext=(0, 3),
                     xycoords=("axes fraction", "data"), textcoords="offset points", fontsize=9, color=GREY)
    axes[0].set_ylabel("error against the exact energy (mHa)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside lower center", ncols=4)
    fig.savefig(RESULTS / "quantum_errors.png")
    return fig


if __name__ == "__main__":
    gap_against_qubits()
    quantum_errors()
