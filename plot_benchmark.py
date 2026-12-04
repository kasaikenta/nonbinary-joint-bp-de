"""Render the paper's DE figures from the archived endpoint data."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

DIRECTORY = Path(__file__).resolve().parent
SUMMARY = "figure/type_ii_onb_de_20261204/summary.json"
SERIES = (
    ("unrestricted", "All nonzero (polynomial basis)", "#698093"),
    ("restricted", "Basis elements (type II)", "#10796D"),
)
INK = "#182B3A"
MUTED = "#506578"
GRID = "#DCE5EC"


def field_axis(ax, rows, limits, ticks):
    """Plot both ensembles with the same thin capped bars, including m=1."""
    ax.grid(axis="y", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.set_ylim(limits)
    ax.set_yticks(ticks)
    ax.set_xlim(rows[0]["m"] - .48, rows[-1]["m"] + .48)
    ax.set_xticks([row["m"] for row in rows])
    ax.set_xlabel(r"Extension degree $m$")
    ax.set_ylabel("Depolarizing probability (%)")

    for row in rows:
        m = row["m"]
        for index, (key, _, color) in enumerate(SERIES):
            if m == 1:
                bounds = (float(row["exact"]),) * 2
            else:
                bounds = row[key]
            if bounds is None:
                continue
            offset = (-.14, .14)[index] if row["type_ii_available"] else 0
            x = m + offset
            lower, upper = (100 * p for p in bounds)
            ax.vlines(x, lower, upper, color=color, linewidth=1.5,
                      linestyle="--" if m in (2, 3) else "-", zorder=3)
            ax.hlines([lower, upper], x - .09, x + .09,
                      color=color, linewidth=1.7, zorder=4)


def add_legend(ax):
    handles = [Line2D([], [], color=color, lw=2, label=label)
               for _, label, color in SERIES]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, 1.19),
              borderaxespad=0, ncol=2, frameon=False, columnspacing=2.2)


def draw_small_fields(fig, rows):
    """Offsets are in percentage points; the two columns give absolute rates."""
    ax = fig.add_axes([.265, .145, .345, .225])
    degrees = [row for row in rows if row["m"] in (2, 3)]
    positions = []
    labels = []
    for i, row in enumerate(degrees):
        for j, (key, _, color) in enumerate(reversed(SERIES)):
            y = 3.2 - 2.2 * i - j
            lower, upper = (100 * p for p in row[key])
            positions.append(y)
            labels.append(f"$m={row['m']}$   " + ("Type II" if key == "restricted" else "All nonzero"))
            ax.hlines(y, lower - upper, 0, color=color, linewidth=1.35, linestyle="--")
            ax.vlines([lower - upper, 0], y - .17, y + .17, color=color, linewidth=1.7)
            for column, number in [(1.30, lower), (1.80, upper)]:
                ax.text(column, y, f"{number:.5f}%", transform=ax.get_yaxis_transform(),
                        color=color, ha="center", va="center", fontsize=8.6)
    for column, title in [(1.30, "Test point"), (1.80, "Upper bound")]:
        ax.text(column, 1.08, title, transform=ax.transAxes, color=INK,
                ha="center", va="bottom", fontsize=8.6)
    ax.set_xlim(-.0022, .00012)
    ax.set_ylim(-.50, 3.70)
    ax.set_yticks(positions, labels)
    ax.set_xticks([-.002, -.001, 0])
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    ax.grid(axis="x", color=GRID, linewidth=.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("Offset from upper bound\n(percentage points)")


def main():
    rows = json.loads((DIRECTORY / SUMMARY).read_text())["rows"]
    assert [row["m"] for row in rows] == list(range(1, 10))
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "pdf.fonttype": 42,
        "text.color": INK, "axes.labelcolor": INK,
        "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False,
        "axes.edgecolor": "#B9C8D3", "xtick.color": MUTED, "ytick.color": MUTED,
        "xtick.major.size": 0, "ytick.major.size": 0,
    })
    fig = plt.figure(figsize=(6.55, 2.4))
    ax = fig.add_axes([.10, .19, .87, .65])
    field_axis(ax, rows, (2, 10.25), [2, 4, 6, 8, 10])
    add_legend(ax)
    fig.savefig(DIRECTORY / "figure/de-overview.pdf", metadata={"CreationDate": None})
    plt.close(fig)

    fig = plt.figure(figsize=(6.55, 4.35))
    ax = fig.add_axes([.105, .575, .865, .33])
    field_axis(ax, rows[3:], (8.78, 9.81), [8.8, 9.0, 9.2, 9.4, 9.6, 9.8])
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    add_legend(ax)
    draw_small_fields(fig, rows)
    fig.savefig(DIRECTORY / "figure/de-detail.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
