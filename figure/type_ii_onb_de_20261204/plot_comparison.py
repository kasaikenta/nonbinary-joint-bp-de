#!/usr/bin/env python3
"""Plot DE results with type-II basis-element labels against the previous benchmark."""
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "field_sweep_20261204"))
from plot_thresholds import INK, MUTED, configure_axis

RESTRICTED = "#10796D"
ORIGINAL = "#698093"


def interval(ax, x, bounds, color, *, analytic_upper=False):
    low, high = [100 * p for p in bounds]
    ax.vlines(x, low, high, color=color, linewidth=2.1,
              linestyles="--" if analytic_upper else "-", zorder=4)
    ax.hlines([low, high], x-0.085, x+0.085, color=color, linewidth=2.1, zorder=4)


def small_field_endpoints(fig, rows):
    small = fig.add_axes((.276,.168,.398,.159))
    labels = []
    positions = []
    for index, row in enumerate(r for r in rows if r["m"] in (2,3)):
        for j,(key, name, color) in enumerate((
            ("restricted", "Type II", RESTRICTED),
            ("unrestricted", "All nonzero", ORIGINAL),
        )):
            y = 3.25-(index*2+j)-(0.32*index)
            low, high = (100*p for p in row[key])
            labels.append(f"m = {row['m']}   {name}")
            positions.append(y)
            small.hlines(y, low-high, 0, color=color, linewidth=1.8, linestyles="--", zorder=4)
            small.vlines([low-high,0],y-.13,y+.13,color=color,linewidth=1.8,zorder=5)
            small.annotate(f"{low:.5f}%",xy=(1.25,y),xycoords=small.get_yaxis_transform(),
                           ha="center",va="center",color=color,annotation_clip=False)
            small.annotate(f"{high:.5f}%",xy=(1.58,y),xycoords=small.get_yaxis_transform(),
                           ha="center",va="center",color=color,annotation_clip=False)
    small.set_xlim(-.0022,.00012)
    small.set_ylim(-.6,3.80)
    small.set_yticks(positions,labels)
    small.set_xticks([-.002,-.0015,-.001,-.0005,0])
    small.xaxis.set_major_formatter(FormatStrFormatter("%.4f"))
    small.set_axisbelow(True)
    small.grid(axis="x",color="#DCE5EC",linewidth=.8)
    small.tick_params(axis="both",colors=MUTED,length=0,pad=7,labelsize=9)
    for spine in ("top","right","left"):
        small.spines[spine].set_visible(False)
    small.spines["bottom"].set_color("#CCD9E2")
    small.set_xlabel("Offset from the analytic upper bound (percentage points)",labelpad=7,fontsize=9.5)
    for x,label in [(1.25,"Convergence point"),(1.58,"Analytic upper bound")]:
        small.annotate(label,xy=(x,1.035),xycoords="axes fraction",ha="center",
                       va="bottom",fontsize=8.5,color=MUTED,annotation_clip=False)
    fig.text(.085,.367,"Small-field endpoints",fontsize=13,fontweight="bold")


def main():
    rows = json.loads((ROOT / "summary.json").read_text())["rows"]
    plt.rcParams.update({
        "font.family":"DejaVu Sans", "font.size":11, "text.color":INK,
        "axes.labelcolor":INK, "axes.titlecolor":INK, "savefig.facecolor":"white",
    })
    fig=plt.figure(figsize=(11.6,7.35))
    overview=fig.add_axes((.085,.482,.402,.296))
    detail=fig.add_axes((.56,.482,.40,.296))
    fig.text(.085,.935,"BP thresholds with type-II basis-element labels",fontsize=20,fontweight="bold")
    fig.text(.085,.875,"Density evolution for independent (2, 6) X/Z graphs without an orthogonality constraint",
             fontsize=11,color=MUTED)
    configure_axis(overview,range(1,10),(2,10.2))
    overview.set_xlim(.6,9.45)
    overview.set_yticks([2,4,6,8,10])
    overview.set_ylabel("Physical depolarizing probability (%)",labelpad=10)
    overview.set_title("All extension degrees",loc="left",pad=12,fontweight="bold")
    exact = float(rows[0]["exact"])
    interval(overview,1-.14,(exact,exact),ORIGINAL)
    interval(overview,1+.14,(exact,exact),RESTRICTED)

    configure_axis(detail,range(4,10),(8.78,9.81))
    detail.set_xlim(3.55,9.45)
    detail.set_yticks([8.8,9,9.2,9.4,9.6,9.8])
    detail.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    detail.set_title("Detail for larger fields",loc="left",pad=12,fontweight="bold")
    for row in rows[1:]:
        m=row["m"]
        restricted = row["restricted"]
        x = m-.14 if restricted else m
        interval(overview,x,row["unrestricted"],ORIGINAL,analytic_upper=m<4)
        if restricted:
            interval(overview,m+.14,restricted,RESTRICTED,analytic_upper=m<4)
        if m >= 4:
            interval(detail,x,row["unrestricted"],ORIGINAL)
            if restricted:
                interval(detail,m+.14,restricted,RESTRICTED)

    small_field_endpoints(fig,rows)

    legend=[
        Line2D([],[],color=RESTRICTED,linewidth=2.2,label="Type-II coordinates, basis elements only"),
        Line2D([],[],color=ORIGINAL,linewidth=2.2,label="Polynomial coordinates, all nonzero elements"),
        Line2D([],[],color=INK,linestyle="--",linewidth=1.8,label="Range ending at an analytic upper bound"),
        Line2D([],[],color=INK,linestyle="-",linewidth=1.8,label="Observed transition range"),
    ]
    fig.legend(handles=legend,loc="lower left",bbox_to_anchor=(.074,.035),ncol=2,
               frameon=False,columnspacing=2.4,fontsize=8.5)
    fig.text(.085,.016,"Both binary bars show the exact threshold. Type-II bases are unavailable at m = 4, 7, 8.",
             color=MUTED,fontsize=8.5)
    fig.savefig(ROOT/"type_ii_threshold_comparison.png",dpi=240)
    plt.close(fig)


if __name__=="__main__":
    main()
