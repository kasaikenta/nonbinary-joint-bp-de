"""Shared styling for the archived combined comparison plot."""

BLUE = "#225D89"
GREEN = "#176D62"
GOLD = "#9F5D19"
INK = "#182B3A"
MUTED = "#506578"


def configure_axis(ax, degrees, ylim):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DCE5EC", linewidth=0.8)
    ax.set_xticks(degrees)
    ax.set_ylim(*ylim)
    ax.tick_params(colors=MUTED, length=0, pad=7)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color("#CCD9E2")
    ax.set_xlabel("Extension degree  $m$", labelpad=11)
