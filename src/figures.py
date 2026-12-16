"""Figures from results/*.json. Run: .venv/Scripts/python.exe -m src.figures"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SURF, INK, INK2, GRID = "#191919", "#efefef", "#9c9c9c", "#383838"
BLUE, ORANGE, AQUA = "#338ced", "#e76624", "#00a888"

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
})


def save(fig, name):
    fig.savefig(os.path.join(ROOT, "figures", name), dpi=160, bbox_inches="tight")
    plt.close(fig)


def main():
    r = json.load(open(os.path.join(ROOT, "results", "results.json")))
    t = json.load(open(os.path.join(ROOT, "results", "tables.json")))
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)

    # 1. Hero: the comb
    ks = np.arange(20, 101)
    text = np.array([t["text_int_counts"][str(k)] for k in ks], float)
    calc = np.array([t["calc_rounded_counts"][str(k)] for k in ks], float)
    calc_scaled = calc * text[(ks <= 97)].sum() / calc[(ks <= 97)].sum()
    fig, ax = plt.subplots(figsize=(11, 5))
    colors = [ORANGE if k % 5 == 0 else BLUE for k in ks]
    ax.bar(ks, text, width=0.8, color=colors, linewidth=0)
    ax.plot(ks, calc_scaled, color=INK, lw=2, label="Yield computed from the stated amounts (scaled)")
    handles = [plt.Line2D([], [], color=INK, lw=2, label="Yield computed from the stated amounts (scaled)"),
               Patch(color=BLUE, label="Reported yield, other integers"),
               Patch(color=ORANGE, label="Reported yield, multiple of 5")]
    ax.set_xlabel("Reported yield (%)")
    ax.set_ylabel("Reactions")
    ax.set_xlim(19, 101.5)
    ax.legend(handles=handles, frameon=False, loc="upper left", labelcolor=INK2)
    ax.set_title("Reported yields in US patents spike at multiples of 5 and at 100%\n"
                 f"{int(r['H1']['n_window']):,} deduplicated reactions in the 23-97 window, "
                 f"Whipple index {r['H1']['W']:.0f} (100 = no heaping)",
                 loc="left", color=INK, fontsize=12)
    save(fig, "01_comb.png")

    # 2. Whipple by year
    yr = r["exploratory"]["W_by_year"]
    ys = np.array([int(y) for y in yr])
    ws = np.array([yr[str(y)]["W"] for y in ys])
    fig, ax = plt.subplots(figsize=(10, 4.5))
    ax.axhline(100, color=INK2, lw=1, ls="--")
    ax.text(1976.3, 102, "no heaping", color=INK2, fontsize=10)
    ax.plot(ys, ws, color=BLUE, lw=2, marker="o", ms=5)
    for e, v in r["H2"]["eras"].items():
        a, b = (int(x) for x in e.split("-"))
        ax.plot([a, b], [v["W"]] * 2, color=ORANGE, lw=3, alpha=0.9, solid_capstyle="round")
    ax.plot([], [], color=ORANGE, lw=3, label="Era mean")
    ax.plot([], [], color=BLUE, lw=2, marker="o", label="Single year")
    ax.legend(frameon=False, labelcolor=INK2)
    ax.set_ylim(90, 170)
    ax.set_ylabel("Whipple index")
    ax.set_title("Heaping fell through the 1990s, then stopped falling", loc="left", color=INK, fontsize=12)
    save(fig, "02_whipple_by_year.png")

    # 3. What sits behind a reported 100%
    bins = np.array(t["calc_for_text100_bins"])
    h = np.array(t["calc_for_text100"])
    fig, ax = plt.subplots(figsize=(10, 4.5))
    mids = bins[:-1] + 0.5
    ax.bar(mids, h, width=0.85, color=[ORANGE if m > 100.5 else BLUE for m in mids], linewidth=0)
    ax.axvline(100, color=INK2, lw=1, ls="--")
    s = r["H4"]["H4b"]
    ax.legend(handles=[Patch(color=ORANGE, label="Computed yield above 100% (reported value capped)"),
                       Patch(color=BLUE, label="Computed yield 100% or below")],
              frameon=False, labelcolor=INK2)
    ax.set_xlabel("Yield computed from the stated amounts (%)")
    ax.set_ylabel("Reactions reported as 100%")
    ax.set_title(f"{s['share']*100:.0f}% of reactions written as '100%' weighed out more than 100%",
                 loc="left", color=INK, fontsize=12)
    save(fig, "03_behind_100.png")

    # 4. Rounding direction
    h3 = r["H3"]
    rows = [("Multiple of 5", h3["share_up"], h3["ci"], ORANGE),
            ("Other integers", h3["comparison_not_multiple_of_5"]["share_up"],
             h3["comparison_not_multiple_of_5"]["ci"], BLUE)]
    fig, ax = plt.subplots(figsize=(8, 3))
    for i, (lab, v, c, col) in enumerate(rows):
        ax.plot(c, [i, i], color=col, lw=3)
        ax.plot(v, i, "o", color=col, ms=10)
        ax.text(v, i + 0.22, f"{v:.3f}", ha="center", color=INK, fontsize=10)
    ax.axvline(0.5, color=INK2, lw=1, ls="--")
    ax.axvline(0.6, color=INK2, lw=1, ls=":")
    ax.text(0.6, 1.55, "pre-registered bar 0.60", color=INK2, fontsize=9, ha="center")
    ax.set_yticks([0, 1], [r_[0] for r_ in rows])
    ax.set_ylim(-0.6, 1.8)
    ax.set_xlim(0.4, 0.65)
    ax.set_xlabel("Share of rounded yields that sit above the computed yield")
    ax.set_title("Rounding to a multiple of 5 is not rounding up", loc="left", color=INK, fontsize=12)
    save(fig, "04_rounding_direction.png")


if __name__ == "__main__":
    main()
