"""Round 2 figures. Run: .venv/Scripts/python.exe -m src.figures_round2"""
import json
import os

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from src.figures import BLUE, INK, INK2, ORANGE, ROOT, save  # also applies the dark style

R2 = os.path.join(ROOT, "results", "round2")


def journals_vs_patents():
    pt = json.load(open(os.path.join(ROOT, "results", "tables.json")))["text_int_counts"]
    jt = json.load(open(os.path.join(R2, "strand4_tables.json")))["journal_int_counts"]
    s4 = json.load(open(os.path.join(R2, "strand4.json")))
    ks = np.arange(20, 101)
    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    for ax, tab, name, w in [(axes[0], pt, "US patents, 1976-2016", 121.0),
                             (axes[1], jt, "Journal articles (Molecules, ACS Omega, Beilstein JOC)",
                              s4["S4_H1"]["W"])]:
        v = np.array([tab[str(k)] for k in ks], float)
        v = v / v[ks <= 97].sum() * 100
        ax.bar(ks, v, width=0.8, color=[ORANGE if k % 5 == 0 else BLUE for k in ks], linewidth=0)
        ax.set_ylabel("% of yields 20-97")
        ax.set_title(f"{name}: Whipple {w:.0f}", loc="left", color=INK, fontsize=11)
    axes[1].set_xlabel("Reported yield (%)")
    axes[0].legend(handles=[Patch(color=ORANGE, label="multiple of 5"), Patch(color=BLUE, label="other integers")],
                   frameon=False, labelcolor=INK2, loc="upper left")
    fig.suptitle("Journals round more than patents, and almost never write 100%", x=0.06, ha="left",
                 color=INK, fontsize=13)
    save(fig, "05_journals_vs_patents.png")


def overshoot():
    s3 = json.load(open(os.path.join(R2, "strand3.json")))
    rows = [("Salt product", s3["S3_H1_salt"], 1.5), ("Per extra H-bond donor", s3["S3_H2_hbd"], 1.10),
            ("High-boiling solvent (DMF, DMSO, water)", s3["S3_H3_high_boiling"], 1.3)]
    fig, ax = plt.subplots(figsize=(9, 3.2))
    for i, (lab, r, bar) in enumerate(rows):
        col = ORANGE if r["pass"] else BLUE
        ax.plot(r["ci"], [i, i], color=col, lw=3)
        ax.plot(r["or"], i, "o", color=col, ms=10)
        ax.plot(bar, i, "|", color=INK2, ms=18, mew=2)
        ax.text(r["or"], i + 0.25, f"{r['or']:.2f}", ha="center", color=INK, fontsize=10)
    ax.axvline(1, color=INK2, lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_xticks([0.7, 1, 1.5, 2, 3, 5, 7], ["0.7", "1", "1.5", "2", "3", "5", "7"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_yticks(range(3), [r[0] for r in rows])
    ax.set_ylim(-0.6, 2.7)
    ax.set_xlabel("Odds ratio for weighing out more than 100% (grey tick = pre-registered bar)")
    ax.set_title("Salts, not solvents, push yields over 100%", loc="left", color=INK, fontsize=12)
    save(fig, "06_overshoot_odds.png")


def rounding_by_cell():
    s1 = json.load(open(os.path.join(R2, "strand1.json")))
    z = np.load(os.path.join(R2, "kaggle", "round-yields-rounding-model-real-fit", "real_fit.npz"))
    tot = z["pi5"] + z["pi10"]
    cells = [(i, c) for i, c in enumerate(s1["cells"]) if c["interpreted"]]
    fig, ax = plt.subplots(figsize=(9, 5))
    for row, (i, c) in enumerate(cells):
        lo, hi = np.quantile(tot[:, i], [0.025, 0.975])
        m = tot[:, i].mean()
        ax.plot([lo * 100, hi * 100], [row, row], color=BLUE, lw=3)
        ax.plot(m * 100, row, "o", color=BLUE, ms=8)
    ax.set_yticks(range(len(cells)), [f"{c['cell'][0]}  {c['cell'][1].replace('_', ' ')}" for _, c in cells])
    ax.invert_yaxis()
    ax.set_xlabel("Share of integer yields rounded to a multiple of 5 or 10 (%), 95% credible interval")
    ax.set_title("The rounding model: 1 yield in 20 rounded since 2000 in every reaction type, 1 in 10 before 1990",
                 loc="left", color=INK, fontsize=12)
    save(fig, "07_rounding_by_cell.png")


if __name__ == "__main__":
    journals_vs_patents()
    overshoot()
    rounding_by_cell()
