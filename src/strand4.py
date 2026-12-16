"""Strand 4: journal yields vs patents (PREREGISTRATION_ROUND2.md).

Run: .venv/Scripts/python.exe -m src.strand4 audit   -> docs/s4_audit_sample.md (read by hand)
     .venv/Scripts/python.exe -m src.strand4 run     -> results/round2/strand4.json
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

from src.metrics import cluster_ratio_boot, ci, poisson_weights, whipple_from

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results", "round2")
DROPPED_PATTERNS = []  # filled from the audit verdict, see docs/s4_audit.md


def load_matches():
    rows = []
    for p in glob.glob(os.path.join(ROOT, "data", "journals", "matches_*.jsonl")):
        with open(p, encoding="utf-8") as fh:
            rows += [json.loads(l) for l in fh]
    d = pd.DataFrame(rows)
    d["v"] = d["value"].astype(float)
    d["is_int"] = ~d["value"].str.contains(r"\.")
    return d


def audit():
    d = load_matches()
    out = ["# S4-K1 audit sample", "", "50 random matches per pattern, seed 20261210. Verdict per row: Y = the number is the isolated yield of a reaction, N = not.", ""]
    for pat, g in d.groupby("pattern"):
        s = g.sample(n=min(50, len(g)), random_state=20261210)
        out.append(f"## {pat} ({len(g):,} matches)\n")
        for i, r in enumerate(s.itertuples(), 1):
            ctx = r.ctx.replace("|", "/")
            out.append(f"{i}. [{r.value}] ...{ctx}...")
        out.append("")
    open(os.path.join(ROOT, "docs", "s4_audit_sample.md"), "w", encoding="utf-8").write("\n".join(out))
    print(d["pattern"].value_counts().to_string())


def run():
    os.makedirs(RES, exist_ok=True)
    d = load_matches()
    d = d[~d["pattern"].isin(DROPPED_PATTERNS)]
    ints = d[d["is_int"]]
    v = ints["v"].to_numpy()
    win = (v >= 23) & (v <= 97)
    mult = win & (np.mod(v, 5) == 0)
    codes, uniq = pd.factorize(ints["pmc"])
    num = np.bincount(codes, weights=mult, minlength=len(uniq))
    den = np.bincount(codes, weights=win, minlength=len(uniq))
    Wj = poisson_weights(len(uniq), seed=11)
    bj = cluster_ratio_boot(num, den, Wj, scale=500)
    wj = whipple_from(num.sum(), den.sum())
    h1 = {"n_window": int(den.sum()), "n_articles": int(len(uniq)), "W": wj, "ci": list(ci(bj)),
          "pass": bool(wj >= 110 and ci(bj)[0] > 105)}

    # Patents 2010-2016, same Whipple, own bootstrap
    pt = pd.read_pickle(os.path.join(ROOT, "data", "clean.pkl"))
    pt = pt[(pt["era"] == "2010-2016") & pt["text_int"] & np.isfinite(pt["text"])]
    pv = pt["text"].to_numpy()
    pwin = (pv >= 23) & (pv <= 97)
    pmult = pwin & (np.mod(pv, 5) == 0)
    pc, pu = pd.factorize(pt["patent"])
    pnum = np.bincount(pc, weights=pmult, minlength=len(pu))
    pden = np.bincount(pc, weights=pwin, minlength=len(pu))
    bp = cluster_ratio_boot(pnum, pden, poisson_weights(len(pu), seed=12), scale=500)
    wp = whipple_from(pnum.sum(), pden.sum())
    diff = bp - bj
    h2 = {"W_patents_2010_2016": wp, "W_journals": wj, "diff_patent_minus_journal": wp - wj,
          "diff_ci": list(ci(diff)), "pass": bool(wj < wp and ci(diff)[0] > 0)}

    def spike(vals):
        c100 = np.sum(vals == 100)
        return float(c100 / np.mean([np.sum(vals == k) for k in range(95, 100)]))

    h3 = {"journal_ratio": spike(v), "patent_ratio_all_years": 2.217, "patent_ratio_2010_2016": spike(pv)}
    h3["pass"] = bool(h3["journal_ratio"] < h3["patent_ratio_all_years"])

    ex = {"by_journal": {}, "by_pattern": {}, "share_over_100": float(np.mean(d["v"] > 100)),
          "integer_share": float(d["is_int"].mean())}
    for k, g in ints.groupby("journal"):
        gv = g["v"].to_numpy(); w_ = (gv >= 23) & (gv <= 97)
        ex["by_journal"][k] = {"W": whipple_from(np.sum(w_ & (gv % 5 == 0)), w_.sum()), "n": int(w_.sum()),
                               "articles": int(g["pmc"].nunique())}
    for k, g in ints.groupby("pattern"):
        gv = g["v"].to_numpy(); w_ = (gv >= 23) & (gv <= 97)
        ex["by_pattern"][k] = {"W": whipple_from(np.sum(w_ & (gv % 5 == 0)), w_.sum()), "n": int(w_.sum())}
    yr = {}
    for y_, g in ints.groupby("year"):
        gv = g["v"].to_numpy(); w_ = (gv >= 23) & (gv <= 97)
        if w_.sum() >= 500:
            yr[str(int(y_))] = {"W": whipple_from(np.sum(w_ & (gv % 5 == 0)), w_.sum()), "n": int(w_.sum())}
    ex["W_by_year"] = yr
    tables = {"journal_int_counts": {str(k): int(np.sum(v == k)) for k in range(0, 121)}}
    out = {"dropped_patterns": DROPPED_PATTERNS, "S4_H1": h1, "S4_H2": h2, "S4_H3": h3, "exploratory": ex}
    json.dump(out, open(os.path.join(RES, "strand4.json"), "w"), indent=2)
    json.dump(tables, open(os.path.join(RES, "strand4_tables.json"), "w"))
    print(json.dumps({k: v for k, v in out.items() if k != "exploratory"}, indent=2))
    print(json.dumps(ex, indent=1)[:2500])


if __name__ == "__main__":
    {"audit": audit, "run": run}[sys.argv[1]]()
