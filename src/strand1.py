"""Strand 1 runner: S1-K1 synthetic recovery, real fit, S1-K2, S1-H1, S1-H2.

Run: .venv/Scripts/python.exe -m src.strand1 synth   (S1-K1)
     .venv/Scripts/python.exe -m src.strand1 real    (fit + K2 + H1 + H2)
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.stats import spearmanr

from src import mixture as mx
from src.metrics import round_half_up

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results", "round2")
ERAS = ["1976-1989", "1990-1999", "2000-2009", "2010-2016"]
CLASSES = ["pd_coupling", "reduction", "deprotection", "amide", "alkylation", "other"]
CELLS = [(e, c) for e in ERAS for c in CLASSES]


def load():
    df = pd.read_pickle(os.path.join(ROOT, "data", "clean.pkl"))
    f = pd.read_pickle(os.path.join(ROOT, "data", "features.pkl"))
    df = df.join(f.drop(columns=["rxn"]))
    df["cell"] = [CELLS.index((e, c)) if (e, c) in CELLS else -1
                  for e, c in zip(df["era"], df["rclass"])]
    return df


def real_counts(df):
    m = df["text_int"] & df["text"].between(10, 99) & (df["cell"] >= 0)
    sub = df[m]
    counts = np.zeros((len(CELLS), len(mx.WIN)))
    for c, grp in sub.groupby("cell"):
        v = grp["text"].astype(int).to_numpy() - 10
        counts[c] = np.bincount(v, minlength=90)
    return counts


def smooth_truth(df):
    calc = df["calc"].to_numpy()
    calc = calc[np.isfinite(calc) & (calc > 0) & (calc <= 100)]
    h = np.bincount(round_half_up(calc).astype(int), minlength=101)[:101].astype(float)
    h = gaussian_filter1d(h, 2.0, mode="nearest") + 1.0
    return h / h.sum()


def synth(df, first=0, last=19, tag="all"):
    os.makedirs(RES, exist_ok=True)
    sizes = real_counts(df).sum(axis=1).astype(int)
    p = smooth_truth(df)
    rng = np.random.default_rng(20261210)
    rows = []
    # Draw every set from 0 so set k is the same data however the run is split
    # (an earlier run started at set 1 with a fresh generator and silently repeated set 0).
    for k in range(0, last + 1):
        pi5 = rng.uniform(0.01, 0.10, size=len(CELLS))
        pi10 = rng.uniform(0.0, 0.05, size=len(CELLS))
        q = mx.report_probs(np.tile(p, (len(CELLS), 1)), pi5, pi10)[:, mx.WIN]
        q = q / q.sum(axis=1, keepdims=True)
        counts = np.stack([rng.multinomial(n, qq) for n, qq in zip(sizes, q)])
        if k < first:
            continue
        t = time.time()
        mc = mx.fit(counts, seed=k)
        s = mc.get_samples()
        e5 = np.asarray(s["pi5"]).mean(0)
        e10 = np.asarray(s["pi10"]).mean(0)
        for c in range(len(CELLS)):
            rows.append({"set": k, "cell": c, "n": int(sizes[c]), "pi5": pi5[c], "pi10": pi10[c],
                         "est5": e5[c], "est10": e10[c]})
        print(k, "fit s", round(time.time() - t), "rhat", round(mx.rhat_max(mc), 4),
              "within5", np.mean(np.abs(e5 - pi5) <= 0.01), "within10", np.mean(np.abs(e10 - pi10) <= 0.01),
              flush=True)
        pd.DataFrame(rows).to_csv(os.path.join(RES, f"s1_k1_synthetic_{tag}.csv"), index=False)


MIN_N = 10_000


def summarise_synth():
    import glob
    r = pd.concat([pd.read_csv(p) for p in glob.glob(os.path.join(RES, "s1_k1_synthetic_*.csv"))])
    r = r.drop_duplicates(["set", "cell"])
    ok = (np.abs(r.est5 - r.pi5) <= 0.01) & (np.abs(r.est10 - r.pi10) <= 0.01)
    big = r.n >= MIN_N
    out = {"n_sets": int(r["set"].nunique()), "n_cell_datasets_big": int(big.sum()),
           "share_within_both_big": float(ok[big].mean()),
           "share_within_both_small": float(ok[~big].mean()),
           "max_abs_err_big": float(max(np.abs(r.est5 - r.pi5)[big].max(), np.abs(r.est10 - r.pi10)[big].max())),
           "pass": bool(ok[big].mean() >= 0.90)}
    json.dump(out, open(os.path.join(RES, "s1_k1.json"), "w"), indent=2)
    print(out)


def real(df):
    os.makedirs(RES, exist_ok=True)
    counts = real_counts(df)
    kdir = os.path.join(RES, "kaggle", "round-yields-rounding-model-real-fit")
    if os.path.exists(os.path.join(kdir, "real_fit.npz")):  # fitted on Kaggle (Amendment 2)
        z = np.load(os.path.join(kdir, "real_fit.npz"))
        s = {"pi5": z["pi5"], "pi10": z["pi10"]}
        pr, ey = z["p_rounded"], z["e_y"]
        k2 = json.load(open(os.path.join(kdir, "real_diag.json")))
    else:
        mc = mx.fit(counts, seed=1)
        s = mc.get_samples()
        k2 = {"rhat_max": mx.rhat_max(mc), "divergence_share": mx.divergence_share(mc)}
        pr, ey = mx.posterior_outputs(s)
    k2["pass"] = bool(k2["rhat_max"] < 1.01 and k2["divergence_share"] <= 0.01)
    np.save(os.path.join(RES, "p_rounded.npy"), pr)
    np.save(os.path.join(RES, "e_y.npy"), ey)
    pi5 = np.asarray(s["pi5"])
    pi10 = np.asarray(s["pi10"])
    np.save(os.path.join(RES, "pi5_draws.npy"), pi5)
    np.save(os.path.join(RES, "pi10_draws.npy"), pi10)

    # S1-H1
    text, calc = df["text"].to_numpy(), df["calc"].to_numpy()
    base = (df["text_int"].to_numpy() & np.isfinite(calc) & (calc > 0) & (calc <= 200)
            & (text >= 25) & (text <= 95) & (df["cell"].to_numpy() >= 0))
    gap = np.abs(text - calc)
    dis = (gap > 0.5) & (gap <= 5)
    m5 = np.mod(text, 5) == 0
    cells = df["cell"].to_numpy()
    big_cells = counts.sum(axis=1) >= MIN_N
    rows, dropped = [], 0
    for c in range(len(CELLS)):
        a = base & (cells == c) & m5
        b = base & (cells == c) & ~m5
        if a.sum() < 300 or not big_cells[c]:
            dropped += 1
            continue
        excess = dis[a].mean() - dis[b].mean()
        mult = np.arange(25, 96, 5)
        vals = text[a].astype(int)
        model_p = pr[c, vals].mean()
        rows.append({"cell": CELLS[c], "n_m5": int(a.sum()), "excess": float(excess),
                     "model_p_rounded": float(model_p)})
    rho = spearmanr([r["excess"] for r in rows], [r["model_p_rounded"] for r in rows]).statistic
    h1 = {"cells_used": len(rows), "cells_dropped": dropped, "spearman": float(rho),
          "pass": bool(rho >= 0.5), "rows": rows}

    # S1-H2: classes within 2000-2016 (era-average of the two late eras)
    tot = pi5 + pi10
    late = [i for i, (e, _) in enumerate(CELLS) if e in ("2000-2009", "2010-2016") and big_cells[i]]
    used = [cl for cl in CLASSES if any(CELLS[i][1] == cl for i in late)]
    per_class = np.stack([tot[:, [i for i in late if CELLS[i][1] == cl]].mean(axis=1) for cl in used], 1)
    spread = per_class.max(axis=1) - per_class.min(axis=1)
    lo, hi = np.quantile(spread, [0.025, 0.975])
    h2 = {"classes_used": used, "class_means": {cl: float(per_class[:, j].mean()) for j, cl in enumerate(used)},
          "spread_mean": float(spread.mean()), "spread_ci": [float(lo), float(hi)],
          "pass": bool(lo > 0.02)}
    cells_out = [{"cell": CELLS[c], "n": int(counts[c].sum()), "interpreted": bool(big_cells[c]),
                  "pi5": float(pi5[:, c].mean()), "pi5_ci": np.quantile(pi5[:, c], [0.025, 0.975]).tolist(),
                  "pi10": float(pi10[:, c].mean()), "pi10_ci": np.quantile(pi10[:, c], [0.025, 0.975]).tolist()}
                 for c in range(len(CELLS))]
    out = {"S1_K2": k2, "S1_H1": h1, "S1_H2": h2, "cells": cells_out}
    json.dump(out, open(os.path.join(RES, "strand1.json"), "w"), indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "cells"}, indent=2, default=str))


if __name__ == "__main__":
    d = load() if sys.argv[1] != "summary" else None
    if sys.argv[1] == "synth":
        synth(d, int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif sys.argv[1] == "summary":
        summarise_synth()
    else:
        real(d)
