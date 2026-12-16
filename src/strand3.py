"""Strand 3: why products weigh more than 100% (PREREGISTRATION_ROUND2.md).

Run: .venv/Scripts/python.exe -m src.strand3
"""
import json
import os

import numpy as np
import pandas as pd

from src.metrics import poisson_weights

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results", "round2")


def logit_fit(X, y, w=None, iters=30):
    """Weighted logistic regression by Newton steps. Returns coefficients."""
    n, k = X.shape
    w = np.ones(n) if w is None else w
    b = np.zeros(k)
    for _ in range(iters):
        eta = np.clip(X @ b, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        g = X.T @ (w * (y - p))
        H = (X * (w * p * (1 - p))[:, None]).T @ X + 1e-8 * np.eye(k)
        step = np.linalg.solve(H, g)
        b += step
        if np.max(np.abs(step)) < 1e-8:
            break
    return b


def design(d):
    cols = {"intercept": np.ones(len(d)),
            "salt": d["salt"].astype(float).to_numpy(),
            "hbd": d["hbd"].astype(float).to_numpy(),
            "high_boiling": d["high_boiling"].astype(float).to_numpy(),
            "no_listed_solvent": (~d["high_boiling"].astype(bool) & ~d["volatile_only"].astype(bool)).astype(float).to_numpy(),
            "log_heavy": np.log(d["heavy"].astype(float).clip(lower=1)).to_numpy()}
    for e in ["1990-1999", "2000-2009", "2010-2016"]:
        cols["era_" + e] = (d["era"] == e).astype(float).to_numpy()
    for c in ["pd_coupling", "reduction", "deprotection", "amide", "alkylation"]:
        cols["class_" + c] = (d["rclass"] == c).astype(float).to_numpy()
    names = list(cols)
    return np.column_stack([cols[n] for n in names]), names


def main():
    os.makedirs(RES, exist_ok=True)
    df = pd.read_pickle(os.path.join(ROOT, "data", "clean.pkl"))
    f = pd.read_pickle(os.path.join(ROOT, "data", "features.pkl")).drop(columns=["rxn"])
    df = df.join(f)
    calc = df["calc"]
    d = df[np.isfinite(df["text"]) & calc.gt(0) & calc.le(200) & df["rclass"].notna()
           & df["era"].notna()].copy()
    d["over"] = (d["calc"] > 100.5).astype(float)

    # S3-K1
    dec1 = d["text_dec"] == 1
    int100 = d["text_int"] & (d["text"] == 100)
    k1 = {"share_over_one_decimal": float(d.loc[dec1, "over"].mean()), "n_one_decimal": int(dec1.sum()),
          "share_over_int100": float(d.loc[int100, "over"].mean()), "n_int100": int(int100.sum())}
    k1["pass"] = bool(k1["share_over_one_decimal"] < k1["share_over_int100"])

    X, names = design(d)
    y = d["over"].to_numpy()
    b = logit_fit(X, y)
    codes, uniq = pd.factorize(d["patent"])
    W = poisson_weights(len(uniq), n_boot=1000)
    boots = np.array([logit_fit(X, y, W[i][codes], iters=15) for i in range(W.shape[0])])
    OR = {n: {"or": float(np.exp(b[j])),
              "ci": np.exp(np.quantile(boots[:, j], [0.025, 0.975])).tolist()}
          for j, n in enumerate(names) if n != "intercept"}
    h = {
        "S3_H1_salt": {**OR["salt"], "pass": bool(OR["salt"]["or"] >= 1.5 and OR["salt"]["ci"][0] > 1)},
        "S3_H2_hbd": {**OR["hbd"], "pass": bool(OR["hbd"]["or"] >= 1.10 and OR["hbd"]["ci"][0] > 1)},
        "S3_H3_high_boiling": {**OR["high_boiling"],
                               "pass": bool(OR["high_boiling"]["or"] >= 1.3 and OR["high_boiling"]["ci"][0] > 1)},
    }
    raw = {"salt": d.groupby("salt")["over"].mean().to_dict(),
           "hbd": d.groupby("hbd")["over"].mean().to_dict(),
           "solvent": {"high_boiling": float(d.loc[d.high_boiling.astype(bool), "over"].mean()),
                       "volatile_only": float(d.loc[d.volatile_only.astype(bool), "over"].mean())},
           "class": d.groupby("rclass")["over"].mean().to_dict(),
           "overall": float(d["over"].mean()), "n": int(len(d))}
    out = {"S3_K1": k1, **h, "all_odds_ratios": OR, "raw_shares": raw}
    json.dump(out, open(os.path.join(RES, "strand3.json"), "w"), indent=2, default=str)
    print(json.dumps({k: v for k, v in out.items() if k not in ("all_odds_ratios",)}, indent=2, default=str))


if __name__ == "__main__":
    main()
