"""Known-answer checks, hypotheses and exploratory results (PREREGISTRATION.md).

Run: .venv/Scripts/python.exe -m src.analysis
Writes results/results.json and results/tables.json.
"""
import json
import os

import numpy as np
import pandas as pd

from src.metrics import (HI, LO, ci, round_half_up, cluster_ratio_boot, poisson_weights, whipple,
                         whipple_counts, whipple_from)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load():
    return pd.read_pickle(os.path.join(ROOT, "data", "clean.pkl"))


def hte_values():
    raw = os.path.join(ROOT, "data", "raw", "hte")
    bh = pd.read_excel(os.path.join(raw, "buchwald_hartwig_ahneman2018.xlsx"), sheet_name=0)
    sz = pd.read_excel(os.path.join(raw, "suzuki_perera2018.xlsx"), sheet_name=0)
    return {"buchwald_hartwig": bh["Output"].to_numpy(float),
            "suzuki_miyaura": sz["Product_Yield_PCT_Area_UV"].to_numpy(float)}


def per_patent(codes, n_codes, mask_num, mask_den):
    num = np.bincount(codes, weights=mask_num.astype(float), minlength=n_codes)
    den = np.bincount(codes, weights=mask_den.astype(float), minlength=n_codes)
    return num, den


def main():
    df = load()
    codes, uniq = pd.factorize(df["patent"])
    n_pat = len(uniq)
    W = poisson_weights(n_pat)
    res = {"n_rows_dedup": int(len(df)), "n_patents": int(n_pat)}

    text = df["text"].to_numpy()
    calc = df["calc"].to_numpy()
    tint = df["text_int"].to_numpy() & np.isfinite(text)

    # ---------------- K1: HTE controls ----------------
    k1 = {}
    for name, v in hte_values().items():
        v = v[np.isfinite(v)]
        r = round_half_up(v)
        m, n = whipple_counts(r)
        entry = {"n_total": int(v.size), "n_window": n, "W": whipple_from(m, n)}
        if n < 300:
            entry["status"] = "skipped (<300 in window)"
        else:
            entry["status"] = "pass" if 85 <= entry["W"] <= 115 else "FAIL"
        k1[name] = entry
    res["K1"] = k1

    # ---------------- K2: text with one decimal vs calculated ----------------
    calc_ok = np.isfinite(calc) & (calc > 0) & (calc <= 200)
    sel = (df["text_dec"].to_numpy() == 1) & calc_ok
    d = np.abs(text[sel] - calc[sel])
    k2 = {"n": int(sel.sum()), "median_abs_diff": float(np.median(d)),
          "share_within_1": float(np.mean(d <= 1.0)),
          "share_exact_0.05": float(np.mean(d <= 0.05))}
    k2["status"] = "pass" if (k2["median_abs_diff"] <= 1.0 and k2["share_within_1"] >= 0.5) else "FAIL"
    res["K2"] = k2

    # ---------------- K3: calculated yields not heaped ----------------
    cr = round_half_up(calc[calc_ok])
    m, n = whipple_counts(cr)
    k3 = {"n_window": n, "W": whipple_from(m, n)}
    k3["status"] = "pass" if 90 <= k3["W"] <= 110 else "FAIL"
    res["K3"] = k3

    # ---------------- H1: pooled Whipple ----------------
    win = tint & (text >= LO) & (text <= HI)
    mult = win & (np.mod(text, 5) == 0)
    num, den = per_patent(codes, n_pat, mult, win)
    w_hat = whipple_from(num.sum(), den.sum())
    boot = cluster_ratio_boot(num, den, W, scale=500.0)
    lo, hi = ci(boot)
    res["H1"] = {"n_window": int(den.sum()), "W": w_hat, "ci": [lo, hi],
                 "pass": bool(w_hat >= 120 and lo > 110)}

    # ---------------- H2: era trend ----------------
    eras = df["era"].to_numpy()
    era_res = {}
    era_boot = {}
    for e in ["1976-1989", "1990-1999", "2000-2009", "2010-2016"]:
        em = eras == e
        n_e, d_e = per_patent(codes, n_pat, mult & em, win & em)
        b = cluster_ratio_boot(n_e, d_e, W, scale=500.0)
        era_boot[e] = b
        era_res[e] = {"n_window": int(d_e.sum()), "W": whipple_from(n_e.sum(), d_e.sum()),
                      "ci": list(ci(b))}
    diff = era_boot["1976-1989"] - era_boot["2010-2016"]
    dlo, dhi = ci(diff)
    dhat = era_res["1976-1989"]["W"] - era_res["2010-2016"]["W"]
    res["H2"] = {"eras": era_res, "diff_early_minus_late": dhat, "diff_ci": [dlo, dhi],
                 "pass": bool(dhat > 0 and dlo > 0)}

    # ---------------- H3: direction of rounding ----------------
    gap = text - calc
    base = tint & calc_ok & (np.abs(gap) <= 5) & (text >= 25) & (text <= 95)
    m5 = base & (np.mod(text, 5) == 0)
    not5 = base & (np.mod(text, 5) != 0)

    def share_up(mask):
        up = mask & (gap > 0.5)
        down = mask & (gap < -0.5)
        u, dn = per_patent(codes, n_pat, up, up | down)
        b = cluster_ratio_boot(u, dn, W)
        return {"n_rows": int(mask.sum()), "n_up": int(u.sum()),
                "n_down": int(dn.sum() - u.sum()),
                "n_within_half": int((mask & (np.abs(gap) <= 0.5)).sum()),
                "share_up": float(u.sum() / dn.sum()), "ci": list(ci(b))}

    h3 = share_up(m5)
    h3["comparison_not_multiple_of_5"] = share_up(not5)
    h3["pass"] = bool(h3["share_up"] >= 0.60 and h3["ci"][0] > 0.55)
    res["H3"] = h3

    # ---------------- H4: the 100% spike ----------------
    ints = text[tint]
    c100 = int(np.sum(ints == 100))
    c95_99 = [int(np.sum(ints == k)) for k in range(95, 100)]
    ratio = c100 / np.mean(c95_99)
    s100 = tint & (text == 100) & calc_ok
    over = s100 & (calc > 100.5)
    o_n, o_d = per_patent(codes, n_pat, over, s100)
    ob = cluster_ratio_boot(o_n, o_d, W)
    res["H4"] = {
        "H4a": {"count_100": c100, "counts_95_99": c95_99, "ratio": float(ratio),
                "pass": bool(ratio >= 3)},
        "H4b": {"n_text100_with_calc": int(s100.sum()), "n_calc_over_100.5": int(over.sum()),
                "share": float(over.sum() / max(s100.sum(), 1)), "ci": list(ci(ob)),
                "share_calc_below_97.5": float(np.mean(calc[s100] < 97.5)) if s100.any() else None,
                "pass": bool(over.sum() / max(s100.sum(), 1) >= 0.30)},
    }

    # ---------------- Exploratory ----------------
    ex = {}
    years = df["year"].to_numpy()
    yearly = {}
    for y in range(1976, 2017):
        ym = years == y
        mm, nn = int((mult & ym).sum()), int((win & ym).sum())
        if nn >= 500:
            yearly[str(y)] = {"W": whipple_from(mm, nn), "n": nn}
    ex["W_by_year"] = yearly
    kinds = df["kind"].to_numpy()
    ex["W_by_kind"] = {k: whipple_from(int((mult & (kinds == k)).sum()), int((win & (kinds == k)).sum()))
                       for k in ["grant", "application"]}
    over100 = {}
    clean_text = np.isfinite(text)
    for e in era_res:
        em = (eras == e) & clean_text
        over100[e] = {"n": int(em.sum()), "share_over_100": float(np.mean(text[em] > 100))}
    ex["share_text_over_100_by_era"] = over100
    i10 = ints[(ints >= 10) & (ints <= 99)].astype(int)
    ex["terminal_digit_share_10_99"] = {str(k): float(np.mean(i10 % 10 == k)) for k in range(10)}
    dec1 = (df["text_dec"].to_numpy() == 1) & (text >= 10) & (text < 100)
    tenths = round_half_up((text[dec1] * 10) % 10).astype(int) % 10
    ex["tenths_digit_share_one_decimal"] = {"n": int(dec1.sum()),
                                            **{str(k): float(np.mean(tenths == k)) for k in range(10)}}
    # Calculated-yield profile for the same rows that report integer multiples of 5 (for figures)
    ex["integer_share_of_clean_text"] = float(np.mean(tint[clean_text]))
    res["exploratory"] = ex

    # Tables for figures
    tables = {
        "text_int_counts": {str(k): int(np.sum(ints == k)) for k in range(0, 121)},
        "calc_rounded_counts": {str(k): int(np.sum(cr == k)) for k in range(0, 121)},
        "hte_rounded_counts": {name: {str(k): int(np.sum(round_half_up(v[np.isfinite(v)]) == k))
                                      for k in range(0, 101)}
                               for name, v in hte_values().items()},
        "h3_gap_m5": np.histogram(gap[m5], bins=np.arange(-5, 5.01, 0.25))[0].tolist(),
        "h3_gap_not5": np.histogram(gap[not5], bins=np.arange(-5, 5.01, 0.25))[0].tolist(),
        "h3_bins": np.arange(-5, 5.01, 0.25).tolist(),
        "calc_for_text100": np.histogram(calc[s100], bins=np.arange(80, 150.01, 1))[0].tolist(),
        "calc_for_text100_bins": np.arange(80, 150.01, 1).tolist(),
    }
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    with open(os.path.join(ROOT, "results", "results.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    with open(os.path.join(ROOT, "results", "tables.json"), "w") as fh:
        json.dump(tables, fh)
    print(json.dumps({k: v for k, v in res.items() if k != "exploratory"}, indent=2))


if __name__ == "__main__":
    main()
