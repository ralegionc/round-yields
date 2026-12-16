"""Read both Lowe .rsmi files, apply cleaning rules 1-5, write data/clean.pkl.

Run: .venv/Scripts/python.exe -m src.load
"""
import csv
import json
import os
import sys

import pandas as pd

from src.parse import decimals, era, parse_yield, strip_reaction

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
FILES = [
    ("grant", "1976_Sep2016_USPTOgrants_smiles.rsmi"),
    ("application", "2001_Sep2016_USPTOapplications_smiles.rsmi"),
]


def read_rows():
    csv.field_size_limit(sys.maxsize if sys.maxsize < 2**31 else 2**31 - 1)
    for kind, name in FILES:
        with open(os.path.join(RAW, name), encoding="utf-8") as fh:
            r = csv.reader(fh, delimiter="\t")
            next(r)
            for row in r:
                yield kind, row


def main():
    stats = {"rows": 0, "text_present": 0, "text_clean": 0, "text_dropped": 0,
             "calc_present": 0, "calc_clean": 0}
    recs = []
    for kind, row in read_rows():
        stats["rows"] += 1
        smi, patent, _para, year, ty, cy = (row + [""] * 6)[:6]
        ty, cy = ty.strip(), cy.strip()
        if ty:
            stats["text_present"] += 1
        if cy:
            stats["calc_present"] += 1
        pt = parse_yield(ty)
        pc = parse_yield(cy)
        if ty and pt is None:
            stats["text_dropped"] += 1
        if pt is None and pc is None:
            continue
        if pt is not None:
            stats["text_clean"] += 1
        if pc is not None:
            stats["calc_clean"] += 1
        try:
            yr = int(year)
        except ValueError:
            continue
        recs.append((strip_reaction(smi), ty, cy, patent, yr, kind,
                     pt[0] if pt else float("nan"),
                     bool(pt[1]) if pt else False,
                     decimals(ty) if pt else -1,
                     pc[0] if pc else float("nan")))
    df = pd.DataFrame(recs, columns=["rxn", "text_str", "calc_str", "patent", "year",
                                     "kind", "text", "text_int", "text_dec", "calc"])
    stats["rows_with_any_clean_yield"] = len(df)
    df = df.sort_values("year", kind="stable")
    df = df.drop_duplicates(subset=["rxn", "text_str", "calc_str"], keep="first")
    stats["after_dedup"] = len(df)
    df["era"] = df["year"].map(era)
    out = os.path.join(ROOT, "data", "clean.pkl")
    df.to_pickle(out)
    with open(os.path.join(ROOT, "results", "load_stats.json"), "w") as fh:
        json.dump(stats, fh, indent=2)
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
