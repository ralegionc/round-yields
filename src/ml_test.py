"""ML test (PREREGISTRATION_ROUND2.md): does heaping hurt a yield predictor?

Needs results/round2/e_y.npy from `src.strand1 real`.
Run: .venv/Scripts/python.exe -m src.ml_test
"""
import hashlib
import json
import os

import lightgbm as lgb
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from scipy import sparse

from src.strand1 import CELLS, load

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results", "round2")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def in_test(patent):
    return int(hashlib.md5(patent.encode()).hexdigest(), 16) % 5 == 0


def fp_counts(smiles_list):
    v = np.zeros(2048, dtype=np.float32)
    for s in smiles_list:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            v += GEN.GetCountFingerprintAsNumPy(m).astype(np.float32)
    return v


def featurize(rxn):
    left, _agents, right = rxn.split(">")
    prods = [s for s in right.split(".") if s]
    main = max(prods, key=len) if prods else ""
    p = fp_counts([main])
    r = fp_counts([s for s in left.split(".") if s])
    return np.concatenate([p, p - r])


def matrix(rxns):
    rows = [sparse.csr_matrix(featurize(x)) for x in rxns]
    return sparse.vstack(rows).tocsr()


def main():
    df = load()
    ey = np.load(os.path.join(RES, "e_y.npy"))
    test_mask = df["patent"].map(in_test).to_numpy()
    text = df["text"].to_numpy()
    tr = (~test_mask) & df["text_int"].to_numpy() & (text >= 10) & (text <= 99) & (df["cell"].to_numpy() >= 0)
    te = test_mask & (df["text_dec"].to_numpy() == 1) & (text >= 10) & (text < 100)
    dtr, dte = df[tr], df[te]
    cache = os.path.join(ROOT, "data", "ml_fingerprints.npz")
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        Xtr = sparse.csr_matrix((z["tr_data"], z["tr_ind"], z["tr_ptr"]), shape=tuple(z["tr_shape"]))
        Xte = sparse.csr_matrix((z["te_data"], z["te_ind"], z["te_ptr"]), shape=tuple(z["te_shape"]))
    else:
        Xtr, Xte = matrix(dtr["rxn"].tolist()), matrix(dte["rxn"].tolist())
        np.savez(cache, tr_data=Xtr.data, tr_ind=Xtr.indices, tr_ptr=Xtr.indptr, tr_shape=Xtr.shape,
                 te_data=Xte.data, te_ind=Xte.indices, te_ptr=Xte.indptr, te_shape=Xte.shape)
    y_raw = dtr["text"].to_numpy()
    s1 = json.load(open(os.path.join(RES, "strand1.json")))
    trusted = np.array([c["interpreted"] for c in s1["cells"]])  # Amendment 1, item 4
    cell_tr = dtr["cell"].to_numpy()
    y_deh = np.where(trusted[cell_tr], ey[cell_tr, y_raw.astype(int)], y_raw)
    y_te = dte["text"].to_numpy()
    # Pre-registered: 500 trees, learning rate 0.05, 63 leaves, seed 0 (native API, same settings)
    params = dict(objective="regression", learning_rate=0.05, num_leaves=63, seed=0, verbose=-1, num_threads=4)
    res = {"n_train": int(len(dtr)), "n_test": int(len(dte)),
           "label_shift_mean_abs": float(np.mean(np.abs(y_deh - y_raw))),
           "share_labels_changed_over_0.5": float(np.mean(np.abs(y_deh - y_raw) > 0.5))}
    preds = {}
    for name, y in [("raw", y_raw), ("deheaped", y_deh)]:
        m = lgb.train(params, lgb.Dataset(Xtr.astype(np.float32), label=y), num_boost_round=500)
        preds[name] = m.predict(Xte.astype(np.float32))
        res["mae_" + name] = float(np.mean(np.abs(preds[name] - y_te)))
    res["mae_mean_baseline"] = float(np.mean(np.abs(y_raw.mean() - y_te)))
    res["ML_K1_pass"] = bool(res["mae_mean_baseline"] - res["mae_raw"] >= 1.0)
    res["gain_deheaped"] = res["mae_raw"] - res["mae_deheaped"]
    res["ML_H1_pass"] = bool(abs(res["gain_deheaped"]) <= 0.1)
    json.dump(res, open(os.path.join(RES, "ml_test.json"), "w"), indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
