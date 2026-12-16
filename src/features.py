"""Reaction class, salt, H-bond donors, solvents, size (PREREGISTRATION_ROUND2.md).

Run: .venv/Scripts/python.exe -m src.features   -> data/features.pkl
"""
import os
from functools import lru_cache
from multiprocessing import Pool

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Lipinski

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

SMI = {
    "high_boiling": ["CN(C)C=O", "CS(C)=O", "CN1CCCC1=O", "CC(=O)N(C)C", "O"],
    "volatile": ["ClCCl", "ClC(Cl)Cl", "CCOCC", "C1CCOC1", "CCOC(C)=O", "CCCCCC", "CCCCC",
                 "CO", "CC(C)=O"],
    "reducers": ["[H][H]", "[BH4-]", "[AlH4-]", "CC(C)C[AlH]CC(C)C", "B", "[BH3-]C#N",
                 "CC(=O)O[BH-](OC(C)=O)OC(C)=O", "[Li+]", "[H-]"],
    "deprot_acids": ["O=C(O)C(F)(F)F", "Cl"],
    "salt_parts": ["Cl", "Br", "O=C(O)C(F)(F)F", "CS(=O)(=O)O", "Cc1ccc(S(=O)(=O)O)cc1",
                   "O=S(=O)(O)O", "[Cl-]", "[Br-]", "[I-]", "[Na+]", "[K+]", "O=C([O-])C(F)(F)F",
                   "[Li+]", "I"],
}
PAT = {
    "amide": Chem.MolFromSmarts("C(=O)[NX3]"),
    "acid": Chem.MolFromSmarts("[CX3](=O)[OX2H1,Cl]"),
    "tbu_o": Chem.MolFromSmarts("[CH3]C([CH3])([CH3])O"),
    "alkyl_halide": Chem.MolFromSmarts("[CX4][Cl,Br,I]"),
}


def canon(s):
    m = Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(m) if m is not None else s


CANON = {k: {canon(s) for s in v} for k, v in SMI.items()}


@lru_cache(maxsize=500_000)
def mol_info(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        return None
    return (Chem.MolToSmiles(m), len(m.GetSubstructMatches(PAT["amide"])),
            m.HasSubstructMatch(PAT["acid"]), len(m.GetSubstructMatches(PAT["tbu_o"])),
            m.HasSubstructMatch(PAT["alkyl_halide"]), Lipinski.NumHDonors(m), m.GetNumHeavyAtoms())


def featurize(rxn):
    try:
        left, agents, right = rxn.split(">")
    except ValueError:
        return None
    reac = [mol_info(x) for x in left.split(".") if x]
    agen = [mol_info(x) for x in agents.split(".") if x]
    prod = [mol_info(x) for x in right.split(".") if x]
    reac = [x for x in reac if x]
    agen = [x for x in agen if x]
    prod = [x for x in prod if x]
    if not prod:
        return None
    others = reac + agen
    names = {x[0] for x in others}
    raw = left + ">" + agents
    main = max(prod, key=lambda x: x[6])
    pnames = {x[0] for x in prod}
    if "Pd" in raw:
        cls = "pd_coupling"
    elif names & CANON["reducers"] - {"[Li+]"} or "[AlH" in raw or "[BH" in raw:
        cls = "reduction"
    elif names & CANON["deprot_acids"] and max((x[3] for x in reac), default=0) > main[3]:
        cls = "deprotection"
    elif main[1] > max((x[1] for x in reac), default=0) and any(x[2] for x in reac):
        cls = "amide"
    elif any(x[4] for x in reac):
        cls = "alkylation"
    else:
        cls = "other"
    solvents = names & (CANON["high_boiling"] | CANON["volatile"])
    hb = bool(names & CANON["high_boiling"])
    vol_only = bool(solvents) and not hb
    salt = len(prod) >= 2 and bool((pnames - {main[0]}) & CANON["salt_parts"])
    return cls, salt, min(main[5], 5), main[6], hb, vol_only


def work(chunk):
    return [featurize(r) for r in chunk]


def main():
    df = pd.read_pickle(os.path.join(ROOT, "data", "clean.pkl"))
    rx = df["rxn"].tolist()
    chunks = [rx[i:i + 5000] for i in range(0, len(rx), 5000)]
    with Pool(4) as pool:
        res = [r for part in pool.imap(work, chunks) for r in part]
    cols = ["rclass", "salt", "hbd", "heavy", "high_boiling", "volatile_only"]
    f = pd.DataFrame([r if r else (None,) * 6 for r in res], columns=cols, index=df.index)
    f["rxn"] = df["rxn"].values
    f.to_pickle(os.path.join(ROOT, "data", "features.pkl"))
    print(f["rclass"].value_counts(dropna=False).to_string())
    print("salt", f["salt"].mean(), "high_boiling", f["high_boiling"].mean(),
          "volatile_only", f["volatile_only"].mean())


if __name__ == "__main__":
    main()
