"""Build Kaggle script kernels for strand 1 (real fit + synthetic sets 1-5).

Each kernel embeds src/mixture.py and kaggle/inputs.json, so no dataset upload is needed.
Run: .venv/Scripts/python.exe kaggle/make_runs.py  -> D:/Useful/tools/kaggle-staging/round-yields-*/
"""
import json
import os
import re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STAGE = "D:/Useful/tools/kaggle-staging"
USER = "bluedragonz"

RUNS = [("Round Yields - Rounding Model Real Fit", "real", None)] + [
    (f"Round Yields - Synthetic Check Set {k}", "synth", k) for k in (1, 2, 3, 4, 5)]

TEMPLATE = r'''
import subprocess, sys
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "numpyro", "jax[cpu]"], check=True)
import json, os, time, types
import numpy as np

MIXTURE_SRC = {mixture!r}
INPUTS = json.loads({inputs!r})
MODE, SET = {mode!r}, {set_!r}

mx = types.ModuleType("mixture")
exec(compile(MIXTURE_SRC, "mixture.py", "exec"), mx.__dict__)
counts = np.array(INPUTS["counts"], dtype=float)
C = counts.shape[0]
t0 = time.time()
if MODE == "real":
    mc = mx.fit(counts, seed=1)
    s = mc.get_samples()
    pr, ey = mx.posterior_outputs(s)
    np.savez_compressed("real_fit.npz", pi5=np.asarray(s["pi5"]), pi10=np.asarray(s["pi10"]),
                        p_mean=np.asarray(s["p"]).mean(0), p_rounded=pr, e_y=ey)
    diag = {{"rhat_max": mx.rhat_max(mc), "divergence_share": mx.divergence_share(mc),
             "seconds": time.time() - t0}}
    json.dump(diag, open("real_diag.json", "w"), indent=2)
    print(diag)
else:
    # Same random stream as src/strand1.py synth(): draw every set in order, fit only SET.
    sizes = counts.sum(axis=1).astype(int)
    p = np.array(INPUTS["truth"])
    rng = np.random.default_rng(20261210)
    for k in range(SET + 1):
        pi5 = rng.uniform(0.01, 0.10, size=C)
        pi10 = rng.uniform(0.0, 0.05, size=C)
        q = mx.report_probs(np.tile(p, (C, 1)), pi5, pi10)[:, mx.WIN]
        q = q / q.sum(axis=1, keepdims=True)
        sim = np.stack([rng.multinomial(n, qq) for n, qq in zip(sizes, q)])
    mc = mx.fit(sim, seed=SET)
    s = mc.get_samples()
    e5 = np.asarray(s["pi5"]).mean(0); e10 = np.asarray(s["pi10"]).mean(0)
    with open(f"s1_k1_synthetic_set{{SET}}.csv", "w") as fh:
        fh.write("set,cell,n,pi5,pi10,est5,est10\n")
        for c in range(C):
            fh.write(f"{{SET}},{{c}},{{sizes[c]}},{{pi5[c]}},{{pi10[c]}},{{e5[c]}},{{e10[c]}}\n")
    print("set", SET, "seconds", round(time.time() - t0), "rhat", mx.rhat_max(mc))
'''


def slug(title):
    return re.sub(r"[^a-z0-9]+", "-", title.lower()).strip("-")


def main():
    mixture = open(os.path.join(ROOT, "src", "mixture.py"), encoding="utf-8").read()
    inputs = open(os.path.join(ROOT, "kaggle", "inputs.json"), encoding="utf-8").read()
    for title, mode, k in RUNS:
        d = os.path.join(STAGE, slug(title))
        os.makedirs(d, exist_ok=True)
        code = TEMPLATE.format(mixture=mixture, inputs=inputs, mode=mode, set_=k)
        open(os.path.join(d, "run.py"), "w", encoding="utf-8").write(code)
        meta = {"id": f"{USER}/{slug(title)}", "title": title, "code_file": "run.py",
                "language": "python", "kernel_type": "script", "is_private": True,
                "enable_gpu": False, "enable_internet": True, "dataset_sources": [],
                "competition_sources": [], "kernel_sources": []}
        json.dump(meta, open(os.path.join(d, "kernel-metadata.json"), "w"), indent=2)
        print(d)


if __name__ == "__main__":
    main()
