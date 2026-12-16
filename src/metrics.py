"""Whipple index and patent-cluster bootstrap (PREREGISTRATION.md, Measures)."""
import numpy as np

LO, HI = 23, 97
SEED = 20261210
N_BOOT = 1000


def round_half_up(v):
    """Round to the nearest integer, halves up. np.rint rounds halves to even,
    which piles one-decimal values like 86.5 onto even integers and fakes a sawtooth."""
    return np.floor(np.asarray(v, dtype=np.float64) + 0.5)


def in_window(v):
    return (v >= LO) & (v <= HI)


def whipple_counts(values):
    """Return (n_multiples_of_5, n_in_window) for integer yields."""
    v = np.asarray(values)
    w = in_window(v)
    return int(np.sum(w & (v % 5 == 0))), int(np.sum(w))


def whipple(values):
    m, n = whipple_counts(values)
    return 100.0 * m / (n / 5.0) if n else float("nan")


def whipple_from(m, n):
    return 500.0 * m / n if n else float("nan")


def poisson_weights(n_clusters, n_boot=N_BOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    return rng.poisson(1.0, size=(n_boot, n_clusters)).astype(np.float64)


def ci(samples, level=0.95):
    a = (1 - level) / 2
    s = np.asarray(samples)
    s = s[np.isfinite(s)]
    return float(np.quantile(s, a)), float(np.quantile(s, 1 - a))


def cluster_ratio_boot(num, den, weights, scale=1.0):
    """Bootstrap scale * sum(w*num) / sum(w*den) with per-cluster weights."""
    num = np.asarray(num, dtype=np.float64)
    den = np.asarray(den, dtype=np.float64)
    top = weights @ num
    bot = weights @ den
    with np.errstate(divide="ignore", invalid="ignore"):
        return scale * top / bot
