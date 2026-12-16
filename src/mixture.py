"""Strand 1: coarsened-data rounding mixture (PREREGISTRATION_ROUND2.md).

Each cell c has a latent integer yield y in 0..100 with smooth log-density (second-order
Gaussian random walk). The reported integer is y, round5(y) or round10(y) with
probabilities 1-pi5-pi10, pi5, pi10. Only reports in 10..99 are modelled, so the
likelihood is conditional on the report landing in that window.
"""
import os

os.environ.setdefault("XLA_FLAGS", "--xla_force_host_platform_device_count=4")

import jax
import jax.numpy as jnp
import numpy as np
import numpyro
import numpyro.distributions as dist
from numpyro.infer import MCMC, NUTS

numpyro.set_host_device_count(4)
jax.config.update("jax_enable_x64", True)

Y = np.arange(101)
WIN = np.arange(10, 100)


def rnd(y, k):
    return (np.floor(y / k + 0.5) * k).astype(int)


def round_matrix(k):
    """M[y, r] = 1 if rounding y to a multiple of k gives r (r clipped to 0..100)."""
    M = np.zeros((101, 101))
    r = np.clip(rnd(Y, k), 0, 100)
    M[Y, r] = 1.0
    return M


M1 = np.eye(101)
M5 = round_matrix(5)
M10 = round_matrix(10)


def report_probs(p, pi5, pi10):
    """p: (C,101) latent probs; pi5, pi10: (C,). Returns (C,101) report probs."""
    stay = (1 - pi5 - pi10)[:, None]
    return stay * (p @ M1) + pi5[:, None] * (p @ M5) + pi10[:, None] * (p @ M10)


def model(counts):
    C = counts.shape[0]
    sig = numpyro.sample("sigma", dist.HalfNormal(0.3))
    with numpyro.plate("cell", C):
        z0 = numpyro.sample("z0", dist.Normal(0, 3))
        s0 = numpyro.sample("s0", dist.Normal(0, 1))
    eps = numpyro.sample("eps", dist.Normal(0, 1).expand([C, 99]).to_event(2))
    slope = s0[:, None] + jnp.cumsum(sig * eps, axis=1)
    z = jnp.concatenate([z0[:, None], z0[:, None] + jnp.cumsum(
        jnp.concatenate([s0[:, None], slope], axis=1), axis=1)], axis=1)
    p = jax.nn.softmax(z, axis=1)
    mu5 = numpyro.sample("mu5", dist.Normal(-3, 1.5))
    tau5 = numpyro.sample("tau5", dist.HalfNormal(1.0))
    mu10 = numpyro.sample("mu10", dist.Normal(-4, 1.5))
    tau10 = numpyro.sample("tau10", dist.HalfNormal(1.0))
    e5 = numpyro.sample("e5", dist.Normal(0, 1).expand([C]).to_event(1))
    e10 = numpyro.sample("e10", dist.Normal(0, 1).expand([C]).to_event(1))
    a = jnp.exp(mu5 + tau5 * e5)
    b = jnp.exp(mu10 + tau10 * e10)
    pi5 = numpyro.deterministic("pi5", a / (1 + a + b))
    pi10 = numpyro.deterministic("pi10", b / (1 + a + b))
    q = report_probs(p, pi5, pi10)[:, WIN]
    q = q / q.sum(axis=1, keepdims=True)
    numpyro.factor("lik", jnp.sum(counts * jnp.log(q + 1e-300)))
    numpyro.deterministic("p", p)


def fit(counts, seed=0, warmup=1000, samples=1000, chains=4, progress=False):
    kernel = NUTS(model, target_accept_prob=0.9)
    mc = MCMC(kernel, num_warmup=warmup, num_samples=samples, num_chains=chains,
              chain_method="parallel", progress_bar=progress)
    mc.run(jax.random.PRNGKey(seed), counts=jnp.asarray(counts, dtype=jnp.float64))
    return mc


def rhat_max(mc, names=("pi5", "pi10")):
    from numpyro.diagnostics import split_gelman_rubin
    s = mc.get_samples(group_by_chain=True)
    return max(float(np.max(split_gelman_rubin(np.asarray(s[n])))) for n in names)


def divergence_share(mc):
    d = mc.get_extra_fields()["diverging"]
    return float(np.mean(np.asarray(d)))


def posterior_outputs(samples, n_draws=200, seed=0):
    """P(rounded | r, c) and E[y | r, c] averaged over posterior draws. Shapes (C,101)."""
    rng = np.random.default_rng(seed)
    P = np.asarray(samples["p"])
    a5 = np.asarray(samples["pi5"])
    a10 = np.asarray(samples["pi10"])
    idx = rng.choice(P.shape[0], size=min(n_draws, P.shape[0]), replace=False)
    pr = np.zeros(P.shape[1:])
    ey = np.zeros(P.shape[1:])
    for i in idx:
        p, x5, x10 = P[i], a5[i], a10[i]
        stay = (1 - x5 - x10)[:, None]
        joint = (stay[:, :, None] * p[:, :, None] * M1[None]
                 + x5[:, None, None] * p[:, :, None] * M5[None]
                 + x10[:, None, None] * p[:, :, None] * M10[None])  # (C, y, r)
        tot = joint.sum(axis=1)
        with np.errstate(divide="ignore", invalid="ignore"):
            pr += 1 - (stay * p) / tot
            ey += (joint * Y[None, :, None]).sum(axis=1) / tot
    return pr / len(idx), ey / len(idx)
