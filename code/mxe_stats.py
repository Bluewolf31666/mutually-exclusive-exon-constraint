"""Statistics of the mutually exclusive exon paper, recomputed from the deposited tables only.
Same model, same resampling unit (gene) and same random seed as the original analysis scripts."""
import numpy as np, pandas as pd
from scipy.special import expit
from scipy.stats import binomtest

SEED = 1

def boot_weights(genes, B, seed=SEED):
    """Yield B bootstrap weights: genes are drawn with replacement."""
    gi = pd.factorize(np.asarray(genes))[0]; K = gi.max() + 1; rg = np.random.default_rng(seed)
    for _ in range(B):
        yield np.bincount(rg.integers(0, K, K), minlength=K)[gi].astype(float)

def _solve(X, n, ox, off, w, ridge):
    b = np.zeros(X.shape[1])
    for _ in range(25):
        q = expit(off + X @ b)
        step = np.linalg.solve(X.T @ ((w * n * q * (1 - q))[:, None] * X) + ridge * np.eye(X.shape[1]), X.T @ (w * (ox - n * q)))
        b += np.clip(step, -2, 2)
    return b

def rows(P, spec, tol=0.0):
    """Long table for the paired model. spec: list of (class, obs_x, obs_y, exposure_x, exposure_y)."""
    out = []
    for q, r in enumerate(P.to_dict("records")):
        for c, a, b, ea, eb in spec:
            a, b, ea, eb = r[a], r[b], r[ea], r[eb]
            if a + b > tol and ea > 0 and eb > 0: out.append((q, c, a, b, np.log(ea / eb)))
    return pd.DataFrame(out, columns=["q", "c", "ox", "oy", "off"])

def interaction(D, share, genes, num, B, level=95):
    """Two classes fitted together. Returns the rate ratio (always used / never used) for class `num`,
    for the other class, and the ratio of the two, each as (estimate, low, high)."""
    share = np.asarray(share, float); genes = np.asarray(genes)
    x = 2 * share - 1; D = D[np.isfinite(x[D.q.values])]; x0 = x[D.q.values]
    z = (D.c == num).values.astype(float); X = np.c_[x0 * (1 - z), x0 * z]
    n, ox, off = (D.ox + D.oy).values.astype(float), D.ox.values.astype(float), D.off.values
    g = genes[D.q.values]
    b = _solve(X, n, ox, off, np.ones(len(D)), 1e-9)
    bs = np.array([_solve(X, n, ox, off, w, 1e-9) for w in boot_weights(g, B)])
    t = (100 - level) / 2; ci = lambda p, v: (np.exp(p), *np.exp(np.percentile(v, [t, 100 - t])))
    d = bs[:, 1] - bs[:, 0]
    return dict(pairs=D.q.nunique(), genes=len(set(g)), num=ci(b[1], bs[:, 1]), ref=ci(b[0], bs[:, 0]),
                ratio=ci(b[1] - b[0], d), p=2 * min((d > 0).mean(), (d < 0).mean()))

def multi(D, shares, genes, B, level=95, ridge=1e-6):
    """One class of counts, one or two tissue shares in the same model."""
    X = 2 * np.asarray(shares, float) - 1; X = X.reshape(len(X), -1); genes = np.asarray(genes)
    D = D[np.isfinite(X[D.q.values]).all(1)]; X = X[D.q.values]; g = genes[D.q.values]
    n, ox, off = (D.ox + D.oy).values.astype(float), D.ox.values.astype(float), D.off.values
    b = _solve(X, n, ox, off, np.ones(len(D)), ridge)
    bs = np.array([_solve(X, n, ox, off, w, ridge) for w in boot_weights(g, B)])
    t = (100 - level) / 2; ci = lambda p, v: (np.exp(p), *np.exp(np.percentile(v, [t, 100 - t])))
    out = dict(pairs=D.q.nunique(), count=int(n.sum()), est=[ci(b[k], bs[:, k]) for k in range(X.shape[1])])
    if X.shape[1] == 2: out["ratio"] = ci(b[0] - b[1], bs[:, 0] - bs[:, 1])
    return out

def slope(share, diff, genes, B=2000):
    """Regression through the origin of a score difference on the share difference: (estimate, low, high, pairs)."""
    d = pd.DataFrame(dict(x=2 * np.asarray(share, float) - 1, y=np.asarray(diff, float), g=np.asarray(genes)))
    d = d[d.x.notna()]; x, y = d.x.values, d.y.values
    f = lambda w: (w * x * y).sum() / (w * x * x).sum()
    est = f(np.ones(len(d)))
    if B == 0: return est, np.nan, np.nan, len(d)
    return (est, *np.percentile([f(w) for w in boot_weights(d.g, B)], [2.5, 97.5]), len(d))

def sign(share, a, b, lo=.3, hi=.7, drop_ties=True):
    """Pairs with a clear main twin: how often the more used twin has the larger value of a (twin A) against b (twin B)."""
    s, a, b = (np.asarray(v, float) for v in (share, a, b)); k = (np.abs(s - .5) > .2) & np.isfinite(a) & np.isfinite(b)
    u, o = np.where(s > .5, a, b)[k], np.where(s > .5, b, a)[k]; hiN, loN = int((u > o).sum()), int((u < o).sum())
    return dict(higher=hiN, lower=loN, equal=int((u == o).sum()), p=binomtest(hiN, hiN + loN).pvalue)
