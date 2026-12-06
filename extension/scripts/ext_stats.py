"""Pure statistics of the extension, without data loading: imported by ext_common and by the tests.

The functions are those of ext_common up to ext-v0.32.0, moved here so that they can be tested without the environment
variables and intermediate files that ext_common needs at import. The only edit is `.sum(axis=1)` for `.sum(1)`, which pandas 4
will require; the results are identical.
"""
import numpy as np, pandas as pd


# ---------- scores ----------
def zmat(L):
    return ((L.T - L.mean(axis=1)) / L.std(axis=1).replace(0, 1)).T


def zc(v):
    return (v - v.mean()) / v.std()


def set_score(Z, up, down=None):
    f = lambda g: Z.reindex(list(g)).dropna().mean()
    return f(up) - (f(down) if down is not None else 0)


# ---------- statistics ----------
def bh(p):
    p = np.asarray(p, float); ok = ~np.isnan(p); q = np.full(p.shape, np.nan); o = np.argsort(p[ok]); r = p[ok][o] * ok.sum() / (np.arange(ok.sum()) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]; t = np.empty(ok.sum()); t[o] = np.minimum(r, 1); q[ok] = t; return q


def dl_meta(PER, key, cohorts, min_k=5):
    """Per-gene DerSimonian-Laird random-effects meta-analysis of PER[cohort][key + '_lfc'] with standard errors key + '_se'.
    robust = FDR < 0.05, same sign in at least k - 1 cohorts, nominally significant with that sign in at least 3."""
    from scipy import stats
    b = pd.DataFrame({a: PER[a][key + '_lfc'] for a in cohorts}); se = pd.DataFrame({a: PER[a][key + '_se'] for a in cohorts}); k = b.notna().sum(axis=1); ok = k >= min_k; b, se, k = b[ok], se[ok], k[ok]
    w = 1 / se ** 2; mu = (w * b).sum(axis=1) / w.sum(axis=1); Q = (w * b.sub(mu, axis=0) ** 2).sum(axis=1); tau = ((Q - (k - 1)) / (w.sum(axis=1) - (w ** 2).sum(axis=1) / w.sum(axis=1))).clip(lower=0)
    ws = 1 / (se ** 2).add(tau, axis=0); mu = (ws * b).sum(axis=1) / ws.sum(axis=1); z = mu / np.sqrt(1 / ws.sum(axis=1)); q = pd.Series(bh(2 * stats.norm.sf(z.abs())), index=b.index)
    zc_ = b / se; same = (np.sign(zc_).eq(np.sign(mu), axis=0) & zc_.notna()).sum(axis=1); nom = ((zc_.abs() > 1.96) & np.sign(zc_).eq(np.sign(mu), axis=0)).sum(axis=1)
    return pd.DataFrame({'lfc': mu, 'z': z, 'q': q, 'k': k, 'same_sign': same, 'nominal': nom, 'robust': (q < 0.05) & (same >= k - 1) & (nom >= 3)})


def dl_scalar(b, se):
    """Random-effects pooled estimate, its standard error and two-sided P for one coefficient estimated in several cohorts."""
    from scipy import stats
    b = np.asarray(b, float); se = np.asarray(se, float); w = 1 / se ** 2; m = (w * b).sum() / w.sum(); Q = (w * (b - m) ** 2).sum()
    t = max(0, (Q - (len(b) - 1)) / (w.sum() - (w ** 2).sum() / w.sum())) if len(b) > 1 else 0; w = 1 / (se ** 2 + t); m = (w * b).sum() / w.sum(); s = np.sqrt(1 / w.sum())
    return m, s, 2 * stats.norm.sf(abs(m / s))


def ols_genes(L, md, terms, want):
    """Ordinary least squares for every gene (rows of L) on the design in md[terms]; returns {term: (coefficients, standard errors)}."""
    Dm = pd.get_dummies(md[terms], drop_first=True).astype(float); Dm.insert(0, 'const', 1.0); Dv = Dm.values; Y = L.values.T
    XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; Rr = Y - Dv @ B; df = Y.shape[0] - np.linalg.matrix_rank(Dv)
    se = np.sqrt((Rr ** 2).sum(0)[None, :] / df * np.diag(XtXi)[:, None])
    return {t: (pd.Series(B[list(Dm.columns).index(t)], index=L.index), pd.Series(se[list(Dm.columns).index(t)], index=L.index)) for t in want}
