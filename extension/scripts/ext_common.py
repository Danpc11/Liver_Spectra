"""Shared loaders and statistics for the extension scripts (21b, 31-35).

Configuration comes from three environment variables that each script sets from its command line before importing this module:
    LS_ROOT    repository root (needs results/intermediate from step 01)
    LS_GEO     folder with the GEO supplementary files (see extension/fetch_inputs.sh)
    LS_SERIES  pickle with the GEO series records (extension/metadata/geo_series.pkl)
One implementation of the DerSimonian-Laird meta-analysis (dl_meta) is used by all of them.
"""
import os
ROOT, GEO, SERIES = os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES']
import os, sys, pickle, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
from scipy import stats

sys.path.insert(0, os.path.join(ROOT, 'scripts'))
from common import MARKERS, inter  # noqa: E402

IEG = ['FOS', 'FOSB', 'JUN', 'JUNB', 'EGR1', 'EGR2', 'ATF3', 'NR4A1', 'IER2', 'ZFP36', 'DUSP1', 'KLF2', 'KLF6', 'BTG2', 'SOCS3', 'PPP1R15A']
Xd, keep = pd.read_pickle(inter('expr.pkl')); M = pd.read_pickle(inter('meta.pkl')); counts = pd.read_pickle(inter('counts.pkl'))
NAMES = keep.drop_duplicates('gene_id').set_index('gene_id').gene_name.astype(str)
sym2id = pd.Series(NAMES.index, index=NAMES.values); sym2id = sym2id[~sym2id.index.duplicated()]
REC = {r['accession']: r for r in pickle.load(open(SERIES, 'rb'))}
COHORTS = ['GSE130970', 'GSE135251', 'GSE162694', 'GSE174478', 'GSE281797', 'GSE193066', 'GSE192959', 'GSE193080']


def meta(acc, key=lambda t: t):
    return pd.DataFrame({key(s['title']): {c['tag'].strip().lower(): c['value'] for c in s['characteristics']} for s in REC[acc]['samples']}).T


def to_ids(X):
    idx = pd.Index(X.index.astype(str))
    if idx.str.startswith('ENSG').mean() > 0.5: X.index = idx.str.split('.').str[0]
    else: X.index = sym2id.reindex(idx).values; X = X[X.index.notna()]
    return X.groupby(level=0).sum()


def load(acc):
    if acc in ('GSE130970', 'GSE135251', 'GSE162694'):
        s = M.index[M.cohorte == acc]; m = pd.DataFrame({'fib': M.loc[s, 'orden'].astype(float), 'nas': M.loc[s, 'nas'].astype(float), 'sexo': M.loc[s, 'sexo']})
        return counts[acc].loc[:, s], m, True
    if acc == 'GSE174478':
        X = pd.read_csv(f'{GEO}/GSE174478_raw_gene_counts_matrix.txt.gz', sep='\t', index_col=0); m = meta(acc, lambda t: t.split()[-1])
        return X, pd.DataFrame({'fib': m['fibrosis stage'].astype(float) + 1, 'nas': m['nafld activity score'].astype(float), 'sexo': m['sex']}), True
    if acc == 'GSE281797':
        X = pd.read_csv(f'{GEO}/GSE281797_GeneCount.txt.gz', sep='\t', index_col=0); X = X.select_dtypes('number'); m = meta(acc)
        if len(set(X.columns) & set(m.index)) < 10:
            m.index = X.columns[:len(m)] if len(m) == X.shape[1] else m.index
        return X, pd.DataFrame({'fib': m['fibrosis grade'].astype(float) + 1, 'nas': m['nafld activity_score'].astype(float), 'sexo': m['gender']}), True
    fn = {'GSE193066': 'GSE193066_NAFLD.HUn106.gct.gz', 'GSE192959': 'GSE192959_NAFLD.TUn48.gct.gz', 'GSE193080': 'GSE193080_NAFLD.KUTHn59.gct.gz'}[acc]
    X = pd.read_csv(f'{GEO}/{fn}', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); m = meta(acc)
    return X, pd.DataFrame({'fib': m['fibrosis stage'].astype(float) + 1, 'nas': m['nafld activity score'].astype(float), 'sexo': m['sex']}), False




# ---------- normalisation and scores ----------
def lognorm(acc):
    """log2 normalised expression (median-of-ratios for counts) and metadata with fib (stage + 1; 0 = control) and nas."""
    X, m, raw = load(acc); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and m.loc[c, ['fib', 'nas']].notna().all()]; X = X.loc[X.index.intersection(NAMES.index), s]; m = m.loc[s]; X = X[X.median(axis=1) >= (10 if raw else 1)]
    if raw:
        X = X.round(); lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); return np.log2(X / sf + 1), m
    return np.log2(X + 1), m


def size_factor_log(X, min_median=10):
    X = X[X.median(axis=1) >= min_median]; lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); return np.log2(X / sf + 1)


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
    b = pd.DataFrame({a: PER[a][key + '_lfc'] for a in cohorts}); se = pd.DataFrame({a: PER[a][key + '_se'] for a in cohorts}); k = b.notna().sum(1); ok = k >= min_k; b, se, k = b[ok], se[ok], k[ok]
    w = 1 / se ** 2; mu = (w * b).sum(1) / w.sum(1); Q = (w * b.sub(mu, axis=0) ** 2).sum(1); tau = ((Q - (k - 1)) / (w.sum(1) - (w ** 2).sum(1) / w.sum(1))).clip(lower=0)
    ws = 1 / (se ** 2).add(tau, axis=0); mu = (ws * b).sum(1) / ws.sum(1); z = mu / np.sqrt(1 / ws.sum(1)); q = pd.Series(bh(2 * stats.norm.sf(z.abs())), index=b.index)
    zc_ = b / se; same = (np.sign(zc_).eq(np.sign(mu), axis=0) & zc_.notna()).sum(1); nom = ((zc_.abs() > 1.96) & np.sign(zc_).eq(np.sign(mu), axis=0)).sum(1)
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


def design_covariates(acc):
    """log2 expression, gene-wise z, and the covariates of the composition-adjusted model for one cohort (marker scores, IEG, fib, nas, sex)."""
    X, m, raw = load(acc); X = to_ids(X); X = X.loc[:, ~X.columns.duplicated()]; m = m[~m.index.duplicated()]
    s = [c for c in X.columns if c in m.index and m.loc[c, ['fib', 'nas']].notna().all()]; X = X.loc[X.index.intersection(NAMES.index), s]; m = m.loc[s]
    if raw:
        Xr = X.round(); e = Xr[Xr.median(axis=1) >= 10]; lg = np.log(e.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); N = X / sf
    else:
        N = X
    L = np.log2(N[X.median(axis=1) >= (10 if raw else 1)] + 1); names = NAMES.reindex(L.index); Z = zmat(L)
    md = pd.DataFrame({ct_: Z[names.str.match(p).values].mean() for ct_, p in MARKERS.items()}); md['ieg'] = Z[names.isin(IEG).values].mean(); md['fib'] = m.fib.values; md['nas'] = m.nas.values; cov = []
    sx = m.sexo.astype(str).str[0].str.upper()
    if set(sx) <= {'F', 'M'} and sx.nunique() == 2: md['sexo'] = sx.values; cov = ['sexo']
    return L, Z, md, cov


SCORE_NAMES = {'A1': 'activity, all robust genes', 'Ac': 'activity without M4', 'H': 'M2 - M1 contrast (H)', 'I': 'inflammatory-matrix (M3)', 'G': 'long-gene module (M4)', 'C': 'composition'}


def axis_scores(L, S, MOD):
    """Per-sample scores from log2 expression L: A1 (all robust activity genes), Ac (length-adjusted set without M4), H = M2 - M1,
    I = M3, G = M4, C (unadjusted fibrosis genes). S: gene sets from step 32; MOD: modules from step 31. Scores are not standardised."""
    Z = zmat(L); M4 = set(MOD[4])
    return pd.DataFrame({'A1': set_score(Z, S['A_up_v1'], S['A_dn_v1']), 'Ac': set_score(Z, [g for g in S['A_up'] if g not in M4], [g for g in S['A_dn'] if g not in M4]),
                         'H': set_score(Z, MOD[2], MOD[1]), 'I': set_score(Z, MOD[3]), 'G': set_score(Z, MOD[4]), 'C': set_score(Z, S['C_up'], S['C_dn'])})


def modules_from(PER, cohorts, min_each=2):
    """Modules of the activity genes built only with the cohorts given: genes robust in those cohorts, Ward clustering (4 clusters)
    of their mean within-cohort correlation, named by the rule of step 31 (mostly-up clusters: larger = 2, smaller = 3; the others:
    smaller = 1, larger = 4). Returns None when the rule does not find two clusters of each kind."""
    from scipy.cluster.hierarchy import linkage, fcluster
    a = dl_meta(PER, 'A_nas', cohorts); up = set(a.index[a.robust & (a.z > 0)]); D = {c: lognorm(c)[0] for c in cohorts}; genes = [g for g in a.index[a.robust] if all(g in D[c].index for c in cohorts)]
    R = sum(np.corrcoef(D[c].loc[genes].values) for c in cohorts) / len(cohorts); cl = pd.Series(fcluster(linkage(R, method='ward'), 4, 'maxclust'), index=genes)
    fu = cl.groupby(cl).apply(lambda v: np.mean([g in up for g in v.index])); sz = cl.value_counts(); dn = sorted([c for c in sz.index if fu[c] < .5], key=lambda c: sz[c]); upc = sorted([c for c in sz.index if fu[c] >= .5], key=lambda c: -sz[c])
    if len(dn) < min_each or len(upc) < min_each: return None
    return {1: list(cl.index[cl == dn[0]]), 2: list(cl.index[cl == upc[0]]), 3: list(cl.index[cl == upc[1]]), 4: list(cl.index[cl == dn[1]])}
