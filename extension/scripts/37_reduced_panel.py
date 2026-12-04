"""37 — Reduced gene panels for the composition score, the inflammatory-matrix score and the hepatocyte programme.

Aim: panels small enough for a targeted assay on trial biopsies (FFPE). Genes are ranked by the meta-analysis z of step 21
(composition: unadjusted fibrosis model; I: composition-adjusted NAS model within module M3; H: within M2 and M1) among genes
expressed in every cohort and above the median expression of each. A panel of size k takes the top k/2 up and k/2 down genes
(composition, H) or the top k up genes (I).
(1) Leave-one-cohort-out: ranking, expression filter and activity modules use seven cohorts and the panel is scored in the eighth;
    agreement with the full score and with histology, for k = 6, 10, 20, 30, 50. The number of genes actually in a panel is reported:
    the inflammatory-matrix panel has fewer candidates than its nominal size. This validates the selection procedure, not one gene list.
(2) Final panels of size K (default 20) ranked in all eight cohorts.
(3) Paired cohorts (panels ranked without GSE193066 for that cohort): persistence, prediction of stage at the second biopsy,
    change against change in NAS, in fresh and FFPE material.

Usage: python 37_reduced_panel.py <repo_root> <geo_dir> <geo_series.pkl> <two_axes_per_cohort.pkl> <activity_modules.pkl> <metadata_dir>
              <GSE150026_normalizedReadCounts.txt.gz> <outdir> [K=20]
(2b) Scores need a reference: half of each cohort gives gene-wise mean and SD and the other half is scored sample by sample.
Output: Table_P1 ... Table_P4
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from ext_common import COHORTS, NAMES, GEO, REC, to_ids, lognorm, size_factor_log, zmat, zc, set_score, dl_meta, dl_scalar

PER = pickle.load(open(sys.argv[4], 'rb')); MOD = pickle.load(open(sys.argv[5], 'rb'))['MOD']; META, TESA, OUT = sys.argv[6:9]; K = int(sys.argv[9]) if len(sys.argv) > 9 else 20; os.makedirs(OUT, exist_ok=True)
DATA = {acc: lognorm(acc) for acc in COHORTS}
from scipy.cluster.hierarchy import linkage, fcluster


def expressed(cohorts):
    """Genes above the median expression of every cohort in the list (the filter never sees the held-out cohort)."""
    ok = None
    for acc in cohorts:
        L = DATA[acc][0]; g = set(L.index[L.mean(1) >= L.mean(1).median()]); ok = g if ok is None else ok & g
    return ok


def modules_from(cohorts, a):
    """Ward clustering (4 clusters) of the robust activity genes on their mean correlation in the given cohorts; labels as in step 31."""
    up = set(a.index[a.robust & (a.z > 0)]); genes = [g for g in a.index[a.robust] if all(g in DATA[c][0].index for c in cohorts)]
    R = sum(np.corrcoef(DATA[c][0].loc[genes].values) for c in cohorts) / len(cohorts); cl = pd.Series(fcluster(linkage(R, method='ward'), 4, 'maxclust'), index=genes)
    fu = cl.groupby(cl).apply(lambda v: np.mean([g in up for g in v.index])); sz = cl.value_counts(); dn = sorted([c for c in sz.index if fu[c] < .5], key=lambda c: sz[c]); upc = sorted([c for c in sz.index if fu[c] >= .5], key=lambda c: -sz[c])
    if len(dn) < 2 or len(upc) < 2: return None
    return {1: list(cl.index[cl == dn[0]]), 2: list(cl.index[cl == upc[0]]), 3: list(cl.index[cl == upc[1]]), 4: list(cl.index[cl == dn[1]])}


def rank(cohorts, mod=None):
    """Full gene sets and candidate genes ranked by meta z, using only the cohorts given. mod: modules to use (default: step 31)."""
    a = dl_meta(PER, 'A_nas', cohorts); f = dl_meta(PER, 'U_fib', cohorts); ok = expressed(cohorts); mod = mod or MOD
    full = {'C': (list(f.index[f.robust & (f.z > 0)]), list(f.index[f.robust & (f.z < 0)])), 'I': (list(mod[3]), None), 'H': (list(mod[2]), list(mod[1]))}
    cand = {'C': f.z[f.robust & f.index.isin(ok)], 'I': a.z[a.robust & a.index.isin(ok) & a.index.isin(mod[3])], 'H': a.z[a.robust & a.index.isin(ok) & (a.index.isin(mod[2]) | a.index.isin(mod[1]))]}
    return full, cand


def panel(full, z, name, k):
    c = z[name].sort_values()
    return (list(c.index[::-1][:k]), None) if name == 'I' else (list(c[c > 0].index[::-1][:k // 2]), list(c[c < 0].index[:k // 2]))


HIST = {'C': 'stage', 'I': 'nas', 'H': 'nas'}; LAB = {'C': 'composition', 'I': 'inflammatory-matrix (M3)', 'H': 'hepatocyte programme (M2 - M1)'}
# ---------- (1) leave-one-cohort-out: ranking, expression filter and modules use the seven training cohorts only ----------
rows, fold_panels = [], {n: [] for n in 'CIH'}      # no fall-back to the modules of all cohorts: a fold without four modules gives no I or H panel
for test in COHORTS:
    tr = [c for c in COHORTS if c != test]; mod = modules_from(tr, dl_meta(PER, 'A_nas', tr)); has_mod = mod is not None; full, z = rank(tr, mod or {i: [] for i in range(1, 5)}); L, m = DATA[test]; Z = zmat(L); d = pd.DataFrame({'stage': m.fib.values - 1, 'nas': m.nas.values}, index=L.columns); keep = d.stage >= 0
    for name in ('CIH' if has_mod else 'C'):
        fs = set_score(Z, *full[name]); fold_panels[name].append(set(sum([x for x in panel(full, z, name, K) if x], [])))
        for k in [6, 10, 20, 30, 50]:
            pn = panel(full, z, name, k); eff = len([g for g in pn[0] + (pn[1] or []) if g in Z.index]); ps = set_score(Z, *pn); r = stats.spearmanr(ps[keep], d.loc[keep, HIST[name]])[0]; n = keep.sum()
            rows.append({'score': name, 'k': k, 'eff': eff, 'cohort': test, 'rho_full': stats.spearmanr(ps, fs)[0], 'rho_hist': r, 'z_hist': np.arctanh(r), 'se': 1 / np.sqrt(n - 3), 'z_hist_full': np.arctanh(stats.spearmanr(fs[keep], d.loc[keep, HIST[name]])[0])})
R = pd.DataFrame(rows); out = []
for (name, k), g in R.groupby(['score', 'k']):
    b, s, p = dl_scalar(g.z_hist, g.se); bf, _, _ = dl_scalar(g.z_hist_full, g.se)
    out.append({'score': LAB[name], 'nominal panel size': k, 'genes actually in the panel (range over folds)': '%d-%d' % (g.eff.min(), g.eff.max()), 'rho with the full score, median (min)': '%.2f (%.2f)' % (g.rho_full.median(), g.rho_full.min()), 'histology': HIST[name],
                'rho with histology, pooled': '%.2f (P %.2g)' % (np.tanh(b), p), 'rho with histology, range over held-out cohorts': '%.2f to %.2f' % (g.rho_hist.min(), g.rho_hist.max()), 'full score, pooled': '%.2f' % np.tanh(bf), 'cohorts with positive rho': '%d/%d' % ((g.z_hist > 0).sum(), len(g)), 'folds with the modules defined': len(g)})
P1 = pd.DataFrame(out); P1['_o'] = P1.score.map({v: i for i, v in enumerate(LAB.values())}); P1 = P1.sort_values(['_o', 'nominal panel size']).drop(columns='_o'); P1.to_csv(f'{OUT}/Table_P1_panel_size_leave_one_cohort_out.csv', index=False)
pd.set_option('display.width', 250, 'display.max_colwidth', 60); print(P1.to_string(index=False), flush=True)

# ---------- (2) final panels ----------
full8, z8 = rank(COHORTS); rows = []
for name in 'CIH':
    up, dn = panel(full8, z8, name, K)
    for g in up: rows.append({'panel': LAB[name], 'gene': NAMES.get(g, g), 'gene_id': g, 'direction': 'up', 'meta z': round(z8[name][g], 2), 'folds whose panel contains the gene': '%d/%d' % (sum(g in fp for fp in fold_panels[name]), len(fold_panels[name]))})
    for g in (dn or []): rows.append({'panel': LAB[name], 'gene': NAMES.get(g, g), 'gene_id': g, 'direction': 'down', 'meta z': round(z8[name][g], 2), 'folds whose panel contains the gene': '%d/%d' % (sum(g in fp for fp in fold_panels[name]), len(fold_panels[name]))})
P2 = pd.DataFrame(rows); P2.to_csv(f'{OUT}/Table_P2_final_panels.csv', index=False)
for nm, g in P2.groupby('panel', sort=False): print(nm, '| up:', ', '.join(g.gene[g.direction == 'up']), '| down:', ', '.join(g.gene[g.direction == 'down']), flush=True)
print('distinct genes in the three panels:', P2.gene_id.nunique(), '| genes of each final panel present in every fold panel:', P2[P2['folds whose panel contains the gene'].map(lambda v: v.split('/')[0] == v.split('/')[1])].groupby('panel').size().to_dict())

# ---------- (2b) scoring against a fixed reference: half of each cohort gives gene-wise mean and SD, the other half is scored sample by sample ----------
rows = []; rng = np.random.default_rng(11)
for acc in COHORTS:
    L, m = DATA[acc]; cols = rng.permutation(L.columns); ref, new = cols[:len(cols) // 2], cols[len(cols) // 2:]; mu, sd = L[ref].mean(1), L[ref].std(1).replace(0, 1); Zf = L[new].sub(mu, axis=0).div(sd, axis=0); Za = zmat(L)[new]; st = pd.Series(m.fib.values - 1, index=L.columns)[new]
    for name in 'CIH':
        pn = panel(full8, z8, name, K); a_, b_ = set_score(Zf, *pn), set_score(Za, *pn); rows.append({'cohort': acc, 'panel': LAB[name], 'samples scored': len(new), 'rho, fixed reference vs standardised with all samples': round(stats.spearmanr(a_, b_)[0], 3),
                                                                                                    'rho with %s, fixed reference' % HIST[name]: round(stats.spearmanr(a_[st >= 0], (st if name == 'C' else pd.Series(m.nas.values, index=L.columns)[new])[st >= 0])[0], 2)})
pd.DataFrame(rows).to_csv(f'{OUT}/Table_P4_scoring_against_a_fixed_reference.csv', index=False); print(pd.DataFrame(rows).groupby('panel')['rho, fixed reference vs standardised with all samples'].agg(['median', 'min']).round(3).to_string())

# ---------- (3) paired cohorts ----------
sp = lambda a, b: '%.2f (P %.2g)' % stats.spearmanr(a, b); rows = []
X = pd.read_csv(f'{GEO}/GSE193066_NAFLD.HUn164.gct.gz', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); X = to_ids(X); X = X.loc[X.index.intersection(NAMES.index)]; X = X[X.median(axis=1) >= 1]
mm = pd.DataFrame({s['title']: {c['tag'].strip().lower(): c['value'] for c in s['characteristics']} for s in REC['GSE193066']['samples']}).T.reindex(X.columns); nas = mm['nafld activity score'].astype(float); stg = mm['fibrosis stage'].astype(float)
first = {s: (s[:-2] + '_1' if s[:-2] + '_1' in X.columns else s[:-2]) for s in X.columns if s.endswith('_2')}; b_ = [s for s in first if first[s] in X.columns]; a_ = [first[s] for s in b_]
full7, z7 = rank([c for c in COHORTS if c != 'GSE193066']); Z = zmat(np.log2(X + 1))
for name in 'CIH':
    for lab, sets in [('panel of %d' % K, panel(full7, z7, name, K)), ('full score', full7[name])]:
        s = set_score(Z, *sets); r_ = {'cohort': 'GSE193066 untreated, FFPE (58 pairs)', 'score': LAB[name], 'version': lab, 'persistence': sp(s[a_], s[b_]), 'biopsy 1 vs stage at biopsy 2': sp(s[a_], stg[b_]),
                                       'change vs change in NAS': sp(s[b_].values - s[a_].values, nas[b_].values - nas[a_].values), 'rho with %s, biopsy 1 / 2' % 'histology': '%.2f / %.2f' % (stats.spearmanr(s[a_], (stg if name == 'C' else nas)[a_])[0], stats.spearmanr(s[b_], (stg if name == 'C' else nas)[b_])[0])}
        rows.append(r_)
Xc = pd.read_csv(f'{GEO}/GSE175448_Centaur_rawReadCount.txt.gz', sep='\t', index_col=0).iloc[:, 7:]; ds = pd.read_csv(f'{META}/GSE175448_sample_descriptions.csv', index_col=0); Xc = Xc[[c for c in Xc.columns if c in ds.index]]
ds['pat'] = ds.description.str.split('_').str[0]; ds['t'] = np.where(ds.description.str.contains('Baseline'), 0, 1); pv = ds.reset_index().pivot(index='pat', columns='t', values='title').dropna()
Xt = pd.read_csv(TESA, sep='\t', index_col=0); Xt = Xt[Xt.median(axis=1) >= 10]; pats = sorted({c.rsplit('_', 1)[0] for c in Xt.columns}); pt = [p for p in pats if p + '_pre' in Xt.columns and p + '_post' in Xt.columns]
for coh, Zc, i0, i1 in [('GSE175448 cenicriviroc trial, FFPE (19 pairs)', zmat(size_factor_log(Xc)), pv[0].tolist(), pv[1].tolist()), ('GSE150026 tesamorelin trial (39 pairs)', zmat(np.log2(Xt + 1)), [p + '_pre' for p in pt], [p + '_post' for p in pt])]:
    for name in 'CIH':
        pn = panel(full8, z8, name, K); found = len([g for g in pn[0] + (pn[1] or []) if g in Zc.index])
        for lab, sets in [('panel of %d' % K, pn), ('full score', full8[name])]:
            s = set_score(Zc, *sets); rows.append({'cohort': coh, 'score': LAB[name], 'version': lab, 'persistence': sp(s[i0], s[i1]), 'panel genes detected': '%d/%d' % (found, K) if lab.startswith('panel') else ''})
        rows[-2]['panel vs full score'] = '%.2f' % stats.spearmanr(set_score(Zc, *pn), set_score(Zc, *full8[name]))[0]
P3 = pd.DataFrame(rows); P3.to_csv(f'{OUT}/Table_P3_panels_in_paired_cohorts.csv', index=False); print(P3.fillna('').to_string(index=False)); print('DONE')
