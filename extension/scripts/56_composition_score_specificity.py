"""56 — Specificity of the composition scores: do the marker scores absorb the fibrosis signal more than scores that carry no
cell-type information, and do they leave the NAS signal in place?

For RNA (eight cohorts, ordinary least squares on log2 normalised expression: sex + IEG score + stage + NAS, with and without six
scores) and for H3K27ac (GSE267119, sex + stage + NAS), the six composition scores of the adjusted model are replaced by:
    random   six scores of the same sizes built from random features that are not markers (20 draws)
    PC1-6    the first six principal components of the features that are not markers
The statistic is that of steps 48 and 51: median ratio adjusted / unadjusted effect over the features associated with stage (or
with NAS) without adjustment. RNA: genes robust in the primary model, median over cohorts; chromatin: peaks with P < 0.01.
The non-marker features are split at random into two disjoint halves: random scores and principal components are built from one
half and the attenuation is measured in the other, so that no feature is on both sides.
Reading: an adjustment that removes the stage effect and keeps the NAS effect is selective for stage. That selectivity does not
by itself show that the scores measure cell proportions: in H3K27ac the first principal component alone does the same. The
attribution to composition rests on the marker definition and needs an independent measurement of cell proportions.

Usage: python 56_composition_score_specificity.py <repo_root> <geo_dir> <geo_series.pkl> <primary Table_D1> <outdir> [GSE267119 counts] [h3k27ac_meta.pkl] [GSE296875 bed]
Also: the attenuation in RNA by range of fibrosis (gene set fixed), per cohort: early ranges with and without the controls
without NAFLD, and the late range F2 to F4. A cohort enters a range with 30 patients or more and two stages or more.
Output: Table_SC1_specificity_RNA_per_cohort.csv, Table_SC2_specificity_summary.csv, Table_SC3_RNA_attenuation_by_fibrosis_range_per_cohort.csv, Table_SC4_RNA_attenuation_by_fibrosis_range.csv
"""
import os, sys, gzip, warnings
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from ext_common import COHORTS, MARKERS, IEG, NAMES, design_covariates
warnings.filterwarnings('ignore')
G = pd.read_csv(sys.argv[4], index_col=0); OUT = sys.argv[5]; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(20261204); NDRAW = 20


def effects(Y, base, scores, fib, nas):
    X = np.column_stack([np.ones(len(fib)), base, scores, fib, nas]) if scores is not None else np.column_stack([np.ones(len(fib)), base, fib, nas]); B = np.linalg.pinv(X.T @ X) @ X.T @ Y; return B[-2], B[-1]


def pcs(Zo, k=6):
    Zc = Zo - Zo.mean(0); U, s, _ = np.linalg.svd(Zc, full_matrices=False); return U[:, :k]


def run(Y, Zother, base, real, sizes, fib, nas, sel_f, sel_n):
    """Y samples x features (tested), Zother samples x non-marker features (z), real = marker scores; sel_* boolean over tested features."""
    ix = rng.permutation(Y.shape[1]); hA, hB = ix[:len(ix) // 2], ix[len(ix) // 2:]; Zother = Zother[:, hA]; Y = Y[:, hB]; sel_f = sel_f[hB]; sel_n = sel_n[hB]   # disjoint halves: scores and components from one, attenuation measured in the other
    uf, un = effects(Y, base, None, fib, nas); out = {}
    def rat(S): af, an = effects(Y, base, S, fib, nas); return float(np.median(af[sel_f] / uf[sel_f])), float(np.median(an[sel_n] / un[sel_n]))
    out['six composition scores'] = rat(real); rr = np.array([rat(np.column_stack([Zother[:, rng.choice(Zother.shape[1], n, replace=False)].mean(1) for n in sizes])) for _ in range(NDRAW)])
    out['six scores from random features'] = tuple(np.median(rr, 0)); out['random: min'] = tuple(rr.min(0)); out['random: max'] = tuple(rr.max(0)); P = pcs(Zother); out['PC1 of the other features'] = rat(P[:, :1]); out['PC1-6 of the other features'] = rat(P); return out


rows, rng_rows = [], []
for acc in COHORTS:
    L, Z, md, cov = design_covariates(acc); names = NAMES.reindex(L.index); mk = np.zeros(len(L), bool); sizes = []
    for ct, p in MARKERS.items(): k = names.str.match(p).fillna(False).values; mk |= k; sizes.append(int(k.sum()))
    mk |= names.isin(IEG).values; base = np.column_stack([md['ieg'].values] + ([(md['sexo'] == 'M').astype(float).values] if cov else [])); T = L.index[~mk]
    sel_f = (G.U_fib_robust.reindex(T).fillna(False).astype(bool)).values; sel_n = (G.U_nas_robust.reindex(T).fillna(False).astype(bool)).values
    o = run(L.loc[T].values.T, Z.loc[T].values.T, base, md[list(MARKERS)].values, sizes, md.fib.values.astype(float), md.nas.values.astype(float), sel_f, sel_n)
    for k, v in o.items(): rows.append({'layer': 'RNA', 'cohort': acc, 'n': len(md), 'scores in the model': k, 'stage effect left (median ratio)': round(v[0], 3), 'NAS effect left (median ratio)': round(v[1], 3)})
    fibv, nasv, Yall, Sreal = md.fib.values.astype(float), md.nas.values.astype(float), L.loc[T].values.T, md[list(MARKERS)].values
    for lab_, kp in [('all stages, with controls', fibv <= 9), ('controls to F2', fibv <= 3), ('controls to F1', fibv <= 2), ('F0 to F4, no controls', fibv >= 1), ('F0 to F2, no controls', (fibv >= 1) & (fibv <= 3)), ('F0 to F1, no controls', (fibv >= 1) & (fibv <= 2)), ('F2 to F4', fibv >= 3)]:   # range of fibrosis (fib = stage + 1, 0 = control without NAFLD); gene set fixed (robust in the primary model), no random draw
        if kp.sum() < 30 or len(np.unique(fibv[kp])) < 2: continue
        uf, un = effects(Yall[kp], base[kp], None, fibv[kp], nasv[kp]); af, an = effects(Yall[kp], base[kp], Sreal[kp], fibv[kp], nasv[kp])
        rng_rows.append({'cohort': acc, 'patients': lab_, 'n': int(kp.sum()), 'stage effect left (median ratio)': round(float(np.median(af[sel_f] / uf[sel_f])), 3), 'NAS effect left (median ratio)': round(float(np.median(an[sel_n] / un[sel_n])), 3)})
    print(acc, {k: tuple(np.round(v, 2)) for k, v in o.items()}, flush=True)
SC1 = pd.DataFrame(rows); SC1.to_csv(f'{OUT}/Table_SC1_specificity_RNA_per_cohort.csv', index=False)
SC3 = pd.DataFrame(rng_rows); SC3.to_csv(f'{OUT}/Table_SC3_RNA_attenuation_by_fibrosis_range_per_cohort.csv', index=False); SC3s = SC3.groupby('patients', sort=False).agg(cohorts=('cohort', 'count'), patients_total=('n', 'sum'), stage_median=('stage effect left (median ratio)', 'median'), stage_min=('stage effect left (median ratio)', 'min'), stage_max=('stage effect left (median ratio)', 'max'), nas_median=('NAS effect left (median ratio)', 'median'), nas_min=('NAS effect left (median ratio)', 'min'), nas_max=('NAS effect left (median ratio)', 'max')).round(2); SC3s.to_csv(f'{OUT}/Table_SC4_RNA_attenuation_by_fibrosis_range.csv'); print(SC3s.to_string(), flush=True)
S2 = SC1[~SC1['scores in the model'].str.startswith('random:')].groupby('scores in the model', sort=False)[['stage effect left (median ratio)', 'NAS effect left (median ratio)']].agg(['median', 'min', 'max']); summ = []
for k, r in S2.iterrows(): summ.append({'layer': 'RNA, 8 cohorts (median; range over cohorts)', 'scores in the model': k, 'stage effect left': '%.2f (%.2f to %.2f)' % tuple(r['stage effect left (median ratio)']), 'NAS effect left': '%.2f (%.2f to %.2f)' % tuple(r['NAS effect left (median ratio)'])})

if len(sys.argv) > 8:
    from scipy import stats
    CNT, META, BED = sys.argv[6:9]
    with gzip.open(CNT, 'rt') as f: cols = [c.strip('"') for c in f.readline().split()]
    X = pd.read_csv(CNT, sep=' ', skiprows=1, header=None, index_col=0); X.columns = cols; X.index = X.index.str.strip('"'); m = pd.read_pickle(META).reindex(cols)
    nas = m[['steatosis', 'balloning', 'lobular inflammation']].astype(float).sum(axis=1).values; fib = m['fibrosis nas_tidy'].astype(float).values; X = X[(X >= 10).mean(axis=1) >= 0.5]; lg = np.log(X.replace(0, np.nan)); sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median()); L = np.log2(X / sf + 1)
    c = L.index.str.extract(r'^(chr[^:]+):(\d+)-(\d+)$'); PK = pd.DataFrame({'chr': c[0].values, 'start': c[1].astype(int).values, 'end': c[2].astype(int).values}, index=L.index)
    A = pd.read_csv(BED, sep='\t', header=None, names=['chr', 'start', 'end', 'name', 'types']).dropna(subset=['types']); one = A[~A.types.str.contains(',')]; PK['cell_type'] = ''
    for ch, pk in PK.groupby('chr'):
        a = one[one.chr == ch].sort_values('start')
        if not len(a): continue
        i = np.searchsorted(a.start.values, pk.end.values) - 1; ok = (i >= 0) & (a.end.values[np.maximum(i, 0)] >= pk.start.values); PK.loc[pk.index[ok], 'cell_type'] = a.types.values[i[ok]]
    Z = ((L.T - L.mean(axis=1)) / L.std(axis=1)).T; types = [ct for ct in sorted(set(PK.cell_type) - {''}) if (PK.cell_type == ct).sum() >= 30]; S = np.column_stack([Z.loc[PK.index[PK.cell_type == ct]].mean().values for ct in types]); sizes = [int((PK.cell_type == ct).sum()) for ct in types]
    sexcol = [c_ for c_ in m.columns if c_.lower() in ('sex', 'gender')]; base = (m[sexcol[0]].astype(str).str[0].str.upper() == 'M').astype(float).values[:, None]; T = PK.index[PK.cell_type == '']; Y = L.loc[T].values.T; n = len(fib)
    Xu = np.column_stack([np.ones(n), base, fib, nas]); XtXi = np.linalg.pinv(Xu.T @ Xu); Bu = XtXi @ Xu.T @ Y; se = np.sqrt(((Y - Xu @ Bu) ** 2).sum(0) / (n - Xu.shape[1])); pf = 2 * stats.t.sf(np.abs(Bu[-2] / (se * np.sqrt(XtXi[-2, -2]))), n - Xu.shape[1]); pn = 2 * stats.t.sf(np.abs(Bu[-1] / (se * np.sqrt(XtXi[-1, -1]))), n - Xu.shape[1])
    o = run(Y, Z.loc[T].values.T, base, S, sizes, fib, nas, pf < 0.01, pn < 0.01); print('H3K27ac', {k: tuple(np.round(v, 2)) for k, v in o.items()}, flush=True)
    for k in ['six composition scores', 'six scores from random features', 'PC1 of the other features', 'PC1-6 of the other features']:
        rg = ' (%.2f to %.2f)' % (o['random: min'][0], o['random: max'][0]) if 'random' in k else ''; rg2 = ' (%.2f to %.2f)' % (o['random: min'][1], o['random: max'][1]) if 'random' in k else ''
        summ.append({'layer': 'H3K27ac, GSE267119 (range over 20 draws)', 'scores in the model': k, 'stage effect left': '%.2f%s' % (o[k][0], rg), 'NAS effect left': '%.2f%s' % (o[k][1], rg2)})
SC2 = pd.DataFrame(summ); SC2.to_csv(f'{OUT}/Table_SC2_specificity_summary.csv', index=False); pd.set_option('display.width', 250); print(SC2.to_string(index=False)); print('DONE')
