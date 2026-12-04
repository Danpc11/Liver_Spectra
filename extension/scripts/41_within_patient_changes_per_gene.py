"""41 — Per-gene change within patients: diet and bariatric surgery, tesamorelin, and untreated follow-up.

Replaces the unscripted blocks 6 (tesamorelin, longitudinal) and 11 (GSE83452). All contrasts use a limma-style moderated t
(linear model per gene, empirical-Bayes shrinkage of the residual variance; Smyth 2004), on log2 expression.
    GSE83452 (microarray)   NASH vs no NASH at baseline (sex, intervention and scan batch as covariates);
                            paired change, follow-up minus baseline, on diet (32 patients) and after bariatric surgery (28),
                            with the change of scan batch within the pair as covariate,
                            and the same in patients with NASH at baseline.
    GSE150026 (RNA-seq, normalised counts as deposited; no raw counts are public)
                            change over 12 months, tesamorelin against placebo, with and without the change in the six
                            composition scores as covariates.
    GSE193066 (58 untreated pairs, normalised values as deposited)
                            change between biopsies regressed on the change in NAS and in fibrosis stage; the axes used for
                            comparison, and the modules, are re-estimated without this cohort.
Each contrast is compared with the two axes (Spearman over genes) and with the gene sets (activity up and down, composition up and
down, modules M1 to M4): median t, share of genes in the direction of the set, Mann-Whitney P against all other genes.

Usage: python 41_within_patient_changes_per_gene.py <repo_root> <geo_dir> <geo_series.pkl> <two_axes_per_cohort.pkl> <activity_modules.pkl>
              <metadata_dir> <GSE150026_normalizedReadCounts.txt.gz> <GSE83452_series_matrix.txt.gz> <outdir>
Output: Table_B1_GSE83452_per_gene.csv.gz, Table_F1_tesamorelin_per_gene.csv.gz, Table_F3_untreated_pairs_per_gene.csv.gz, Table_BF_contrasts_vs_axes_and_sets.csv
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats, special
import ext_common as ec

PER = pickle.load(open(sys.argv[4], 'rb')); MODF = pickle.load(open(sys.argv[5], 'rb')); MOD = MODF['MOD']; META, TESA, DIET, OUT = sys.argv[6:10]; os.makedirs(OUT, exist_ok=True)
NAMES, GEO, REC = ec.NAMES, ec.GEO, ec.REC


# ---------- limma-style moderated t ----------
def trigamma_inv(x):
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y); d = tri * (1 - tri / x) / special.polygamma(2, y); y = y + d
        if abs(d / y) < 1e-8: break
    return y


def moderated(Y, design, coef):
    """Y: samples x genes (array); design: DataFrame with an intercept column; coef: column tested. Returns estimate, moderated t, P."""
    Dv = design.values.astype(float); XtXi = np.linalg.pinv(Dv.T @ Dv); B = XtXi @ Dv.T @ Y; res = Y - Dv @ B; df = Y.shape[0] - np.linalg.matrix_rank(Dv); s2 = (res ** 2).sum(0) / df
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2); em = e.mean(); ev = ((e - em) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2)
    if ev > 0:
        d0 = 2 * trigamma_inv(ev); s02 = np.exp(em + special.digamma(d0 / 2) - np.log(d0 / 2)); sp = (d0 * s02 + df * s2) / (d0 + df); dft = d0 + df
    else:
        sp = np.full_like(s2, np.exp(em)); dft = 1e6
    j = list(design.columns).index(coef); t = B[j] / np.sqrt(sp * XtXi[j, j]); return B[j], t, 2 * stats.t.sf(np.abs(t), dft)


def table(index, est, t, p, prefix):
    return pd.DataFrame({prefix + ' | estimate': est, prefix + ' | t': t, prefix + ' | P': p, prefix + ' | FDR': ec.bh(p)}, index=index)


def D(**cols):
    d = pd.DataFrame(cols).astype(float); d.insert(0, 'const', 1.0); return d.loc[:, [c for c in d.columns if c == 'const' or d[c].std() > 0]]


# ---------- axes and gene sets ----------
C8 = ec.COHORTS; C7 = [c for c in C8 if c != 'GSE193066']


def axes(cohorts):
    a = ec.dl_meta(PER, 'A_nas', cohorts); f = ec.dl_meta(PER, 'U_fib', cohorts); mod = MOD if len(cohorts) == len(C8) else ec.modules_from(PER, cohorts)      # modules also without the held-out cohort
    sets = {'activity up': (set(a.index[a.robust & (a.z > 0)]), 1), 'activity down': (set(a.index[a.robust & (a.z < 0)]), -1), 'composition up': (set(f.index[f.robust & (f.z > 0)]), 1), 'composition down': (set(f.index[f.robust & (f.z < 0)]), -1)}
    for i, sg in ([(1, -1), (2, 1), (3, 1), (4, -1)] if mod is not None else []): sets[MODF['names'][i]] = (set(mod[i]) & (set(a.index[a.robust & (a.z * sg > 0)])), sg)
    return a.z, f.z, sets


AX = {8: axes(C8), 7: axes(C7)}; SUMM = []


def compare(t, label, n, which=8, p=None):
    az, fz, sets = AX[which]; t = t.dropna(); r_ = {'contrast': label, 'n': n, 'genes': len(t), 'genes with FDR < 0.05': int((ec.bh(np.asarray(p)) < 0.05).sum())}
    for nm, z in [('activity axis', az), ('composition axis', fz)]:
        k = t.index.intersection(z.dropna().index); rr = stats.spearmanr(t[k], z[k]); r_['rho with the ' + nm] = '%.3f (P %.2g)' % rr
    for nm, (g, sg) in sets.items():
        k = t.index.intersection(list(g))
        if len(k) >= 10: r_[nm] = 'median t %.2f, %d%% in the direction of the set (n %d), P %.2g' % (t[k].median(), 100 * (np.sign(t[k]) == sg).mean(), len(k), stats.mannwhitneyu(t[k], t.drop(k)).pvalue)
    SUMM.append(r_)


# ---------- GSE83452 ----------
E = pd.read_csv(DIET, sep='\t', comment='!', index_col=0).dropna(how='all'); E.index = E.index.astype(str); mp = pd.read_csv(f'{META}/GPL16686_probe_to_ensembl.csv.gz', index_col=0).iloc[:, 0]; mp.index = mp.index.astype(str)
G = E.loc[E.index.intersection(mp.index)]; G = G.groupby(mp.reindex(G.index).values).mean(); G = G.loc[G.index.intersection(NAMES.index)]; G = G[G.mean(1) > np.quantile(G.mean(1), 0.2)]
md = pd.read_csv(f'{META}/GSE83452_samples.csv', index_col=0).loc[G.columns]; md['batch'] = pd.to_datetime(md['scan date'], errors='coerce').dt.strftime('%Y-%m'); md['num'] = md['sample name'].str.extract(r'patient (\d+)')[0]; md['base'] = md['sample name'].str.extract(r'\((\d+)\)')[0]
b = md[(md.time == 'baseline') & (md['liver status'] != 'undefined')]; des = pd.get_dummies(b[['type of intervention', 'batch']], drop_first=True).astype(float); des.insert(0, 'const', 1.0); des['male'] = (b.gender == 'male').astype(float); des['nash'] = (b['liver status'] == 'NASH').astype(float)
des = des.loc[:, [c for c in des.columns if c == 'const' or des[c].std() > 0]]; est, t, p = moderated(G[b.index].values.T, des, 'nash'); B1 = [table(G.index, est, t, p, 'NASH vs no NASH, baseline')]; compare(pd.Series(t, index=G.index), 'GSE83452: NASH vs no NASH at baseline', len(b), p=p)
base = md[md.base.isna()].reset_index().set_index('num'); rows = []
for g, r in md[md.base.notna()].iterrows():
    if r.base in base.index:
        bb = base.loc[r.base]
        if bb['type of intervention'] == r['type of intervention'] and bb['gender'] == r['gender'] and bb['time'] == 'baseline' and r['time'] == 'follow-up': rows.append((bb.iloc[0], g, r['type of intervention'], bb['liver status']))
PV = pd.DataFrame(rows, columns=['g0', 'g1', 'iv', 'ls0'])
for iv, lab in [('Diet', 'diet'), ('BS', 'bariatric surgery')]:
    for sub, tag in [(PV[PV.iv == iv], ''), (PV[(PV.iv == iv) & (PV.ls0 == 'NASH')], ', NASH at baseline')]:
        dY = (G[sub.g1.values].values - G[sub.g0.values].values).T; b0, b1 = md.batch[sub.g0.values].values, md.batch[sub.g1.values].values
        des = D(**{'batch ' + lv: (b1 == lv).astype(float) - (b0 == lv).astype(float) for lv in sorted(md.batch.dropna().unique())[1:]})      # the two arrays of a pair were often scanned in different batches
        est, t, p = moderated(dY, des, 'const'); nm = f'follow-up minus baseline, {lab}{tag}'
        B1.append(table(G.index, est, t, p, nm)); compare(pd.Series(t, index=G.index), f'GSE83452: {nm} (paired)', len(sub), p=p)
B1 = pd.concat(B1, axis=1); B1.insert(0, 'gene_name', NAMES.reindex(B1.index)); B1.round(5).to_csv(f'{OUT}/Table_B1_GSE83452_per_gene.csv.gz'); print('GSE83452 genes', len(G), '| pairs', PV.iv.value_counts().to_dict(), flush=True)

# ---------- GSE150026 (arm as deposited in GEO; the letter in the sample name is not the arm) ----------
X = pd.read_csv(TESA, sep='\t', index_col=0); X = X.loc[X.index.intersection(NAMES.index)]; L = np.log2(X[X.median(axis=1) >= 10] + 1); pats = sorted({c.rsplit('_', 1)[0] for c in L.columns}); pp = [q for q in pats if q + '_pre' in L.columns and q + '_post' in L.columns]
TARM = pd.read_csv(f'{META}/GSE150026_samples.csv', index_col=0).treatment.str.lower(); trt = np.array([1.0 if TARM[q + '_pre'] == 'tesamorelin' else 0.0 for q in pp]); dY = (L[[q + '_post' for q in pp]].values - L[[q + '_pre' for q in pp]].values).T; Z = ec.zmat(L); names = NAMES.reindex(L.index)
comp = pd.DataFrame({ct: Z[names.str.match(pt).values].mean() for ct, pt in ec.MARKERS.items()}); dC = comp.loc[[q + '_post' for q in pp]].values - comp.loc[[q + '_pre' for q in pp]].values
est, t, p = moderated(dY, D(trt=trt), 'trt'); F1 = [table(L.index, est, t, p, 'tesamorelin vs placebo, change')]; compare(pd.Series(t, index=L.index), 'GSE150026: tesamorelin vs placebo, change over 12 months', len(pp), p=p)
est, t, p = moderated(dY, D(trt=trt, **{c: dC[:, i] for i, c in enumerate(comp.columns)}), 'trt'); F1.append(table(L.index, est, t, p, 'tesamorelin vs placebo, change, adjusted for change in composition')); compare(pd.Series(t, index=L.index), 'GSE150026: tesamorelin vs placebo, adjusted for change in composition', len(pp), p=p)
F1 = pd.concat(F1, axis=1); F1.insert(0, 'gene_name', NAMES.reindex(F1.index)); F1.round(5).to_csv(f'{OUT}/Table_F1_tesamorelin_per_gene.csv.gz'); print('GSE150026 genes', len(L), '| tesamorelin', int(trt.sum()), 'placebo', int((1 - trt).sum()), flush=True)

# ---------- GSE193066 untreated pairs ----------
X = pd.read_csv(f'{GEO}/GSE193066_NAFLD.HUn164.gct.gz', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); X = ec.to_ids(X); X = X.loc[X.index.intersection(NAMES.index)]; L = np.log2(X[X.median(axis=1) >= 1] + 1)
mm = pd.DataFrame({s['title']: {c['tag'].strip().lower(): c['value'] for c in s['characteristics']} for s in REC['GSE193066']['samples']}).T.reindex(L.columns); nas = mm['nafld activity score'].astype(float); stg = mm['fibrosis stage'].astype(float)
first = {s: (s[:-2] + '_1' if s[:-2] + '_1' in L.columns else s[:-2]) for s in L.columns if s.endswith('_2')}; b_ = [s for s in first if first[s] in L.columns]; a_ = [first[s] for s in b_]
dY = (L[b_].values - L[a_].values).T; des = D(dNAS=nas[b_].values - nas[a_].values, dstage=stg[b_].values - stg[a_].values); F3 = []
for c, lab in [('dNAS', 'change per point of NAS'), ('dstage', 'change per fibrosis stage')]:
    est, t, p = moderated(dY, des, c); F3.append(table(L.index, est, t, p, lab)); compare(pd.Series(t, index=L.index), f'GSE193066 untreated pairs: {lab} (axes without this cohort)', len(b_), which=7, p=p)
F3 = pd.concat(F3, axis=1); F3.insert(0, 'gene_name', NAMES.reindex(F3.index)); F3.round(5).to_csv(f'{OUT}/Table_F3_untreated_pairs_per_gene.csv.gz'); print('GSE193066 genes', len(L), '| pairs', len(b_), flush=True)

S = pd.DataFrame(SUMM); S.to_csv(f'{OUT}/Table_BF_contrasts_vs_axes_and_sets.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 75); print(S.T.to_string()); print('DONE')
