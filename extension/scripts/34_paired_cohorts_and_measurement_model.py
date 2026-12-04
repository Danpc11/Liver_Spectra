"""34 — Paired biopsies: persistence, change under intervention, and a two-indicator measurement model.

Paired cohorts
    GSE193066           58 untreated patients, two biopsies years apart (gene sets derived without this cohort)
    GSE175448           19 patients of the cenicriviroc trial (drug and placebo), baseline and year 1, FFPE
    GSE150026           39 patients with HIV-associated NAFLD, baseline and 12 months, tesamorelin or placebo
    GSE83452            32 patients on diet and 28 after bariatric surgery, baseline and follow-up (microarray)
(1) Persistence of every score between biopsies (Spearman), against 1,000 random gene sets of 80 genes.
(2) Change under intervention (paired, in SD of the baseline).
(3) Untreated pairs: agreement with histology at each biopsy, change against change, prediction of the second biopsy.
(4) Measurement model with two indicators per latent state and two occasions:
        stability^2 = r(x0, y1) r(y0, x1) / [ r(x0, y0) r(x1, y1) ],   reliability of x = r(x0, x1) / stability
    x = transcriptomic score, y = histology (stage for the composition score, NAS for activity scores); bootstrap intervals.
(5) Cenicriviroc trial: change of every score by histological fibrosis response.

Usage: python 34_paired_cohorts_and_measurement_model.py <repo_root> <geo_dir> <geo_series.pkl> <activity_v2_sets.pkl> <activity_modules.pkl>
              <metadata_dir> <GSE150026_normalizedReadCounts.txt.gz> <GSE83452_series_matrix.txt.gz> <outdir>
Output: Table_W1 ... Table_W6, Fig_measurement_model.png
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from ext_common import NAMES, GEO, REC, to_ids, size_factor_log, zmat, zc, axis_scores, SCORE_NAMES

SETS = pickle.load(open(sys.argv[4], 'rb')); MOD = pickle.load(open(sys.argv[5], 'rb'))['MOD']; META, TESA, DIET, OUT = sys.argv[6:10]; os.makedirs(OUT, exist_ok=True)
KS = ['A1', 'Ac', 'H', 'I', 'G', 'C']; rng = np.random.default_rng(20261204); sp = lambda a, b: '%.2f (P %.2g)' % stats.spearmanr(a, b)

# ---------- paired cohorts ----------
PAIRS = {}
X = pd.read_csv(f'{GEO}/GSE193066_NAFLD.HUn164.gct.gz', sep='\t', skiprows=2); X.index = X.gene_id.str.split(';').str[-1]; X = X.drop(columns=['gene_name', 'gene_id']); X = to_ids(X); X = X.loc[X.index.intersection(NAMES.index)]; X = X[X.median(axis=1) >= 1]
mm = pd.DataFrame({s['title']: {c['tag'].strip().lower(): c['value'] for c in s['characteristics']} for s in REC['GSE193066']['samples']}).T.reindex(X.columns)
first = {s: (s[:-2] + '_1' if s[:-2] + '_1' in X.columns else s[:-2]) for s in X.columns if s.endswith('_2')}; second = [s for s in first if first[s] in X.columns]
PAIRS['GSE193066 untreated'] = dict(L=np.log2(X + 1), i0=[first[s] for s in second], i1=second, S=SETS['S7'])
HIST = pd.DataFrame({'nas': mm['nafld activity score'].astype(float), 'stage': mm['fibrosis stage'].astype(float)})
X = pd.read_csv(f'{GEO}/GSE175448_Centaur_rawReadCount.txt.gz', sep='\t', index_col=0).iloc[:, 7:]; ds = pd.read_csv(f'{META}/GSE175448_sample_descriptions.csv', index_col=0); X = X[[c for c in X.columns if c in ds.index]]
ds['pat'] = ds.description.str.split('_').str[0]; ds['arm'] = ds.description.str.split('_').str[1]; ds['t'] = np.where(ds.description.str.contains('Baseline'), 0, 1); pv = ds.reset_index().pivot(index='pat', columns='t', values='title').dropna()
PAIRS['GSE175448 cenicriviroc trial'] = dict(L=size_factor_log(X), i0=pv[0].tolist(), i1=pv[1].tolist(), S=SETS['S8'], improved=ds.loc[pv[1], 'fibrosis_improvement'].tolist(), arm=ds.loc[pv[0], 'arm'].tolist())
TARM = pd.read_csv(f'{META}/GSE150026_samples.csv', index_col=0).treatment.str.lower()      # arm as deposited in GEO; the letter in the sample name is not the arm
X = pd.read_csv(TESA, sep='\t', index_col=0); X = X[X.median(axis=1) >= 10]; pats = sorted({c.rsplit('_', 1)[0] for c in X.columns}); pp = [p for p in pats if p + '_pre' in X.columns and p + '_post' in X.columns]
PAIRS['GSE150026 tesamorelin trial'] = dict(L=np.log2(X + 1), i0=[p + '_pre' for p in pp], i1=[p + '_post' for p in pp], S=SETS['S8'], arm=[TARM[p + '_pre'] for p in pp])
E = pd.read_csv(DIET, sep='\t', comment='!', index_col=0).dropna(how='all'); E.index = E.index.astype(str); mp = pd.read_csv(f'{META}/GPL16686_probe_to_ensembl.csv.gz', index_col=0).iloc[:, 0]; mp.index = mp.index.astype(str)
G = E.loc[E.index.intersection(mp.index)]; G = G.groupby(mp.reindex(G.index).values).mean(); G = G[G.mean(1) > np.percentile(G.mean(1), 25)]
dm = pd.read_csv(f'{META}/GSE83452_samples.csv', index_col=0); dm['num'] = dm['sample name'].str.extract(r'patient (\d+)')[0]; dm['base'] = dm['sample name'].str.extract(r'\((\d+)\)')[0]   # "patient 8 (1)" = follow-up of patient 1
b = dm[dm.base.isna()].reset_index().set_index('num'); rows = []
for g, r in dm[dm.base.notna()].iterrows():
    if r.base in b.index:
        bb = b.loc[r.base]
        if bb['type of intervention'] == r['type of intervention'] and bb['gender'] == r['gender'] and bb['time'] == 'baseline' and r['time'] == 'follow-up': rows.append((bb.iloc[0], g, r['type of intervention'], bb['liver status'], r['liver status']))
PV = pd.DataFrame(rows, columns=['g0', 'g1', 'iv', 'ls0', 'ls1'])
for iv, lab in [('Diet', 'GSE83452 diet'), ('BS', 'GSE83452 bariatric surgery')]: q = PV[PV.iv == iv]; PAIRS[lab] = dict(L=G, i0=q.g0.tolist(), i1=q.g1.tolist(), S=SETS['S8'])
print({k: len(v['i0']) for k, v in PAIRS.items()}, flush=True)

# ---------- (1) persistence, (2) change under intervention ----------
SC, W1, W2 = {}, [], []
for nm, p in PAIRS.items():
    o = axis_scores(p['L'], p['S'], MOD); SC[nm] = o; a, b_ = p['i0'], p['i1']; V = zmat(p['L']).values; ia = [p['L'].columns.get_loc(x) for x in a]; ib = [p['L'].columns.get_loc(x) for x in b_]
    rnd = np.array([stats.spearmanr(v[ia], v[ib])[0] for v in (V[rng.choice(V.shape[0], 80, replace=False)].mean(0) for _ in range(1000))])
    r_ = {'cohort': nm, 'pairs': len(a), 'random sets: median (97.5th percentile)': '%.2f (%.2f)' % (np.median(rnd), np.percentile(rnd, 97.5))}
    for k in KS: r_[SCORE_NAMES[k]] = sp(o.loc[a, k], o.loc[b_, k])
    W1.append(r_)
    if nm.startswith('GSE193066'): continue
    d = pd.DataFrame((o.loc[b_, KS].values - o.loc[a, KS].values) / o.loc[a, KS].std().values, columns=KS)
    if nm.startswith('GSE150026'):
        arm = np.array(p['arm']); r_ = {'contrast': 'tesamorelin vs placebo: difference of median change, Mann-Whitney P (n %d vs %d)' % ((arm == 'tesamorelin').sum(), (arm == 'placebo').sum())}
        for k in KS: r_[SCORE_NAMES[k]] = '%.2f (P %.2g)' % (d[k][arm == 'tesamorelin'].median() - d[k][arm == 'placebo'].median(), stats.mannwhitneyu(d[k][arm == 'tesamorelin'], d[k][arm == 'placebo']).pvalue)
    else:
        r_ = {'contrast': nm + ': median change in SD of baseline, Wilcoxon P, share of patients going down (n %d)' % len(d)}
        for k in KS: r_[SCORE_NAMES[k]] = '%.2f (P %.2g; %.0f%%)' % (d[k].median(), stats.wilcoxon(d[k]).pvalue, 100 * (d[k] < 0).mean())
    W2.append(r_)
    if 'improved' in p:
        imp = np.array(p['improved']) == 'improved'; r_ = {'contrast': 'cenicriviroc trial: median change, fibrosis improved vs not, Mann-Whitney P (n %d vs %d)' % (imp.sum(), (~imp).sum())}
        for k in KS: r_[SCORE_NAMES[k]] = '%.2f vs %.2f (P %.2g)' % (d[k][imp].median(), d[k][~imp].median(), stats.mannwhitneyu(d[k][imp], d[k][~imp]).pvalue)
        W2.append(r_); d.assign(patient=pv.index, improved=p['improved'], arm=p['arm']).round(3).to_csv(f'{OUT}/Table_W5_cenicriviroc_pairs_per_patient.csv', index=False)
W1 = pd.DataFrame(W1); W1.to_csv(f'{OUT}/Table_W1_persistence_five_paired_cohorts.csv', index=False); W2 = pd.DataFrame(W2); W2.to_csv(f'{OUT}/Table_W2_change_under_intervention.csv', index=False)
pd.set_option('display.width', 300, 'display.max_colwidth', 60); print(W1.T.to_string()); print(W2.T.to_string(), flush=True)

# ---------- (3) untreated pairs, (4) measurement model ----------
p = PAIRS['GSE193066 untreated']; o = SC['GSE193066 untreated']; a, b_ = p['i0'], p['i1']
F = pd.DataFrame({**{k + '0': o.loc[a, k].values for k in KS}, **{k + '1': o.loc[b_, k].values for k in KS}, 'N0': HIST.loc[a, 'nas'].values, 'N1': HIST.loc[b_, 'nas'].values, 'S0': HIST.loc[a, 'stage'].values, 'S1': HIST.loc[b_, 'stage'].values}, index=[s[:-2] for s in b_])
F.round(4).to_csv(f'{OUT}/Table_W6_untreated_pairs_per_patient.csv')


def latent(d, x, y):
    r = lambda u, v: stats.spearmanr(d[u], d[v])[0]; num = r(x + '0', y + '1') * r(y + '0', x + '1'); den = r(x + '0', y + '0') * r(x + '1', y + '1')
    st = np.sign(num) * np.sqrt(abs(num / den)) if den > 0 else np.nan
    return st, (r(x + '0', x + '1') / st if st and st > 0 else np.nan), (r(y + '0', y + '1') / st if st and st > 0 else np.nan)


W3, W4 = [], []
for k in KS:
    dk = F[k + '1'] - F[k + '0']; y = 'S' if k == 'C' else 'N'; est = latent(F, k, y); bt = np.array([latent(F.iloc[rng.integers(0, len(F), len(F))], k, y) for _ in range(4000)], float)
    ci = lambda j: '%.2f [%.2f, %.2f]' % (est[j], *np.nanpercentile(bt[:, j], [2.5, 97.5]))
    W3.append({'score': SCORE_NAMES[k], 'rho with NAS, biopsy 1 / 2': '%.2f / %.2f' % (stats.spearmanr(F[k + '0'], F.N0)[0], stats.spearmanr(F[k + '1'], F.N1)[0]), 'rho with stage, biopsy 1 / 2': '%.2f / %.2f' % (stats.spearmanr(F[k + '0'], F.S0)[0], stats.spearmanr(F[k + '1'], F.S1)[0]),
               'persistence': sp(F[k + '0'], F[k + '1']), 'change vs change in NAS': sp(dk, F.N1 - F.N0), 'change vs change in stage': sp(dk, F.S1 - F.S0), 'biopsy 1 score vs stage at biopsy 2': sp(F[k + '0'], F.S1), 'biopsy 1 score vs NAS at biopsy 2': sp(F[k + '0'], F.N1)})
    W4.append({'latent state': 'fibrosis burden' if k == 'C' else 'activity', 'transcriptomic indicator': SCORE_NAMES[k], 'histological indicator': 'stage' if k == 'C' else 'NAS', 'stability between biopsies': ci(0), 'reliability of the score': ci(1), 'reliability of histology': ci(2),
               'bootstrap resamples where the model is undefined (%)': round(100 * float(np.isnan(bt[:, 0]).mean()), 1),
               'share of defined resamples with stability < 0.5': round(float((bt[~np.isnan(bt[:, 0]), 0] < 0.5).mean()), 3)})
W3.append({'score': 'histological NAS', 'persistence': sp(F.N0, F.N1)}); W3.append({'score': 'histological stage', 'persistence': sp(F.S0, F.S1), 'biopsy 1 score vs stage at biopsy 2': sp(F.S0, F.S1)})
W3 = pd.DataFrame(W3); W3.to_csv(f'{OUT}/Table_W3_untreated_pairs_by_score.csv', index=False); W4 = pd.DataFrame(W4); W4.to_csv(f'{OUT}/Table_W4_two_indicator_measurement_model.csv', index=False); print(W3.T.to_string()); print(W4.T.to_string(), flush=True)
Fz = F.apply(zc); r = smf.ols('S1 ~ S0 + C0 + I0 + H0', Fz).fit(); bd = [stats.spearmanr(g.C0, g.S1)[0] - stats.spearmanr(g.S0, g.S1)[0] for g in (F.iloc[rng.integers(0, len(F), len(F))] for _ in range(5000))]
hc = np.where(F.S1 > F.S0, 'progress', np.where(F.S1 < F.S0, 'regress', 'stable')); dC = F.C1 - F.C0
with open(f'{OUT}/Table_W3b_prediction_of_second_biopsy.txt', 'w') as fh:
    fh.write('stage at biopsy 2 ~ stage, composition, I and H at biopsy 1 (standardised): ' + '; '.join('%s %.2f (P %.2g)' % (k, r.params[k], r.pvalues[k]) for k in ['S0', 'C0', 'I0', 'H0']) + ' | R2 %.2f\n' % r.rsquared)
    fh.write('rho(composition 1, stage 2) - rho(stage 1, stage 2) = %.2f, bootstrap 95%% interval %.2f to %.2f\n' % (stats.spearmanr(F.C0, F.S1)[0] - stats.spearmanr(F.S0, F.S1)[0], *np.percentile(bd, [2.5, 97.5])))
    fh.write('change in composition, histological progression (n %d) vs regression (n %d): Mann-Whitney P %.2g\n' % ((hc == 'progress').sum(), (hc == 'regress').sum(), stats.mannwhitneyu(dC[hc == 'progress'], dC[hc == 'regress']).pvalue))
print(open(f'{OUT}/Table_W3b_prediction_of_second_biopsy.txt').read(), flush=True)

# ---------- figure ----------
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 7, 'axes.labelsize': 7, 'axes.titlesize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False, 'font.family': 'sans-serif'})
fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.0)); ax = ax.ravel(); cC, cI, cH, gr = '#b5543a', '#7a4a8a', '#2f6f9f', '#8a8a8a'; jit = lambda n: rng.uniform(-.12, .12, n)


def scat(a_, x, y, c, xl, yl, jx=False, jy=False):
    a_.scatter(x + (jit(len(x)) if jx else 0), y + (jit(len(y)) if jy else 0), s=10, color=c, alpha=.75, lw=0); bb = np.polyfit(x, y, 1); xx = np.linspace(x.min(), x.max(), 10); a_.plot(xx, np.polyval(bb, xx), color='k', lw=.8)
    a_.set_xlabel(xl); a_.set_ylabel(yl); a_.set_title('rho = %.2f, P = %.2g' % stats.spearmanr(x, y), loc='left')


scat(ax[0], Fz.C0, Fz.C1, cC, 'Composition, biopsy 1 (SD)', 'Composition, biopsy 2 (SD)')
scat(ax[1], Fz.I0, Fz.I1, cI, 'Inflammatory-matrix, biopsy 1 (SD)', 'Inflammatory-matrix, biopsy 2 (SD)')
scat(ax[2], Fz.H0, Fz.H1, cH, 'Hepatocyte prog., biopsy 1 (SD)', 'Hepatocyte prog., biopsy 2 (SD)')
scat(ax[3], F.S0, F.S1, gr, 'Stage, biopsy 1', 'Stage, biopsy 2', True, True); ax[3].set_xticks([1, 2, 3]); ax[3].set_yticks(range(5))
scat(ax[4], Fz.C0, F.S1, cC, 'Composition, biopsy 1 (SD)', 'Stage, biopsy 2', False, True); ax[4].set_yticks(range(5))
scat(ax[5], F.N1 - F.N0, (F.I1 - F.I0) / F.I0.std(), cI, 'Change in NAS', 'Change in inflam.-matrix (SD)', True, False)
for i, a_ in enumerate(ax): a_.text(-0.30, 1.12, 'ABCDEF'[i], transform=a_.transAxes, fontsize=9, fontweight='bold', va='bottom')
fig.tight_layout(w_pad=2.0, h_pad=1.8); fig.savefig(f'{OUT}/Fig_measurement_model.png', dpi=300); plt.close(fig); print('DONE')
