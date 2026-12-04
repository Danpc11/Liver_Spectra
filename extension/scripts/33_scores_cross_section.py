"""33 — Composition and activity scores per sample, and the cross-sectional results.

(1) Scores in the 8 discovery cohorts (standardised within cohort): A1, Ac, H, I, G, C (see ext_common.axis_scores).
(2) Per-cohort linear models, DerSimonian-Laird over cohorts: score ~ NAS + stage; curvature on stage; F3-4 at equal NAS, alone and
    adjusted for the reference-based hepatocyte fraction (step 22) or for the composition score; sex and age >= 51 at equal histology.
(3) NAS components (steatosis, lobular inflammation, ballooning) in the two cohorts that report them.
(4) External cohorts not used to select genes: GSE225740 (NAS and stage), GSE240729 (FFPE, stage), GSE276114 (three aetiologies).
(5) Support of each module in promoter H3K27ac (step 26) and in the liver proteomes (step 30), when those tables are given.

Usage: python 33_scores_cross_section.py <repo_root> <geo_dir> <geo_series.pkl> <activity_v2_sets.pkl> <activity_modules.pkl>
              <Table_G2_fractions_per_sample.csv> <outdir> [Table_C2_H3K27ac_per_gene.csv Table_Q1_Boel.csv Table_Q4_Niu.csv]
Output: Table_Y3 ... Table_Y7, Table_Y7b_external_stage_only.csv, Table_Y7c_sex_age.csv
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import pyannotables as pa
from ext_common import (COHORTS, NAMES, GEO, M, REC, sym2id, meta, lognorm, size_factor_log, zc, dl_scalar, axis_scores, SCORE_NAMES)

S = pickle.load(open(sys.argv[4], 'rb'))['S8']; MODF = pickle.load(open(sys.argv[5], 'rb')); MOD = MODF['MOD']; G2F, OUT = sys.argv[6:8]; EXTRA = sys.argv[8:11]; os.makedirs(OUT, exist_ok=True)
KS = ['A1', 'Ac', 'H', 'I', 'G']; fmt = lambda b, p: '%.2f (P %.2g)' % (b, p)

# ---------- (1) scores ----------
rows, info = [], []
for acc in COHORTS:
    L, m = lognorm(acc); d = axis_scores(L, S, MOD).apply(zc); d['stage'] = m.fib.values - 1; d['nas'] = m.nas.values; d['sex'] = m.sexo.astype(str).str[0].str.upper().where(lambda v: v.isin(['F', 'M'])).values; d['cohort'] = acc; rows.append(d)
X8 = pd.concat(rows); X8.index.name = 'sample'
age = {s: pd.to_numeric(M.loc[s, 'edad'], errors='coerce') for s in M.index}
for a, key in [('GSE174478', lambda t: t.split()[-1]), ('GSE193066', None), ('GSE192959', None), ('GSE193080', None)]:
    mm = meta(a); col = [c for c in mm.columns if c.startswith('age')][0]
    for t, v in mm[col].items(): age[key(t) if key else t] = pd.to_numeric(v, errors='coerce')
X8['age'] = X8.index.map(age); G2 = pd.read_csv(G2F, index_col=0); X8['hep_fraction'] = G2.wNNLS_Hepatocyte.reindex(X8.index).values
X8.round(4).to_csv(f'{OUT}/Table_Y4_scores_per_sample_8_cohorts.csv'); print('samples', len(X8), X8.groupby('cohort').size().to_dict(), flush=True)

# ---------- (2) cross-section ----------
P = X8[X8.stage >= 0].copy(); P['adv'] = (P.stage >= 3).astype(int); P['hep'] = P.groupby('cohort').hep_fraction.transform(zc); P['male'] = (P.sex == 'M').astype(float).where(P.sex.notna()); P['old'] = (P.age >= 51).astype(float).where(P.age.notna())


def mfit(f, t, d=P, need4=False, minn=25):
    bs, ses = [], []; used = [v for v in ['male', 'old', 'hep'] if v in f]
    for c, g in d.groupby('cohort'):
        g = g.dropna(subset=used) if used else g
        if len(g) < minn or (need4 and g.stage.nunique() < 4) or any(g[v].nunique() < 2 for v in used): continue
        g = g.assign(st=g.stage - g.stage.mean()); g['s2'] = g.st ** 2; r = smf.ols(f, g).fit(); bs.append(r.params[t]); ses.append(r.bse[t])
    B, _, Pv = dl_scalar(bs, ses); return '%.2f (P %.2g; %d/%d)' % (B, Pv, (np.sign(bs) == np.sign(B)).sum(), len(bs))


T5 = pd.DataFrame([{'score': SCORE_NAMES[k], 'NAS (adj. stage)': mfit(f'{k} ~ nas + stage', 'nas'), 'stage (adj. NAS)': mfit(f'{k} ~ nas + stage', 'stage'), 'curvature on stage': mfit(f'{k} ~ st + s2', 's2', need4=True),
                    'F3-4 at equal NAS': mfit(f'{k} ~ nas + adv', 'adv'), 'F3-4, adj. hepatocyte fraction': mfit(f'{k} ~ nas + adv + hep', 'adv'), 'F3-4, adj. composition': mfit(f'{k} ~ nas + adv + C', 'adv'),
                    'hepatocyte fraction (adj. NAS, stage)': mfit(f'{k} ~ nas + stage + hep', 'hep')} for k in KS])
T5.to_csv(f'{OUT}/Table_Y5_cross_section_by_score.csv', index=False); pd.set_option('display.width', 300, 'display.max_colwidth', 50); print(T5.T.to_string(), flush=True)
T7c = pd.DataFrame([{'score': SCORE_NAMES[k], 'male vs female (adj. NAS, stage)': mfit(f'{k} ~ nas + stage + male', 'male'), 'age >= 51, women': mfit(f'{k} ~ nas + stage + old', 'old', P[P.sex == 'F'], minn=15),
                     'age >= 51, men': mfit(f'{k} ~ nas + stage + old', 'old', P[P.sex == 'M'], minn=15)} for k in KS + ['C']]); T7c.to_csv(f'{OUT}/Table_Y7c_sex_age.csv', index=False)

# ---------- (3) NAS components ----------
m1 = M[M.cohorte == 'GSE130970']; c1 = pd.DataFrame({'ste': pd.to_numeric(m1['steatosis grade'], errors='coerce'), 'infl': pd.to_numeric(m1['lobular inflammation grade'], errors='coerce'), 'bal': pd.to_numeric(m1['cytological ballooning grade'], errors='coerce')})
m2 = meta('GSE281797'); s2 = list(X8.index[X8.cohort == 'GSE281797'])
if len(set(s2) & set(m2.index)) < 10: m2.index = [t.split('_')[-1] for t in m2.index]
c2 = pd.DataFrame({'ste': pd.to_numeric(m2['steatosis grade']), 'infl': pd.to_numeric(m2['inflammation grade']), 'bal': pd.to_numeric(m2['ballooning grade'])}); CP = pd.concat([c1, c2]); rows = []
for k in KS + ['C']:
    r_ = {'score': SCORE_NAMES[k]}
    for t, lab in [('ste', 'steatosis'), ('infl', 'lobular inflammation'), ('bal', 'ballooning'), ('stage', 'fibrosis stage')]:
        bs, ses = [], []
        for c in ['GSE130970', 'GSE281797']:
            g = P[P.cohort == c].join(CP, how='inner').dropna(subset=['ste', 'infl', 'bal']); r = smf.ols(f'{k} ~ ste + infl + bal + stage', g).fit(); bs.append(r.params[t]); ses.append(r.bse[t])
        B, _, Pv = dl_scalar(bs, ses); r_[lab] = fmt(B, Pv)
    rows.append(r_)
pd.DataFrame(rows).to_csv(f'{OUT}/Table_Y6_NAS_components_by_score.csv', index=False); print(pd.DataFrame(rows).to_string(), flush=True)

# ---------- (4) external cohorts ----------
T = pa.tables()['homo_sapiens-GRCh38-ensembl100']; T = T[~T.index.duplicated()]; ent = T['Entrez'].dropna(); e2g = pd.Series(ent.index, index=pd.to_numeric(ent, errors='coerce').astype('Int64').astype(str).values); e2g = e2g[~e2g.index.duplicated()]
X = pd.read_csv(f'{GEO}/GSE225740_NAFLD_RNA_counts.csv.gz', index_col=0); X.index = e2g.reindex(X.index.astype(str)).values; X = X[X.index.notna()].groupby(level=0).sum(); X = X.loc[X.index.intersection(NAMES.index)]; X.columns = X.columns.astype(str)
ph = pd.read_csv(f'{GEO}/GSE225740_NAFLD_phenotypes.csv.gz'); ph.index = ph['pt. ID'].astype(int).astype(str)
e = axis_scores(size_factor_log(X), S, MOD).apply(zc); e['nas'] = pd.to_numeric(ph.nas.reindex(e.index), errors='coerce').values; e['stage'] = pd.to_numeric(ph.fibrosis.reindex(e.index), errors='coerce').values; e = e.dropna(); e['adv'] = (e.stage >= 3).astype(int); rows = []
for k in KS + ['C']:
    r1 = smf.ols(f'{k} ~ nas + adv', e).fit(); r2 = smf.ols(f'{k} ~ nas + adv + C', e).fit() if k != 'C' else None
    rows.append({'score': SCORE_NAMES[k], 'n': len(e), 'rho NAS': fmt(*stats.spearmanr(e[k], e.nas)), 'rho stage': fmt(*stats.spearmanr(e[k], e.stage)), 'F3-4 at equal NAS': fmt(r1.params['adv'], r1.pvalues['adv']),
                 'F3-4 adj. composition': fmt(r2.params['adv'], r2.pvalues['adv']) if r2 is not None else ''})
pd.DataFrame(rows).to_csv(f'{OUT}/Table_Y7_external_GSE225740_by_score.csv', index=False); print(pd.DataFrame(rows).to_string(), flush=True)
rows = []
X = pd.read_csv(f'{GEO}/GSE240729_merged.counts.67samp.txt.gz', sep='\t', index_col=0); X.index = X.index.str.split('.').str[0]; X = X.groupby(level=0).sum(); X = X.loc[X.index.intersection(NAMES.index)]
mm = meta('GSE240729', lambda t: 's' + t); d = axis_scores(size_factor_log(X), S, MOD).apply(zc); d['stage'] = mm['fibrosisscore'].reindex(d.index).str[1:].astype(float).values
for k in KS + ['C']: rows.append({'cohort': 'GSE240729 (FFPE, MASLD)', 'group': 'all', 'n': len(d), 'score': SCORE_NAMES[k], 'rho stage': fmt(*stats.spearmanr(d[k], d.stage))})
X = pd.read_csv(f'{GEO}/GSE276114_raw.count.txt.gz', sep='\t', index_col=0); X = X.groupby(level=0).sum(); X.index = sym2id.reindex(X.index).values; X = X[X.index.notna()].round().groupby(level=0).sum()
mm = meta('GSE276114'); d = axis_scores(size_factor_log(X), S, MOD).apply(zc); d['grp'] = mm['disease group'].reindex(d.index).values; d['etiol'] = mm['disease'].reindex(d.index).values; d['stage'] = d.grp.map({'F0-2': 1.0, 'F3': 3.0, 'F4': 4.0})
for et, g in d.groupby('etiol'):
    if g.stage.nunique() > 1:
        for k in KS + ['C']: rows.append({'cohort': 'GSE276114', 'group': et, 'n': len(g), 'score': SCORE_NAMES[k], 'rho stage': fmt(*stats.spearmanr(g[k], g.stage))})
ne = d[d.grp != 'F4']
for k in KS + ['C']: rows.append({'cohort': 'GSE276114', 'group': 'MASLD vs viral, F0-3', 'n': int(ne.etiol.isin(['MASLD', 'CVH']).sum()), 'score': SCORE_NAMES[k],
                                  'rho stage': 'median %.2f vs %.2f (Mann-Whitney P %.2g)' % (ne[k][ne.etiol == 'MASLD'].median(), ne[k][ne.etiol == 'CVH'].median(), stats.mannwhitneyu(ne[k][ne.etiol == 'MASLD'], ne[k][ne.etiol == 'CVH']).pvalue)})
pd.DataFrame(rows).rename(columns={'rho stage': 'result'}).to_csv(f'{OUT}/Table_Y7b_external_stage_only.csv', index=False)

# ---------- (5) support of each module in chromatin and protein ----------
if len(EXTRA) == 3:
    C2 = pd.read_csv(EXTRA[0]).drop_duplicates('gene_id').set_index('gene_id'); Q1 = pd.read_csv(EXTRA[1]).drop_duplicates('gene_name').set_index('gene_name'); Q4 = pd.read_csv(EXTRA[2]).drop_duplicates('gene_name').set_index('gene_name'); rows = []
    for i in MOD:
        sgn = 1 if i in (2, 3) else -1; r_ = {'module': MODF['names'][i], 'genes': len(MOD[i])}; nm = NAMES.reindex(MOD[i]).values
        for lab, v, bg in [('promoter H3K27ac vs NAS', C2.promoter_nas_t.reindex(MOD[i]).dropna(), C2.promoter_nas_t.dropna()), ('liver protein vs NAS (Boel)', Q1.NAS_t.reindex(nm).dropna(), Q1.NAS_t.dropna()),
                            ('liver protein, NASH vs control (Niu)', Q4.NASH_vs_control_t.reindex(nm).dropna(), Q4.NASH_vs_control_t.dropna())]:
            r_[lab] = 'n %d, concordant %.0f%% (all genes %.0f%%), P %.2g' % (len(v), 100 * (np.sign(v) == sgn).mean(), 100 * (np.sign(bg) == sgn).mean(), stats.mannwhitneyu(v, bg, alternative='greater' if sgn > 0 else 'less').pvalue)
        rows.append(r_)
    pd.DataFrame(rows).to_csv(f'{OUT}/Table_Y3_module_support_in_chromatin_and_protein.csv', index=False); print(pd.DataFrame(rows).to_string())
print('DONE')
