"""59 — Robustness of the change of slope at F2, NAS by component, and clinical covariates.

Step 57 tests a change of slope at F2 (hinge model) for 15 scores in the eight RNA cohorts. This step asks how far that result
depends on the choices made there. Patients with NAFLD only; scores as in step 57 (standardised within cohort).
    (1) Position of the breakpoint. score ~ stage + max(stage - k, 0) for k = F1, F2, F3 and the straight line, per cohort.
        Fit is compared in the cohorts that can fit the three breakpoints (5 patients or more below F1 and above F3): AIC summed
        over those cohorts, relative to the straight line. The pooled hinge coefficient is given for each k over its own cohorts.
    (2) Leave one cohort out: pooled change of slope at F2 without each cohort in turn.
    (3) Age and sex: the hinge model with age and sex added, in the cohorts that report both, against the same cohorts without
        them. Body-mass index and diabetes are public in one RNA cohort (GSE281797, F0 to F3): slope per stage and per NAS
        point of each score there, with and without them.
    (4) The two components with age in the model: per-gene linear models on log2 expression (sex, [composition scores and
        immediate-early score], stage, NAS), with and without age, in the cohorts with age; random-effects meta-analysis with the
        rule of the primary model. This is a sensitivity analysis with one linear model for all cohorts, not the primary model.
    (5) NAS by component (steatosis, lobular inflammation, ballooning), public in GSE130970, GSE281797 and the ATLAS clinical
        table: grade by stage, slopes before and after F2 and change of slope.
    (6) ATLAS (Boel et al. 2025) as a second data set: NAS and its components in all patients with histology (hinge at F2), and
        the early slope (F0 to F2) of the protein-level scores in the 58 liver proteomes. The liver proteomes have three
        patients above F2, so the change of slope cannot be tested at protein level.

Usage: python 59_hinge_robustness_components_covariates.py <repo_root> <geo_dir> <geo_series.pkl> <primary Table_D1> <hallmark.gmt> <uploads_dir with the ATLAS tables> <Table_ST2 of step 57> <outdir>
Output: Table_HR1_breakpoint_position.csv, Table_HR2_leave_one_cohort_out.csv, Table_HR3_hinge_with_age_and_sex.csv, Table_HR4_BMI_diabetes_GSE281797.csv,
        Table_HR5_two_components_with_age.csv, Table_HR6_NAS_components_by_stage.csv, Table_HR7_NAS_components_slopes.csv, Table_HR8_ATLAS.csv, Table_HR9_grades_by_stage_counts.csv
"""
import os, sys, glob, warnings
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from ext_common import COHORTS, MARKERS, IEG, NAMES, M, meta, design_covariates, dl_scalar, dl_meta, ols_genes, load
warnings.filterwarnings('ignore')
G = pd.read_csv(sys.argv[4], index_col=0); GMT, UP, ST2F, OUT = sys.argv[5:9]; os.makedirs(OUT, exist_ok=True); pd.set_option('display.width', 250, 'display.max_rows', 300, 'display.max_columns', 30)
HS = {l.split('\t')[0]: set(l.rstrip('\n').split('\t')[2:]) for l in open(GMT)}
SETS = {'Inflammatory response': 'HALLMARK_INFLAMMATORY_RESPONSE', 'TNFA signalling via NFKB': 'HALLMARK_TNFA_SIGNALING_VIA_NFKB', 'Interferon gamma response': 'HALLMARK_INTERFERON_GAMMA_RESPONSE', 'Epithelial-mesenchymal transition': 'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',
        'Fatty acid metabolism': 'HALLMARK_FATTY_ACID_METABOLISM', 'Cholesterol homeostasis': 'HALLMARK_CHOLESTEROL_HOMEOSTASIS'}
act = G.index[G.A_nas_robust.astype(bool)]; up, dn = act[G.A_nas_z[act] > 0], act[G.A_nas_z[act] < 0]; zc = lambda v: (v - v.mean()) / v.std()
EN = {'Hepatocito': 'Hepatocyte', 'HSC': 'Stellate cell', 'Colangiocito': 'Cholangiocyte', 'Macrofago': 'Macrophage', 'Linfocito': 'Lymphocyte', 'Endotelio': 'Endothelium'}
COMP = ['Steatosis', 'Lobular inflammation', 'Ballooning']; num = lambda v: pd.to_numeric(v, errors='coerce')


def clinical(acc, idx):
    """Age, sex and, where public, NAS components, body-mass index and diabetes, for the samples in idx."""
    c = pd.DataFrame(index=idx)
    if acc in ('GSE130970', 'GSE135251', 'GSE162694'):
        m = M.loc[idx]; c['age'] = num(m['age at biopsy']).fillna(num(m['age'])).values; sx = m['sex'].astype(str).str[0].str.upper()
        if acc == 'GSE130970': c['Steatosis'], c['Lobular inflammation'], c['Ballooning'] = num(m['steatosis grade']).values, num(m['lobular inflammation grade']).values, num(m['cytological ballooning grade']).values
    else:
        m = meta(acc, (lambda t: t.split()[-1]) if acc == 'GSE174478' else (lambda t: t))
        if acc == 'GSE281797' and len(set(idx) & set(m.index)) < 10: X = load(acc)[0]; m.index = X.columns[:len(m)]
        m = m[~m.index.duplicated()].reindex(idx); c['age'] = num(m['age at_biopsy'] if acc == 'GSE281797' else m['age']).values; sx = (m['gender'] if acc == 'GSE281797' else m['sex']).astype(str).str[0].str.upper()
        if acc == 'GSE281797': c['Steatosis'], c['Lobular inflammation'], c['Ballooning'], c['bmi'], c['diabetes'] = num(m['steatosis grade']).values, num(m['inflammation grade']).values, num(m['ballooning grade']).values, num(m['body mass_index']).values, num(m['diabetes']).values
    c['male'] = np.where(sx.isin(['F', 'M']).values, (sx == 'M').astype(float).values, np.nan); return c


D, DES = {}, {}
for acc in COHORTS:
    L, Z, md, cov = design_covariates(acc); names = NAMES.reindex(Z.index).astype(str); mk = np.zeros(len(Z), bool)
    for ct, p in MARKERS.items(): mk |= names.str.match(p).fillna(False).values
    mk |= names.isin(IEG).values; d = pd.DataFrame({EN.get(ct, ct): md[ct].values for ct in MARKERS}, index=Z.columns); d['Immediate-early genes'] = md['ieg'].values
    for lab, h in SETS.items(): d[lab] = Z[(names.isin(HS[h]) & ~mk).values].mean().values
    d['Activity score'] = (Z.loc[Z.index.intersection(up)].mean() - Z.loc[Z.index.intersection(dn)].mean()).values; SCZ = list(d.columns); d['stage'] = md.fib.values - 1; d['nas'] = md.nas.values.astype(float); c = clinical(acc, d.index); d = pd.concat([d, c], axis=1)
    md2 = md.copy(); md2.index = Z.columns; md2['age'] = c.age.values; DES[acc] = (L, md2, cov, mk); d = d[d.stage >= 0]
    for s_ in SCZ: d[s_] = zc(d[s_])
    d['NAS (points)'] = d.nas; D[acc] = d; print(acc, 'n', len(d), '| stages', d.stage.value_counts().sort_index().astype(int).to_dict(), '| age', int(d.age.notna().sum()), '| sex', int(d.male.notna().sum()), '| components', int(d[COMP[0]].notna().sum()) if COMP[0] in d else 0, flush=True)
SC = SCZ + ['NAS (points)']


def ols(y, X):
    b = np.linalg.pinv(X.T @ X) @ X.T @ y; r = y - X @ b; df = len(y) - np.linalg.matrix_rank(X); return b, np.sqrt(np.diag(np.linalg.pinv(X.T @ X)) * (r ** 2).sum() / df), (r ** 2).sum()


def hinge(d, sc, k=2, extra=()):
    X = np.column_stack([np.ones(len(d)), d.stage.values, np.maximum(d.stage.values - k, 0)] + [d[e].values for e in extra]); b, se, rss = ols(d[sc].values, X); return b[2], se[2], rss, X.shape[1]


def pool(b, se):
    B, S, P = dl_scalar(b, se); return {'pooled estimate': round(B, 3), '95% interval': '%.2f to %.2f' % (B - 1.96 * S, B + 1.96 * S), 'P': float('%.3g' % P), 'cohorts': len(b), 'cohorts with the pooled sign': int((np.sign(b) == np.sign(B)).sum())}


elig = lambda d, k: (d.stage < k).sum() >= 5 and (d.stage > k).sum() >= 5
# ---------- (1) position of the breakpoint ----------
ALL3 = [a for a, d in D.items() if all(elig(d, k) for k in (1, 2, 3))]; print('\ncohorts that can fit the three breakpoints:', ALL3, flush=True); rows = []
for sc in SC:
    aic = {}
    for a in ALL3:
        d = D[a]; n = len(d); X = np.column_stack([np.ones(n), d.stage.values]); aic.setdefault('line', 0); aic['line'] += n * np.log(ols(d[sc].values, X)[2] / n) + 2 * 2
        for k in (1, 2, 3): aic.setdefault(k, 0); aic[k] += n * np.log(hinge(d, sc, k)[2] / n) + 2 * 3
    for k in (1, 2, 3):
        e = [(a,) + hinge(D[a], sc, k)[:2] for a in D if elig(D[a], k)]; r = {'score': sc, 'breakpoint': f'F{k}', **pool(np.array([x[1] for x in e]), np.array([x[2] for x in e]))}
        r['AIC minus AIC of the straight line (%d cohorts with the three breakpoints)' % len(ALL3)] = round(aic[k] - aic['line'], 1); r['best of the three breakpoints'] = 'yes' if aic[k] == min(aic[1], aic[2], aic[3]) else ''; rows.append(r)
HR1 = pd.DataFrame(rows); HR1.to_csv(f'{OUT}/Table_HR1_breakpoint_position.csv', index=False); KEY = ['Activity score', 'NAS (points)', 'Cholangiocyte', 'Macrophage', 'Stellate cell', 'Hepatocyte', 'Epithelial-mesenchymal transition', 'Inflammatory response']
print('\n(1) breakpoint position'); print(HR1[HR1.score.isin(KEY)].to_string(index=False), flush=True)

# ---------- (2) leave one cohort out ----------
rows = []; E2 = [a for a in D if elig(D[a], 2)]
for sc in SC:
    e = {a: hinge(D[a], sc, 2)[:2] for a in E2}; full = pool(np.array([v[0] for v in e.values()]), np.array([v[1] for v in e.values()])); rows.append({'score': sc, 'left out': 'none', **full})
    for a in E2: k = [x for x in E2 if x != a]; rows.append({'score': sc, 'left out': a, **pool(np.array([e[x][0] for x in k]), np.array([e[x][1] for x in k]))})
HR2 = pd.DataFrame(rows); HR2.to_csv(f'{OUT}/Table_HR2_leave_one_cohort_out.csv', index=False); s = HR2[HR2['left out'] != 'none'].groupby('score', sort=False).agg(lowest=('pooled estimate', 'min'), highest=('pooled estimate', 'max'), largest_P=('P', 'max')); s.insert(0, 'all cohorts', HR2[HR2['left out'] == 'none'].set_index('score')['pooled estimate']); s.insert(1, 'P, all cohorts', HR2[HR2['left out'] == 'none'].set_index('score')['P'])
print('\n(2) leave one cohort out, cohorts:', E2); print(s.loc[KEY].to_string(), flush=True)

# ---------- (3) age and sex; BMI and diabetes ----------
rows = []; E3 = [a for a in E2 if D[a].age.notna().mean() > 0.9 and D[a].male.notna().mean() > 0.9 and D[a].male.nunique() == 2]
for sc in SC:
    b0, b1 = [], []
    for a in E3: d = D[a].dropna(subset=['age', 'male']); b0.append(hinge(d, sc, 2)[:2]); b1.append(hinge(d, sc, 2, ('age', 'male'))[:2])
    for lab, b in [('stage only', b0), ('with age and sex', b1)]: rows.append({'score': sc, 'model': lab, **pool(np.array([x[0] for x in b]), np.array([x[1] for x in b])), 'patients': int(sum(len(D[a].dropna(subset=['age', 'male'])) for a in E3))})
HR3 = pd.DataFrame(rows); HR3.to_csv(f'{OUT}/Table_HR3_hinge_with_age_and_sex.csv', index=False); print('\n(3) hinge with age and sex, cohorts:', E3); print(HR3[HR3.score.isin(KEY)].to_string(index=False), flush=True)
rows = []; d = D['GSE281797'].dropna(subset=['age', 'male', 'bmi', 'diabetes'])
for sc in SCZ:
    for lab, ex in [('stage and NAS', ()), ('with age, sex, body-mass index and diabetes', ('age', 'male', 'bmi', 'diabetes'))]:
        X = np.column_stack([np.ones(len(d)), d.stage.values, d.nas.values] + [d[e].values for e in ex]); b, se, _ = ols(d[sc].values, X); df = len(d) - X.shape[1]
        rows.append({'score': sc, 'model': lab, 'n': len(d), 'per stage (SD)': round(b[1], 3), 'P, stage': float('%.3g' % (2 * stats.t.sf(abs(b[1] / se[1]), df))), 'per NAS point (SD)': round(b[2], 3), 'P, NAS': float('%.3g' % (2 * stats.t.sf(abs(b[2] / se[2]), df)))})
HR4 = pd.DataFrame(rows); HR4.to_csv(f'{OUT}/Table_HR4_BMI_diabetes_GSE281797.csv', index=False); print('\n(3b) GSE281797, body-mass index and diabetes'); print(HR4.to_string(index=False), flush=True)

# ---------- (4) the two components with age in the model ----------
AGE = [a for a in COHORTS if DES[a][1].age.notna().mean() > 0.9]; PER = {m_: {} for m_ in ('base', 'age')}; mkn = list(MARKERS) + ['ieg']
for a in AGE:
    L, md, cov, mk = DES[a]; ok = md.age.notna().values; L_, md_ = L.loc[:, ok], md[ok]
    for m_, ex in [('base', []), ('age', ['age'])]:
        fu = ols_genes(L_, md_, cov + ex + ['fib', 'nas'], ['fib', 'nas']); fa = ols_genes(L_, md_, cov + ex + mkn + ['fib', 'nas'], ['fib', 'nas'])
        PER[m_][a] = pd.DataFrame({'U_fib_lfc': fu['fib'][0], 'U_fib_se': fu['fib'][1], 'U_nas_lfc': fu['nas'][0], 'U_nas_se': fu['nas'][1], 'A_fib_lfc': fa['fib'][0], 'A_fib_se': fa['fib'][1], 'A_nas_lfc': fa['nas'][0], 'A_nas_se': fa['nas'][1]})[~mk]
rows = []; MT = {m_: {k: dl_meta(PER[m_], k, AGE, min_k=max(5, len(AGE) - 2)) for k in ('U_fib', 'U_nas', 'A_fib', 'A_nas')} for m_ in PER}
for k, lab in [('U_fib', 'stage, not adjusted'), ('A_fib', 'stage, composition-adjusted'), ('U_nas', 'NAS, not adjusted'), ('A_nas', 'NAS, composition-adjusted')]:
    b, g = MT['base'][k], MT['age'][k]; ix = b.index.intersection(g.index); rb, rg = set(b.index[b.robust]), set(g.index[g.robust]); prim = {'U_fib': 'U_fib', 'A_fib': 'A_fib', 'U_nas': 'U_nas', 'A_nas': 'A_nas'}[k]; pr = set(G.index[G[prim + '_robust'].astype(bool)]) if prim + '_robust' in G else set()
    rows.append({'effect': lab, 'cohorts': len(AGE), 'genes': len(ix), 'robust genes, without age': len(rb), 'robust genes, with age': len(rg), 'in both': len(rb & rg), 'Spearman rho of z, with against without age': round(stats.spearmanr(b.z[ix], g.z[ix])[0], 3),
                 'robust genes of the primary model with the same sign, with age (%)': round(100 * np.mean(np.sign(g.z.reindex(list(pr)).dropna()) == np.sign(G[prim + '_z'].reindex(g.z.reindex(list(pr)).dropna().index))), 1) if pr else np.nan})
for m_ in PER:
    for ax in ('fib', 'nas'):
        u, a_ = MT[m_]['U_' + ax].z, MT[m_]['A_' + ax].z; ix = u.index.intersection(a_.index); rows.append({'effect': 'effect left after the composition scores, %s (slope of adjusted z on unadjusted z), %s age' % ('stage' if ax == 'fib' else 'NAS', 'with' if m_ == 'age' else 'without'), 'cohorts': len(AGE), 'genes': len(ix), 'Spearman rho of z, with against without age': round(np.polyfit(u[ix], a_[ix], 1)[0], 3)})
HR5 = pd.DataFrame(rows).rename(columns={'Spearman rho of z, with against without age': 'Spearman rho of z, with against without age (or the slope, in the last four rows)'}); HR5.to_csv(f'{OUT}/Table_HR5_two_components_with_age.csv', index=False); print('\n(4) two components with age, cohorts:', AGE); print(HR5.to_string(index=False), flush=True)

# ---------- (5) and (6) NAS by component; ATLAS ----------
am = pd.read_csv(glob.glob(os.path.join(UP, '*780_MOESM3_ESM.txt'))[0], sep='\t'); am = am.dropna(subset=['kleiner_fibrosis_grade']).drop_duplicates('patient_name'); A = pd.DataFrame({'stage': am.kleiner_fibrosis_grade.str[1:].astype(float).values, 'Steatosis': num(am.steatosis_score).values, 'Lobular inflammation': num(am.lobular_inflammation_score).values, 'Ballooning': num(am.hepatocellular_ballooning_score).values,
                  'NAS (points)': num(am.nafld_activity_score).values, 'age': num(am.age).values, 'male': (am.gender == 'Male').astype(float).values, 'bmi': num(am.bmi).values}, index=am.patient_name.values).dropna(subset=['stage', 'NAS (points)'])
print('\nATLAS clinical table: patients with histology', len(A), '| stages', A.stage.value_counts().sort_index().astype(int).to_dict(), flush=True)
CC = {'GSE130970': D['GSE130970'], 'GSE281797': D['GSE281797'], 'ATLAS (clinical table)': A}; rows, cnt, sl = [], [], []
for a, d in CC.items():
    d = d.dropna(subset=COMP)
    for c in COMP + ['NAS (points)']:
        for s_ in sorted(d.stage.unique()):
            v = d[c][d.stage == s_]; rows.append({'data set': a, 'score': c, 'stage': f'F{int(s_)}', 'n': len(v), 'mean': round(v.mean(), 2), 'sd': round(v.std(), 2), 'difference from F0': round(v.mean() - d[c][d.stage == 0].mean(), 2)})
            if c in COMP:
                for g_, n_ in v.value_counts().sort_index().items(): cnt.append({'data set': a, 'component': c, 'stage': f'F{int(s_)}', 'grade': int(g_), 'patients': int(n_)})
        for seg, lo, hi in [('early, F0 to F2', 0, 2), ('late, F2 onwards', 2, 4)]:
            k = (d.stage >= lo) & (d.stage <= hi)
            if k.sum() >= 20 and d.stage[k].nunique() >= 2 and (hi == 2 or (d.stage > 2).sum() >= 5): b, se, _ = ols(d[c][k].values, np.column_stack([np.ones(k.sum()), d.stage[k].values])); sl.append({'data set': a, 'score': c, 'quantity': f'slope per stage, {seg}', 'estimate': b[1], 'se': se[1], 'n': int(k.sum())})
        if elig(d, 2):
            for lab, ex in [('', ()), (', with age and sex', ('age', 'male'))]:
                dd = d.dropna(subset=list(ex)) if ex else d; b, se = hinge(dd, c, 2, ex)[:2]; sl.append({'data set': a, 'score': c, 'quantity': 'change of slope at F2 (late minus early)' + lab, 'estimate': b, 'se': se, 'n': len(dd)})
HR6 = pd.DataFrame(rows); HR6.to_csv(f'{OUT}/Table_HR6_NAS_components_by_stage.csv', index=False); pd.DataFrame(cnt).to_csv(f'{OUT}/Table_HR9_grades_by_stage_counts.csv', index=False); SL = pd.DataFrame(sl); SL['P'] = 2 * stats.norm.sf(np.abs(SL.estimate / SL.se)); pl = []
for (c, q), g in SL.groupby(['score', 'quantity'], sort=False):
    if len(g) >= 2: pl.append({'data set': 'pooled (%d data sets)' % len(g), 'score': c, 'quantity': q, 'estimate': pool(g.estimate.values, g.se.values)['pooled estimate'], 'se': dl_scalar(g.estimate.values, g.se.values)[1], 'n': int(g.n.sum()), 'P': pool(g.estimate.values, g.se.values)['P']})
HR7 = pd.concat([SL, pd.DataFrame(pl)], ignore_index=True); HR7['95% interval'] = ['%.2f to %.2f' % (b - 1.96 * s_, b + 1.96 * s_) for b, s_ in zip(HR7.estimate, HR7.se)]; HR7['P'] = HR7.P.map(lambda p: float('%.3g' % p)); HR7.round(3).to_csv(f'{OUT}/Table_HR7_NAS_components_slopes.csv', index=False)
print('\n(5) NAS components by stage'); print(HR6.pivot_table(index=['data set', 'score'], columns='stage', values='mean', sort=False).to_string()); print(HR6[HR6.score == 'Steatosis'].pivot_table(index='data set', columns='stage', values='n', sort=False).to_string()); print(HR7.round(3).drop(columns='se').to_string(index=False), flush=True)

# (6) ATLAS liver proteome: early slope of the protein-level scores against the RNA early slopes
P = pd.read_csv(glob.glob(os.path.join(UP, '*780_MOESM4_ESM.txt'))[0], sep='\t'); mm = pd.read_csv(glob.glob(os.path.join(UP, '*780_MOESM3_ESM.txt'))[0], sep='\t').dropna(subset=['liver_proteomics_filename']).set_index('liver_proteomics_filename'); cols = [c for c in P.columns if c in mm.index]; mm = mm.loc[cols]
X = P[cols].apply(pd.to_numeric, errors='coerce'); X = X.where(X > 0); Lp = np.log2(X); Lp = Lp - Lp.median() + Lp.median().median(); Lp.index = P.Genes.astype(str).str.split(';').str[0]; Lp = Lp[(Lp.notna().mean(axis=1) >= 0.7).values]; Lp = Lp[~Lp.index.duplicated() & (Lp.index != 'nan')]; Zp = ((Lp.T - Lp.mean(axis=1)) / Lp.std(axis=1)).T
nm = pd.Series(Zp.index.astype(str), index=Zp.index); mkp = np.zeros(len(Zp), bool); dp = pd.DataFrame(index=cols)
for ct, p in MARKERS.items():
    k = nm.str.match(p).values; mkp |= k
    if k.sum() >= 3: dp[EN[ct]] = Zp[k].mean().values
gsym = G.drop_duplicates('gene_name').set_index('gene_name'); ar = gsym.index[gsym.A_nas_robust.astype(bool)]; upp, dnp = [g for g in ar if gsym.A_nas_z[g] > 0 and g in Zp.index], [g for g in ar if gsym.A_nas_z[g] < 0 and g in Zp.index]
for lab, h in SETS.items(): k = (nm.isin(HS[h]) & ~mkp).values; dp[lab] = Zp[k].mean().values
dp['Activity score'] = (Zp.loc[upp].mean() - Zp.loc[dnp].mean()).values; dp = dp.apply(zc); dp['stage'] = mm.kleiner_fibrosis_grade.str[1:].astype(float).values; dp['NAS (points)'] = mm.nafld_activity_score.astype(float).values; e = dp[dp.stage <= 2]; rows = []; ST2 = pd.read_csv(ST2F); rna = ST2[ST2.quantity == 'slope per stage, early, F0 to F2'].set_index('score')
for c in [x for x in dp.columns if x != 'stage']:
    b, se, _ = ols(e[c].values, np.column_stack([np.ones(len(e)), e.stage.values])); rows.append({'score (protein level)': c, 'n (F0 to F2)': len(e), 'early slope per stage, protein': round(b[1], 3), '95% interval': '%.2f to %.2f' % (b[1] - 1.96 * se[1], b[1] + 1.96 * se[1]), 'P': float('%.3g' % (2 * stats.t.sf(abs(b[1] / se[1]), len(e) - 2))), 'early slope per stage, RNA (8 cohorts, step 57)': rna['pooled estimate'].get(c, np.nan), 'proteins in the score': {**{EN[ct]: int(nm.str.match(p).sum()) for ct, p in MARKERS.items()}, **{lab: int((nm.isin(HS[h]) & ~mkp).sum()) for lab, h in SETS.items()}, 'Activity score': len(upp) + len(dnp)}.get(c, np.nan)})
HR8 = pd.DataFrame(rows); k = HR8.dropna(subset=['early slope per stage, RNA (8 cohorts, step 57)']); k = k[k['score (protein level)'] != 'NAS (points)']; rho, p = stats.spearmanr(k['early slope per stage, protein'], k['early slope per stage, RNA (8 cohorts, step 57)']); HR8.to_csv(f'{OUT}/Table_HR8_ATLAS.csv', index=False)
print('\n(6) ATLAS liver proteome, early slopes; stages', dp.stage.value_counts().sort_index().astype(int).to_dict()); print(HR8.to_string(index=False)); print('protein against RNA early slopes over %d scores: Spearman rho = %.2f, P = %.3g; same sign in %d' % (len(k), rho, p, int((np.sign(k.iloc[:, 2]) == np.sign(k.iloc[:, 5])).sum())), flush=True)
D_out = pd.concat([d.assign(cohort=a) for a, d in D.items()]); D_out.round(4).to_csv(f'{OUT}/Table_HR0_scores_and_clinical_per_patient.csv'); print('DONE')
