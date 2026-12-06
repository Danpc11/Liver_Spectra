"""65 — Two sensitivity analyses of the primary model and of the change of slope at F2.

(A) Clinical context of the cohorts. GSE192959 (biopsies taken when a NAFLD-related hepatocellular carcinoma was ablated) and
    GSE193080 (tumour-adjacent tissue from resections of NAFLD-related hepatocellular carcinoma) hold 37 of the 68 patients at
    F4. The meta-analysis of the primary model (per-cohort effects of step 44, rule of dl_meta unchanged) and the hinge model of
    step 57 are repeated (i) with the eight cohorts, (ii) without those two, (iii) without the three cohorts of Fujiwara et al.
    The activity score is computed twice: with the 440 genes of the eight cohorts and with the genes selected again in each set.
(B) Circularity of the activity signature. The robust activity genes are chosen in the same cohorts in which their profile by
    stage is read. For each cohort in turn the genes are selected in the other seven (same rule), the score is computed in the
    cohort left out, and the hinge model is fitted there; the eight estimates are pooled. The same is done leaving the three
    related cohorts of Fujiwara et al. out together (genes from the other five).

Scores are the mean z of the genes that rise minus the mean z of those that fall, standardised within cohort among patients
with NAFLD, as in steps 57 and 59. Hinge: score ~ stage + max(stage - 2, 0); cohorts need 5 patients below and above F2.

Usage: python 65_cohort_context_and_held_out_signature.py <repo_root> <geo_dir> <geo_series.pkl> <primary_per_cohort.pkl> <phase_signatures.csv> <outdir>
Output: Table_CC1_robust_genes_by_cohort_set.csv, Table_CC2_hinge_by_cohort_set.csv, Table_CC3_held_out_signature.csv,
        Table_CC4_held_out_scores_per_patient.csv
"""
import os, sys, pickle, warnings
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from ext_common import COHORTS, MARKERS, IEG, NAMES, design_covariates, dl_scalar, dl_meta, bh
warnings.filterwarnings('ignore'); pd.set_option('display.width', 250, 'display.max_rows', 300, 'display.max_columns', 30)
PER = pickle.load(open(sys.argv[4], 'rb')); SIG = pd.read_csv(sys.argv[5]); OUT = sys.argv[6]; os.makedirs(OUT, exist_ok=True)
HCC = ['GSE192959', 'GSE193080']; FUJ = ['GSE193066', 'GSE192959', 'GSE193080']
SETS = {'eight cohorts': COHORTS, 'without the two cohorts sampled at treatment of HCC': [a for a in COHORTS if a not in HCC], 'without the three cohorts of Fujiwara et al.': [a for a in COHORTS if a not in FUJ]}
EN = {'Hepatocito': 'Hepatocyte', 'HSC': 'Stellate cell', 'Colangiocito': 'Cholangiocyte', 'Macrofago': 'Macrophage', 'Linfocito': 'Lymphocyte', 'Endotelio': 'Endothelium'}
zc = lambda v: (v - v.mean()) / v.std(); sym = NAMES.astype(str)

# ---------- expression and fixed scores per cohort ----------
ZS, BASE = {}, {}
for acc in COHORTS:
    L, Z, md, cov = design_covariates(acc); names = sym.reindex(Z.index); d = pd.DataFrame({EN.get(ct, ct): md[ct].values for ct in MARKERS}, index=Z.columns)
    for _, r in SIG.iterrows():
        g = set(r.genes.split(';')); d[r.signature] = Z[names.isin(g).values].mean().values
    d['stage'] = md.fib.values - 1; d['nas'] = md.nas.values.astype(float); ZS[acc] = Z; BASE[acc] = d
    print(acc, 'n', len(d), '| NAFLD', int((d.stage >= 0).sum()), '| stages', d[d.stage >= 0].stage.value_counts().sort_index().astype(int).to_dict(), flush=True)
FIXED = [c for c in BASE[COHORTS[0]].columns if c not in ('stage', 'nas')]


def act_score(acc, up, dn):
    Z = ZS[acc]; return (Z.loc[Z.index.intersection(up)].mean() - Z.loc[Z.index.intersection(dn)].mean()).values


def frame(acc, up, dn):
    d = BASE[acc].copy(); d['Activity score'] = act_score(acc, up, dn); d = d[d.stage >= 0].copy()
    for s in FIXED + ['Activity score']: d[s] = zc(d[s])
    d['NAS (points)'] = d.nas; return d


def hinge(d, sc):
    y = d[sc].values; X = np.column_stack([np.ones(len(d)), d.stage.values, np.maximum(d.stage.values - 2, 0)]); XtXi = np.linalg.pinv(X.T @ X); b = XtXi @ X.T @ y; r = y - X @ b; V = XtXi * (r ** 2).sum() / (len(y) - 3)
    return {'early': (b[1], np.sqrt(V[1, 1])), 'late': (b[1] + b[2], np.sqrt(V[1, 1] + V[2, 2] + 2 * V[1, 2])), 'change': (b[2], np.sqrt(V[2, 2]))}


elig = lambda d: (d.stage < 2).sum() >= 5 and (d.stage > 2).sum() >= 5


def pooled(est):
    b = np.array([e[0] for e in est]); se = np.array([e[1] for e in est]); B, S, P = dl_scalar(b, se); return B, B - 1.96 * S, B + 1.96 * S, P, int((np.sign(b) == np.sign(B)).sum())


def genes(res):
    r = res.index[res.robust.astype(bool)]; return r[res.z[r] > 0], r[res.z[r] < 0]


# ---------- (A) cohort sets ----------
RES = {lab: {k: dl_meta(PER, k, co) for k in ['U_fib', 'U_nas', 'A_fib', 'A_nas']} for lab, co in SETS.items()}; R8 = RES['eight cohorts']; rows = []
for lab, co in SETS.items():
    r = RES[lab]; row = {'cohort set': lab, 'cohorts': len(co), 'patients': int(sum(len(BASE[a]) for a in co)), 'patients at F4': int(sum((BASE[a].stage == 4).sum() for a in co))}
    for k, nm in [('U_fib', 'stage, not adjusted'), ('A_fib', 'stage, adjusted'), ('U_nas', 'NAS, not adjusted'), ('A_nas', 'NAS, adjusted (activity)')]: row['robust genes: ' + nm] = int(r[k].robust.sum())
    for k, nm in [('U_fib', 'remodelling'), ('A_nas', 'activity')]:
        g8 = R8[k].index[R8[k].robust.astype(bool)]; g = g8.intersection(r[k].index); row[f'{nm} genes of the eight cohorts: same sign here (%)'] = round(100 * (np.sign(r[k].z[g]) == np.sign(R8[k].z[g])).mean(), 1)
        row[f'{nm} genes of the eight cohorts: FDR < 0.05 with the same sign here (%)'] = round(100 * ((np.sign(r[k].z[g]) == np.sign(R8[k].z[g])) & (r[k].q[g] < 0.05)).mean(), 1); row[f'{nm} genes of the eight cohorts: robust here (%)'] = round(100 * r[k].robust[g].mean(), 1)
        row[f'{nm}: Spearman rho of the pooled z with the eight cohorts, all genes'] = round(stats.spearmanr(r[k].z, R8[k].z.reindex(r[k].index), nan_policy='omit')[0], 3)
    rows.append(row)
CC1 = pd.DataFrame(rows); CC1.to_csv(f'{OUT}/Table_CC1_robust_genes_by_cohort_set.csv', index=False); print('\n(A1) robust genes by cohort set'); print(CC1.T.to_string(), flush=True)

up8, dn8 = genes(R8['A_nas']); rows = []; KEY = ['Activity score', 'NAS (points)', 'Cholangiocyte', 'Macrophage', 'Stellate cell', 'Hepatocyte', 'Sinusoidal endothelium', 'Capillarised endothelium', 'MRTF and SRF targets', 'YAP and TEAD targets', 'De novo lipogenesis', 'Scar-associated macrophages', 'Ductular reaction', 'Pericentral hepatocytes']
for lab, co in SETS.items():
    for gl, (u, dn_) in {'activity genes of the eight cohorts': (up8, dn8), 'activity genes selected in this set': genes(RES[lab]['A_nas'])}.items():
        if lab == 'eight cohorts' and gl.startswith('activity genes selected'): continue
        D = {a: frame(a, u, dn_) for a in co}; E2 = [a for a in co if elig(D[a])]; fam = []
        for sc in FIXED + ['Activity score', 'NAS (points)']:
            if sc != 'Activity score' and gl.startswith('activity genes selected'): continue
            h = {a: hinge(D[a], sc) for a in E2}; r = {'cohort set': lab, 'activity genes': gl if sc == 'Activity score' else '', 'score': sc, 'cohorts in the hinge model': len(E2), 'patients': int(sum(len(D[a]) for a in E2)), 'patients above F2': int(sum((D[a].stage > 2).sum() for a in E2))}
            for part, nm in [('early', 'slope F0 to F2'), ('late', 'slope F2 to F4'), ('change', 'change of slope at F2')]:
                B, lo, hi, P, ns = pooled([h[a][part] for a in E2]); r[nm] = round(B, 3); r[nm + ', 95% interval'] = '%.2f to %.2f' % (lo, hi); r[nm + ', P'] = float('%.3g' % P)
                if part == 'change': r['cohorts with the pooled sign'] = ns
            fam.append(r)
        if len(fam) > 1:
            q = bh([r['change of slope at F2, P'] for r in fam])
            for r, qq in zip(fam, q): r['change of slope at F2, q in this family of %d scores' % len(fam)] = float('%.3g' % qq)
        rows += fam
CC2 = pd.DataFrame(rows); CC2.to_csv(f'{OUT}/Table_CC2_hinge_by_cohort_set.csv', index=False); print('\n(A2) hinge by cohort set'); sh = CC2[CC2.score.isin(KEY)][['cohort set', 'activity genes', 'score', 'cohorts in the hinge model', 'patients above F2', 'slope F0 to F2', 'slope F2 to F4', 'slope F2 to F4, 95% interval', 'change of slope at F2', 'change of slope at F2, 95% interval', 'change of slope at F2, P', 'cohorts with the pooled sign']]
print(sh.to_string(index=False), flush=True)

# ---------- (B) signature selected without the cohort in which it is read ----------
rows, PP = [], []
def held_out(test, train, lab):
    res = dl_meta(PER, 'A_nas', train); u, dn_ = genes(res); d = frame(test, u, dn_); d8 = frame(test, up8, dn8); r = {'design': lab, 'cohort left out': test, 'cohorts used to select the genes': len(train), 'genes selected': len(u) + len(dn_), 'of them among the 440': int(len(u.intersection(up8)) + len(dn_.intersection(dn8))), 'patients': len(d)}
    pr = np.linalg.lstsq(np.column_stack([np.ones(len(d)), d.stage.values, d.nas.values]), d['Activity score'].values, rcond=None)[0]; r['held-out score per NAS point at equal stage (SD)'] = round(pr[2], 3); r['Spearman rho of the held-out score with NAS'] = round(stats.spearmanr(d['Activity score'], d.nas)[0], 3)
    r['Pearson r between the held-out and the in-sample score'] = round(np.corrcoef(d['Activity score'], d8['Activity score'])[0, 1], 3); est = {}
    if elig(d):
        for nm, dd in [('held-out', d), ('in-sample', d8)]:
            h = hinge(dd, 'Activity score'); est[nm] = h
            for part, pn in [('early', 'slope F0 to F2'), ('late', 'slope F2 to F4'), ('change', 'change of slope at F2')]: r[f'{pn}, {nm}'] = round(h[part][0], 3); r[f'{pn}, {nm}, SE'] = round(h[part][1], 3)
    x = d[['stage', 'nas']].copy(); x['held-out activity score'] = d['Activity score']; x['in-sample activity score'] = d8['Activity score']; x.insert(0, 'cohort', test); x.insert(0, 'design', lab); PP.append(x); rows.append(r); return est

EST = {'leave one cohort out': {}, 'leave the three cohorts of Fujiwara et al. out together': {}}
for c in COHORTS: EST['leave one cohort out'][c] = held_out(c, [a for a in COHORTS if a != c], 'leave one cohort out')
for c in FUJ: EST['leave the three cohorts of Fujiwara et al. out together'][c] = held_out(c, [a for a in COHORTS if a not in FUJ], 'leave the three cohorts of Fujiwara et al. out together')
CC3 = pd.DataFrame(rows); summ = []
for lab, e in EST.items():
    e = {a: v for a, v in e.items() if v}
    for nm in ['held-out', 'in-sample']:
        for part, pn in [('early', 'slope F0 to F2'), ('late', 'slope F2 to F4'), ('change', 'change of slope at F2')]:
            B, lo, hi, P, ns = pooled([v[nm][part] for v in e.values()]); summ.append({'design': lab, 'cohort left out': 'pooled, %d cohorts' % len(e), 'score': nm, 'quantity': pn, 'pooled estimate': round(B, 3), '95% interval': '%.2f to %.2f' % (lo, hi), 'P': float('%.3g' % P), 'cohorts with the pooled sign': ns})
SUM = pd.DataFrame(summ); CC3.to_csv(f'{OUT}/Table_CC3_held_out_signature.csv', index=False); SUM.to_csv(f'{OUT}/Table_CC3b_held_out_signature_pooled.csv', index=False); pd.concat(PP).round(4).to_csv(f'{OUT}/Table_CC4_held_out_scores_per_patient.csv')
print('\n(B) held-out signature, per cohort'); print(CC3.T.to_string()); print('\n(B) pooled'); print(SUM.to_string(index=False)); print('DONE')
