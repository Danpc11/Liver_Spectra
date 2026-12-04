"""45 — A second cohort with repeated histology: ATLAS (Boel et al. 2025, Commun Med), against the 58 untreated pairs of GSE193066.

ATLAS gives, per patient, Kleiner stage and NAS at up to three visits (V1 initial percutaneous biopsy, V2 biopsy at bariatric
surgery, V3 follow-up biopsy), FIB-4, a liver proteome at V1 (58 patients) and a plasma proteome at V1 and V3. No liver RNA.
    (1) Repeated staging in both cohorts: agreement, weighted kappa, rank correlation, SD of the change, and the share of patients
        with stage >= 1 whose stage is lower at the later biopsy. SD of the change / sqrt 2 equals the error of one staging only
        if the disease does not change between biopsies and the two errors are independent with equal variance; with years
        between biopsies (and surgery in 11 patients of ATLAS) it is an upper bound of that error, not an estimate.
    (2) Does a molecular score of the first biopsy predict the later stage better than the first stage does?
        GSE193066: transcriptomic composition score. ATLAS: composition score of the liver proteome (Table_Q2 of step 30).
    (3) Two-indicator, two-occasion measurement model in ATLAS with a plasma-proteome fibrosis score as second indicator.
        The score is a ridge regression on stage trained only in patients with a single visit; the paired patients play no part.
    (4) Effect of the range of baseline stage on the test-retest correlation: ATLAS restricted to the baseline range of GSE193066.

Usage: python 45_second_paired_cohort_ATLAS.py <uploads_dir with 43856_2025_780_MOESM3/5> <Table_Q2_liver_proteome_Boel_scores_per_patient.csv>
              <Table_W6_untreated_pairs_per_patient.csv> <outdir>
Output: Table_V1_repeated_staging_two_cohorts.csv, Table_V2_molecular_score_vs_first_stage.csv, Table_V3_ATLAS_plasma_measurement_model.csv,
        Table_V4_ATLAS_per_patient.csv, Fig_repeated_staging_two_cohorts.png
"""
import os, sys, glob
import numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

UP, Q2, W6, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(20261204)
one = lambda pat: glob.glob(os.path.join(UP, pat))[0]
m = pd.read_csv(one('*780_MOESM3_ESM.txt'), sep='\t').set_index('unique_identifier'); m['fib'] = m.kleiner_fibrosis_grade.str[1:].astype(float); m['nas'] = m.nafld_activity_score.astype(float); m['visit'] = m.index.str.split('_').str[0]
w = m.reset_index().pivot_table(index='patient_name', columns='visit', values=['fib', 'nas', 'age', 'bmi', 'fib_4'], aggfunc='first'); w.columns = [f'{a}_{b}' for a, b in w.columns]
q2 = pd.read_csv(Q2).set_index('patient_name'); w['liver_composition_V1'] = q2.protein_composition_score.reindex(w.index); w['liver_activity_V1'] = q2.protein_activity_score.reindex(w.index); w['surgery_between'] = w.index.isin(m.patient_name[m.visit == 'V2'])
F = pd.read_csv(W6, index_col=0)                                   # GSE193066: S0, S1 stage; N0, N1 NAS; C0, C1 composition score


def kappa_w(a, b):
    a, b = np.asarray(a, int), np.asarray(b, int); k = int(max(a.max(), b.max())) + 1; O = np.zeros((k, k)); np.add.at(O, (a, b), 1); O /= O.sum(); E = np.outer(O.sum(1), O.sum(0)); Wt = (np.subtract.outer(np.arange(k), np.arange(k)) ** 2) / (k - 1) ** 2
    return 1 - (Wt * O).sum() / (Wt * E).sum()


def boot(f, n, B=2000):
    v = []
    for _ in range(B):
        i = rng.integers(0, n, n)
        try: x = f(i)
        except Exception: x = np.nan
        if np.isfinite(x): v.append(x)
    return np.percentile(v, [2.5, 97.5])


def staging(lab, s0, s1, years, note):
    s0, s1 = np.asarray(s0, float), np.asarray(s1, float); n = len(s0); d = s1 - s0; pos = s0 >= 1; ci = boot(lambda i: stats.spearmanr(s0[i], s1[i])[0], n); cik = boot(lambda i: kappa_w(s0[i], s1[i]), n)
    return {'pairs': lab, 'n': n, 'years between biopsies: mean (range)': years, 'stage at first biopsy': ', '.join(f'F{int(k)}: {v}' for k, v in pd.Series(s0).value_counts().sort_index().items()), 'same stage (%)': round(100 * (d == 0).mean()),
            'weighted kappa (95% CI)': '%.2f (%.2f to %.2f)' % (kappa_w(s0, s1), *cik), 'Spearman rho (95% CI)': '%.2f (%.2f to %.2f)' % (stats.spearmanr(s0, s1)[0], *ci), 'SD of the change (stages)': round(d.std(ddof=1), 2),
            'SD of the change / sqrt 2 (stages)': round(d.std(ddof=1) / np.sqrt(2), 2), 'improved >= 1 stage among F1 or more (%)': '%d (%d/%d)' % (round(100 * (d[pos] <= -1).mean()), (d[pos] <= -1).sum(), pos.sum()),
            'worsened >= 1 stage (%)': '%d (%d/%d)' % (round(100 * (d >= 1).mean()), (d >= 1).sum(), n), 'note': note}


# ---------- (1) repeated staging ----------
a13 = w.dropna(subset=['fib_V1', 'fib_V3']); a12 = w.dropna(subset=['fib_V1', 'fib_V2']); yr = lambda d, b: '%.1f (%.1f to %.1f)' % ((d[f'age_{b}'] - d.age_V1).mean(), (d[f'age_{b}'] - d.age_V1).min(), (d[f'age_{b}'] - d.age_V1).max())
V1 = [staging('GSE193066, untreated', F.S0, F.S1, 'not deposited', 'FFPE; stage as deposited'),
      staging('ATLAS, initial to follow-up biopsy, all', a13.fib_V1, a13.fib_V3, yr(a13, 'V3'), '11 had bariatric surgery in between'),
      staging('ATLAS, initial to follow-up biopsy, no surgery', a13.fib_V1[~a13.surgery_between], a13.fib_V3[~a13.surgery_between], yr(a13[~a13.surgery_between], 'V3'), 'mean change of BMI %.1f' % (a13.bmi_V3 - a13.bmi_V1)[~a13.surgery_between].mean()),
      staging('ATLAS, initial biopsy to biopsy at surgery', a12.fib_V1, a12.fib_V2, yr(a12, 'V2'), 'before the operation; mean change of BMI %.1f' % (a12.bmi_V2 - a12.bmi_V1).mean())]
r_ = a13[a13.fib_V1.between(F.S0.min(), F.S0.max())]; V1.append(staging('ATLAS, initial to follow-up, baseline stage restricted to the range of GSE193066', r_.fib_V1, r_.fib_V3, yr(r_, 'V3'), 'effect of the baseline range'))
V1 = pd.DataFrame(V1); V1.to_csv(f'{OUT}/Table_V1_repeated_staging_two_cohorts.csv', index=False); pd.set_option('display.width', 250, 'display.max_colwidth', 70); print(V1.T.to_string(), flush=True)

# ---------- (2) molecular score of the first biopsy against the first stage ----------
sp = lambda a, b: '%.2f (P %.2g)' % stats.spearmanr(a, b); V2 = []
def crosslag(lab, x0, y0, y1, score):
    x0, y0, y1 = map(lambda v: np.asarray(v, float), (x0, y0, y1)); n = len(x0); d = lambda i: stats.spearmanr(x0[i], y1[i])[0] - stats.spearmanr(y0[i], y1[i])[0]; ci = boot(d, n)
    V2.append({'pairs': lab, 'n': n, 'molecular score': score, 'score at first biopsy vs stage at first': sp(x0, y0), 'score at first vs stage at later biopsy': sp(x0, y1), 'stage at first vs stage at later biopsy': sp(y0, y1),
               'difference (score minus stage), 95% CI': '%.2f (%.2f to %.2f)' % (d(np.arange(n)), *ci)})
crosslag('GSE193066, untreated', F.C0, F.S0, F.S1, 'liver transcriptome, composition score')
for v, lab in [('V2', 'ATLAS, initial biopsy to biopsy at surgery'), ('V3', 'ATLAS, initial to follow-up biopsy')]:
    d = w.dropna(subset=['liver_composition_V1', 'fib_V1', f'fib_{v}']); crosslag(lab, d.liver_composition_V1, d.fib_V1, d[f'fib_{v}'], 'liver proteome, composition score')
d = a13.dropna(subset=['fib_4_V1']); crosslag('ATLAS, initial to follow-up biopsy', d.fib_4_V1, d.fib_V1, d.fib_V3, 'FIB-4')
V2 = pd.DataFrame(V2); V2.to_csv(f'{OUT}/Table_V2_molecular_score_vs_first_stage.csv', index=False); print(V2.T.to_string(), flush=True)

# ---------- (3) measurement model with a plasma score ----------
PL = pd.read_csv(one('*780_MOESM5_ESM.txt'), sep='\t', index_col=0).apply(pd.to_numeric, errors='coerce'); PL = PL[PL.notna().mean(1) >= 0.9]; X = PL.T; X = X.fillna(X.median())
tr = m[(m.visit == 'V1') & m.index.isin(X.index) & ~m.patient_name.isin(a13.index)]; Zp = (X - X.loc[tr.index].mean()) / X.loc[tr.index].std(); A = Zp.loc[tr.index].values; y = (tr.fib - tr.fib.mean()).values; V3 = []
for lam in (100, 1000, 10000):
    s = Zp @ pd.Series(np.linalg.solve(A.T @ A + lam * np.eye(A.shape[1]), A.T @ y), index=Zp.columns); x0 = s.reindex(['V1_' + p for p in a13.index]).values; x1 = s.reindex(['V3_' + p for p in a13.index]).values; y0, y1 = a13.fib_V1.values, a13.fib_V3.values
    def model(i):
        pr = lambda a, b: stats.pearsonr(a[i], b[i])[0]; s2 = pr(x0, y1) * pr(y0, x1) / (pr(x0, y0) * pr(x1, y1)); st = np.sqrt(s2); return st, pr(x0, x1) / st, pr(y0, y1) / st
    est = model(np.arange(len(x0))); bt = np.array([b for b in (model(rng.integers(0, len(x0), len(x0))) for _ in range(2000)) if np.all(np.isfinite(b))]); ci = lambda j: '%.2f (%.2f to %.2f)' % (est[j], *np.percentile(bt[:, j], [2.5, 97.5]))
    V3.append({'ridge penalty': lam, 'training patients': len(tr), 'pairs': len(x0), 'plasma score vs stage, first biopsy': sp(x0, y0), 'plasma score vs stage, follow-up': sp(x1, y1), 'plasma score, first vs follow-up': sp(x0, x1), 'stage, first vs follow-up': sp(y0, y1),
               'stability of fibrosis burden': ci(0), 'reliability of the plasma score': ci(1), 'reliability of stage': ci(2), 'resamples with a defined model (%)': round(100 * len(bt) / 2000), 'resamples with stability and both reliabilities between 0 and 1 (%)': round(100 * np.mean(np.all((bt >= 0) & (bt <= 1), axis=1)) * len(bt) / 2000),
               'point estimate admissible (all three between 0 and 1)': bool(all(0 <= e_ <= 1 for e_ in est))})
    w.loc[a13.index, f'plasma_score_V1_lambda{lam}'] = x0; w.loc[a13.index, f'plasma_score_V3_lambda{lam}'] = x1
V3 = pd.DataFrame(V3); V3.to_csv(f'{OUT}/Table_V3_ATLAS_plasma_measurement_model.csv', index=False); print(V3.T.to_string(), flush=True)
w[w.fib_V1.notna() & (w.fib_V2.notna() | w.fib_V3.notna())].round(4).to_csv(f'{OUT}/Table_V4_ATLAS_per_patient.csv')

# ---------- figure ----------
plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'xtick.direction': 'out', 'ytick.direction': 'out'})
fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6), gridspec_kw={'wspace': 0.55, 'hspace': 0.6}); ax = axs.ravel()
for a_, (s0, s1, ttl) in zip(ax[:2], [(F.S0, F.S1, 'GSE193066, untreated, n = %d' % len(F)), (a13.fib_V1, a13.fib_V3, 'ATLAS, follow-up, n = %d' % len(a13))]):
    T = pd.crosstab(s1.astype(int), s0.astype(int)).reindex(index=range(5), columns=range(5), fill_value=0); a_.imshow(T.values, cmap='Blues', origin='lower', vmin=0, vmax=T.values.max() * 1.15, aspect='equal')
    for i in range(5):
        for j in range(5):
            if T.values[i, j]: a_.text(j, i, int(T.values[i, j]), ha='center', va='center', fontsize=8, color='white' if T.values[i, j] > 0.6 * T.values.max() else 'black')
    a_.plot([-0.5, 4.5], [-0.5, 4.5], color='0.5', lw=0.6, ls='--'); a_.set_xticks(range(5)); a_.set_yticks(range(5)); a_.set_xticklabels([f'F{i}' for i in range(5)]); a_.set_yticklabels([f'F{i}' for i in range(5)]); a_.set_xlabel('Stage, first biopsy'); a_.set_ylabel('Stage, later biopsy'); a_.set_title(ttl, loc='center', pad=6)
    for s_ in a_.spines.values(): s_.set_visible(True)
dF, dA = (F.S1 - F.S0), (a13.fib_V3 - a13.fib_V1); xs = np.arange(-2, 3); bw = 0.38
ax[2].bar(xs - bw / 2, [100 * (dF == k).mean() for k in xs], bw, color='#4C72B0', label='GSE193066'); ax[2].bar(xs + bw / 2, [100 * (dA == k).mean() for k in xs], bw, color='#DD8452', label='ATLAS')
ax[2].set_xticks(xs); ax[2].set_xticklabels(['−2', '−1', '0', '+1', '+2']); ax[2].set_xlabel('Change in stage between biopsies'); ax[2].set_ylabel('Patients (%)'); ax[2].set_ylim(0, 75); ax[2].legend(loc='upper left')
lab = ['GSE193066\n(transcriptome)', 'ATLAS, to surgery\n(liver proteome)', 'ATLAS, to follow-up\n(liver proteome)']; xm = [float(v.split()[0]) for v in V2['score at first vs stage at later biopsy'][:3]]; xs_ = [float(v.split()[0]) for v in V2['stage at first vs stage at later biopsy'][:3]]; yy = np.arange(3)[::-1] * 1.0
ax[3].barh(yy + 0.19, xm, 0.36, color='#55A868', label='Composition score, first biopsy'); ax[3].barh(yy - 0.19, xs_, 0.36, color='0.6', label='Stage, first biopsy'); ax[3].set_yticks(yy); ax[3].set_yticklabels(lab); ax[3].set_xlabel('Spearman ρ with stage at the later biopsy'); ax[3].set_xlim(0, 1); ax[3].set_ylim(-0.6, 3.5)
for y_, a_, b_ in zip(yy, xm, xs_): ax[3].text(a_ + 0.02, y_ + 0.19, '%.2f' % a_, va='center', fontsize=7); ax[3].text(b_ + 0.02, y_ - 0.19, '%.2f' % b_, va='center', fontsize=7)
ax[3].legend(loc='upper right', handlelength=1)
for a_, L_ in zip(ax, 'ABCD'): a_.text(-0.28 if L_ != 'D' else -0.62, 1.12, L_, transform=a_.transAxes, fontsize=11, fontweight='bold', va='bottom')
# Methods: Fig_repeated_staging_two_cohorts.png
# 1. Pairs of biopsies of the same patient: 58 untreated pairs of GSE193066 and the patients of ATLAS with an initial and a follow-up biopsy.
# 2. A and B count patients by stage at the first and at the later biopsy; the dashed line marks no change.
# 3. C shows the share of patients by change in stage in each cohort.
# 4. D compares the Spearman correlation with the later stage of a composition score of the first biopsy (transcriptome or liver proteome) and of the first stage.
fig.savefig(f'{OUT}/Fig_repeated_staging_two_cohorts.png', dpi=400, bbox_inches='tight'); plt.close(fig); print('DONE')
