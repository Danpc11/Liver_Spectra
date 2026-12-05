"""61 — Quality of the analyses: one supplementary figure from tables of earlier steps.

    A  P values of the meta-analysis of the primary model (two-sided, from z), four effects: a flat histogram away from zero
       shows a calibrated test; the excess near zero is the signal.
    B  Agreement between cohorts: Spearman correlation of the per-gene effects (log fold change over its standard error) between
       every pair of the eight cohorts; below the diagonal the stage effect (not adjusted), above it the NAS effect (adjusted).
    C  Correlation between the six composition scores, mean of the within-cohort correlations (patients with NAFLD).
    D  Leave one cohort out (step 40): in how many of the eight rounds each robust gene keeps the robust label.
    E  Heterogeneity between cohorts (I2) of the robust genes.
    F  Permutation nulls (step 50): robust genes when NAS is permuted, against the observed count; one point per draw.

Usage: python 61_quality_figure.py <primary Table_D1> <intermediate/primary_per_cohort.pkl> <Table_R5_per_gene_stability.csv.gz> <outdir of step 50> <Table_HR0 of step 59> <outdir>
Output: SuppFig_quality.png and .pdf, Table_QC1_between_cohort_correlation.csv, Table_QC2_composition_score_correlation.csv
"""
import os, sys, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from ext_fig import plt, matplotlib, AX, finish, WIDTH, VERM, BLUE, GREY
D1, PERF, R5F, B50, HR0, OUT = sys.argv[1:7]; os.makedirs(OUT, exist_ok=True); G = pd.read_csv(D1, index_col=0); PER = pickle.load(open(PERF, 'rb')); R5 = pd.read_csv(R5F, index_col=0); H = pd.read_csv(HR0, index_col=0); co = list(PER)
# Methods:
# 1. A: two-sided P of the random-effects z of each gene in the primary model (eight cohorts); dotted line: the height of a uniform distribution.
# 2. B: for each pair of cohorts, Spearman correlation over genes of log fold change / standard error; lower triangle stage (not adjusted), upper triangle NAS (composition-adjusted).
# 3. C: Pearson correlation between marker scores within each cohort, averaged over the eight cohorts.
# 4. D, E: robust genes of the composition component (stage, not adjusted) and of the activity component (NAS, adjusted); rounds of leave-one-cohort-out in which the gene stays robust, and I2.
# 5. F: robust genes in each draw of the three permutation nulls of step 50, and the observed number.
fig = plt.figure(figsize=(WIDTH, 8.9)); P = []
for j, (k, lab, c) in enumerate([('U_fib', 'Stage', VERM), ('A_fib', 'Stage, adjusted', '#EBAF80'), ('U_nas', 'NAS', BLUE), ('A_nas', 'NAS, adjusted', '#80B8D9')]):
    ax = AX(fig, 0.72 + j * 1.66, 0.7, 1.2, 1.3); P.append((ax, 'A', 1)) if j == 0 else None; p = 2 * stats.norm.sf(np.abs(G[k + '_z'].dropna())); ax.hist(p, bins=25, range=(0, 1), color=c, lw=0); ax.axhline(len(p) / 25, color='k', lw=0.7, ls=':'); ax.set_title('%s\n%s genes' % (lab, f'{len(p):,}')); ax.set_xlabel('P'); ax.set_xticks([0, 0.5, 1]); ax.set_ylabel('Genes' if j == 0 else '')
Zs = {k: pd.DataFrame({a: PER[a][k + '_lfc'] / PER[a][k + '_se'] for a in co}).dropna() for k in ('U_fib', 'A_nas')}; Cs = {k: v.corr(method='spearman') for k, v in Zs.items()}; n = len(co); Mx = np.full((n, n), np.nan)
for i in range(n):
    for j in range(n):
        if i > j: Mx[i, j] = Cs['U_fib'].values[i, j]
        if i < j: Mx[i, j] = Cs['A_nas'].values[i, j]
ax = AX(fig, 1.45, 3.35, 2.3, 2.3); P.append((ax, 'B', 2)); lo = np.where(np.tril(np.ones((n, n)), -1) > 0, Mx, np.nan); up = np.where(np.triu(np.ones((n, n)), 1) > 0, Mx, np.nan); ax.imshow(lo, cmap='Oranges', vmin=0, vmax=0.9); ax.imshow(up, cmap='Blues', vmin=0, vmax=0.9)
for i in range(n):
    for j in range(n):
        if i != j: ax.text(j, i, '%.2f' % Mx[i, j], ha='center', va='center', fontsize=5.6, color='white' if Mx[i, j] > 0.55 else 'k')
ax.set_xticks(range(n)); ax.set_xticklabels(co, rotation=90, fontsize=6); ax.xaxis.tick_top(); ax.set_yticks(range(n)); ax.set_yticklabels(co, fontsize=6); ax.tick_params(length=0); ax.set_xlabel('Below the diagonal: stage effect (%s genes). Above: NAS effect, adjusted' % f'{len(Zs["U_fib"]):,}', fontsize=6.5)
for sp in ax.spines.values(): sp.set_visible(False)
pd.concat([Cs['U_fib'].assign(effect='stage, not adjusted'), Cs['A_nas'].assign(effect='NAS, composition-adjusted')]).round(3).to_csv(f'{OUT}/Table_QC1_between_cohort_correlation.csv')
ct = ['Hepatocyte', 'Stellate cell', 'Cholangiocyte', 'Macrophage', 'Lymphocyte', 'Endothelium']; R = sum(H[H.cohort == a][ct].corr().values for a in H.cohort.unique()) / H.cohort.nunique(); pd.DataFrame(R, index=ct, columns=ct).round(3).to_csv(f'{OUT}/Table_QC2_composition_score_correlation.csv')
ax = AX(fig, 4.95, 3.75, 1.7, 1.7); P.append((ax, 'C', 2)); cax = AX(fig, 6.75, 4.1, 0.07, 1.0); cax.set_label('cb'); im = ax.imshow(R, cmap='RdBu_r', vmin=-1, vmax=1)
for i in range(6):
    for j in range(6):
        if i != j: ax.text(j, i, '%.2f' % R[i, j], ha='center', va='center', fontsize=5.8, color='white' if abs(R[i, j]) > 0.6 else 'k')
ax.set_xticks(range(6)); ax.set_xticklabels(ct, rotation=90, fontsize=6.3); ax.xaxis.tick_top(); ax.set_yticks(range(6)); ax.set_yticklabels(ct, fontsize=6.3); ax.tick_params(length=0); cb = plt.colorbar(im, cax=cax); cb.set_ticks([-1, 0, 1]); cb.ax.tick_params(labelsize=6); cb.outline.set_visible(False)
for sp in ax.spines.values(): sp.set_visible(False)
SETS = [('U_fib', 'Composition genes', VERM), ('A_nas', 'Activity genes', BLUE)]; ax = AX(fig, 0.72, 6.75, 1.7, 1.55); P.append((ax, 'D', 3))
for o, (k, lab, c) in zip((-0.2, 0.2), SETS): v = R5[R5.axis == k].leave_one_out_rounds_robust.value_counts(normalize=True).reindex(range(9), fill_value=0) * 100; ax.bar(np.arange(9) + o, v.values, width=0.38, color=c, label='%s (%s)' % (lab, f'{int((R5.axis == k).sum()):,}'))
ax.set_xticks(range(9)); ax.set_xlabel('Rounds (of 8) in which\nthe gene stays robust'); ax.set_ylabel('Robust genes (%)'); ax.legend(loc='lower left', bbox_to_anchor=(-0.1, 1.0), handlelength=1.0)
ax = AX(fig, 3.2, 6.75, 1.6, 1.55); P.append((ax, 'E', 3))
for k, lab, c in SETS: v = np.sort(R5[R5.axis == k].I2.dropna().values); ax.plot(v, np.arange(1, len(v) + 1) / len(v) * 100, color=c, lw=1.4, label='%s, median %.2f' % (lab.split(' ')[0], np.median(v)))
ax.set_xlabel('Heterogeneity between cohorts (I2)'); ax.set_ylabel('Robust genes (cumulative %)'); ax.set_xlim(0, 1); ax.set_ylim(0, 100); ax.legend(loc='lower left', bbox_to_anchor=(-0.1, 1.0), handlelength=1.0)
ax = AX(fig, 5.65, 6.75, 1.35, 1.55); P.append((ax, 'F', 3)); rng = np.random.default_rng(3); NUL = [('Table_RV5_permutation_null_pydeseq2.csv', 'Within\nstage'), ('Table_RV6_permutation_null_covariate_preserving.csv', 'Residual'), ('Table_RV8_permutation_null_strata.csv', 'Strata')]; obs = None
for i, (f_, lab) in enumerate(NUL):
    t = pd.read_csv(f'{B50}/{f_}'); obs = int(t['robust genes'].iloc[0]); v = t['robust genes'].iloc[1:].values; ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=10, color=GREY, lw=0, zorder=3); ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color='k', lw=1.5); ax.text(i, -0.2, 'n = %d' % len(v), transform=ax.get_xaxis_transform(), ha='center', va='top', fontsize=6)
ax.axhline(obs, color=BLUE, lw=1.2); ax.text(2.4, obs * 0.8, 'observed, %d' % obs, color=BLUE, fontsize=6.5, ha='right', va='top'); ax.set_yscale('symlog', linthresh=10); ax.set_ylim(-1, 1500); ax.set_yticks([0, 10, 100, 1000]); ax.set_yticklabels(['0', '10', '100', '1,000']); ax.set_xticks(range(3)); ax.set_xticklabels([l for _, l in NUL], fontsize=6.3); ax.set_xlim(-0.5, 2.5); ax.set_ylabel('Robust genes with NAS permuted')
finish(fig, 'SuppFig_quality', P, OUT); print('between-cohort rho, stage: median %.2f; NAS adjusted: median %.2f' % (np.nanmedian(lo), np.nanmedian(up))); print('DONE')
