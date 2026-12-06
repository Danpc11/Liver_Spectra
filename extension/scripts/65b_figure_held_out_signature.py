"""65b — Figure of step 65: the activity score by fibrosis stage when its genes are selected without the cohort shown.

Usage: python 65b_figure_held_out_signature.py <results dir of step 65> <outdir>
Output: SuppFig_held_out_signature.pdf and .png
"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6, 'pdf.fonttype': 42, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
P = pd.read_csv(f'{R}/Table_CC4_held_out_scores_per_patient.csv', index_col=0); P = P[P.design == 'leave one cohort out']; T = pd.read_csv(f'{R}/Table_CC3_held_out_signature.csv'); T = T[T.design == 'leave one cohort out'].set_index('cohort left out')
S = pd.read_csv(f'{R}/Table_CC3b_held_out_signature_pooled.csv'); S = S[(S.design == 'leave one cohort out') & (S.quantity == 'change of slope at F2')].set_index('score'); H = pd.read_csv(f'{R}/Table_CC2_hinge_by_cohort_set.csv'); H = H[H.score == 'Activity score']
CO = list(T.index); BLUE, ORANGE, GREY = '#0072B2', '#D55E00', '#7F7F7F'; rng = np.random.default_rng(1)
fig = plt.figure(figsize=(7.2, 6.3)); gs = fig.add_gridspec(2, 4, left=0.07, right=0.985, top=0.965, bottom=0.40, hspace=0.50, wspace=0.42)
for i, c in enumerate(CO):
    ax = fig.add_subplot(gs[i // 4, i % 4]); d = P[P.cohort == c]; x = d.stage.values; y = d['held-out activity score'].values
    ax.scatter(x + rng.uniform(-0.16, 0.16, len(x)), y, s=5, color=GREY, alpha=0.55, linewidths=0, zorder=2)
    m = d.groupby('stage')['held-out activity score'].mean(); n = d.groupby('stage').size(); m = m[n >= 3]; ax.plot(m.index, m.values, '-o', color='k', ms=2.8, lw=0.9, zorder=3)
    b = T.loc[c, 'change of slope at F2, held-out']
    if np.isfinite(b):
        X = np.column_stack([np.ones(len(x)), x, np.maximum(x - 2, 0)]); co = np.linalg.lstsq(X, y, rcond=None)[0]; xs = np.linspace(x.min(), x.max(), 50); ax.plot(xs, co[0] + co[1] * xs + co[2] * np.maximum(xs - 2, 0), color=ORANGE, lw=1.2, zorder=4)
        se = T.loc[c, 'change of slope at F2, held-out, SE']; from scipy import stats; pv = 2 * stats.t.sf(abs(b / se), len(x) - 3); txt = 'change at F2 %.2f\nP = %.2g' % (b, pv)
    else: txt = 'fewer than 5 patients\nbelow F2'
    ax.set_ylim(-3.2, 4.6); ax.text(0.03, 0.99, f'{c}, n = {len(d)}\n{T.loc[c, "genes selected"]} genes\n{txt}', transform=ax.transAxes, va='top', ha='left', fontsize=5.8, linespacing=1.25)
    ax.set_xticks(range(5)); ax.set_xticklabels([f'F{k}' for k in range(5)]); ax.set_xlim(-0.5, 4.5); ax.set_xlabel('Fibrosis stage', labelpad=1.5)
    if i % 4 == 0: ax.set_ylabel('Held-out activity score (SD)')
    ax.axvline(2, color=GREY, lw=0.5, ls=':', zorder=1)
    if i == 0: ax.text(-0.30, 1.0, 'A', transform=ax.transAxes, fontsize=10, fontweight='bold')
# B: forest of the change of slope per cohort, held-out and in-sample
ax = fig.add_axes([0.125, 0.09, 0.24, 0.20]); el = [c for c in CO if np.isfinite(T.loc[c, 'change of slope at F2, held-out'])]; yy = np.arange(len(el) + 1)[::-1]
for nm, col, off in [('held-out', BLUE, 0.16), ('in-sample', GREY, -0.16)]:
    b = T.loc[el, f'change of slope at F2, {nm}'].values; se = T.loc[el, f'change of slope at F2, {nm}, SE'].values; ax.errorbar(b, yy[:-1] + off, xerr=1.96 * se, fmt='o', color=col, ms=3, lw=0.8, capsize=0)
    lo, hi = [float(v) for v in S.loc[nm, '95% interval'].split(' to ')]; ax.errorbar([S.loc[nm, 'pooled estimate']], [yy[-1] + off], xerr=[[S.loc[nm, 'pooled estimate'] - lo], [hi - S.loc[nm, 'pooled estimate']]], fmt='D', color=col, ms=4, lw=1.1, capsize=0, label='genes selected without the cohort' if nm == 'held-out' else 'genes selected in the eight cohorts')
    ax.text(1.02, yy[-1] + 2.2 * off, '%.2f, P = %.2g' % (S.loc[nm, 'pooled estimate'], S.loc[nm, 'P']), color='k' if nm == 'held-out' else '#555555', fontsize=5.8, va='center', transform=ax.get_yaxis_transform())
ax.axvline(0, color='k', lw=0.5); ax.set_yticks(yy); ax.set_yticklabels(el + ['Pooled']); ax.set_xlabel('Change of slope at F2 (SD per stage)', labelpad=1.5); ax.set_xlim(-2.1, 1.3); ax.legend(frameon=False, fontsize=5.8, loc='lower left', bbox_to_anchor=(-0.45, 1.03), ncol=1, handletextpad=0.3, borderaxespad=0)
ax.text(-0.50, 1.30, 'B', transform=ax.transAxes, fontsize=10, fontweight='bold')
# C: change of slope of the activity score by cohort set
ax = fig.add_axes([0.70, 0.09, 0.17, 0.20]); lab = {'eight cohorts': 'Eight cohorts', 'without the two cohorts sampled at treatment of HCC': 'Without the two cohorts sampled\nat treatment of HCC', 'without the three cohorts of Fujiwara et al.': 'Without the three cohorts\nof Fujiwara et al.'}; k = 0; yt, yl = [], []
for cs in lab:
    for gl, col in [('activity genes of the eight cohorts', GREY), ('activity genes selected in this set', BLUE)]:
        r = H[(H['cohort set'] == cs) & (H['activity genes'] == gl)]
        if len(r) == 0: continue
        r = r.iloc[0]; lo, hi = [float(v) for v in r['change of slope at F2, 95% interval'].split(' to ')]; y0 = -k; ax.errorbar([r['change of slope at F2']], [y0], xerr=[[r['change of slope at F2'] - lo], [hi - r['change of slope at F2']]], fmt='D', color=col, ms=3.6, lw=1.0)
        ax.text(1.02, y0, '%.2f, P = %.1g' % (r['change of slope at F2'], r['change of slope at F2, P']), color='k', fontsize=5.8, va='center', transform=ax.get_yaxis_transform()); yt.append(y0); yl.append(lab[cs] if not gl.endswith('this set') else 'same, genes selected again'); k += 1
ax.axvline(0, color='k', lw=0.5); ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=5.8); ax.set_xlim(-1.5, 0.3); ax.set_ylim(-k + 0.4, 0.6); ax.set_xlabel('Change of slope at F2,\nactivity score (SD per stage)', labelpad=1.5)
ax.text(-1.05, 1.30, 'C', transform=ax.transAxes, fontsize=10, fontweight='bold')
fig.savefig(f'{OUT}/SuppFig_held_out_signature.pdf'); fig.savefig(f'{OUT}/SuppFig_held_out_signature.png', dpi=300); print('saved')
