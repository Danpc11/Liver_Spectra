"""59b — Figure of step 59: robustness of the change of slope at F2, NAS by component and the ATLAS proteome.

Usage: python 59b_figure_hinge_robustness.py <outdir of step 59> <outdir>
Output: SuppFig_hinge_robustness.png and .pdf
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy import stats
from ext_fig import plt, matplotlib, AX, finish, WIDTH, VERM, BLUE, GREY, pfmt
B, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True); rd = lambda f: pd.read_csv(f'{B}/{f}')
HR1, HR2, HR3, HR7, HR8, HR9 = rd('Table_HR1_breakpoint_position.csv'), rd('Table_HR2_leave_one_cohort_out.csv'), rd('Table_HR3_hinge_with_age_and_sex.csv'), rd('Table_HR7_NAS_components_slopes.csv'), rd('Table_HR8_ATLAS.csv'), rd('Table_HR9_grades_by_stage_counts.csv')
KEY = ['Activity score', 'NAS (points)', 'Cholangiocyte', 'Macrophage', 'Stellate cell']; short = lambda s: {'NAS (points)': 'NAS', 'Epithelial-mesenchymal transition': 'EMT', 'Inflammatory response': 'Inflammatory\nresponse'}.get(s, s); ci = lambda s: [float(x) for x in s.split(' to ')]
# Methods:
# 1. Scores and hinge model as in step 57 (patients with NAFLD, eight RNA cohorts; score ~ stage + max(stage - k, 0), pooled with a random-effects model).
# 2. A: AIC of the hinge model with the breakpoint at F1, F2 or F3 minus the AIC of the straight line, summed over the cohorts that can fit the three breakpoints.
# 3. B: pooled change of slope at F2 with all cohorts (black, 95 % interval) and leaving each cohort out (grey).
# 4. C: the same coefficient with and without age and sex in the model, in the cohorts that report both.
# 5. D: slope per stage from F0 to F2 of the protein-level scores in the ATLAS liver proteome against the RNA slope of step 57; line: least squares.
# 6. E: grades of each NAS component by stage, three data sets pooled (patients per stage above the bars). F: change of slope at F2 per data set and pooled.
fig = plt.figure(figsize=(WIDTH, 9.7)); P = []
ax = AX(fig, 0.72, 0.7, 2.5, 1.75); P.append((ax, 'A', 1)); col = dict(zip(['F1', 'F2', 'F3'], [matplotlib.cm.viridis(v) for v in (0.15, 0.5, 0.85)])); aic = [c for c in HR1.columns if c.startswith('AIC')][0]
for i, sc in enumerate(KEY):
    for j, k in enumerate(['F1', 'F2', 'F3']): ax.bar(i + (j - 1) * 0.26, HR1[(HR1.score == sc) & (HR1.breakpoint == k)][aic].iloc[0], 0.24, color=col[k], label=f'Change of slope at {k}' if i == 0 else None)
ax.axhline(0, color='k', lw=0.6); ax.set_xticks(range(len(KEY))); ax.set_xticklabels([{'Cholangiocyte': 'Cholangio-\ncyte', 'Macrophage': 'Macro-\nphage'}.get(s, short(s).replace(' ', '\n')) for s in KEY], fontsize=6.5); ax.set_ylabel('AIC minus AIC of a straight line\n(%s cohorts)' % aic.split('(')[1].split(' ')[0]); ax.legend(loc='lower right', handlelength=1.0, fontsize=6.5)
ax = AX(fig, 4.45, 0.7, 1.6, 1.75); P.append((ax, 'B', 1))
for i, sc in enumerate(KEY[::-1]):
    g = HR2[HR2.score == sc]; f = g[g['left out'] == 'none'].iloc[0]; lo, hi = ci(f['95% interval']); l = g[g['left out'] != 'none']; ax.plot([lo, hi], [i, i], color='k', lw=1.2, zorder=2); ax.scatter(l['pooled estimate'], [i + 0.28] * len(l), s=9, color=GREY, zorder=3, lw=0); ax.scatter(f['pooled estimate'], i, s=24, color='k', zorder=4)
    ax.text(1.04, i + 0.12, 'largest %s' % pfmt(l.P.max()), transform=ax.get_yaxis_transform(), va='center', fontsize=6)
ax.axvline(0, color='k', lw=0.6); ax.set_yticks(range(len(KEY))); ax.set_yticklabels([short(s) for s in KEY[::-1]]); ax.set_ylim(-0.6, len(KEY) - 0.3); ax.set_xlabel('Change of slope at F2'); ax.scatter([], [], s=24, color='k', label='All cohorts'); ax.scatter([], [], s=9, color=GREY, label='One cohort left out'); ax.legend(loc='lower left', bbox_to_anchor=(-0.45, 1.0), ncol=2, handletextpad=0.2, columnspacing=0.8)
K8 = KEY + ['Hepatocyte', 'Epithelial-mesenchymal transition', 'Inflammatory response']; ax = AX(fig, 1.25, 3.3, 2.0, 1.9); P.append((ax, 'C', 2))
for i, sc in enumerate(K8[::-1]):
    for lab, dy, c, fc in [('stage only', 0.16, 'k', 'white'), ('with age and sex', -0.16, 'k', 'k')]:
        r = HR3[(HR3.score == sc) & (HR3.model == lab)].iloc[0]; lo, hi = ci(r['95% interval']); ax.plot([lo, hi], [i + dy, i + dy], color=c, lw=0.9, zorder=2); ax.scatter(r['pooled estimate'], i + dy, s=18, facecolor=fc, edgecolor=c, lw=0.8, zorder=3)
    a, b = HR3[(HR3.score == sc) & (HR3.model == 'stage only')].P.iloc[0], HR3[(HR3.score == sc) & (HR3.model == 'with age and sex')].P.iloc[0]; ax.text(1.04, i, '%s; %s' % (pfmt(a), pfmt(b)), transform=ax.get_yaxis_transform(), va='center', fontsize=6)
ax.axvline(0, color='k', lw=0.6); ax.set_yticks(range(len(K8))); ax.set_yticklabels([short(s).replace('\n', ' ') for s in K8[::-1]]); ax.set_ylim(-0.6, len(K8) - 0.4); ax.set_xlabel('Change of slope at F2 (%d cohorts)' % HR3.cohorts.iloc[0]); ax.scatter([], [], s=18, facecolor='white', edgecolor='k', lw=0.8, label='Stage only'); ax.scatter([], [], s=18, color='k', label='With age and sex'); ax.legend(loc='lower left', bbox_to_anchor=(-0.55, 1.0), ncol=2, handletextpad=0.2, columnspacing=0.8)
ax = AX(fig, 5.1, 3.3, 1.9, 1.9); P.append((ax, 'D', 2)); xc, yc = 'early slope per stage, RNA (8 cohorts, step 57)', 'early slope per stage, protein'; d = HR8[HR8['score (protein level)'] != 'NAS (points)'].dropna(subset=[xc]); x, y = d[xc].values, d[yc].values; rho, p = stats.spearmanr(x, y); b = np.polyfit(x, y, 1); xx = np.array([x.min() - 0.03, x.max() + 0.03])
ax.axhline(0, color='k', lw=0.5); ax.axvline(0, color='k', lw=0.5); ax.plot(xx, np.polyval(b, xx), color='k', lw=1.2); ax.scatter(x, y, s=20, color=BLUE, lw=0, zorder=3); OFF = {'Stellate cell': (-5, 0), 'Cholangiocyte': (-5, 0), 'Epithelial-mesenchymal transition': (-5, -1), 'Hepatocyte': (5, -1), 'Activity score': (-5, 6)}
for _, r in d.iterrows():
    if r.iloc[0] in OFF: o = OFF[r.iloc[0]]; ax.annotate(short(r.iloc[0]).replace('\n', ' '), (r[xc], r[yc]), xytext=o, textcoords='offset points', fontsize=6, ha='left' if o[0] > 0 else 'right', va='center')
ax.set_xlabel('RNA: slope per stage, F0 to F2 (SD)'); ax.set_ylabel('Protein, ATLAS: slope per stage,\nF0 to F2 (SD)'); ax.set_title('%d scores; rho = %.2f, %s' % (len(d), rho, pfmt(p)))
COMP = ['Steatosis', 'Lobular inflammation', 'Ballooning']; gc = [matplotlib.cm.Greys(v) for v in (0.15, 0.4, 0.65, 0.9)]; XS = [0.72, 2.42, 4.12, 5.82]
for j, c in enumerate(COMP):
    ax = AX(fig, XS[j], 6.05, 1.2, 1.2); P.append((ax, 'E', 3)) if j == 0 else None; t = HR9[HR9.component == c].groupby(['stage', 'grade']).patients.sum().unstack(fill_value=0); n = t.sum(axis=1); f = t.div(n, axis=0) * 100; bot = np.zeros(len(f))
    for g_ in f.columns: ax.bar(range(len(f)), f[g_].values, bottom=bot, color=gc[int(g_)], width=0.8, label=f'Grade {int(g_)}' if j == 0 else None); bot += f[g_].values
    for i, n_ in enumerate(n): ax.text(i, 101, str(int(n_)), ha='center', va='bottom', fontsize=6)
    ax.set_xticks(range(len(f))); ax.set_xticklabels(f.index); ax.set_ylim(0, 100); ax.set_yticks([0, 50, 100]); ax.set_title(c, pad=10); ax.set_ylabel('Patients (%)' if j == 0 else '')
    if j == 0: h_, l_ = ax.get_legend_handles_labels()
axl = AX(fig, 5.82, 6.05, 1.2, 1.2); axl.axis('off'); axl.legend(h_, l_, loc='center left', handlelength=1.0, title='Histological grade', title_fontsize=7, alignment='left')
q0, q1 = 'change of slope at F2 (late minus early)', 'change of slope at F2 (late minus early), with age and sex'
for j, c in enumerate(COMP + ['NAS (points)']):
    ax = AX(fig, XS[j], 8.1, 1.2, 0.85); P.append((ax, 'F', 4)) if j == 0 else None; g = HR7[(HR7.score == c) & (HR7.quantity == q0)].reset_index(drop=True); yy = np.arange(len(g))[::-1]
    for y_, (_, r) in zip(yy, g.iterrows()):
        pooled = r['data set'].startswith('pooled'); lo, hi = ci(r['95% interval']); ax.plot([lo, hi], [y_, y_], color='k', lw=1.3 if pooled else 0.9); ax.scatter(r.estimate, y_, s=26 if pooled else 16, marker='D' if pooled else 'o', color=VERM if pooled else 'k', zorder=3)
    ax.axvline(0, color='k', lw=0.6); ax.set_yticks(yy); ax.set_yticklabels([s.replace(' (clinical table)', '').replace('pooled (3 data sets)', 'Pooled') for s in g['data set']] if j == 0 else []); ax.set_ylim(-0.6, len(g) - 0.4); pr = g[g['data set'].str.startswith('pooled')].iloc[0]; ax.set_title('%s\npooled %+.2f, %s' % (short(c), pr.estimate, pfmt(pr.P))); ax.set_xlabel('Change of slope at F2\n(%s per stage)' % ('points' if c.startswith('NAS') else 'grades'))
finish(fig, 'SuppFig_hinge_robustness', P, OUT); print('DONE')
