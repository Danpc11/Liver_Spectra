"""58 — Main figures of the manuscript, in the style of the figures of the main pipeline (scripts/16).

Fig. 1  Two separable components.        A reserved for a schematic of the design; B NAS by stage (the clinical observation); C what was
                                          analysed; D, E stage and NAS effect per gene before and after the cell-type scores; F robust genes;
                                          G effect left per cohort, with controls; H effect left with fractions estimated
                                          from an independent single-nucleus atlas (step 63) in place of the cell-type scores.
Fig. 2  Two phases along fibrosis stage. A composition markers; B inflammatory programmes; C activity, EMT and fatty acid metabolism;
                                          D change of slope at F2 for the 15 scores.
Fig. 3  Biology of the two phases.       Drawn by 62b_figure_biology.py from the tables of step 62.
Fig. 4  The same contrast in other layers. A effect left with its interval; B, C liver proteome per protein; D agreement with RNA;
                                          E methylation scores per individual.
Fig. 5  What reverts.                     A reserved for a schematic of the intervention cohort; B, C activity and remodelling scores per
                                          patient before and after; D change in histological units; E per gene, change after surgery against
                                          the activity effect.
Fig. 6  Where the drugs act.              A programmes on which the drugs act, by phase and reversal (step 62); B a curated list of drugs
                                          for MASH (step 60), target by target; C activity candidates and their lines of evidence.
Supplement (blocks 4 and 7 of the optional argument):
SuppFig_activity_programme                A Hallmark sets across layers; B regulons across layers; C co-expression modules.
SuppFig_additional_panels                 A features associated by layer; B effect left by range of stages; C serum proteins with
                                          semaglutide; D drug targets on the two components; E drug targets per gene.
Panels reserved for schematics (Figs 1A, 3D, 5A) are drawn as a dashed frame with a note; LS_SCHEMATIC=blank leaves them empty.
Layout: 183 mm wide, at most 247 mm tall; panels are placed in inches (left edges and tops aligned), letters of the left column share
one x, and finish() prints an audit of text that leaves the page, overlaps other text or enters another panel.
Every panel is drawn from a table of the extension; nothing is recomputed here except the counts of panel 1B.

Usage: python 58_main_figures.py <repo_root> <geo_dir> <geo_series.pkl> <extension dir> <outdir> [blocks, e.g. 1,2,3; 1, 2 = Figs 1, 2; 3 = Fig. 4; 4 = SuppFig_activity_programme; 5 = Fig. 5; 6 = Fig. 6; 7 = SuppFig_additional_panels] [results of this run, default <extension dir>/results/rerun] [primary results of this run, default <extension dir>/results/primary]
       The launcher passes the two result folders of the run, so the figures are drawn from the tables just computed; the only archived
       table read is results/block12/Table_Q2 (ATLAS scores per patient, block 12).
Output: Fig1, Fig2, Fig4, Fig5, Fig6 (Fig3 comes from step 62b), SuppFig_activity_programme, SuppFig_additional_panels (png and pdf), Table_F1b_biopsies_per_dataset_and_stage.csv
"""
import os, re, sys, warnings
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
warnings.filterwarnings('ignore')
EXT, OUT = sys.argv[4], sys.argv[5]; WHICH = [int(x) for x in sys.argv[6].split(',')] if len(sys.argv) > 6 else [1, 2, 3, 4, 5, 6, 7]; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(7); RR = sys.argv[7] if len(sys.argv) > 7 else f'{EXT}/results/rerun'; RP = sys.argv[8] if len(sys.argv) > 8 else f'{EXT}/results/primary'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 7.5, 'axes.titlesize': 7.5, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.direction': 'out', 'ytick.direction': 'out', 'axes.linewidth': 0.8, 'legend.frameon': False, 'savefig.dpi': 400, 'pdf.fonttype': 42})
WIDTH = 7.2   # inches: 183 mm, a full page width; no figure is taller than 9.7 in (247 mm)
VERM, BLUE, ORANGE, GREEN, PINK, SKY, GREY = '#D55E00', '#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9', '#8c8c8c'; ST = ['No NAFLD', 'F0', 'F1', 'F2', 'F3', 'F4']; SC = dict(zip(ST, ['#bdbdbd'] + [matplotlib.cm.viridis(v) for v in (0.12, 0.32, 0.52, 0.72, 0.92)]))
from matplotlib.text import Text


def AX(fig, x, y, w, h):
    """Axes placed in inches from the top-left corner of the figure, so that left edges and tops of panels are aligned by construction."""
    W, H = fig.get_size_inches(); return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def reserve(fig, x, y, w, h, note):
    """A panel left empty for a schematic drawn outside this script (dashed frame and a note of what it should show).
    With the environment variable LS_SCHEMATIC=blank the frame and the note are not drawn, for the final export."""
    ax = AX(fig, x, y, w, h); ax.set_xticks([]); ax.set_yticks([]); blank = os.environ.get('LS_SCHEMATIC') == 'blank'
    for sp in ax.spines.values(): sp.set_visible(not blank); sp.set_linestyle((0, (4, 3))); sp.set_color('#9a9a9a'); sp.set_linewidth(0.8)
    if not blank: ax.text(0.5, 0.5, 'Schematic (reserved)\n' + note, transform=ax.transAxes, ha='center', va='center', fontsize=7, color='#8a8a8a', style='italic', linespacing=1.5)
    return ax


def finish(fig, name, panels):
    """Panel letters, layout audit and saving. panels: (axes or list of axes, letter, row key). Letters of the left column share one x;
    letters of a row share one y (above the tallest panel of the row). The audit lists text that leaves the page, text that overlaps
    other text and text that enters another panel. Tick labels outside the axis range are not drawn and are skipped; two diagonal labels
    are skipped too, because their bounding boxes overlap when the glyphs do not (checked by eye)."""
    fig.canvas.draw(); r = fig.canvas.get_renderer(); W, H = fig.get_size_inches(); inv = fig.transFigure.inverted(); box = {}
    for axs, lab, row in panels:
        axs = axs if isinstance(axs, (list, tuple)) else [axs]; bb = [a.get_tightbbox(r) for a in axs]; box[lab] = (inv.transform((min(b.x0 for b in bb), max(b.y1 for b in bb))), row)
    rowy = {}
    for lab, ((x, y), row) in box.items(): rowy[row] = max(rowy.get(row, 0), y)
    hidden = {id(l) for a in fig.axes for axis in (a.xaxis, a.yaxis) for t in axis.get_major_ticks() + axis.get_minor_ticks() if not (min(axis.get_view_interval()) - 1e-9 <= t.get_loc() <= max(axis.get_view_interval()) + 1e-9) for l in (t.label1, t.label2)}
    colx = {}
    for axs, lab, row in panels:
        k = round((axs[0] if isinstance(axs, (list, tuple)) else axs).get_position().x0, 2); colx[k] = min(colx.get(k, 1), box[lab][0][0]); box[lab] = (box[lab][0], row, k)
    for lab, ((x, y), row, k) in box.items(): fig.text(0.06 / W if colx[k] < 1.3 / W else colx[k], rowy[row] + 0.04 / H, lab, fontsize=11, fontweight='bold', va='bottom', ha='left')
    fig.canvas.draw(); ext = [(t, t.get_window_extent(r)) for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip() and id(t) not in hidden]; fb = fig.bbox; cl_ = lambda t: t.get_text()[:24].replace(chr(10), ' ')
    out = [cl_(t) for t, e in ext if e.x0 < fb.x0 - 1 or e.x1 > fb.x1 + 1 or e.y0 < fb.y0 - 1 or e.y1 > fb.y1 + 1]; hit = lambda a_, b_: min(a_.x1, b_.x1) - max(a_.x0, b_.x0) > 1.5 and min(a_.y1, b_.y1) - max(a_.y0, b_.y0) > 1.5
    ov = [(cl_(ext[i][0]), cl_(ext[j][0])) for i in range(len(ext)) for j in range(i + 1, len(ext)) if hit(ext[i][1], ext[j][1]) and not (ext[i][0].get_rotation() % 90 and ext[j][0].get_rotation() % 90)]
    into = sorted({cl_(t) for t, e in ext for a in fig.axes if t.axes is not None and t.axes is not a and a.get_label() != 'cb' and t.axes.get_label() != 'cb' and hit(e, a.get_window_extent(r))})
    print('%s | %.1f x %.1f in | off the page: %s | text on text: %s | text inside another panel: %s' % (name, W, H, out[:6] or 'none', ov[:8] or 'none', into[:6] or 'none'), flush=True)
    fig.savefig(f'{OUT}/{name}.png'); fig.savefig(f'{OUT}/{name}.pdf'); plt.close(fig)


sig2 = lambda p: ('%.*f' % (1 - int(np.floor(np.log10(p))), p)) if p >= 1e-4 else (lambda m, e: '%s × 10$^{%d}$' % (m, int(e)))(*('%.0e' % p).split('e'))  # two significant digits; powers of ten below 1e-4 (Fig. 2D)
pfmt = lambda p: ('P = %.2g' % p) if p >= 1e-4 else ('P = %.0e' % p).replace('e-0', 'e-')


def hexpanel(ax, x, y, col, xl, yl, note):
    k = np.isfinite(x) & np.isfinite(y); x, y = x[k], y[k]; lim = np.ceil(max(np.abs(x).max(), np.abs(y).max())) + 0.5; ax.hexbin(x, y, gridsize=46, extent=(-lim, lim, -lim, lim), bins='log', cmap='Greys', mincnt=1, linewidths=0, rasterized=True)
    ax.plot([-lim, lim], [-lim, lim], color=GREY, lw=0.8, ls=':'); b = np.polyfit(x, y, 1); ax.plot([-lim, lim], np.polyval(b, [-lim, lim]), color=col, lw=1.3); ax.axhline(0, color='k', lw=0.4); ax.axvline(0, color='k', lw=0.4)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect('equal'); ax.set_xlabel(xl); ax.set_ylabel(yl); ax.set_title(f'slope {b[0]:.2f}' + (f'\n{note}' if note else ''), loc='left', fontsize=7)


def strip(ax, groups, labels, ylabel='Effect left (adjusted / unadjusted)'):
    for i, (vs, vn) in enumerate(groups):
        for v, c, off in [(vs, VERM, -0.17), (vn, BLUE, 0.17)]:
            v = np.asarray(v, float); ax.scatter(i + off + rng.uniform(-0.07, 0.07, len(v)), v, s=9, color=c, alpha=0.75, lw=0, zorder=3); ax.plot([i + off - 0.13, i + off + 0.13], [np.median(v)] * 2, color='k', lw=1.5, zorder=4)
    ax.axhline(1, color=GREY, lw=0.8, ls=':'); ax.axhline(0, color='k', lw=0.4); ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels); ax.set_ylabel(ylabel); ax.set_ylim(-0.05, 1.15)
    ax.scatter([], [], s=12, color=VERM, label='Stage'); ax.scatter([], [], s=12, color=BLUE, label='NAS'); ax.legend(ncol=2, loc='lower left', bbox_to_anchor=(0.0, 1.0), handletextpad=0.2, columnspacing=1.0)


def trajectory(ax, ST3, PO, sc, ylabel, title=None, unit='SD'):
    for acc in ST3.cohort.unique():
        g = ST3[(ST3.cohort == acc) & (ST3.score == sc) & ST3.quantity.str.match(r'^F\d minus F0$')]
        if len(g): ax.plot([0] + [int(q[1]) for q in g.quantity], [0] + list(g.estimate), color='#b8b8b8', lw=0.6, marker='o', ms=1.5, zorder=1)
    p = PO[(PO.score == sc) & PO.quantity.str.match(r'^F\d minus F0$')]; lo = p['95% interval'].str.extract(r'^(-?[\d.]+) to (-?[\d.]+)$').astype(float); xs = [int(q[1]) for q in p.quantity]
    ax.errorbar([0] + xs, [0] + list(p['pooled estimate']), yerr=[[0] + list(p['pooled estimate'].values - lo[0].values), [0] + list(lo[1].values - p['pooled estimate'].values)], color='k', lw=1.3, marker='o', ms=3, capsize=1.8, zorder=3)
    y0, y1 = ax.get_ylim(); ax.set_ylim(y0 - 0.16 * (y1 - y0), y1)
    for x_, n_ in zip(xs, p.cohorts): ax.text(x_, y0 - 0.13 * (y1 - y0), str(n_), ha='center', va='bottom', fontsize=6, color='#555555')
    ax.axhline(0, color='k', lw=0.4); ax.set_xticks(range(5)); ax.set_xticklabels([f'F{s}' for s in range(5)]); ax.set_ylabel(ylabel); ax.set_title(title or sc, loc='left', fontsize=7.5)


# =====================================================================================================================
if 1 in WHICH:
    from ext_common import COHORTS, design_covariates
    rows = []
    for acc in COHORTS:
        L, Z, md, cov = design_covariates(acc); c = md.fib.value_counts(); rows.append({'layer': 'RNA', 'dataset': acc, **{ST[int(k)]: int(v) for k, v in c.items()}})
    q2 = pd.read_csv(f'{EXT}/results/block12/Table_Q2_liver_proteome_Boel_scores_per_patient.csv'); c = q2['fib'].dropna().astype(int).value_counts(); rows.append({'layer': 'Protein', 'dataset': 'ATLAS proteome', **{f'F{int(k)}': int(v) for k, v in c.items()}})
    rows.append({'layer': 'H3K27ac', 'dataset': 'GSE267119', 'F0': 71, 'F1': 15, 'F2': 9, 'F3': 4}); rows.append({'layer': 'Methylation', 'dataset': 'GSE180474', 'F0': 210, 'F3': 55 + 36, 'F4': 24})
    A = pd.DataFrame(rows).reindex(columns=['layer', 'dataset'] + ST).fillna(0); A[ST] = A[ST].astype(int); A['n'] = A[ST].sum(1); A.to_csv(f'{OUT}/Table_F1b_biopsies_per_dataset_and_stage.csv', index=False)
    D1 = pd.read_csv(f'{RP}/b21/Table_D1_two_axes_meta_per_gene.csv', index_col=0); SC1 = pd.read_csv(f'{RR}/b56/Table_SC1_specificity_RNA_per_cohort.csv'); SC3 = pd.read_csv(f'{RR}/b56/Table_SC3_RNA_attenuation_by_fibrosis_range_per_cohort.csv'); ST3 = pd.read_csv(f'{RR}/b57/Table_ST3_per_cohort.csv'); PO = pd.read_csv(f'{RR}/b57/Table_ST1_difference_from_F0_by_stage.csv'); ST2 = pd.read_csv(f'{RR}/b57/Table_ST2_slopes_early_and_late.csv')
    # Methods:
    # 1. Panel A is reserved for a schematic of the design. Panel B: NAFLD Activity Score (NAS) by fibrosis stage, as cross-sectional difference from F0; grey lines are cohorts (stages with 3 patients or more), black is the random-effects pooled difference with its 95 % interval, and the number under each point is the number of cohorts.
    # 2. Panel C counts the biopsies with a fibrosis stage in each dataset (methylome: stages 3 and 3-4 shown as F3).
    # 3. Panels D and E plot, per gene, the random-effects meta-analysis z of eight cohorts for the stage effect and the NAS effect, without and with six cell-type marker scores in the model; marker genes are not tested. Dotted line: identity. Coloured line: least-squares fit.
    # 4. Panel G: per cohort, median over robust genes of the ratio adjusted / unadjusted effect, with the cell-type scores, with six scores of random genes and with six principal components (built from a disjoint half of the genes).
    # 5. Panel F: genes robust across cohorts (FDR < 0.05, same sign in all but one cohort, nominal in three or more).
    # 6. Panel H: effect left (slope of adjusted on unadjusted z; per-gene linear models, eight cohorts) with the cell-type scores and with fractions estimated from an independent single-nucleus atlas (step 63).
    fig = plt.figure(figsize=(WIDTH, 9.7)); P = []; P.append((reserve(fig, 0.3, 0.45, 6.6, 1.45, 'A biopsy is a mixture of cells; two histological readings (NAS and fibrosis stage);\nper-gene model with and without cell-type scores; the two components that result'), 'A', 0))
    ax = AX(fig, 0.72, 2.65, 1.7, 1.55); P.append((ax, 'B', 1)); trajectory(ax, ST3, PO, 'NAS (points)', 'NAS, difference from F0 (points)', title=''); e = ST2[(ST2.score == 'NAS (points)') & (ST2.quantity == 'slope per stage, early, F0 to F2')].iloc[0]; l_ = ST2[(ST2.score == 'NAS (points)') & (ST2.quantity == 'slope per stage, late, F2 to F4')].iloc[0]
    ax.set_title('F0–F2: %+.2f per stage, P = %s\nF2–F4: %+.2f per stage, P = %s' % (e['pooled estimate'], sig2(e.P), l_['pooled estimate'], sig2(l_.P)), loc='left', fontsize=7); ax.set_xlabel('Fibrosis stage')
    ax = AX(fig, 4.6, 2.65, 2.35, 1.55); P.append((ax, 'C', 1)); y = np.arange(len(A))[::-1]; left = np.zeros(len(A))
    for s in ST: ax.barh(y, A[s].values, left=left, color=SC[s], height=0.72, label=s, lw=0); left += A[s].values
    for yi, n_ in zip(y, A.n): ax.text(n_ + 5, yi, f'{n_}', va='center', fontsize=6.5)
    ax.set_yticks(y); ax.set_yticklabels(A.dataset, fontsize=6.5); ax.set_xlabel('Liver biopsies with a fibrosis stage'); ax.set_xlim(0, A.n.max() * 1.1); ax.legend(ncol=3, loc='lower left', bbox_to_anchor=(0.0, 1.0), handlelength=1.0, columnspacing=1.0, handletextpad=0.4)
    for lay in A.layer.unique():
        yy = y[(A.layer == lay).values]; ax.annotate('', xy=(-0.37, yy.min() - 0.36), xytext=(-0.37, yy.max() + 0.36), xycoords=('axes fraction', 'data'), textcoords=('axes fraction', 'data'), arrowprops=dict(arrowstyle='-', lw=0.8, color='k')); ax.text(-0.39, yy.mean(), lay, transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=6.5)
    
    ax = AX(fig, 0.72, 5.2, 1.55, 1.55); P.append((ax, 'D', 2)); hexpanel(ax, D1.U_fib_z.values, D1.A_fib_z.values, VERM, 'Stage effect per gene (z)', 'After cell-type scores (z)', f'robust genes {int(D1.U_fib_robust.sum()):,} to {int(D1.A_fib_robust.sum())}')
    ax = AX(fig, 3.1, 5.2, 1.55, 1.55); P.append((ax, 'E', 2)); hexpanel(ax, D1.U_nas_z.values, D1.A_nas_z.values, BLUE, 'NAS effect per gene (z)', 'After cell-type scores (z)', f'robust genes {int(D1.U_nas_robust.sum())} to {int(D1.A_nas_robust.sum())}')
    ax = axG = AX(fig, 0.72, 7.7, 3.6, 1.45); P.append((ax, 'G', 3)); g = []; names = [('six composition scores', 'Cell-type\nscores'), ('six scores from random features', 'Random\nscores'), ('PC1-6 of the other features', 'Six principal\ncomponents')]
    for k, _ in names: t = SC1[SC1['scores in the model'] == k]; g.append((t['stage effect left (median ratio)'].values, t['NAS effect left (median ratio)'].values))
    strip(ax, g, [n.replace('\n', ' ') for _, n in names]); ax.set_xlabel('Scores in the model')
    ax = AX(fig, 5.45, 5.2, 1.65, 1.55); P.append((ax, 'F', 2)); vals = [int(D1.U_fib_robust.sum()), int(D1.A_fib_robust.sum()), int(D1.U_nas_robust.sum()), int(D1.A_nas_robust.sum())]; xs = [0, 1, 2.6, 3.6]; ax.bar(xs, vals, color=[VERM, '#EBAF80', BLUE, '#80B8D9'], width=0.8)
    for x_, v in zip(xs, vals): ax.text(x_, v + 25, f'{v:,}', ha='center', fontsize=7)
    ax.set_xticks(xs); ax.set_xticklabels(['Stage', 'Stage,\nadjusted', 'NAS', 'NAS,\nadjusted']); ax.set_ylabel('Robust genes (8 cohorts)'); ax.set_ylim(0, max(vals) * 1.12); SN6 = pd.read_csv(f'{RR}/b63/Table_SN6_attenuation_with_estimated_fractions.csv'); ecol = 'effect left (slope of adjusted z on unadjusted z)'; ax = AX(fig, 5.45, 7.7, 1.65, 1.45); P.append((ax, 'H', 3))
    for i, m in enumerate(['marker scores', 'estimated fractions']):
        for o, e, c in [(-0.2, 'stage', VERM), (0.2, 'NAS', BLUE)]: v = float(SN6[(SN6['composition term in the model'] == m) & (SN6.effect == e)][ecol].iloc[0]); ax.bar(i + o, v, width=0.36, color=c); ax.text(i + o, v + 0.03, '%.2f' % v, ha='center', fontsize=6.5)
    ax.axhline(1, color=GREY, lw=0.8, ls=':'); ax.set_xticks([0, 1]); ax.set_xticklabels(['Cell-type\nscores', 'Fractions from a\nsingle-nucleus atlas'], fontsize=6.8); ax.set_xlim(-0.6, 1.6); ax.set_ylim(*axG.get_ylim()); ax.set_yticks(axG.get_yticks()); ax.set_ylim(*axG.get_ylim()); ax.set_ylabel('Effect left'); ax.set_xlabel('Scores in the model')
    finish(fig, 'Fig1_two_components', P)

# =====================================================================================================================
if 2 in WHICH:
    ST3 = pd.read_csv(f'{RR}/b57/Table_ST3_per_cohort.csv'); PO = pd.read_csv(f'{RR}/b57/Table_ST1_difference_from_F0_by_stage.csv'); ST2 = pd.read_csv(f'{RR}/b57/Table_ST2_slopes_early_and_late.csv'); ST4 = pd.read_csv(f'{RR}/b57/Table_ST4_change_of_slope_at_F2.csv'); ST4 = ST4[ST4.quantity == 'change of slope at F2 (late minus early)']
    # Methods:
    # 1. Eight RNA cohorts, patients with NAFLD; each score is the mean of gene-wise z values, standardised within cohort. All differences are cross-sectional (between patients at different stages).
    # 2. Panels A to C: grey lines are cohorts (stages with 3 patients or more); black is the random-effects pooled difference from F0 with its 95 % interval; the number under each point is the number of cohorts. Titles give the pooled slope per stage from F0 to F2 and from F2 on.
    # 3. Panel D: change of slope at F2 (late minus early) from a hinge model per cohort, score ~ stage + max(stage - 2, 0), pooled over seven cohorts, with 95 % interval, P and Benjamini-Hochberg q over the 15 scores. NAS is in points per stage; the other scores in SD per stage.
    def ttl(sc, name=None):
        e = ST2[(ST2.score == sc) & (ST2.quantity == 'slope per stage, early, F0 to F2')].iloc[0]; l_ = ST2[(ST2.score == sc) & (ST2.quantity == 'slope per stage, late, F2 to F4')].iloc[0]; return '%s\nF0–F2 %+.2f, F2–F4 %+.2f' % (name or sc, e['pooled estimate'], l_['pooled estimate'])
    fig = plt.figure(figsize=(WIDTH, 9.7)); P = []; XS = [0.72, 3.05, 5.38]; YS = [0.7, 2.33, 3.96, 5.59]; row_ax = {}
    grid = [('Hepatocyte', 'Hepatocyte markers'), ('Stellate cell', 'Stellate cell markers'), ('Cholangiocyte', 'Cholangiocyte markers'), ('Macrophage', 'Macrophage markers'), ('Lymphocyte', 'Lymphocyte markers'), ('Endothelium', 'Endothelium markers'),
            ('Inflammatory response', None), ('TNFA signalling via NFKB', None), ('Interferon gamma response', None), ('Activity score', None), ('Epithelial-mesenchymal transition', None), ('Fatty acid metabolism', None)]
    for j, (sc, nm) in enumerate(grid):
        ax = AX(fig, XS[j % 3], YS[j // 3], 1.7, 0.95); row_ax.setdefault(j // 3, []).append(ax); trajectory(ax, ST3, PO, sc, 'Difference from F0 (SD)' if j % 3 == 0 else '', title=ttl(sc, nm))
    P += [(row_ax[0][0], 'A', 1), (row_ax[2][0], 'B', 3), (row_ax[3][0], 'C', 4)]; ax = AX(fig, 2.3, 7.3, 2.9, 1.95); P.append((ax, 'D', 5)); t = ST4.sort_values('pooled estimate').reset_index(drop=True); iv = t['95% interval'].str.extract(r'^(-?[\d.]+) to (-?[\d.]+)$').astype(float); qcol = [c for c in t.columns if c.startswith('q (')][0]
    for i, r in t.iterrows():
        sig = r[qcol] < 0.05; ax.plot([iv.loc[i, 0], iv.loc[i, 1]], [i, i], color='k' if sig else GREY, lw=1.2); ax.plot(r['pooled estimate'], i, 'o', ms=4.5, color=(VERM if r['pooled estimate'] > 0 else BLUE) if sig else 'white', mec='k' if sig else GREY, mew=0.8)
        ax.text(1.02, i, 'P = %s, q = %s' % (sig2(r.P), sig2(r[qcol]) if r[qcol] >= 0.001 else ('%.4f' % r[qcol])), transform=ax.get_yaxis_transform(), va='center', fontsize=6.5)
    ax.axvline(0, color='k', lw=0.6); ax.set_yticks(range(len(t))); ax.set_yticklabels([s.replace(' (points)', ' (points per stage)') for s in t.score]); ax.set_xlabel('Change of slope at F2: late minus early (per stage)'); ax.set_ylim(-0.7, len(t) - 0.3); finish(fig, 'Fig2_two_phases', P)

# =====================================================================================================================
if 3 in WHICH:
    N1 = pd.read_csv(f'{RR}/b47/Table_N1_counts.csv'); N2 = pd.read_csv(f'{RR}/b47/Table_N2_liver_ATLAS_per_protein.csv'); N5 = pd.read_csv(f'{RR}/b47/Table_N5_agreement_with_RNA_axes.csv'); K1 = pd.read_csv(f'{RR}/b51/Table_K1c_counts.csv'); K2 = pd.read_csv(f'{RR}/b51/Table_K2c_attenuation.csv'); K4 = pd.read_csv(f'{RR}/b51/Table_K4c_agreement_with_RNA.csv')
    M1 = pd.read_csv(f'{RR}/b55/Table_ME1_counts.csv'); M2 = pd.read_csv(f'{RR}/b55/Table_ME2_attenuation.csv'); M4 = pd.read_csv(f'{RR}/b55/Table_ME4_agreement_with_RNA.csv'); M7 = pd.read_csv(f'{RR}/b55/Table_ME7_scores_per_individual.csv', index_col=0); D1 = pd.read_csv(f'{RP}/b21/Table_D1_two_axes_meta_per_gene.csv', index_col=0); SC1 = pd.read_csv(f'{RR}/b56/Table_SC1_specificity_RNA_per_cohort.csv')
    n1 = lambda ds, c: int(N1[(N1['data set'] == ds) & (N1.contrast == c)]['FDR < 0.05'].iloc[0]); k1 = lambda c, m: int(K1[(K1.contrast == c) & (K1.model == m)]['FDR < 0.05'].iloc[0])
    cnt = [('RNA genes\n8 cohorts', int(D1.U_fib_robust.sum()), int(D1.A_fib_robust.sum()), int(D1.U_nas_robust.sum()), int(D1.A_nas_robust.sum())), ('Protein\nATLAS', n1('liver, ATLAS', 'fibrosis stage, not adjusted'), n1('liver, ATLAS', 'fibrosis stage, composition-adjusted'), n1('liver, ATLAS', 'NAS, not adjusted'), n1('liver, ATLAS', 'NAS, composition-adjusted')),
           ('Protein, Niu\ncirrhosis; NASH'.replace('cirrhosis; NASH', 'groups'), n1('liver, Niu', 'cirrhosis vs NASH, not adjusted'), n1('liver, Niu', 'cirrhosis vs NASH, composition-adjusted'), n1('liver, Niu', 'NASH vs control, not adjusted'), n1('liver, Niu', 'NASH vs control, composition-adjusted')),
           ('H3K27ac\npeaks', k1('fibrosis stage', 'not adjusted'), k1('fibrosis stage', 'cell-type-adjusted'), k1('NAS', 'not adjusted'), k1('NAS', 'cell-type-adjusted')), ('Methylation\nCpGs', int(M1['FDR < 0.05'].iloc[0]), int(M1['FDR < 0.05'].iloc[1]), None, None)]
    # Methods:
    # 1. Panel A: features associated with fibrosis (vermilion) and with activity (blue) without (dark) and with (light) the cell-type scores of each layer; RNA: robust genes of eight cohorts; other layers: FDR < 0.05. Niu compares cirrhosis with NASH and NASH with controls; the methylome cohort has no NAS.
    # 2. Panel B: median ratio adjusted / unadjusted effect. RNA: points are cohorts. H3K27ac and methylome: point estimate with the 95 % interval from resampling patients.
    # 3. Panels C and D: ATLAS liver proteome (58 biopsies), moderated t per protein for stage and for NAS, without and with six marker-protein scores. Dotted line: identity; coloured line: least-squares fit.
    # 4. Panel E: among the genes robust in RNA, share whose protein, promoter H3K27ac or promoter methylation (opposite sign expected) changes in the expected direction; n is the number of genes and P a two-sided sign test.
    # 5. Panel F: methylation scores of CpGs in regions accessible in one cell type only, one point per individual, bold tick at the median.
    fig = plt.figure(figsize=(WIDTH, 8.3)); P = []
    ax = AX(fig, 0.72, 0.75, 1.6, 1.7); P.append((ax, 'A', 1)); t = SC1[SC1['scores in the model'] == 'six composition scores']
    for v, c, off in [(t['stage effect left (median ratio)'].values, VERM, -0.17), (t['NAS effect left (median ratio)'].values, BLUE, 0.17)]: ax.scatter(off + rng.uniform(-0.06, 0.06, len(v)), v, s=9, color=c, alpha=0.75, lw=0); ax.plot([off - 0.12, off + 0.12], [np.median(v)] * 2, color='k', lw=1.5)
    iv = lambda s: [float(x) for x in s.split(' to ')]
    for x0, lab_, tab, col_iv in [(1, 'fibrosis stage', K2, 'bootstrap 95% interval over patients'), (1, 'NAS', K2, 'bootstrap 95% interval over patients')]:
        r = tab[tab.iloc[:, 0] == lab_].iloc[0]; lo, hi = iv(r[col_iv]); c = VERM if lab_ != 'NAS' else BLUE; off = -0.17 if lab_ != 'NAS' else 0.17; ax.errorbar(x0 + off, r['median ratio adjusted / unadjusted effect'], yerr=[[r['median ratio adjusted / unadjusted effect'] - lo], [hi - r['median ratio adjusted / unadjusted effect']]], color=c, marker='o', ms=4, capsize=2, lw=1.2)
    r = M2.iloc[0]; lo, hi = iv(r['bootstrap 95% interval over individuals (20,000 CpGs)']); ax.errorbar(2 - 0.17, r['median ratio adjusted / unadjusted effect'], yerr=[[r['median ratio adjusted / unadjusted effect'] - lo], [hi - r['median ratio adjusted / unadjusted effect']]], color=VERM, marker='o', ms=4, capsize=2, lw=1.2)
    ax.axhline(1, color=GREY, lw=0.8, ls=':'); ax.axhline(0, color='k', lw=0.4); ax.set_xticks([0, 1, 1.83]); ax.set_xticklabels(['RNA', 'H3K27ac', 'Methyl-\nation']); ax.set_xlim(-0.5, 2.3); ax.set_ylabel('Effect left (adjusted / unadjusted)'); ax.set_ylim(-0.08, 1.15); ax.scatter([], [], s=12, color=VERM, label='Remodelling'); ax.scatter([], [], s=12, color=BLUE, label='Activity'); ax.legend(ncol=2, loc='lower left', bbox_to_anchor=(-0.05, 1.0), handletextpad=0.2, columnspacing=0.8)
    ax = AX(fig, 3.1, 0.75, 1.7, 1.7); P.append((ax, 'B', 1)); hexpanel(ax, N2['not adjusted: fibrosis stage | t'].values, N2['composition-adjusted: fibrosis stage | t'].values, VERM, 'Stage effect per protein (t)', 'After cell-type scores (t)', 'FDR < 0.05: %d to %d' % (cnt[1][1], cnt[1][2]))
    ax = AX(fig, 5.4, 0.75, 1.7, 1.7); P.append((ax, 'C', 1)); hexpanel(ax, N2['not adjusted: NAS | t'].values, N2['composition-adjusted: NAS | t'].values, BLUE, 'NAS effect per protein (t)', 'After cell-type scores (t)', 'FDR < 0.05: %d to %d' % (cnt[1][3], cnt[1][4]))
    ax = AX(fig, 1.35, 3.55, 2.6, 1.6); P.append((ax, 'D', 2)); ag = []
    for ds, pc, lab in [('liver, ATLAS', 'not adjusted: fibrosis stage', 'ATLAS'), ('liver, Niu', 'not adjusted: cirrhosis vs NASH', 'Niu')]: r = N5[(N5['data set'] == ds) & (N5['protein contrast'] == pc)].iloc[0]; ag.append((lab, 'F', r['same direction (%)'], int(r['robust RNA genes detected as protein']), r['sign test P']))
    r = K4[K4['promoter H3K27ac'] == 'fibrosis stage, not adjusted'].iloc[0]; ag.append(('H3K27ac', 'F', r['same direction (%)'], int(r['robust RNA genes with a promoter peak']), r['sign test P'])); r = M4.iloc[0]; ag.append(('Methylation', 'F', r['opposite direction, as expected (%)'], int(r['robust RNA genes with promoter CpGs']), r['sign test P']))
    for ds, pc, lab in [('liver, ATLAS', 'composition-adjusted: NAS', 'ATLAS'), ('liver, Niu', 'composition-adjusted: NASH vs control', 'Niu')]: r = N5[(N5['data set'] == ds) & (N5['protein contrast'] == pc) & N5['RNA axis (primary model)'].str.contains('activity')].iloc[0]; ag.append((lab, 'A', r['same direction (%)'], int(r['robust RNA genes detected as protein']), r['sign test P']))
    r = K4[(K4['promoter H3K27ac'] == 'NAS, adjusted')].iloc[0]; ag.append(('H3K27ac', 'A', r['same direction (%)'], int(r['robust RNA genes with a promoter peak']), r['sign test P'])); yy = np.arange(len(ag))[::-1]
    ax.barh(yy, [a[2] for a in ag], color=[VERM if a[1] == 'F' else BLUE for a in ag], height=0.66); ax.axvline(50, color='k', lw=0.6, ls=':'); ax.set_yticks(yy); ax.set_yticklabels([a[0] for a in ag]); ax.set_xlim(0, 100); ax.set_xlabel('Expected direction (%)')
    for y_, a in zip(yy, ag): ax.text(102, y_, 'n = %d, %s' % (a[3], pfmt(a[4])), va='center', fontsize=6.3, clip_on=False)
    hs = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (VERM, BLUE)]; ax.legend(hs, ['Remodelling genes', 'Activity genes'], ncol=2, loc='lower left', bbox_to_anchor=(-0.3, 1.0), handlelength=1.0)
    order = ['F0', 'F3', 'F3-4', 'F4']; col = {'F0': SC['F0'], 'F3': SC['F3'], 'F3-4': matplotlib.cm.viridis(0.82), 'F4': SC['F4']}
    for j, (c, nm) in enumerate([('Hepatocytes', 'Hepatocyte regions'), ('Mesenchymal', 'Mesenchymal regions'), ('Cholangiocytes', 'Cholangiocyte regions'), ('NK-T', 'NK and T cell regions')]):
        ax = AX(fig, 0.72 + j * 1.66, 6.1, 1.15, 1.8); P.append((ax, 'E', 3)) if j == 0 else None
        for i, g_ in enumerate(order): v = M7[c][M7.fibrosis == g_].values; ax.scatter(i + rng.uniform(-0.24, 0.24, len(v)), v, s=3, color=col[g_], alpha=0.6, lw=0, rasterized=True); ax.plot([i - 0.32, i + 0.32], [np.median(v)] * 2, color='k', lw=1.5)
        rho, p = stats.spearmanr(M7.fibrosis.map({g_: i for i, g_ in enumerate(order)}), M7[c]); ax.set_xticks(range(4)); ax.set_xticklabels(order, fontsize=6.5); ax.set_title('%s\nrho = %.2f, %s' % (nm, rho, pfmt(p)), loc='left', fontsize=7); ax.set_ylabel('Methylation score' if j == 0 else '')
    finish(fig, 'Fig4_other_layers', P)

# =====================================================================================================================
if 4 in WHICH:
    G1 = pd.read_csv(f'{RR}/b53/Table_G1_GSEA_hallmark_NES.csv', index_col=0); G2 = pd.read_csv(f'{RR}/b53/Table_G2_regulon_activity_t.csv', index_col=0); G3 = pd.read_csv(f'{RR}/b53/Table_G3_network_modules.csv'); G1b = pd.read_csv(f'{RR}/b53/Table_G1b_GSEA_long.csv')
    cols = list(G1.columns); cl = ['RNA, activity', 'RNA, remodelling', 'Protein, ATLAS', 'Protein, Niu', 'H3K27ac promoter', 'After surgery', 'After diet, resolved']
    # Methods:
    # 1. Panel A: normalised enrichment score of Hallmark gene sets (ten with the largest positive and six with the largest negative score in the RNA activity ranking), in seven rankings: RNA activity (NAS, composition-adjusted), RNA composition (stage), liver protein (ATLAS, NAS adjusted; Niu, NASH against control, adjusted), promoter H3K27ac (NAS adjusted) and the paired change after bariatric surgery and after diet with resolution. Numbers are the scores; bold marks FDR < 0.05.
    # 2. Panel B: regulon activity (t of a univariate linear model of the ranking on CollecTRI targets) for the twelve regulons with the largest absolute value in the RNA activity ranking, same columns.
    # 3. Panel C: co-expression modules of composition-adjusted residuals (4,000 genes, eight cohorts): pooled effect of NAS at equal stage and of stage at equal NAS on the module score (SD per unit), with P; filled points have P < 0.05.
    fig = plt.figure(figsize=(WIDTH, 8.75)); P = []
    def heat(ax, cax, T, fdr=None, vmax=3.0, cbl='NES'):
        im = ax.imshow(T.values, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto'); ax.set_xticks(range(T.shape[1])); ax.set_xticklabels(cl, fontsize=6.3, rotation=90, ha='center'); ax.set_yticks(range(len(T))); ax.set_yticklabels(T.index, fontsize=6.5); ax.tick_params(length=0); ax.xaxis.tick_top()
        for i in range(T.shape[0]):
            for j in range(T.shape[1]):
                v = T.values[i, j]
                if np.isfinite(v): ax.text(j, i, '%.1f' % v, ha='center', va='center', fontsize=5.6, color='white' if abs(v) > 0.6 * vmax else 'k', fontweight='bold' if (fdr is not None and fdr.values[i, j] < 0.05) else 'normal')
        for sp in ax.spines.values(): sp.set_visible(False)
        cax.set_label('cb'); cb = plt.colorbar(im, cax=cax); cb.set_label(cbl, fontsize=7); cb.ax.tick_params(labelsize=6); cb.outline.set_visible(False)
    a = G1[cols[0]].sort_values(ascending=False); sel = list(a.index[:10]) + list(a.index[-6:]); T = G1.loc[sel]; F = G1b.pivot(index='set', columns='layer', values='FDR').reindex(index=sel, columns=cols); T.index = [s.replace('_', ' ').capitalize() for s in T.index]
    ax = AX(fig, 1.75, 1.2, 2.0, 3.6); P.append((ax, 'A', 1)); heat(ax, AX(fig, 3.85, 2.25, 0.08, 1.5), T, F)
    b = G2[cols[0]].abs().sort_values(ascending=False); sel = list(G2.loc[b.index[:12], cols[0]].sort_values(ascending=False).index); T2 = G2.loc[sel, cols]; ax = AX(fig, 4.9, 1.2, 1.75, 3.6); P.append((ax, 'B', 1)); heat(ax, AX(fig, 6.75, 2.25, 0.08, 1.5), T2, None, vmax=6.0, cbl='Regulon activity (t)'); ax.set_yticklabels(T2.index, fontsize=6.5, style='italic')
    ps = lambda s: (float(re.match(r'^(-?[\d.]+) \(([\deE.+-]+);', s).group(1)), float(re.match(r'^(-?[\d.]+) \(([\deE.+-]+);', s).group(2)))
    G3['nb'], G3['np'] = zip(*G3.iloc[:, 2].map(ps)); G3['sb'], G3['sp'] = zip(*G3.iloc[:, 3].map(ps)); G3 = G3.sort_values('nb').reset_index(drop=True); ax = AX(fig, 2.85, 5.7, 2.1, 2.55); P.append((ax, 'C', 2))
    for i, r in G3.iterrows():
        ax.plot(r.nb, i + 0.15, 'o', ms=5, color=BLUE if r['np'] < 0.05 else 'white', mec=BLUE, mew=0.9); ax.plot(r.sb, i - 0.15, 's', ms=4.5, color=VERM if r['sp'] < 0.05 else 'white', mec=VERM, mew=0.9)
        ax.text(1.02, i, 'NAS %s; stage %s' % (pfmt(r['np']), pfmt(r['sp'])), transform=ax.get_yaxis_transform(), va='center', fontsize=6)
    ax.axvline(0, color='k', lw=0.6); ax.set_yticks(range(len(G3))); ax.set_yticklabels(['%s (%d genes): %s' % (r.module, r.genes, ', '.join(str(r['hub genes']).split(', ')[:4])) for _, r in G3.iterrows()], fontsize=6.3); ax.set_xlabel('Effect on the module score (SD per NAS point or per stage)'); ax.set_ylim(-0.7, len(G3) - 0.3); ax.set_xlim(-0.31, 0.27)
    ax.plot([], [], 'o', color=BLUE, label='NAS at equal stage'); ax.plot([], [], 's', color=VERM, label='Stage at equal NAS'); ax.legend(ncol=2, loc='lower left', bbox_to_anchor=(-0.4, 1.0), handletextpad=0.2); finish(fig, 'SuppFig_activity_programme', P)

# =====================================================================================================================
if 5 in WHICH:
    RM1 = pd.read_csv(f'{RR}/b52/Table_RM1_reversal_fraction.csv'); RM2 = pd.read_csv(f'{RR}/b52/Table_RM2_scores_per_patient.csv'); RM3 = pd.read_csv(f'{RR}/b52/Table_RM3_reversal_per_gene.csv.gz', index_col=0); GR = ['bariatric surgery, NASH resolved', 'diet, NASH resolved', 'diet, NASH persists']; GL = ['Surgery,\nresolved', 'Diet,\nresolved', 'Diet,\npersists']; GC = [VERM, GREEN, GREY]
    # Methods:
    # 1. GSE83452 (microarrays), patients with NASH at the first biopsy and a second biopsy after bariatric surgery or diet.
    # 2. Panels A and B: activity and composition scores (mean z of the robust genes of each component, signed) of each patient at the two biopsies; P from a two-sided Wilcoxon signed-rank test within the group.
    # 3. Panel C: change between biopsies projected on the per-point effects of the primary model, in NAS points (activity, modules M3 and M2) or fibrosis stages (composition), with the 95 % interval of 4,000 resamples of the pairs.
    # 4. Panel D: per gene, moderated t of the paired change after surgery against the activity effect (meta-analysis z); activity genes in colour, those with FDR < 0.05 in the opposite direction filled; line: least-squares fit over the activity genes.
    fig = plt.figure(figsize=(WIDTH, 9.2)); P = []; P.append((reserve(fig, 0.3, 0.45, 6.6, 1.3, 'Paired liver biopsies before and after bariatric surgery or diet;\nprojection of the change of each patient on the activity and remodelling scores'), 'A', 0))
    for k, (key, yl, L_) in enumerate([('activity', 'Activity score', 'B'), ('composition', 'Remodelling score', 'C')]):
        ax = AX(fig, 0.72 + k * 3.65, 2.55, 2.6, 2.35); P.append((ax, L_, 1))
        for i, g_ in enumerate(GR):
            d = RM2[RM2.group == g_]; b0, b1 = d[f'{key} | baseline'].values, d[f'{key} | follow-up'].values
            for a_, b_ in zip(b0, b1): ax.plot([i - 0.2, i + 0.2], [a_, b_], color=GC[i], lw=0.7, alpha=0.7, marker='o', ms=2.5)
            p = stats.wilcoxon(b0, b1).pvalue; ax.text(i, 1.01, 'n = %d\n%s' % (len(d), pfmt(p)), transform=ax.get_xaxis_transform(), ha='center', va='bottom', fontsize=6.3)
        ax.axhline(0, color='k', lw=0.4); ax.set_xticks(range(3)); ax.set_xticklabels(GL); ax.set_ylabel(f'{yl} (z), first to second biopsy'); ax.set_xlim(-0.6, 2.6)
    ax = AX(fig, 0.72, 6.3, 2.6, 2.35); P.append((ax, 'D', 2)); sets = [('activity, all genes', 'Activity\n(NAS points)'), ('M3 (mostly up, smaller)', 'Module M3\n(NAS points)'), ('M2 (mostly up, larger)', 'Module M2\n(NAS points)'), ('composition, all genes', 'Remodelling\n(stages)')]
    for j, (s_, lab) in enumerate(sets):
        for i, g_ in enumerate(GR):
            r = RM1[(RM1['gene set'] == s_) & (RM1.group == g_)].iloc[0]; lo, hi = [float(x) for x in r['change, 95% interval'].split(' to ')]; x_ = j + (i - 1) * 0.24; ax.errorbar(x_, r['change between biopsies (units)'], yerr=[[r['change between biopsies (units)'] - lo], [hi - r['change between biopsies (units)']]], color=GC[i], marker='o', ms=4, capsize=2, lw=1.2)
    ax.axhline(0, color='k', lw=0.6); ax.set_xticks(range(4)); ax.set_xticklabels([l for _, l in sets], fontsize=6.5); ax.set_ylabel('Change between biopsies\n(NAS points or stages)')
    for i in range(3): ax.plot([], [], 'o', color=GC[i], label=GL[i].replace('\n', ' '))
    ax.legend(ncol=1, loc='lower right', handletextpad=0.2)
    ax = AX(fig, 4.37, 6.3, 2.6, 2.35); P.append((ax, 'E', 2)); x = RM3['activity z (primary model)'].values; y = RM3['bariatric surgery, NASH resolved | t'].values; a_ = RM3['activity gene'].astype(bool).values & np.isfinite(x) & np.isfinite(y); rev = RM3['bariatric surgery, NASH resolved | reverses the activity direction (FDR < 0.05)'].astype(bool).values & a_; k = np.isfinite(x) & np.isfinite(y) & ~a_
    ax.scatter(x[k], y[k], s=2, color='#cfcfcf', lw=0, rasterized=True, label='other genes'); ax.scatter(x[a_ & ~rev], y[a_ & ~rev], s=7, facecolor='white', edgecolor=BLUE, lw=0.6, label='activity genes (%d)' % a_.sum()); ax.scatter(x[rev], y[rev], s=8, color=BLUE, lw=0, label='reversed, FDR < 0.05 (%d)' % rev.sum())
    b = np.polyfit(x[a_], y[a_], 1); xx = np.array([np.nanmin(x[a_]), np.nanmax(x[a_])]); ax.plot(xx, np.polyval(b, xx), color='k', lw=1.1); rho, p = stats.spearmanr(x[a_], y[a_]); ax.axhline(0, color='k', lw=0.4); ax.axvline(0, color='k', lw=0.4); ax.set_xlabel('Activity effect per gene (z, 8 cohorts)'); ax.set_ylabel('Change after surgery (paired t)')
    ax.legend(loc='lower left', bbox_to_anchor=(-0.05, 1.0), ncol=1, handletextpad=0.2, title='Activity genes: rho = %.2f, %s' % (rho, pfmt(p)), title_fontsize=7, alignment='left', markerscale=1.5); finish(fig, 'Fig5_reversal', P)

# =====================================================================================================================
if 6 in WHICH:
    T4 = pd.read_csv(f'{RP}/b46/Table_T4_drug_targets_enrichment.csv'); T5 = pd.read_csv(f'{RP}/b46/Table_T5_drug_targets_on_axes.csv'); T7 = pd.read_csv(f'{RP}/b46/Table_T7_semaglutide_serum_proteins_on_axes.csv'); T8 = pd.read_csv(f'{RR}/b54/Table_T8_integrated_targets.csv')
    # Methods:
    # 1. Panel A: programmes on which the curated drugs act (step 62): slope per stage before and after F2 (SD per stage), coefficient of NAS at equal stage (SD per point), and change after bariatric surgery (mean paired t of the genes of a signature, or regulon activity t); right: the drugs.
    # 2. Panel B: curated drugs in use or in development (step 60; 16 of the 24 of the list, without those stopped or not approved), one row per drug and principal target, grouped by status; remodelling and activity effect of the target (z, eight cohorts); filled: robust gene of that component; (+) agonist, (−) inhibitor or antagonist; marker genes of the cell-type scores (not tested) and genes not detected in the biopsies have no estimate.
    # 3. Panel C: repositioning candidates (step 64): robust genes that are the target of a drug approved in another disease whose action goes against the direction of the gene (Open Targets); targets with a drug approved outside oncology only, and only those drugs are named; all such activity genes (above the dotted line) and the 20 remodelling genes with the largest z; filled: the gene moves against the disease direction after bariatric surgery (paired, FDR < 0.05); right: the drugs.
    # 4. Panel D: the 18 activity genes with four or five lines of evidence (columns); filled: evidence present; colour: direction of the gene in disease; bottom row: number of lines.
    fig = plt.figure(figsize=(WIDTH, 9.7)); P = []
    BP5 = pd.read_csv(f'{RR}/b62/Table_BP5_programmes_and_drugs.csv').set_index('programme').fillna(''); ORD5 = ['Scar-associated macrophages', 'Stress and senescence', 'De novo lipogenesis', 'SREBF1', 'MLXIPL', 'Fatty acid oxidation', 'PPARA', 'THRB', 'NR1H4', 'Stellate cell activation and matrix', 'Ductular reaction', 'Capillarised endothelium', 'YAP and TEAD targets', 'MRTF and SRF targets']; BP5 = BP5.loc[ORD5]; scol = [c for c in BP5.columns if c.startswith('after surgery')][0]
    CODE = [('Early slope, F0 to F2 (SD per stage)', BLUE), ('Late slope, F2 to F4 (SD per stage)', VERM), ('NAS at equal stage (SD per point)', GREEN), ('Change after bariatric surgery (t)', PINK)]
    def heat5(x, w, M, vmax, cols, fmt):
        k = AX(fig, x, 0.78, w, 0.09); k.set_label('cb'); k.imshow(np.arange(len(cols))[None, :], cmap=matplotlib.colors.ListedColormap(cols), vmin=-0.5, vmax=len(cols) - 0.5, aspect='auto'); k.axis('off')
        a = AX(fig, x, 0.9, w, 2.05); a.imshow(M.astype(float), cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
        for i_ in range(M.shape[0]):
            for j_ in range(M.shape[1]): a.text(j_, i_, fmt % M[i_, j_], ha='center', va='center', fontsize=6.2, color='white' if abs(M[i_, j_]) > 0.6 * vmax else 'k')
        a.set_xticks([]); a.set_yticks([]); a.tick_params(length=0)
        for sp in a.spines.values(): sp.set_visible(False)
        return a
    a1 = heat5(2.3, 0.96, BP5[['early slope', 'late slope']].values, 0.5, [BLUE, VERM], '%.2f'); a1.set_yticks(range(len(ORD5))); a1.set_yticklabels([n + (' regulon' if k == 'regulon' else '') for n, k in zip(ORD5, BP5.kind)], fontsize=6.6); P.append((a1, 'A', 1)); a2 = heat5(3.32, 0.48, BP5[['NAS at equal stage']].values, 0.2, [GREEN], '%.2f'); a3 = heat5(3.86, 0.48, BP5[[scol]].values, 4, [PINK], '%.1f')
    for i_, (d_, ph) in enumerate(zip(BP5['drugs acting on it'], BP5['slope detected in'])): a3.text(1.25, i_, d_, transform=a3.get_yaxis_transform(), va='center', fontsize=6.2, color='#888888' if d_.startswith('none') else 'k', style='italic' if d_.startswith('none') else 'normal')
    a3.text(1.25, -1.0, 'Drugs acting on the programme', transform=a3.get_yaxis_transform(), va='center', fontsize=6.6)
    a1.legend([plt.Rectangle((0, 0), 1, 1, color=c) for _, c in CODE], [l for l, _ in CODE], loc='lower left', bbox_to_anchor=(-1.7, 1.1), ncol=2, handlelength=1.0, columnspacing=1.2, fontsize=6.8)
    # panel B: the curated drugs in use or in development (those stopped or not approved stay in Table_T9), one row per drug and principal target
    T9 = pd.read_csv(f'{RR}/b60/Table_T9_curated_drugs_on_components.csv'); ORD = ['approved', 'phase 3', 'phase 2', 'phase 1', 'off-label', 'other indication']; T9 = T9[T9.status.isin(ORD)].copy(); T9['o'] = T9.status.map(ORD.index); T9 = T9.sort_values('o', kind='stable').reset_index(drop=True); n9 = len(T9); cz_, az_ = 'composition z (stage, not adjusted)', 'activity z (NAS, composition-adjusted)'
    ax = AX(fig, 1.98, 3.42, 1.12, 4.3); P.append((ax, 'B', 2)); SLAB = {'approved': 'Approved', 'phase 3': 'Phase 3', 'phase 2': 'Phase 2', 'phase 1': 'Phase 1', 'off-label': 'Off-label', 'other indication': 'Other disease'}
    for i, r in T9.iterrows():
        y_ = n9 - 1 - i
        if np.isnan(r[cz_]): ax.text(0, y_, 'marker gene' if str(r['component of the target']).startswith('marker') else 'not detected', ha='center', va='center', fontsize=5.8, color='#666666', style='italic', bbox=dict(facecolor='white', edgecolor='none', pad=0.6), zorder=4)
        else:
            ax.plot([r[cz_], r[az_]], [y_, y_], color='#c8c8c8', lw=1.0, zorder=1)
            for v, c_, rob in [(r[cz_], VERM, r['robust gene of the composition component']), (r[az_], BLUE, r['robust gene of the activity component'])]: ax.scatter(v, y_, s=20, facecolor=c_ if rob is True or rob == 'True' else 'white', edgecolor=c_, lw=0.9, zorder=3)
        if i == 0 or r.status != T9.status[i - 1]:
            ax.text(1.04, y_, SLAB[r.status], transform=ax.get_yaxis_transform(), va='center', fontsize=6.2, color='k')
            if i: ax.axhline(y_ + 0.5, color=GREY, lw=0.6, ls=':')
    ax.axvline(0, color='k', lw=0.6); ax.set_yticks(range(n9)); ax.set_yticklabels(['%s  ·  %s (%s)' % (r.drug, r.target, '+' if r.action.startswith('agonist') else '−') for _, r in T9.iloc[::-1].iterrows()], fontsize=6.0); ax.set_ylim(-0.7, n9 - 0.3); ax.set_xlim(-8, 8); ax.set_xticks([-5, 0, 5]); ax.set_xlabel('Target gene in the liver (z)')
    ax.scatter([], [], s=20, color=VERM, label='Remodelling (stage)'); ax.scatter([], [], s=20, color=BLUE, label='Activity (NAS, adjusted)'); ax.scatter([], [], s=20, facecolor='white', edgecolor='k', lw=0.9, label='Not a robust gene'); ax.legend(ncol=3, loc='lower left', bbox_to_anchor=(-1.75, 1.0), handletextpad=0.2, columnspacing=1.0)
    # panel C: approved drugs of other diseases whose target is a robust gene and whose action goes against its direction (step 64)
    RP2 = pd.read_csv(f'{RR}/b64/Table_RP2_repositioning_candidates_per_target.csv'); zc_ = 'z of the component (8 cohorts)'; RP2 = RP2[RP2['of them, outside oncology'] > 0]; ra = RP2[RP2.component == 'activity']; rr_ = RP2[RP2.component == 'remodelling']; nrem = len(rr_); rr_ = rr_.reindex(rr_[zc_].abs().sort_values(ascending=False).index).head(20); ra = ra.reindex(ra[zc_].abs().sort_values(ascending=False).index); RC = pd.concat([ra, rr_]).reset_index(drop=True); nc = len(RC)
    ax = AX(fig, 4.55, 3.42, 0.62, 4.3); P.append((ax, 'C', 2)); cap = lambda n: n if n[:2] == 'E-' else n.capitalize()
    for i, r in RC.iterrows():
        y_ = nc - 1 - i; c_ = BLUE if r.component == 'activity' else VERM; ax.plot([0, r[zc_]], [y_, y_], color='#c8c8c8', lw=1.0, zorder=1); ax.scatter(r[zc_], y_, s=20, facecolor=c_ if bool(r['moves against the disease direction after surgery (FDR < 0.05)']) else 'white', edgecolor=c_, lw=0.9, zorder=3)
        nm = [cap(x) for x in r['approved drugs'].replace(' ...', '').split('; ')]; k = int(r['of them, outside oncology']); nm = nm[:k]; txt = nm[0]
        for x in nm[1:3]:
            if len(txt) + len(x) + 2 <= 30: txt += ', ' + x
        shown = txt.count(',') + 1; ax.text(1.06, y_, txt + (' and %d more' % (k - shown) if k > shown else ''), transform=ax.get_yaxis_transform(), va='center', fontsize=5.9)
    ax.axhline(nc - len(ra) - 0.5, color=GREY, lw=0.6, ls=':'); ax.axvline(0, color='k', lw=0.6); ax.set_yticks(range(nc)); ax.set_yticklabels(RC.target[::-1], fontsize=6.0, style='italic'); ax.set_ylim(-0.7, nc - 0.3); ax.set_xlim(-7, 13.5); ax.set_xticks([-5, 0, 5, 10]); ax.set_xlabel('Gene (z)')
    ax.scatter([], [], s=20, color='k', label='Reversed by surgery'); ax.scatter([], [], s=20, facecolor='white', edgecolor='k', lw=0.9, label='Not reversed'); ax.legend(ncol=2, loc='lower left', bbox_to_anchor=(-0.9, 1.0), handletextpad=0.2, columnspacing=1.0)
    ax = AX(fig, 1.8, 8.72, 4.6, 0.9); P.append((ax, 'D', 3)); top = T8.sort_values(['layers of support', 'A_nas_z'], ascending=[False, False]).head(18).reset_index(drop=True); lay = [('stable', 'RNA, stable leaving a cohort out'), ('protein', 'Liver protein'), ('chromatin', 'Promoter H3K27ac'), ('plasma', 'Plasma protein'), ('reversal', 'Reversed by surgery or diet'), ('genetic support', 'Human genetics'), ('druggable', 'Druggable'), ('serum', 'Serum, with semaglutide')]; nl = len(lay)
    for i, r in top.iterrows():
        c = VERM if r['direction in disease'] == 'up' else BLUE
        for j, (k_, _) in enumerate(lay): ax.scatter(i, nl - j, s=26, facecolor=c if bool(r[k_]) else 'white', edgecolor=c if bool(r[k_]) else '#c8c8c8', lw=0.7)
        ax.text(i, 0, str(int(r['layers of support'])), ha='center', va='center', fontsize=6.3)
    ax.set_xticks(range(len(top))); ax.set_xticklabels(top.gene_name, style='italic', fontsize=6.3, rotation=90); ax.xaxis.tick_top(); ax.set_yticks(range(nl + 1)); ax.set_yticklabels(['Lines of evidence'] + [l for _, l in lay][::-1], fontsize=6.3); ax.set_xlim(-0.6, len(top) - 0.4); ax.set_ylim(-0.6, nl + 0.6); ax.tick_params(length=0)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.scatter([], [], s=26, color=VERM, label='Up with activity'); ax.scatter([], [], s=26, color=BLUE, label='Down with activity'); ax.legend(ncol=2, loc='lower left', bbox_to_anchor=(-0.36, 1.5), handletextpad=0.2)
    finish(fig, 'Fig6_where_the_drugs_act', P)
print('DONE')

# =====================================================================================================================
if 7 in WHICH:
    # Methods:
    # 1. Panel A: features associated with fibrosis stage and with NAS (or the group contrast) in each layer, before and after the composition scores; RNA: robust genes of the primary model; other layers: FDR < 0.05.
    # 2. Panel B: effect left after the composition scores (median ratio of adjusted to unadjusted effect, per cohort) when the model is fitted in patients of a range of stages; controls without NAFLD excluded.
    # 3. Panel C: liver effects (z) of the genes whose serum protein rises or falls with semaglutide: number with positive and negative z on each component, with the sign-test P.
    # 4. Panel D: share of the targets of drugs in clinical development for MASLD/MASH (Open Targets) that are robust genes of each component, against all tested genes; odds ratio and Fisher P.
    # 5. Panel E: each target of a drug in phase 2 or later by its composition and activity effect (z, eight cohorts); labelled: the eight largest; line: least squares.
    N1 = pd.read_csv(f'{RR}/b47/Table_N1_counts.csv'); K1 = pd.read_csv(f'{RR}/b51/Table_K1c_counts.csv'); M1 = pd.read_csv(f'{RR}/b55/Table_ME1_counts.csv'); D1 = pd.read_csv(f'{RP}/b21/Table_D1_two_axes_meta_per_gene.csv', index_col=0); SC3 = pd.read_csv(f'{RR}/b56/Table_SC3_RNA_attenuation_by_fibrosis_range_per_cohort.csv'); T7 = pd.read_csv(f'{RP}/b46/Table_T7_semaglutide_serum_proteins_on_axes.csv')
    n1 = lambda ds, c: int(N1[(N1['data set'] == ds) & (N1.contrast == c)]['FDR < 0.05'].iloc[0]); k1 = lambda c, m: int(K1[(K1.contrast == c) & (K1.model == m)]['FDR < 0.05'].iloc[0])
    cnt = [('RNA genes\n8 cohorts', int(D1.U_fib_robust.sum()), int(D1.A_fib_robust.sum()), int(D1.U_nas_robust.sum()), int(D1.A_nas_robust.sum())), ('Protein\nATLAS', n1('liver, ATLAS', 'fibrosis stage, not adjusted'), n1('liver, ATLAS', 'fibrosis stage, composition-adjusted'), n1('liver, ATLAS', 'NAS, not adjusted'), n1('liver, ATLAS', 'NAS, composition-adjusted')),
           ('Protein, Niu\ngroups', n1('liver, Niu', 'cirrhosis vs NASH, not adjusted'), n1('liver, Niu', 'cirrhosis vs NASH, composition-adjusted'), n1('liver, Niu', 'NASH vs control, not adjusted'), n1('liver, Niu', 'NASH vs control, composition-adjusted')),
           ('H3K27ac\npeaks', k1('fibrosis stage', 'not adjusted'), k1('fibrosis stage', 'cell-type-adjusted'), k1('NAS', 'not adjusted'), k1('NAS', 'cell-type-adjusted')), ('Methylation\nCpGs', int(M1['FDR < 0.05'].iloc[0]), int(M1['FDR < 0.05'].iloc[1]), None, None)]
    T4 = pd.read_csv(f'{RP}/b46/Table_T4_drug_targets_enrichment.csv'); T5 = pd.read_csv(f'{RP}/b46/Table_T5_drug_targets_on_axes.csv')
    fig = plt.figure(figsize=(WIDTH, 9.1)); P = []
    ax = AX(fig, 0.72, 0.65, 3.7, 1.9); P.append((ax, 'A', 1)); w = 0.19
    for i, (lab, a, b, c, d) in enumerate(cnt):
        for off, v, col in [(-1.5, a, VERM), (-0.5, b, '#EBAF80'), (0.5, c, BLUE), (1.5, d, '#80B8D9')]:
            if v is None: continue
            ax.bar(i + off * w, max(v, 0.6), width=w * 0.92, color=col); ax.text(i + off * w, max(v, 0.6) * 1.25, f'{v:,}', ha='center', va='bottom', fontsize=5.6, rotation=90)
    ax.set_yscale('log'); ax.set_ylim(0.5, 2e7); ax.set_xticks(range(len(cnt))); ax.set_xticklabels([c[0] for c in cnt], fontsize=6); ax.set_ylabel('Associated features'); hs = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (VERM, '#EBAF80', BLUE, '#80B8D9')]
    ax.legend(hs, ['Fibrosis', 'Fibrosis, adjusted', 'Activity', 'Activity, adjusted'], ncol=4, loc='lower left', bbox_to_anchor=(-0.02, 1.0), handlelength=1.0, columnspacing=0.9, handletextpad=0.4)
    ax = AX(fig, 0.72, 3.6, 3.6, 1.7); P.append((ax, 'B', 2)); rngs = [('F0 to F4, no controls', 'F0 to F4'), ('F0 to F2, no controls', 'F0 to F2'), ('F2 to F4', 'F2 to F4')]; g = []
    for k, _ in rngs: t = SC3[SC3.patients == k]; g.append((t['stage effect left (median ratio)'].values, t['NAS effect left (median ratio)'].values))
    strip(ax, g, [f'{n}\n{len(v[0])} cohorts' for (_, n), v in zip(rngs, g)]); ax.set_xlabel('Patients included')
    ax = AX(fig, 5.6, 3.6, 1.2, 1.7); P.append((ax, 'C', 2))
    for i, (_, r) in enumerate(T7.iterrows()):
        n = int(r['proteins tested in liver']); pos = int(r['z > 0']); c = VERM if r.axis == 'composition' else BLUE; ax.bar(i, pos, width=0.7, color=c); ax.bar(i, -(n - pos), width=0.7, color=c, alpha=0.45); ax.text(i, pos + 2, pfmt(r['sign test P']), ha='center', fontsize=5.8, rotation=90, va='bottom')
    assert list(T7['serum change with semaglutide']) == ['higher', 'higher', 'lower', 'lower'] and list(T7.axis) == ['activity', 'composition', 'activity', 'composition']
    ax.axhline(0, color='k', lw=0.6); ax.set_xticks([0.5, 2.5]); ax.set_xticklabels(['Higher\nin serum', 'Lower\nin serum'], fontsize=6.5); ax.set_xlabel('With semaglutide'); ax.set_ylabel('Genes with liver z > 0 (up)\nand z < 0 (down)', fontsize=7); ax.set_ylim(-48, 70); ax.set_yticks([-40, -20, 0, 20, 40]); ax.set_yticklabels(['40', '20', '0', '20', '40'])
    hs = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (BLUE, VERM)]; ax.legend(hs, ['Activity', 'Remodelling'], loc='lower left', bbox_to_anchor=(-0.55, 1.0), ncol=2, handlelength=1.0, columnspacing=0.8)
    ax = AX(fig, 0.72, 6.6, 2.5, 1.7); P.append((ax, 'D', 3)); t = T4.copy(); t['ax_'] = np.where(t.axis.str.startswith('composition'), 'Composition', 'Activity'); t['set_'] = np.where(t['reference set'].str.contains('phase 2'), 'Phase 2 or later', 'Phase 3 or approved'); xs = np.arange(4); labs = []
    for i, (_, r) in enumerate(t.iterrows()):
        c = VERM if r.ax_ == 'Composition' else BLUE; ax.bar(i - 0.2, r['share of targets (%)'], width=0.38, color=c); ax.bar(i + 0.2, r['share of all tested genes (%)'], width=0.38, color='#cfcfcf'); ax.text(i, max(r['share of targets (%)'], r['share of all tested genes (%)']) + 0.8, 'OR %.2f\n%s' % (r['odds ratio'], pfmt(r['Fisher P'])), ha='center', fontsize=6.3); labs.append(r.ax_ + '\n' + r.set_.replace(' or ', ' or\n'))
    ax.set_xticks(xs); ax.set_xticklabels(labs, fontsize=6); ax.set_ylabel('Robust genes of the component (%)'); ax.set_ylim(0, 26); hs = [plt.Rectangle((0, 0), 1, 1, color=c) for c in (VERM, BLUE, '#cfcfcf')]; ax.legend(hs, ['Targets, remodelling', 'Targets, activity', 'All tested genes'], loc='upper right', ncol=1, handlelength=1.0)
    ax = AX(fig, 4.3, 6.6, 2.7, 1.7); P.append((ax, 'E', 3)); d = T5.dropna(subset=['activity z', 'composition z']); x, y = d['composition z'].values, d['activity z'].values; ax.scatter(x, y, s=10, color='#7f7f7f', alpha=0.75, lw=0); b = np.polyfit(x, y, 1); xx = np.array([x.min(), x.max()]); ax.plot(xx, np.polyval(b, xx), color='k', lw=1.0); rho, p = stats.spearmanr(x, y)
    top = d.assign(m=np.maximum(np.abs(x), np.abs(y))).nlargest(8, 'm'); OFF = {'DPP4': (6, 0), 'GHR': (6, 1), 'ESR1': (6, 5), 'THRB': (7, -1), 'ADRA2B': (1, -9), 'PDE3A': (-6, 6), 'PDE1A': (6, 0), 'ATP1B2': (6, -3)}
    ax.set_xlim(x.min() - 0.7, x.max() + 2.3)
    for _, r in top.iterrows(): o = OFF.get(r.target, (6, 4)); ax.annotate(r.target, (r['composition z'], r['activity z']), xytext=o, textcoords='offset points', fontsize=6, style='italic', ha='left' if o[0] > 0 else 'right', va='center')
    ax.scatter(top['composition z'], top['activity z'], s=14, color='k', lw=0); ax.axhline(0, color='k', lw=0.4); ax.axvline(0, color='k', lw=0.4); ax.set_xlabel('Remodelling effect of the target (z)'); ax.set_ylabel('Activity effect of the target (z)'); ax.set_title('%d targets; rho = %.2f, %s' % (len(d), rho, pfmt(p)), loc='left', fontsize=7)
    finish(fig, 'SuppFig_additional_panels', P)
