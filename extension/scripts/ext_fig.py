"""Layout helpers shared by the figure scripts of the extension (59b, 60b): the style of the main figures (step 58), axes placed
in inches, aligned panel letters and an audit of overlaps. Step 58 carries its own copy of AX and finish."""
import os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 7.5, 'axes.titlesize': 7.5, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.direction': 'out', 'ytick.direction': 'out', 'legend.frameon': False, 'axes.titlelocation': 'left', 'savefig.dpi': 400, 'pdf.fonttype': 42})
WIDTH = 7.2; VERM, BLUE, ORANGE, GREEN, PINK, SKY, GREY = '#D55E00', '#0072B2', '#E69F00', '#009E73', '#CC79A7', '#56B4E9', '#8c8c8c'
pfmt = lambda p: ('P = %.2g' % p) if p >= 1e-4 else ('P = %.0e' % p).replace('e-0', 'e-')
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


def finish(fig, name, panels, OUT):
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


