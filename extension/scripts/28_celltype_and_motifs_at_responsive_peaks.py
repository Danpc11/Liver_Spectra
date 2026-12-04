"""28 — Cell type and sequence motifs of the H3K27ac peaks that respond to disease activity (peaks from step 26, GSE267119).

(1) Cell type: overlap with the consensus accessible regions of a liver single-nucleus multiome (GSE296875, 39 donors; each region
    is annotated with the cell types in which it is accessible).
(2) Motifs: JASPAR CORE vertebrate matrices for a panel of liver and stress factors scanned over the peak sequences (Ensembl, GRCh38).
    Sets: 250 peaks with the strongest gain with NAS, 250 with the strongest loss, 500 background peaks matched on mean signal decile
    and on promoter status (TSS +/- 1 kb). A peak has a motif when its best log-odds score reaches 85 % of the matrix's score range.

Run inside a cell that has loaded the sci-bio-gene-protein-lookup and sci-bio-gene-regulation kernels.
Usage: sys.argv = [_, <h3k27ac_peaks.pkl>, <GSE296875 peaks bed.gz>, <cache_dir>, <outdir>]
"""
import os, sys, pickle, numpy as np, pandas as pd
from scipy import stats
PKF, BED, CACHE, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True); os.makedirs(CACHE, exist_ok=True)
PK = pd.read_pickle(PKF); PK['dec'] = pd.qcut(PK.mean_log2, 10, labels=False)
import pyannotables as pa
g = pa.tables()['homo_sapiens-GRCh38-ensembl100']; g = pd.DataFrame({'gene_id': g.index, 'chr': 'chr' + g.Chromosome.astype(str).values, 'start': g.Start.values, 'end': g.End.values, 'strand': g.Strand.astype(str).values, 'bt': g.gene_biotype.values}).drop_duplicates('gene_id')
g = g[g.bt == 'protein_coding']; g['tss'] = np.where(g.strand.isin(['1', '+', '1.0']), g.start, g.end)
PK['promoter'] = False
for ch, pk in PK.groupby('chr'):
    t = np.sort(g.loc[g.chr == ch, 'tss'].values)
    if not len(t): continue
    i = np.searchsorted(t, pk.start.values - 1000); PK.loc[pk.index, 'promoter'] = (i < len(t)) & (t[np.minimum(i, len(t) - 1)] <= pk.end.values + 1000)
gain = PK[(PK.nas_q < 0.05) & (PK.nas_t > 0)].sort_values('nas_t', ascending=False).head(250); loss = PK[(PK.nas_q < 0.05) & (PK.nas_t < 0)].sort_values('nas_t').head(250)
pool = PK[(PK.nas_p > 0.3)]; fg = pd.concat([gain, loss]); bg = []
for (d, p), n in fg.groupby(['dec', 'promoter']).size().items():
    p_ = pool[(pool.dec == d) & (pool.promoter == p)]; bg.append(p_.sample(min(len(p_), n), random_state=int(d) * 2 + int(p) + 11))
bg = pd.concat(bg); SETS = {'gained with NAS': gain, 'lost with NAS': loss, 'background': bg}
print({k: (len(v), 'promoter share %.2f' % v.promoter.mean(), 'median log2 signal %.2f' % v.mean_log2.median()) for k, v in SETS.items()}, '| all peaks promoter share %.2f' % PK.promoter.mean(), flush=True)

# ---------- (1) cell type ----------
A = pd.read_csv(BED, sep='\t', header=None, names=['chr', 'start', 'end', 'name', 'types']); CT = sorted({t for x in A.types.dropna() for t in x.split(',')}); print('multiome regions', len(A), '| cell types', CT, flush=True)
ann = {}
for ch, pk in PK.groupby('chr'):
    a = A[A.chr == ch].sort_values('start')
    if not len(a): continue
    s, e, ty = a.start.values, a.end.values, a.types.fillna('').values; emax = np.maximum.accumulate(e)
    for pid, ps, pe in zip(pk.index, pk.start.values, pk.end.values):
        j = np.searchsorted(s, pe, side='right'); i = np.searchsorted(emax, ps, side='left'); hit = set()
        for k in range(i, j):
            if e[k] >= ps and s[k] <= pe: hit.update(ty[k].split(','))
        ann[pid] = hit - {''}
PK['accessible_in'] = pd.Series({k: ','.join(sorted(v)) for k, v in ann.items()}); PK['accessible_in'] = PK.accessible_in.fillna('')
SETS = {k: PK.loc[v.index] for k, v in SETS.items()}
ALLS = dict(SETS); ALLS['all gained (FDR < 0.05)'] = PK[(PK.nas_q < 0.05) & (PK.nas_t > 0)]; ALLS['all lost (FDR < 0.05)'] = PK[(PK.nas_q < 0.05) & (PK.nas_t < 0)]; ALLS['all peaks'] = PK
ALLS['fibrosis gained (top 250)'] = PK[(PK.fib_q < 0.05) & (PK.fib_t > 0)].sort_values('fib_t', ascending=False).head(250); ALLS['fibrosis lost (top 250)'] = PK[(PK.fib_q < 0.05) & (PK.fib_t < 0)].sort_values('fib_t').head(250)
rows = []
for k, v in ALLS.items():
    acc = v.accessible_in; r_ = {'peak set': k, 'peaks': len(v), 'accessible in any cell type (%)': round(100 * (acc != '').mean(), 1), 'hepatocyte only (%)': round(100 * (acc == 'Hepatocytes').mean(), 1), 'no hepatocyte, other cell type (%)': round(100 * ((acc != '') & ~acc.str.contains('Hepatocytes')).mean(), 1)}
    for c in CT: r_[f'{c} (%)'] = round(100 * acc.str.contains(c).mean(), 1)
    rows.append(r_)
E1 = pd.DataFrame(rows)
allp = PK.accessible_in
for k in ['gained with NAS', 'lost with NAS', 'all gained (FDR < 0.05)', 'all lost (FDR < 0.05)', 'fibrosis gained (top 250)', 'fibrosis lost (top 250)']:
    v = ALLS[k].accessible_in; ref = SETS['background'].accessible_in if k in ('gained with NAS', 'lost with NAS') else allp
    for lab, f in [('hepatocyte only', lambda x: x == 'Hepatocytes'), ('no hepatocyte, other cell type', lambda x: (x != '') & ~x.str.contains('Hepatocytes'))]:
        a, b = int(f(v).sum()), int(f(ref).sum()); o, p = stats.fisher_exact([[a, len(v) - a], [b, len(ref) - b]]); E1.loc[E1['peak set'] == k, f'{lab}: odds ratio vs reference'] = round(o, 2); E1.loc[E1['peak set'] == k, f'{lab}: P'] = p
E1.to_csv(f'{OUT}/Table_E1_cell_type_of_responsive_peaks.csv', index=False); pd.set_option('display.width', 260, 'display.max_columns', 40, 'display.max_rows', 200); print(E1.T.to_string(), flush=True)

# ---------- (2) motifs ----------
sf = f'{CACHE}/seqs.pkl'; SEQ = pickle.load(open(sf, 'rb')) if os.path.exists(sf) else {}
allq = pd.concat(SETS.values()); n = 0
for pid, r in allq.iterrows():
    if pid in SEQ: continue
    try:
        a = ensembl_sequence(region=f"{r.chr[3:]}:{int(r.start)}-{int(r.end)}"); SEQ[pid] = a['seq'].upper() if a.get('found', True) and a.get('seq') else None  # noqa: F821
    except Exception as ex:
        msg = str(ex)[:200]; print('ERR', pid, type(ex).__name__, msg, flush=True)
        if 'Nothing was sent' in msg or 'NetworkRefused' in type(ex).__name__: break
        SEQ[pid] = None
    n += 1
    if n % 100 == 0: pickle.dump(SEQ, open(sf, 'wb')); print('sequences', n, flush=True)
pickle.dump(SEQ, open(sf, 'wb'))
mf = f'{CACHE}/jaspar.pkl'
if os.path.exists(mf): MAT = pickle.load(open(mf, 'rb'))
else:
    L = jaspar_list_matrices(collection='CORE', tax_group='vertebrates', version='latest', max_rows=5000)['matrices']  # noqa: F821
    WANT = ['HNF4A', 'HNF4G', 'RXRA', 'FOXA1', 'FOXA2', 'CEBPA', 'CEBPB', 'HNF1A', 'ONECUT1', 'PPARA::RXRA', 'NR1H4', 'NR1H4::RXRA', 'NR1I3', 'NR1H3::RXRA', 'THRB', 'NR3C1', 'KLF15', 'FOXO1', 'SREBF1', 'SREBF2', 'MLXIPL', 'MLX', 'USF1', 'TEAD1', 'TEAD4',
            'FOS::JUN', 'FOSL2', 'JUND', 'ATF3', 'MAFF', 'MAFK', 'NFE2L2', 'ATF4', 'CREB1', 'NFIL3', 'ESRRA', 'NR2F2', 'STAT5A', 'STAT3', 'E2F4', 'SP1', 'YY1', 'CTCF', 'GABPA', 'ELF1', 'NRF1', 'RELA', 'IRF1', 'SPI1', 'TCF7L2', 'NFIA', 'PPARG', 'PPARG::RXRA', 'HLF', 'DBP', 'XBP1']
    by = {}
    for m_ in L: by.setdefault(m_['name'].upper(), m_['matrix_id'])
    MAT = {}
    for w in WANT:
        if w.upper() in by:
            rec = jaspar_get_matrix(by[w.upper()]); MAT[w] = (by[w.upper()], np.array([rec['pfm'][b] for b in 'ACGT'], float))  # noqa: F821
    pickle.dump(MAT, open(mf, 'wb'))
print('matrices', len(MAT), sorted(MAT), flush=True)
IDX = np.full(256, 4, dtype=np.int8)
for i, b in enumerate('ACGT'): IDX[ord(b)] = i


def best(seq, pwm):
    x = IDX[np.frombuffer(seq.encode(), dtype=np.uint8)]; L_ = pwm.shape[1]
    if len(x) < L_: return np.nan
    P5 = np.vstack([pwm, np.full((1, L_), pwm.min(axis=0))]); rc = P5[[3, 2, 1, 0, 4]][:, ::-1]
    w = np.lib.stride_tricks.sliding_window_view(x, L_); ar = np.arange(L_)
    return max(P5[w, ar].sum(1).max(), rc[w, ar].sum(1).max())


rows, per = [], {}
ids = {k: [i for i in v.index if SEQ.get(i)] for k, v in SETS.items()}; print('peaks with sequence', {k: len(v) for k, v in ids.items()}, flush=True)
for nm, (mid, pfm) in MAT.items():
    pr = (pfm + 0.8 / 4) / (pfm.sum(0) + 0.8); pwm = np.log2(pr / 0.25); lo, hi = pwm.min(0).sum(), pwm.max(0).sum(); thr = lo + 0.85 * (hi - lo)
    sc = {k: np.array([best(SEQ[i], pwm) for i in v]) for k, v in ids.items()}; per[nm] = sc
    b = int((sc['background'] >= thr).sum()); nb = len(sc['background']); r_ = {'motif': nm, 'JASPAR id': mid, 'width': pfm.shape[1], 'background peaks with motif (%)': round(100 * b / nb, 1)}
    for k in ['gained with NAS', 'lost with NAS']:
        a = int((sc[k] >= thr).sum()); na = len(sc[k]); o, p = stats.fisher_exact([[a, na - a], [b, nb - b]]); r_[f'{k}: peaks with motif (%)'] = round(100 * a / na, 1); r_[f'{k}: odds ratio'] = round(o, 2); r_[f'{k}: P'] = p
        r_[f'{k}: best-score shift P (Mann-Whitney)'] = stats.mannwhitneyu(sc[k], sc['background']).pvalue
    a, c_ = int((sc['gained with NAS'] >= thr).sum()), int((sc['lost with NAS'] >= thr).sum()); o, p = stats.fisher_exact([[a, len(sc['gained with NAS']) - a], [c_, len(sc['lost with NAS']) - c_]]); r_['gained vs lost: odds ratio'] = round(o, 2); r_['gained vs lost: P'] = p
    rows.append(r_)
T = pd.DataFrame(rows)
for k in ['gained with NAS: P', 'lost with NAS: P', 'gained vs lost: P']:
    p = T[k].values; o = np.argsort(p); q = np.empty(len(p)); r = p[o] * len(p) / (np.arange(len(p)) + 1); q[o] = np.minimum(np.minimum.accumulate(r[::-1])[::-1], 1); T[k.replace(': P', ': FDR')] = q
T.to_csv(f'{OUT}/Table_E2_JASPAR_motifs_at_NAS_responsive_peaks.csv', index=False)
c = ['motif', 'background peaks with motif (%)', 'gained with NAS: peaks with motif (%)', 'gained with NAS: odds ratio', 'gained with NAS: FDR', 'lost with NAS: peaks with motif (%)', 'lost with NAS: odds ratio', 'lost with NAS: FDR', 'gained vs lost: odds ratio', 'gained vs lost: FDR']
S = T[c].copy(); S.columns = ['motif', 'bg %', 'G %', 'G OR', 'G FDR', 'L %', 'L OR', 'L FDR', 'GvL OR', 'GvL FDR']; print(S.sort_values('GvL OR').to_string(index=False), flush=True)
PK.loc[allq.index, ['chr', 'start', 'end', 'nas_t', 'nas_q', 'fib_t', 'promoter', 'accessible_in']].assign(peak_set=np.repeat(list(SETS), [len(v) for v in SETS.values()])).to_csv(f'{OUT}/Table_E3_peak_sets.csv')
print('DONE', flush=True)
