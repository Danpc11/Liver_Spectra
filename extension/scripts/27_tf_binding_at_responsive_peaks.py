"""27 — Transcription factors bound at H3K27ac peaks that respond to disease activity.

Peaks from step 26 (GSE267119). Three sets: the 250 peaks with the strongest gain with NAS (FDR < 0.05), the 250 with the strongest
loss, and 500 background peaks matched on mean signal decile and promoter status. For every peak, the transcription factors with an
ENCODE ChIP-seq cluster overlapping it (UCSC track encRegTfbsClustered, hg38; all ENCODE cell types pooled). Fisher exact test per factor.

Run inside a cell that has loaded the sci-bio-gene-regulation kernel (ucsc_tfbs_clusters).
Usage: exec with sys.argv = [_, <h3k27ac_peaks.pkl>, <Table_C2_H3K27ac_per_gene.csv>, <cache.pkl>, <outdir>]
"""
import os, sys, pickle, numpy as np, pandas as pd
from scipy import stats
PKF, C2F, CACHE, OUT = sys.argv[1:5]
PK = pd.read_pickle(PKF); rng = np.random.default_rng(7)
PK['dec'] = pd.qcut(PK.mean_log2, 10, labels=False); PK['width'] = PK.end - PK.start
gain = PK[(PK.nas_q < 0.05) & (PK.nas_t > 0)].sort_values('nas_t', ascending=False).head(250); loss = PK[(PK.nas_q < 0.05) & (PK.nas_t < 0)].sort_values('nas_t').head(250)
pool = PK[(PK.nas_p > 0.3) & ~PK.index.isin(gain.index.union(loss.index))]; fg = pd.concat([gain, loss]); bg = []
for d, n in fg.dec.value_counts().items():
    p_ = pool[pool.dec == d]; bg.append(p_.sample(min(len(p_), n), random_state=int(d) + 1))
bg = pd.concat(bg); SETS = {'gained with NAS': gain, 'lost with NAS': loss, 'background': bg}
print({k: (len(v), round(float(v.mean_log2.median()), 2), int(v.width.median())) for k, v in SETS.items()}, flush=True)
res = pickle.load(open(CACHE, 'rb')) if os.path.exists(CACHE) else {}
allp = pd.concat(SETS.values()); n = 0
for pid, r in allp.iterrows():
    if pid in res: continue
    try:
        a = ucsc_tfbs_clusters(r.chr, int(r.start), int(r.end), genome='hg38', max_rows=2000); res[pid] = sorted(set(a['factors']))  # noqa: F821
    except Exception as e:
        msg = str(e)[:200]; print('ERR', pid, type(e).__name__, msg, flush=True)
        if 'Nothing was sent' in msg or 'NetworkRefused' in type(e).__name__: break
        res[pid] = None
    n += 1
    if n % 50 == 0: pickle.dump(res, open(CACHE, 'wb')); print('queried', n, flush=True)
pickle.dump(res, open(CACHE, 'wb'))
got = {k: [res[i] for i in v.index if res.get(i) is not None] for k, v in SETS.items()}; print('peaks with an answer', {k: len(v) for k, v in got.items()}, '| median factors per peak', {k: int(np.median([len(x) for x in v])) for k, v in got.items()}, flush=True)
tfs = sorted({t for v in got.values() for x in v for t in x}); rows = []
nb = len(got['background'])
for t in tfs:
    b = sum(t in x for x in got['background']); r_ = {'factor': t, 'background peaks bound (%)': round(100 * b / nb, 1)}
    for k in ['gained with NAS', 'lost with NAS']:
        a = sum(t in x for x in got[k]); na = len(got[k]); o, p = stats.fisher_exact([[a, na - a], [b, nb - b]]); r_[f'{k}: peaks bound (%)'] = round(100 * a / na, 1); r_[f'{k}: odds ratio'] = round(o, 2); r_[f'{k}: P'] = p
    g_, l_ = sum(t in x for x in got['gained with NAS']), sum(t in x for x in got['lost with NAS']); o, p = stats.fisher_exact([[g_, len(got['gained with NAS']) - g_], [l_, len(got['lost with NAS']) - l_]]); r_['gained vs lost: odds ratio'] = round(o, 2); r_['gained vs lost: P'] = p
    rows.append(r_)
T = pd.DataFrame(rows)
for k in ['gained with NAS: P', 'lost with NAS: P', 'gained vs lost: P']:
    p = T[k].values; o = np.argsort(p); q = np.empty(len(p)); r = p[o] * len(p) / (np.arange(len(p)) + 1); q[o] = np.minimum(np.minimum.accumulate(r[::-1])[::-1], 1); T[k.replace(': P', ': FDR')] = q
T.to_csv(f'{OUT}/Table_C6_ENCODE_TF_binding_at_NAS_responsive_peaks.csv', index=False)
pd.set_option('display.width', 250, 'display.max_columns', 30, 'display.max_rows', 200)
c = ['factor', 'background peaks bound (%)', 'gained with NAS: peaks bound (%)', 'gained with NAS: odds ratio', 'gained with NAS: FDR', 'lost with NAS: peaks bound (%)', 'lost with NAS: odds ratio', 'lost with NAS: FDR', 'gained vs lost: odds ratio', 'gained vs lost: FDR']
print('factors', len(T)); print('enriched at gained peaks'); print(T[T['gained with NAS: odds ratio'] > 1].sort_values('gained with NAS: P')[c].head(25).to_string(index=False))
print('enriched at lost peaks'); print(T[T['lost with NAS: odds ratio'] > 1].sort_values('lost with NAS: P')[c].head(25).to_string(index=False))
print('gained vs lost'); print(T.sort_values('gained vs lost: P')[c].head(30).to_string(index=False))
# genes next to the responsive peaks
C2 = pd.read_csv(C2F, index_col=0); print('DONE', flush=True)
