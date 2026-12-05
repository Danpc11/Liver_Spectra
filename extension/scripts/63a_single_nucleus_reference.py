"""63a — Preparation of the single-nucleus tables used by step 63 (run once; needs about 8 GB of disk and memory).

    (1) GSE212837_all_data_labeled_processed.h5ad (unpacked): raw counts added over the nuclei of each class and donor; classes
        of the authors merged into hepatocyte, cholangiocyte, endothelium, stellate cell and immune; profile per class in counts
        per million and the 60 genes with the largest fold over the other classes (class CPM above 20; no mitochondrial or
        ribosomal-protein genes).
    (2) GSE202379_RAW.tar (unpacked: one raw count table per sample): nuclei with 500 counts or more; each nucleus takes the
        class whose reference profile correlates best with it over the union of the marker genes (log1p of counts per 10,000,
        centred); immune nuclei are split into myeloid and lymphoid by the mean of canonical genes. Output: nuclei per class and
        sample with the sample record of GEO, and hepatocyte counts added per sample.
Usage: python 63a_single_nucleus_reference.py <GSE212837 .h5ad> <dir with the GSE202379 count tables> <GSE202379 series record .json (geo_get_series)> <outdir>
Output: ref_profiles_cpm.csv.gz, ref_markers.json, ref_nuclei_per_group.csv, g202_nuclei_per_sample.csv, g202_pseudobulk_hepatocyte_per_sample.csv.gz
"""
import sys, os, json, numpy as np, pandas as pd, h5py
H5, G202, REC, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
f = h5py.File(H5, 'r'); dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else x for x in a])
cat = lambda k: dec(f['obs'][k]['categories'][:])[f['obs'][k]['codes'][:]]
ct, donor, flt, batch = cat('celltype_pred'), cat('Donor'), cat('Dataset Filter Name'), cat('batch_name'); genes = dec(f['raw/var/_index'][:]); print(pd.crosstab(ct, flt).to_string()); print(pd.Series(donor).value_counts().to_dict()); print(pd.Series(batch).value_counts().to_dict()); print(genes[:8], len(genes))
ip = f['raw/X/indptr'][:]; n = len(ct); grp = pd.factorize(pd.Series(ct) + '|' + pd.Series(donor)); G = np.zeros((len(grp[1]), len(genes)), np.float64); D, I = f['raw/X/data'], f['raw/X/indices']
print('max value', float(D[:200000].max()), 'integers', bool(np.allclose(D[:200000], np.round(D[:200000]))))
step = 4000
for a in range(0, n, step):
    b = min(n, a + step); d = D[ip[a]:ip[b]]; ix = I[ip[a]:ip[b]]; rows = np.repeat(grp[0][a:b], np.diff(ip[a:b + 1])); np.add.at(G, (rows, ix), d)
P = pd.DataFrame(G.T, index=genes, columns=grp[1]); nn = pd.Series(grp[0]).map(dict(enumerate(grp[1]))).value_counts(); nn.to_csv(f'{OUT}/ref_nuclei_per_group.csv'); print(P.shape, P.sum().round().head(12).to_dict())
MAIN = {'CentralHep': 'Hepatocyte', 'InterHep': 'Hepatocyte', 'PortalHep': 'Hepatocyte', 'Cholangiocyte': 'Cholangiocyte', 'PortalEndo': 'Endothelium', 'cvLSECs': 'Endothelium', 'Stellate': 'Stellate cell', 'NKTcell': 'Immune'}
cls = pd.Series([MAIN[c.split('|')[0]] for c in P.columns], index=P.columns); R = P.T.groupby(cls.values).sum().T; R = R / R.sum() * 1e6; R = R[~R.index.duplicated()]
mk = {}
for c in R.columns:
    o = R.drop(columns=c).max(axis=1); lfc = np.log2((R[c] + 1) / (o + 1)); ok = (R[c] > 20) & ~R.index.str.startswith(('MT-', 'RPL', 'RPS')); mk[c] = list(lfc[ok].sort_values(ascending=False).index[:60])
print({c: v[:10] for c, v in mk.items()}); U = sorted(set(sum(mk.values(), []))); C = np.log1p(R.loc[U] / 100); C = C - C.mean()   # centroids on log1p(CP10k)
MY = ['CD163', 'CD68', 'MARCO', 'CSF1R', 'C1QA', 'C1QB', 'VSIG4', 'CD14', 'LYZ', 'MS4A7', 'CD5L', 'TREM2', 'ITGAX', 'FCGR3A']; LY = ['CD3E', 'CD3D', 'CD2', 'CD247', 'NKG7', 'IL7R', 'CD96', 'PTPRC', 'THEMIS', 'SKAP1', 'BCL11B', 'MS4A1', 'CD79A', 'IKZF3']
rec = json.load(open(REC)); meta = {}
for s in rec['samples']:
    ch = {c['tag']: c['value'] for c in s['characteristics']}; f_ = [x.split('/')[-1] for x in s['supplementary_files'] if 'raw_counts' in x]; meta[s['accession']] = {**ch, 'title': s['title'], 'file': f_[0] if f_ else None}
M = pd.DataFrame(meta).T; print(M[['disease status', 'saf score', 'patient id']].value_counts().head(40).to_string()); rows, PB = [], {}
for gsm, m in M.iterrows():
    X = pd.read_csv(os.path.join(G202, m.file), index_col=0); X = X[~X.index.duplicated()]; tot = X.sum(); X = X.loc[:, tot >= 500]; tot = X.sum(); L = np.log1p(X.reindex(U).fillna(0) / tot * 1e4); L = L - L.mean()
    cor = pd.DataFrame({c: [np.corrcoef(L[b].values, C[c].values)[0, 1] for b in L.columns] for c in C.columns}, index=L.columns); lab = cor.idxmax(axis=1); N = np.log1p(X / tot * 1e4); im = lab == 'Immune'
    if im.any(): my = N.reindex(MY).fillna(0).loc[:, im].mean(); ly = N.reindex(LY).fillna(0).loc[:, im].mean(); lab[im] = np.where(my > ly, 'Myeloid', 'Lymphoid')
    vc = lab.value_counts(); rows.append({'sample': gsm, **m.to_dict(), 'nuclei': len(lab), **vc.to_dict(), 'median counts': float(tot.median()), 'median top correlation': float(cor.max(axis=1).median())})
    for c in vc.index: PB[(gsm, c)] = X.loc[:, lab == c].sum(axis=1)
    print(gsm, m['saf score'], len(lab), vc.to_dict(), flush=True)
T = pd.DataFrame(rows).fillna({c: 0 for c in ['Hepatocyte', 'Cholangiocyte', 'Endothelium', 'Stellate cell', 'Myeloid', 'Lymphoid']}); T.to_csv(f'{OUT}/g202_nuclei_per_sample.csv', index=False); Hh = pd.DataFrame(PB).xs('Hepatocyte', axis=1, level=1); Hh = Hh[~Hh.index.duplicated()]; Hh[Hh.sum(axis=1) > 0].astype(int).to_csv(f'{OUT}/g202_pseudobulk_hepatocyte_per_sample.csv.gz'); json.dump(mk, open(f'{OUT}/ref_markers.json', 'w')); R.round(3).to_csv(f'{OUT}/ref_profiles_cpm.csv.gz'); print('DONE')
