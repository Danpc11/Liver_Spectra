"""Loader shared by steps 55, 55b and 55c: GSE180474 (EPIC array) with quality control.

Quality control (as in the methods of the original study where the deposited matrix allows it):
    values with detection P > 0.05 are set to missing; samples with more than 1 % of such values are removed;
    probes of the general mask of Zhou et al. (cross-reactive, SNP at the extension base, non-unique mapping) are removed;
    autosomal CpG probes without any missing value are kept, and the least variable quarter is removed.
Samples of the same individual are averaged. The array (chip barcode, eight samples each) of the first sample of each
individual enters every model as a fixed effect.
"""
import os, gzip, numpy as np, pandas as pd


def load(SAMP, MANI, BED, CACHE, MAT=None, verbose=True):
    os.makedirs(CACHE, exist_ok=True)
    if not os.path.exists(f'{CACHE}/beta_qc.npy'):
        with gzip.open(MAT, 'rt') as f: cols = [c.strip('"') for c in f.readline().rstrip('\n').split(',')]
        bi = [i for i, c in enumerate(cols) if i > 0 and not c.startswith('Detection')]; assert all(cols[i + 1].startswith('Detection') for i in bi); ids, blocks, nfail = [], [], np.zeros(len(bi))
        for ch in pd.read_csv(MAT, chunksize=30000, index_col=0, dtype={0: str}):
            v = ch.values; b = v[:, [i - 1 for i in bi]].astype(np.float32); p = v[:, [i for i in bi]].astype(np.float32); bad = p > 0.05; nfail += bad.sum(0); b[bad] = np.nan; ids += list(ch.index); blocks.append(b)
            if verbose: print('read', len(ids), flush=True)
        np.save(f'{CACHE}/beta_qc.npy', np.vstack(blocks)); pd.Series(ids).to_csv(f'{CACHE}/probes.csv', index=False, header=False); pd.DataFrame({'column': [cols[i] for i in bi], 'values with detection P > 0.05': nfail.astype(int)}).to_csv(f'{CACHE}/columns_qc.csv', index=False)
    Bm = np.load(f'{CACHE}/beta_qc.npy', mmap_mode='r'); probes = pd.read_csv(f'{CACHE}/probes.csv', header=None)[0].values; cq = pd.read_csv(f'{CACHE}/columns_qc.csv'); columns = cq['column'].values; m = pd.read_csv(SAMP); assert len(m) == len(columns)
    man = pd.read_csv(MANI, sep='\t', usecols=['CpG_chrm', 'CpG_beg', 'Probe_ID']).drop_duplicates('Probe_ID').set_index('Probe_ID').reindex(probes)
    mk = pd.read_csv(MANI.replace('manifest.tsv.gz', 'mask.tsv.gz'), sep='\t', usecols=['Probe_ID', 'M_general']).drop_duplicates('Probe_ID').set_index('Probe_ID').M_general.reindex(probes); masked = (mk.astype(str).str.upper() == 'TRUE').values
    cg = np.array([p.startswith('cg') for p in probes]); failfrac = cq.iloc[:, 1].values / len(probes); okS = failfrac <= 0.01
    xi = np.where((man.CpG_chrm == 'chrX').values & cg)[0]; xb = np.asarray(Bm[xi]); xmid = np.nanmean((xb > 0.25) & (xb < 0.75), axis=0); pred = np.where(xmid > np.median(xmid[m.Sex == 'Female']) / 2 + np.median(xmid[m.Sex == 'Male']) / 2, 'Female', 'Male')
    auto = man.CpG_chrm.isin([f'chr{i}' for i in range(1, 23)]).values & cg; idx = np.where(auto & ~masked)[0]; B = np.asarray(Bm[idx], dtype=np.float32)[:, okS]; ok = ~np.isnan(B).any(axis=1); n_auto = int(auto.sum()); n_unmasked = len(idx); B = B[ok]; idx = idx[ok]; n_complete = len(idx)
    Mv = np.log2(np.clip(B, 0.005, 0.995) / (1 - np.clip(B, 0.005, 0.995))); del B; sd = Mv.std(axis=1); keep = sd >= np.quantile(sd, 0.25); Mv = Mv[keep]; idx = idx[keep]
    ms = m[okS].reset_index(drop=True); barcode = np.array([c.split('_')[0] for c in columns[okS]]); ind = ms['individual id'].astype(str).values; uniq = pd.unique(ind); W = np.zeros((len(ind), len(uniq)), np.float32)
    for j, u in enumerate(uniq): k = ind == u; W[k, j] = 1 / k.sum()
    Mv = Mv @ W; first = pd.Series(np.arange(len(ind))).groupby(ind, sort=False).first().loc[uniq].values; mi = ms.iloc[first].copy(); mi.index = uniq; adv = (mi['disease state'] != 'Grade0').astype(float).values
    chip = pd.get_dummies(pd.Series(barcode[first], index=uniq), drop_first=True).astype(float); chip = chip.loc[:, chip.sum() > 0]
    PK = man.iloc[idx].copy(); PK.columns = ['chr', 'pos']; PK['pos'] = PK.pos.astype(int)
    A = pd.read_csv(BED, sep='\t', header=None, names=['chr', 'start', 'end', 'name', 'types']).dropna(subset=['types']); one = A[~A.types.str.contains(',')]; ct = np.array([''] * len(PK), dtype=object)
    for ch, ii in PK.groupby('chr').indices.items():
        a = one[one.chr == ch].sort_values('start')
        if not len(a): continue
        p = PK.pos.values[ii]; i = np.searchsorted(a.start.values, p, side='right') - 1; okk = (i >= 0) & (a.end.values[np.maximum(i, 0)] >= p); ct[ii[okk]] = a.types.values[i[okk]]
    base = np.column_stack([np.ones(len(uniq)), (mi.Sex == 'Male').astype(float).values, mi.age.astype(float).values, mi.bmi.astype(float).fillna(mi.bmi.astype(float).median()).values, chip.values])
    qc = {'samples in the series': len(m), 'sex from X-chromosome probes agrees with the series record (%)': round(100 * (pred == m.Sex.values).mean(), 1), 'chip ids of the record that map to one array barcode (%)': round(100 * (pd.Series([c.split('_')[0] for c in columns]).groupby(m['chip id'].values).nunique() == 1).mean(), 1),
          'values with detection P > 0.05 (% of all)': round(100 * cq.iloc[:, 1].sum() / (len(probes) * len(columns)), 3), 'samples with more than 1 % of such values (removed)': int((~okS).sum()), 'autosomal CpG probes': n_auto, 'after the general probe mask': n_unmasked,
          'without any value failing detection': n_complete, 'after removing the least variable quarter': len(idx), 'individuals': len(uniq), 'advanced fibrosis': int(adv.sum()), 'arrays (fixed effects)': chip.shape[1] + 1}
    return dict(Mv=Mv, PK=PK, ct=ct, mi=mi, adv=adv, base=base, uniq=uniq, qc=qc)
