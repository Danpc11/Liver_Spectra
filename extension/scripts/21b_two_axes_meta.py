"""21b — Meta-analysis of the two-axis models estimated per cohort by step 21.

Reads the per-cohort coefficients (two_axes_per_cohort.pkl; keys U_fib, U_nas, A_fib, A_nas with _lfc and _se) and writes one table
per gene with the pooled effect, z, FDR and the robust call, using the single implementation in ext_common.dl_meta.

Usage: python 21b_two_axes_meta.py <repo_root> <geo_dir> <geo_series.pkl> <two_axes_per_cohort.pkl> <outdir>
Output: Table_D1_two_axes_meta_per_gene.csv, Table_D2_two_axes_summary.csv, two_axis_sets.pkl
"""
import os, sys, pickle
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from ext_common import COHORTS, NAMES, dl_meta

PER = pickle.load(open(sys.argv[4], 'rb')); OUT = sys.argv[5]; os.makedirs(OUT, exist_ok=True)
T, rows, sets = [], [], {}
for key in ['U_fib', 'U_nas', 'A_fib', 'A_nas']:
    r = dl_meta(PER, key, COHORTS); T.append(r.add_prefix(key + '_'))
    rows.append({'model': 'unadjusted' if key[0] == 'U' else 'composition-adjusted', 'axis': 'fibrosis stage' if key.endswith('fib') else 'NAS', 'genes tested': len(r),
                 'FDR < 0.05': int((r.q < 0.05).sum()), 'robust': int(r.robust.sum()), 'robust up': int((r.robust & (r.z > 0)).sum()), 'robust down': int((r.robust & (r.z < 0)).sum())})
    sets[key + '_up'] = list(r.index[r.robust & (r.z > 0)]); sets[key + '_dn'] = list(r.index[r.robust & (r.z < 0)])
D = pd.concat(T, axis=1); D.insert(0, 'gene_name', NAMES.reindex(D.index)); D.round(5).to_csv(f'{OUT}/Table_D1_two_axes_meta_per_gene.csv')
S = pd.DataFrame(rows); S.to_csv(f'{OUT}/Table_D2_two_axes_summary.csv', index=False); print(S.to_string(index=False))
pickle.dump(sets, open(f'{OUT}/two_axis_sets.pkl', 'wb')); print('DONE')
