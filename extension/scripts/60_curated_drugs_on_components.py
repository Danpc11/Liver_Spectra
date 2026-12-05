"""60 — A curated list of drugs for MASH on the two components.

Step 46 takes every drug with a target in Open Targets and shows, per target, the first drug listed. This step takes a short list
of drugs that define the clinical landscape (extension/metadata/curated_mash_drugs.csv: approved, in phase 3, in phase 2, used
off-label, stopped or not approved), with their principal targets, and gives for each target its effect in the primary model:
composition (stage, not adjusted) and activity (NAS, composition-adjusted), z over eight cohorts and the robust label.
A target that is a marker gene of the cell-type scores is not tested in the primary model (the marker genes are left out by design) and has
no estimate; a target below the expression filter of the cohorts has none either; the table says which. Nothing is tested here: the table
places each drug. The list holds the drugs developed for MASH and drugs directed at the fibrotic niche, most of them tested in other diseases.
The status column is curated from the literature and trial registries; check it against the registries before submission.

Usage: python 60_curated_drugs_on_components.py <primary Table_D1> <curated_mash_drugs.csv> <Table_E0 of block 5> <outdir> [repo_root]
Output: Table_T9_curated_drugs_on_components.csv
"""
import os, re, sys
import numpy as np, pandas as pd
D1, CUR, E0, OUT = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True); MK = None
if len(sys.argv) > 5:
    sys.path.insert(0, os.path.join(sys.argv[5], 'scripts')); from common import MARKERS; MK = re.compile('|'.join('(?:%s)' % p for p in MARKERS.values()))
G = pd.read_csv(D1, index_col=0).drop_duplicates('gene_name').set_index('gene_name'); C = pd.read_csv(CUR); E = pd.read_csv(E0); rows = []
ot = E.assign(d=E.drug.str.upper()).groupby('d').symbol.apply(lambda s: set(s.astype(str)))
for _, r in C.iterrows():
    for t in r.targets.split(';'):
        g = G.loc[t] if t in G.index else None; cz, az = (g.U_fib_z, g.A_nas_z) if g is not None else (np.nan, np.nan); names = [n.strip().upper() for n in r.drug.replace(' or ', ';').split(';')]
        place = ('marker gene of the cell-type scores, not tested' if MK is not None and MK.match(t) else 'below the expression filter') if g is None else ('composition' if bool(g.U_fib_robust) else '') + (' and ' if bool(g.U_fib_robust) and bool(g.A_nas_robust) else '') + ('activity' if bool(g.A_nas_robust) else '') or ('nominal: ' + ('composition' if abs(cz) >= abs(az) else 'activity') if max(abs(cz), abs(az)) >= 1.96 else 'neither')
        inh = not r.action.startswith('agonist'); z = cz if abs(np.nan_to_num(cz)) >= abs(np.nan_to_num(az)) else az
        rows.append({'drug': r.drug, 'status': r.status, 'target': t, 'action': r.action, 'composition z (stage, not adjusted)': cz, 'activity z (NAS, composition-adjusted)': az, 'robust gene of the composition component': bool(g.U_fib_robust) if g is not None else np.nan, 'robust gene of the activity component': bool(g.A_nas_robust) if g is not None else np.nan,
                     'component of the target': place, 'drug action against the larger effect': ('yes' if (inh and z > 0) or (not inh and z < 0) else 'no') if g is not None and max(abs(cz), abs(az)) >= 1.96 else '', 'drug-target pair in the Open Targets table': any(t in ot.get(n, set()) for n in names), 'basis of the status': r['basis of the status']})
T9 = pd.DataFrame(rows); T9.round(2).to_csv(f'{OUT}/Table_T9_curated_drugs_on_components.csv', index=False); pd.set_option('display.width', 250, 'display.max_columns', 20); print(T9.drop(columns=['basis of the status']).round(2).to_string(index=False))
print('\ntargets by component and status'); print(pd.crosstab(T9.status, T9['component of the target']).to_string()); print('DONE')
