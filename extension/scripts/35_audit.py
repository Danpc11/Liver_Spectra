"""35 — Audit of the extension: circularity, false-positive rate of the robust call, inputs and software versions.

(1) Leave-one-cohort-out gene sets: genes are selected in seven cohorts and every claim is tested in the eighth. The modules behind
    H (M2 - M1) and I (M3) are also built without the held-out cohort (ext_common.modules_from); a fold in which the rule does not
    find four modules gives no H or I, and the table states how many folds enter each row. The modules of step 31 are not used.
(2) Permutation null: NAS is permuted within each cohort and the composition-adjusted OLS model and the meta-analysis are repeated.
(3) SHA-256 of every input file and versions of the packages in use.

Usage: python 35_audit.py <repo_root> <geo_dir> <geo_series.pkl> <two_axes_per_cohort.pkl> <activity_modules.pkl> <outdir> [n_permutations=30] [more input folders ...]
Output: Table_Z2_leave_one_cohort_out_gene_sets.csv, Table_Z3_permutation_null_robust_genes.csv, Table_Z4_input_manifest_sha256.csv, environment_versions.json
"""
import os, sys, pickle, glob, json, hashlib
os.environ['LS_ROOT'], os.environ['LS_GEO'], os.environ['LS_SERIES'] = sys.argv[1:4]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
import importlib.metadata as im
from ext_common import COHORTS, MARKERS, GEO, dl_meta, dl_scalar, ols_genes, design_covariates, set_score, zc, modules_from

PER0 = pickle.load(open(sys.argv[4], 'rb')); MOD = pickle.load(open(sys.argv[5], 'rb'))['MOD']; OUT = sys.argv[6]; NPERM = int(sys.argv[7]) if len(sys.argv) > 7 else 30; os.makedirs(OUT, exist_ok=True)
CACHE = {acc: design_covariates(acc) for acc in COHORTS}

# ---------- (1) leave-one-cohort-out gene sets ----------
rows = []
for test in COHORTS:
    c7 = [c for c in COHORTS if c != test]; a = dl_meta(PER0, 'A_nas', c7); f = dl_meta(PER0, 'U_fib', c7); up = set(a.index[a.robust & (a.z > 0)]); dn = set(a.index[a.robust & (a.z < 0)]); L, Z, md, cov = CACHE[test]
    MF = modules_from(PER0, c7); sc = {'A': zc(set_score(Z, up, dn)), 'C': zc(set_score(Z, f.index[f.robust & (f.z > 0)], f.index[f.robust & (f.z < 0)])), 'nas': md.nas, 'stage': md.fib - 1}
    if MF is not None: sc['H'] = zc(set_score(Z, MF[2], MF[1])); sc['I'] = zc(set_score(Z, MF[3]))
    d = pd.DataFrame(sc); d = d[d.stage >= 0]; d['adv'] = (d.stage >= 3).astype(int); r_ = {'cohort': test}; print(test, 'fold modules:', None if MF is None else {k: len(v) for k, v in MF.items()}, flush=True)
    for k in [k for k in ['H', 'I', 'A', 'C'] if k in d]:
        r = smf.ols(f'{k} ~ nas + stage', d).fit(); r_[k + ' ~ NAS'] = (r.params['nas'], r.bse['nas']); r_[k + ' ~ stage'] = (r.params['stage'], r.bse['stage'])
    if 'H' in d: r = smf.ols('H ~ nas + adv', d).fit(); r_['H ~ F3-4 at equal NAS'] = (r.params['adv'], r.bse['adv']); r = smf.ols('H ~ nas + adv + C', d).fit(); r_['H ~ F3-4 at equal NAS, adjusted for C'] = (r.params['adv'], r.bse['adv'])
    rows.append(r_)
LO = pd.DataFrame(rows); out = []
for k in ['H ~ NAS', 'H ~ stage', 'I ~ NAS', 'I ~ stage', 'A ~ NAS', 'A ~ stage', 'C ~ NAS', 'C ~ stage', 'H ~ F3-4 at equal NAS', 'H ~ F3-4 at equal NAS, adjusted for C']:
    if k not in LO: continue
    v = [x for x in LO[k] if isinstance(x, tuple)]; b = np.array([x[0] for x in v]); B, _, P = dl_scalar(b, [x[1] for x in v]); out.append({'claim, genes and modules selected in the other seven cohorts': k, 'pooled beta': round(B, 3), 'P': float('%.3g' % P), 'cohorts with the pooled sign': '%d/%d' % ((np.sign(b) == np.sign(B)).sum(), len(b)), 'folds that enter': len(b)})
Z2 = pd.DataFrame(out); Z2.to_csv(f'{OUT}/Table_Z2_leave_one_cohort_out_gene_sets.csv', index=False); print(Z2.to_string(index=False), flush=True)

# ---------- (2) permutation null ----------
rng = np.random.default_rng(2026)


def fit(perm):
    P_ = {}
    for acc in COHORTS:
        L, Z, md, cov = CACHE[acc]; md2 = md.copy()
        if perm: md2['nas'] = rng.permutation(md2.nas.values)
        o = ols_genes(L, md2, cov + list(MARKERS) + ['ieg', 'fib', 'nas'], ['nas']); P_[acc] = pd.DataFrame({'M_nas_lfc': o['nas'][0], 'M_nas_se': o['nas'][1]})
    r = dl_meta(P_, 'M_nas', COHORTS); return int(r.robust.sum()), int((r.q < 0.05).sum())


Z3 = pd.DataFrame([('observed', *fit(False))] + [('permutation %d' % (i + 1), *fit(True)) for i in range(NPERM)], columns=['labels', 'robust genes', 'genes with FDR < 0.05'])
Z3.to_csv(f'{OUT}/Table_Z3_permutation_null_robust_genes.csv', index=False); print(Z3.head(1).to_string(index=False), '| permutations: median', Z3['robust genes'][1:].median(), 'max', Z3['robust genes'][1:].max(), flush=True)

# ---------- (3) inputs and versions ----------
man = []
for d_ in [GEO] + sys.argv[8:]:
    for f in sorted(glob.glob(d_ + '/*')):
        if os.path.isfile(f):
            h = hashlib.sha256()
            with open(f, 'rb') as fh:
                for ch in iter(lambda: fh.read(1 << 20), b''): h.update(ch)
            man.append({'folder': os.path.basename(os.path.normpath(d_)), 'file': os.path.basename(f), 'bytes': os.path.getsize(f), 'sha256': h.hexdigest()})
pd.DataFrame(man).to_csv(f'{OUT}/Table_Z4_input_manifest_sha256.csv', index=False)
vers = {'python': sys.version.split()[0]}
for p in ['numpy', 'pandas', 'scipy', 'statsmodels', 'pydeseq2', 'scikit-learn', 'matplotlib', 'pyannotables']:
    try: vers[p] = im.version(p)
    except Exception: vers[p] = 'not installed'
json.dump(vers, open(f'{OUT}/environment_versions.json', 'w'), indent=1); print(vers); print('DONE')
