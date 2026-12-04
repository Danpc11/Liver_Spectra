"""36 — Sample size of a trial by fibrosis endpoint, under the two-indicator measurement model of step 34.

Model. Latent fibrosis burden F ~ N(0, 1), stable between biopsies (argument; 0.96 with step 21, 0.91 with the primary model); treatment lowers F by delta SD. Each biopsy gives two
readings: the composition score (continuous, reliability = persistence / stability) and the histological stage (ordinal: a noisy
continuous reading cut at the quantiles of the stage distribution of the paired cohort). Patients are enrolled on a reading of F2-F3.
The error of staging is calibrated in three ways:
    A  to the untreated pairs of GSE193066 (ordinal test-retest between biopsies)
    B  to placebo-controlled trials (share of placebo patients who improve >= 1 stage; default 0.18)
    C  to the repeated biopsies of ATLAS without surgery (step 45; Spearman 0.58), which includes true change over 2.6 years
Without treatment the latent burden still changes between biopsies in each patient (correlation = stability; with 0.91 the change
has SD 0.42 latent SD), so "no treatment" in Table_T2 is not "no change".
Endpoints: >= 1-stage improvement (two proportions), change in stage and change in composition score (ANCOVA on the baseline reading).
n per arm for 80% power, two-sided alpha 0.05, from one large simulated trial per scenario.
The numbers are projections conditional on the model: Table_T3 varies the reliability of the score, the share of the treatment effect
that the score registers, and uses the reliability of the 20-gene panel of step 37.

Usage: python 36_endpoint_sample_size.py <Table_W6_untreated_pairs_per_patient.csv> <outdir> [placebo_rate=0.18] [panel_persistence: Table_P3 of step 37 ON THE SAME MODEL; 0.62 with the primary model, 0.70 with the fits of step 21] [atlas_retest=0.58] [stability=0.96; 0.91 with the primary model]
Calibration C rests on 30 patients of whom 3 started at F2-F3; Table_T4 repeats it at the limits of the 95 % interval of that
correlation (optional arguments 7 and 8; 0.28 and 0.79). A limit that the model cannot reach is reported as such.
Output: Table_T1_sample_size_by_endpoint.csv, Table_T2_model_check_untreated_pairs.csv, Table_T3_sensitivity_score_reliability_and_responsiveness.csv, Table_T4_sensitivity_ATLAS_calibration.csv
"""
import os, sys, numpy as np, pandas as pd
from scipy import stats, optimize

F = pd.read_csv(sys.argv[1], index_col=0); OUT = sys.argv[2]; PLACEBO = float(sys.argv[3]) if len(sys.argv) > 3 else 0.18; os.makedirs(OUT, exist_ok=True)
STAB = float(sys.argv[6]) if len(sys.argv) > 6 else 0.96; ATLAS_R = float(sys.argv[5]) if len(sys.argv) > 5 else 0.58; pp = pd.concat([F.S0, F.S1]).value_counts(normalize=True).sort_index(); LEV = pp.index.values.astype(int); THR = stats.norm.ppf(np.cumsum(pp.values)[:-1])
OBS_R = stats.spearmanr(F.S0, F.S1)[0]; REL_C = stats.spearmanr(F.C0, F.C1)[0] / STAB; za, zb = stats.norm.ppf(0.975), stats.norm.ppf(0.8)


def sim(rel_s, rel_c, delta, N=400000, enrol=(2, 3), seed=1, resp=1.0):
    """resp: share of the true treatment effect that the composition score registers (1 = moves as true fibrosis does)."""
    r = np.random.default_rng(seed); F0 = r.standard_normal(N); arm = r.integers(0, 2, N); base1 = STAB * F0 + np.sqrt(1 - STAB ** 2) * r.standard_normal(N); F1 = base1 - delta * arm
    obs = lambda v, rel: np.sqrt(rel) * v + np.sqrt(1 - rel) * r.standard_normal(N)
    s0 = LEV[np.digitize(obs(F0, rel_s), THR)]; s1 = LEV[np.digitize(obs(F1, rel_s), THR)]; c0 = obs(F0, rel_c); c1 = obs(base1 - resp * delta * arm, rel_c); k = np.isin(s0, enrol)
    return dict(s0=s0[k], s1=s1[k], c0=c0[k], c1=c1[k], arm=arm[k])


def retest(x):
    d = sim(x, REL_C, 0, N=200000, enrol=tuple(LEV)); return stats.spearmanr(d['s0'], d['s1'])[0]


def placebo(x):
    d = sim(x, REL_C, 0, N=200000); return (d['s1'] <= d['s0'] - 1).mean()


def ancova(y1, y0, arm):
    X = np.column_stack([np.ones(len(arm)), arm, y0]); b = np.linalg.lstsq(X, y1, rcond=None)[0]; return abs(b[1]), (y1 - X @ b).std()


def n_per_arm(d):
    a = d['arm'] == 1; imp = d['s1'] <= d['s0'] - 1; p1, p0 = imp[a].mean(), imp[~a].mean(); pb = (p1 + p0) / 2
    nb = (za * np.sqrt(2 * pb * (1 - pb)) + zb * np.sqrt(p1 * (1 - p1) + p0 * (1 - p0))) ** 2 / (p1 - p0) ** 2
    ds, ss = ancova(d['s1'].astype(float), d['s0'].astype(float), d['arm']); dc, sc = ancova(d['c1'], d['c0'], d['arm'])
    return p0, p1, nb, 2 * (za + zb) ** 2 * ss ** 2 / ds ** 2, 2 * (za + zb) ** 2 * sc ** 2 / dc ** 2


CAL = {'A: test-retest of staging as in the untreated pairs (%.2f)' % OBS_R: optimize.brentq(lambda x: retest(x) - OBS_R, 0.02, 0.98, xtol=1e-3),
       'B: placebo improvement as in trials (%.0f%%)' % (100 * PLACEBO): optimize.brentq(lambda x: placebo(x) - PLACEBO, 0.05, 0.995, xtol=1e-3),
       }
TOP = retest(0.995)   # ordinal test-retest that the model gives with error-free staging: a calibration target above it cannot be met
if ATLAS_R < TOP: CAL['C: test-retest of staging as in ATLAS without surgery (%.2f)' % ATLAS_R] = optimize.brentq(lambda x: retest(x) - ATLAS_R, 0.02, 0.995, xtol=1e-3)
else: print('calibration C skipped: a test-retest of %.2f is above what the model gives with error-free staging (%.2f)' % (ATLAS_R, TOP))
rows, chk = [], []
for lab, rs in CAL.items():
    d = sim(rs, REL_C, 0, enrol=tuple(LEV))
    chk.append({'calibration': lab, 'latent-scale reliability of staging': round(rs, 2), 'ordinal test-retest': round(stats.spearmanr(d['s0'], d['s1'])[0], 2), 'all patients, no treatment: improved (%)': round(100 * (d['s1'] < d['s0']).mean()),
                'worsened (%)': round(100 * (d['s1'] > d['s0']).mean()), 'improved from F1 / F2 / F3 (%)': ' / '.join(str(round(100 * (d['s1'][d['s0'] == s] < s).mean())) for s in (1, 2, 3)), 'enrolled F2-F3, placebo improved (%)': round(100 * placebo(rs))})
    for delta in [0.25, 0.5, 0.75]:
        p0, p1, nb, ns, nc = n_per_arm(sim(rs, REL_C, delta))
        rows.append({'calibration of staging error': lab, 'true effect (latent SD)': delta, 'placebo improved >=1 stage (%)': round(100 * p0, 1), 'treated improved >=1 stage (%)': round(100 * p1, 1), 'n per arm: >=1-stage improvement': int(np.ceil(nb)),
                     'n per arm: change in stage, ANCOVA': int(np.ceil(ns)), 'n per arm: composition score, ANCOVA': int(np.ceil(nc)), 'fold saving vs >=1-stage': round(nb / nc, 1)})
chk.append({'calibration': 'observed in the %d untreated pairs' % len(F), 'ordinal test-retest': round(OBS_R, 2), 'all patients, no treatment: improved (%)': round(100 * (F.S1 < F.S0).mean()), 'worsened (%)': round(100 * (F.S1 > F.S0).mean()),
            'improved from F1 / F2 / F3 (%)': ' / '.join('%d of %d' % ((F.S1[F.S0 == s] < s).sum(), (F.S0 == s).sum()) for s in (1, 2, 3))})
T1 = pd.DataFrame(rows); T1.to_csv(f'{OUT}/Table_T1_sample_size_by_endpoint.csv', index=False); T2 = pd.DataFrame(chk); T2.to_csv(f'{OUT}/Table_T2_model_check_untreated_pairs.csv', index=False)
rsB = list(CAL.values())[1]; rows = []; PANEL = float(sys.argv[4]) if len(sys.argv) > 4 else 0.62   # persistence of the 20-gene composition panel in the untreated pairs (step 37)
for lab, rc, resp in [('full score, reliability at the lower bound', 0.55, 1.0), ('full score', 0.70, 1.0), ('full score, point estimate', round(REL_C, 2), 1.0), ('full score', 0.95, 1.0),
                      ('full score, point estimate, score registers half of the effect', round(REL_C, 2), 0.5), ('20-gene panel (persistence %.2f)' % PANEL, round(PANEL / STAB, 2), 1.0),
                      ('20-gene panel, score registers half of the effect', round(PANEL / STAB, 2), 0.5)]:
    p0, p1, nb, ns, nc = n_per_arm(sim(rsB, rc, 0.5, resp=resp))
    rows.append({'scenario (calibration B, true effect 0.5 SD)': lab, 'reliability of the composition score': rc, 'share of the effect registered by the score': resp, 'n per arm: >=1-stage improvement': int(np.ceil(nb)), 'n per arm: composition score': int(np.ceil(nc)), 'fold saving': round(nb / nc, 1)})
T3 = pd.DataFrame(rows); T3.to_csv(f'{OUT}/Table_T3_sensitivity_score_reliability_and_responsiveness.csv', index=False)
LO, HI = (float(sys.argv[7]) if len(sys.argv) > 7 else 0.28), (float(sys.argv[8]) if len(sys.argv) > 8 else 0.79); rows = []; top = TOP
for lab, r_ in [('lower limit', LO), ('point estimate', ATLAS_R), ('upper limit', HI)]:
    if r_ >= top: rows.append({'test-retest of staging in ATLAS': f'{r_} ({lab})', 'latent-scale reliability of staging': 'not attainable: with error-free staging the model gives %.2f' % top}); continue
    rs = optimize.brentq(lambda x: retest(x) - r_, 0.02, 0.995, xtol=1e-3); p0, p1, nb, ns, nc = n_per_arm(sim(rs, REL_C, 0.5))
    rows.append({'test-retest of staging in ATLAS': f'{r_} ({lab})', 'latent-scale reliability of staging': round(rs, 2), 'placebo improved >=1 stage (%)': round(100 * p0, 1), 'n per arm: >=1-stage improvement': int(np.ceil(nb)), 'n per arm: composition score': int(np.ceil(nc)), 'fold saving': round(nb / nc, 1)})
T4 = pd.DataFrame(rows); T4.to_csv(f'{OUT}/Table_T4_sensitivity_ATLAS_calibration.csv', index=False)
pd.set_option('display.width', 250, 'display.max_colwidth', 60); print(T4.to_string()); print(T2.T.to_string()); print(T1.to_string()); print(T3.to_string()); print('DONE')
