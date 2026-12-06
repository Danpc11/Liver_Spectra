"""The numbers quoted in the documentation are those of the shipped tables.

The main pipeline has its own audit (scripts/audit_numbers.py, 81 checks), run here on the shipped tables. The extension
numbers below are the headline counts of the primary model (extension/results/primary) and of the steps that the
manuscript figures draw from.
"""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
EXT = ROOT / 'extension' / 'results'


def test_main_pipeline_audit_passes(tmp_path):
    out = tmp_path / 'audit.csv'
    r = subprocess.run([sys.executable, 'audit_numbers.py'], cwd=ROOT / 'scripts', capture_output=True, text=True,
                       env={**os.environ, 'LS_AUDIT_OUT': str(out)})
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    checks = pd.read_csv(out)
    assert len(checks) >= 81 and checks.ok.all()


@pytest.fixture(scope='module')
def d1():
    return pd.read_csv(EXT / 'primary/b21/Table_D1_two_axes_meta_per_gene.csv', index_col=0)


def test_primary_model_robust_counts(d1):
    counts = {k: int(d1[f'{k}_robust'].astype(bool).sum()) for k in ['U_fib', 'A_fib', 'U_nas', 'A_nas']}
    assert counts == {'U_fib': 1567, 'A_fib': 61, 'U_nas': 579, 'A_nas': 440}
    assert len(d1) == 13213


def test_primary_model_summary_agrees_with_the_per_gene_table(d1):
    s = pd.read_csv(EXT / 'primary/b21/Table_D2_two_axes_summary.csv')
    key = {('unadjusted', 'fibrosis stage'): 'U_fib', ('unadjusted', 'NAS'): 'U_nas',
           ('composition-adjusted', 'fibrosis stage'): 'A_fib', ('composition-adjusted', 'NAS'): 'A_nas'}
    for _, r in s.iterrows():
        k = key[(r.model, r.axis)]
        rob = d1[f'{k}_robust'].astype(bool)
        assert r.robust == rob.sum()
        assert r['robust up'] == (rob & (d1[f'{k}_z'] > 0)).sum()
        assert r['FDR < 0.05'] == (d1[f'{k}_q'] < 0.05).sum()


def test_robust_label_follows_its_rule(d1):
    """robust = FDR < 0.05, same sign in at least k - 1 cohorts, nominal with that sign in at least 3 (ext_stats.dl_meta)."""
    for k in ['U_fib', 'A_fib', 'U_nas', 'A_nas']:
        rule = (d1[f'{k}_q'] < 0.05) & (d1[f'{k}_same_sign'] >= d1[f'{k}_k'] - 1) & (d1[f'{k}_nominal'] >= 3)
        assert (rule == d1[f'{k}_robust'].astype(bool)).all(), k


def test_permutation_nulls():
    t = pd.read_csv(EXT / 'rerun/b50/Table_RV9_null_summary_100_draws.csv')
    assert (t.permutations == 100).all() and (t.observed == 440).all()
    assert (t['draws >= observed'] == 0).all()
    np.testing.assert_allclose(t['empirical P (1 + draws >= observed) / 101'], 1 / 101, atol=1e-4)
    assert t['max'].max() == 131


def test_independent_measurement_of_composition():
    t = pd.read_csv(EXT / 'rerun/b63/Table_SN6_attenuation_with_estimated_fractions.csv')
    left = t.set_index(['composition term in the model', 'effect'])['effect left (slope of adjusted z on unadjusted z)']
    quoted = {('marker scores', 'stage'): 0.23, ('marker scores', 'NAS'): 0.81,      # Fig. 1H and extension/README.md
              ('estimated fractions', 'stage'): 0.28, ('estimated fractions', 'NAS'): 0.83}
    for k, v in quoted.items():
        assert left[k] == pytest.approx(v, abs=0.006), k


def test_repositioning_candidates():
    t = pd.read_csv(EXT / 'rerun/b64/Table_RP2_repositioning_candidates_per_target.csv')
    n = t.groupby('component').size().to_dict()
    assert n == {'activity': 20, 'remodelling': 40}
    outside = t[t['of them, outside oncology'] > 0].groupby('component').size().to_dict()
    assert outside == {'activity': 17, 'remodelling': 32}


@pytest.mark.parametrize('number', ['1,567', '440', '13,213'])
def test_headline_numbers_are_in_the_readme(number):
    assert number in (ROOT / 'README.md').read_text()


@pytest.mark.network
def test_open_targets_client_answers():
    sys.path.insert(0, str(ROOT / 'extension' / 'scripts'))
    from ext_opentargets import open_targets_graphql
    r = open_targets_graphql('query{ target(ensemblId:"ENSG00000151090"){ approvedSymbol } }')
    assert r['data']['target']['approvedSymbol'] == 'THRB'


@pytest.mark.slow
def test_step_01_and_21b_reproduce_the_primary_meta_analysis(tmp_path):
    """End to end on shipped inputs: step 01 (raw counts to intermediates) and step 21b (meta-analysis of the per-cohort fits of
    the primary model) reproduce extension/results/primary/b21 exactly. About 15 s; runs step 01 in place, which rewrites
    results/intermediate (ignored by git) and Table_S1 (identical)."""
    r = subprocess.run([sys.executable, '01_prepare_expression.py'], cwd=ROOT / 'scripts', capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-3000:]
    out = tmp_path / 'b21'
    (tmp_path / 'geo').mkdir()
    r = subprocess.run([sys.executable, str(ROOT / 'extension/scripts/21b_two_axes_meta.py'), str(ROOT), str(tmp_path / 'geo'),
                        str(ROOT / 'extension/metadata/geo_series.pkl'), str(ROOT / 'extension/intermediate/primary_per_cohort.pkl'),
                        str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-3000:]
    new = pd.read_csv(out / 'Table_D1_two_axes_meta_per_gene.csv', index_col=0)
    old = pd.read_csv(EXT / 'primary/b21/Table_D1_two_axes_meta_per_gene.csv', index_col=0)
    pd.testing.assert_frame_equal(new, old)
    pd.testing.assert_frame_equal(pd.read_csv(out / 'Table_D2_two_axes_summary.csv'), pd.read_csv(EXT / 'primary/b21/Table_D2_two_axes_summary.csv'))


def test_estimator_sensitivity_starts_from_the_primary_counts():
    t = pd.read_csv(EXT / 'rerun/b66/Table_ME1_robust_genes_by_estimator.csv')
    dl = t[t.estimator == 'DL'].set_index('model')['robust genes'].to_dict()
    assert sorted(dl.values()) == sorted([1567, 61, 579, 440])


@pytest.mark.slow
def test_step_66_reproduces_its_tables(tmp_path):
    r = subprocess.run([sys.executable, str(ROOT / 'extension/scripts/66_meta_analysis_estimator_sensitivity.py'),
                        str(ROOT / 'extension/intermediate/primary_per_cohort.pkl'), str(EXT / 'rerun/b57/Table_ST3_per_cohort.csv'),
                        str(tmp_path)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-3000:]
    for t in ['Table_ME1_robust_genes_by_estimator.csv', 'Table_ME2_hinge_by_estimator.csv']:
        pd.testing.assert_frame_equal(pd.read_csv(tmp_path / t), pd.read_csv(EXT / 'rerun/b66' / t))
    # ME3 has two header rows (component | estimator, statistic): read them as such, so the values are compared as numbers.
    # The last digits differ between platforms (macOS and Linux numerical libraries), hence the tolerance.
    t = 'Table_ME3_per_gene_REML_HK.csv.gz'
    new, old = (pd.read_csv(d / t, header=[0, 1], index_col=0) for d in (tmp_path, EXT / 'rerun/b66'))
    pd.testing.assert_frame_equal(new, old, check_exact=False, rtol=1e-9, atol=1e-12)


def test_repositioning_drug_names_are_whole():
    """Salts are merged, drug names are not cut (up to ext-v0.34.0 METHYLENE BLUE was shown as METHYLENE)."""
    t = pd.read_csv(EXT / 'rerun/b64/Table_RP2_repositioning_candidates_per_target.csv')
    names = {n.strip() for x in t['approved drugs'].dropna() for n in x.replace(' ...', '').split(';')}
    assert 'METHYLENE BLUE' in names and 'METHYLENE' not in names
    assert not [n for n in names if n.split()[-1] in {'HYDROCHLORIDE', 'SODIUM', 'MESYLATE', 'SULFATE', 'ANHYDROUS'}]
