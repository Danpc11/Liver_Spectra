"""Unit tests of the statistics shared by the extension (extension/scripts/ext_stats.py)."""
import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.meta_analysis import combine_effects
from statsmodels.stats.multitest import multipletests

import ext_stats as E


# ---------- Benjamini-Hochberg ----------
def test_bh_matches_statsmodels(rng):
    p = rng.uniform(size=500) ** 2
    np.testing.assert_allclose(E.bh(p), multipletests(p, method='fdr_bh')[1])


def test_bh_keeps_nan_in_place():
    p = np.array([0.01, np.nan, 0.04, 0.03, np.nan])
    q = E.bh(p)
    assert np.isnan(q[[1, 4]]).all()
    np.testing.assert_allclose(q[[0, 2, 3]], multipletests(p[[0, 2, 3]], method='fdr_bh')[1])


# ---------- DerSimonian-Laird ----------
def test_dl_scalar_matches_statsmodels(rng):
    b = rng.normal(0.4, 0.3, 8)
    se = rng.uniform(0.1, 0.3, 8)
    m, s, p = E.dl_scalar(b, se)
    ref = combine_effects(b, se ** 2, method_re='dl')
    assert m == pytest.approx(ref.mean_effect_re, rel=1e-10)
    assert s == pytest.approx(ref.sd_eff_w_re, rel=1e-10)
    assert p == pytest.approx(2 * stats.norm.sf(abs(m / s)))


def test_dl_scalar_without_heterogeneity_is_the_fixed_effect():
    b, se = np.full(5, 0.7), np.array([0.1, 0.2, 0.1, 0.3, 0.2])
    m, s, _ = E.dl_scalar(b, se)
    assert m == pytest.approx(0.7)
    assert s == pytest.approx(1 / np.sqrt((1 / se ** 2).sum()))


def test_dl_scalar_single_estimate():
    m, s, p = E.dl_scalar([0.5], [0.25])
    assert (m, s) == (pytest.approx(0.5), pytest.approx(0.25))
    assert p == pytest.approx(2 * stats.norm.sf(2.0))


def _per(lfc, se):
    """PER in the layout of the per-cohort pickles: {cohort: DataFrame with key_lfc and key_se}."""
    return {c: pd.DataFrame({'x_lfc': lfc[c], 'x_se': se[c]}) for c in lfc.columns}


@pytest.fixture
def per8():
    genes = ['strong', 'flipped', 'null', 'sparse']
    cohorts = [f'C{i}' for i in range(8)]
    lfc = pd.DataFrame(0.0, index=genes, columns=cohorts)
    se = pd.DataFrame(0.1, index=genes, columns=cohorts)
    lfc.loc['strong'] = 0.5
    lfc.loc['flipped'] = [0.8, 0.8, 0.8, 0.8, 0.8, 0.8, -0.3, -0.3]
    lfc.loc['null'] = [0.02, -0.03, 0.01, 0.0, -0.01, 0.02, -0.02, 0.01]
    lfc.loc['sparse'] = [0.5, 0.5, 0.5, 0.5, np.nan, np.nan, np.nan, np.nan]
    return _per(lfc, se), cohorts, lfc, se


def test_dl_meta_robust_rule(per8):
    PER, cohorts, _, _ = per8
    r = E.dl_meta(PER, 'x', cohorts)
    assert 'sparse' not in r.index, 'genes estimated in fewer than min_k cohorts are dropped'
    assert bool(r.loc['strong', 'robust'])
    assert not bool(r.loc['null', 'robust'])
    # significant pooled effect, but only 6 of 8 cohorts share its sign: the rule asks for k - 1
    assert r.loc['flipped', 'q'] < 0.05 and r.loc['flipped', 'same_sign'] == 6 and not bool(r.loc['flipped', 'robust'])
    assert set(r.columns) == {'lfc', 'z', 'q', 'k', 'same_sign', 'nominal', 'robust'}


def test_dl_meta_agrees_with_dl_scalar(per8):
    PER, cohorts, lfc, se = per8
    r = E.dl_meta(PER, 'x', cohorts)
    for g in ['flipped', 'null']:
        m, s, _ = E.dl_scalar(lfc.loc[g].values, se.loc[g].values)
        assert r.loc[g, 'lfc'] == pytest.approx(m)
        assert r.loc[g, 'z'] == pytest.approx(m / s)


def test_dl_meta_min_k(per8):
    PER, cohorts, _, _ = per8
    assert 'sparse' in E.dl_meta(PER, 'x', cohorts, min_k=4).index


# ---------- per-gene OLS ----------
def test_ols_genes_matches_statsmodels(rng):
    n = 50
    md = pd.DataFrame({'fib': rng.integers(0, 5, n).astype(float), 'nas': rng.integers(0, 8, n).astype(float),
                       'sexo': rng.choice(['F', 'M'], n)})
    L = pd.DataFrame(rng.standard_normal((4, n)) + 0.2 * md.fib.values, index=list('abcd'))
    out = E.ols_genes(L, md, ['fib', 'nas', 'sexo'], ['fib', 'nas', 'sexo_M'])
    X = sm.add_constant(pd.get_dummies(md, drop_first=True).astype(float))
    for g in L.index:
        fit = sm.OLS(L.loc[g].values, X).fit()
        for term in ['fib', 'nas', 'sexo_M']:
            assert out[term][0][g] == pytest.approx(fit.params[term], rel=1e-8)
            assert out[term][1][g] == pytest.approx(fit.bse[term], rel=1e-8)


# ---------- scores ----------
def test_zmat_standardises_rows_and_keeps_constant_rows(rng):
    L = pd.DataFrame(rng.normal(5, 2, (3, 20)))
    L.loc[3] = 4.0
    Z = E.zmat(L)
    np.testing.assert_allclose(Z.loc[[0, 1, 2]].mean(axis=1), 0, atol=1e-12)
    np.testing.assert_allclose(Z.loc[[0, 1, 2]].std(axis=1), 1)
    assert (Z.loc[3] == 0).all()


def test_zc():
    v = pd.Series([1.0, 2.0, 3.0, 6.0])
    assert E.zc(v).mean() == pytest.approx(0) and E.zc(v).std() == pytest.approx(1)


def test_set_score_ignores_missing_genes():
    Z = pd.DataFrame({'s1': [1.0, 3.0, -1.0], 's2': [0.0, 2.0, 1.0]}, index=['u1', 'u2', 'd1'])
    s = E.set_score(Z, ['u1', 'u2', 'absent'], ['d1'])
    assert s['s1'] == pytest.approx(3.0) and s['s2'] == pytest.approx(0.0)
    assert E.set_score(Z, ['u1'])['s1'] == pytest.approx(1.0)
