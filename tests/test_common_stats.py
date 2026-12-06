"""Unit tests of the shared helpers of the main pipeline (scripts/common.py)."""
import re

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy.signal.windows import dpss

import common as C


# ---------- constants ----------
def test_stage_order_is_monotone():
    assert [C.ORDER_MAP[s] for s in C.STAGES] == list(range(6))
    assert C.ORDER_MAP['Control'] == C.ORDER_MAP['Normal'] == 0


def test_chromosomes_and_bands():
    assert C.CHR[:22] == [str(i) for i in range(1, 23)] and C.CHR[-1] == 'X'
    assert all(a < b for a, b in zip(C.BANDS, C.BANDS[1:]))


# ---------- positional grid (shipped in data/raw/grid) ----------
@pytest.fixture(scope='module')
def grid():
    return C.load_grid()


def test_grid_is_a_valid_layout(grid):
    assert grid.gene_id.is_unique
    assert not grid.duplicated(['chr', 'grid_index']).any(), 'two genes share one slot of the grid'
    assert (grid.grid_index >= 1).all()
    assert set(C.CHR) <= set(grid.chr)


def test_grid_size_is_stable(grid):
    # union of the five per-cohort grid files; a change here changes every positional spectrum
    assert len(grid) == 16218


def test_chrom_lengths(grid):
    L = C.chrom_lengths(grid)
    assert set(L) == set(C.CHR)
    for c, n in L.items():
        assert n == grid[grid.chr == c].grid_index.max()


# ---------- whitening and spectra ----------
def test_whiten_matrix_flattens_a_power_law():
    n = 256
    k = np.arange(1, n // 2 + 1)
    P = np.outer(k.astype(float) ** -1.3, [1.0, 2.0, 5.0])
    W = C.whiten_matrix(P, n)
    np.testing.assert_allclose(W.mean(axis=0), 1.0)
    np.testing.assert_allclose(W, 1.0, rtol=1e-6)


def _synthetic_layout(n=128):
    keep = pd.DataFrame([(c, i, f'g{c}_{i}') for c in C.CHR for i in range(1, n + 1)], columns=['chr', 'grid_index', 'gene_id'])
    return keep, {c: n for c in C.CHR}


@pytest.mark.parametrize('multitaper', [False, True])
def test_spectra_recovers_a_positional_period(rng, multitaper):
    n, k0 = 128, 8
    keep, N = _synthetic_layout(n)
    pos = keep.grid_index.values
    signal = np.sin(2 * np.pi * k0 * pos / n)
    mat = pd.DataFrame(np.column_stack([signal + 0.3 * rng.standard_normal(len(keep)) for _ in range(3)]),
                       index=keep.gene_id, columns=['s1', 's2', 's3'])
    tapers = {n: dpss(n, 2.5, 4)} if multitaper else None
    S = C.spectra(mat, keep, N, tapers=tapers)
    assert S.shape == (len(C.CHR) * (n // 2), 3)
    chr1 = S.loc['1']
    # the periodogram puts the peak on k0; tapers spread it over the bandwidth (NW = 2.5 bins)
    tol = 2 if multitaper else 0
    assert ((chr1.idxmax() - k0).abs() <= tol).all()
    # shuffling the gene order (the null of the pipeline) removes the peak
    S0 = C.spectra(mat, keep, N, tapers=tapers, rng=np.random.default_rng(1))
    assert S0.loc[('1', k0)].mean() < 0.2 * chr1.loc[k0].mean()


# ---------- linear models ----------
def _meta(rng, n=60):
    return pd.DataFrame({'cohorte': rng.choice(['A', 'B', 'C'], n), 'sexo': rng.choice(['F', 'M'], n),
                         'orden': rng.integers(0, 6, n)}, index=[f's{i}' for i in range(n)])


def test_design_columns(rng):
    M = _meta(rng)
    D = C.design(M, M.index)
    assert list(D.columns) == ['const', 'cohorte_B', 'cohorte_C', 'sexoM', 'orden']
    extra = pd.DataFrame({'hep': rng.standard_normal(len(M))}, index=M.index)
    assert list(C.design(M, M.index, extra).columns)[-1] == 'hep'


def test_ols_t_matches_statsmodels(rng):
    M = _meta(rng)
    D = C.design(M, M.index)
    Y = rng.standard_normal((len(M), 5)) + 0.3 * D[['orden']].values
    t, df = C.ols_t(Y, D)
    for j in range(Y.shape[1]):
        fit = sm.OLS(Y[:, j], D.values).fit()
        assert t[j] == pytest.approx(fit.tvalues[list(D.columns).index('orden')], rel=1e-8)
        assert df == fit.df_resid


def test_acf_by_chr(rng):
    phi, n = 0.6, 4000
    x = np.zeros(n)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + rng.standard_normal()
    r = C.acf_by_chr([x[:2000], x[2000:]], lags=(1, 2))
    assert r[0] == pytest.approx(phi, abs=0.05)
    assert r[1] == pytest.approx(phi ** 2, abs=0.06)
    assert abs(C.acf_by_chr([rng.standard_normal(4000)], lags=(1,))[0]) < 0.05


# ---------- marker sets ----------
CANONICAL = {'Hepatocito': 'ALB', 'HSC': 'COL1A1', 'Colangiocito': 'KRT19', 'Macrofago': 'CD68', 'Linfocito': 'CD3E', 'Endotelio': 'PECAM1'}


@pytest.mark.parametrize('cell, gene', CANONICAL.items())
def test_canonical_marker_matches_only_its_cell_type(cell, gene):
    hits = [k for k, p in C.MARKERS.items() if re.match(p, gene)]
    assert hits == [cell]


def test_marker_gene_counts_on_the_grid(grid):
    """Pins the genes that each marker pattern selects on the shipped grid.

    The hepatocyte and stellate patterns have no closing anchor, so they also match genes that start with a listed symbol
    (TF matches TFRC and TFEB; HP matches HPRT1; TGFB1 matches TGFB1I1). Every released number uses these sets; if the
    patterns are changed on purpose, update the counts here together with the regenerated tables.
    """
    names = grid.gene_name.astype(str)
    counts = {k: int(names.str.match(p).sum()) for k, p in C.MARKERS.items()}
    assert counts == {'Hepatocito': 198, 'HSC': 69, 'Colangiocito': 34, 'Macrofago': 54, 'Linfocito': 43, 'Endotelio': 45}
