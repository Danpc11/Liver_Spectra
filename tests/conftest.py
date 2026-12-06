"""Shared fixtures of the test suite.

The tests need only the files shipped in the repository (raw counts, metadata, generated tables and figures); none of them
downloads data or runs a pipeline step. Tests marked `network` query public APIs and run only with LS_NETWORK_TESTS=1.
"""
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / 'scripts'
EXT = ROOT / 'extension'
EXT_SCRIPTS = EXT / 'scripts'

for p in (SCRIPTS, EXT_SCRIPTS):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))


def pytest_configure(config):
    config.addinivalue_line('markers', 'network: queries a public API (run with LS_NETWORK_TESTS=1)')
    config.addinivalue_line('markers', 'slow: runs pipeline steps on the shipped inputs (deselect with -m "not slow")')


def pytest_collection_modifyitems(config, items):
    if os.environ.get('LS_NETWORK_TESTS') == '1':
        return
    skip = pytest.mark.skip(reason='network test; set LS_NETWORK_TESTS=1 to run it')
    for item in items:
        if 'network' in item.keywords:
            item.add_marker(skip)


@pytest.fixture(scope='session')
def root():
    return ROOT


@pytest.fixture(scope='session')
def rng():
    import numpy as np
    return np.random.default_rng(20261205)
