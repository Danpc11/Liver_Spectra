"""Integrity of the repository as released: code compiles, launchers point at existing files, documentation links resolve,
metadata agree with each other, and the shipped tables can be read."""
import py_compile
import re
import subprocess
from pathlib import Path

import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def tracked_files():
    try:
        out = subprocess.run(['git', 'ls-files'], cwd=ROOT, capture_output=True, text=True, check=True).stdout.split('\n')
        return [ROOT / f for f in out if f]
    except (OSError, subprocess.CalledProcessError):
        return [p for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts]


# ---------- code ----------
PY = sorted(list((ROOT / 'scripts').glob('*.py')) + list((ROOT / 'extension' / 'scripts').glob('*.py'))
            + list((ROOT / 'extension' / 'asrun').glob('*.py')))


@pytest.mark.parametrize('path', PY, ids=lambda p: str(p.relative_to(ROOT)))
def test_python_compiles(path, tmp_path):
    py_compile.compile(str(path), cfile=str(tmp_path / 'x.pyc'), doraise=True)


def test_makefile_steps_exist():
    mk = (ROOT / 'Makefile').read_text()
    steps = re.search(r'STEPS := (.*?)\n\n', mk, re.S).group(1).replace('\\', ' ').split()
    assert len(steps) >= 19
    missing = [s for s in steps if not (ROOT / 'scripts' / f'{s}.py').exists()]
    assert not missing
    for target in re.findall(r'for s in ([0-9a-z_ ]+); do', mk):
        assert all((ROOT / 'scripts' / f'{s}.py').exists() for s in target.split())


def test_extension_launcher_points_at_existing_files():
    sh = (ROOT / 'extension' / 'run_extension.sh').read_text()
    scripts = set(re.findall(r'\$S/([0-9A-Za-z_]+\.py)', sh))
    assert len(scripts) >= 40
    assert not [s for s in scripts if not (ROOT / 'extension' / 'scripts' / s).exists()]
    shipped = set(re.findall(r'\$HERE/((?:results|metadata|intermediate)/[^\s}"]+)', sh))
    assert not [p for p in shipped if not (ROOT / 'extension' / p).exists()]


def test_extension_steps_of_the_launcher_are_all_documented():
    readme = (ROOT / 'extension' / 'README.md').read_text()
    numbers = {re.match(r'(\d+[a-z]?)_', p.name).group(1) for p in (ROOT / 'extension' / 'scripts').glob('[0-9]*.py')}
    undocumented = sorted(n for n in numbers if not re.search(rf'\b(step|steps|Step)?\s*{n}\b', readme))
    assert not undocumented


def test_fetch_inputs_matches_the_input_manifest():
    sh = (ROOT / 'extension' / 'fetch_inputs.sh').read_text()
    fetched = set(re.findall(r'^g \S+ (\S+) \w+$', sh, re.M)) | {'GSE83452_series_matrix.txt.gz'}
    manifest = set(pd.read_csv(ROOT / 'extension/results/rerun/b35/Table_Z4_input_manifest_sha256.csv').file)
    assert fetched <= manifest, f'fetched but without a checksum: {sorted(fetched - manifest)}'


# ---------- documentation ----------
DOCS = ['README.md', 'extension/README.md', 'CHANGELOG.md']


@pytest.mark.parametrize('doc', DOCS)
def test_markdown_links_resolve(doc):
    text = (ROOT / doc).read_text()
    links = re.findall(r'\]\(([^)#\s]+)(?:#[^)]*)?\)', text)
    base = (ROOT / doc).parent
    assert not [ln for ln in links if not ln.startswith(('http://', 'https://', 'mailto:')) and not (base / ln).exists()]


def test_readme_anchors_resolve():
    text = (ROOT / 'README.md').read_text()
    slug = lambda h: re.sub(r'[^\w\- ]', '', h.strip().lower()).replace(' ', '-')
    anchors = {slug(h) for h in re.findall(r'^#+ (.+)$', text, re.M)}
    assert not [a for a in re.findall(r'\]\(#([^)]+)\)', text) if a not in anchors]


def test_supplementary_tables_of_the_manifest_exist():
    """Every table id in the README data manifest (S1, S2a-e, ...) has a CSV in results/tables."""
    text = (ROOT / 'README.md').read_text()
    section = text.split('#### C. Generated tables')[1].split('###')[0]
    ids = []
    for cell in re.findall(r'^\| (S[0-9][^|]*?) \|', section, re.M):
        for part in re.split(r',\s*', cell):
            m = re.fullmatch(r'S(\d+)([a-z])?(?:[–-]([a-z]))?', part.strip())
            assert m, part
            num, a, b = m.groups()
            ids += [f'S{num}'] if a is None else [f'S{num}{chr(c)}' for c in range(ord(a), ord(b or a) + 1)]
    tables = {p.name for p in (ROOT / 'results' / 'tables').glob('Table_S*.csv')}
    missing = [i for i in ids if not any(t.startswith(f'Table_{i}_') for t in tables)]
    assert len(ids) >= 80 and not missing


# ---------- metadata ----------
@pytest.fixture(scope='module')
def citation():
    return yaml.safe_load((ROOT / 'CITATION.cff').read_text())


def test_citation_is_complete(citation):
    for key in ('cff-version', 'message', 'title', 'version', 'date-released', 'authors', 'license', 'repository-code'):
        assert citation.get(key), key
    assert all(a.get('family-names') and a.get('given-names') for a in citation['authors'])
    assert sum('email' in a for a in citation['authors']) >= 1
    for a in citation['authors']:
        if 'orcid' in a:
            assert re.fullmatch(r'https://orcid.org/\d{4}-\d{4}-\d{4}-\d{3}[\dX]', a['orcid'])


def test_citation_version_is_the_latest_changelog_entry(citation):
    first = re.search(r'^## (v\d+\.\d+\.\d+)\b', (ROOT / 'CHANGELOG.md').read_text(), re.M).group(1)
    assert str(citation['version']) == first


def test_changelog_covers_every_extension_tag():
    text = (ROOT / 'CHANGELOG.md').read_text()
    try:
        tags = subprocess.run(['git', 'tag', '--list', 'ext-v*'], cwd=ROOT, capture_output=True, text=True, check=True).stdout.split()
    except (OSError, subprocess.CalledProcessError):
        pytest.skip('no git metadata')
    if not tags:
        pytest.skip('tags not fetched')
    latest = max(tags, key=lambda t: tuple(int(x) for x in t[5:].split('.')))
    assert latest[4:] in text or latest in text


def test_licence_has_no_placeholder():
    assert '[Authors]' not in (ROOT / 'LICENSE').read_text()


def test_requirements_are_pinned():
    lines = [ln.split('#')[0].strip() for ln in (ROOT / 'requirements.txt').read_text().splitlines()]
    reqs = [ln for ln in lines if ln]
    loose = [r for r in reqs if '==' not in r and not r.startswith(('openpyxl', 'setuptools'))]
    assert not loose


IMPORT_TO_PACKAGE = {'sklearn': 'scikit-learn', 'scienceplots': 'SciencePlots', 'adjustText': 'adjustText'}


def _third_party_imports(folder):
    import ast
    import sys
    local = {p.stem for p in (ROOT / 'scripts').glob('*.py')} | {p.stem for p in (ROOT / 'extension' / 'scripts').glob('*.py')}
    mods = set()
    for f in (ROOT / folder).glob('*.py'):
        for n in ast.walk(ast.parse(f.read_text())):
            names = [a.name for a in n.names] if isinstance(n, ast.Import) else [n.module] if isinstance(n, ast.ImportFrom) and n.module and n.level == 0 else []
            mods |= {m.split('.')[0] for m in names}
    return {IMPORT_TO_PACKAGE.get(m, m).lower() for m in mods if m not in sys.stdlib_module_names and m not in local}


def test_main_pipeline_imports_are_in_requirements():
    reqs = {re.split(r'[=<>]', ln.split('#')[0].strip())[0].lower() for ln in (ROOT / 'requirements.txt').read_text().splitlines() if ln.split('#')[0].strip()}
    assert not _third_party_imports('scripts') - reqs


def test_extension_imports_are_in_its_environment():
    env = yaml.safe_load((ROOT / 'extension' / 'environment.yml').read_text())
    deps = set()
    for d in env['dependencies']:
        for item in (d['pip'] if isinstance(d, dict) else [d]):
            deps.add(re.split(r'[=<> ]', item)[0].lower())
    # the extension also imports the shared module of the main pipeline, whose plotting packages it does not use
    assert not _third_party_imports('extension/scripts') - deps


def test_no_file_too_large_for_github():
    big = [(str(p.relative_to(ROOT)), p.stat().st_size) for p in tracked_files() if p.exists() and p.stat().st_size > 50 * 2 ** 20]
    assert not big


# ---------- shipped tables ----------
TABLES = sorted((ROOT / 'results' / 'tables').glob('*.csv')) + sorted((ROOT / 'extension' / 'results' / 'primary').rglob('*.csv'))


@pytest.mark.parametrize('path', TABLES, ids=lambda p: str(p.relative_to(ROOT)))
def test_table_reads_and_is_not_empty(path):
    df = pd.read_csv(path)
    assert df.shape[0] > 0 and df.shape[1] > 0


def test_every_csv_has_one_width():
    """A label with a comma written without quotes shifts its row (ext-v0.13.0 to ext-v0.32.0 had eleven such tables)."""
    import csv
    bad = []
    for p in tracked_files():
        if p.suffix == '.csv' and p.exists():
            with open(p, newline='', encoding='utf-8') as fh:
                widths = {len(r) for r in csv.reader(fh) if r}
            if len(widths) > 1:
                bad.append(str(p.relative_to(ROOT)))
    assert not bad


FIGS = ['Fig1_two_components', 'Fig2_two_phases', 'Fig3_biology_of_the_two_phases', 'Fig4_other_layers', 'Fig5_reversal',
        'Fig6_where_the_drugs_act']


def test_main_figures_of_the_manuscript_exist():
    for ext in ('pdf', 'png'):
        assert (ROOT / 'extension' / 'manuscript_figures' / f'Graphical_Abstract_MASLD.{ext}').exists()
    for folder in ('results/rerun/b58', 'manuscript_figures'):
        for stem in FIGS:
            for ext in ('pdf', 'png'):
                assert (ROOT / 'extension' / folder / f'{stem}.{ext}').exists(), f'{folder}/{stem}.{ext}'


@pytest.mark.parametrize('stem', ['Fig2_two_phases', 'Fig4_other_layers', 'Fig6_where_the_drugs_act'])
def test_manuscript_figures_without_schematics_are_the_script_output(stem):
    """Figs. 2, 4 and 6 have no schematic: the final file must be the one the scripts drew (an older copy is caught here)."""
    import filecmp
    for ext in ('pdf', 'png'):
        assert filecmp.cmp(ROOT / 'extension/results/rerun/b58' / f'{stem}.{ext}', ROOT / 'extension/manuscript_figures' / f'{stem}.{ext}', shallow=False)


def test_numbered_supplementary_tables_are_copies_of_their_sources():
    """extension/supplementary_tables is written by step 67; each file must equal the table it was copied from."""
    import filecmp
    X = ROOT / 'extension'
    sh = (X / 'scripts' / '67_supplementary_tables.sh').read_text()
    base = {'$Q': X / 'results' / 'primary', '$R': X / 'results' / 'rerun', '$X': X}
    pairs = [(base[a] / src, X / 'supplementary_tables' / dst) for a, src, dst in re.findall(r'^cp (\$[QRX])/(\S+) \$T/(\S+)$', sh, re.M)]
    for f in sorted((X / 'results' / 'rerun' / 'b63').glob('Table_SN[1-8]_*.csv')):   # the loop of step 67: SN1..SN8 -> S5a..S5h
        n, rest = f.name[len('Table_SN'):].split('_', 1)
        pairs.append((f, X / 'supplementary_tables' / f'Table_S5{"abcdefgh"[int(n) - 1]}_{rest}'))
    assert len(pairs) >= 16
    bad = [str(d.relative_to(ROOT)) for s, d in pairs if not d.exists() or not filecmp.cmp(s, d, shallow=False)]
    assert not bad


def test_helper_modules_are_named_in_the_extension_readme():
    """Guards against replacing extension/README.md with an earlier copy (it happened with ext-v0.33.0)."""
    readme = (ROOT / 'extension' / 'README.md').read_text()
    assert not [p.name for p in (ROOT / 'extension' / 'scripts').glob('ext_*.py') if p.name not in readme]
