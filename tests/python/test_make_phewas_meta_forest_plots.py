import glob
import os
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import numpy as np
import pandas as pd

from make_phewas_meta_forest_plots import forest_title, make_forest_plot, plot_stem, safe_name

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'bin', 'make_phewas_meta_forest_plots.py')
COHORTS = ['C1', 'C2']
FILT_COLS = ['analysis', 'exposure', 'outcome', 'beta_ivw', 'se_ivw', 'p_ivw', 'p_het', 'i2_het', 'N_studies']


def write_inputs(tmp_path, outcomes, nan_c2=False):
    filt = pd.DataFrame([{'analysis': 'A', 'exposure': 'E1', 'outcome': o, 'beta_ivw': 0.1, 'se_ivw': 0.05,
                          'p_ivw': 1e-4 * (i + 1), 'p_het': 0.5, 'i2_het': 0.0, 'N_studies': 2}
                         for i, o in enumerate(outcomes)], columns=FILT_COLS)
    eff = pd.DataFrame([{'exposure': 'E1', 'outcome': o, 'beta_C1': 0.12, 'se_C1': 0.06, 'p_C1': 0.04, 'n_eff_C1': 100,
                         'beta_C2': np.nan if nan_c2 else 0.08, 'se_C2': np.nan if nan_c2 else 0.08,
                         'p_C2': np.nan if nan_c2 else 0.3, 'n_eff_C2': np.nan if nan_c2 else 80}
                        for o in outcomes],
                       columns=['exposure', 'outcome', 'beta_C1', 'se_C1', 'p_C1', 'n_eff_C1',
                                'beta_C2', 'se_C2', 'p_C2', 'n_eff_C2'])
    f, e = tmp_path / 'A.filtered.csv', tmp_path / 'A.effects.tsv.gz'
    filt.to_csv(f, index=False)
    eff.to_csv(e, sep='\t', index=False)
    return f, e


def run_cli(tmp_path, f, e, max_plots):
    return subprocess.run(
        [sys.executable, '-W', 'error', SCRIPT, '--analysis', 'A', '--filtered', str(f), '--effects', str(e),
         '--cohort_order', *COHORTS, '--max_plots', str(max_plots)],
        cwd=tmp_path, capture_output=True, text=True,
        env={**os.environ, 'MPLBACKEND': 'Agg'})


def test_safe_name():
    assert safe_name('250.2/x y') == '250.2_x_y'


def test_plot_stem_collision_gets_suffix():
    used = set()
    a = plot_stem('E1', 'A/B', used)
    b = plot_stem('E1', 'A_B', used)
    assert a == 'E1.A_B' and b.startswith('E1.A_B.') and len(b) == len('E1.A_B.') + 8
    # deterministic: the same input order gives the same names
    used2 = set()
    assert [plot_stem('E1', 'A/B', used2), plot_stem('E1', 'A_B', used2)] == [a, b]


def test_forest_cli_collision_writes_both(tmp_path):
    f, e = write_inputs(tmp_path, ['A/B', 'A_B'])
    r = run_cli(tmp_path, f, e, 5)
    assert r.returncode == 0, r.stderr
    names = {os.path.basename(p) for p in glob.glob(str(tmp_path / '*.png'))}
    # the first hit (A/B) keeps the plain name; the colliding second one gets the md5 suffix
    assert names == {'A.forest.E1.A_B.png', f"A.forest.{plot_stem('E1', 'A_B', {'E1.A_B'})}.png"}


def test_forest_title_shows_both_p():
    row = pd.Series({'exposure': 'E1', 'outcome': 'o1', 'p_ivw': 1e-4, 'p_stouffer': 3e-5, 'p_het': 0.5,
                     'i2_het': 0.0})
    t = forest_title(row)
    assert 'p_ivw=0.0001' in t and 'p_stouffer=3e-05' in t and 'p_het=0.5' in t and 'I²=0' in t


def test_forest_cli_caps(tmp_path):
    f, e = write_inputs(tmp_path, ['o1', 'o2', 'o3'])
    r = run_cli(tmp_path, f, e, 2)
    assert r.returncode == 0, r.stderr
    assert sorted(os.path.basename(p) for p in glob.glob(str(tmp_path / '*.png'))) == \
        ['A.forest.E1.o1.png', 'A.forest.E1.o2.png']


def test_forest_skips_absent_cohort(tmp_path):
    f, e = write_inputs(tmp_path, ['o1'], nan_c2=True)
    r = run_cli(tmp_path, f, e, 5)
    assert r.returncode == 0, r.stderr
    assert os.path.getsize(tmp_path / 'A.forest.E1.o1.png') > 0


def test_forest_empty_filtered(tmp_path):
    f, e = write_inputs(tmp_path, [])
    r = run_cli(tmp_path, f, e, 5)
    assert r.returncode == 0, r.stderr
    assert glob.glob(str(tmp_path / '*.png')) == []


def test_forest_row_missing_from_effects(tmp_path):
    f, e = write_inputs(tmp_path, ['o1', 'o2'])
    eff = pd.read_csv(e, sep='\t', dtype=str)
    eff[eff['outcome'] != 'o2'].to_csv(e, sep='\t', index=False)
    r = run_cli(tmp_path, f, e, 5)
    assert r.returncode == 0, r.stderr
    assert [os.path.basename(p) for p in glob.glob(str(tmp_path / '*.png'))] == ['A.forest.E1.o1.png']


def test_make_forest_plot_direct(tmp_path):
    row = pd.Series({'exposure': 'E1', 'outcome': 'o1', 'beta_ivw': 0.1, 'se_ivw': 0.05, 'p_ivw': 1e-4,
                     'p_het': np.nan, 'i2_het': np.nan})
    eff = pd.Series({'beta_C1': 0.1, 'se_C1': 0.05, 'beta_C2': np.nan, 'se_C2': np.nan})
    out = tmp_path / 'x.png'
    make_forest_plot(row, eff, COHORTS, str(out))
    assert out.stat().st_size > 0


def test_make_forest_plot_nan_se(tmp_path):
    row = pd.Series({'exposure': 'E1', 'outcome': 'o1', 'beta_ivw': 0.1, 'se_ivw': 0.05, 'p_ivw': 1e-4,
                     'p_het': 0.5, 'i2_het': 0.0})
    eff = pd.Series({'beta_C1': 0.1, 'se_C1': np.nan, 'beta_C2': 0.2, 'se_C2': 0.1})
    out = tmp_path / 'x.png'
    make_forest_plot(row, eff, COHORTS, str(out))
    assert out.stat().st_size > 0
