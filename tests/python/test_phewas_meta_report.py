import json
import os
import subprocess
import sys
import zipfile

import pandas as pd

from generate_phewas_meta_manifest import build_manifest
from generate_phewas_meta_reports import build_report_html

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'bin')
LOG_COLS = ['biobank', 'run_cohort', 'meta_cohort', 'item_type', 'name', 'action', 'detail']
HIT_COLS = ['analysis', 'exposure', 'outcome', 'N_studies', 'beta_ivw', 'se_ivw', 'p_ivw']
PNGS = ['A.1.phewas_plot.E1.png', 'A.1.forest.E1.y1.png', 'A.1.forest.E1.y2.png', 'B.phewas_plot.E1.png']


def write_inputs(tmp_path):
    (tmp_path / 'Plots').mkdir()
    for p in PNGS:
        (tmp_path / 'Plots' / p).write_bytes(b'\x89PNG fake')
    params = {'analyses': {'A.1': ['C1', 'C2', 'C3'], 'B': ['C2']}, 'p_cutoff_summarize': 1e-5, 'meta_p_col': 'p_ivw'}
    (tmp_path / 'params.json').write_text(json.dumps(params))
    pd.DataFrame([['BB1', 'POP1', 'C1', 'exposure', 'E9', 'missing_file', 'no <file>'],
                  ['BB2', 'AFR', 'C2', 'outcome', 'y9', 'renamed', 'y9 -> y1']], columns=LOG_COLS) \
        .to_csv(tmp_path / 'log.csv', index=False)
    pd.DataFrame([['A.1', 'E1', 'y1', 2, 0.123456, 0.05, 1e-7]], columns=HIT_COLS).to_csv(tmp_path / 'hits.csv', index=False)
    # C3 has no log rows but still has a biobank
    pd.DataFrame([['C1', 'BB1', 'POP1'], ['C2', 'BB2', 'AFR'], ['C3', 'BB3', 'X']],
                 columns=['meta_cohort', 'biobank', 'run_cohort']).to_csv(tmp_path / 'cohorts.csv', index=False)
    pd.DataFrame([['A.1', 'E1', 5]], columns=['analysis', 'exposure', 'n_tests']).to_csv(tmp_path / 'counts.csv', index=False)
    pd.DataFrame([['A.1', 'E1', 'binary', 100.0, 2]], columns=['analysis', 'exposure', 'outcome_type', 'max_n_eff', 'max_N_studies']) \
        .to_csv(tmp_path / 'sizes.csv', index=False)


def make_manifest(tmp_path):
    write_inputs(tmp_path)
    return build_manifest(str(tmp_path / 'params.json'), str(tmp_path / 'hits.csv'), str(tmp_path / 'counts.csv'),
                          str(tmp_path / 'sizes.csv'), str(tmp_path / 'log.csv'), str(tmp_path / 'Plots'), str(tmp_path / 'cohorts.csv'))


def test_manifest_sections(tmp_path):
    m = make_manifest(tmp_path)
    for key in ['params', 'analyses', 'harmonization_log', 'top_hits', 'phewas_plots', 'forest_plots']:
        assert key in m
    # dotted analysis names are matched by prefix, not by splitting on '.'
    assert sorted(m['phewas_plots']) == ['A.1', 'B']
    assert sorted(m['forest_plots']) == ['A.1']
    assert len(m['forest_plots']['A.1']) == 2
    assert m['analyses']['A.1'] == [{'cohort': 'C1', 'biobank': 'BB1', 'run_cohort': 'POP1'},
                                {'cohort': 'C2', 'biobank': 'BB2', 'run_cohort': 'AFR'},
                                {'cohort': 'C3', 'biobank': 'BB3', 'run_cohort': 'X'}]


def test_report_zip_contains_index(tmp_path):
    m = make_manifest(tmp_path)
    (tmp_path / 'manifest.json').write_text(json.dumps(m))
    subprocess.run([sys.executable, os.path.join(SCRIPTS, 'generate_phewas_meta_reports.py'),
                    '--manifest', str(tmp_path / 'manifest.json'), '--output_zip', str(tmp_path / 'R.zip')],
                   check=True, cwd=tmp_path)
    with zipfile.ZipFile(tmp_path / 'R.zip') as zf:
        names = zf.namelist()
        assert any(n.endswith('index.html') for n in names)
        for p in PNGS:
            assert any(n.endswith('Plots/' + p) for n in names), p
        html = zf.read([n for n in names if n.endswith('index.html')][0]).decode()
    assert 'src="Plots/A.1.forest.E1.y1.png"' in html
    assert 'no &lt;file&gt;' in html  # cells are escaped
    assert '<td>C3</td><td>BB3</td><td>X</td>' in html  # biobank shown without any log row
    assert html.count('class="warn-row"') == 1  # missing_file highlighted, renamed is not


def test_report_handles_empty_inputs(tmp_path):
    m = make_manifest(tmp_path)
    pd.DataFrame(columns=HIT_COLS).to_csv(tmp_path / 'hits.csv', index=False)
    pd.DataFrame(columns=LOG_COLS).to_csv(tmp_path / 'log.csv', index=False)
    m['phewas_plots'] = {}
    m['forest_plots'] = {}
    html = build_report_html(m)
    assert 'No top hits' in html
