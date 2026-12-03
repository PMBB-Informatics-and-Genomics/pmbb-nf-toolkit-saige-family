import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from harmonize_phewas_meta_inputs import HarmonizationError, harmonize

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'bin',
                      'harmonize_phewas_meta_inputs.py')
LONG_COLS = ['biobank', 'cohort', 'exposure', 'exposure_type', 'outcome', 'outcome_type', 'beta',
             'standard_error', 'p_value', 'n', 'n_case', 'n_ctrl', 'n_eff']
LOG_COLS = ['biobank', 'run_cohort', 'meta_cohort', 'item_type', 'name', 'action', 'detail']


def cfg(**kw):
    c = {'biobank': 'BB2', 'run_cohort': 'AFR', 'meta_cohort': 'BB2_AFR', 'cont_exposure_transform': 'none',
         'exposures': {'exp_cont': 'continuous'}, 'outcomes': None, 'rename_exposures': {},
         'rename_outcomes': {}, 'files': {'exp_cont': 'f.gz'}, 'missing': {}}
    c.update(kw)
    return c


def enc(rows=(('exp_cont', 'continuous', 'none'),)):
    return pd.DataFrame([{'exposure': e, 'type': t, 'transform': tr, 'scale': 1.0, 'n_exposed': 10}
                         for e, t, tr in rows])


def frame(exposure='exp_cont', rows=None):
    rows = rows or [dict(phenotype='y1', beta=0.1, standard_error=0.05, p_value=0.01, n=500)]
    out = []
    for r in rows:
        d = {'exposure': exposure, 'exposure_type': 'continuous', 'n_case': np.nan, 'n_ctrl': np.nan}
        d.update(r)
        out.append(d)
    return pd.DataFrame(out)


def actions(log, action):
    return log[log.action == action]


def test_rename_exposure_and_outcome():
    c = cfg(exposures={'exp_cont': 'continuous'}, rename_exposures={'exp_local': 'exp_cont'},
            rename_outcomes={'yl': 'y1'}, files={'exp_local': 'f.gz'})
    df = frame('exp_local', [dict(phenotype='yl', beta=0.1, standard_error=0.05, p_value=0.01, n=500)])
    long, log = harmonize(c, enc([('exp_local', 'continuous', 'none')]), {'exp_local': df})
    assert list(long.columns) == LONG_COLS
    assert long.exposure.tolist() == ['exp_cont'] and long.outcome.tolist() == ['y1']
    assert long.cohort.tolist() == ['BB2_AFR'] and long.exposure_type.tolist() == ['continuous']
    r = actions(log, 'renamed')
    assert set(r.item_type) == {'exposure', 'outcome'}
    assert list(log.columns) == LOG_COLS


def test_transform_mismatch_raises():
    with pytest.raises(HarmonizationError) as e:
        harmonize(cfg(), enc([('exp_cont', 'continuous', 'inverse_normal')]), {'exp_cont': frame()})
    msg = str(e.value)
    assert 'cont_exposure_transform' in msg and 'BB2' in msg and 'exp_cont' in msg


def test_type_mismatch_raises():
    c = cfg(exposures={'exp_cont': 'binary'})
    with pytest.raises(HarmonizationError):
        harmonize(c, enc(), {'exp_cont': frame()})


def test_no_encoding_row_raises():
    with pytest.raises(HarmonizationError):
        harmonize(cfg(), enc([('other', 'continuous', 'none')]), {'exp_cont': frame()})


def test_exposure_column_mismatch_raises():
    with pytest.raises(HarmonizationError):
        harmonize(cfg(), enc(), {'exp_cont': frame('wrong')})


def test_missing_and_empty_logged():
    c = cfg(exposures={'exp_cont': 'continuous', 'exp__dbl': 'continuous'}, missing={'exp__dbl': '/x/y.gz'})
    empty = frame().iloc[0:0]
    long, log = harmonize(c, enc(), {'exp_cont': empty})
    assert len(long) == 0 and list(long.columns) == LONG_COLS
    assert actions(log, 'missing_file').name.tolist() == ['exp__dbl']
    assert '/x/y.gz' in actions(log, 'missing_file').detail.iloc[0]
    assert actions(log, 'empty_file').name.tolist() == ['exp_cont']


def test_self_test_dropped():
    c = cfg(rename_outcomes={'exp_cont_local': 'exp_cont'})
    df = frame(rows=[dict(phenotype='exp_cont_local', beta=1, standard_error=0.1, p_value=0.1, n=5),
                     dict(phenotype='y1', beta=1, standard_error=0.1, p_value=0.1, n=5)])
    long, log = harmonize(c, enc(), {'exp_cont': df})
    assert long.outcome.tolist() == ['y1']
    assert len(actions(log, 'dropped_self_test')) == 1


def test_not_in_study_dropped():
    df = frame(rows=[dict(phenotype='y1', beta=1, standard_error=0.1, p_value=0.1, n=5),
                     dict(phenotype='y2', beta=1, standard_error=0.1, p_value=0.1, n=5)])
    long, log = harmonize(cfg(outcomes=['y1']), enc(), {'exp_cont': df})
    assert long.outcome.tolist() == ['y1']
    assert len(actions(log, 'dropped_not_in_study')) == 1
    long, log = harmonize(cfg(outcomes=None), enc(), {'exp_cont': df})
    assert sorted(long.outcome) == ['y1', 'y2'] and len(actions(log, 'dropped_not_in_study')) == 0


def test_invalid_stats_dropped():
    df = frame(rows=[dict(phenotype='y1', beta=1, standard_error=0.1, p_value=0.1, n=5),
                     dict(phenotype='y2', beta=1, standard_error=0.1, p_value=np.nan, n=5),
                     dict(phenotype='y3', beta=1, standard_error=0.0, p_value=0.1, n=5)])
    long, log = harmonize(cfg(), enc(), {'exp_cont': df})
    assert long.outcome.tolist() == ['y1']
    a = actions(log, 'dropped_invalid_stats')
    assert len(a) == 1 and a.detail.iloc[0] == '2 rows'


def test_harmonize_quant_without_case_columns():
    df = frame().drop(columns=['n_case', 'n_ctrl'])
    long, _ = harmonize(cfg(), enc(), {'exp_cont': df})
    assert long.outcome_type.tolist() == ['quantitative'] and long.n_eff.tolist() == [500]


def test_n_eff_formula():
    df = frame(rows=[dict(phenotype='yb', beta=1, standard_error=0.1, p_value=0.1, n=400, n_case=100, n_ctrl=300),
                     dict(phenotype='yq', beta=1, standard_error=0.1, p_value=0.1, n=500)])
    long, _ = harmonize(cfg(), enc(), {'exp_cont': df})
    d = long.set_index('outcome')
    assert d.loc['yb', 'outcome_type'] == 'binary' and abs(d.loc['yb', 'n_eff'] - 150) < 1e-9
    assert d.loc['yq', 'outcome_type'] == 'quantitative' and d.loc['yq', 'n_eff'] == 500


def test_rename_collision_raises():
    df = frame(rows=[dict(phenotype='a', beta=1, standard_error=0.1, p_value=0.1, n=5),
                     dict(phenotype='b', beta=1, standard_error=0.1, p_value=0.1, n=5)])
    with pytest.raises(HarmonizationError):
        harmonize(cfg(rename_outcomes={'a': 'b'}), enc(), {'exp_cont': df})


def test_null_rename_maps():
    long, _ = harmonize(cfg(rename_exposures=None, rename_outcomes=None), enc(), {'exp_cont': frame()})
    assert long.exposure.tolist() == ['exp_cont']


def test_numeric_outcomes_in_config_match():
    df = frame(rows=[dict(phenotype='250.2', beta=1, standard_error=0.1, p_value=0.1, n=5),
                     dict(phenotype='y2', beta=1, standard_error=0.1, p_value=0.1, n=5)])
    long, _ = harmonize(cfg(outcomes=[250.2]), enc(), {'exp_cont': df})
    assert long.outcome.tolist() == ['250.2']


def _cli(tmp_path, config, df_by_file, enc_df):
    sd = tmp_path / 'sumstats'
    sd.mkdir()
    for name, df in df_by_file.items():
        df.to_csv(sd / name, sep='\t', index=False, compression='gzip')
    (tmp_path / 'c.json').write_text(json.dumps(config))
    enc_df.to_csv(tmp_path / 'enc.tsv', sep='\t', index=False)
    return subprocess.run([sys.executable, SCRIPT, '--config', str(tmp_path / 'c.json'),
                           '--encoding', str(tmp_path / 'enc.tsv'), '--sumstats_dir', str(sd),
                           '--out_prefix', str(tmp_path / 'BB2_AFR')], capture_output=True, text=True)


def test_harmonize_outcome_ids_stay_strings(tmp_path):
    df = frame(rows=[dict(phenotype='250.2', beta=1, standard_error=0.1, p_value=0.1, n=5),
                     dict(phenotype='008', beta=1, standard_error=0.1, p_value=0.1, n=5)])
    r = _cli(tmp_path, cfg(), {'f.gz': df}, enc())
    assert r.returncode == 0, r.stderr
    out = pd.read_csv(tmp_path / 'BB2_AFR.harmonized.tsv.gz', sep='\t', dtype=str)
    assert sorted(out.outcome) == ['008', '250.2']
    assert (tmp_path / 'BB2_AFR.harmonization_log.csv').exists()


def test_cli_missing_listed_file_exits_1(tmp_path):
    r = _cli(tmp_path, cfg(), {}, enc())
    assert r.returncode == 1 and 'f.gz' in r.stdout + r.stderr


def test_cli_empty_output_has_header(tmp_path):
    df = frame().iloc[0:0]
    r = _cli(tmp_path, cfg(), {'f.gz': df}, enc())
    assert r.returncode == 0, r.stderr
    out = pd.read_csv(tmp_path / 'BB2_AFR.harmonized.tsv.gz', sep='\t')
    assert list(out.columns) == LONG_COLS and len(out) == 0
