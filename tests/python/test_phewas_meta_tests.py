import math
import os
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

from phewas_meta_tests import meta_analyze

SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'bin', 'phewas_meta_tests.py')
KEY = ['exposure', 'outcome']


def make_df(rows):
    """rows: dicts with cohort, beta, se, p, optional n_eff/n/n_case/n_ctrl/outcome_type/outcome."""
    recs = []
    for r in rows:
        recs.append({
            'biobank': r.get('biobank', 'bb'), 'cohort': r['cohort'],
            'exposure': r.get('exposure', 'E1'), 'exposure_type': 'binary',
            'outcome': r.get('outcome', 'O1'), 'outcome_type': r.get('outcome_type', 'binary'),
            'beta': r['beta'], 'standard_error': r['se'], 'p_value': r['p'],
            'n': r.get('n', 1000), 'n_case': r.get('n_case', np.nan), 'n_ctrl': r.get('n_ctrl', np.nan),
            'n_eff': r.get('n_eff', 100),
        })
    return pd.DataFrame(recs)


def run(rows, order=('A', 'B')):
    meta, _ = meta_analyze(make_df(rows), KEY, list(order))
    return meta.iloc[0]


def test_ivw_two_studies():
    m = run([dict(cohort='A', beta=0.2, se=0.1, p=0.05), dict(cohort='B', beta=0.4, se=0.2, p=0.05)])
    se = math.sqrt(1 / 125)
    assert abs(m.beta_ivw - 0.24) < 1e-9
    assert abs(m.se_ivw - se) < 1e-7
    assert abs(m.p_ivw - 2 * norm.sf(0.24 / se)) < 1e-9


def test_stouffer_signed_cancels():
    m = run([dict(cohort='A', beta=0.3, se=0.1, p=1e-4), dict(cohort='B', beta=-0.3, se=0.1, p=1e-4)])
    assert abs(m.z_stouffer) < 1e-9
    assert abs(m.p_stouffer - 1) < 1e-9


def test_stouffer_weighted():
    m = run([dict(cohort='A', beta=0.1, se=0.1, p=0.01, n_eff=100),
             dict(cohort='B', beta=0.1, se=0.1, p=0.04, n_eff=400)])
    expected = (10 * norm.ppf(0.995) + 20 * norm.ppf(0.98)) / math.sqrt(500)
    assert abs(m.z_stouffer - expected) < 1e-9


def test_stouffer_p_zero_is_finite():
    m = run([dict(cohort='A', beta=0.5, se=0.1, p=0.0, n_eff=1000), dict(cohort='B', beta=0.5, se=0.1, p=0.5, n_eff=100)])
    assert np.isfinite(m.z_stouffer) and m.z_stouffer > 30


def test_cochran_q_and_i2():
    m = run([dict(cohort=c, beta=b, se=0.1, p=0.05) for c, b in zip('ABC', [0.1, 0.5, 0.9])], 'ABC')
    assert abs(m.q_het - 32.0) < 1e-9
    assert abs(m.p_het - chi2.sf(32, 2)) < 1e-12
    assert abs(m.i2_het - 30 / 32) < 1e-12


def test_i2_floor_zero():
    m = run([dict(cohort='A', beta=0.3, se=0.1, p=0.05), dict(cohort='B', beta=0.3, se=0.2, p=0.05)])
    assert m.q_het == 0 and m.i2_het == 0


def test_single_study():
    m = run([dict(cohort='A', beta=0.3, se=0.1, p=0.05)])
    assert m.N_studies == 1
    assert abs(m.beta_ivw - 0.3) < 1e-12
    assert np.isnan(m.q_het) and np.isnan(m.p_het) and np.isnan(m.i2_het)


def test_direction_string():
    m = run([dict(cohort='A', beta=-0.2, se=0.1, p=0.05), dict(cohort='C', beta=0.2, se=0.1, p=0.05)], 'ABC')
    assert m.direction == '-?+'


def test_n_eff_binary_vs_quant():
    df = make_df([
        dict(cohort='A', beta=0.1, se=0.1, p=0.5, n=400, n_case=100, n_ctrl=300, n_eff=150, outcome='OB'),
        dict(cohort='A', beta=0.1, se=0.1, p=0.5, n=500, n_eff=500, outcome='OQ', outcome_type='quantitative'),
    ])
    meta, _ = meta_analyze(df, KEY, ['A'])
    b = meta[meta.outcome == 'OB'].iloc[0]
    q = meta[meta.outcome == 'OQ'].iloc[0]
    assert b.n_eff_total == 150 and b.n_case_total == 100 and b.n_ctrl_total == 300 and b.outcome_type == 'binary'
    assert q.n_eff_total == 500 and q.outcome_type == 'quantitative'
    assert np.isnan(q.n_case_total) and np.isnan(q.n_ctrl_total)


def test_meta_columns():
    meta, _ = meta_analyze(make_df([dict(cohort='A', beta=0.1, se=0.1, p=0.5)]), KEY, ['A'])
    assert list(meta.columns) == ['exposure', 'outcome', 'exposure_type', 'outcome_type', 'N_studies', 'direction',
                                  'n_total', 'n_case_total', 'n_ctrl_total', 'n_eff_total', 'beta_ivw', 'se_ivw',
                                  'p_ivw', 'z_stouffer', 'p_stouffer', 'q_het', 'p_het', 'i2_het']


def test_effects_wide_columns():
    df = make_df([dict(cohort='A', beta=0.1, se=0.1, p=0.5), dict(cohort='B', beta=0.2, se=0.1, p=0.5)])
    _, eff = meta_analyze(df, KEY, ['B', 'A'])
    assert list(eff.columns) == ['exposure', 'outcome', 'beta_B', 'se_B', 'p_B', 'n_eff_B',
                                 'beta_A', 'se_A', 'p_A', 'n_eff_A']
    assert eff.iloc[0].beta_B == 0.2


def test_cli_outputs(tmp_path):
    rows = [dict(cohort='A', beta=0.5, se=0.1, p=1e-6, outcome='O1'), dict(cohort='B', beta=0.4, se=0.1, p=1e-5, outcome='O1'),
            dict(cohort='A', beta=0.5, se=0.1, p=1e-9, outcome='O2'),  # single study
            dict(cohort='A', beta=0.1, se=0.1, p=0.5, outcome='O3'), dict(cohort='B', beta=0.1, se=0.1, p=0.5, outcome='O3')]
    inp = tmp_path / 'in.tsv.gz'
    make_df(rows).to_csv(inp, sep='\t', index=False)
    subprocess.run([sys.executable, SCRIPT, '--analysis', 'AN', '--cohort_order', 'A', 'B', '--inputs', str(inp),
                    '--pthresh', '1e-3', '--min_studies', '2', '--p_col', 'p_ivw'], cwd=tmp_path, check=True)
    for suf in ['phewas_meta.tsv.gz', 'phewas_meta.filtered.csv', 'phewas_meta.effects.tsv.gz',
                'phewas_meta.test_counts.csv', 'phewas_meta.sample_sizes.csv', 'phewas_meta.plot_input.tsv.gz']:
        assert (tmp_path / f'AN.{suf}').exists(), suf
    filt = pd.read_csv(tmp_path / 'AN.phewas_meta.filtered.csv')
    assert filt.columns[0] == 'analysis'
    assert list(filt.outcome) == ['O1'] and (filt.N_studies >= 2).all()
    tc = pd.read_csv(tmp_path / 'AN.phewas_meta.test_counts.csv')
    assert list(tc.columns) == ['analysis', 'exposure', 'n_tests'] and tc.n_tests.iloc[0] == 3
    ss = pd.read_csv(tmp_path / 'AN.phewas_meta.sample_sizes.csv')
    assert list(ss.columns) == ['analysis', 'exposure', 'outcome_type', 'max_n_eff', 'max_N_studies']
    pi = pd.read_csv(tmp_path / 'AN.phewas_meta.plot_input.tsv.gz', sep='\t')
    assert list(pi.columns) == ['variant_id', 'phenotype', 'p_value']
    main = pd.read_csv(tmp_path / 'AN.phewas_meta.tsv.gz', sep='\t')
    assert list(main.outcome) == ['O1', 'O2', 'O3']


def test_duplicate_key_cohort_raises():
    import pytest
    df = make_df([dict(cohort='A', beta=0.1, se=0.1, p=0.5), dict(cohort='A', beta=0.2, se=0.1, p=0.5)])
    with pytest.raises(ValueError, match=r"1 duplicate.*E1.*O1.*A"):
        meta_analyze(df, KEY, ['A'])


FIXTURE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tests', 'data', 'phewas_meta')
FIXTURE_STUDY = dict(
    exposures={'exp_bin': 'binary', 'exp_cont': 'continuous', 'exp__dbl': 'binary'},
    outcomes=['y_bin1', 'y_bin2', '008', 'y_quant1', 'y_quant2', 'exp_bin'])
FIXTURE_COHORTS = [('BB1', 'POP1'), ('BB1', 'POP2'), ('BB2', 'AFR'), ('BB2', 'EUR')]
FIXTURE_RENAMES = {'BB1': ({}, {}), 'BB2': ({'exp_cont_local': 'exp_cont'}, {'yq1_local': 'y_quant1'})}


def fixture_config(run_dir, bb, cohort, cont_transform='none'):
    """Harmonizer config built the way the Nextflow workflow builds it (files/missing keyed by local exposure)."""
    enc = pd.read_csv(os.path.join(FIXTURE, run_dir, 'Exposure_Genotypes', 'exposure_encoding.tsv'),
                      sep='\t', dtype=str)
    ren_exp, ren_out = FIXTURE_RENAMES[bb]
    files, missing, sumstats = {}, {}, {}
    for local in enc['exposure']:
        base = f'{cohort}__{local}.chr1.variant_phewas.saige.gz'
        path = os.path.join(FIXTURE, run_dir, f'{cohort}__{local}', 'Sumstats', base)
        if os.path.exists(path):
            files[local] = base
            sumstats[local] = pd.read_csv(path, sep='\t', dtype=str)
        else:
            missing[local] = path
    config = dict(biobank=bb, run_cohort=cohort, meta_cohort=f'{bb}_{cohort}', cont_exposure_transform=cont_transform,
                  rename_exposures=ren_exp, rename_outcomes=ren_out, files=files, missing=missing, **FIXTURE_STUDY)
    return config, enc, sumstats


def test_fixture_matches_meta():
    from harmonize_phewas_meta_inputs import harmonize
    parts, logs = [], []
    for bb, cohort in FIXTURE_COHORTS:
        config, enc, sumstats = fixture_config(bb, bb, cohort)
        long, log = harmonize(config, enc, sumstats)
        parts.append(long)
        logs.append(log)
    meta, _ = meta_analyze(pd.concat(parts, ignore_index=True), KEY, [f'{b}_{c}' for b, c in FIXTURE_COHORTS])
    exp = pd.read_csv(os.path.join(FIXTURE, 'expected_meta.tsv'), sep='\t', dtype={'outcome': str})
    got = meta.merge(exp[['exposure', 'outcome']], on=KEY).sort_values(KEY).reset_index(drop=True)
    exp = exp.sort_values(KEY).reset_index(drop=True)
    assert list(got['exposure']) == list(exp['exposure']) and list(got['outcome']) == list(exp['outcome'])
    for col in ['beta_ivw', 'se_ivw', 'p_stouffer', 'q_het', 'i2_het']:
        np.testing.assert_allclose(got[col].to_numpy(float), exp[col].to_numpy(float), rtol=1e-6, err_msg=col)
    actions = set(pd.concat(logs)['action'])
    assert {'missing_file', 'empty_file', 'renamed', 'dropped_self_test', 'dropped_not_in_study',
            'dropped_invalid_stats'} <= actions
    assert 'y_extra' not in set(meta['outcome']) and 'exp_cont_local' not in set(meta['exposure'])


def test_fixture_invnorm_encoding_mismatch_raises():
    import pytest
    from harmonize_phewas_meta_inputs import HarmonizationError, harmonize
    config, enc, sumstats = fixture_config('BB2_invnorm', 'BB2', 'AFR')
    with pytest.raises(HarmonizationError, match='transform mismatch'):
        harmonize(config, enc, sumstats)
    config, enc, sumstats = fixture_config('BB2_invnorm', 'BB2', 'AFR', cont_transform='inverse_normal')
    long, _ = harmonize(config, enc, sumstats)
    assert len(long)
