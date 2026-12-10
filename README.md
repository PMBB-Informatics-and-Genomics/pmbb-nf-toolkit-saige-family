# SAIGE family

[![CI](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family/actions/workflows/ci.yml/badge.svg)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25069067.svg)](https://doi.org/10.5281/zenodo.25069067)

## Overview

A Nextflow DSL2 pipeline for association analyses with [SAIGE](https://github.com/saigegit/SAIGE), which fits a generalized linear mixed model once per phenotype (step 1) and then tests variants or genes against it (step 2). It handles case-control imbalance and sample relatedness. Pick one analysis per run with `--analysis`:

| `--analysis` | What it does |
|---|---|
| `gwas` | Single-variant association across chromosomes, for binary and quantitative phenotypes. With `--survival_pheno_list` it also runs SAIGE-GATE time-to-event models. With `--output_mode phewas` it runs a single-variant PheWAS: the variants in `--snplist` across many phenotypes, or, in exposure mode, phenotype exposures (`--bin_exposure_list`, `--cont_exposure_list`) instead of genotypes. |
| `exwas` | Gene-based tests (burden, SKAT, SKAT-O) on exome data, using SAIGE group files. With `--output_mode phewas` it runs a gene-based PheWAS: a short gene list (`--gene_list_file`) across many phenotypes, with per-gene PheWAS plots. |
| `phewas_meta` | Meta-analysis of `gwas --output_mode phewas` exposure-mode runs from several biobanks. |

Every association analysis does the same setup first: it splits samples into the cohorts in `--cohort_sets`, drops cohort and phenotype pairs with too few cases or samples, and QCs the step 1 markers with PLINK. Results come out per cohort and phenotype, with Manhattan, QQ or PheWAS plots and an HTML report. Toolkit category: association.

`--output_mode` (`association`, the default, or `phewas`) picks how results are grouped, plotted and reported.

## Quick start

```bash
nextflow run PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family -r vX.Y.Z -profile docker -params-file params.yaml
```

`params.yaml` for a GWAS on PLINK files:

```yaml
analysis: gwas
data_csv: /path/to/pheno_covars.csv
cohort_sets: /path/to/cohorts.csv
id_col: IID
cohort_list: [EUR_ALL, AFR_ALL]
chromosome_list: ["1", "2", "3"]
bin_pheno_list: [T2D]
quant_pheno_list: [LDL]
cat_covars: [SEX]
cont_covars: [AGE, PC1, PC2, PC3, PC4]
ftype: PLINK1
step1_plink_prefix: /path/to/pruned_markers        # .bed/.bim/.fam
step2_plink_prefix: /path/to/genotypes_chr         # + chromosome + .bed/.bim/.fam
outdir: results
```

Full examples for every analysis are the test cases in [`tests/main.nf.test`](tests/main.nf.test). The detailed reference for each analysis is in [`docs/analyses/`](docs/analyses/).

## Installation

- [Nextflow](https://www.nextflow.io/) >= 24.04.3
- Docker or Singularity/Apptainer. The container image is `pennbiobank/saige:<version>`; the version matches the pipeline release tag. It holds SAIGE 1.5.1, R 4.4.3, PLINK 1.9 and 2, bgenix and Python 3.12.

## Inputs

- **Phenotypes and covariates** (`--data_csv`): one row per participant, with the ID column (`--id_col`), phenotype columns and covariate columns. Missing values are empty cells; participants missing a phenotype or covariate are dropped for that phenotype and listed in `Summary/sample_exclusion_summary.csv`.
- **Cohorts** (`--cohort_sets`): the ID column plus one 0/1 column per cohort. `--cohort_list` picks the cohorts to run; `--sex_strat_cohort_list` marks single-sex cohorts, which use `--sex_strat_cat_covars` / `--sex_strat_cont_covars`.
- **Phenotype lists** (`--bin_pheno_list`, `--quant_pheno_list`, `--survival_pheno_list`): a list, or a file with one column name per line.
- **Step 1 genotypes** (`--step1_plink_prefix`, or `--exome_plink_prefix` for `exwas`): a PLINK 1 fileset of good-quality markers, used to fit the null model. Optionally a precomputed sparse GRM (`--use_sparse_GRM`).
- **Step 2 genotypes**: split by chromosome. `--ftype` picks PLINK 1 (`--step2_plink_prefix`), PLINK 2 (`--step2_pgen_prefix`) or BGEN (`--step2_bgen_prefix` + `--bgen_samplefile`); the chromosome is appended to the prefix.
- **Gene tests** (`exwas`): SAIGE group files per chromosome (`--group_file_prefix`), with `--grouptest_maf` and `--grouptest_annotation` masks. `--gene_location_file` places genes on plots. `--gene_list_file` (one gene per line) limits the tests to those genes; it is required with `--output_mode phewas`.
- **PheWAS meta-analysis**: one YAML per biobank (`--biobank_yamls`) pointing at that biobank's `gwas --output_mode phewas` exposure-mode results, plus `--analyses`. See [`docs/analyses/PheWAS_Meta_docs.md`](docs/analyses/PheWAS_Meta_docs.md).

## Parameters

<!-- params:start -->
### Analysis

Which SAIGE analysis to run. Each analysis uses the groups marked for it below.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--analysis` | string |  | yes | Analysis to run: gwas (single-variant association; SAIGE-GATE survival when survival_pheno_list is set; single-variant PheWAS with output_mode phewas, optionally in exposure mode), exwas (gene-based tests; gene-based PheWAS with output_mode phewas), phewas_meta (meta-analysis of gwas phewas exposure-mode runs). |
| `--output_mode` | string | `association` |  | association = results, plots and report per phenotype; phewas = a short list of variants (gwas: snplist, or exposures) or genes (exwas: gene_list_file) tested across many phenotypes, with results per chromosome and PheWAS plots. |

### Phenotypes and cohorts

Used by gwas and exwas.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--data_csv` | string |  |  | CSV of participant phenotypes and covariates, one row per participant. |
| `--cohort_sets` | string |  |  | Cohort membership table: id_col plus one 0/1 column per cohort. |
| `--id_col` | string |  |  | Participant ID column in data_csv and cohort_sets. |
| `--cohort_list` | array |  |  | Cohorts (columns of cohort_sets) to analyse. |
| `--sex_strat_cohort_list` | array | `[]` |  | Sex-stratified subset of cohort_list; these use sex_strat_cat_covars / sex_strat_cont_covars. |
| `--bin_pheno_list` | ['array', 'string'] | `[]` |  | Binary phenotype columns: a list, or a file with one name per line. |
| `--quant_pheno_list` | ['array', 'string'] | `[]` |  | Quantitative phenotype columns: a list, or a file with one name per line. |
| `--survival_pheno_list` | ['array', 'string'] | `[]` |  | Survival (time-to-event) phenotype columns, run with SAIGE-GATE: a list, or a file with one name per line. |
| `--event_time_col` | string |  |  | Event-time column in data_csv. Required when survival_pheno_list is set. |
| `--event_time_bin` | number |  |  | Bin size for event times, in the unit of event_time_col. Required when survival_pheno_list is set. |
| `--sex_specific_pheno_file` | string |  |  | File listing phenotypes (one per line) that run only in sex-stratified cohorts. |
| `--cat_covars` | array | `[]` |  | Categorical covariate columns. |
| `--cont_covars` | array | `[]` |  | Continuous covariate columns. |
| `--sex_strat_cat_covars` | array | `[]` |  | Categorical covariates for sex-stratified cohorts (usually cat_covars without sex). |
| `--sex_strat_cont_covars` | array |  |  | Continuous covariates for sex-stratified cohorts. Default: cont_covars. |
| `--chromosome_list` | array |  |  | Chromosomes to test in step 2, e.g. ["1", "2"]. |
| `--min_bin_cases` | integer | `50` |  | Minimum cases (non-missing phenotype and covariates) to run a binary phenotype in a cohort. |
| `--min_quant_n` | integer | `500` |  | Minimum non-missing samples to run a quantitative phenotype in a cohort. |
| `--min_survival_cases` | integer |  |  | Minimum events to run a survival phenotype in a cohort. Default: 100 for gwas, 50 otherwise. |

### Genotypes

Step 1 and step 2 genotype inputs. Prefixes are path stems without the file extension.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--ftype` | string |  |  | Step 2 genotype format for gwas (output_mode phewas supports PLINK1 and BGEN). |
| `--step1_plink_prefix` | string |  |  | PLINK 1 fileset for step 1 (null model); usually a pruned, high-quality marker set. |
| `--step2_plink_prefix` | string |  |  | PLINK 1 prefix for step 2; the chromosome is appended (prefix + chr + .bed). |
| `--step2_pgen_prefix` | string |  |  | PLINK 2 prefix for step 2; the chromosome is appended. |
| `--step2_bgen_prefix` | string |  |  | BGEN prefix for step 2; the chromosome is appended (.bgen and .bgen.bgi). |
| `--bgen_samplefile` | string |  |  | BGEN .sample file. Required when ftype is BGEN. |
| `--exome_plink_prefix` | string |  |  | Exome PLINK fileset for exwas, used for both steps unless step1/step2 prefixes are set. |
| `--is_chr_separated` | boolean | `false` |  | exwas: step 2 exome files are split by chromosome (prefix + chr). |
| `--use_sparse_GRM` | boolean | `false` |  | Fit step 1 with a precomputed sparse GRM (needs step1_sparse_grm and step1_sparse_grm_samples). |
| `--step1_sparse_grm` | string |  |  | Sparse GRM .mtx file. |
| `--step1_sparse_grm_samples` | string |  |  | Sample IDs for the sparse GRM. |
| `--enable_chunking` | boolean | `false` |  | gwas, output_mode association: run step 2 on sub-chromosome chunks listed in chunks_manifest. |
| `--chunks_manifest` | string |  |  | Tab-separated chromosome<TAB>file stem, one row per chunk. Required with enable_chunking. |
| `--snplist` | string |  |  | gwas, output_mode phewas: file of variants to test (others are dropped before step 2). Required unless exposure mode is used. |
| `--isImputed` | string | `FALSE` |  | Step 2 genotypes are imputed ("TRUE" / "FALSE"). |
| `--minInfo` | number | `0` |  | Minimum imputation info score (only when isImputed is TRUE). |

### Step 1 (null model)

PLINK QC of the step 1 markers and the SAIGE null model.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--maf` | number | `0.01` |  | Minimum MAF for step 1 markers. |
| `--geno` | number | `0.01` |  | Maximum missingness for step 1 markers. |
| `--hwe` | number | `1e-06` |  | HWE p-value threshold for step 1 markers. |
| `--min_vars_for_GRM` | ['string', 'number'] |  |  | Minimum markers left after QC (default 30000). |
| `--max_vars_for_GRM` | ['string', 'number'] |  |  | Maximum markers for the GRM (default 150000); markers are pruned to this. |
| `--pruning_r2_for_GRM` | ['string', 'number'] |  |  | LD-pruning r2 for step 1 markers (default 0.6). |
| `--min_rare_vars_for_GRM` | ['string', 'number'] |  |  | exwas: minimum rare markers (MAC 10-20 and >20) for variance ratios (default 300). |
| `--LOCO` | string |  |  | Leave-one-chromosome-out. Default: TRUE for gwas, FALSE for exwas (SAIGE turns it off for categorical variance ratios). |

### Step 2 (association tests)

SAIGE step 2 settings shared by all association analyses.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--min_maf` | number | `0` |  | Minimum MAF for a tested variant. |
| `--min_mac` | number | `40` |  | Minimum MAC for a tested variant. |
| `--use_firth` | boolean | `false` |  | Firth correction for gene-based burden tests below firth_cutoff (exwas; needs burden_only). Single-variant tests (gwas) always use Firth below firth_cutoff. |
| `--firth_cutoff` | number | `0.1` |  | P-value below which Firth is applied. |
| `--is_noadjCov` | boolean | `false` |  | Passed to step 2 as --is_noadjCov. Keep false: SAIGE 1.4.5-1.5.2 default TRUE deflates p-values when the effect allele is major (saigegit/SAIGE#206). |

### Gene-based tests

exwas.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--group_file_prefix` | string |  |  | SAIGE group file prefix; the chromosome and .txt are appended. |
| `--grouptest_maf` | string |  |  | Comma-separated max MAF cutoffs, e.g. "0.0001,0.001,0.01". |
| `--grouptest_annotation` | string |  |  | Comma-separated annotation masks; ';' joins annotations in one mask. |
| `--burden_only` | boolean | `false` |  | Run only burden tests (skip SKAT and SKAT-O). |
| `--use_weighted_group_test` | boolean | `false` |  | Use weighted group tests. |
| `--gene_list_file` | string |  |  | exwas: genes to test, one per line; other genes are dropped from the group files. Required with output_mode phewas. |
| `--gene_location_file` | string |  |  | Gene coordinates for plots (gene, chromosome, start, end). |

### PheWAS

gwas and exwas with output_mode phewas.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--pheno_descriptions_file` | string |  |  | CSV with PHENO, DESCRIPTION, CATEGORY used to label PheWAS plots. |
| `--bin_exposure_list` | ['array', 'string'] |  |  | gwas phewas exposure mode: binary exposure columns in data_csv (list or file). |
| `--cont_exposure_list` | ['array', 'string'] |  |  | gwas phewas exposure mode: continuous exposure columns in data_csv (list or file). |
| `--cont_exposure_transform` | string | `none` |  | Transform for continuous exposures. |
| `--varphewas_plot_max_labels` | integer | `20` |  | Maximum labelled points per PheWAS plot. |
| `--varphewas_plot_max_labels_per_category` | integer | `5` |  | Maximum labelled points per phenotype category. |

### PheWAS meta-analysis

phewas_meta only.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--biobank_yamls` | ['array', 'string'] | `[]` |  | One biobank YAML per biobank (list, or comma-separated on the command line). |
| `--analyses` | object | `{}` |  | Map of analysis name to the meta cohort labels it combines. |
| `--allow_missing_cohorts` | boolean | `false` |  | Continue when a cohort or exposure has no sumstats file. |
| `--min_meta_studies` | integer | `2` |  | Minimum contributing cohorts for a top hit. |
| `--meta_p_col` | string | `p_ivw` |  | P-value column used to rank and filter. |
| `--test_id_cols` | array | `["exposure", "outcome"]` |  | Columns that define one test (only exposure, outcome is supported). |
| `--forest_plot_max` | integer | `50` |  | Maximum forest plots per analysis. |

### Output

Where results go and how they are summarised.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--outdir` | string | `results` |  | Output directory. |
| `--p_cutoff_summarize` | number | `1e-05` |  | P-value threshold for the top-hits summary tables. |
| `--skipPostprocessingErrors` | boolean | `false` |  | Ignore failures in plot and summary steps instead of stopping the run. |
<!-- params:end -->

`LOCO`, `min_survival_cases` and `sex_strat_cont_covars` default by analysis (see their descriptions); set them to override.

## Outputs

Under `--outdir`:

| Path | Contents |
|---|---|
| `<cohort>/Saige_Step1/` | QC'd step 1 markers, null models (`<pheno>.rda`), variance ratios and logs |
| `<cohort>/Saige_Step2_Results/` | Raw SAIGE step 2 output per phenotype and chromosome |
| `<cohort>/Sumstats/` | Merged results per phenotype (`*.saige.gz`) and the filtered table (`*.filtered.saige.csv`, p-value ≤ `p_cutoff_summarize`) with renamed columns |
| `Summary/` | `pheno_summaries.csv` (N, cases, controls per cohort and phenotype), `sample_exclusion_summary.csv`, top-hits tables |
| `Plots/` | Manhattan, QQ, PheWAS and phenotype summary plots |
| `*_Report.zip` | HTML report with the plots, tables and run parameters |
| `Exposure_Genotypes/` | gwas phewas exposure mode: the exposures encoded as BGEN, and the encoding table |
| `Harmonized/`, `Meta_Sumstats/` | `phewas_meta`: harmonized inputs and meta-analysis results per analysis |
| `manifest.json` | Run manifest per the I/O standard v0 [`manifest.schema.json`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/manifest.schema.json) |

The sumstats columns follow the GWAS-SSF names (`chromosome`, `base_pair_location`, `variant_id`, `effect_allele`, `other_allele`, `beta`, `standard_error`, `p_value`, …), set by `gwas_col_names`, `singles_col_names` and `regions_col_names`. Conformance with the [sumstats standard (v0)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/tree/main/standards/v0) is still to do in 0.x. Machine-readable list: [`docs/outputs.json`](docs/outputs.json).

## Profiles and platforms

- `docker`, `singularity`: run every process in `pennbiobank/saige:<version>`.
- `test`: a small GWAS on the SAIGE example data (1,000 samples, chromosomes 1–2), read from the [`pmbb-nf-toolkit-test-data`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data) releases, sized for 2 CPUs and 6 GB.
- `slurm`, `lsf`: generic executors with no queue or account set. Add your own in a config file passed with `-c`.

Default resources are in [`conf/base.config`](conf/base.config): step 1 asks for 16 CPUs and 24 GB, step 2 for 1 CPU and 16 GB per job. `GPU` and the `host` values `AOU` and `DNAnexus` switch on platform-specific branches that are not tested yet.

Tested on: local Docker (GitHub Actions). PMBB/LPC settings live in the private `pmbb-nf-toolkit-site` repo.

## Testing

```bash
nextflow run . -profile test -stub-run --outdir /tmp/stub     # stub run
nf-test test --tag core                                         # core tests: gwas + exwas (Docker)
nf-test test                                                    # all 20 cases
python -m pytest                                                # unit tests for bin/
```

Shared inputs are the SAIGE example genotypes and phenotypes (GPL-3.0, from the SAIGE repository) published as release assets of `pmbb-nf-toolkit-test-data`; tests read them by URL. Small SAIGE-only fixtures (sparse GRM, toy group files, gene locations, the PheWAS meta-analysis fixture) are in [`tests/data`](tests/data). The 20 nf-test cases are the dev repo's unit tests, with the same checks (see [`tests/lib/SaigeChecks.groovy`](tests/lib/SaigeChecks.groovy)).

## Upgrading

From the legacy `pmbb-nf-toolkit-saige-family` (versions before v1.0.0, now archived as `pmbb-nf-toolkit-saige-family-legacy`):

- This repository replaced the legacy one under the same name at v1.0.0. Nextflow keeps the old history in its cache, so run `nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family` once before `nextflow run ... -r v1.0.0`.
- Pin a release with `-r vX.Y.Z`. The legacy tags remain in `pmbb-nf-toolkit-saige-family-legacy`.
- If you ran `nextflow pull` before dropping, the pull fails and leaves merge conflicts in Nextflow's copy; after that every command, `nextflow drop` included, stops with "Project config file is malformed". Delete the copy and run again: `rm -rf ~/.nextflow/assets/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family` (or under `$NXF_HOME/assets/` if you set it).
- `pennbiobank/saige:latest` now points at this pipeline's image. Legacy runs that pulled `:latest` should pin `pennbiobank/saige:2026-05-20` instead.

From the pre-release `pmbb-nf-toolkit-saige-family-dev` versions:

- One entry point: `nextflow run <repo> --analysis gwas|exwas|phewas_meta` replaces `workflows/saige_*.nf`. SAIGE-GATE runs are `--analysis gwas` with `--survival_pheno_list`.
- Gene-burden PheWAS (`saige_gene_phewas.nf`) is now `--analysis exwas --output_mode phewas`. Output file names are unchanged. `--gene_list_file` now also works in association mode.
- Single-variant PheWAS (`saige_variant_phewas.nf`, including exposure mode) is now `--analysis gwas --output_mode phewas`. Output file names are unchanged. Phewas mode supports PLINK1 and BGEN without chunking, as before.
- Results go to `--outdir` (default `results`), not the launch directory. Published files are copies, not symlinks into `work/`.
- Biofilter annotation is gone: `annotate`, `biofilter_*` and the annotated GWAS plots and tables were removed.
- `GPU` stays (experimental); the unused `full_chromosome_list`, `thin_count` and `case_control_filter` params were dropped.
- Params files can be YAML (`-params-file`); the old `conf/saige_*.config` param sets map one to one onto the schema.
- The container is `pennbiobank/saige:<version>`, not `:latest`.
- Every successful run writes `manifest.json` to `--outdir`.

## Citation

If you use this pipeline, cite it with the metadata in [CITATION.cff](CITATION.cff), and cite SAIGE (Zhou et al., Nat Genet 2018; SAIGE-GENE+: Zhou et al., Nat Genet 2022).

## Changelog

See [CHANGELOG.md](CHANGELOG.md) and the [GitHub releases](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family/releases).
