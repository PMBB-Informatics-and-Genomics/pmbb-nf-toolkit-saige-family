# pmbb-nf-toolkit-saige-family

## Contract
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Params: every param is in nextflow_schema.json with type + description. Output directory is `outdir`.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives in pmbb-nf-toolkit-site.
- Docker build context is docker/ only. Never COPY pipeline code into the image.
- manifest.version and process.container carry `// x-release-please-version`. Never edit versions by hand.

## Commands
- Stub: `nextflow run . -profile test -stub-run --outdir /tmp/stub`
- Tests: `nf-test test --tag core` (all: `nf-test test`)
- README tables: `python3 <actions>/actions/readme-tables/schema_to_md.py`
- Scrub: `pre-commit run --all-files`

## PRs
- Title is a Conventional Commit; use `!` for anything VERSIONING.md calls MAJOR.
- Update README prose in the same PR as behaviour/param changes.

## Pipeline notes
- One entry point, `main.nf`, picks a named workflow from `workflows/` by `--analysis` (spec P29). `--output_mode` (association | phewas) picks the merge grouping, plots and report inside an analysis. exwas absorbed gene_phewas and gwas absorbed variant_phewas: each runs shared setup/Step 1/Step 2, then `ASSOCIATION_OUTPUTS` or `PHEWAS_OUTPUTS`. Each mode keeps its old output file names (`*.variant_phewas.*`, `*.gene_phewas_regions.*`), which phewas_meta and users rely on.
- Exposure PheWAS (P29 choice) stays inside gwas phewas mode (`bin_exposure_list` / `cont_exposure_list`): it shares setup, Step 1 and the PheWAS merge, and only swaps the step 2 genotypes for a generated exposure BGEN. phewas mode keeps variant_phewas's limits: PLINK1 or BGEN, no chunking.
- Params that default by analysis (`LOCO`, `min_survival_cases`, `sex_strat_cont_covars`) are set in `main.nf` **before the `include` lines**. Included modules get a snapshot of params when they are included, so a default set after the includes is null inside modules. They are left out of `nextflow.config` on purpose (config params are read-only).
- `checkRequired()` in `main.nf` enforces per-analysis required params that the schema can't express. Add to `requiredFor()` when an analysis gains a required input.
- `--step1_from_step2` (gwas only): `SAIGE_STEP1_FROM_STEP2` in `modules/step1/main.nf` QCs and prunes each step 2 file (or chunk) and merges only the pruned markers; its `[bed, bim, fam]` value channel replaces `step1_plink_prefix` and its `.fam` replaces the step 1 fam in preprocessing. `SAIGE_STEP1` accepts either a prefix string or that channel. Pruning runs on all samples in the files; cohort `--keep` and the min/max marker checks happen afterwards in `plink_qc_for_step1` as usual.
- Inputs can be https URLs: helpers use Nextflow `file()`, never `java.io.File`, so remote paths stage. Tests read genotypes and phenotypes from pmbb-nf-toolkit-test-data release assets by URL. SAIGE-only small fixtures live in `tests/data/`.
- Every output goes under `${params.outdir}` with `mode: params.publish_dir_mode`. Nothing reads files back from the publish dir; read the task output channel instead.
- Biofilter annotation was removed in the port. GPU, `host` (AoU/DNAnexus) and `dnanexus_skip_step1_bin` paths are carried over untested; treat them as experimental.
- The image pins NEAT-Plots by commit and installs the `neat_plots` package plus the `manhattan-plot/` shim. The plot scripts need `legend_loc`, which older NEAT-Plots commits lack. The Dockerfile smoke test imports every Python dependency; keep it strict.
- Python helpers in `bin/` have pytest tests in `tests/python/` (fixtures in `tests/data/phewas_meta/`). nf-test checks shared by tests are in `tests/lib/SaigeChecks.groovy`.
