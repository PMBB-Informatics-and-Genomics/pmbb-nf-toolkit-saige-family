nextflow.enable.dsl = 2

/*
 * GWAS: SAIGE single-variant tests (SAIGE-GATE survival models when survival_pheno_list is set).
 * --output_mode association: results per cohort x phenotype, Manhattan/QQ plots, GWAS report.
 * --output_mode phewas:      the variants in snplist across all phenotypes; results per cohort x
 *                            chromosome, PheWAS plots and report (was the variant_phewas analysis).
 *                            Exposure mode (bin_exposure_list / cont_exposure_list) tests phenotype
 *                            exposures instead of genotypes.
 */

include { SAIGE_PREPROCESSING } from '../modules/preprocessing/main.nf'

include { SAIGE_STEP1; SAIGE_STEP1_FROM_STEP2 } from '../modules/step1/main.nf'

include { SAIGE_VAR_STEP2 } from '../modules/variant_step2/main.nf'

include {
    merge_and_filter_saige_gwas_output
    merge_and_filter_saige_variant_phewas_output
    make_summary_suggestive_gwas
    make_summary_singles_output
    MERGE_CHUNKS
    } from '../modules/postprocessing/main.nf'

include {
    make_saige_gwas_plots
    collect_gwas_plots
    make_saige_gwas_report
    make_saige_variant_phewas_plots
    make_saige_variant_phewas_report
    } from '../modules/visualization/main.nf'

include {
    make_exposure_bgen
    merge_and_filter_saige_exposure_phewas_output
} from '../modules/exposure/main.nf'

include {
    get_script_file_names
    readChunksManifest
    dump_params_to_json
    getExposureList
} from '../modules/helpers/main.nf'

workflow SAIGE_GWAS {
  main:
    def phewas = params.output_mode == 'phewas'
    log.info([
        "  NEXTFLOW - DSL2 - SAIGE GWAS (output_mode ${params.output_mode}) - P I P E L I N E",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "run as", workflow.commandLine),
        String.format("  %-25s : %s", "run location", launchDir),
        String.format("  %-25s : %s", "started at", workflow.start),
        String.format("  %-25s : %s", "python exe", params.my_python),
        "",
        "  Cohorts, Phenotypes, and Chromosomes",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "cohort_list", params.cohort_list),
        String.format("  %-25s : %s", "sex-stratified_cohorts", params.sex_strat_cohort_list),
        String.format("  %-25s : %s", "bin_pheno_list", params.bin_pheno_list),
        String.format("  %-25s : %s", "quant_pheno_list", params.quant_pheno_list),
        String.format("  %-25s : %s", "survival_pheno_list", params.survival_pheno_list),
        String.format("  %-25s : %s", "sex_specific_pheno_file", params.sex_specific_pheno_file),
        String.format("  %-25s : %s", "chromosome_list", params.chromosome_list),
        String.format("  %-25s : %s", "cat_covars", params.cat_covars),
        String.format("  %-25s : %s", "cont_covars", params.cont_covars),
        String.format("  %-25s : %s", "sex_strat_cat_covars", params.sex_strat_cat_covars),
        String.format("  %-25s : %s", "sex_strat_cont_covars", params.sex_strat_cont_covars),
        String.format("  %-25s : %s", "data_csv", params.data_csv),
        String.format("  %-25s : %s", "cohort_sets", params.cohort_sets),
        String.format("  %-25s : %s", "min_bin_cases", params.min_bin_cases),
        String.format("  %-25s : %s", "min_quant_n", params.min_quant_n),
        String.format("  %-25s : %s", "min_survival_cases", params.min_survival_cases),
        "",
        "  Input File Prefixes",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "ftype", params.ftype),
        String.format("  %-25s : %s", "use_sparse_GRM", params.use_sparse_GRM),
        String.format("  %-25s : %s", "step1_sparse_grm", params.step1_sparse_grm),
        String.format("  %-25s : %s", "step1_sparse_grm_samples", params.step1_sparse_grm_samples),
        String.format("  %-25s : %s", "step1_plink_prefix", params.step1_plink_prefix),
        String.format("  %-25s : %s", "step1_from_step2", params.step1_from_step2),
        String.format("  %-25s : %s", "step2_plink_prefix", params.step2_plink_prefix),
        String.format("  %-25s : %s", "step2_bgen_prefix", params.step2_bgen_prefix),
        String.format("  %-25s : %s", "bgen_samplefile", params.bgen_samplefile),
        String.format("  %-25s : %s", "step2_pgen_prefix", params.step2_pgen_prefix),
        "",
        "  PheWAS Parameters (output_mode phewas)",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "snplist", params.snplist),
        String.format("  %-25s : %s", "pheno_descriptions_file", params.pheno_descriptions_file),
        String.format("  %-25s : %s", "varphewas_plot_max_labels", params.varphewas_plot_max_labels),
        String.format("  %-25s : %s", "varphewas_plot_max_labels_per_category", params.varphewas_plot_max_labels_per_category),
        String.format("  %-25s : %s", "bin_exposure_list", params.bin_exposure_list),
        String.format("  %-25s : %s", "cont_exposure_list", params.cont_exposure_list),
        String.format("  %-25s : %s", "cont_exposure_transform", params.cont_exposure_transform),
        "",
        "  Chunking Parameters",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "enable_chunking", params.enable_chunking),
        String.format("  %-25s : %s", "chunks_manifest", params.chunks_manifest),
        "",
        "  SAIGE Step 1 Plink QC Parameters",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "min maf (maf)", params.maf),
        String.format("  %-25s : %s", "max missingness (geno)", params.geno),
        String.format("  %-25s : %s", "hardy-weinberg (hwe)", params.hwe),
        String.format("  %-25s : %s", "max_vars_for_GRM", params.max_vars_for_GRM),
        String.format("  %-25s : %s", "min_vars_for_GRM", params.min_vars_for_GRM),
        String.format("  %-25s : %s", "min_rare_vars_for_GRM", params.min_rare_vars_for_GRM),
        String.format("  %-25s : %s", "pruning_r2_for_GRM", params.pruning_r2_for_GRM),
        "",
        "  SAIGE GWAS Parameters",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "is_Firth_beta", params.use_firth),
        String.format("  %-25s : %s", "pCutoffforFirth", params.firth_cutoff),
        String.format("  %-25s : %s", "LOCO", params.LOCO),
        String.format("  %-25s : %s", "is_noadjCov", params.is_noadjCov),
        String.format("  %-25s : %s", "gwas_col_names", params.gwas_col_names),
        String.format("  %-25s : %s", "singles_col_names", params.singles_col_names),
        "",
        "  Survival Parameters",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "event_time_col", params.event_time_col),
        String.format("  %-25s : %s", "event_time_bin", params.event_time_bin),
        "",
        "  Other Parameters",
        "  " + "=" * 50,
        String.format("  %-25s : %s", "host", params.host),
        String.format("  %-25s : %s", "step1_script", params.step1_script),
        String.format("  %-25s : %s", "step2_script", params.step2_script),
        String.format("  %-25s : %s", "pheno_file_id_col", params.id_col),
        String.format("  %-25s : %s", "p_cutoff_summarize", params.p_cutoff_summarize),
        String.format("  %-25s : %s", "my_bgenix", params.my_bgenix),
    ].join("\n"))

    ftype = params.ftype

    // Get the script name manifest from the helper functions
    script_name_dict = get_script_file_names()

    pheno_covar_table = params.data_csv
    cohort_table = params.cohort_sets

    // Phenotype exposure mode (phewas only): exposures are encoded as dosage markers in a generated BGEN,
    // and each (cohort, exposure) pair becomes its own cohort <cohort>__<exposure>.
    def exposure_list = getExposureList()
    def exposure_mode = exposure_list.size() > 0
    if (!phewas) {
        if (exposure_mode) {
            error "Exposure mode (bin_exposure_list / cont_exposure_list) needs --output_mode phewas."
        }
    } else {
        if (params.enable_chunking) {
            error 'enable_chunking is only supported with --output_mode association.'
        }
        if (!(ftype in ['PLINK1', 'BGEN'])) {
            error "--output_mode phewas supports ftype PLINK1 or BGEN. Got '${ftype}'."
        }
    }

    // subsample chunks down to only those chromosomes specified
    if (params.enable_chunking) {
        assert params.chunks_manifest != null : \
            "enable_chunking is true but chunks_manifest is not set. " +
            "Provide a tab-separated manifest file with columns: chromosome<TAB>file_path_stem"
        def all_chunks = readChunksManifest(params.chunks_manifest.toString())
        filtered_chunks_list = all_chunks.findAll { chrom, stem ->
            params.chromosome_list.any { it.toString() == chrom }
        }
        assert filtered_chunks_list.size() > 0 : \
            "enable_chunking is true but no chunks matched chromosome_list. " +
            "Check that chunks_manifest chromosomes match params.chromosome_list values."
        covered_chroms = filtered_chunks_list.collect { it[0] }.toSet()
        missing_chroms = params.chromosome_list.collect { it.toString() }.findAll { !covered_chroms.contains(it) }
        assert missing_chroms.isEmpty() : \
            "chunks_manifest is missing entries for chromosome(s): ${missing_chroms.join(', ')}. " +
            "Every chromosome in chromosome_list must have at least one chunk in the manifest."
        chunks_list = filtered_chunks_list  // list of [chrom, stem] pairs
    }

    // figure out which samplefile to use (step 2 files are per chromosome: <prefix><chr>.<ext>)
    if (ftype == 'PLINK1') {
        step2_fam = params.enable_chunking ? "${chunks_list[0][1]}.fam" : "${params.step2_plink_prefix}${params.chromosome_list[0]}.fam"
    } else if (ftype == 'PLINK2') {
        step2_fam = params.enable_chunking ? "${chunks_list[0][1]}.psam" : "${params.step2_pgen_prefix}${params.chromosome_list[0]}.psam"
    } else if (ftype == 'BGEN') {
        step2_fam = params.bgen_samplefile
    } else {
        error "ftype must be PLINK1, PLINK2 or BGEN (case matters). Got '${ftype}'."
    }

    // Step 1 genotypes: step1_plink_prefix, or (step1_from_step2) a pruned set built from the step 2 files,
    // one QC + pruning job per chromosome (or chunk), so no genome-wide copy of the data is ever written
    if (params.step1_from_step2) {
        // no `def` here: Nextflow rejects a def in this block that reads the workflow's undeclared variables
        step1_src_prefix = params.ftype == 'PLINK1' ? params.step2_plink_prefix \
                         : params.ftype == 'PLINK2' ? params.step2_pgen_prefix \
                         : params.step2_bgen_prefix
        step1_src_units = params.enable_chunking \
            ? filtered_chunks_list.collect { c, s -> [ "${c}_${s.tokenize('/').last()}".toString(), s ] } \
            : params.chromosome_list.collect { c -> [ c.toString(), "${step1_src_prefix}${c}".toString() ] }
        SAIGE_STEP1_FROM_STEP2(step1_src_units)
        step1_plink = SAIGE_STEP1_FROM_STEP2.out.plink
        step1_fam = step1_plink.map { bed, bim, fam -> fam }
    } else {
        step1_plink = params.step1_plink_prefix
        step1_fam = "${params.step1_plink_prefix}.fam"
    }

    exposure_geno_input = null
    exposure_sample_file = null
    exposure_encoding = null
    exposure_models = null
    if (exposure_mode) {
        check_exposure_mode_params(exposure_list)
        (exposure_geno_input, exposure_sample_file, exposure_encoding, exposure_cohort_table, exposure_model_groups, exposure_log) = make_exposure_bgen(
            pheno_covar_table, cohort_table, step1_fam, "${projectDir}/bin/make_exposure_bgen.py")
        // the derived cohort table and generated sample file replace the user-supplied ones downstream
        cohort_table = exposure_cohort_table
        step2_fam = exposure_sample_file
        // [cohort, model_cohort, exposure] for every derived cohort
        exposure_models = exposure_model_groups.splitCsv(header: true).map { row ->
            new Tuple(row.cohort, row.model_cohort, row.exposure)
        }
    }

    // Call Preprocessing sub-workflow (SAIGE_PREPROCESSING); phewas mode skips the per-phenotype summary plots
    preprocessing_output = SAIGE_PREPROCESSING(pheno_covar_table, cohort_table, step1_fam, step2_fam, phewas)
    keep_cohort_bin_pheno_combos = preprocessing_output[0]
    keep_cohort_quant_pheno_combos = preprocessing_output[1]
    keep_cohort_survival_pheno_combos = preprocessing_output[2]
    pheno_table = preprocessing_output[3]
    sample_exclusions = preprocessing_output[7] // Summary/sample_exclusion_summary.csv
    cohort_sample_lists = preprocessing_output[4] //sample_list.txt path
    cohort_pheno_tables = preprocessing_output[5] //saige_pheno_covars.txt path

    if (exposure_mode) {
        // Step 1 runs only in model cohorts: [model_cohort, [exposures sharing its null models]]
        model_cohort_exposures = exposure_models.map { cohort, model_cohort, exposure -> new Tuple(model_cohort, exposure) }.groupTuple()
        cohort_sample_lists = cohort_sample_lists.join(model_cohort_exposures).map { cohort, sample_list, exposures -> new Tuple(cohort, sample_list) }
        cohort_pheno_tables = cohort_pheno_tables.join(model_cohort_exposures).map { cohort, pheno_table, exposures -> new Tuple(cohort, pheno_table) }
        // never test an exposure against itself as an outcome: skip the null model when the outcome is
        // the only exposure using it (otherwise the self-test is dropped in the merge)
        def keep_model_combos = { combos ->
            combos.combine(model_cohort_exposures, by: 0)
                .filter { cohort, pheno, exposures -> exposures != [pheno] }
                .map { cohort, pheno, exposures -> new Tuple(cohort, pheno) }
        }
        keep_cohort_bin_pheno_combos = keep_model_combos(keep_cohort_bin_pheno_combos)
        keep_cohort_quant_pheno_combos = keep_model_combos(keep_cohort_quant_pheno_combos)
        keep_cohort_survival_pheno_combos = keep_model_combos(keep_cohort_survival_pheno_combos)
    }

    // Call Step 1 sub-workflow (SAIGE_STEP1)
    step1_is_gene = false
    (step1_bin_output, step1_quant_output, step1_survival_output) = SAIGE_STEP1(cohort_sample_lists,
          cohort_pheno_tables,
          keep_cohort_bin_pheno_combos,
          keep_cohort_quant_pheno_combos,
          keep_cohort_survival_pheno_combos,
          step1_plink,
          step1_is_gene)

    use_genetic_data_prefix = ftype == 'PLINK1' ? params.step2_plink_prefix \
                            : ftype == 'PLINK2' ? params.step2_pgen_prefix \
                            : params.step2_bgen_prefix
    bgen_sample_file = exposure_mode ? exposure_sample_file : (ftype == 'BGEN' ? params.bgen_samplefile : null)

    // phewas mode first filters the step 2 files to snplist (exposure mode uses the generated BGEN instead)
    (step2_bin_output, step2_quant_output, step2_survival_output) = SAIGE_VAR_STEP2(
          step1_bin_output,
          step1_quant_output,
          step1_survival_output,
          use_genetic_data_prefix,
          bgen_sample_file,
          phewas,
          exposure_geno_input
      )
    step2_all_output = step2_bin_output.concat(step2_quant_output, step2_survival_output)

    if (phewas) {
        PHEWAS_OUTPUTS(step2_all_output, script_name_dict, pheno_table, sample_exclusions, exposure_mode, exposure_models, exposure_encoding)
    } else {
        ASSOCIATION_OUTPUTS(step2_all_output, script_name_dict, pheno_table, sample_exclusions, preprocessing_output[6])
    }
}

// --output_mode association: merge per cohort x phenotype; Manhattan/QQ plots; GWAS report
workflow ASSOCIATION_OUTPUTS {
  take:
    step2_all_output
    script_name_dict
    pheno_table
    sample_exclusions
    pheno_plots

  main:
    if (params.enable_chunking) {
        // chunk keys are <chr>_<stem>: merge the chunks of each chromosome first
        step2_grouped_output = step2_all_output
            .map { cohort_dir, pheno, chr, file_path -> [cohort_dir, pheno, chr.tokenize('_')[0], file_path] }
            .groupTuple(by: [0, 1, 2])
        step2_grouped_output = MERGE_CHUNKS(step2_grouped_output)
            .groupTuple(by: [0, 1], size: params.chromosome_list.size())
    } else {
        step2_grouped_output = step2_all_output.groupTuple(by: [0, 1], size: params.chromosome_list.size())
    }

    (singles_merge_output, filtered_singles_output) = \
        merge_and_filter_saige_gwas_output(step2_grouped_output, script_name_dict['merge'])

    pos_input = filtered_singles_output.map { cohort, phecode, filtered_sumstats_path -> new Tuple(filtered_sumstats_path) }.collect()

    // Plots and summary (Biofilter annotation was removed in the -next port)
    gwas_plots = make_saige_gwas_plots(singles_merge_output, script_name_dict['gwas_plots'], pheno_table)
    gwas_summary = make_summary_suggestive_gwas(pos_input)
    gwas_csvs = gwas_plots.flatten().filter { it.name.endsWith('manifest.csv') }.collect()
    collect_gwas_plots('gwas', gwas_csvs)
    gwas_pngs = gwas_plots.flatten().filter { it.name =~ /.*png/ }.collect()

    json_params = dump_params_to_json(params, 'saige_gwas')

    all_plot_pngs = gwas_pngs
        .concat(pheno_plots.flatten().collect())
        .collect()

    make_saige_gwas_report(all_plot_pngs, gwas_summary, pheno_table, sample_exclusions, json_params,
        "${projectDir}/bin/generate_saige_gwas_manifest.py", "${projectDir}/bin/generate_saige_gwas_reports.py")
}

// --output_mode phewas: merge per cohort x chromosome (all phenotypes); PheWAS plots and report
workflow PHEWAS_OUTPUTS {
  take:
    step2_all_output
    script_name_dict
    pheno_table
    sample_exclusions
    exposure_mode
    exposure_models
    exposure_encoding

  main:
    /*
    Step 2 Out:  cohort, phenotype, chromosome, singles
    Group By:    cohort, chromosome
    Merge In:    cohort, [phenotype_list], chr, [singles_list]
    */
    step2_grouped_output = step2_all_output.groupTuple(by: [0, 2])
    merge_singles_script = script_name_dict['merge']
    if (exposure_mode) {
        // fan each model cohort's results out to every derived cohort sharing its null models, then keep only
        // that cohort's own exposure marker and back-transform BETA/SE to the exposure scale
        exposure_merge_input = step2_grouped_output
            .combine(exposure_models.map { cohort, model_cohort, exposure -> new Tuple(model_cohort, cohort, exposure) }, by: 0)
            .map { model_cohort, pheno_list, chr, chr_inputs, cohort, exposure ->
                new Tuple(cohort, pheno_list, chr, chr_inputs, model_cohort, exposure)
            }
        (singles_merge_output, filtered_singles_output) = merge_and_filter_saige_exposure_phewas_output(
            exposure_merge_input, merge_singles_script, exposure_encoding)
    } else {
        (singles_merge_output, filtered_singles_output) = merge_and_filter_saige_variant_phewas_output(step2_grouped_output, merge_singles_script)
    }

    singles_summary = make_summary_singles_output(filtered_singles_output.map { cohort, pheno, filtered -> filtered }.collect())

    json_params = dump_params_to_json(params, 'saige_variant_phewas')

    if (params.pheno_descriptions_file) {
        (plot_logs, variant_pngs) = make_saige_variant_phewas_plots(
            singles_merge_output.groupTuple(by: 0),
            "${projectDir}/bin/make_saige_var_phewas_plots.py",
            params.pheno_descriptions_file
        )
        make_saige_variant_phewas_report(
            variant_pngs.collect(),
            singles_summary,
            pheno_table,
            sample_exclusions,
            json_params,
            "${projectDir}/bin/generate_saige_variant_phewas_manifest.py",
            "${projectDir}/bin/generate_saige_variant_phewas_reports.py"
        )
    } else {
        log.warn 'No pheno_descriptions_file: PheWAS plots and report not generated.'
    }
}

void check_exposure_mode_params(List exposure_list) {
    // Validate parameters for the phenotype exposure mode before anything is submitted
    if (params.ftype != 'BGEN') {
        error "Exposure mode requires ftype = 'BGEN' (the exposures are written to a generated BGEN). Got ftype = '${params.ftype}'."
    }
    if (params.LOCO.toString().toUpperCase() != 'FALSE') {
        error "Exposure mode requires LOCO = 'FALSE' (exposures are not on a chromosome). Got LOCO = '${params.LOCO}'."
    }
    if (params.enable_chunking) {
        error 'Exposure mode does not support enable_chunking = true.'
    }
    if (!(params.cont_exposure_transform in ['none', 'inverse_normal'])) {
        error "cont_exposure_transform must be 'none' or 'inverse_normal'. Got '${params.cont_exposure_transform}'."
    }
    if (exposure_list.unique(false).size() != exposure_list.size()) {
        error "Exposure names must be unique across bin_exposure_list and cont_exposure_list: ${exposure_list}"
    }
    def bad_names = exposure_list.findAll { !(it ==~ /[A-Za-z0-9_-]+/) }
    if (bad_names) {
        error "Exposure names may only contain letters, numbers, '_' and '-': ${bad_names}"
    }
    def all_covars = [params.cat_covars, params.cont_covars, params.sex_strat_cat_covars, params.sex_strat_cont_covars]
        .collectMany { it ?: [] }.unique()
    def covar_exposures = exposure_list.findAll { all_covars.contains(it) }
    if (covar_exposures) {
        error "Exposures cannot also be covariates (the score test would have no variance): ${covar_exposures}"
    }
    log.info 'Exposure mode: see the "Caveats" in docs/analyses/Single-Variant_PheWAS_docs.md (variance ratio calibration and approximate effect sizes).'
}
