#!/usr/bin/env nextflow
/*
 * pmbb-nf-toolkit-saige-family
 *
 * One entry point for the SAIGE analyses. Pick one with --analysis:
 *   gwas            single-variant association (SAIGE-GATE survival when survival_pheno_list is set);
 *                   --output_mode phewas tests a variant list (or phenotype exposures) across many phenotypes
 *   exwas           gene-based tests (burden / SKAT / SKAT-O) on exome data;
 *                   --output_mode phewas runs a gene-based PheWAS for a gene list
 *   phewas_meta     meta-analysis of gwas phewas exposure-mode runs from several biobanks
 *
 * --output_mode (association | phewas) picks the merge grouping, plots and report
 * (spec P29). See CLAUDE.md.
 */

nextflow.enable.dsl = 2

// Defaults that depend on --analysis. They are not in nextflow.config, so a
// value from the command line or a params file still wins. They must come
// before the includes: modules see params as they are at include time.
params.LOCO                  = params.analysis == 'exwas' ? 'FALSE' : 'TRUE'
params.min_survival_cases    = params.analysis == 'gwas' && params.output_mode != 'phewas' ? 100 : 50
params.sex_strat_cont_covars = params.cont_covars

include { validateParameters } from 'plugin/nf-schema'

include { SAIGE_GWAS }           from './workflows/gwas.nf'
include { SAIGE_EXWAS }          from './workflows/exwas.nf'
include { SAIGE_PHEWAS_META }    from './workflows/phewas_meta.nf'

// Params each analysis can't run without (beyond what the schema checks)
def requiredFor(String analysis) {
    def assoc = ['data_csv', 'cohort_sets', 'id_col', 'cohort_list', 'chromosome_list']
    def step2ByFtype = [PLINK1: ['step2_plink_prefix'], PLINK2: ['step2_pgen_prefix'], BGEN: ['step2_bgen_prefix', 'bgen_samplefile']]
    switch (analysis) {
        case 'gwas':
            // with chunking, chunks_manifest names the step 2 files
            def step2 = params.enable_chunking ? [] : (step2ByFtype[params.ftype] ?: [])
            // phewas mode tests the variants in snplist, unless exposure mode supplies the markers
            def exposures = [params.bin_exposure_list, params.cont_exposure_list].any { isSet(it) }
            def phewas = params.output_mode == 'phewas' && !exposures ? ['snplist'] : []
            def step1 = params.step1_from_step2 ? [] : ['step1_plink_prefix']
            return assoc + ['ftype'] + step1 + step2 + phewas
        case 'exwas':
            def geno = params.exome_plink_prefix ? [] : ['step1_plink_prefix', 'step2_plink_prefix']
            def phewas = params.output_mode == 'phewas' ? ['gene_list_file'] : []
            return assoc + ['group_file_prefix', 'grouptest_maf', 'grouptest_annotation'] + geno + phewas
        case 'phewas_meta':
            return ['biobank_yamls', 'analyses']
        default:
            return []
    }
}

def isSet(v) {
    !(v == null || v == '' || ((v instanceof Collection || v instanceof Map) && v.isEmpty()))
}

def checkRequired() {
    def missing = requiredFor(params.analysis).findAll { p -> !isSet(params[p]) }
    if (params.use_sparse_GRM) {
        missing += ['step1_sparse_grm', 'step1_sparse_grm_samples'].findAll { !params[it] }
    }
    if (params.enable_chunking && !params.chunks_manifest) {
        missing << 'chunks_manifest'
    }
    def survival = params.survival_pheno_list
    if (survival && !(survival instanceof Collection && survival.isEmpty())) {
        missing += ['event_time_col', 'event_time_bin'].findAll { params[it] == null || params[it] == '' }
    }
    if (params.step1_from_step2) {
        if (params.analysis != 'gwas') {
            error "--step1_from_step2 is only supported with --analysis gwas."
        }
        if (isSet(params.step1_plink_prefix)) {
            error "Set --step1_plink_prefix or --step1_from_step2, not both."
        }
        if ([params.bin_exposure_list, params.cont_exposure_list].any { isSet(it) }) {
            error "Exposure mode needs --step1_plink_prefix; --step1_from_step2 is not supported there."
        }
        if (params.ftype == 'BGEN' && !isSet(params.bgen_samplefile)) {
            missing << 'bgen_samplefile'
        }
    }
    if (missing) {
        error "--analysis ${params.analysis} needs: ${missing.unique().collect { '--' + it }.join(', ')}"
    }
}

workflow {
    validateParameters()
    checkRequired()

    switch (params.analysis) {
        case 'gwas':           SAIGE_GWAS();           break
        case 'exwas':          SAIGE_EXWAS();          break
        case 'phewas_meta':    SAIGE_PHEWAS_META();    break
    }
}

// manifest.json per the I/O standard v0 (pmbb-geno-pheno-toolkit standards/v0/manifest.schema.json)
def writeRunManifest() {
    def outdir = file(params.outdir)
    def formatOf = { String rel ->
        def name = rel.tokenize('/').last().toLowerCase()
        def ext = name.endsWith('.gz') ? name.tokenize('.')[-2] : name.tokenize('.').last()
        ['tsv', 'csv', 'png', 'html', 'txt', 'json'].contains(ext) ? ext : 'other'
    }
    def skip = ['manifest.json', 'pipeline_report.html', 'pipeline_timeline.html'] as Set
    def outputs = []
    outdir.eachFileRecurse(groovy.io.FileType.FILES) { f ->
        def rel = outdir.relativize(f).toString()
        if (!skip.contains(rel)) outputs << [path: rel, format: formatOf(rel)]
    }
    outputs.sort { it.path }
    def manifest = [
        pipeline   : workflow.manifest.name,
        version    : workflow.manifest.version,
        io_standard: 'v0',
        started    : workflow.start.toString(),
        params     : new TreeMap(params.findAll { k, v -> !(k instanceof String && k.contains('-')) && !(k in ['help', 'helpFull', 'showHidden']) }),
        outputs    : outputs,
    ]
    outdir.resolve('manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest)) + '\n'
}

workflow.onComplete {
    if (workflow.success && !workflow.stubRun) writeRunManifest()
}
