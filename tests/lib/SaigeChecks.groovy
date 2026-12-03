import java.nio.file.FileSystems
import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.util.zip.GZIPInputStream

/**
 * Output checks shared by tests/main.nf.test. Ported from the dev repo's
 * unit_tests/lib/validate.sh. Each method throws an AssertionError with a
 * readable message, so a failing nf-test says what was wrong.
 */
class SaigeChecks {

    /** Files under dir whose name matches a glob (e.g. '*.rda'), sorted by path. */
    static List<Path> find(String dir, String glob) {
        def matcher = FileSystems.default.getPathMatcher("glob:${glob}")
        def root = Paths.get(dir)
        if (!Files.isDirectory(root)) return []
        def out = []
        Files.walk(root).withCloseable { s -> s.filter { Files.isRegularFile(it) && matcher.matches(it.fileName) }.forEach { out << it } }
        return out.sort { it.toString() }
    }

    static List<Path> requireFiles(String dir, String glob) {
        def files = find(dir, glob)
        assert files : "no file matching ${glob} under ${dir}"
        return files
    }

    static List<String> lines(Path p) {
        def stream = p.toString().endsWith('.gz') ? new GZIPInputStream(Files.newInputStream(p)) : Files.newInputStream(p)
        return stream.withReader { it.readLines() }
    }

    /** Header + rows of a CSV/TSV (separator guessed from the header). Simple split: these files have no quoted separators. */
    static Map table(Path p) {
        def ls = lines(p).findAll { it.trim() }
        assert ls : "${p} is empty"
        def sep = ls[0].contains('\t') ? '\t' : ','
        def header = ls[0].split(sep, -1) as List
        def rows = ls.drop(1).collect { l ->
            def v = l.split(sep, -1) as List
            [header, v].transpose().collectEntries { it }
        }
        return [header: header, rows: rows]
    }

    /** Columns present, at least minRows rows, and every value of pCol (if given) a number in [0, 1] or NA. */
    static Map checkTable(Path p, List<String> cols, int minRows = 1, String pCol = null) {
        def t = table(p)
        def missing = cols.findAll { !(it in t.header) }
        assert !missing : "${p.fileName}: missing columns ${missing} (has ${t.header})"
        assert t.rows.size() >= minRows : "${p.fileName}: ${t.rows.size()} rows, expected >= ${minRows}"
        if (pCol) {
            def bad = t.rows.collect { it[pCol] }.findAll { v ->
                !(v in ['', 'NA', 'nan', 'NaN']) && !(v.isNumber() && v.toDouble() >= 0d && v.toDouble() <= 1d)
            }
            assert !bad : "${p.fileName}: ${bad.size()} ${pCol} values outside [0, 1], e.g. ${bad.take(3)}"
        }
        return t
    }

    /** Summary/sample_exclusion_summary.csv agrees with Summary/pheno_summaries.csv and reports exclusions. */
    static void checkSampleExclusions(String outdir, int minExcluded = 1) {
        def excl = checkTable(Paths.get(outdir, 'Summary', 'sample_exclusion_summary.csv'),
            ['COHORT', 'PHENO', 'TRAIT_TYPE', 'N_COHORT_GENOTYPED', 'N_MISSING_PHENO', 'N_MISSING_COVAR_ONLY',
             'MISSING_COVAR_DETAIL', 'N_EXCLUDED', 'N_ANALYZED', 'CASES', 'CONTROLS', 'NOTE'], 1)
        def summ = table(Paths.get(outdir, 'Summary', 'pheno_summaries.csv'))
        def excluded = excl.rows.count { (it.N_EXCLUDED ?: '0').toDouble() > 0 }
        assert excluded >= minExcluded : "expected >= ${minExcluded} cohort/pheno combos with excluded samples, got ${excluded}"
        def n = summ.rows.collectEntries { ["${it.COHORT}|${it.PHENO}".toString(), (it.N ?: '0').toDouble()] }
        def bad = excl.rows.findAll { n["${it.COHORT}|${it.PHENO}".toString()] != (it.N_ANALYZED ?: '0').toDouble() }
        assert !bad : "${bad.size()} cohort/pheno rows where pheno_summaries N != N_ANALYZED"
    }

    /**
     * Allele-flip fixture: in every raw step 2 output, variant X and its swapped copy X_flip
     * must have the same p-value and variance and opposite BETA (guards saigegit/SAIGE#206).
     */
    static int checkFlipPairs(String outdir, double maxDlog10p = 0.05) {
        def files = requireFiles(outdir, '*.txt.gz').findAll { it.toString().contains('/Saige_Step2_Results/') }
        assert files : "no Saige_Step2_Results/*.txt.gz under ${outdir}"
        int pairs = 0
        def bad = []
        files.each { f ->
            def ls = lines(f)
            def header = ls[0].trim().split(/\s+/) as List
            def rows = ls.drop(1).collect { [header, it.trim().split(/\s+/) as List].transpose().collectEntries { it } }
                         .collectEntries { [it.MarkerID, it] }
            rows.each { vid, r ->
                if (vid.endsWith('_flip') || !rows.containsKey(vid + '_flip')) return
                def s = rows[vid + '_flip']
                def nums = [r['p.value'], s['p.value'], r['var'], s['var'], r['BETA'], s['BETA']]
                if (!nums.every { it?.isNumber() }) return
                def (p1, p2, v1, v2, b1, b2) = nums*.toDouble()
                pairs++
                def dlp = Math.abs(Math.log10(Math.max(p1, 1e-300)) - Math.log10(Math.max(p2, 1e-300)))
                def vrel = Math.abs(v1 - v2) / [Math.abs(v1), Math.abs(v2), 1e-12].max()
                def betaOk = Math.abs(b1 + b2) <= 0.01 * [Math.abs(b1), Math.abs(b2), 1e-8].max()
                if (dlp > maxDlog10p || vrel > 0.01 || !betaOk) bad << "${f.fileName}:${vid} p=${p1}/${p2} beta=${b1}/${b2}"
            }
        }
        assert pairs > 0 : 'no comparable X / X_flip pairs found'
        assert !bad : "${bad.size()}/${pairs} flip pairs discordant; first: ${bad.take(3)}"
        return pairs
    }

    /** Meta statistics match the fixture's expected values within 1e-6 (relative for |x| > 1). */
    static int checkMetaMatchesExpected(Path got, Path expected, String analysis) {
        def g = table(got).rows.collectEntries { ["${it.exposure}|${it.outcome}".toString(), it] }
        def exp = table(expected).rows.findAll { it.analysis == analysis }
        assert exp : "no expected rows for ${analysis}"
        def bad = []
        exp.each { e ->
            def r = g["${e.exposure}|${e.outcome}".toString()]
            if (r == null) { bad << "missing ${e.exposure}/${e.outcome}"; return }
            ['beta_ivw', 'se_ivw', 'p_stouffer', 'q_het', 'i2_het'].each { c ->
                if (!(c in e.keySet()) || e[c] in ['', 'NA']) return
                def x = e[c].toDouble(), y = (r[c] ?: 'NaN').toDouble()
                if (Math.abs(x - y) > 1e-6 * Math.max(1d, Math.abs(x))) bad << "${e.exposure}/${e.outcome} ${c}: ${y} vs ${x}"
            }
        }
        assert !bad : "${analysis}: ${bad.size()} mismatches; first: ${bad.take(3)}"
        return exp.size()
    }
}
