// Read the task output, never a possibly stale file from publishDir.
def starfishRow(id, dir, version, disabled) {
    if (disabled) return [id, 'disabled', 'NA', '--skip_starfish', null]
    def path = dir?.resolve('status.txt')
    def status = path?.isFile() ? path.text.trim() : ''
    if (status == 'stub') return [id, 'stub', 'NA', '', 'stub']
    if (status.startsWith('skipped: ')) {
        return [id, 'skipped', 'NA', status.substring(9).replaceAll(/[\t\r\n]+/, ' '), null]
    }
    def result = status =~ /^ok: ([0-9]+) captains$/
    if (result.matches()) return [id, 'ok', result.group(1), '', version]
    return [id, 'missing', 'NA', dir ? 'Missing or invalid status.txt' : 'No task result', null]
}

workflow STARFISH_REPORT {
    take:
    ch_ids
    ch_reports

    main:
    // An ignored task failure produces no output. Keep the corresponding input ID.
    ch_rows = ch_ids.map { id -> [id, true] }
        .join(ch_reports.map { meta, dir, version -> [meta.id, [dir: dir, version: version]] },
              remainder: true, failOnDuplicate: true)
        .filter { id, expected, report -> expected }
        .map { id, expected, report -> starfishRow(id, report?.dir, report?.version, params.skip_starfish) }
        .toList()
        .map { rows -> rows.sort { a, b -> a[0] <=> b[0] } }

    ch_rows.map { rows ->
        def lines = ['sample\tstatus\tcaptain_count\treason']
        lines.addAll(rows.collect { row -> row.take(4).join('\t') })
        lines.join('\n') + '\n'
    }.collectFile(name: 'starfish_summary.tsv', storeDir: "${params.outdir}/pipeline_info")

    // Reduce once per process, not once per distinct YAML fragment.
    ch_versions = ch_rows.filter { rows -> !rows.isEmpty() }
        .map { rows ->
            def versions = rows.collect { row -> row[4] }.findAll().unique().sort()
            def value = versions.size() > 1 ? versions : (versions ? versions[0] : 'not run')
            def encoded = groovy.json.JsonOutput.toJson(value)
            "\"TEANNOTATE:DENOVO_TE_FUNGUS:STARFISH_ANNOTATE\":\n    starfish: ${encoded}\n"
        }
        .collectFile(name: 'starfish_versions.yml')

    emit:
    versions = ch_versions
}
