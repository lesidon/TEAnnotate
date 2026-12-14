#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { TEANNOTATE } from './workflows/teannotate'

workflow {
    TEANNOTATE ()
}

workflow.onComplete {
    if (workflow.success) {
        def summary = file("${params.outdir}/pipeline_info/starfish_summary.tsv")
        if (summary.isFile()) {
            def rows = summary.readLines().drop(1).collect { it.split('\t', -1) }
            for (status in ['skipped', 'missing']) {
                def ids = rows.findAll { it[1] == status }.collect { it[0] }
                if (ids) log.warn "Starfish ${status}: ${ids.join(', ')} (see ${summary})"
            }
        }
    }
    log.info (
        workflow.success
            ? "\nPipeline complete! Results: ${params.outdir}\n"
            : "\nPipeline failed — check .nextflow.log for details.\n"
    )
}
