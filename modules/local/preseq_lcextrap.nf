// PRESEQ_LCEXTRAP: library complexity (how many new unique reads more sequencing would give)

process PRESEQ_LCEXTRAP {
    tag "$meta.id"
    label 'process_medium'
    // Singularity/Apptainer: pre-built Singularity image; Docker: the matching Docker image (same build, as in nf-core modules)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/49/497b9b64f7a0554e9e0eaba8b789fc8796a01f61547a52d6006774bea4b853d0/data'
        : 'community.wave.seqera.io/library/preseq:3.2.0--c485d1f68d51de10' }"
    publishDir "${params.outdir}/qc/preseq", mode: 'copy', pattern: '*.lc_extrap.txt'

    // -B: the input is BAM (without it preseq reads the file as BED text and its counts are meaningless)
    // preseq sometimes fails on very low-duplication libraries: retry once without the defect check,
    // and if it still fails, carry on without a preseq curve for that sample
    errorStrategy { task.attempt <= 1 ? 'retry' : 'ignore' }
    maxRetries 1

    input:
    tuple val(meta), path(bam)                     // duplicate flag cleared (UNMARK_DUPLICATES)

    output:
    path "${meta.id}.lc_extrap.txt", emit: lc_extrap

    script:
    def defects = task.attempt > 1 ? '-defects' : ''
    """
    preseq lc_extrap -B -pe ${defects} -output ${meta.id}.lc_extrap.txt ${bam}
    """

    stub:
    """
    touch ${meta.id}.lc_extrap.txt
    """
}
