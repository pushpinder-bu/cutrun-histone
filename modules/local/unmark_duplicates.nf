// UNMARK_DUPLICATES: copy of the duplicate-marked BAM with the duplicate flag (0x400) cleared, for preseq.
// preseq skips reads flagged as duplicates, so on the markdup BAM it saw (almost) no duplicates: the complexity
// curve was flat and lc_extrap often failed ("max count before zero is less than min required count ...
// duplicates removed"). The duplicate reads themselves are kept; only the flag is removed.

process UNMARK_DUPLICATES {
    tag "$meta.id"
    label 'process_medium'
    // Singularity/Apptainer: pre-built Singularity image; Docker: the matching Docker image (same build as SAMTOOLS_STATS)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.dupflag_cleared.bam"), emit: bam

    script:
    """
    samtools view -@ ${task.cpus} -b --remove-flags 0x400 -o ${meta.id}.dupflag_cleared.bam ${bam}
    """

    stub:
    """
    touch ${meta.id}.dupflag_cleared.bam
    """
}
