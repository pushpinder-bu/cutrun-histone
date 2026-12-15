// TRIM_ADAPTERS: remove adapter read-through with cutadapt before alignment.
// CUT&RUN fragments shorter than the read (TF footprints, sub-nucleosomal fragments) carry adapter at the 3' end;
// untrimmed, bowtie2 either drops the pair from concordant alignment or reports a fragment length that is too long,
// so fragments <= ~120 bp disappeared from the BAMs (seen on a TF CUT&RUN: 0% <= 120 bp untrimmed vs 12.9% trimmed).

process TRIM_ADAPTERS {
    tag "$meta.id"
    label 'process_medium'
    // Singularity/Apptainer: pre-built Singularity image; Docker: the matching Docker image (as in the nf-core cutadapt module)
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f2/f26f1ce0aac66b8f199594c1ed6bb39f256b5a08d524167e84176fb5799f776a/data'
        : 'community.wave.seqera.io/library/cutadapt:5.2--efafca34ac3f6c8a' }"
    publishDir "${params.outdir}/qc/cutadapt", mode: 'copy', pattern: '*.cutadapt.log'

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_R1.trim.fastq.gz"), path("${meta.id}_R2.trim.fastq.gz"), emit: reads
    path "${meta.id}.cutadapt.log",                                                       emit: log

    script:
    def a1 = params.adapter_r1.toString().tokenize(',')*.trim().collect { "-a ${it}" }.join(' ')
    def a2 = params.adapter_r2.toString().tokenize(',')*.trim().collect { "-A ${it}" }.join(' ')
    def minlen = (params.trim_min_length as int) > 0 ? "-m ${params.trim_min_length}" : ''   // 0: keep every pair, so read counts stay raw
    """
    cutadapt --cores ${task.cpus} ${a1} ${a2} ${minlen} \\
        -o ${meta.id}_R1.trim.fastq.gz -p ${meta.id}_R2.trim.fastq.gz ${r1} ${r2} > ${meta.id}.cutadapt.log
    """

    stub:
    """
    echo '' | gzip > ${meta.id}_R1.trim.fastq.gz
    echo '' | gzip > ${meta.id}_R2.trim.fastq.gz
    touch ${meta.id}.cutadapt.log
    """
}
