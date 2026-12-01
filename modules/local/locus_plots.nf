// LOCUS_PLOTS: genome-browser-style figures of the loci in --locus_regions: coverage of every mark and cell type
// (control as a grey line, MACS2 peaks as bars), gene models, and optionally RNA-seq expression (--locus_rna).
// Runs only when --locus_regions is given.

process LOCUS_PLOTS {
    tag "${regions.name}"
    label 'process_low'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/aa/aa2a707745965f561e777fdce54f18881d0e53a12c1b3a29ba1b2a6f2112f099/data'
        : 'community.wave.seqera.io/library/deeptools_samtools:22ef5f45259c4336' }"
    publishDir "${params.outdir}/locus_plots", mode: 'copy'

    input:
    path manifest                   // sample, cell_type, mark, is_control
    path bigwigs                    // <sample>.bw for every sample
    path peaks                      // <sample>.macs2.bed for every mark
    path annotation
    path regions
    path rna                        // assets/NO_FILE when --locus_rna is not given
    path script                     // bin/locus_plots.py

    output:
    path "*.png", emit: png
    path "*.pdf", emit: pdf

    script:
    def rna_opt = rna.name != 'NO_FILE' ? "--rna ${rna}" + (params.locus_rna_log2 ? ' --rna-log2' : '') : ''
    """
    python3 ${script} --manifest ${manifest} --annotation ${annotation} --regions ${regions} \\
        --flank ${params.locus_flank} ${rna_opt} --out .
    """

    stub:
    """
    touch stub_locus.png stub_locus.pdf
    """
}
