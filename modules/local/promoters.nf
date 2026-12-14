// PROMOTERS: promoter regions (TSS +/- --promoter_flank) of protein-coding genes, from a GTF or BED annotation.
//
// Which TSS (--promoter_tss):
//   auto        (default) 'mane' if --mane_summary is given; else 'canonical' if the GTF has MANE_Select or
//               Ensembl_canonical transcript tags (GENCODE >= v35, Ensembl >= 104); else 'gene_start'
//   mane        start of the MANE Select transcript from NCBI's MANE summary file (--mane_summary), matched by
//               Ensembl gene ID; for GTFs without MANE tags (e.g. older Ensembl releases)
//   canonical   start of the transcript tagged MANE_Select (else Ensembl_canonical) in the GTF
//   gene_start  start of the GTF 'gene' line = the most upstream TSS of any isoform (v1.0.0 behaviour); for some
//               genes this is a rarely used isoform, so the promoter window can miss the main TSS
// Genes without a MANE/canonical transcript keep the gene start; column 8 says which TSS was used.
// BED annotations (e.g. the test profile's BED12 of transcripts) give one promoter per transcript, as before.
//
// Output: promoters.bed = chr, start, end, gene name, 0, strand, gene_id, tss_source; promoters_report.txt

process PROMOTERS {
    tag "$genes.name"
    label 'process_low'
    container "${ workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8' }"
    publishDir "${params.outdir}/overlap", mode: 'copy'

    input:
    path genes
    path mane                                        // assets/NO_FILE when --mane_summary is not given

    output:
    path "promoters.bed",         emit: bed
    path "promoters_report.txt",  emit: report

    script:
    def flank = params.promoter_flank
    def mode  = params.promoter_tss
    def has_mane = mane.name != 'NO_FILE'
    """
    zcat -f ${genes} > annotation.txt
    mode=${mode}
    if awk -F'\\t' 'NF >= 9 && \$9 ~ /gene_id/ {found=1; exit} END{exit !found}' annotation.txt; then
        # ---------------- GTF ----------------
        if [ "\$mode" = auto ]; then
            if ${has_mane}; then mode=mane
            elif grep -q -m1 -E 'tag "(MANE_Select|Ensembl_canonical)"' annotation.txt; then mode=canonical
            else mode=gene_start; fi
        fi
        if [ "\$mode" = mane ] && ! ${has_mane}; then echo "--promoter_tss mane needs --mane_summary" >&2; exit 1; fi

        # protein-coding genes (all genes when the GTF has no biotype): gene_id, chr, TSS (0-based), strand, name
        feat=gene; awk -F'\\t' '\$3=="gene"{f=1; exit} END{exit !f}' annotation.txt || feat=transcript
        awk -F'\\t' -v feat=\$feat 'BEGIN{OFS="\\t"} \$3==feat {
            if (\$9 ~ /gene_(bio)?type "/ && \$9 !~ /gene_(bio)?type "protein_coding"/) next
            match(\$9,/gene_id "[^"]+"/); id=substr(\$9,RSTART+9,RLENGTH-10); sub(/\\.[0-9]+\$/,"",id)
            name=id; if (match(\$9,/gene_name "[^"]+"/)) name=substr(\$9,RSTART+11,RLENGTH-12)
            tss=(\$7=="-") ? \$5-1 : \$4-1
            if (feat=="transcript") { match(\$9,/transcript_id "[^"]+"/); id=id "|" substr(\$9,RSTART+15,RLENGTH-16) }
            print id, \$1, tss, \$7, name }' annotation.txt > genes.tsv

        # preferred TSS per gene_id: gene_id, chr, TSS (0-based), strand, source
        : > preferred.tsv
        if [ "\$mode" = canonical ]; then
            for tag in MANE_Select Ensembl_canonical; do
                awk -F'\\t' -v tag="\$tag" 'BEGIN{OFS="\\t"} \$3=="transcript" && index(\$9, "tag \\"" tag "\\"") {
                    match(\$9,/gene_id "[^"]+"/); id=substr(\$9,RSTART+9,RLENGTH-10); sub(/\\.[0-9]+\$/,"",id)
                    print id, \$1, (\$7=="-") ? \$5-1 : \$4-1, \$7, tag }' annotation.txt >> preferred.tsv
            done
        elif [ "\$mode" = mane ]; then
            # NCBI MANE summary: columns found by header name; RefSeq chromosome accessions -> chr names in the GTF style
            usechr=\$(awk -F'\\t' '\$1 !~ /^#/ {print (\$1 ~ /^chr/) ? 1 : 0; exit}' annotation.txt)
            zcat -f ${mane} | awk -F'\\t' -v usechr=\$usechr 'BEGIN{OFS="\\t"}
                NR==1 { for (i=1;i<=NF;i++) { h=\$i; sub(/^#/,"",h); c[h]=i }; next }
                \$c["MANE_status"]=="MANE Select" && \$c["GRCh38_chr"] ~ /^NC_/ {
                    g=\$c["Ensembl_Gene"]; sub(/\\.[0-9]+\$/,"",g)
                    n=\$c["GRCh38_chr"]; sub(/^NC_0+/,"",n); sub(/\\..*\$/,"",n)
                    if (n=="23") n="X"; else if (n=="24") n="Y"; else if (n=="12920") next
                    tss=(\$c["chr_strand"]=="+") ? \$c["chr_start"]-1 : \$c["chr_end"]-1
                    print g, (usechr ? "chr" : "") n, tss, \$c["chr_strand"], "MANE_Select" }' > preferred.tsv
        fi

        # first preferred TSS per gene (MANE_Select before Ensembl_canonical), only on the gene's own chromosome
        awk -F'\\t' -v fl=${flank} 'BEGIN{OFS="\\t"}
            FILENAME == ARGV[1] { if (!(\$1 in p)) { p[\$1]=\$3; pc[\$1]=\$2; ps[\$1]=\$4; src[\$1]=\$5 }; next }
            { split(\$1, a, "|"); g=a[1]
              if ((g in p) && pc[g]==\$2) { tss=p[g]; st=ps[g]; s_=src[g]; moved=(tss>\$3 ? tss-\$3 : \$3-tss) }
              else { tss=\$3; st=\$4; s_="gene_start"; moved=0 }
              s=tss-fl; if (s<0) s=0
              print \$2, s, tss+fl, \$5, 0, st, g, s_
              n[s_]++; if (moved > fl) far++ }
            END { for (k in n) print "TSS from " k ": " n[k] > "counts.txt"
                  print "Preferred TSS more than " fl " bp from the gene start (old window missed it): " far+0 > "counts.txt" }' \\
            preferred.tsv genes.tsv > raw.bed
        { echo "Annotation: GTF; promoter = TSS +/- ${flank} bp of protein-coding genes; --promoter_tss ${mode} -> \$mode"
          [ "\$mode" = gene_start ] && echo "WARNING: gene start = most upstream TSS of any isoform; consider --mane_summary or a GTF with MANE/canonical tags"
          sort -T . counts.txt; } > promoters_report.txt
    else
        # ---------------- BED: name in column 4, strand in column 6; one promoter per line ----------------
        awk -F'\\t' -v fl=${flank} 'BEGIN{OFS="\\t"} !/^(#|track|browser)/ && NF>=3 {
            st=(NF>=6) ? \$6 : "+"; tss=(st=="-") ? \$3-1 : \$2; s=tss-fl; if (s<0) s=0
            nm=(NF>=4) ? \$4 : \$1":"\$2; print \$1, s, tss+fl, nm, 0, st, nm, "bed" }' annotation.txt > raw.bed
        echo "Annotation: BED; promoter = TSS +/- ${flank} bp of each BED entry (--promoter_tss not used)" > promoters_report.txt
    fi
    LC_ALL=C sort -T . -k1,1 -k2,2n -k4,4 raw.bed | uniq > promoters.bed      # keep every gene, also genes sharing a TSS
    echo "Promoters: \$(wc -l < promoters.bed)" >> promoters_report.txt
    cat promoters_report.txt
    """

    stub:
    """
    touch promoters.bed promoters_report.txt
    """
}
