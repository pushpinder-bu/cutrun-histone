// Test of the PROMOTERS step on tiny GTFs (CTNNB1 and NCL, whose gene start is not their main TSS).
//   nextflow run tests/promoters/main.nf -profile docker --gtf <gtf> --promoter_tss <mode> [--mane_summary <file>]
// CI compares promoters.bed with tests/promoters/expected_<case>.bed
include { PROMOTERS } from '../../modules/local/promoters'

workflow {
    PROMOTERS(file(params.gtf, checkIfExists: true),
              file(params.mane_summary ?: "${projectDir}/../../assets/NO_FILE", checkIfExists: true))
}
