# Changelog

All notable changes to this pipeline are recorded here.
Versions follow [semantic versioning](https://semver.org): MAJOR.MINOR.PATCH.

## [Unreleased]

## [1.2.0] - 2026-12-15

### Added
- **Adapter trimming before alignment** (`TRIM_ADAPTERS`, cutadapt 5.2; `--trim_adapters`, `--adapter_r1`, `--adapter_r2`, `--trim_min_length`). TruSeq and Nextera 3' adapters are removed from both reads; cutadapt logs go to `qc/cutadapt/` and MultiQC. FastQC still runs on the raw reads.

### Changed
- **bowtie2 `--dovetail`** (`--bowtie2_dovetail`, default on): mates of fragments shorter than the read, which extend past each other, now count as proper pairs.
- Together these keep fragments shorter than the read. Without them, fragments of 120 bp or less were absent from the BAMs: on a TF CUT&RUN library (KLF5, 1M read pairs) 0% of proper pairs were <= 120 bp before and 12.9% after, with 10% more proper pairs (concordant unique 45.2% -> 53.0%). `--dovetail` alone recovered the pairs but not their true fragment length, so both changes are needed. This matters most for transcription-factor CUT&RUN; histone marks, whose fragments are mostly nucleosome-sized, change less.
- **Alignment and every later step rerun** with this version (the alignment command changed), so results differ from 1.1.x. `--trim_adapters false --bowtie2_dovetail false` reproduces the 1.1.x alignment.

## [1.1.3] - 2026-12-15

### Fixed
- **preseq read the BAM as BED text.** `preseq lc_extrap` treats its input as BAM only with `-B`; without it the counts were meaningless, so lc_extrap failed on most samples ("max count before zero is less than min required count (4) duplicates removed") and the curves it did write were not valid. `PRESEQ_LCEXTRAP` now runs `preseq lc_extrap -B -pe`. The 1.1.2 entry below put the failures down to duplicate flags; the missing `-B` is the main cause. Clearing the flag (`UNMARK_DUPLICATES`) is kept, since preseq must see every duplicate read. With `-resume` only `PRESEQ_LCEXTRAP` and MultiQC run again.

## [1.1.2] - 2026-12-14

### Fixed
- **preseq library-complexity curves.** preseq skips reads flagged as duplicates, so it was given a BAM in which it could see (almost) no duplicates: curves were close to the diagonal (no saturation) and `lc_extrap` often failed with "max count before zero is less than min required count (4) duplicates removed" (the sample then had no curve). A new step, `UNMARK_DUPLICATES`, clears the duplicate flag (samtools `--remove-flags 0x400`) on a copy of the duplicate-marked BAM before preseq. **preseq curves from earlier versions are not valid**; rerun with `-resume` to replace them (only `UNMARK_DUPLICATES`, `PRESEQ_LCEXTRAP` and MultiQC run again).
- `sort` in `PEAK_OVERLAP`, `PEAK_QC` and `PROMOTERS` writes its temporary files in the task folder (`-T .`). On the SCC a job's `/scratch/<job>` folder can be missing inside the container, which stopped a run at `PEAK_OVERLAP` ("sort: cannot create temporary file in '/scratch/...'").

## [1.1.1] - 2026-12-01

### Changed
- `scc` profile: `--mane_summary` defaults to the NCBI MANE v1.5 summary in the shared GRCh38 reference folder, so SCC runs place promoters at each gene's MANE Select TSS without extra options (`--mane_summary false` restores the gene start).

### Fixed
- `PROMOTERS` no longer drops genes (or BED entries) whose promoter starts at the same position as another one (the previous `sort -u` on chromosome + start kept only one of them). Gene-level overlap tables can therefore gain rows; on the test BED, 2,342 promoters are kept instead of 1,541.
- Optional file parameters (`--mane_summary`, `--blacklist`, `--locus_regions`, `--locus_rna`) can be switched off from the command line with `false`, `null` or `none` (previously the word was taken as a file name).

## [1.1.0] - 2026-12-01

### Added
- **Choice of TSS for promoters** (`--promoter_tss`, `--mane_summary`): `auto` (default), `mane` (MANE Select TSS from NCBI's MANE summary file, matched by Ensembl gene ID), `canonical` (GTF transcripts tagged `MANE_Select`, else `Ensembl_canonical`) or `gene_start`. On GRCh38 the GTF gene start missed the main TSS of 2,560 protein-coding genes by more than 2.5 kb.
- `overlap/promoters.bed` (with the TSS source of each gene, gene ID and strand) and `overlap/promoters_report.txt`.
- **Locus plots** (`LOCUS_PLOTS`, `bin/locus_plots.py`; `--locus_regions`, `--locus_flank`, `--locus_rna`, `--locus_rna_log2`): browser-style PNG/PDF figures of chosen loci (gene, gene cluster by regex, or coordinates) with coverage of every mark and cell type, control, MACS2 peaks, gene models and an optional RNA-seq panel.
- Tests: `tests/promoters/` (tiny GTFs and MANE file, expected output for each mode) run in CI; the test profile now draws two locus plots (with a synthetic RNA table) and CI checks them.

### Changed
- With a GTF annotation, gene-level overlaps now use the MANE/canonical TSS when available (`--promoter_tss auto`). To reproduce v1.0.0 gene tables, use `--promoter_tss gene_start`. Region- and bin-level overlaps, peaks and all other outputs are unchanged.

## [1.0.0] - 2026-11-18

First complete release: from FASTQ to QC, coverage, peaks and cross-cell-type overlaps.

### Added
- **Merging re-sequenced samples:** a sample may have several samplesheet rows (one per sequencing run); its FASTQs are merged (`MERGE_FASTQ`) before alignment.
- Samplesheet checks: required columns present and non-empty; rows of one sample must agree on `cell_type` and `mark`.
- **Peak calling against the IgG of the same cell type:**
  - `MACS2_CALLPEAK` (paired-end fragments): broad mode for marks in `--broad_marks` (default H3K27me3), narrow mode for all others.
  - `SEACR_CALLPEAK` (`--seacr_mode`, default stringent) on fragment coverage (`FRAGMENTS`).
  - `PEAK_QC`: optional `--blacklist` filtering, consensus peaks (MACS2 peaks also found by SEACR), and `peaks/peak_summary.tsv` with peak counts, median width and FRiP for each set.
- **Overlaps across cell types** for each mark (`PEAK_OVERLAP`, `UPSET_PLOT`): regions (narrow marks: merged peaks; broad marks: domains compared in fixed bins) and genes (promoter = TSS +/- `--promoter_flank`, from `PROMOTERS`), as 0/1 tables, combination counts and UpSet plots.
- MACS2 results in the MultiQC report.
- Parameters: `--broad_marks`, `--macs2_qvalue`, `--macs2_broad_cutoff`, `--macs2_gsize`, `--seacr_mode`, `--blacklist`, `--promoter_flank`, `--domain_merge_distance`, `--overlap_bin_size`.
- Test profile: hg38 blacklist; `rep2_IgG` listed twice to test merging. CI checks peak, overlap and merging outputs.
- If SEACR fails on a very sparse sample (e.g. `awk: Division by zero`), the run continues with no SEACR peaks for that sample and a warning, instead of stopping.

## [0.6.0] - 2026-11-18

### Added
- `PLOT_FINGERPRINT`: deepTools fingerprint plot per cell type (all marks + IgG), with quality metrics (Jensen-Shannon distance etc.) of each mark against that cell type's IgG.
- `TSS_PROFILE`: signal around transcription start sites per cell type: a profile plot for each window (`--profile_windows`, default 2 kb and 5 kb) and a heatmap of the largest window, k-means clustered on one mark (`--heatmap_cluster_mark`, default H3K27me3).
- Parameters `--gene_annotation` (GTF with transcript lines, or BED of transcripts; gzipped accepted), `--control_mark`, `--profile_windows`, `--heatmap_cluster_mark`, `--heatmap_kmeans`.
- Fingerprint and profile data in the MultiQC report.
- Samples of each cell type are always ordered the same way in plots: IgG first, then marks alphabetically.

## [0.5.0] - 2026-11-17

### Added
- `test` profile (`conf/test.config`) with a small public CUT&RUN dataset (nf-core test-datasets, GEO GSE145187, hg38 chr20): `nextflow run . -profile test,docker`.
- GitHub Actions CI (`.github/workflows/ci.yml`): a stub run, then the test data with Docker on the oldest supported and the latest Nextflow.
- `--bowtie2_index` accepts a `.tar.gz` of an index folder (new `UNTAR_INDEX` step) as well as an index prefix.
- `container` and `cpus` columns in the run trace.
- Singularity/Apptainer now uses pre-built Singularity images (as nf-core modules do) instead of converting Docker images; fixes `multiqc: command not found` under Singularity and skips the conversion step.

### Changed
- The bowtie2 index is now a tracked input of `ALIGN` (changing the index reruns alignment).
- FastQC reports are named by sample (`<sample>_R1/_R2`) instead of by FASTQ file name.
- Rows of `QC_summary.tsv` are always ordered by sample name.
- The test profile and the `local` profile never request more CPUs than the machine has.

### Fixed
- Compatibility with Nextflow 26.x strict syntax: run-report timestamp is now a parameter (`params.trace_report_suffix`) instead of a config variable, and `FILTER_BAM`'s per-sample `publishDir` is evaluated per task. Tested on Nextflow 24.10 and 26.10.
- CI uses `actions/checkout@v7` and `actions/upload-artifact@v7` (Node.js 24).

## [0.4.0] - 2026-11-16

### Added
- A pinned container for every process (BioContainers / Seqera community images, same tags as nf-core modules).
- `docker` and `singularity` profiles; combine with where to run, e.g. `-profile scc,singularity` or `-profile local,docker`.
- Singularity image cache in project space on the SCC.

### Changed
- Tool versions now come from containers instead of SCC modules: FastQC 0.13.0, bowtie2 2.5.5 + samtools 1.24, sambamba 1.0.1, samtools 1.25, deepTools 3.5.6, preseq 3.2.0, MultiQC 1.35.
- `QC_STATS` split into `SAMTOOLS_STATS` and `PRESEQ_LCEXTRAP` (one tool per container); preseq now reads BAM directly and retries once without the defect check.
- BAM indexing in `FILTER_BAM` uses `sambamba index` (same `.bai` output), so the step needs one tool.
- The `local` profile never requests more CPUs than the machine has; requires Nextflow >= 24.04.

### Removed
- SCC environment modules (`module` directives). Use tag `v0.3.0` to reproduce earlier module-based runs.

## [0.3.0] - 2026-11-16

### Changed
- Processes moved from `main.nf` into `modules/local/*.nf`; `main.nf` now holds only the workflow.
- Resource labels renamed to `process_low` / `process_medium` / `process_high` and defined once in `conf/base.config`.
- SCC (SGE) settings moved to `conf/scc.config`; default parameters moved to `nextflow.config`.
- The local stub-testing profile is now called `local` (the name `test` is reserved for the upcoming test dataset).

### Added
- Automatic retry (once, with doubled time limit) when the scheduler kills a job.
- `PYTHONNOUSERSITE=1` for all tasks, so tools ignore Python packages installed in the user's home directory.
- Run reports (timeline, resource report, trace) in `<outdir>/pipeline_info/`.

## [0.2.0] - 2026-11-12

### Added
- RPGC-normalized bigWigs (deepTools `bamCoverage`).
- FastQC on raw reads.
- Per-sample QC: `samtools flagstat`, preseq library complexity, and a combined `QC_summary.tsv` (raw read pairs, mapping, duplication, final reads).
- MultiQC report (FastQC, bowtie2, sambamba markdup, flagstat, preseq).

### Changed
- bowtie2 now runs with `--reorder`, so identical input gives identical output.

## [0.1.0] - 2026-11-10

### Added
- Samplesheet input (`sample`, `cell_type`, `mark`, `fastq_1`, `fastq_2`).
- Alignment with bowtie2 (`--local`, paired-end) piped to samtools.
- Sorting and duplicate marking with sambamba; filtering to uniquely mapped, non-duplicate reads.
- SCC (SGE) profile and `-stub-run` support.
