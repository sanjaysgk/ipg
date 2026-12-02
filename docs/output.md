# sanjaysgk/ipg: Output

## Introduction

This document describes the output produced by each step of the pipeline. All paths are relative to
the directory given with `--outdir`.

Unless a step below says otherwise, a process writes to a directory named after its tool
(`star/`, `gatk4/`, `stringtie/` and so on), and file names start with the sample name.

## Pipeline overview

- [Database construction](#database-construction---step-db_construct) (`--step db_construct`)
  - [Cryptic database](#cryptic-database): the FASTA to search, and the files needed to trace a peptide back to its transcript
  - [Alignment and strandedness](#alignment-and-strandedness)
  - [Transcript assembly](#transcript-assembly)
  - [Variant calling](#variant-calling)
  - [Variant annotation](#variant-annotation) (optional)
  - [Reference files](#reference-files) (optional)
- [MS search](#ms-search---step-ms_search) (`--step ms_search`)
  - [Integrated peptides](#integrated-peptides): the final peptide and PSM tables
  - [Search databases](#search-databases)
  - [Per-engine results](#per-engine-results)
  - [Protein group FDR](#protein-group-fdr) (optional)
  - [Origin, confidence and report](#origin-confidence-and-report) (optional)
  - [De novo](#de-novo) (optional)
- [Post-MS analysis](#post-ms-analysis---step-post_ms) (`--step post_ms`)
- [Quality control and run information](#quality-control-and-run-information)

## Database construction (`--step db_construct`)

### Cryptic database

<details markdown="1">
<summary>Output files</summary>

- `db_construct/<sample>/`
  - `<sample>_cryptic.fasta`: the cryptic peptide database. This is the file to pass to `ms_search`.
  - `*_reference_transcriptome.fasta`: assembled transcripts with the reference sequence.
  - `*_unmasked_transcriptome.fasta`, `*_indel_transcriptome.fasta`: the same transcripts carrying the called SNVs and indels. Present with `--include_variant_peptides`.
  - `*_3translate.fasta`: 3-frame translation of each transcriptome, one file per transcriptome above.
  - `*.combined_sorted*.gtf`: the assembled annotation in the coordinates of each transcriptome.
  - `*_tt.log`, `*_squish.log`: logs from `triple_translate` and `squish`.
- `curate/`
  - `<sample>_unmasked.vcf`, `<sample>_indel.vcf`: the variants applied to the transcripts, split into SNVs and indels.

</details>

Each entry of the cryptic FASTA is one assembled transcript. Its open reading frames, from all three
forward frames, are joined into a single sequence with a `WWWWW` separator, which keeps the database
small enough to search without an enzyme. A peptide that spans a separator does not exist in any
real ORF; see [how peptides are classified](usage.md#how-peptides-are-classified).

Keep `*_reference_transcriptome.fasta` and the gffcompare files below: `post_ms` and the origin
annotation in `ms_search` need them.

### Alignment and strandedness

<details markdown="1">
<summary>Output files</summary>

- `star/`
  - `*.Aligned.sortedByCoord.out.bam`: STAR two-pass alignment, one per samplesheet row.
  - `*.Log.final.out`, `*.SJ.out.tab`: alignment summary and splice junctions.
- `rseqc/`
  - `*.infer_experiment.txt`: strandedness estimate, used when the samplesheet says `auto`.

</details>

A sample with several samplesheet rows has one alignment per row, named `<sample>_rg<n>`. The rows
are merged into one sample when duplicates are marked.

### Transcript assembly

<details markdown="1">
<summary>Output files</summary>

- `stringtie/`
  - `<sample>.transcripts.gtf`: transcripts assembled by StringTie, guided by the reference annotation.
  - `<sample>.gene.abundance.txt`, `<sample>.coverage.gtf`, `<sample>.ballgown/`: expression estimates.
- `gffcompare/`
  - `<sample>.combined.gtf`: assembled transcripts compared with the reference, with a class code for each.
  - `<sample>.tracking`: maps each `TCONS_` transcript to its reference transcript and class code.
  - `*.tmap`, `*.refmap`, `<sample>.loci`, `<sample>.stats`: per-transcript and summary comparison tables.

</details>

The gffcompare class code says how a transcript relates to the annotation (for example `=` for an
exact match, `u` for intergenic, `x` for antisense) and is what the origin steps report as the
novelty class of a cryptic peptide.

### Variant calling

<details markdown="1">
<summary>Output files</summary>

- `gatk4/`
  - `<sample>_markdup.bam`, `<sample>.splitN.bam`, `<sample>.recal.bam`: the alignment after duplicate marking, splitting of spliced reads, and base quality score recalibration.
  - `<sample>.vcf.gz`: raw Mutect2 calls.
  - `<sample>.filtered.vcf.gz`: calls after `FilterMutectCalls`, with the filtering statistics alongside.
  - `<sample>.pass.vcf.gz`: calls that pass all filters. These are the variants used for the database.
  - `<sample>.contamination.table`, `<sample>.segmentation.table`, `<sample>.pileups.table`: contamination estimate.
  - `<sample>.pdf`, `<sample>.csv`: recalibration plots from `AnalyzeCovariates`.
- `baserecalibrator/`
  - `<sample>.recal_before.table`, `<sample>.recal_after.table`: recalibration tables.
- `samtools/`
  - BAM indexes and intermediate sorted alignments.

</details>

Variants are called from RNA-seq with Mutect2 in tumour-only mode. The BAM files are large; once the
run has finished, only `<sample>.pass.vcf.gz` is needed to reproduce the database.

### Variant annotation

<details markdown="1">
<summary>Output files</summary>

- `annotation/`
  - `vep/`: VCF annotated with Ensembl VEP, and its summary report.
  - `snpeff/`: VCF annotated with SnpEff, and its summary report.

</details>

Written only when `--tools` is set. Annotated VCFs are for inspection and do not feed the cryptic
database.

### Reference files

<details markdown="1">
<summary>Output files</summary>

- `reference/genome/`
  - Decompressed FASTA and GTF, the `.fai` and `.dict`, and the STAR index.

</details>

Written only with `--save_reference`. Pass these paths back with `--fasta`, `--gtf`, `--star_index`
and so on to skip rebuilding them.

## MS search (`--step ms_search`)

### Integrated peptides

<details markdown="1">
<summary>Output files</summary>

- `ms_search/<sample>/integrate/`
  - `integrated_peptides.tsv`: one row per peptide that passes the FDR, merged across engines.
  - `integrated_psms.tsv`: one row per spectrum.
  - `chimeric_PSMs.txt`, `chimera_only_peptides.txt`: spectra for which the engines report different peptides, and peptides seen only in such spectra.

</details>

`integrated_peptides.tsv` is the main result. Its columns:

| Column                                         | Description                                                                                                                      |
| ---------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------- |
| `peptide`, `length`                            | Peptide sequence without modifications, and its length.                                                                          |
| `peptidoform`                                  | The modified forms identified, separated by `;`.                                                                                 |
| `protein_list`                                 | Proteins the peptide maps to, as the union of what each engine reported.                                                         |
| `protein_list_remap`                           | With `--remap_peptides`: every database protein that contains the peptide. Empty when it was found only across an ORF separator. |
| `protein_list_by_engine`                       | The protein list each engine reported on its own.                                                                                |
| `class`                                        | `canonical`, `cryptic` or `other`.                                                                                               |
| `class_detail`                                 | `canonical_only`, `overlap`, `cryptic`, `other` or `artificial`.                                                                 |
| `gene`, `species`, `description leftmost`      | Read from the FASTA headers of the mapped proteins.                                                                              |
| `engine`                                       | Engines that identified the peptide. The `#engine` column is their count.                                                        |
| `peptide_qval`, `peptide_score`, `peptide_PEP` | Peptide-level q-value, score and posterior error probability, one value per engine.                                              |
| `rescoring:spec_pearson`                       | Best correlation between the observed fragment intensities and the MS2PIP prediction.                                            |
| `rescoring:rt_diff_best`                       | Smallest difference between the observed retention time and the DeepLC prediction.                                               |

`integrated_psms.tsv` has the same protein and class columns per spectrum, with `scan_id`, `run`,
PSM-level scores, precursor m/z, retention time and ion mobility.

Peptides and PSMs are filtered at `--integrate_fdr` within each class. `class` and `class_detail` are
explained in [how peptides are classified](usage.md#how-peptides-are-classified).

### Search databases

<details markdown="1">
<summary>Output files</summary>

- `ms_search/fasta/<database>/`
  - `<database>.fasta`: the database that was searched. In `appended` mode this is the canonical proteome plus the cryptic database.
  - `<database>_tda.fasta`: the same with reversed decoys (`rev_` prefix) added.

</details>

### Per-engine results

<details markdown="1">
<summary>Output files</summary>

- `ms_search/mzML/`
  - mzML files converted from Thermo `.raw` input.
- `ms_search/<sample>/msfragger/`, `ms_search/<sample>/comet/`, `ms_search/<sample>/sage/`
  - Each engine's search results (`.pin`) and its search log.
- `ms_search/<sample>/convert/`
  - `.mgf` spectra and scan-number lookups used for rescoring.
- `ms_search/<sample>/ms2rescore/`
  - `<engine>.psms.tsv`: rescored PSMs for one engine. These are the input to the integration step.
  - `<engine>.mokapot.psms.txt`, `<engine>.mokapot.decoy.psms.txt`: mokapot target and decoy results.
  - `<engine>.report.html`: MS2Rescore QC report, with `--ms2rescore_write_report`.
  - `<engine>_pipeline_log.txt`: MS2Rescore log.

</details>

### Protein group FDR

<details markdown="1">
<summary>Output files</summary>

- `ms_search/<sample>/protein_group_fdr/`
  - `*_protein_groups.tsv`: protein (ORF) groups with a group-level q-value from PickedGroupFDR, one file per engine.

</details>

Written with `--run_protein_group_fdr`.

### Origin, confidence and report

<details markdown="1">
<summary>Output files</summary>

- `annotate/`
  - `integrated_peptides_origin.tsv`: the peptide table with the source ORF, transcript, gene, locus and gffcompare class code of each cryptic peptide (`--run_annotate_origin`).
- `merge/`
  - `integrated_peptides_origin_region.tsv`: the same with the region, reading frame and biotype from the Ensembl pass (`--annotate_with_ensembl`).
- `pepquery/`
  - `pepquery_out/`: PepQuery2 results, and `integrated_peptides_validated.tsv`, the peptide table with `pepquery_status` (`--run_pepquery`).
- `cryptic/`
  - `<sample>_cryptic_report.html`: the cryptic discovery report (`--run_cryptic_report`).
  - `<sample>_cryptic_summary.tsv`: the counts shown in the report.

</details>

The optional immunoinformatics tools write to `netmhcpan/`, `netmhciipan/`, `gibbscluster/`,
`flashlfq/` and `blastp/`.

### De novo

<details markdown="1">
<summary>Output files</summary>

- `ms_search/<sample>/denovo/`
  - `*.denovo.csv`: InstaNovo predictions for each run.
  - `*.denovo_classified.tsv`: predictions that pass the score and length filters, labelled `canonical`, `cryptic` or `novel`.

</details>

Written with `--run_denovo`.

## Post-MS analysis (`--step post_ms`)

<details markdown="1">
<summary>Output files</summary>

- `post_ms/phase1/db_compare/`
  - `*_cryptic_only.txt`: peptides identified only in the cryptic database search.
  - `*.png`, `*.csv`: comparison plots and tables.
- `post_ms/phase1/origins/`
  - `*_origins_discard.txt`: cryptic-only peptides that turn out to be explained by an annotated protein.
  - `*_origins_unconventional.txt`: peptides from an unconventional source.
- `post_ms/phase2/db_compare/`
  - `*_unambiguous_unconventional.txt`: unconventional peptides left after the comparison is repeated with the two phase 1 lists.
- `post_ms/phase2/origins/`
  - `*_origins_*.csv`: the final table, with the transcript, region and reading frame each peptide comes from.

</details>

Phase 1 compares the cryptic and UniProt searches and runs `origins` in its simple mode to sort the
cryptic-only peptides. Phase 2 repeats the comparison with those lists and runs `origins` in full
mode on what remains. The phase 2 `origins` table is the result to use. A peptide reported as
in-frame in an annotated coding sequence is conventional, which is expected for part of the list.

## Quality control and run information

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads: the quality score distribution, per-base sequence content, adapter contamination and overrepresented sequences.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) collects the QC results of the run into one report, together with the versions of the software used.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`, `execution_trace_<timestamp>.txt` and `pipeline_dag_<timestamp>.html`.
  - `params_<timestamp>.json`: parameters used by the run.
  - `sanjaysgk_ipg_software_mqc_versions.yml`: versions of the software used.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) reports run times and resource usage for every task, which helps when troubleshooting a failed run.
