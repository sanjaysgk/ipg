# sanjaysgk/ipg: Usage

## :warning: Please read this documentation on the nf-core website: [https://github.com/sanjaysgk/ipg/usage](https://github.com/sanjaysgk/ipg/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

The pipeline has three steps, chosen with `--step`, that are normally run one after another: build a
sample-specific cryptic peptide database from RNA-seq (`db_construct`), search immunopeptidomics
spectra against it (`ms_search`), and optionally run the two-phase `db_compare` and `origins`
analysis on search results (`post_ms`). Each step has its own samplesheet. This page describes the
inputs and the main options of each step; every parameter is listed in [parameters.md](parameters.md)
and the files each step writes are described in [output.md](output.md).

For a quick install-verification run that needs no reference downloads or HPC, see [docs/testing.md](testing.md) — three commands, ~15 minutes.

## Samplesheet input

`--step db_construct` takes an RNA-seq samplesheet via `--input`: a comma-separated file with a
header row. Only `sample` and `fastq_1` are required.

```bash
--input '[path to samplesheet file]'
```

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2,strandedness,rep,condition
MB231_IFNpos,/data/IFNpos_L001_R1.fastq.gz,/data/IFNpos_L001_R2.fastq.gz,auto,1,IFN_pos
MB231_IFNpos,/data/IFNpos_L002_R1.fastq.gz,/data/IFNpos_L002_R2.fastq.gz,auto,2,IFN_pos
D122_lung,/data/D122_lung_R1.fastq.gz,/data/D122_lung_R2.fastq.gz,reverse,,
```

| Column         | Required | Description                                                                                                                                                                                                                                     |
| -------------- | -------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`       | yes      | Sample name, no spaces. Rows sharing a `sample` are merged into one sample (see below). One cryptic database is built per sample.                                                                                                               |
| `fastq_1`      | yes      | Read 1 FastQ, gzipped (`.fastq.gz` or `.fq.gz`).                                                                                                                                                                                                |
| `fastq_2`      | no       | Read 2 FastQ. Leave empty for single-end data.                                                                                                                                                                                                  |
| `strandedness` | no       | `forward`, `reverse`, `unstranded` or `auto` (default). `auto` is resolved from RSeQC `infer_experiment`; an explicit value is used as given, with a warning if `infer_experiment` disagrees. The call threshold is `--strandedness_threshold`. |
| `rep`          | no       | Positive integer replicate number. When every row of a sample has one, read groups are named `rg<rep>`; otherwise rows are numbered in FastQ name order. Must be unique within a sample.                                                        |
| `condition`    | no       | Single-token label such as `IFN_pos`, carried through as metadata. All rows of one sample must share the same condition; a sample that mixes conditions is rejected.                                                                            |

### Several rows for one sample (lanes, technical replicates)

Rows that share a `sample` value are not concatenated. Each row is aligned separately with its own
read group, and the alignments are merged at duplicate marking, so variant calling and transcript
assembly see one sample with properly separated read groups. A sample with a single row is processed
unchanged, with output names equal to the sample name.

Biological replicates or conditions you want to keep apart should use different `sample` names.

Example samplesheets: [`assets/samplesheet.csv`](../assets/samplesheet.csv) (minimal) and
[`assets/samplesheet_D122_lung.csv`](../assets/samplesheet_D122_lung.csv) (a real run).

The full list of parameters, with types and defaults, is in [parameters.md](parameters.md).

## Pipeline steps

The pipeline supports three entry points via `--step`:

| Step                     | Description                                                                                         |
| ------------------------ | --------------------------------------------------------------------------------------------------- |
| `db_construct` (default) | Full pipeline from paired-end FASTQ to cryptic peptide FASTA database                               |
| `ms_search`              | Open-source MS database search (MSFragger/Comet/Sage/PEAKS) + mokapot + MS2Rescore + integration    |
| `post_ms`                | Post-MS search analysis only: two-phase `db_compare` + `origins` on PEAKS/search engine PSM results |

## Reference genome (`--step db_construct`)

`db_construct` needs a genome, a gene annotation and the GATK known-sites resources. There are two
ways to supply them.

**`--genome GRCh38`** resolves everything from public sources: the GENCODE v44 primary assembly and
annotation, the matching RSeQC gene model, and the Broad hg38 resource bundle (dbSNP 138, known
indels, Mills and 1000G indels, and the ExAC common-variant germline resource). The STAR index,
`.fai` and `.dict` are built on the first run. Building the STAR index takes about 32 GB of memory
and 30 to 60 minutes; add `--save_reference` to keep the built files under `<outdir>/reference/` and
pass them back on later runs.

**Explicit paths** override any value that `--genome` would resolve, and are the way to run offline
or with another genome build:

| Parameter                                        | Description                                                                                           |
| ------------------------------------------------ | ----------------------------------------------------------------------------------------------------- |
| `--fasta`                                        | Genome FASTA, plain or gzipped.                                                                       |
| `--fasta_fai`, `--fasta_dict`                    | samtools index and GATK sequence dictionary. Built if not given.                                      |
| `--gtf`                                          | Gene annotation GTF, plain or gzipped. Its contig names must match the FASTA.                         |
| `--star_index`                                   | STAR index directory built from the same FASTA and GTF. Built if not given.                           |
| `--rseqc_bed`                                    | Gene model BED for RSeQC `infer_experiment`, used to resolve `strandedness: auto`.                    |
| `--dbsnp`, `--known_indels`, `--mills`           | Known-sites VCFs for base quality score recalibration, each with its index (`--dbsnp_tbi` and so on). |
| `--germline_resource`, `--germline_resource_tbi` | Population allele-frequency VCF used by Mutect2 to separate germline from somatic variants.           |
| `--save_reference`                               | Publish built or downloaded reference files to `<outdir>/reference/`.                                 |

All reference files must use the same contig naming (`chr1` or `1`); a mismatch between the STAR
index and the FASTA is the most common cause of a failure at the first GATK step.

Variants are always called with Mutect2 in tumour-only mode. `--include_variant_peptides` (default
`true`) adds peptides that carry the called variants to the cryptic database; set it to `false` to
build the database from the reference sequence of the assembled transcripts only.

## Variant annotation (optional)

The `vcf_annotate_all` subworkflow annotates the Mutect2 sites-only callset with
Ensembl VEP and SnpEff. It is a **leaf branch** — annotated VCFs are published to
`<outdir>/annotation/` and do **not** feed the cryptic-peptide database. It runs
during `--step db_construct` only when `--tools` is set.

```bash
nextflow run sanjaysgk/ipg --tools vep,snpeff [other args]
```

| Param                                                    | Default                           | Notes                                                                                                                                                                                     |
| -------------------------------------------------------- | --------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--tools`                                                | `null`                            | Comma list: `vep`, `snpeff`, `alphamissense`. Unset = annotation skipped.                                                                                                                 |
| `--vep_cache`                                            | auto-download                     | Pre-stage on shared storage (the cache is ~25 GB) and pass the path to avoid re-downloading every run.                                                                                    |
| `--vep_genome` / `--vep_species` / `--vep_cache_version` | `GRCh38` / `homo_sapiens` / `113` | Must match the staged cache.                                                                                                                                                              |
| `--snpeff_cache`                                         | auto-download                     | Pre-stage as above.                                                                                                                                                                       |
| `--snpeff_db`                                            | `GRCh38.105`                      | Pin to the cache version.                                                                                                                                                                 |
| `--alphamissense_tsv`                                    | `null`                            | Path to `AlphaMissense_hg38.tsv.gz` (with sibling `.tbi`). Adds the AlphaMissense VEP plugin. Requires `alphamissense` in `--tools`; if the file is unset the plugin is silently skipped. |

VEP and SnpEff caches are auto-downloaded if unset, but on offline HPC nodes you
should pre-stage them and pass the paths. AlphaMissense data is available from
[google-deepmind/alphamissense](https://github.com/google-deepmind/alphamissense)
(hg38 TSV + tabix index).

## MS search (`--step ms_search`)

Searches immunopeptidomics spectra against the cryptic database with up to four engines in
parallel, rescores each engine's PSMs with MS2Rescore and mokapot, then merges the engines into one
peptide list at a class-separated FDR (`--integrate_fdr`, default 1%).

### MS samplesheet

Passed with `--ms_input`. Only `sample` and `ms_file` are required.

```csv title="ms_samplesheet.csv"
sample,ms_file,condition,fraction,replicate,db
MB231_IFNpos,/data/IFNpos_pool1.mzML,IFN_pos,1,rep1,results/db_construct/MB231_IFNpos/MB231_IFNpos_cryptic.fasta
MB231_IFNpos,/data/IFNpos_pool2.mzML,IFN_pos,2,rep1,results/db_construct/MB231_IFNpos/MB231_IFNpos_cryptic.fasta
```

| Column      | Required | Description                                                                                                                                                                          |
| ----------- | -------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `sample`    | yes      | Sample name, no spaces. All MS files of one sample are searched together and reported as one sample.                                                                                 |
| `ms_file`   | yes      | `.raw`, `.mzML`, `.mgf`, or a Bruker `.d` directory. `.raw` and `.d` are converted to mzML first.                                                                                    |
| `condition` | no       | Condition label, used to group runs for FlashLFQ quantification.                                                                                                                     |
| `fraction`  | no       | 1-based fraction index for pre-fractionated samples. Defaults to 1.                                                                                                                  |
| `replicate` | no       | Replicate label such as `rep1`.                                                                                                                                                      |
| `db`        | no       | Cryptic FASTA this sample is searched against, usually the `db_construct` output for the matching RNA-seq sample. All rows of one sample must agree. Falls back to `--search_fasta`. |

### Main parameters

| Parameter           | Description                                                                                                                                                                |
| ------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--ms_input`        | MS samplesheet (above).                                                                                                                                                    |
| `--search_fasta`    | Cryptic FASTA used for samples without a `db` column. Decoys are generated automatically.                                                                                  |
| `--db_search_mode`  | `appended` (default): canonical proteome and cryptic DB searched together, FDR separated by class. `cryptic_only`: cryptic DB alone. `separate`: independent searches.     |
| `--canonical_fasta` | Local canonical proteome. If unset, the UniProt human reference proteome (`--canonical_proteome_url`) is downloaded and cached.                                            |
| `--ms_engines`      | Comma-separated list from `msfragger,comet,sage,peaks`. Default `msfragger`.                                                                                               |
| `--instrument`      | `orbitrap` or `timsTOF`; selects the shipped search presets.                                                                                                               |
| `--mod_type`        | `mod`, `nomod`, `TMT10`, `TMT16`, `mhcii` or `lowres`.                                                                                                                     |
| `--peptide_length`  | Single length or range, e.g. `'8-12'` for MHC class I.                                                                                                                     |
| `--msfragger_split` | Split the database into N chunks for MSFragger. Needed for large no-enzyme cryptic databases whose fragment index does not fit in memory; results match an unsplit search. |
| `--peaks_psm_csv`   | PEAKS Studio `db.psms.csv` export, required when `peaks` is selected.                                                                                                      |

### MSFragger licence

MSFragger is free for academic use but needs a licence key. Store it once as a Nextflow secret; it
is passed to the task as an environment variable and never written to the work directory:

```bash
nextflow secrets set MSFRAGGER_LICENSE '<your key>'
```

Alternatively point `--msfragger_jar` at a downloaded MSFragger JAR.

### Example

```bash
nextflow run sanjaysgk/ipg -profile singularity \
    --step ms_search \
    --ms_input        ms_samplesheet.csv \
    --ms_engines      msfragger,comet,sage \
    --instrument      orbitrap \
    --mod_type        mod \
    --peptide_length  '8-12' \
    --msfragger_split 8 \
    --outdir          results_ms
```

### How peptides are classified

Every peptide is assigned a class from the proteins it maps to, and FDR is estimated separately for
each class, so the small cryptic class is not hidden behind the much larger canonical one.

| Class       | Meaning                                                                                                       |
| ----------- | ------------------------------------------------------------------------------------------------------------- |
| `canonical` | Maps to at least one canonical protein (accession starts with `sp\|` or `tr\|` by default). Canonical wins.   |
| `cryptic`   | Maps only to cryptic ORFs built by `db_construct`.                                                            |
| `other`     | Maps to neither pattern, e.g. contaminants or iRT peptides. Kept and reported unless `--filter_other` is set. |

`integrated_peptides.tsv` also carries `class_detail`, which separates `canonical_only` from
`overlap` (shared by a canonical and a cryptic protein), and the `#engine` column, so the peptides
found by two or more engines can be pulled out with a simple filter.

Related parameters:

| Parameter                                    | Description                                                                                                                                                                                           |
| -------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--integrate_fdr`                            | Per-class peptide and PSM FDR applied when the engines are merged. Default `0.01`.                                                                                                                    |
| `--canonical_protein_prefixes`               | Comma-separated accession prefixes treated as canonical. Default `sp\|,tr\|`.                                                                                                                         |
| `--canonical_id_regex`, `--cryptic_id_regex` | Regular expressions for databases with other header styles. Override the defaults above.                                                                                                              |
| `--gene_regex`, `--species_regex`            | How gene and species names are read from FASTA headers. Defaults follow UniProt (`GN=`, `OS=`).                                                                                                       |
| `--filter_other`                             | Drop `other` peptides before FDR instead of reporting them.                                                                                                                                           |
| `--remap_peptides`                           | Match every peptide against the full database before classification, instead of trusting the protein list each engine reports. Recommended for split MSFragger searches, which under-report proteins. |
| `--remap_il_equivalent`                      | With `--remap_peptides`, treat I and L as the same residue, so an I/L-only difference from a canonical protein is not called cryptic. Default `true`.                                                 |
| `--run_protein_group_fdr`                    | Also run PickedGroupFDR for a protein (ORF) group FDR at `--protein_group_fdr`. `--protein_group_fdr_class cryptic` restricts it to cryptic ORFs.                                                     |

With `--remap_peptides`, cryptic entries are matched one ORF at a time. `squish` joins the ORFs of a
transcript with a `WWWWW` separator, so a peptide found only across one of those joins does not exist
in any real ORF. It is reported with `class_detail` `artificial` (class `other`) rather than as
cryptic. Without remapping, or without the `origins` step, such peptides can still appear as cryptic.

### Rescoring and FDR

Each engine's PSMs are rescored with MS2Rescore (MS2PIP fragment-intensity and DeepLC retention-time
features) before the engines are merged. The reported FDR is always `--integrate_fdr`; the mokapot
thresholds below only control how the rescoring model is trained.

| Parameter                                   | Description                                                                                                                                                                                        |
| ------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--ms2rescore_engine`                       | `mokapot` (default) or `percolator`.                                                                                                                                                               |
| `--mokapot_train_fdr`, `--mokapot_test_fdr` | Internal training and calibration thresholds, default `0.1`. Raise towards `0.5` for a small database or a run with few identifications, where mokapot stops with `no target PSMs below eval_fdr`. |
| `--ms2rescore_write_report`                 | Write the MS2Rescore HTML QC report. Off by default because the report fails when retention-time predictions are sparse.                                                                           |
| `--skip_ms2rescore`                         | Merge the engines on their own scores, without rescoring.                                                                                                                                          |
| `--skip_integrate_engines`                  | Stop after the per-engine results. Implied by `--skip_ms2rescore`.                                                                                                                                 |
| `--msfragger_mem`                           | MSFragger Java heap in GB, default `8`. Raise it, or use `--msfragger_split`, for large databases.                                                                                                 |
| `--peaks_min_match_fraction`                | Minimum fraction of PEAKS rows that must be matched back to a scan number, default `0.98`. The run stops below it.                                                                                 |

### Confidence and origin of cryptic peptides

These optional steps add evidence columns to the integrated peptide table. None of them removes a
peptide.

| Parameter                                             | Description                                                                                                                                                                                                 |
| ----------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--cryptic_min_spec_pearson`, `--cryptic_max_rt_diff` | Thresholds on the MS2PIP spectral correlation and the DeepLC retention-time error. A cryptic peptide meeting them gets `spectral_status` `pass`. Unset, the two values are reported without a pass or fail. |
| `--run_pepquery`                                      | Validate each cryptic peptide at the spectrum level with PepQuery2 and add `pepquery_status`.                                                                                                               |
| `--run_annotate_origin`                               | Trace each cryptic peptide back to its ORF, transcript, gene, locus and gffcompare class code. Needs the three files below.                                                                                 |
| `--origin_orf_fasta`                                  | The 3-frame translation written by `db_construct` (`*_3translate.fasta`).                                                                                                                                   |
| `--origin_gtf`, `--origin_tmap`                       | gffcompare `.combined.gtf` and `.tmap` from `db_construct`.                                                                                                                                                 |
| `--annotate_with_ensembl`                             | Also call the region (5'UTR, CDS, 3'UTR, intron), reading frame and biotype with `origins`, which queries Ensembl. Default `true`; set `false` for a run with no network access.                            |
| `--origin_transcriptome`, `--origin_tracking`         | Transcriptome FASTA and gffcompare `.tracking` for the Ensembl pass.                                                                                                                                        |
| `--run_cryptic_report`                                | Write an HTML report per sample: class breakdown, agreement between engines, PepQuery and spectral confidence, novelty class and origin.                                                                    |

### De novo sequencing (optional)

`--run_denovo` runs InstaNovo on the same spectra, alongside the database search. Each predicted
peptide is then looked up in the cryptic and canonical databases and labelled `canonical`, `cryptic`
or `novel` (in neither). De novo results are written to their own table and are not merged into the
database-search peptide list.

| Parameter              | Description                                                               |
| ---------------------- | ------------------------------------------------------------------------- |
| `--denovo_engines`     | De novo engines to run. Only `instanovo` is available.                    |
| `--denovo_min_logprob` | Drop predictions with a log-probability below this value. Default `-0.5`. |
| `--denovo_min_length`  | Drop predicted peptides shorter than this. Default `7`.                   |

De novo predictions are filtered on this score only; there is no FDR estimate for them yet.

### Optional immunoinformatics (HLA binding, motifs, quantification)

Any subset of five downstream tools can be appended to `ms_search` by flipping
the matching `--run_*` flag on. Each tool is independent and requires its own
inputs:

| Flag                 | Tool             | Extra inputs                                                        |
| -------------------- | ---------------- | ------------------------------------------------------------------- |
| `--run_netmhcpan`    | netMHCpan-4.1    | `--netmhcpan_path` (binary), `--hla` (comma-list)                   |
| `--run_netmhciipan`  | netMHCIIpan-4.3  | `--netmhciipan_path`, `--hla`                                       |
| `--run_gibbscluster` | GibbsCluster-2.0 | `--gibbscluster_path` (Perl script), optional `--gibbs_clusters`    |
| `--run_flashlfq`     | FlashLFQ 2.1.4   | none (bioconda)                                                     |
| `--run_blastp_host`  | blastp-short     | `--blast_db` (pre-built prefix), `--host_species` (default `HUMAN`) |

When at least one flag is on, an HTML summary is produced per sample at
`<outdir>/<sample>_immunoinformatics_report.html`.

## Post-MS samplesheet (`--step post_ms`)

When using `--step post_ms`, you need a separate samplesheet with the PSM results from your MS search:

```csv title="post_ms_samplesheet.csv"
sample,cryptic_psm_csv,uniprot_psm_csv,cryptic_decoy_score,uniprot_decoy_score
D122_liver,/path/to/D122_Liver_Cryptic_DB.db.psms.csv,/path/to/D122_Liver_Uniprot_DB.db.psms.csv,44.43,36.48
```

| Column                | Description                                                           |
| --------------------- | --------------------------------------------------------------------- |
| `sample`              | Sample identifier (must match across runs)                            |
| `cryptic_psm_csv`     | Full path to PSM CSV from search against the cryptic peptide database |
| `uniprot_psm_csv`     | Full path to PSM CSV from search against the UniProt database         |
| `cryptic_decoy_score` | -10lgP decoy threshold for the cryptic DB search                      |
| `uniprot_decoy_score` | -10lgP decoy threshold for the UniProt DB search                      |

Additional required parameters for `--step post_ms`:

| Parameter               | Description                                                             |
| ----------------------- | ----------------------------------------------------------------------- |
| `--post_ms_input`       | Path to the post-MS samplesheet CSV                                     |
| `--uniprot_fasta`       | Path to the UniProt FASTA database used for origins analysis            |
| `--transcriptome_fasta` | Path to the transcriptome FASTA from DB construction (`gffread` output) |
| `--prefix_tracking`     | Path to the gffcompare `.tracking` file from DB construction            |

Example command:

```bash
pixi run nextflow run . -profile pixi,monash \
    --step post_ms \
    --post_ms_input       post_ms_samplesheet.csv \
    --uniprot_fasta       /path/to/uniprotkb_human.fasta \
    --transcriptome_fasta /path/to/transcriptome.fa \
    --prefix_tracking     /path/to/prefix.tracking \
    --outdir              results_post_ms
```

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run sanjaysgk/ipg --input ./samplesheet.csv --outdir ./results --genome GRCh38 -profile singularity
```

This will launch the pipeline with the `singularity` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run sanjaysgk/ipg -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull sanjaysgk/ipg
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [sanjaysgk/ipg releases page](https://github.com/sanjaysgk/ipg/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://hpc.github.io/charliecloud/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/usage/configuration#max-resources) and [tuning workflow resources](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/usage/configuration#updating-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/usage/configuration#customising-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
