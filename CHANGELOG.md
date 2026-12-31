# nf-core/chipseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased] - local modifications on top of 2.1.0

### Added

- Fix: with `--macs_gsize` unset and a blacklist (`--blacklist`, `--censat_blacklist_classes` or `--exclude_contigs`), MACS3 ran for only one IP per run. The khmer genome size reached `MACS3_CALLPEAK` as a one-item queue channel (the include-regions BED that `GENOME_INCLUDE_FASTA` reads is a process output), so only the first IP to arrive was called; the others were dropped without an error. Runs with one IP were not affected. The genome size is now a value channel. `tests/macs3_gsize/run_test.sh` checks that 3 IPs sharing one input get 3 MACS3 tasks.
- Samplesheet replicate numbers may have gaps (e.g. replicates 1 and 3 only, or an input with only replicate 2), so a samplesheet can be split into one run per input library while every library keeps its own replicate number in its file names (`<sample>_REP<n>`). `bin/check_samplesheet.py` now requires integers >= 1 instead of 1..n, and no longer assumes a replicate 1 exists. Pairing of IPs with their `control` + `control_replicate`, merging of re-sequenced runs and consensus grouping already worked by ID; `tests/replicate_gaps/run_test.sh` checks them on split samplesheets.
- Alignment screen: sequencing-depth rules. Libraries below `--screen_min_fragments` (15M sequenced fragments) fail and below `--screen_warn_fragments` (20M) are flagged; IP libraries with ≥ `--screen_ip_input_flag_ratio` (1.2) × their input's fragments are flagged and with > `--screen_ip_input_fail_ratio` (2) × fail, except IPs whose control is listed in `--screen_ratio_exempt_controls`. `screen_libraries.tsv` gains `ip_input_ratio` and `fail_reasons` (added after `flags`, so existing columns keep their positions).
- Alignment screen (`--screen`): the same samplesheet, reference, Trim Galore and Bowtie2 settings on a random subsample of each sequencing run (`--screen_reads`, default 100,000; seeded). Reports % of fragments aligned as proper pairs (single-end: aligned) with its standard error, re-samples runs that fail within `--screen_resample_z` (2.576) SE of `--screen_min_align_pct` (60), pools runs into libraries (weighted by run size) and flags IP libraries whose input fails. Writes `screen/screen_runs.tsv` and `screen/screen_libraries.tsv`. `--screen_blast` BLASTs unaligned reads of failing runs (megablast, core_nt by default) and downloads the database into `--screen_blast_db` first if it is missing.
- CenSat secondary-class rules (`--censat_secondary_rules`, default `assets/censat_secondary_rules.tsv`), decided from the CenSat v2.1 summary: split on `;` as well as `,`; `rnd-6_family-13719,20` -> `rnd-6_family-13719` + `rnd-6_family-13720`; HOR suffix fragments joined to the entry before them (`S3C1H2-A,B` -> `S3C1H2-B`); case and order duplicates merged (`ACRO_Composite`, `HSAT5`, `TAR/GSATII`); `TAR1` -> `TAR` (`GSATII/TAR1` kept); leading zeros removed (`SF01` -> `SF1`, `S01…` -> `S1…`; the compatibility name `S01/1C3H1L` -> `S1C3H1L`); `Unknown` -> no secondary class; `no_beta` -> `LSAU_BSR_only`; `5S` -> `5SrDNA`; labels of up to 2 characters prefixed with their primary class (`HSat2B`, `HSat3A4` also for hsat3_Y, `horA`). The summary lists each rule with the features it changed, flags rules that changed nothing, and the long table gains the original parenthetical text.
- One CenSat parser: `--censat_bigbed` is read back to BED (`BIGBED_TO_SOURCE_BED`) and classified by the same script as `--censat_bed`, so BigBed input also gets the summary. The CenSat parsing copy in `BIGBED_TO_BED` is removed; it now stops if a CenSat BigBed without class columns reaches it. A CenSat BED6+2/BigBed from an earlier version of this pipeline (full name in column 8) is classified again from the names.
- CenSat primary and secondary classes (`--censat_class_map`, default `assets/censat_class_map.tsv`). The primary class is mapped from the class in the feature name: the CenSat v2.1 X/Y arrays `hsat1B_Y`, `hsat3_Y`, `hor_X`, `hor_Y`, `bsat_Y`, `censat_Y` and `ct_Y` stay separate and the other X/Y twins are merged into their main class. Secondary classes (the comma-separated entries in the name's parentheses, e.g. `GSATII`, or active HOR arrays ending in `L`, which replace v2.1's missing `active_hor`) are written to column 8 of the CenSat features BED, which is now an autoSql `lstring` so long lists are kept whole. Both readers (BED and BigBed) apply the same rules. With `--censat_bed` a text summary and a long table are published in `genome/annotation/censat_classification/` to review parsing artifacts. The blacklist uses primary classes only.
- `--run_allo_qc` also reports secondary classes (`level` column, multi-label rows, `no_secondary`), drawn in the same replicates as the primary classes.
- Fix: the Allo QC upper bound for `any_CenSat` counted a multi-mapped pair once per CenSat class among its candidates, so it could exceed the true bound (and 100%). Each pair is now counted once per row.
- `--chrom_alias` / `--chrom_alias_column`: rename the chromosomes of the genome FASTA, GTF, gene BED and blacklist (e.g. RefSeq `NC_*` to UCSC `chr*`) before indexing, so all outputs use the new naming convention. Unmatched names produce warnings rather than errors unless `--chrom_names_strict true`.
- Fix: the Allo QC (`--run_allo_qc`) read the CenSat class from column 8 (family) instead of column 7 (class). With real CenSat files, whose family column holds the full feature name, every row would have been one feature name instead of one class. The test fixture now has different class and family columns.
- Fix: CenSat v2.1 BED files failed in `--annotate_features` (`bedToBigBed`: "name ... is too long (must not exceed 255 characters)"). Feature names and family labels over 255 characters are now shortened (ending in `...`) before conversion; classes are still taken from the full names, and the number shortened is logged. The `--run_allo_qc` error shown after an earlier CenSat failure now says so instead of suggesting a chromosome-name mismatch.
- `--censat_blacklist_classes` / `--censat_blacklist_pad`: add CenSat classes (exact names or `name*` prefixes, case-insensitive) to the blacklist, as a union with `--blacklist`. Unknown names stop the run and list the classes present. Outputs in `genome/censat_blacklist/`.
- The effective genome size (when `--macs_gsize` is not given) is now counted without the blacklisted regions and `--exclude_contigs`: khmer counts distinct read-length k-mers in the include regions only (one FASTA record per region). This changes MACS3 input for runs that use a blacklist. The value used is published in `genome/effective_genome_size/`.
- Allo updated from 1.2.0 to 2.0.0 (container recipes, conda environment, start-up message, docs). 2.0.0 draws each multi-mapped read with its own random number (seed + read name) instead of re-seeding before every read, so placements of multi-mapped reads differ from 1.x runs; it also exits non-zero on errors. New `--allo_seed` (default `7`, passed as `-s`).
- Optional multi-mapped read allocation with [Allo](https://github.com/seqcode/allo) (`--with_allo`, Bowtie2 only). Bowtie2 runs with `-k 25` (`--allo_max_alignments`), raw alignments are grouped with `samtools collate` and passed to Allo, always in paired-end mode with `--mixed` (single-end libraries are rejected before alignment); further options such as `--remove-zeros` via `--allo_args`. Allocated reads are made primary and all downstream steps use the Allo alignments. The public biocontainer lacks `keras` (required by TensorFlow >= 2.16), so Docker/Singularity/conda recipes with Allo 1.2.0 + TensorFlow 2.21.0 + Keras 3.15.1 are provided in `containers/allo/` and used via `--allo_container`; `--allo_use_local` uses a locally installed `allo` instead. Allo parallelism is capped by `--allo_max_workers` (default 4) and halved on each retry after a worker crash. Allo statistics are added to MultiQC. Allo inputs and outputs are kept as compressed BAM (about 7x smaller than SAM, identical results).
- Optional motif discovery with XSTREME (`--run_xstreme`) on per-sample and consensus peaks, using XSTREME defaults except `--maxw`, which is set to the shortest read length in the final filtered BAM file(s) (capped at 30 for STREME compatibility, `--xstreme_maxw_cap`).
- Optional RepeatMasker / CenSat peak annotation (`--annotate_features`) from pre-generated BigBed files (`--repeatmasker_bigbed`, `--censat_bigbed`) or from source annotations / a RepeatMasker run, whose BigBeds are published for reuse. Reports overlaps with the percentage of both peak and feature covered, and the subset passing an overlap filter: peak covers >= 80% of the feature OR feature covers >= 80% of the peak (`--feature_min_overlap`, `--peak_min_overlap`, `--feature_overlap_mode`). Per-sample plots and MultiQC sections. Feature chromosome names are matched to the genome (exact, `--feature_chrom_alias`, `chr` prefix, chrM/MT) with a published report, and the run fails if no names match.
- `--viral_fasta`: align to host and viral genome(s) together. Viral sequences are appended to the (renamed) host genome before indexing, kept out of the filtered BAM and all host analyses, and summarised per sample and virus (see below; per-sample viral BAM). A pre-built Bowtie2 index is checked to contain the viral sequences; the MACS3 genome size estimate uses the host genome only.
- `--exclude_contigs`: leave whole sequences (e.g. `chrM`) out of the filtered BAM and everything downstream of it. Names not found in the genome stop the run.
- Per-sample read table for viral genomes and `--exclude_contigs` sequences (`CONTIG_READ_STATS`, replaces `VIRAL_READ_STATS`; Bowtie2 only): reads and de-duplicated reads per sequence, with the de-duplicated reads as a % of all reads given to Bowtie2 (summed Bowtie2 logs) minus duplicates, plus the totals used; mean depth, % covered. Published in `<aligner>/merged_library/contig_reads/` (was `.../viral/`) and as a MultiQC table. The run fails if the counts are inconsistent (mapped > total, sequence reads > mapped, missing sequences or logs).
- `--run_allo_qc`: Allo QC. Compares the share of read pairs in each CenSat class under Allo's placement with unique-only, upper-bound, uniform random (`--allo_qc_replicates` seeded replicates with a percentile interval, `--allo_qc_seed`, `--allo_qc_ci`) and first-listed placement of the same Bowtie2 `-k` candidates, at one or more alignment-score tolerances (`--allo_qc_tolerances`; 0 matches Allo), with the distribution of candidate score gaps. Fragment midpoints, counted before duplicate marking. Per-library tables in `<aligner>/library/allo/qc/` and a MultiQC table. Runs in the existing deepTools 3.5.5 image (python3 + pysam + numpy) and the bedtools 2.30.0 image.
- `--macs_fe_cutoff`: minimum MACS3 fold enrichment for a peak to be called (MACS3 `--fe-cutoff`).
- Optional DESeq2 differential binding between sample groups on consensus peaks (`--run_differential`) with MA, volcano, heatmap and annotation plots (HOMER categories, distance to TSS, RepeatMasker / CenSat classes, Fisher enrichment tests) and a MultiQC summary.

## [[2.1.0](https://github.com/nf-core/chipseq/releases/tag/2.1.0)] - 2024-10-07

### Credits

Special thanks to the following people for their contributions to this release:

- [Adam Talbot](https://github.com/adamrtalbot)
- [Björn Langer](https://github.com/bjlang)
- [Konrad Rokicki](https://github.com/krokicki)
- [Matthias Hörtenhuber](https://github.com/mashehu)
- [Maxime Garcia](https://github.com/maxulysse)
- [Samuel Ruiz Pérez](https://github.com/samuelruizperez)
- [Sarah Guinchard](https://github.com/g-sarah)
- [Sateesh Peri](https://github.com/sateeshperi)
- [Steffen Möller](https://github.com/smoe)

Thank you to everyone else that has contributed by reporting bugs, enhancements or in any other way, shape or form.

### Enhancements & fixes

- Updated pipeline template to [nf-core/tools 2.7.2](https://github.com/nf-core/tools/releases/tag/2.7.2)
- [[#317](https://github.com/nf-core/chipseq/issues/317)] - Added metro map
- [[#288](https://github.com/nf-core/chipseq/issues/291)] - Bump `chromap` version 2 and enable all the steps below chromap again when paired-end data is processed.
- [[#311](https://github.com/nf-core/chipseq/issues/311)] - Add back `--skip_spp` parameter which was unintentionally removed from the code.
- Install available nf-core subworkflows and refactor code accordingly
- [[#318](https://github.com/nf-core/chipseq/issues/318)] - Update `bowtie2/align` module to fix issue when downloading its singularity image.
- [[#320](https://github.com/nf-core/chipseq/issues/320)] - Fix samplesheet control column in documentation examples.
- [[#328](https://github.com/nf-core/chipseq/issues/328)] - Modify documentation to clarify that is necessary to provide the `--read_length` when `--genome` is set and `--macs_gsize` has not provided.
- Remove `enable_conda` param from local modules.
- Fix the path where `chromap` index is stored when `--save_reference` is set.
- Fix untar of `chromap` index when using `--chromap_index` param.
- [nf-core/tools#2286](https://github.com/nf-core/tools/issues/2286) - Set default container registry outside profile scope.
- [[#343](https://github.com/nf-core/chipseq/issues/343)] - Provide replicate information explicitly in samplesheet.
- Updated pipeline template to [nf-core/tools 2.10](https://github.com/nf-core/tools/releases/tag/2.10).
- [[#367](https://github.com/nf-core/chipseq/issues/367)] - Get rid of `CheckIfExists` for params paths.
- [[#370](https://github.com/nf-core/chipseq/issues/370)] - Fix stack overflow exceptions in phantompeakqualtools ([see here](https://github.com/kundajelab/phantompeakqualtools/issues/3)).
- [[#387](https://github.com/nf-core/chipseq/issues/387)] - Get rid of the `lib` folder and rearrange the pipeline accordingly.
- [[#385](https://github.com/nf-core/chipseq/issues/385)] - Fix `--save_unaligned` description in schema.
- [[PR #392](https://github.com/nf-core/chipseq/pull/392)] - Adding line numbers to warnings/errors messages in `bin/check_samplesheet.py`.
- [[#396](https://github.com/nf-core/chipseq/issues/396)] - Check that samplesheet samples IDs do only have alphanumeric characters, dots, dashes or underscores.
- [[#378](https://github.com/nf-core/chipseq/issues/378)] - Switch from macs2 to macs3.
- [[#347](https://github.com/nf-core/chipseq/issues/347)] - Add read group tag to bam files processed by bowtie2.
- [[PR #406](https://github.com/nf-core/chipseq/pull/406)] - Update metro map to show macs3 instead of macs2.
- [[#409](https://github.com/nf-core/chipseq/issues/409)] - Bulk modules and subworkflows update.
- [[PR #415](https://github.com/nf-core/chipseq/pull/415)] - Get rid of `oras` in modules.
- [[PR #420](https://github.com/nf-core/chipseq/pull/420)] - Fix bug on how replicates are set for MACS3 downstream analysis.

### Parameters

| Old parameter          | New parameter                        |
| ---------------------- | ------------------------------------ |
| `--show_hidden_params` | `--validationShowHiddenParams`       |
|                        | `--version`                          |
|                        | `--hook_url`                         |
|                        | `--multiqc_logo`                     |
|                        | `--multiqc_methods_description`      |
|                        | `--pipelines_testdata_base_path`     |
|                        | `--validationFailUnrecognisedParams` |
|                        | `--validationLenientMode`            |
| `--enable_conda`       |                                      |

### Software dependencies

Note, since the pipeline is now using Nextflow DSL2, each process will be run with its own [Biocontainer](https://biocontainers.pro/#/registry). This means that on occasion it is entirely possible for the pipeline to be using different versions of the same tool. However, the overall software dependency changes compared to the last release have been listed below for reference.

| Dependency              | Old version | New version |
| ----------------------- | ----------- | ----------- |
| `bowtie2`               | 2.4.4       | 2.5.2       |
| `bwa`                   | 0.7.17      | 0.7.18      |
| `chromap`               | 0.2.1       | 0.2.6       |
| `deeptools`             | 3.5.1       | 3.5.5       |
| `fastqc`                | 0.11.9      | 0.12.1      |
| `gffread`               | 0.12.1      | 0.12.7      |
| `macs2`                 | 2.2.7.1     |             |
| `macs3`                 |             | 3.0.1       |
| `multiqc`               | 1.13        | 1.23        |
| `picard`                | 2.27.4      | 3.2.0       |
| `samtools`              | 1.15.1      | 1.20        |
| `ucsc-bedgraphtobigwig` | 377         | 445         |
| `umi_tools`             |             | 1.1.5       |

> **NB:** Dependency has been **updated** if both old and new version information is present.
> **NB:** Dependency has been **added** if just the new version information is present.
> **NB:** Dependency has been **removed** if version information isn't present.

## [[2.0.0](https://github.com/nf-core/chipseq/releases/tag/2.0.0)] - 2022-10-03

### Enhancements & fixes

- Pipeline has been re-implemented in [Nextflow DSL2](https://www.nextflow.io/docs/latest/dsl2.html)
- All software containers are now exclusively obtained from [Biocontainers](https://biocontainers.pro/#/registry)
- Updated pipeline template to [nf-core/tools 2.5.1](https://github.com/nf-core/tools/releases/tag/2.5.1)
- [[#128](https://github.com/nf-core/chipseq/issues/128)] - Filter files with no peaks to avoid errors in downstream processes
- [[#220](https://github.com/nf-core/chipseq/issues/220)] - Fix `phantompeakqualtools` protection stack overflow error
- [[#233](https://github.com/nf-core/chipseq/issues/233)] - Add `chromap` to the available aligners
- Bump minimum Nextflow version from `21.04.0` -> `21.10.3`
- Added `python3` shebang to appropriate scripts in `bin/` directory
- [[#160](https://github.com/nf-core/chipseq/issues/160)] - Add `bowtie2` and `star` as available aligners, via the `--aligner` parameter
- Add `--save_unaligned` parameter (only available for `bowtie2` and `star`)
- Update `igenomes.config` to fetch whole `BWAIndex/version0.6.0/` folder
- [[228](https://github.com/nf-core/chipseq/issues/228)] - Update blacklist bed files.
- [nf-core/tools#1415](https://github.com/nf-core/tools/issues/1415) - Make `--outdir` a mandatory parameter
- [[282](https://github.com/nf-core/chipseq/issues/282)] - Fix `genome.fa` publication for IGV.
- [[280](https://github.com/nf-core/chipseq/issues/280)] - Update `macs_gsize` in `igenomes.config`, create a new `--read_length` parameter and implement the logic to calculate `--macs_gsize` when the parameter is missing
- Eliminate `if` conditions from `deseq2_qc` and `macs2_consensus` (local module and use `ext.when` instead)
- Remove `deseq2` differential binding analysis of consensus peaks.
- [[280](https://github.com/nf-core/chipseq/issues/291) - Filter paired-end files produced by `chromap` since the resulting `BAM` files can not be processed downstream.
- Add bytesize link to readme.

### Parameters

| Old parameter          | New parameter           |
| ---------------------- | ----------------------- |
| `--conda`              | `--enable_conda`        |
| `--skip_diff_analysis` | `--skip_deseq2_qc`      |
|                        | `--skip_qc`             |
|                        | `--aligner`             |
|                        | `--save_unaligned`      |
|                        | `--read_length`         |
|                        | `--multiqc_title`       |
|                        | `--gff`                 |
|                        | `--bowtie2_index`       |
|                        | `--chromap_index`       |
|                        | `--star_index`          |
|                        | `--validate_params`     |
|                        | `--show_hidden_params`  |
|                        | `--config_profile_name` |
| `--clusterOptions`     |                         |
| `--single_end`         |                         |
| `--name`               |                         |
| `--hostnames`          |                         |

> **NB:** Parameter has been **updated** if both old and new parameter information is present.
> **NB:** Parameter has been **added** if just the new parameter information is present.
> **NB:** Parameter has been **removed** if parameter information isn't present.

### Software dependencies

Note, since the pipeline is now using Nextflow DSL2, each process will be run with its own [Biocontainer](https://biocontainers.pro/#/registry). This means that on occasion it is entirely possible for the pipeline to be using different versions of the same tool. However, the overall software dependency changes compared to the last release have been listed below for reference.

| Dependency              | Old version | New version |
| ----------------------- | ----------- | ----------- |
| `samtools`              | 1.10        | 1.15.1      |
| `picard`                | 2.23.1      | 2.27.4      |
| `bamtools`              | 2.5.1       | 2.5.2       |
| `pysam`                 | 0.15.3      | 0.19.0      |
| `bedtools`              | 2.29.2      | 2.30.0      |
| `ucsc-bedgraphtobigwig` | 357         | 377         |
| `deeptools`             | 3.4.3       | 3.5.1       |
| `pigz`                  | 2.3.4       | 2.6         |
| `preseq`                | 2.0.3       | 3.1.2       |
| `multiqc`               | 1.9         | 1.13a       |
| `r-base`                | 3.6.1       | 4.0.3       |
| `r-ggplot2`             | 3.3.2       | 3.3.3       |
| `bioconductor-deseq2`   | 1.26.0      | 1.28.0      |
| `trim-galore`           | 0.6.5       | 0.6.7       |
| `r-optparse`            | -           | 1.7.1       |
| `chromap`               | -           | 0.2.1       |
| `bowtie2`               | -           | 2.4.4       |
| `star`                  | -           | 2.6.1d      |
| `r-tidyr`               | -           | -           |
| `r-lattice`             | -           | -           |
| `r-xfun`                | -           | -           |
| `bioconductor-vsn`      | -           | -           |

> **NB:** Dependency has been **updated** if both old and new version information is present.
> **NB:** Dependency has been **added** if just the new version information is present.
> **NB:** Dependency has been **removed** if version information isn't present.

## [[1.2.2](https://github.com/nf-core/chipseq/releases/tag/1.2.2)] - 2021-04-22

- [#206](https://github.com/nf-core/chipseq/issues/206) - Minor patch release to fix Conda environment

### `Dependencies`

- Update r-base `3.6.2` -> `3.6.3`
- Update r-xfun `0.15` -> `0.20`

## [[1.2.1](https://github.com/nf-core/chipseq/releases/tag/1.2.1)] - 2020-07-29

- [#171](https://github.com/nf-core/chipseq/issues/171) - Minor patch release to update pipeline schema

## [[1.2.0](https://github.com/nf-core/chipseq/releases/tag/1.2.0)] - 2020-07-02

### `Added`

- [#138](https://github.com/nf-core/chipseq/issues/138) - Add social preview image
- [#153](https://github.com/nf-core/chipseq/issues/153) - Add plotHeatmap
- [#159](https://github.com/nf-core/chipseq/issues/159) - expose bwa mem -T parameter
- [nf-core/atacseq#63](https://github.com/nf-core/atacseq/issues/63) - Added multicore support for Trim Galore!
- [nf-core/atacseq#75](https://github.com/nf-core/atacseq/issues/75) - Include gene annotation versions in multiqc report
- [nf-core/atacseq#76](https://github.com/nf-core/atacseq/issues/76) - featureCounts coupled to DESeq2
- [nf-core/atacseq#79](https://github.com/nf-core/atacseq/issues/79) - Parallelize DESeq2
- [nf-core/atacseq#97](https://github.com/nf-core/atacseq/issues/97) - PBC1, PBC2 from pipeline?
- [nf-core/atacseq#107](https://github.com/nf-core/atacseq/issues/107) - Add options to change MACS2 parameters
- Regenerated screenshots and added collapsible sections for output files in `docs/output.md`
- Update template to tools `1.9`
- Replace `set` with `tuple` and `file()` with `path()` in all processes
- Capitalise process names
- Parameters:
  - `--bwa_min_score` to set minimum alignment score for BWA MEM
  - `--macs_fdr` to provide FDR threshold for MACS2 peak calling
  - `--macs_pvalue` to provide p-value threshold for MACS2 peak calling
  - `--skip_peak_qc` to skip MACS2 peak QC plot generation
  - `--skip_peak_annotation` to skip annotation of MACS2 and consensus peaks with HOMER
  - `--skip_consensus_peaks` to skip consensus peak generation
  - `--deseq2_vst` to use variance stabilizing transformation (VST) instead of regularized log transformation (rlog) with DESeq2
  - `--publish_dir_mode` to customise method of publishing results to output directory [nf-core/tools#585](https://github.com/nf-core/tools/issues/585)

### `Removed`

- `--tss_bed` parameter

### `Fixed`

- [#118](https://github.com/nf-core/chipseq/issues/118) - Running on with SGE
- [#132](https://github.com/nf-core/chipseq/issues/132) - BigWig Error: sort: cannot create temporary file in '': Read-only file system
- [#154](https://github.com/nf-core/chipseq/issues/154) - computeMatrix.val.mat.gz files not zipped
- [nf-core/atacseq#71](https://github.com/nf-core/atacseq/issues/71) - consensus_peaks.mLb.clN.boolean.intersect.plot.pdf not generated
- [nf-core/atacseq#73](https://github.com/nf-core/atacseq/issues/73) - macs_annotatePeaks.mLb.clN.summary.txt file is not created
- [nf-core/atacseq#86](https://github.com/nf-core/atacseq/issues/86) - bug in the plot_homer_annotatepeaks.r script
- [nf-core/atacseq#102](https://github.com/nf-core/atacseq/issues/102) - Incorrect Group ID assigned by featurecounts_deseq2.r
- [nf-core/atacseq#109](https://github.com/nf-core/atacseq/issues/109) - Specify custom gtf but gene bed is not generated from that gtf?
- Make executables in `bin/` compatible with Python 3

### `Dependencies`

- Add bioconductor-biocparallel `1.20.0`
- Add markdown `3.2.2`
- Add pigz `2.3.4`
- Add pygments `2.6.1`
- Add pymdown-extensions `7.1`
- Add python `3.7.6`
- Add r-reshape2 `1.4.4`
- Add r-tidyr `1.1.0`
- Update bedtools `2.27.1` -> `2.29.2`
- Update bioconductor-deseq2 `1.20.0` -> `1.26.0`
- Update bioconductor-vsn `3.46.0` -> `3.54.0`
- Update deeptools `3.2.1` -> `3.4.3`
- Update fastqc `0.11.8` -> `0.11.9`
- Update gawk `4.2.1` -> `5.1.0`
- Update homer `4.9.1` -> `4.11`
- Update macs2 `2.1.2` -> `2.2.7.1`
- Update multiqc `1.7` -> `1.8`
- Update phantompeakqualtools `1.2` -> `1.2.2`
- Update picard `2.19.0` -> `2.23.1`
- Update pysam `0.15.2` -> `0.15.3`
- Update r-base `3.4.1` -> `3.6.2`
- Update r-ggplot2 `3.1.0` -> `3.3.2`
- Update r-lattice `0.20_35` -> `0.20_41`
- Update r-optparse `1.6.0` -> `1.6.6`
- Update r-pheatmap `1.0.10` -> `1.0.12`
- Update r-scales `1.0.0` -> `1.1.1`
- Update r-upsetr `1.3.3` -> `1.4.0`
- Update r-xfun `0.3` -> `0.15`
- Update samtools `1.9` -> `1.10`
- Update subread `1.6.4` -> `2.0.1`
- Update trim-galore `0.5.0` -> `0.6.5`
- Update ucsc-bedgraphtobigwig `377` -> `357`

## [[1.1.0](https://github.com/nf-core/chipseq/releases/tag/1.1.0)] - 2019-11-05

### `Added`

- [nf-core/atacseq#46](https://github.com/nf-core/atacseq/issues/46) - Missing gene_bed path in igenomes config
- Update template to tools `1.7`
- Add `--trim_nextseq` parameter
- Add `CITATIONS.md` file
- Capitalised process names

### `Fixed`

- Change all parameters from `camelCase` to `snake_case` (see [Deprecated](#Deprecated))
- [nf-core/atacseq#44](https://github.com/nf-core/atacseq/issues/44) - Output directory missing: macs2/consensus/deseq2
- [nf-core/atacseq#45](https://github.com/nf-core/atacseq/issues/45) - Wrong x-axis scale for the HOMER: Peak annotation Counts tab plot?
- [nf-core/atacseq#46](https://github.com/nf-core/atacseq/issues/46) - Stage blacklist file in channel properly
- [nf-core/atacseq#50](https://github.com/nf-core/atacseq/issues/50) - HOMER number of peaks does not correspond to found MACS2 peaks
- Fixed bug in UpSetR peak intersection plot
- Increase default resource requirements in `base.config`
- Increase process-specific requirements based on user-reported failures

### `Dependencies`

- Update Nextflow `0.32.0` -> `19.10.0`

### `Deprecated`

| Deprecated                   | Replacement               |
| ---------------------------- | ------------------------- |
| `--design`                   | `--input`                 |
| `--singleEnd`                | `--single_end`            |
| `--saveGenomeIndex`          | `--save_reference`        |
| `--skipTrimming`             | `--skip_trimming`         |
| `--saveTrimmed`              | `--save_trimmed`          |
| `--keepDups`                 | `--keep_dups`             |
| `--keepMultiMap`             | `--keep_multi_map`        |
| `--saveAlignedIntermediates` | `--save_align_intermeds`  |
| `--narrowPeak`               | `--narrow_peak`           |
| `--saveMACSPileup`           | `--save_macs_pileup`      |
| `--skipDiffAnalysis`         | `--skip_diff_analysis`    |
| `--skipFastQC`               | `--skip_fastqc`           |
| `--skipPicardMetrics`        | `--skip_picard_metrics`   |
| `--skipPreseq`               | `--skip_preseq`           |
| `--skipPlotProfile`          | `--skip_plot_profile`     |
| `--skipPlotFingerprint`      | `--skip_plot_fingerprint` |
| `--skipSpp`                  | `--skip_spp`              |
| `--skipIGV`                  | `--skip_igv`              |
| `--skipMultiQC`              | `--skip_multiqc`          |

## [[1.0.0](https://github.com/nf-core/chipseq/releases/tag/1.0.0)] - 2019-06-06

Initial release of nf-core/chipseq pipeline.

### `Added`

- Raw read QC (FastQC)
- Adapter trimming (Trim Galore!)
- Map and filter reads (BWA, picard, SAMtools, BEDTools, BAMTools, Pysam)
- Create library-size normalised bigWig tracks (BEDTools, bedGraphToBigWig)
- Alignment QC metrics (Preseq, picard)
- ChIP-seq QC metrics (deepTools, phantompeakqualtools)
- Call and annotate broad/narrow peaks (MACS2, HOMER)
- Create consensus set of peaks per antibody (BEDTools)
- Quantification and differential binding analysis (featureCounts, DESeq2)
- Collate appropriate files for genome browser visualisation (IGV)
- Collate and present various QC metrics (MultiQC, R)
