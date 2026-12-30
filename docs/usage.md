# nf-core/chipseq: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/chipseq/usage](https://nf-co.re/chipseq/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 5 columns, and a header row as shown in the examples below.

```bash
--input '[path to samplesheet file]'
```

### Multiple replicates

The `sample` identifier should be identical when you have multiple replicates from the same experimental group; just increment the `replicate` identifier appropriately. Replicate numbers must be integers of 1 or more. They need not run 1..n within one samplesheet: a sheet that holds only replicates 1 and 3 of a sample (for example, one run per control) is accepted, and every output file keeps the library's own number as `<sample>_REP<n>`.

The `antibody` column is required to separate the downstream consensus peak merging for different antibodies. It is not advisable to generate a consensus peak set across different antibodies especially if their binding patterns are inherently different e.g. narrow transcription factors and broad histone marks.

The `control` column should be the `sample` identifier for the controls for any given IP. This column together with the `control_replicate` column will set the corresponding control for each of the samples in the table.

```console
group,fastq_1,fastq_2,replicate,antibody,control,control_replicate
WT_BCATENIN_IP,BLA203A1_S27_L006_R1_001.fastq.gz,,1,BCATENIN,WT_INPUT,1
WT_BCATENIN_IP,BLA203A25_S16_L002_R1_001.fastq.gz,,2,BCATENIN,WT_INPUT,2
WT_BCATENIN_IP,BLA203A49_S40_L001_R1_001.fastq.gz,,3,BCATENIN,WT_INPUT,3
WT_INPUT,BLA203A6_S32_L006_R1_001.fastq.gz,,1,,,
WT_INPUT,BLA203A30_S21_L002_R1_001.fastq.gz,,2,,,
WT_INPUT,BLA203A31_S21_L003_R1_001.fastq.gz,,3,,,
```

### Multiple runs of the same library

Both the `sample` and `replicate` identifiers have to be the same when you have re-sequenced the same sample more than once e.g. to increase sequencing depth. The pipeline will perform the alignments in parallel, and subsequently merge them before further analysis. Below is an example where the samples called `WT_BCATENIN_IP` and `WT_INPUT` have been re-sequenced multiple times:

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2,replicate,antibody,control,control_replicate
WT_BCATENIN_IP,BLA203A1_S27_L006_R1_001.fastq.gz,,1,BCATENIN,WT_INPUT,1
WT_BCATENIN_IP,BLA203A25_S16_L001_R1_001.fastq.gz,,2,BCATENIN,WT_INPUT,2
WT_BCATENIN_IP,BLA203A25_S16_L002_R1_001.fastq.gz,,2,BCATENIN,WT_INPUT,2
WT_BCATENIN_IP,BLA203A25_S16_L003_R1_001.fastq.gz,,2,BCATENIN,WT_INPUT,2
WT_BCATENIN_IP,BLA203A49_S40_L001_R1_001.fastq.gz,,3,BCATENIN,WT_INPUT,3
WT_INPUT,BLA203A6_S32_L006_R1_001.fastq.gz,,1,,,
WT_INPUT,BLA203A30_S21_L001_R1_001.fastq.gz,,2,,,
WT_INPUT,BLA203A30_S21_L002_R1_001.fastq.gz,,2,,,
WT_INPUT,BLA203A31_S21_L003_R1_001.fastq.gz,,3,,,
```

### Full design

The pipeline will auto-detect whether a sample is single- or paired-end using the information provided in the samplesheet. The samplesheet can have as many columns as you desire, however, there is a strict requirement for the first 7 columns to match those defined in the table below.

A final design file may look something like the one below. This is for two antibodies and associated controls, where the second replicate of the `WT_BCATENIN_IP` and `NAIVE_BCATENIN_IP` samples have been sequenced twice:

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2,replicate,antibody,control,control_replicate
WT_BCATENIN_IP,BLA203A1_S27_L006_R1_001.fastq.gz,,1,BCATENIN,WT_INPUT,1
WT_BCATENIN_IP,BLA203A25_S16_L001_R1_001.fastq.gz,,2,BCATENIN,WT_INPUT,2
WT_BCATENIN_IP,BLA203A25_S16_L002_R1_001.fastq.gz,,2,BCATENIN,WT_INPUT,2
WT_BCATENIN_IP,BLA203A49_S40_L001_R1_001.fastq.gz,,3,BCATENIN,WT_INPUT,3
NAIVE_BCATENIN_IP,BLA203A7_S60_L001_R1_001.fastq.gz,,1,BCATENIN,NAIVE_INPUT,1
NAIVE_BCATENIN_IP,BLA203A43_S34_L001_R1_001.fastq.gz,,2,BCATENIN,NAIVE_INPUT,2
NAIVE_BCATENIN_IP,BLA203A43_S34_L002_R1_001.fastq.gz,,2,BCATENIN,NAIVE_INPUT,2
NAIVE_BCATENIN_IP,BLA203A64_S55_L001_R1_001.fastq.gz,,3,BCATENIN,NAIVE_INPUT,3
WT_TCF4_IP,BLA203A3_S29_L006_R1_001.fastq.gz,,1,TCF4,WT_INPUT,1
WT_TCF4_IP,BLA203A27_S18_L001_R1_001.fastq.gz,,2,TCF4,WT_INPUT,2
WT_TCF4_IP,BLA203A51_S42_L001_R1_001.fastq.gz,,3,TCF4,WT_INPUT,3
NAIVE_TCF4_IP,BLA203A9_S62_L001_R1_001.fastq.gz,,1,TCF4,NAIVE_INPUT,1
NAIVE_TCF4_IP,BLA203A45_S36_L001_R1_001.fastq.gz,,2,TCF4,NAIVE_INPUT,2
NAIVE_TCF4_IP,BLA203A66_S57_L001_R1_001.fastq.gz,,3,TCF4,NAIVE_INPUT,3
WT_INPUT,BLA203A6_S32_L006_R1_001.fastq.gz,,1,,,
WT_INPUT,BLA203A30_S21_L001_R1_001.fastq.gz,,2,,,
WT_INPUT,BLA203A31_S21_L003_R1_001.fastq.gz,,3,,,
NAIVE_INPUT,BLA203A12_S3_L001_R1_001.fastq.gz,,1,,,
NAIVE_INPUT,BLA203A48_S39_L001_R1_001.fastq.gz,,2,,,
NAIVE_INPUT,BLA203A49_S1_L006_R1_001.fastq.gz,,3,,,
```

| Column              | Description                                                                                                                                                                            |
| ------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`            | Custom sample name. This entry will be identical for multiple sequencing libraries/runs from the same sample. Spaces in sample names are automatically converted to underscores (`_`). |
| `fastq_1`           | Full path to FastQ file for Illumina short reads 1. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                             |
| `fastq_2`           | Full path to FastQ file for Illumina short reads 2. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                             |
| `replicate`         | Integer representing replicate number. This will be identical for re-sequenced libraries. Integer >= 1; gaps are allowed (e.g. 1 and 3).                                                  |
| `antibody`          | Antibody name. This is required to segregate downstream analysis for different antibodies. Required when `control` is specified.                                                       |
| `control`           | Sample name for control sample.                                                                                                                                                        |
| `control_replicate` | Integer representing replicate number for control sample.                                                                                                                              |

Example design files have been provided with the pipeline for [paired-end](../assets/samplesheet_pe.csv) and [single-end](../assets/samplesheet_se.csv) data.

> **NB:** The `group` and `replicate` columns were replaced with a single `sample` column as of v2.0 of the pipeline. The `sample` column is essentially a concatenation of the `group` and `replicate` columns. If all values of `sample` have the same number of underscores, fields defined by these underscore-separated names may be used in the PCA plots produced by the pipeline, to regain the ability to represent different groupings.

## Reference genome files

The minimum reference genome requirements are a FASTA and a GTF file, all other files required to run the pipeline can be generated from these files. However, it is more storage and compute friendly if you are able to re-use reference genome files as efficiently as possible. It is recommended to use the `--save_reference` parameter if you are using the pipeline to build new indices (e.g. those unavailable on [AWS iGenomes](https://nf-co.re/usage/reference_genomes)) so that you can save them somewhere locally. The index building step can be quite a time-consuming process and it permits their reuse for future runs of the pipeline to save disk space. You can then either provide the appropriate reference genome files on the command-line via the appropriate parameters (e.g. `--bwa_index '/path/to/bwa/index/'`) or via a [custom config file](https://nf-co.re/usage/configuration#custom-configuration-files).

- If `--genome` is provided then the FASTA and GTF files (and existing indices) will be automatically obtained from AWS-iGenomes unless these have already been downloaded locally in the path specified by `--igenomes_base`.
- If `--gene_bed` is not provided then it will be generated from the GTF file.

> **NB:** Compressed reference files are also supported by the pipeline i.e. standard files with the `.gz` extension and indices folders with the `tar.gz` extension.

## Blacklist bed files

The blacklist bed files where obtained using the commands below:

```console
cd ..
mkdir -p v1.0
cd v1.0
wget -L https://www.encodeproject.org/files/ENCFF001TDO/@@download/ENCFF001TDO.bed.gz && gunzip ENCFF001TDO.bed.gz && mv ENCFF001TDO.bed hg19-blacklist.v1.bed

mkdir -p assets/blacklists/v2.0/
cd assets/blacklists/v2.0/
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/ce10-blacklist.v2.bed.gz && gunzip ce10-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/ce11-blacklist.v2.bed.gz && gunzip ce11-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/dm3-blacklist.v2.bed.gz && gunzip dm3-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/dm6-blacklist.v2.bed.gz && gunzip dm6-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg19-blacklist.v2.bed.gz && gunzip hg19-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz && gunzip hg38-blacklist.v2.bed.gz
wget -L https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/mm10-blacklist.v2.bed.gz && gunzip mm10-blacklist.v2.bed.gz

cd ..
mkdir -p v3.0
cd v3.0
wget -L https://www.encodeproject.org/files/ENCFF356LFX/@@download/ENCFF356LFX.bed.gz && gunzip ENCFF356LFX.bed.gz && mv ENCFF356LFX.bed hg38-blacklist.v3.bed
```

> **NB:** A detailed description of the different versions of the files can be found [here](https://github.com/Boyle-Lab/Blacklist/blob/master/README.md). Also, to to see which blacklist bed files are assigned by default to the respective reference genome check the [igenomes.config](https://github.com/nf-core/chipseq/blob/master/conf/igenomes.config).

### Renaming chromosomes (`--chrom_alias`)

If the genome FASTA uses one naming convention (e.g. RefSeq `NC_060925.1`) but you want every output, and matching with external tracks such as UCSC RepeatMasker/CenSat BigBeds, to use another (e.g. UCSC `chr1`), provide a chromosome alias table:

```bash
nextflow run nf-core/chipseq --fasta GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz --gtf genes.gtf.gz \
    --chrom_alias hs1.chromAlias.txt ...
```

The FASTA, GTF (also when converted from `--gff`), gene BED and blacklist are renamed before chromosome sizes and aligner indices are built, so BAM/bigWig/peak files, IGV sessions and all annotations use the new names. Every name on a line of the table is treated as equivalent, and sequences are renamed to the name in `--chrom_alias_column` (default `ucsc`, the first column of UCSC `<assembly>.chromAlias.txt` files, e.g. `https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.chromAlias.txt`; a 1-based column number also works). Sequences missing from the table keep their names; per-file reports are written to `genome/chrom_rename/`, and the renamed reference files to `genome/renamed/` with `--save_reference`. A pre-built aligner index cannot be combined with `--chrom_alias` because it contains the original names.

**Unmatched chromosome names.** By default (`--chrom_names_strict false`) a mismatch does not stop the run: if no FASTA sequence is found in `--chrom_alias`, the original names are kept; if a RepeatMasker/CenSat feature set has no chromosome in common with the genome (e.g. human tracks on a mouse genome), that feature set is skipped. Both cases are reported as warnings in the Nextflow log and in the `genome/chrom_rename/` and `genome/annotation/*.chrom_report.tsv` reports. Set `--chrom_names_strict true` to stop the run instead. Sequence names that would collapse onto the same new name always stop the run.

### Aligning to viral genomes together with the host (`--viral_fasta`)

To measure viral DNA in each library, give a FASTA with one or more viral genomes:

```bash
    --viral_fasta viruses.fa ...
```

The viral sequences are appended to the host genome (after `--chrom_alias` renaming, which applies to the host only) and indexed together. Aligning to both at once means viral reads cannot be placed on similar host sequence, and reads that fit both are allocated like any other multi-mapped read (Allo, `--with_allo`).

- **Viral reads are kept out of every host analysis.** The viral sequences are left out of the include-regions BED used to filter the merged-library BAM, so peak calling, FRiP, bigWig scaling, consensus peaks, HOMER, XSTREME and the RepeatMasker/CenSat annotation see host reads only. This matters because inputs from uninfected cells contain no viral reads, and because viral reads would otherwise change the read totals used for peak calling and normalisation.
- **Viral reads are summarised per sample and virus** from the duplicate-marked BAM: reads, de-duplicated reads, the de-duplicated reads as a % of all reads given to Bowtie2 after removing duplicates, mean depth and % of the viral genome covered (`<aligner>/merged_library/contig_reads/`, MultiQC table 'Viral and excluded sequence reads'; see [output](output.md)). Viral reads are also written to `<sample>.viral.bam` for viewing in IGV. Mock/uninfected samples should show close to zero viral reads.
- **One panel FASTA for all viruses** is recommended: every batch then shares one combined index, and samples of other conditions act as contamination controls. Sequence names are the first word of each header and must be unique and must not match a host name (the run stops otherwise). DNA ChIP can only capture viruses with a DNA genome or DNA stage (e.g. adenovirus, herpesviruses, integrated/unintegrated HIV-1 DNA).
- **Index reuse:** the combined genome and its index are named `<host>.with_<viral file>`. To build the index once, run one batch with `--save_reference` and pass `genome/index/bowtie2` as `--bowtie2_index` (together with the same `--viral_fasta`, and the renamed host FASTA from `genome/renamed/` instead of `--chrom_alias`) in later runs. A pre-built Bowtie2 index is checked to contain every viral sequence before alignment starts.

### Leaving whole sequences out of the analysis (`--exclude_contigs`)

`--exclude_contigs 'chrM'` (comma-separated, final sequence names) removes whole sequences from the filtered BAM, like a blacklist that covers them completely: they are left out of peak calling, bigWigs, FRiP and annotation, but their reads remain in the duplicate-marked BAM and its statistics. They get the same per-sample read table as viral genomes (`<aligner>/merged_library/contig_reads/`, without a BAM), so e.g. the chrM read rate can be used downstream. Names not found in the genome stop the run. Only whole sequences are reported: `--blacklist` intervals (e.g. the rDNA array) are filtered out but not counted. The read tables need `--aligner bowtie2`, whose logs give the total read count.

### Blacklisting CenSat classes (`--censat_blacklist_classes`)

```yaml
censat_bigbed: '/path/to/chm13v2.0_censat.bb'   # or censat_bed
censat_blacklist_classes: 'rDNA,hsat*'           # comma-separated CenSat classes
censat_blacklist_pad: 0                          # optional bp added on each side (default 0)
```

Adds the CenSat features of the named classes to the blacklist. The CenSat annotation is read exactly as for `--annotate_features` (same class names, same chromosome-name matching through `--feature_chrom_alias`), but `--annotate_features` itself is not needed.

- **Class names.** Primary classes only (see *CenSat classes* below; secondary classes are not used here). `name` matches one class exactly; `name*` matches every class that starts with `name` (`hsat*` takes `hsat1A`, `hsat1B`, `hsat1B_Y`, `hsat2`, `hsat3` and `hsat3_Y`). Matching ignores case. If an entry matches no class, the run stops during genome preparation and lists the classes in your CenSat file; `genome/censat_blacklist/censat_classes.tsv` lists them too, with feature counts and bp.
- **Union with `--blacklist`.** The selected features are padded by `--censat_blacklist_pad` (clipped to the chromosome), merged, and combined with the `--blacklist` file if one is given. The combined file is used everywhere the blacklist is used. To use the CenSat regions alone, leave out `--blacklist`.
- **Padding.** Read pairs that overlap the blacklist at all are removed, so reads crossing a CenSat boundary are removed without padding; padding only widens what is lost next to the arrays.
- **Effective genome size.** See below: with any blacklist the genome size given to MACS3 is recounted without the blacklisted regions.

### Effective genome size with a blacklist

Unless `--macs_gsize` is given, the effective genome size is the number of distinct read-length k-mers (`--read_length`) in the host genome (khmer `unique-kmers.py`; viral genomes are never counted). When a blacklist (`--blacklist`, `--censat_blacklist_classes`) or `--exclude_contigs` is used, the k-mers are counted only in the regions that peak calling sees: the host sequence minus the combined blacklist and the excluded sequences, written as one FASTA record per region so that no k-mer spans a removed region. Repeat arrays contribute far fewer distinct k-mers than their length, so this removes their real contribution rather than their length in bp. The value used and the bp kept and removed are in `genome/effective_genome_size/`. This changes the genome size, and so the MACS3 results, of every run that uses a blacklist or `--exclude_contigs` compared with earlier versions of this pipeline.

## Optional analyses added to this version

All four additions are off by default.

### Multi-mapped read allocation with Allo

```bash
nextflow run nf-core/chipseq --aligner bowtie2 --with_allo ...
```

Bowtie2 is run with `-k 25` (`--allo_max_alignments`; paired-end data also get `--no-mixed --no-discordant`), the raw alignments are grouped by read name with `samtools collate` and written as SAM, and [Allo](https://github.com/seqcode/allo) 2.0.0 is run on them in paired-end mode (`-seq pe`) with `--mixed` and seed `-s` (`--allo_seed`, default `7`). Allo is always run in paired-end mode: a single-end library stops the run before alignment. Other Allo options can be added per run with `--allo_args`. For example, `--allo_args '--remove-zeros'` discards multi-mapped pairs whose candidate locations all have zero nearby uniquely mapped reads instead of assigning them at random; the MultiQC table then reports these separately (`MMR removed`), while `MMR allocated` always counts the pairs actually kept. Note that `--remove-zeros` can remove many multi-mapped pairs from large repeat arrays (e.g. centromeric satellites) that contain few uniquely mappable reads. Allo keeps the SAM record of the location it chooses unchanged, so an allocated read that Bowtie2 reported as a secondary alignment keeps FLAG 0x100 and would be dropped by Picard, MACS3 and featureCounts; the pipeline therefore clears 0x100 on reads carrying Allo's `ZA`/`ZZ` tags. Every downstream step (merging, duplicate marking, filtering, peak calling, ...) then uses the Allo alignments. Because allocated reads keep Bowtie2's low MAPQ, the BAMTools `-q 1` filter is disabled when `--with_allo` is set.

- **Container / environment.** The public biocontainer for Allo 1.2.0 (`allo:1.2.0--pyhdfd78af_0`) cannot be used: it lacks the `keras` package that TensorFlow >= 2.16 needs, and Allo fails with `ModuleNotFoundError: No module named 'tensorflow.keras'`; the 2.0.0 biocontainer has not been checked. Recipes for a working environment (Allo 2.0.0, TensorFlow 2.21.0, Keras 3.15.1) are shipped in `containers/allo/`:

  ```bash
  # Docker / Podman
  docker build -t allo:2.0.0-keras containers/allo
  nextflow run ... -profile docker --with_allo --allo_container allo:2.0.0-keras

  # Singularity
  singularity build allo-2.0.0-keras.sif containers/allo/allo.def
  nextflow run ... -profile singularity --with_allo --allo_container $PWD/allo-2.0.0-keras.sif
  ```

  With `-profile conda`/`mamba`, `containers/allo/environment.yml` (which adds `keras`) is used automatically. With a container engine and neither `--allo_container` nor `--allo_use_local`, the pipeline stops at start-up with these instructions.
- `--allo_use_local`: no container or conda environment is used for the Allo task; the `allo` executable on the host `$PATH` is run instead (`pip install bio-allo==2.0.0 keras`; Allo 2.0.0 needs Python >= 3.10 and TensorFlow >= 2.17). The Allo version used is recorded in the software versions report. The task fails with a clear message if `allo` is not found or `keras` is missing.
- `--allo_max_workers` (default `4`): number of parallel Allo workers (`-p`). Every worker loads TensorFlow and the CNN and gets its own copy of the genome-wide map of uniquely mapped reads, so memory grows roughly linearly with this value (about 0.5 GB per worker before any read data, several GB per worker on deep human data). If a worker crashes (`TerminatedWorkerError`, SIGSEGV or SIGKILL), the task exits with 139 and is retried up to twice with half as many workers and more memory. Set `0` to use all task CPUs.
- `--allo_seed` (default `7`, Allo's own default): seed for Allo's allocation draw (`-s`). From Allo 2.0.0 each multi-mapped read gets its own random number, computed from this seed and the read name, so a given seed always gives the same result whatever `--allo_max_workers` is. Allo 1.x reset the random seed to 7 before every read, so every read was drawn with the same number and, with equal weights (`ZZ` reads, `--random`), always went to the first candidate Bowtie2 listed; results of 1.x and 2.0.0 runs therefore differ for multi-mapped reads.
- `--allo_args`: extra Allo arguments, e.g. `'--remove-zeros'`, `'-max 10'` or `'--keep-unmap'` (`-seq pe` and `--mixed` are always used). Set it in the params file (`allo_args: '--remove-zeros'`) or, on the command line, use `--allo_args='--remove-zeros'`: Nextflow reads `--allo_args '--remove-zeros'` (a single value starting with `--`) as two separate options.
- `--allo_random_control`: also pass `--random` for control samples, as suggested by the Allo authors.

To save space, the read-name-grouped Bowtie2 alignments are kept as compressed BAM (Allo converts its input to SAM internally, in a temporary folder that it deletes, so the data Allo processes are unchanged) and Allo's SAM output is compressed to BAM within the same task; no uncompressed SAM files remain in the work directory. Note that Bowtie2 with `-k` is considerably slower, that Allo removes unmapped reads by default (so library-level mapping rates in MultiQC appear close to 100%), and that an "LIB: Allo multi-mapped read allocation" table is added to MultiQC.

#### Allo QC: CenSat share of read pairs (`--run_allo_qc`)

```bash
nextflow run ... --aligner bowtie2 --with_allo --annotate_features --censat_bigbed censat.bb --run_allo_qc \
    [--allo_qc_tolerances 0,6,12] [--allo_qc_replicates 100] [--allo_qc_seed 1] [--allo_qc_ci 95]
```

Shows how much Allo's placement of multi-mapped read pairs changes the share of read pairs in each CenSat class, by comparing it with simpler placements of the same reads. It uses the Bowtie2 `-k` candidates that Allo reads (no extra alignment) and the CenSat features of `--annotate_features`. Requires `--aligner bowtie2 --with_allo --annotate_features` and `--censat_bigbed` or `--censat_bed`; the run stops at start-up otherwise.

- **Read pairs.** One fragment per candidate read pair, classed by the CenSat feature its midpoint falls in (`non_CenSat` outside all features, `multiple_classes` in overlapping features of different primary classes).
- **Primary and secondary classes.** Each candidate is placed in a category made of its primary class and its secondary classes, and every random replicate draws over these categories, so the primary and secondary rows of a replicate come from the same draw. Primary rows (`level` = `primary`) add up to 100%. Secondary rows (`level` = `secondary`) are multi-label: a midpoint counts toward every secondary class of every feature it falls in, so they do not add up to 100%; `no_secondary` counts midpoints in CenSat features without a secondary class. Counted before duplicate marking and filtering, so the numbers are not those of the filtered BAMs. Read pairs that Allo drops are dropped here too, and counted: pairs with no aligned pair and pairs with an `N` in either read.
- **Tolerance.** A read pair's candidates are those whose summed Bowtie2 alignment score (`AS` + `YS`) is within `--allo_qc_tolerances` points of its best. Allo 1.2.0 keeps only exact ties, so **only tolerance 0 has the same multi-mapped reads as Allo**. At larger tolerances more read pairs count as multi-mapped; Allo placed those at their single best location, so the comparison there asks "what if these were treated as ambiguous". With Bowtie2's default end-to-end scoring one mismatch costs 2 to 6 points (by base quality). Tolerance 0 is always included. Use the score-gap table to choose others.
- **Placements compared**, for each class and tolerance:
  - *unique only* (lower bound): no multi-mapped pair placed in the class.
  - *upper bound*: every multi-mapped pair with a candidate in the class placed there.
  - *uniform random*: each multi-mapped pair placed at one of its tied candidates with equal probability, repeated `--allo_qc_replicates` times with seed `--allo_qc_seed` (also the exact expectation). The interval (`--allo_qc_ci`, a central percentile interval of the replicates) covers allocation variability only, not sampling or biological variability; with millions of read pairs it is very narrow.
  - *first listed*: each multi-mapped pair placed at the first candidate Bowtie2 reported (the order Allo reads them).
  - *Allo*: Allo's own placement, split into `ZA` (read-count / CNN weights) and `ZZ` (no nearby uniquely mapped reads).
- **About Allo's draw.** Allo 1.x reset NumPy's random seed to 7 before every allocation (`np.random.seed(7)` in `Allo/allocation.py`), so every multi-mapped pair was drawn with the same random number (0.0763). With equal weights, as for `ZZ` pairs with no nearby reads (and in `--random` mode), this always picked the first listed candidate when a pair had up to 13 candidates (the second for 14 to 25 candidates); with unequal weights it picked the first candidate whose cumulative weight exceeded 7.63%. Allo 2.0.0, which the pipeline now uses, draws each pair with its own random number (from `--allo_seed` and the read name), so Allo's share should no longer track *first listed*. *First listed* is still reported: it is the check for results made with Allo 1.x, where a share close to *first listed* rather than to *uniform random* means the order of Bowtie2's output, not the read landscape, decided the placement.
- **Pairs at the `-k` limit.** For pairs with `--allo_max_alignments` candidates, Bowtie2 does not guarantee that the reported candidates include all equally good locations; their number is in the summary table.

### Motif discovery with XSTREME

```bash
nextflow run nf-core/chipseq --run_xstreme [--xstreme_motif_db JASPAR.meme] ...
```

XSTREME is run on the sequences of every per-sample peak set and every consensus peak set with default settings, except `--maxw`, which is set to the length of the shortest read in the final filtered, sorted BAM file (`*.mLb.clN.sorted.bam`) used to call the peaks (for consensus peaks: the shortest across that antibody's samples), read from the samtools stats read-length histogram. STREME, which XSTREME runs, only supports motif widths up to 30, so by default the value is capped at 30 with a warning; use `--xstreme_maxw_cap 0` to pass the read length unchanged. `--xstreme_motif_db` optionally supplies known motifs (`--m`) so discovered motifs are compared with them.

### CenSat classes: primary and secondary (`--censat_class_map`)

Every CenSat feature gets a **primary class** and zero or more **secondary classes**, taken from its name:

| CenSat name | raw class | primary class | secondary classes |
| --- | --- | --- | --- |
| `gsat_1_1(GSATII)` | `gsat` | `gsat` | `GSATII` |
| `hor_1_1(S1C1/5/19H1L)` | `hor` | `hor` | `S1C1/5/19H1L` |
| `censat_Y_13(HSAT5,SAT_rnd-1_family-10)` | `censat_Y` | `censat_Y` | `HSAT5`, `SAT_rnd-1_family-10` |
| `mon_X_2(SF5)` | `mon_X` | `mon` | `SF5` |
| `hsat2_1_3` | `hsat2` | `hsat2` | none (`NA`) |

- **Raw class**: the name without its parenthetical description and trailing `_<number>` parts.
- **Primary class**: the raw class looked up in `--censat_class_map` (default `assets/censat_class_map.tsv`; tab-separated `raw_class`, `primary_class`, optional note; `#` comments). Raw classes not in the map keep their name. The default map keeps the CenSat v2.1 X/Y arrays `hsat1B_Y`, `hsat3_Y`, `hor_X`, `hor_Y`, `bsat_Y`, `censat_Y` and `ct_Y` as their own primary classes and merges the other X/Y twins into the main class (`censat_X` -> `censat`, `ct_X` -> `ct`, `dhor_X` -> `dhor`, `gsat_X` and `gsat_Y` -> `gsat`, `mon_X` and `mon_Y` -> `mon`).
- **Secondary classes**: the entries inside the parentheses, split on `,` and `;` (spaces trimmed, repeats removed), then corrected by `--censat_secondary_rules` (below). One feature can have several, and the same secondary class can occur under several primary classes. CenSat v2.1 has no `active_hor` class: active HOR arrays are marked by a secondary class ending in `L` (e.g. `S1C1/5/19H1L`).

**Secondary-class rules** (`--censat_secondary_rules`, default `assets/censat_secondary_rules.tsv`; tab-separated `rule`, `primary` (`*` or comma-separated primary classes), `from`, `to`, note). Applied in this order:

| rule | what it does | default rules |
| --- | --- | --- |
| `replace` | replaces whole entries in the raw parenthetical text, before splitting | `rnd-6_family-13719,20` -> `rnd-6_family-13719`, `rnd-6_family-13720` |
| `continue` | an entry matching the regex is a suffix of the entry before it | `hor`: `S3C1H2-A,B` -> `S3C1H2-A`, `S3C1H2-B` |
| `rename` | exact entry; `NA` removes it | `ACRO_Composite` -> `ACRO_composite`, `HSAT5` -> `HSat5`, `TAR/GSATII` -> `GSATII/TAR`, `TAR1` -> `TAR` (`GSATII/TAR1` is kept), `Unknown` -> none, `no_beta` -> `LSAU_BSR_only`, `5S` -> `5SrDNA` |
| `regex` | full-match regular expression (`\1` = group) | `S01/1C3H1L` -> `S1C3H1L` (`S01/1` is the SF01/SF1 compatibility name); leading zeros: `SF01` -> `SF1`, `S01C3H2` -> `S1C3H2` |
| `prefix_max_len`, `prefix_name`, `prefix_exempt` | entries of at most 2 characters get the primary-class prefix; X/Y twins share the autosomal prefix | `B` -> `HSat2B` / `HSat3B`, `A4` (hsat3 and hsat3_Y) -> `HSat3A4`, `A` (hor without a base entry) -> `horA` |

Entries are not split on `/`, because HOR names use it for chromosomes (`S1C1/5/19H1L`). The classification summary starts with each rule and the number of features it changed, and names any rule that changed nothing.

**Previewing the parsing** before a run (cluster, login node, from the project directory; Python 3 standard library only):

```bash
mkdir -p logs censat_preview
awk -F'\t' 'BEGIN{OFS="\t"} !/^(#|track|browser)/ { if ($3 > m[$1]) m[$1] = $3 } END { for (c in m) print c, m[c] }' \
    censat.bed | LC_ALL=C sort > censat_preview/censat.sizes
python3 bin/features_to_bed.py censat.bed censat_preview/censat.sizes censat_preview/censat.preview.bed \
    --format bed --type censat --class-map assets/censat_class_map.tsv \
    --secondary-rules assets/censat_secondary_rules.tsv --class-report censat_preview/censat \
    2>&1 | tee logs/censat_preview_$(date +%Y%m%d-%H%M%S).log
```

The primary class is in column 7 and the secondary classes (comma-separated, `NA` if none) in column 8 of the CenSat features BED. The peak annotation tables, plots and `--censat_blacklist_classes` use the primary class; `--run_allo_qc` reports both. A text summary of the reclassification and the secondary-class parsing (rules applied, counts, secondary classes per primary class and across primary classes, and possible parsing artifacts such as unclosed parentheses or repeated entries) is written to `genome/annotation/censat_classification/` (and to `genome/censat_blacklist/` with `--censat_blacklist_classes`). A `--censat_bigbed` is read back to BED and classified the same way as `--censat_bed` (one parser for both), then rebuilt and published as `genome/annotation/censat.bb`; a `censat.bb` from an earlier version of this pipeline, whose column 8 holds the full feature name, is recognised and classified again from the names.

### RepeatMasker / CenSat peak annotation

```bash
# First run: build the BigBeds from source annotations (or with --run_repeatmasker --repeatmasker_species human)
nextflow run nf-core/chipseq --annotate_features \
    --repeatmasker_annotation rmsk.txt.gz --censat_bed censat.bed ...

# Later runs: reuse the BigBeds published in <outdir>/genome/annotation/
nextflow run nf-core/chipseq --annotate_features \
    --repeatmasker_bigbed repeatmasker.bb --censat_bigbed censat.bb ...
```

Sources, in order of precedence: `--repeatmasker_bigbed` > `--repeatmasker_annotation` (RepeatMasker `.out`, UCSC `rmsk.txt[.gz]` or BED) > `--run_repeatmasker` (optionally `--repeatmasker_species`, `--repeatmasker_lib`); `--censat_bigbed` > `--censat_bed`. Remote URLs (e.g. UCSC hub BigBeds) can be passed directly. Chromosome names must match the genome FASTA; features on other sequences are dropped. For BigBeds not built by the pipeline, the feature class is read from an autoSql field named `repClass`/`class`/`type` if present, from RepeatMasker-style names (`AluY#SINE/Alu`), or derived from the name (CenSat: `hsat2_2(...)` -> `hsat2`).

An overlap is kept in the `*.overlap_filtered.tsv` tables when it passes the overlap filter. By default the peak must cover at least 80% of the feature (`--feature_min_overlap 0.8`) **or** the feature must cover at least 80% of the peak (`--peak_min_overlap 0.8`). `--feature_overlap_mode` controls how the two tests are combined: `either` (OR, default), `both` (AND), `feature` or `peak` (only that test). The `*.all_overlaps.tsv` tables list every overlap with `peak_pct_covered`, `feature_pct_covered` and the result of each test, whatever the filter. These can be set on the command line or in a config file passed with `-c`:

```groovy
params {
    feature_min_overlap  = 0.8
    peak_min_overlap     = 0.8
    feature_overlap_mode = 'either'
}
```

**Chromosome names** of the RepeatMasker/CenSat features must match the genome FASTA. Exact matches are used first, then an optional alias table (`--feature_chrom_alias`, e.g. UCSC `hs1.chromAlias.txt` to map T2T GenBank/RefSeq accessions such as `CP068277.2` to `chr1`), then `chr` prefix differences (`1` <-> `chr1`) and `chrM` <-> `MT` are fixed automatically. Features on chromosomes that still cannot be matched are dropped, and the run stops with an error if none match. A per-chromosome report (`genome/annotation/<feature_set>.chrom_report.tsv`) shows how each name was matched.

**Expectation for CenSat:** CenSat arrays (HOR, HSat, ...) are typically tens of kb to several Mb long, so a peak rarely covers 80% of one. With the default `either` mode, peaks lying inside a satellite array still pass because the array covers >= 80% of the peak; with `--feature_overlap_mode feature` the CenSat tables will usually be empty.

### Differential binding and visualisation

```bash
nextflow run nf-core/chipseq --run_differential [--differential_fdr 0.05] [--differential_lfc 1] ...
```

For each antibody with at least two sample groups and replicates, DESeq2 is run on the consensus-peak counts and every pair of groups (sample name without `_REP<n>`) is compared. Results are plotted together with the HOMER annotation of the consensus peaks and, when `--annotate_features` is also set, the RepeatMasker / CenSat classes those peaks cover.

## Alignment screen (`--screen`)

A quick check that new samples align before the full analysis. Add `--screen` to the usual command, with the same params file and samplesheet: instead of the full analysis, the pipeline takes a random subsample of every sequencing run (samplesheet row) and aligns it with the main workflow's reference and settings (genome preparation, Trim Galore options, Bowtie2 options including `-k`/`--no-mixed`/`--no-discordant` with `--with_allo`).

```bash
nextflow run main.nf -profile slurm -params-file params.yaml --screen -resume            # pass/fail tables
nextflow run main.nf -profile slurm -params-file params.yaml --screen --screen_blast -resume   # + BLAST of failing runs
```

Pass `--bowtie2_index` with a saved index so it is not rebuilt.

| Parameter | Default | Meaning |
| --- | --- | --- |
| `--screen_reads` | 100000 | fragments (read pairs; reads for single-end runs) sampled per run |
| `--screen_min_align_pct` | 60 | minimum % aligned to pass |
| `--screen_seed` | 1 | seed of the first subsample; the re-sample uses seed + 1 |
| `--screen_resample_z` | 2.576 | re-sample a failing run within this many standard errors of the threshold (99%) |
| `--screen_min_fragments` | 15000000 | fail libraries with fewer sequenced fragments (`LOW_DEPTH`) |
| `--screen_warn_fragments` | 20000000 | flag libraries with fewer sequenced fragments (`DEPTH_WARNING`) |
| `--screen_ip_input_flag_ratio` | 1.2 | flag IPs with at least this many times their input's fragments (`IP_INPUT_RATIO_HIGH`) |
| `--screen_ip_input_fail_ratio` | 2.0 | fail IPs with more than this many times their input's fragments (`IP_INPUT_RATIO_FAIL`) |
| `--screen_ratio_exempt_controls` | none | comma-separated control sample names whose IPs skip the two IP/input rules (e.g. a titration whose control is another IP) |
| `--screen_blast` | false | BLAST unaligned reads of failing runs |
| `--screen_blast_db` | `<launch dir>/databases/blast/core_nt` | local BLAST database folder; downloaded there if missing |
| `--screen_blast_db_name` | core_nt | NCBI database name |
| `--screen_blast_reads` | 1000 | unaligned reads BLASTed per failing run |
| `--screen_blast_evalue`, `--screen_blast_max_targets` | 1e-10, 5 | `blastn -evalue`, `-max_target_seqs` |

How runs are judged:

- **Aligned** = read pairs aligned as proper pairs (Bowtie2's "aligned concordantly" counts) out of the pairs left after trimming; single-end runs: reads aligned. Reads on viral genomes (`--viral_fasta`) and excluded sequences (`--exclude_contigs`, e.g. chrM) count as aligned; the tables also show the host / viral / excluded split.
- **Standard error** of each subsample's rate: SE = √(p(1−p)/n), n = fragments after trimming (no finite-population correction).
- **Re-sampling**: a run that fails within `--screen_resample_z` × SE of the threshold is subsampled again with a new seed and judged on the second subsample: `PASS_ON_RESAMPLE` or `FAIL`. Runs that pass, or fail by more, are final after one subsample.
- **Libraries** (runs with the same sample and replicate, merged by the main workflow): pooled rate Σ wᵢpᵢ with wᵢ = run fragments / library fragments (runs are counted in full during subsampling), SE √(Σ wᵢ²SEᵢ²). A library passes on its pooled rate; `RUN_FAILED` marks a library with a failing run.
- **Sequencing depth**: a library's depth is its total sequenced fragments (read pairs; reads for single-end runs), all runs together, counted in full before trimming. Below `--screen_min_fragments` the library fails (`LOW_DEPTH`); below `--screen_warn_fragments` it is flagged (`DEPTH_WARNING`).
- **IP vs input depth**: each IP library is compared with its own input library (replicate IPs separately). At `--screen_ip_input_flag_ratio` × the input's fragments or more it is flagged (`IP_INPUT_RATIO_HIGH`); above `--screen_ip_input_fail_ratio` × it fails (`IP_INPUT_RATIO_FAIL`). The ratio is reported in `ip_input_ratio`; IPs whose control is listed in `--screen_ratio_exempt_controls` keep the ratio but skip both rules.
- **Library status**: `FAIL` if the pooled alignment rate, the depth or the IP/input ratio fails; `fail_reasons` lists which (`alignment`, `depth`, `ip_input_ratio`).
- **IP and input**: an IP library whose input library fails (for any reason) is flagged `INPUT_FAILED`.

BLAST (`--screen_blast`): for each failing run, `--screen_blast_reads` unaligned reads (read 1 of unaligned pairs) are searched with megablast, and each read is assigned to the organism of its best hit (`ambiguous` if several organisms share the best score, `no_hit` if none). The database (`core_nt` and `taxdb`) is downloaded from NCBI with `update_blastdb.pl` into `--screen_blast_db` the first time a run fails and the folder does not exist; later runs reuse it. The download log lists the current size of every NCBI database first. The folder must be on storage with room for it (BeeGFS, not NFS), and the task needs internet access. A folder that exists but is incomplete stops the run instead of being overwritten: delete it to download again. core_nt leaves out most eukaryotic chromosome sequences, so reads from a contaminating eukaryotic genome may find few hits.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/chipseq --input ./samplesheet.csv --outdir ./results --genome GRCh37 -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

:::warning
Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources), other infrastructural tweaks (such as output directories), or module arguments (args).
:::

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/chipseq -profile docker -params-file params.yaml
```

with `params.yaml` containing:

```yaml
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/chipseq
```

### Reproducibility

It is a good idea to specify a pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/chipseq releases page](https://github.com/nf-core/chipseq/releases) and find the latest pipeline version - numeric only (eg. `2.1.0`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 2.1.0`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducbility, you can use share and re-use [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

:::tip
If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.
:::

## Core Nextflow arguments

:::note
These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen).
:::

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

:::info
We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.
:::

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to see if your system is available in these configs please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer enviroment.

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

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the steps in the pipeline, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher requests (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/usage/configuration#max-resources) and [tuning workflow resources](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources) section of the nf-core website.

### Custom Containers

In some cases you may wish to change which container or conda environment a step of the pipeline uses for a particular tool. By default nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/usage/configuration#updating-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/usage/configuration#customising-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Azure Resource Requests

To be used with the `azurebatch` profile by specifying the `-profile azurebatch`.
We recommend providing a compute `params.vm_type` of `Standard_D16_v3` VMs by default but these options can be changed if required.

Note that the choice of VM size depends on your quota and the overall workload during the analysis.
For a thorough list, please refer the [Azure Sizes for virtual machines in Azure](https://docs.microsoft.com/en-us/azure/virtual-machines/sizes).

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
