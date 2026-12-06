# EBFilter (Empirical Bayesian Mutation Filtering)

## Introduction

EBFilter is a software for filtering false positive somatic mutations in cancer genome sequencing data analysis.
EBFilter accepts a list of candidate somatic mutations already narrowed down to some extent, and performs the main step of [EBCall](https://github.com/friend1ws/EBCall):

1. Estimate the parameters of the beta-binomial sequencing error model using multiple non-matched control sequencing data at the position of interest.
2. Compute the predictive mismatch ratio derived from the above estimation and compare it with the observed mismatch ratio of tumor samples.
3. Identify candidates whose mismatch ratio in the tumor sample significantly deviates from the predicted mismatch ratio as high-confidence somatic mutations.

## Paper

Please cite the following paper when you use this software:

"[An empirical Bayesian framework for mutation detection from cancer genome sequencing data](http://nar.oxfordjournals.org/content/41/7/e89.long)", Shiraishi et al., Nucleic Acids Research, 2013.

## Features of This Version (Ogawa Lab)

This version (`v0.2.8`) is modified for use in Ogawa Lab and includes the following changes from upstream:

- Python 3.11 compatible (`pysam`, `scipy`, `numpy`) while preserving Python 2 rounding for score compatibility.
- Counts both strands for overlapping paired-end reads and includes non-proper pairs consistently in both `pysam` (pair) and `samtools` (single, `mpileup -A`) paths.
- Refreshed strand-specific beta-binomial estimation using analytical gradients and two initial points (stable at high depth; `--epsilon` is no longer needed) and direct `chi2.sf` upper-tail probability (distinguishes high scores previously capped at 60).
- Outputs additional quality-agnostic (`_all`), strict indel (`_strict`), and control max variant read/rate (`MaxVariantReadInRefs` / `MaxVariantRateInRefs`) columns.
- Grouped region fetching (`--group_gap`, default 5,000 bp) and selective CRAM field decoding for faster execution.
- Supports `anno` format only (`-f anno` must be specified when invoked directly, as the CLI default `-f vcf` exits with an unsupported-format error).

See `Release.log` for full version history.

## Dependency

- Python (>= 3.11), `pysam`, `scipy`, `numpy`
- [samtools](http://www.htslib.org/) (>= 1.10)

## Commands

```
EBFilter_0.2.8 [-h] [--version] -f anno [-t thread_num]
               [-q mapping_qual_thres] [-Q base_qual_thres] [--ff filter_flags]
               [--loption] [--region REGION] [--method {pysam,samtools}]
               [--group_gap GROUP_GAP] [--debug]
               target.tsv target.bam controlBam_list.txt output.tsv
```
