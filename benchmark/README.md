# Benchmark files

The sample sheet, expected profiles, scripts and results behind the variant caller comparison, the downsampling and the read checks in the MARK paper. They record how the tests were run and are not needed to use MARK.

## Tables

| File | Contents |
|---|---|
| `sample_sheet.csv` | The 24 libraries (18 nanopore with SUP v5.2 and 6 Illumina), with control, run and barcode |
| `expected_profiles.csv` | Expected variants of each control relative to the rCRS |
| `caller_results_full_depth.csv` | Results of every caller at every cut-off tested, at full depth |
| `caller_results_downsampled.csv` | The same on 12 nanopore libraries downsampled at random to mean depths of 1 to 60 reads |
| `input_tables/` | Small tables read by the scripts |

The heteroplasmy and mixture tests are in [`heteroplasmy_and_mixtures/`](heteroplasmy_and_mixtures), with their own README.

## Scripts

| Script | Purpose |
|---|---|
| `prep_bams.py` | Prepares MARK's final alignments for the callers |
| `run_callers.sh` | Runs the callers on a folder of alignments |
| `run_ds_parallel.sh` | Runs the callers on the downsampled alignments, several at a time |
| `score_callers.py` | Compares the calls with the expected profiles |
| `downsample_random.py` | Draws raw reads at random to set mean depths |
| `downsample_exact.py` | Draws an exact number of reads at each variant position (Figure 3) |
| `score_downsample_exact.py` | Scores the exact downsampling |
| `lowfrac.py` | Lists low-level calls at allele fractions of 5 to 50% |
| `bcftools_460_settings.sh` | Tests bcftools settings at position 460 in DNA 007 |
| `read_error.py` | Nanopore read error rates |
| `amp10_funnel.py` | Loss of Illumina amplicon 10 read pairs at each step |

## Using the scripts

1. The raw reads are on Zenodo (https://doi.org/10.5281/zenodo.20151239).
2. Replace the paths that start with `/path/to/` with your own. `/path/to/MARK_run` is a folder of MARK results. `/path/to/caller_comparison` is a working folder with `bams/`, `calls/`, `scripts/`, `input_tables/`, and `ref/` holding the reference and `panel_region.bed`.
3. Create the folders `tables/` and `figures/` here, where the scripts write their results.
4. The callers were freebayes 1.3.10, bcftools 1.24, GATK 4.6.2, DeepVariant 1.9.0, Clair3 1.1.2 and 2.0.4, Mutserve 2.0.3 and LoFreq 2.1.5. DeepVariant and Clair3 run in Docker.

Positions in the alignments follow the linearised reference in this repository. To convert to the rCRS, take (position + 8284) modulo 16569. A result of 0 means position 16569.
