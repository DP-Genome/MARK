# Benchmark files

The sample sheet, expected profiles, scripts and results behind the variant caller comparison, the downsampling and the read checks in the MARK paper. They record how the tests were run and are not needed to use MARK.

## Tables

| File | Contents |
|---|---|
| `sample_sheet.csv` | The 24 libraries (18 nanopore with SUP v5.2 and 6 Illumina), with control, run and barcode |
| `expected_profiles.csv` | Expected variants of each control relative to the rCRS |
| `caller_results_full_depth.csv` | Results of every caller at every cut-off tested, at full depth |
| `caller_results_downsampled.csv` | The same on 12 nanopore libraries downsampled at random to mean depths of 1 to 60 reads |
| `results/figure3_downsampling_calls.csv`, `results/figure3_downsampling_summary.csv` | Outcome of every expected variant at exactly 10, 15, 20, 25 and 30 reads (Figure 3), and the totals |
| `results/nanopore_read_error_rates.csv` | Read error rates of every nanopore dataset, over all positions and outside homopolymer regions. `error_pct_vs_rCRS` counts the control's own variants as errors, and the other columns leave them out |
| `results/illumina_amplicon_read_losses.csv` | Whole read pairs of every Illumina amplicon left after each step |
| `results/freebayes_default_settings.csv` | freebayes with its default settings (haploid), and with only `-E -1` added |
| `results/freebayes_position_460_settings.csv` | QUAL of 460C in the DNA 007 Illumina libraries when one freebayes setting is changed at a time |
| `results/mark_rows_vs_full_pipeline.csv` | The MARK rows of the downsampled results next to full runs of MARK v1.7.4 on the same reads |
| `input_tables/` | Small tables read by the scripts |

The full-depth results include Clair3 on Illumina for completeness. The paper reports Clair3 on nanopore data only.

The `af` column of `input_tables/lib_calls.csv` is the share of the called base among the reads that carry either the called base or the reference base. Reads with another base, an insertion or a deletion are left out. At position 460 in DNA 007 this gives 63 to 70% on Illumina. The paper gives the share among all reads with a base at the position, which is 42 to 55%.

The insertion and deletion comparison is in [`insertions_and_deletions/`](insertions_and_deletions). The heteroplasmy and mixture tests are in [`heteroplasmy_and_mixtures/`](heteroplasmy_and_mixtures). Both have their own README.

## Scripts

| Script | Purpose |
|---|---|
| `prep_bams.py` | Prepares MARK's final alignments for the callers |
| `run_callers.sh` | Runs the callers on a folder of alignments |
| `lofreq_per_position.sh` | Runs LoFreq one position at a time. The full-depth LoFreq results come from this script. In a single run, the limit of 20,000 reads per position makes LoFreq lose the reads of later amplicons in deep libraries |
| `run_ds_parallel.sh` | Runs the callers on the downsampled alignments, several at a time |
| `score_callers.py` | Compares the calls with the expected profiles |
| `downsample_random.py` | Draws raw reads at random to set mean depths |
| `downsample_exact.py` | Draws an exact number of reads at each variant position (Figure 3) |
| `score_downsample_exact.py` | Scores the exact downsampling |
| `lowfrac.py` | Lists low-level calls at allele fractions of 5 to 50% |
| `bcftools_460_settings.sh` | Tests bcftools settings at position 460 in DNA 007 |
| `freebayes_460_settings.sh` | The same for freebayes |
| `run_freebayes_default.sh`, `score_freebayes_default.py` | Runs and scores freebayes with default settings |
| `mark_rows_vs_pipeline.py` | Compares the MARK rows of the downsampled results with full pipeline runs |
| `read_error.py` | Nanopore read error rates |
| `amp10_funnel.py` | Loss of Illumina amplicon 10 read pairs at each step |

## Using the scripts

1. The raw reads are on Zenodo (https://doi.org/10.5281/zenodo.20151239).
2. Replace the paths that start with `/path/to/` with your own. `/path/to/MARK_run` is a folder of MARK results. `/path/to/caller_comparison` is a working folder with `bams/`, `calls/`, `scripts/`, `input_tables/`, and `ref/` holding the reference and `panel_region.bed`. `read_error.py` also expects `linearized_mtdna.fasta` and `linearized_regions.bed` in a folder named `pipeline/` inside `/path/to/MARK_run`. `amp10_funnel.py` reads a table with one row per raw read pair, which is not included here.
3. Create the folders `tables/` and `figures/` here, where the scripts write their results.
4. The callers were freebayes 1.3.10, bcftools 1.24, GATK 4.6.2, DeepVariant 1.9.0, Clair3 1.1.2 and 2.0.4, Mutserve 2.0.3 and LoFreq 2.1.5. DeepVariant and Clair3 run in Docker.

Positions in the alignments follow the linearised reference in this repository. To convert to the rCRS, take (position + 8284) modulo 16569. A result of 0 means position 16569.
