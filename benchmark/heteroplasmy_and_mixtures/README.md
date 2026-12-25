# Heteroplasmy and mixture benchmark

Three tests of how MARK reports heteroplasmy and warns of possible mixtures. They use real reads from the four controls that were edited or mixed by computer. The results are the ones in the MARK paper (Supplementary Figures S9 to S11).

| Test | What was done | Result |
|---|---|---|
| Simulated heteroplasmy | A second base was written into 1 to 50% of the reads at ten positions, in one library of each control per platform | All 240 checks were as expected, at limits of 2, 5 and 10% |
| Simulated contamination | Raw reads of two controls were mixed so that 0.5 to 50% came from the second | A warning for 86 of the 87 mixtures where one was expected, and for none of the other 39 mixtures or the eight unmixed libraries |
| Comparison of callers | Final alignments of 2800M and DNA 007 were mixed at 2 to 50% and run through four callers | At 5% or more, MARK reported 109 of 110 heteroplasmies, Mutserve and LoFreq 110, and Mutect2 92 |

## Scripts, in the order they are run

**Simulated contamination** (run this first, because the test positions of the next test are chosen from its unmixed libraries)

1. `make_contamination_mixtures.py` mixes the raw reads. `run_contamination.sh` calls it and runs MARK on the mixtures.
2. `score_contamination.py` compares the results with the true share of each base.
3. `score_mixture_warnings.py` compares the mixture warnings with the true share of the second control.

**Simulated heteroplasmy**

1. `choose_positions.py` picks one position in each amplicon. It prints the table saved as `tables/positions.tsv`.
2. `make_simulated_heteroplasmy.py` edits the reads. `run_simulated_heteroplasmy.sh` calls it and runs MARK at the three limits.
3. `score_simulated_heteroplasmy.py runs_simulated_heteroplasmy` scores the results.

**Comparison of callers**

1. `make_caller_mixtures.py` mixes the final alignments, and `expected_caller_mixtures.py` counts the true shares.
2. `split_strands.py` marks half of the reads as reverse strand, which Mutserve needs.
3. `run_heteroplasmy_callers.sh` runs MARK's method (`mark`), `lofreq` and `mutect2` into `calls/`, and `mutserve_sb` on the split alignments into `calls_2s/`. The caller `mutserve` on the alignments that were not split, also into `calls/`, shows that Mutserve reports no heteroplasmy when all reads are on one strand.
4. `score_heteroplasmy_callers.py` scores the callers.

`launcher_auto.py` runs MARK as its launcher does, without the window.

## Tables

| File | Contents |
|---|---|
| `positions.tsv`, and the files in `design/` | The ten positions, and the share of reads changed at each one in each library |
| `simulated_heteroplasmy.csv` | True and reported fractions at every position and limit |
| `contamination_sites.csv`, `contamination_check.csv` | Base fractions in each mixture, and the result of the mixture check |
| `mixture_warnings.csv` | True share, expected warning and warning given for each mixture |
| `caller_mixtures_expected.csv`, `caller_mixtures_results.csv` | True and reported fractions for each caller. The counts in the paper leave out position 460 |
| `caller_other_calls.csv`, `caller_other_positions.csv` | Heteroplasmies reported at other positions and in the unmixed libraries. They are not all false. For example, 385G in DNA 007 is seen on both platforms |

`ILMN` is Illumina and `ONT` is nanopore. All nanopore reads are SUP v5.2 basecalls.

## Before running

- Replace the paths that start with `/path/to/` with your own. `/path/to/raw_reads` is one folder with the FASTQ files from Zenodo. `/path/to/caller_comparison` is described in the README of the `benchmark` folder.
- Set `WORK` to a folder with enough free space for the runs.
- Run the scripts in the environment where MARK is installed. The two scripts that run MARK need bash 4 or newer.
