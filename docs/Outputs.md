# Outputs

[Back to the README](../README.md)

Each run creates one output folder, `MARK_<input>_<timestamp>_output/` for nanopore or
`MARK-I_<input>_<timestamp>_output/` for Illumina, unless `RUN_NAME` is set. Post-processing then collects the results in
`Final_Pipeline_Results/`.

## Where to start

1. **`WARNINGS.txt`**: any library or amplicon whose results need care, for example one with low depth.
2. **`sample_reports/<library>_final_sample_report.tsv`**: the calls, with sections for review.
3. **`corrected_vcfs/<library>_trimmed_clean_corrected.vcf`**: the calls as a VCF, in rCRS positions.

## Folder structure

```text
MARK_<input>_<timestamp>_output/
├── <sample>/                  # intermediate files, QC, logs and VCFs of each sample
├── sorted_bams/               # sorted BAMs of all samples
├── vcfs/                      # raw and filtered VCFs of all samples
├── run_summary.txt            # settings, and reads kept at every step, per library
├── WARNINGS.txt               # only when a library or amplicon was flagged
└── Final_Pipeline_Results/
    ├── README.txt             # what every folder holds
    ├── WARNINGS.txt, run_summary.txt
    ├── corrected_vcfs/        # the calls, in rCRS positions
    ├── cleaned_bams/          # the final BAM of each library, with primer bases clipped
    ├── sample_reports/        # one report per library
    ├── qc/                    # depth per amplicon, and fragments removed after alignment
    ├── reference/             # the linearized reference, needed to view the BAMs in IGV
    └── review/                # all other VCFs, and the baseline (unclipped) BAMs
```

## Variant calls (`corrected_vcfs/`)

| File | Contents |
|---|---|
| `<library>_trimmed_clean_corrected.vcf` | Single-nucleotide variants outside homopolymer regions and excluded sites |
| `<library>_trimmed_snps_corrected.vcf` | The same, plus variants in homopolymer regions |
| `<library>_trimmed_heteroplasmy_corrected.vcf` | Heteroplasmy report, for review |
| `<library>_trimmed_snps_both_callers_corrected.vcf` | Only with `VARIANT_CALLER=both`: every variant, marked as called by both callers, freebayes only or bcftools only |

With `VARIANT_CALLER=both`, the folder also holds the bcftools call sets. Raw and intermediate VCFs are in `review/`.

## Sample reports (`sample_reports/`)

`<library>_final_sample_report.tsv` lists the calls in forensic notation (ISFG/EMPOP, for example 152C, 315.1C and 523del
524del), with heteroplasmy and depth. It then lists items for review: length variants, variants in homopolymer regions,
sites below the call threshold, heteroplasmy, and the mixture check.

**Heteroplasmy report.** The calls give the majority base. This report also lists every allele at 5% or more of the reads
(`HET_MIN_AF`), as point (PHP) or length (LHP) heteroplasmy, with its fraction in `INFO/HET_AF`. Homopolymer regions and
excluded sites are marked. These are for review, not calls.

**Mixture check.** In a mixture or a contaminated library, the second person's bases sit together on the same reads.
Sequencing errors and DNA damage usually do not. MARK looks for minor bases at two or more positions that are linked on the
same reads. If they are on at least 2% of the reads (`MIX_MIN_AF`), the library is listed in `WARNINGS.txt`. The report
gives the estimated share, bases and amplicons, and the linked pairs are in `<library>_mixture_check.tsv`.

**Caller comparison.** With `VARIANT_CALLER=both`, `<library>_caller_comparison.txt` shows what each caller called.

## Baseline and trimmed results

MARK calls variants twice: on the reads before primer clipping (baseline) and after it (trimmed). **The trimmed results are
the calls.** The baseline files are in `review/`. Comparing the two helps in difficult regions, such as homopolymers,
amplicon overlaps and positions close to primers.
