# Settings

[Back to the README](../README.md)

The same settings appear in the dashboard's parameter table (each with a **?** help button) and as environment
variables on the command line. Default values are shown.

For example: `MIN_DEPTH=20 threads=16 MARK.sh /data/fastqs`. See [Usage](Usage.md) for more.

## Variant calling

Both pipelines.

| Setting | Default | What it does |
|---|---|---|
| `VARIANT_CALLER` | `freebayes` | `freebayes`: realigns reads over each candidate region and judges whole haplotypes. `bcftools`: `mpileup` + `call`, position by position; freebayes need not be installed. `both`: freebayes makes the calls; bcftools also runs on the same final BAM through the same filters, and MARK writes `<library>_trimmed_snps_both_callers.vcf` (each variant tagged `CALLERS=both`, `freebayes_only` or `bcftools_only`) and `<library>_caller_comparison.txt` (each caller's verdict, QUAL and depth). |
| `FREEBAYES` | `freebayes` | The freebayes program: from `PATH`, else a conda environment named `mark_fb`, or a full path. Command line only: the launcher finds freebayes by itself and uses `FREEBAYES` if it is set in the environment it was started from. |
| `MIN_DEPTH` | `10` | Minimum read depth for a variant. Amplicons with a position below it are also listed in `WARNINGS.txt`. |
| `SAFETY_QUAL` | `20` | First filter: calls need QUAL above this (the review VCFs). |
| `STRICT_QUAL` | `60` | Calls: single-nucleotide variants need QUAL above this (`*_snps.vcf`, `*_clean.vcf`). |
| `PILEUP_MAX_DEPTH` | `0` | Most reads the caller reads at one position; `0` = no limit. |
| `BASEQ_MIN`, `MAPQ_MIN` | `20`, `20` | Minimum base and mapping quality used in calling. |
| `HET_MIN_AF` | `0.05` | Heteroplasmy report: every allele at this fraction of the reads or more (and at most 1 minus it), at depth `MIN_DEPTH` or more, from freebayes in pooled-continuous mode on the final BAM, in `<library>_trimmed_heteroplasmy.vcf` and the sample report. `0` turns it off. Needs freebayes, also with `VARIANT_CALLER=bcftools`. |
| `MIX_MIN_AF` | `0.02` | Mixture check: flag the library when minor bases at two or more positions sit on the same reads (a second haplotype: a mixture or contamination) in at least this fraction of the reads covering them, in `WARNINGS.txt`, the sample report and `<library>_mixture_check.tsv`. `0` turns it off. |

## Trimming and clipping

Both pipelines.

| Setting | Default | What it does |
|---|---|---|
| `TRIM_MODE` | `exact` | `exact`: keep a read only if it is one whole amplicon product (forward and reverse primer of the same amplicon), cut at its own primers. `standard`: cut adapter-list sequences wherever found. |
| `PRIMER_ERR` | ONT `0.15`, Illumina `0.10` | Error rate allowed in a primer match (exact mode). |
| `PRIMER_MIN_OVERLAP` | ONT `18` | Nanopore only: minimum primer match length (exact mode). Illumina primers are anchored to the read start and must match in full. |
| `EXTRA_TRIM` | `0` | Extra bases trimmed from both read ends (nanopore; Illumina in standard mode). |
| `FASTPLONG_ADAPTER_TRIM` | `0` | Nanopore, exact mode: `1` lets fastplong auto-trim adapters (off, because it also cut primer bases). |
| `CUTADAPT_ERR`, `CUTADAPT_OVL` | `0.10`, `5` | Adapter match error rate and minimum overlap (standard mode). |

## Read filters

| Setting | Default | Pipeline | What it does |
|---|---|---|---|
| `MAX_LEN` | `1500` | nanopore | Reads longer than this are removed first (length safeguard). |
| `QS_MIN` | `10` | nanopore | Minimum mean read quality (the `qs:f:` tag in the FASTQ header). Reads without the tag cannot be checked: they are kept, and the library is listed in `WARNINGS.txt`. |
| `READQ` | `20` | Illumina | A base counts as good quality at this Phred score or above (fastp). |
| `UNQUAL_PCT` | `40` | Illumina | A pair is dropped if more than this % of a read's bases are below `READQ`. |
| `N_BASE_LIMIT` | `5` | Illumina | A pair is dropped if a read has more N bases than this. |
| `MERGE2_CUT_Q`, `MERGE2_CUT_WINDOW`, `MERGE2_MIN_LEN` | `20`, `4`, `30` | Illumina | Second merge pass for pairs that did not merge: 3′ quality trimming threshold, window and shortest read kept. |
| `MIN_LEN` | `90` | both | Nanopore: shortest read after adapter trimming (standard mode). Illumina: shortest read kept, applied to read 1 and read 2 before merging and to the merged fragment (the final length window is `MIN_LEN_POST` to `MAX_LEN_POST`). |
| `MIN_LEN_POST`, `MAX_LEN_POST` | `90`, `300` | both | Length window for products after trimming (amplicons are 144–237 bp). |
| `MIN_ALIGNED_POST` | `30` | both | Template bases a read must align after primer clipping, or it is removed with its mate. |

## Warnings

Never stop a run; listed in `WARNINGS.txt`.

| Setting | Default | What it does |
|---|---|---|
| `PRIMER_WARN_PCT` | ONT `10`, Illumina `25` | Flag a library if fewer than this % of its reads carry a primer pair of one amplicon. |
| `ALIGNED_WARN_PCT`, `ALIGNED_WARN_MIN` | `20`, `10` | Flag an amplicon if primer clipping removes this % of its fragments, and at least this many. |
| `PRIMER_DIAG_READS` | `20000` | Rejected reads kept per step for review (`<library>_primer_rejects_review*.fastq`). |

## Files and run

Both pipelines.

| Setting | Default | What it does |
|---|---|---|
| `threads` | `8` | CPU threads. |
| `ref` | `linearized_mtdna.fasta` | Linearised reference. |
| `regions_bed` | `linearized_regions.bed` | Homopolymer regions and excluded sites. |
| `PRIMERS_BED`, `INSERTS_BED` | `CRM_Nested_primers_empirical.bed`, `CRM_Nested_inserts.bed` | Primer and amplicon-insert coordinates. |
| `ADAPTER_FILE` | `MARK_Adapter_List_ONT.txt` / `MARK_Adapter_List_Illumina.txt` | Adapter list. |
| `MINIMAP_EXTRA` / `BWA_EXTRA` | exact mode: `--end-bonus 15` / empty | Extra aligner options (nanopore: minimap2; Illumina: bwa-mem2). |
| `RUN_NAME` | `<pipeline>_<input>_<timestamp>_output` | Name of the output folder. |
| `OUTPUT_DIR` | beside the input | Where the output folder is created. |
| `CUTADAPT_STALL_SECS` | `600` | Seconds without cutadapt output before it is rerun single-core. |
