# Usage

[Back to the README](../README.md)

MARK can be run from the dashboard or from the command line. Both use the same pipelines and settings. A complete run has
two steps: the pipeline, then post-processing.

| Script | Purpose |
|---|---|
| `MARKLaunch.py` | Dashboard, and post-processing from the command line |
| `MARK.sh` | Nanopore pipeline |
| `MARK-I.sh` | Illumina pipeline |

## Input files

- **Nanopore (`MARK.sh`):** one FASTQ file (`.fastq` or `.fastq.gz`), or a folder of them, with one library per file.
- **Illumina (`MARK-I.sh`):** an R1 FASTQ file, or a folder of read pairs. MARK finds R2 by replacing `_R1` or `.R1` in the
  name with `_R2` or `.R2`.

## Dashboard

```bash
MARKLaunch.py              # installed with conda
python3 MARKLaunch.py      # from a cloned source folder
```

**Step 1: Run Pipeline**

1. Select the pipeline script: `MARK.sh` for nanopore or `MARK-I.sh` for Illumina.
2. Select the folder with your FASTQ files. The reference, region and adapter files can also be changed here.
3. Change settings if needed. Each one has a **?** help button.
4. Run the pipeline only, or use the **AUTO** button to run the pipeline and all of step 2.

The Activity Log shows which freebayes is used.

**Step 2: Post-Processing**

1. **Organize Raw Output:** collects the BAM and VCF files into their own folders.
2. **Linear VCF Correction:** converts positions from the linearized reference back to standard rCRS positions.
3. **BAM Cleaning:** cleans the BAM headers.
4. **Final Collection:** puts the results into `Final_Pipeline_Results/`.

## Command line

The pipelines are standalone scripts, so they also run on a server, an HPC cluster or in a workflow manager.

```bash
# 1. Run the pipeline. Settings go before the command.
RUN_NAME=run1 OUTPUT_DIR=/data/out MARK.sh /data/fastq_folder

# 2. Post-process the run folder (the same four steps as the dashboard)
MARKLaunch.py --postprocess /data/out/run1
```

From a source folder, use `python3 MARKLaunch.py --postprocess ...`. Without `OUTPUT_DIR`, the output folder is created
beside the input.

More examples:

```bash
MARK.sh /data/fastqs                                         # all defaults
VARIANT_CALLER=bcftools MARK.sh /data/fastqs                 # bcftools instead of freebayes
VARIANT_CALLER=both MARK-I.sh /data/illumina                 # freebayes calls, compared with bcftools
threads=16 MIN_DEPTH=20 STRICT_QUAL=80 MARK-I.sh /data/illumina
TRIM_MODE=standard MARK.sh /data/fastqs
FREEBAYES=/opt/freebayes/bin/freebayes MARK.sh /data/fastqs
```

All settings are listed in [Settings](Settings.md), and by `MARK.sh --help`, `MARK-I.sh --help` and
`MARKLaunch.py --help`.

## Using other reference files

By default, each script uses the reference, region, primer, insert and adapter files in its own folder, so it can be
started from anywhere. To use other files:

```bash
ref=/path/ref.fasta regions_bed=/path/regions.bed ADAPTER_FILE=/path/adapters.txt MARK.sh input_folder/
MARKLaunch.py --postprocess RUN_FOLDER --linear-ref /path/linear.fasta --rcrs /path/rCRS.fasta
```
