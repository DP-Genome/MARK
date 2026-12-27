# MARK: Mitochondrial Amplicon Resolving Kit

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="images/mark_logo_dark.png">
  <img alt="MARK: Mitochondrial Amplicon Resolving Kit" src="mark_logo.png" width="560">
</picture>

[![Bioconda](https://img.shields.io/conda/vn/bioconda/mark_pipeline.svg?label=bioconda)](https://bioconda.github.io/recipes/mark_pipeline/README.html)

**MARK** calls variants in the mitochondrial DNA (mtDNA) control region from amplicon sequencing data. It is built for
overlapping amplicons, such as those of the **Promega PowerSeq™ CRM Nested System**, and works with both **Oxford Nanopore**
and **Illumina** data. It can be run from a dashboard or from the command line.

![MARK Launch Dashboard](images/Screenshot_MARK_Dashboard.png)

## Features

- **Two platforms:** `MARK.sh` for nanopore reads and `MARK-I.sh` for Illumina read pairs.
- **Exact amplicon trimming:** keeps only reads that are one whole PCR product, and removes the primer bases.
- **Variant calling:** freebayes by default, bcftools, or both compared side by side.
- **Heteroplasmy report:** lists minor alleles at 5% of the reads or more.
- **Mixture check:** warns when a library may contain a second person's DNA.
- **Forensic reports:** variants in rCRS positions and forensic notation, with difficult regions marked for review.

## Installation

For Linux and macOS:

```bash
conda create -n mark_env -c conda-forge -c bioconda mark_pipeline -y
conda create -n mark_fb  -c conda-forge -c bioconda freebayes=1.3.10 -y
```

Both commands are needed. The second installs freebayes, the variant caller, in its own environment, and MARK finds it by
itself.

For **Windows**, the GitHub source or older versions, see [Installation](docs/Installation.md).

## Quick start

**Dashboard**

```bash
conda activate mark_env
MARKLaunch.py
```

Select the pipeline script and your FASTQ folder, then click the **AUTO** button to run every step.

**Command line,** with the nanopore test file:

```bash
conda activate mark_env
curl -LO https://raw.githubusercontent.com/DP-Genome/MARK/v1.7.5/Test_M.fastq
RUN_NAME=test_run MARK.sh Test_M.fastq           # 1. run the pipeline
MARKLaunch.py --postprocess test_run             # 2. collect the final results
```

For Illumina data, use `MARK-I.sh` with a folder of read pairs. See [Usage](docs/Usage.md) for more examples, and
[Settings](docs/Settings.md) for every option.

## Results

The final results are in `Final_Pipeline_Results/` inside the output folder. Start with:

| File | Contents |
|---|---|
| `WARNINGS.txt` | Libraries or amplicons that need care. Read this first |
| `sample_reports/` | One report per library: calls, depth, heteroplasmy and items for review |
| `corrected_vcfs/` | The calls as VCF files, in rCRS positions |
| `cleaned_bams/` | The final alignments |

See [Outputs](docs/Outputs.md) for every file.

## How it works

1. **Filter:** removes low-quality reads. Overlong nanopore reads are also removed, and each Illumina read pair is merged
   into one sequence.
2. **Trim:** keeps only reads with both primers of the same amplicon and the expected length.
3. **Align:** maps the reads to a linearized mtDNA reference, with minimap2 (nanopore) or bwa-mem2 (Illumina).
4. **Clip:** removes the primer bases, so that only the sample's own sequence is used.
5. **Call:** calls variants, filters them by depth and quality, and marks homopolymer regions and excluded sites
   (rCRS 310, 16182 and 16183).
6. **Report:** converts positions to the rCRS and writes the reports and warnings.

## Documentation

- [Installation](docs/Installation.md)
- [Usage](docs/Usage.md)
- [Settings](docs/Settings.md)
- [Outputs](docs/Outputs.md)
- [Further guidance](docs/Further_Guidance.md): the dashboard and the extra tools in detail
- [Benchmark](benchmark/README.md): the scripts and results behind the MARK paper
- [Changelog](CHANGELOG.md)

## Citation

If you use MARK, please cite this repository:

Omar, Ahmed K A. MARK: Mitochondrial Amplicon Resolving Kit. GitHub repository. https://github.com/DP-Genome/MARK

## Licence

MARK is released under the [MIT licence](LICENSE).
