# Installation

[Back to the README](../README.md)

MARK runs on **Linux** and **macOS** (Intel and Apple Silicon). Its sequencing tools are not built for Windows, so on
**Windows** it runs inside WSL (see [below](#windows-through-wsl)).

## Install with conda

```bash
conda create -n mark_env -c conda-forge -c bioconda mark_pipeline -y
conda create -n mark_fb  -c conda-forge -c bioconda freebayes=1.3.10 -y
```

**Both commands are needed:**

- The first installs MARK from [Bioconda](https://bioconda.github.io/recipes/mark_pipeline/README.html). Install it while
  creating the environment, as shown. Adding it to an existing environment can make conda pick an old version.
- The second installs freebayes, MARK's variant caller, in its own environment named `mark_fb`. Its builds need older
  libraries (htslib and libdeflate) than MARK's other tools, so they cannot share one environment.

MARK finds `mark_fb` by itself. It uses `freebayes` from your `PATH` first, if it is there. You can also point to another
copy with `FREEBAYES=/path/to/freebayes`.

If freebayes is missing, MARK stops at the start of a run and prints the command above. With `VARIANT_CALLER=bcftools`,
freebayes is not needed for the calls, but the heteroplasmy report is skipped without it.

The same package is also on the author's Anaconda channel (`-c akmartian`), which can be added in front of the other two
channels.

## Check the installation

```bash
conda activate mark_env
MARK.sh --help
MARK-I.sh --help
MARKLaunch.py            # opens the dashboard, on systems with a graphical interface
```

The first line of `MARK.sh --help` shows the version.

## Windows (through WSL)

1. Open **PowerShell as administrator**, run the command below, restart the computer, then open **Ubuntu** from the
   Start menu and choose a user name and password:
   ```powershell
   wsl --install
   ```
2. In the Ubuntu window, install conda (Miniforge):
   ```bash
   wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
   bash Miniforge3-Linux-x86_64.sh -b
   ~/miniforge3/bin/conda init bash && exec bash
   ```
3. Run the two commands of the installation above, then `conda activate mark_env`.

On Windows 11 the launcher (`MARKLaunch.py`) opens as a normal window. On Windows 10, use `MARK.sh` and `MARK-I.sh`
from the command line. Windows drives are under `/mnt/c/`, `/mnt/d/` and so on. Runs are faster with the FASTQ files
copied into the Ubuntu home folder (`~`).

## From the GitHub source

```bash
conda create -n mark_env -c conda-forge -c bioconda python=3.10 tk biopython pandas "numpy<2.0" matplotlib pysam pillow "fastp>=1.3.7" "fastplong>=0.7.1" "minimap2>=2.31" "bwa-mem2>=2.3" "bcftools>=1.24" "cutadapt>=5.2" "fastqc>=0.12.1" "samtools>=1.24" -y
conda create -n mark_fb -c conda-forge -c bioconda freebayes=1.3.10 -y
conda activate mark_env
git clone https://github.com/DP-Genome/MARK.git
cd MARK
python3 MARKLaunch.py
```

## Older versions

Bioconda has MARK from v1.7.3. On the `akmartian` Anaconda channel, the main label holds the current releases only.
Earlier versions, which no longer install cleanly with current tool versions, are kept under the `archive` label, for
example:

```bash
conda create -n mark_old -c akmartian/label/archive -c conda-forge -c bioconda python=3.10 "mark_pipeline==1.7"
```
