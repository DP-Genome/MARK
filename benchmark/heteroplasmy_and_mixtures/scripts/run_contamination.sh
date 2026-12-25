#!/usr/bin/env bash
# Runs MARK (launcher auto cycle, default settings) on the read mixtures of make_contamination_mixtures.py, in batches of
# 8 libraries. Keeps VCFs, TSVs, logs and final alignments in runs_contamination/<platform>/<batch>/.
# Run it in the environment where MARK is installed. Needs bash 4 or newer.
# usage: run_contamination.sh <ILMN|ONT>
B="$(cd "$(dirname "$0")/.." && pwd)"; W=${WORK:-/path/to/work_folder}; P=$1; mkdir -p "$B/logs"
script=MARK.sh; [ $P = ILMN ] && script=MARK-I.sh
mapfile -t NAMES < <(python3 "$B/scripts/make_contamination_mixtures.py" $P x)
k=0
for ((i=0; i<${#NAMES[@]}; i+=8)); do
    k=$((k+1)); batch=$(printf "batch%02d" $k); dest="$B/runs_contamination/$P/$batch"
    [ -f "$dest/run_summary.txt" ] && continue
    in="$W/contamination/$P/$batch"; out="$W/out_contamination/$P"; mkdir -p "$in" "$out" "$dest"
    python3 "$B/scripts/make_contamination_mixtures.py" $P "$in" "${NAMES[@]:i:8}" > "$B/logs/$P.$batch.mix.log" 2>&1 || { echo "mix failed"; exit 1; }
    python3 "$B/scripts/launcher_auto.py" $script "$in" "$out" "$batch" > "$B/logs/$P.$batch.log" 2>&1
    grep -q "Auto Cycle Failed" "$B/logs/$P.$batch.log" && { echo "$P $batch FAILED (see logs)"; continue; }
    echo "$P $batch done"
    r="$out/$batch"
    for d in "$r"/*/; do n=$(basename "$d"); case $n in Final_Pipeline_Results|primer_files|sorted_bams|vcfs) continue;; esac
      mkdir -p "$dest/$n"; cp "$d"/*.vcf "$d"/*.tsv "$d"/*.log "$d"/*_trimmed_sorted.bam* "$dest/$n/" 2>/dev/null; done
    cp "$r/run_summary.txt" "$dest/"
done
