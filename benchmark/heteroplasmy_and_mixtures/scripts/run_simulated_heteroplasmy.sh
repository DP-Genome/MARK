#!/usr/bin/env bash
# Runs MARK (launcher auto cycle, default settings) on the simulated heteroplasmies of make_simulated_heteroplasmy.py,
# at HET_MIN_AF 0.05 (default), 0.02 and 0.10. Keeps VCFs, TSVs, logs and final alignments in
# runs_simulated_heteroplasmy/<setting>/<platform>/. Run it in the environment where MARK is installed.
B="$(cd "$(dirname "$0")/.." && pwd)"; W=${WORK:-/path/to/work_folder}; mkdir -p "$B/logs"
for P in ONT ILMN; do
  script=MARK.sh; [ $P = ILMN ] && script=MARK-I.sh
  in="$W/simulated_heteroplasmy/$P"
  if [ ! -f "$in.done" ]; then
    mkdir -p "$in" "$B/design/$P"
    python3 "$B/scripts/make_simulated_heteroplasmy.py" $P "$in" 2800M DNA007 NISTB NISTC > "$B/logs/make.$P.log" 2>&1 || { echo "make failed $P"; exit 1; }
    rm -rf "$in/_tmp"; mv "$in"/*.design.tsv "$B/design/$P/"; touch "$in.done"
  fi
  for H in 0.05 0.02 0.10; do
    TAG=het${H#0.}; dest="$B/runs_simulated_heteroplasmy/$TAG/$P"; out="$W/out_simulated_heteroplasmy/$TAG/$P"
    [ -f "$dest/run_summary.txt" ] && continue
    mkdir -p "$out" "$dest"
    HET_MIN_AF=$H python3 "$B/scripts/launcher_auto.py" $script "$in" "$out" run > "$B/logs/$TAG.$P.log" 2>&1
    grep -q "Auto Cycle Failed" "$B/logs/$TAG.$P.log" && { echo "$P $TAG FAILED (see logs)"; continue; }
    echo "$P $TAG done"
    r="$out/run"
    for d in "$r"/*/; do n=$(basename "$d"); case $n in Final_Pipeline_Results|primer_files|sorted_bams|vcfs) continue;; esac
      mkdir -p "$dest/$n"; cp "$d"/*.vcf "$d"/*.tsv "$d"/*.log "$d"/*_trimmed_sorted.bam* "$dest/$n/" 2>/dev/null; done
    cp "$r/run_summary.txt" "$dest/"
  done
done
