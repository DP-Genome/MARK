#!/bin/bash
# LoFreq 2.1.5 one position at a time, for the full-depth libraries.
# usage: lofreq_per_position.sh <bam> <output folder>
# Why: with --max-depth, htslib's pileup stops adding reads once a position reaches the cap, so in one walk along the
# panel the reads of the next amplicon (which start further on) are never loaded and later amplicons lose all their
# reads (152C, 263G, 477C went missing). Calling each position on its own applies the cap to that position only.
# Then LoFreq's default filter is applied as in run_callers.sh: Bonferroni SNV quality threshold over all the tests,
# indel quality 20, coverage >= 10, no strand-bias test (MARK reads are all on one strand).
set -u
C=/path/to/caller_comparison
L=/path/to/conda/envs/mark_mtcallers/bin/lofreq; BT=bcftools
REF=$C/ref/linearized_mtdna.fasta; CTG=NC_012920.1_linearized
bam=$1; o=$2; lib=$(basename "$bam" .bam); tmp=$o/tmp_$lib; mkdir -p "$tmp"
export L REF CTG bam tmp          # macOS xargs -I allows only 255 characters of command, so the position is passed as $1
seq 7700 8900 | xargs -P 8 -n 1 sh -c '"$L" call --no-default-filter --max-depth 20000 -f "$REF" -r "$CTG:$1-$1" -o "$tmp/$1.vcf" "$bam" > "$tmp/$1.log" 2>&1' _
nt=$(cat "$tmp"/*.log | grep -o "substitution tests performed: [0-9]*" | awk '{s+=$NF} END{print s+0}')
q=$(python3 -c "import math; print(int(-10*math.log10(0.01/max($nt,1))))")
{ grep "^##" "$tmp/7700.vcf" | grep -v "^##contig"; echo "##contig=<ID=$CTG,length=16569>"; grep "^#CHROM" "$tmp/7700.vcf"
  for p in $(seq 7700 8900); do grep -v "^#" "$tmp/$p.vcf"; done; } > "$o/$lib.nofilter.vcf"
$L filter -i "$o/$lib.nofilter.vcf" -o "$o/$lib.raw.vcf" --snvqual-thresh $q --indelqual-thresh 20 --sb-thresh 2147483647 > "$o/$lib.log" 2>&1
echo "LoFreq per position: $nt substitution tests, SNV quality threshold $q" >> "$o/$lib.log"
$BT view -f PASS "$o/$lib.raw.vcf" -Ou 2>>"$o/$lib.log" | $BT norm -m -any -f $REF -Oz -o "$o/$lib.vcf.gz" 2>>"$o/$lib.log"
rm -rf "$tmp"; echo "lofreq $lib ok (tests $nt, threshold $q)"
