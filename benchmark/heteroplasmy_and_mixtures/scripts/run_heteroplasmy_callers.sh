#!/bin/bash
# Heteroplasmy callers on MARK final alignments, minimum allele fraction 0.05 (5%).
# usage: run_heteroplasmy_callers.sh <output folder> <caller> <bam> [<bam> ...]
# callers:
#   mutserve     Mutserve 2.0.3 (mtDNA caller), --level 0.05, strand-bias filter off (every read in a MARK final
#                alignment is on one strand: cutadapt turns each read to its primer orientation)
#   mutserve_sb  the same with Mutserve's default strand-bias filter, to show its effect on these alignments
#   lofreq       LoFreq 2.1.5, default filter without the strand-bias test (as in the caller comparison)
#   mutect2      GATK 4.6.2 Mutect2 mitochondria mode + FilterMutectCalls (GATK defaults)
#   mark         freebayes 1.3.10 in pooled-continuous mode with alleles split by MARK_het_decompose.py, as in MARK: allele frequencies, not genotypes,
#                --min-alternate-fraction 0.05, base and mapping quality 20 as in MARK
# The 0.05 floor is applied by the caller where it has one (Mutserve, freebayes) and in scoring for all.
set -u
CC=/path/to/caller_comparison
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"   # the MARK repository
REF=$CC/ref/linearized_mtdna.fasta; CTG=NC_012920.1_linearized; REG=$CTG:7700-8900
M=/path/to/conda/envs/mark_mtcallers; E=/path/to/conda/envs/mark_callers
FB=/path/to/conda/envs/mark_fb/bin/freebayes
OUT=$1; c=$2; shift 2
o=$OUT/$c; mkdir -p "$o"
for bam in "$@"; do
  lib=$(basename "$bam" .bam); v=$o/$lib.vcf.gz; log=$o/$lib.log
  [ -s "$v" ] && continue
  case $c in
    mutserve|mutserve_sb)
      sb=$([ $c = mutserve ] && echo "--strand-bias 1000000" || echo "")
      PATH=$M/lib/jvm/bin:$M/bin:$PATH JAVA_HOME=$M/lib/jvm mutserve call --reference $REF --contig-name $CTG --no-freq \
        --level 0.05 $sb --threads 4 --output "$o/$lib.raw.vcf" "$bam" > "$log" 2>&1 \
        && bcftools norm -m -any -f $REF "$o/$lib.raw.vcf" -Oz -o "$v" >> "$log" 2>&1 ;;
    lofreq)
      $M/bin/lofreq call-parallel --pp-threads 4 --no-default-filter --max-depth 1000000 -f $REF -l $CC/ref/panel_region.bed \
        -o "$o/$lib.nofilter.vcf" "$bam" > "$log" 2>&1 \
        && nt=$(grep -o "substitution tests performed: [0-9]*" "$log" | awk '{s+=$NF} END{print s+0}') \
        && q=$(python3 -c "import math; print(int(-10*math.log10(0.01/max($nt,1))))") \
        && $M/bin/lofreq filter -i "$o/$lib.nofilter.vcf" -o "$o/$lib.raw.vcf" --snvqual-thresh $q --indelqual-thresh 20 \
           --sb-thresh 2147483647 >> "$log" 2>&1 \
        && bcftools view -f PASS "$o/$lib.raw.vcf" -Ou 2>>"$log" | bcftools norm -m -any -f $REF -Oz -o "$v" >> "$log" 2>&1 ;;
    mutect2)
      PATH=$E/lib/jvm/bin:$E/bin:$PATH JAVA_HOME=$E/lib/jvm gatk Mutect2 -R $REF -I "$bam" -L $REG --mitochondria-mode \
        -O "$o/$lib.unfiltered.vcf.gz" > "$log" 2>&1 \
        && PATH=$E/lib/jvm/bin:$E/bin:$PATH JAVA_HOME=$E/lib/jvm gatk FilterMutectCalls -R $REF \
           -V "$o/$lib.unfiltered.vcf.gz" --mitochondria-mode -O "$o/$lib.filtered.vcf.gz" >> "$log" 2>&1 \
        && bcftools norm -m -any -f $REF "$o/$lib.filtered.vcf.gz" -Oz -o "$v" >> "$log" 2>&1 ;;
    mark)
      { $FB -f $REF --pooled-continuous --min-alternate-fraction 0.05 --min-alternate-count 2 -E -1 \
          --min-mapping-quality 20 --min-base-quality 20 -r $REG "$bam" \
        | python3 "$REPO/MARK_het_decompose.py" \
        | bcftools norm -m -any -f $REF -Oz -o "$v"; } > "$log" 2>&1 ;;
  esac
  [ -s "$v" ] && echo "$c $lib ok" || echo "$c $lib FAILED (see $log)"
done
