#!/bin/bash
# Indel calls for the caller comparison: rerun the two callers whose comparison runs gave no
# indels, with indel calling on. Same 18 final alignments (MARK, primers hard-clipped) and panel region as the caller
# comparison (bams/full).
#   bcftools 1.24: as in the comparison (mpileup + call, haploid, no depth cap) plus -L 1000000: by default mpileup
#                  skips indel calling where the mean depth is above 250 (-L 250), i.e. in every amplicon here.
#   LoFreq 2.1.5:  as in the comparison (default filter without the strand-bias test, at most 20,000 reads per
#                  position) plus --call-indels, after `lofreq indelqual` (--dindel on Illumina; --uniform 20 on
#                  nanopore, where the Dindel model does not apply).
# The other callers already report indels (freebayes, GATK HaplotypeCaller, Mutect2, DeepVariant: their comparison
# VCFs; Clair3 v2: merge_output.vcf.gz, whose scored copy kept SNVs only). Mutserve does not call indels.
set -u
C=/path/to/caller_comparison
O="$(cd "$(dirname "$0")/.." && pwd)/calls"
E=/path/to/conda/envs/mark_callers; M=/path/to/conda/envs/mark_mtcallers
REF=$C/ref/linearized_mtdna.fasta; REG=NC_012920.1_linearized:7700-8900
export PATH=$E/bin:$PATH
for bam in $C/bams/full/*.bam; do
  lib=$(basename "$bam" .bam); case "$lib" in *_S[0-9]*) plat=illumina ;; *) plat=ont ;; esac
  mkdir -p $O/bcftools $O/lofreq
  v=$O/bcftools/$lib.vcf.gz
  [ -s $v ] || { bcftools mpileup -d 1000000 -L 1000000 -a AD,DP -f $REF -r $REG "$bam" \
      | bcftools call -m -v --ploidy 1 -Ou | bcftools norm -m -any -f $REF -Oz -o $v; } > $O/bcftools/$lib.log 2>&1
  v=$O/lofreq/$lib.vcf.gz; t=$O/lofreq/$lib.iq.bam
  if [ ! -s $v ]; then
    # One position at a time, as in ../../scripts/lofreq_per_position.sh. In a single run, the read limit makes LoFreq
    # lose the reads of later amplicons in deep libraries, and it then misses insertions and deletions there.
    export L=$M/bin/lofreq REF CTG=NC_012920.1_linearized BAMQ=$t TMPD=$O/lofreq/tmp_$lib; mkdir -p $TMPD
    { if [ $plat = illumina ]; then $L indelqual --dindel -f $REF -o $t "$bam"
      else $L indelqual --uniform 20 -o $t "$bam"; fi
      $M/bin/samtools index $t 2>/dev/null || samtools index $t
      seq 7700 8900 | xargs -P 8 -n 1 sh -c '"$L" call --call-indels --no-default-filter --max-depth 20000 -f "$REF" -r "$CTG:$1-$1" -o "$TMPD/$1.vcf" "$BAMQ" > "$TMPD/$1.log" 2>&1' _
      nt=$(cat $TMPD/*.log | grep -o "substitution tests performed: [0-9]*" | awk '{s+=$NF} END{print s+0}')
      q=$(python3 -c "import math; print(int(-10*math.log10(0.01/max($nt,1))))")
      { grep "^##" $TMPD/7700.vcf | grep -v "^##contig"; echo "##contig=<ID=$CTG,length=16569>"; grep "^#CHROM" $TMPD/7700.vcf
        for p in $(seq 7700 8900); do grep -v "^#" $TMPD/$p.vcf; done; } > $O/lofreq/$lib.nofilter.vcf
      $L filter -i $O/lofreq/$lib.nofilter.vcf -o $O/lofreq/$lib.raw.vcf --snvqual-thresh $q \
        --indelqual-thresh 20 --sb-thresh 2147483647
      bcftools view -f PASS $O/lofreq/$lib.raw.vcf -Ou | bcftools norm -m -any -f $REF -Oz -o $v; } >> $O/lofreq/$lib.log 2>&1
    rm -rf $t $t.bai $TMPD
  fi
  echo "$lib bcftools $(zcat < $O/bcftools/$lib.vcf.gz | grep -vc '^#') lofreq $( [ -s $v ] && zcat < $v | grep -vc '^#' || echo FAILED)"
done
