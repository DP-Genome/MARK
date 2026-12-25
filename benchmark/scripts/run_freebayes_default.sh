#!/bin/bash
# freebayes with its default settings (haploid, -p 1, everything else at default) on MARK's final alignments, 6 Illumina and
# 18 nanopore libraries. Record splitting as in run_callers.sh. usage: run_freebayes_default.sh <bam> [extra freebayes options, e.g. -E -1]
C=/path/to/caller_comparison
O=/path/to/caller_comparison/freebayes_default/calls; b=$1; shift
[ $# -gt 0 ] && O=${O}_$(echo "$*" | tr -d ' ')          # e.g. calls_E-1
export PATH=$(sed -n 's/^E=//p' $C/scripts/run_callers.sh)/bin:$PATH
FB=$(sed -n 's/^FB=//p' $C/scripts/run_callers.sh); REF=$C/ref/linearized_mtdna.fasta; set -o pipefail
mkdir -p "$O"; l=$(basename "$b" .bam); s=$(date +%s)
{ "$FB" -f $REF -p 1 -r NC_012920.1_linearized:7700-8900 "$@" "$b" | bcftools norm -m -any --atomize -f $REF -Ou | bcftools norm -m -any -Ou \
  | bcftools view -i 'GT="alt" && ALT!="*"' -Ou | bcftools sort -Oz -o $O/$l.tmp; } > $O/$l.log 2>&1 && mv $O/$l.tmp $O/$l.vcf.gz && echo "$l ok $(( $(date +%s)-s ))s" || echo "$l FAILED"
