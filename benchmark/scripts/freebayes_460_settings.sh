#!/bin/bash
# Which freebayes setting decides 460C in the three DNA 007 Illumina libraries? One setting changed at a time, from default to MARK's.
# usage: freebayes_460_settings.sh <library> <name> <extra freebayes options...>
C=/path/to/caller_comparison
O=/path/to/caller_comparison/freebayes_default/settings
export PATH=$(sed -n 's/^E=//p' $C/scripts/run_callers.sh)/bin:$PATH; FB=$(sed -n 's/^FB=//p' $C/scripts/run_callers.sh); REF=$C/ref/linearized_mtdna.fasta
mkdir -p "$O"; l=$1; n=$2; shift 2
"$FB" -f $REF -p 1 -r NC_012920.1_linearized:8700-8790 "$@" $C/bams/full/$l.bam 2>/dev/null > $O/$l.$n.vcf
r=$(bcftools norm -m -any --atomize -f $REF -Ou $O/$l.$n.vcf 2>/dev/null | bcftools norm -m -any -Ou 2>/dev/null | bcftools view -i 'GT="alt" && ALT="C" && REF="T" && POS=8745' -H 2>/dev/null | cut -f6 | sort -gr | head -1)
echo -e "$l\t$n\t${r:-no call}"
