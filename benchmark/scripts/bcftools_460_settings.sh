#!/bin/bash
C=/path/to/caller_comparison; BT=bcftools; REF=$C/ref/linearized_mtdna.fasta
reg=NC_012920.1_linearized:7700-8900
run() { printf "%-34s" "$1"
  for l in DNA007-R1_S3 DNA007-R2_S5 DNA007-R3_S4; do
    r=$($BT mpileup $2 -a AD -f $REF -r $reg $C/bams/full/$l.bam 2>/dev/null | $BT call $3 2>/dev/null | awk '!/^#/ && $2==8745 {n=split($9,k,":"); split($10,f,":"); for(i=1;i<=n;i++){if(k[i]=="GT")g=f[i]; if(k[i]=="AD")a=f[i]}; printf "%s %s Q%.0f AD%s", ($5=="."?"ref":$5), g, $6, a}')
    printf "| %-24s" "${r:-no record}"; done; echo; }
echo "setting (haploid unless stated)   | R1                      | R2                      | R3"
run "default (-d 250)"                 "-d 250"                 "-m --ploidy 1"
run "no depth cap"                     "-d 1000000"             "-m --ploidy 1"
run "no BAQ (-B)"                      "-d 1000000 -B"          "-m --ploidy 1"
run "extended BAQ (-E)"                "-d 1000000 -E"          "-m --ploidy 1"
run "no indel calling (-I)"            "-d 1000000 -I"          "-m --ploidy 1"
run "-B -I"                            "-d 1000000 -B -I"       "-m --ploidy 1"
run "min base quality 30 (-Q 30)"      "-d 1000000 -Q 30"       "-m --ploidy 1"
run "Illumina preset (-X illumina)"    "-d 1000000 -X illumina" "-m --ploidy 1"
run "mutation prior -P 0.1"            "-d 1000000"             "-m --ploidy 1 -P 0.1"
run "-B -I -P 0.1"                     "-d 1000000 -B -I"       "-m --ploidy 1 -P 0.1"
run "consensus caller (-c)"            "-d 1000000"             "-c --ploidy 1"
run "consensus caller, -B -I"          "-d 1000000 -B -I"       "-c --ploidy 1"
run "diploid (bcftools default)"       "-d 1000000"             "-m"
run "diploid, -B -I"                   "-d 1000000 -B -I"       "-m"
