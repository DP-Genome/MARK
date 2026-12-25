#!/bin/bash
# Downsampled caller runs in parallel: 3 workers for the Docker callers and 3 for the local ones, each on its own third of
# the depth/seed folders (so no two workers write the same library). Finished outputs are skipped.
C=/path/to/caller_comparison
for k in 0 1 2; do
  ( awk -v k=$k '$1==k {print $2}' $C/input_tables/ds_parts.txt | while read d; do
      $C/scripts/run_callers.sh $C/bams/ds/$d $C/calls/ds/$d deepvariant clair3 clair3_v2; done ) > $C/logs/ds_docker_w$k.log 2>&1 &
  ( awk -v k=$k '$1==k {print $2}' $C/input_tables/ds_parts.txt | while read d; do
      $C/scripts/run_callers.sh $C/bams/ds/$d $C/calls/ds/$d freebayes bcftools gatk_hc mutect2 mutserve lofreq; done ) > $C/logs/ds_local_w$k.log 2>&1 &
done
wait; echo ALL DONE
