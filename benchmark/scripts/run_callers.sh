#!/bin/bash
# Run each variant caller on every prepared BAM of a folder, with no depth filter of our own.
# usage: run_callers.sh <bam folder> <output folder> [callers...]   (default: all)
# callers: freebayes bcftools gatk_hc mutect2 deepvariant clair3 clair3_v2 mutserve lofreq
# Every caller sees the same MARK final alignment (primers clipped) over the panel, rCRS 16,0xx-620 on the offset
# reference (linear 7700-8900). Haploid wherever the caller has a haploid mode. Depth caps that would subsample the
# amplicon data are switched off.
set -u
C=/path/to/caller_comparison
E=/path/to/conda/envs/mark_callers
FB=/path/to/conda/envs/mark_fb/bin/freebayes
REF=$C/ref/linearized_mtdna.fasta
CTG=NC_012920.1_linearized; REG=$CTG:7700-8900
export PATH=$E/lib/jvm/bin:$E/bin:$PATH JAVA_HOME=$E/lib/jvm
BAMS=$1; OUT=$2; shift 2
CALLERS=${*:-freebayes bcftools gatk_hc mutect2 deepvariant clair3}
rel() { echo "${1#$C/}"; }                    # path inside the folder, as mounted in the containers (/data)
for bam in "$BAMS"/*.bam; do
  lib=$(basename "$bam" .bam)
  case "$lib" in *_S[0-9]*) plat=illumina ;; *) plat=ont ;; esac
  for c in $CALLERS; do
    o=$OUT/$c; mkdir -p "$o"; v=$o/$lib.vcf.gz
    [ -s "$v" ] && continue
    log=$o/$lib.log
    case $c in
      freebayes)   # as in MARK, without the bcftools filters that follow it
        { $FB -f $REF -p 1 -E -1 --min-mapping-quality 20 --min-base-quality 20 -r $REG "$bam" \
          | bcftools norm -m -any --atomize -f $REF -Ou | bcftools norm -m -any -Ou \
          | bcftools view -i 'GT="alt" && ALT!="*"' -Ou | bcftools sort -Oz -o "$v"; } > "$log" 2>&1 ;;
      bcftools)    # bcftools 1.24 mpileup + call, haploid, no depth cap
        { bcftools mpileup -d 1000000 -a AD,DP -f $REF -r $REG "$bam" \
          | bcftools call -m -v --ploidy 1 -Ou | bcftools norm -m -any -f $REF -Oz -o "$v"; } > "$log" 2>&1 ;;
      gatk_hc)     # GATK HaplotypeCaller, haploid, GATK defaults (50 reads per start position; a larger cap broke its local assembly on these data)
        gatk HaplotypeCaller -R $REF -I "$bam" -L $REG -ploidy 1 \
          -O "$o/$lib.raw.vcf.gz" > "$log" 2>&1 \
          && bcftools norm -m -any -f $REF "$o/$lib.raw.vcf.gz" -Oz -o "$v" >> "$log" 2>&1 ;;
      mutect2)     # GATK Mutect2 mitochondria mode (GATK's mtDNA method) + FilterMutectCalls, GATK defaults (50 reads per start position; a larger cap broke its local assembly on these data)
        gatk Mutect2 -R $REF -I "$bam" -L $REG --mitochondria-mode \
          -O "$o/$lib.unfiltered.vcf.gz" > "$log" 2>&1 \
          && gatk FilterMutectCalls -R $REF -V "$o/$lib.unfiltered.vcf.gz" --mitochondria-mode \
             -O "$o/$lib.filtered.vcf.gz" >> "$log" 2>&1 \
          && bcftools norm -m -any -f $REF "$o/$lib.filtered.vcf.gz" -Oz -o "$v" >> "$log" 2>&1 ;;
      deepvariant) # DeepVariant 1.9.0: ONT_R104 model for nanopore, WGS model for Illumina; haploid contig
        m=$([ $plat = ont ] && echo ONT_R104 || echo WGS)
        docker run --rm --platform linux/amd64 -v "$C":/data google/deepvariant:1.9.0 /opt/deepvariant/bin/run_deepvariant \
          --model_type=$m --ref=/data/$(rel $REF) --reads=/data/$(rel "$bam") --regions=$REG --num_shards=4 \
          --haploid_contigs=$CTG --output_vcf=/data/$(rel "$o")/$lib.raw.vcf.gz \
          --intermediate_results_dir=/data/$(rel "$o")/tmp_$lib > "$log" 2>&1 \
          && bcftools norm -m -any -f $REF "$o/$lib.raw.vcf.gz" -Oz -o "$v" >> "$log" 2>&1; rm -rf "$o/tmp_$lib" ;;
      clair3)      # Clair3 v1.1.2: R10.4.1 SUP model for nanopore, Illumina model for Illumina; haploid precise mode
        m=$([ $plat = ont ] && echo r1041_e82_400bps_sup_v500 || echo ilmn); p=$([ $plat = ont ] && echo ont || echo ilmn)
        docker run --rm --platform linux/amd64 -v "$C":/data hkubal/clair3:v1.1.2 /opt/bin/run_clair3.sh \
          --bam_fn=/data/$(rel "$bam") --ref_fn=/data/$(rel $REF) --threads=4 --platform=$p --model_path=/opt/models/$m \
          --output=/data/$(rel "$o")/out_$lib --ctg_name=$CTG --include_all_ctgs --haploid_precise --no_phasing_for_fa \
          > "$log" 2>&1 \
          && { [ -s "$o/out_$lib/merge_output.vcf.gz.tbi" ] || bcftools index -f -t "$o/out_$lib/merge_output.vcf.gz" >> "$log" 2>&1; } \
          && bcftools view -r $REG "$o/out_$lib/merge_output.vcf.gz" -Ou 2>>"$log" | bcftools norm -m -any -f $REF -Oz -o "$v" >> "$log" 2>&1 ;;
      clair3_v2)   # Clair3 v2.0.4 (PyTorch): R10.4.1 SUP v5.2 model for nanopore (our basecaller), Illumina model for Illumina
        m=$([ $plat = ont ] && echo r1041_e82_400bps_sup_v520 || echo ilmn); p=$([ $plat = ont ] && echo ont || echo ilmn)
        docker run --rm --platform linux/amd64 -v "$C":/data hkubal/clair3:v2.0.4 /opt/bin/run_clair3.sh \
          --bam_fn=/data/$(rel "$bam") --ref_fn=/data/$(rel $REF) --threads=4 --platform=$p --model_path=/opt/models/$m \
          --output=/data/$(rel "$o")/out_$lib --ctg_name=$CTG --include_all_ctgs --haploid_precise --no_phasing_for_fa \
          > "$log" 2>&1 \
          && { [ -s "$o/out_$lib/merge_output.vcf.gz.tbi" ] || bcftools index -f -t "$o/out_$lib/merge_output.vcf.gz" >> "$log" 2>&1; } \
          && bcftools view -r $REG "$o/out_$lib/merge_output.vcf.gz" -Ou 2>>"$log" | bcftools norm -m -any -f $REF -Oz -o "$v" >> "$log" 2>&1 ;;
      mutserve)    # Mutserve 2.0.3 (mtDNA caller, Innsbruck): homoplasmies and heteroplasmies; --no-freq because its population
                   # frequency table is in rCRS positions and these alignments are on the offset reference
        M=/path/to/conda/envs/mark_mtcallers
        PATH=$M/bin:$PATH mutserve call --reference $REF --contig-name $CTG --no-freq --threads 4 \
          --output "$o/$lib.raw.vcf" "$bam" > "$log" 2>&1 \
          && bcftools view "$o/$lib.raw.vcf" -Ou 2>>"$log" | bcftools norm -m -any -f $REF -Oz -o "$v" >> "$log" 2>&1 ;;
      lofreq)      # Used for the downsampled libraries. For full depth use lofreq_per_position.sh, because in a single run the read limit
                   # makes LoFreq lose the reads of later amplicons in deep libraries.
                   # LoFreq 2.1.5 (Illumina quality-aware low-frequency caller), at most 20,000 reads per position (its model is very
                   # slow at 100,000+). LoFreq's default filter (Bonferroni SNV quality threshold, indel quality 20, coverage >= 10)
                   # WITHOUT its strand-bias test: cutadapt turns every MARK read to the primer orientation, so all reads in the
                   # final BAM are on one strand and the test fails every site with no reference reads (SB = maximum)
        M=/path/to/conda/envs/mark_mtcallers
        $M/bin/lofreq call-parallel --pp-threads 4 --no-default-filter --max-depth 20000 -f $REF -l $C/ref/panel_region.bed \
          -o "$o/$lib.nofilter.vcf" "$bam" > "$log" 2>&1 \
          && nt=$(grep -o "substitution tests performed: [0-9]*" "$log" | awk '{s+=$NF} END{print s+0}') \
          && q=$(python3 -c "import math; print(int(-10*math.log10(0.01/max($nt,1))))") \
          && $M/bin/lofreq filter -i "$o/$lib.nofilter.vcf" -o "$o/$lib.raw.vcf" --snvqual-thresh $q --indelqual-thresh 20 \
             --sb-thresh 2147483647 >> "$log" 2>&1 \
          && bcftools view -f PASS "$o/$lib.raw.vcf" -Ou 2>>"$log" | bcftools norm -m -any -f $REF -Oz -o "$v" >> "$log" 2>&1 ;;
    esac
    [ -s "$v" ] && echo "$c $lib ok" || echo "$c $lib FAILED (see $log)"
  done
done
