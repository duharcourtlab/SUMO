#!/bin/bash

#SBATCH --ntasks=8                      # number of MPI processes
#SBATCH --mem-per-cpu=8G               # memory; default unit is megabytes
#SBATCH --mail-user=gaelle.alleon@ijm.fr 
#SBATCH --mail-type=ALL

#Gaelle Alleon October 2026

THREADS=15

INPUT_DIR=/XXXXX
OUTPUT_DIR=/XXXXX
BED=/XXXXX/ptetraurelia_51_EZL1_SmartDeNovo_v1.0.windows500.bed

for BAM in "$INPUT_DIR"/*.BOWTIE2.ezl1Smartv1.unique.bam; do
    SAMPLE=$(basename "$BAM" .BOWTIE2.ezl1Smartv1.unique.bam)

    bedtools multicov \
        -q 30 \
        -bams "$BAM" \
        -bed "$BED" \
        -p \
        > "$OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.unique_500bp.MIN_QUAL_30.multicov.tab" &
done

wait
