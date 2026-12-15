#!/bin/bash

#SBATCH --ntasks=4                      # number of MPI processes
#SBATCH --mem=8G               # memory; default unit is megabytes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

#Marina Giovannetti October 2026
#Gaelle Alleon October 2026


# Définir les répertoires d'entrée et de sortie
INPUT_DIR=/XXXXXX
OUTPUT_DIR=/XXXXX
BAM25_DIR=/XXXXX/bam_25nt

for i in $(ls $INPUT_DIR/*.ezl1SmartDeNovo1.0.se.sorted.bam); do
  SAMPLE=$(basename $i .bam)

samtools view -h -@ 4 $i \
    | awk 'BEGIN{OFS="\t"} /^@/ || $6=="25M"' \
    | samtools view -b -@ 4 -o $BAM25_DIR/${SAMPLE}.25nt.bam -

  samtools index $BAM25_DIR/${SAMPLE}.25nt.bam

# Generate bigwigs
bamCoverage --binSize 100 \
        --smoothLength 1 \
        --minMappingQuality 25 \
        -p 15 \
        --normalizeUsing None \
        --outFileFormat bigwig \
        -b  $BAM25_DIR/${SAMPLE}.25nt.bam \
        --outFileName $OUTPUT_DIR/${SAMPLE}.q25.binSize100.25nt.bw

#Normalized with CPM
bamCoverage --binSize 100 \
        --smoothLength 1 \
        --minMappingQuality 25 \
        -p 15 \
        --normalizeUsing CPM \
        --outFileFormat bigwig \
        -b  $BAM25_DIR/${SAMPLE}.25nt.bam \
        --outFileName $OUTPUT_DIR/${SAMPLE}.q25.binSize100.25nt.CPM.bw

done


