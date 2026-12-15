#!/bin/bash

#SBATCH --ntasks=8                      # number of MPI processes
#SBATCH --mem-per-cpu=8G               # memory; default unit is megabytes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

#TB April 2024

THREADS=15

# Définir les répertoires d'entrée et de sortie
INPUT_DIR=/XXXXXXX/
OUTPUT_DIR=/XXXXX/

# Définir le génome de référence
GENOME_MAC=/XXXXXX/ptetraurelia_mac_51.fa
GENOME_MAC_with_IES=/XXXXXX/ptetraurelia_mac_51_with_ies.fa


source activate /XXXXXXX/.conda/envs/parties3

# Boucler sur chaque paire de fichiers FASTQ
for i in $(ls $INPUT_DIR/*_R1.cleaned.fastq); do
  # Extraire le nom de l'échantillon à partir du nom de fichier
  SAMPLE=$(basename $i _R1.cleaned.fastq)

/XXXXXXXXX/parties Map -genome $GENOME_MAC -index_genome -fastq1 $INPUT_DIR/${SAMPLE}_R1.cleaned.fastq -fastq2 $INPUT_DIR/${SAMPLE}_R2.cleaned.fastq -out_dir $OUTPUT_DIR/$SAMPLE/ -force -threads $THREADS
/XXXXXXXXX/parties Map -genome $GENOME_MAC_with_IES -index_genome -fastq1 $INPUT_DIR/${SAMPLE}_R1.cleaned.fastq -fastq2 $INPUT_DIR/${SAMPLE}_R2.cleaned.fastq -out_dir $OUTPUT_DIR/$SAMPLE/with_ies/ -force -threads $THREADS

/XXXXXXXX/parties MIRET \
 -bam $OUTPUT_DIR/$SAMPLE/Map/$SAMPLE.ptetraurelia_mac_51.fa.BOWTIE.sorted.bam \
 -control /XXXXXXX/MIRET_KLEB.gff3 #or ICL7 \
 -force \
 -genome /XXXXXXXXX/ptetraurelia_mac_51.fa \
 -germline_bam $OUTPUT_DIR/$SAMPLE/with_ies/Map/with_ies.ptetraurelia_mac_51_with_ies.fa.BOWTIE.sorted.bam \
 -germline_genome /XXXXXXXX/ptetraurelia_mac_51_with_IES.fa \
 -germline_ies /XXXXXXXXX/internal_eliminated_sequence_PGM_ParTIES.pt_51_with_ies.gff3 \
 -ies /XXXXXXXX/internal_eliminated_sequence_PGM_ParTIES.pt_51.gff3 \
 -max_mismatch 1 \
 -min_non_ambigous_distance 4 \
 -min_seq_length 0 \
 -out_dir $OUTPUT_DIR/$SAMPLE \
 -score_method Boundaries \
 -threads $THREADS \
 -trace \
 -verbose \
 -force

python /XXXXXXXX/gff_to_tab.py $OUTPUT_DIR/$SAMPLE/MIRET/MIRET.gff3

done
