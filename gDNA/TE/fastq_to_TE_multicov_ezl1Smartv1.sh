#!/bin/bash

#SBATCH --ntasks=12                      # number of MPI processes
#SBATCH --mem=20G               # memory; default unit is megabytes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

#TB April 2024
#GA December 2025

THREADS=15

# Définir les répertoires d'entrée et de sortie
INPUT_DIR=/XXXXX/
OUTPUT_DIR=/XXXXX

GENOME=/XXXXXX/ptetraurelia_51_EZL1_SmartDeNovo_v1.0

GTF=/XXXXXXX/ptetraurelia_mac_51_gene_annotation_v2.0.gff3

#mkdir -p $OUTPUT_DIR

for i in $(ls $INPUT_DIR/*_R1.cleaned.fastq); do
  SAMPLE=$(basename $i _R1.cleaned.fastq)
bowtie2 -p $THREADS \
         -X 500 \
         --local \
         -x $GENOME \
         -1 $INPUT_DIR/${SAMPLE}_R1.cleaned.fastq \
         -2 $INPUT_DIR/${SAMPLE}_R2.cleaned.fastq \
         -S $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.sam

  samtools view -bhS $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.sam | samtools sort -@ 8 -o $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.bam

# extract uniquely mapped reads
  samtools view -b -q 30 $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.bam > $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.unique.bam

# index .bam
  samtools index -@ 15 $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.unique.bam

# Compter les lectures pour les TE 
bedtools multicov -q 10 -bams $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.unique.bam -bed /duharcourt/thomas_data/bed/ptetraurelia_mic_51_TE_annotation_v1.1.ptet_51_EZL1_ONT_SmartDeNovo_v1_0.minLength200.no_ovlp_GENE_TandemRepeat_LowCplx.match.gff3 -p > $OUTPUT_DIR/$SAMPLE.BOWTIE2.ezl1Smartv1.MIN_QUAL_10.multicov.tab &


#Reformatage du fichier .tab 
# le .tab ne doit contenir que 2 colonnes :  l'ID et la couverture.
# le fichier reform_*.tab doit être utiliser dans R.

awk -F "\t" '{print $9 "\t" $NF}' $OUTPUT_DIR/$SAMPLE.BOWTIE2.ezl1Smartv1.MIN_QUAL_10.multicov.tab | awk -F ";" '{print $1 $NF}' | awk '{print $1 "\t" $NF}' > $OUTPUT_DIR/reform_$SAMPLE.BOWTIE2.ezl1Smartv1.MIN_QUAL_10.multicov.tab 
sed -i 's/ID=//g' $OUTPUT_DIR/reform_$SAMPLE.BOWTIE2.ezl1Smartv1.MIN_QUAL_10.multicov.tab


# Generate bigwigs
bamCoverage --binSize 1 \
        --smoothLength 1 \
        --minMappingQuality 1 \
        -p 15 \
        --normalizeUsing None \
        --outFileFormat bigwig \
        -b  $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.unique.bam \
        --outFileName $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.unique.None.bw



rm $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.sam

LOG_FILE=$OUTPUT_DIR/${SAMPLE}.ezl1Smartv1.log

MAPPED_READS=`samtools view -c $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.bam `
UNIQUE_READS=`samtools view -c -q 30 $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.bam `
NB_READS=$(( $(wc -l < $INPUT_DIR/${SAMPLE}_R1.cleaned.fastq) / 2 ))
     echo "MAPPED_READS=$MAPPED_READS" >> $LOG_FILE
     P=` echo "scale=2;($MAPPED_READS/$NB_READS)" | bc `
     echo "PERCENT_MAPPED=$P" >> $LOG_FILE
     echo "" >> $LOG_FILE
echo "UNIQUE_READS=$UNIQUE_READS" >> $LOG_FILE
      samtools stats $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.unique.bam >> $LOG_FILE

done


