#!/bin/bash

#SBATCH --ntasks=4                      # number of MPI processes
#SBATCH --mem-per-cpu=8G               # memory; default unit is megabytes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

#Thomas Balan October 2024
#Marina Giovannetti September 2026

THREADS=15

INPUT_DIR=/XXXXX
OUTPUT_DIR=/XXXX

GENOME=/XXXXX/ptetraurelia_51_EZL1_SmartDeNovo_v1.0
GENOME_MAC=/XXXXX/ptetraurelia_mac_51

TE=/XXXXX/ptetraurelia_mic_51_TE_annotation_v1.1.ptet_51_EZL1_ONT_SmartDeNovo_v1_0.minLength200.no_ovlp_GENE_TandemRepeat_LowCplx.match.gff3
GENES=/XXXXX/ptetraurelia_mac_51_gene_annotation_v2.0.gff3


for i in $(ls $INPUT_DIR/*_R1_001_cutadapt.cleaned.fastq); do
  SAMPLE=$(basename $i _R1_001_cutadapt.cleaned.fastq)

FASTQ1=$INPUT_DIR/${SAMPLE}_R1_001_cutadapt.cleaned.fastq
FASTQ2=$INPUT_DIR/${SAMPLE}_R2_001_cutadapt.cleaned.fastq


#removing reads shorter than 36bp
trimmomatic PE $FASTQ1 $FASTQ2 \
$OUTPUT_DIR/${SAMPLE}_R1_001_cutadapt.cleaned.paired.min36bp.fastq $OUTPUT_DIR/${SAMPLE}_R1_001_cutadapt.cleaned.unpaired.min36bp.fastq \
$OUTPUT_DIR/${SAMPLE}_R2_001_cutadapt.cleaned.paired.min36bp.fastq $OUTPUT_DIR/${SAMPLE}_R2_001_cutadapt.cleaned.unpaired.min36bp.fastq \
MINLEN:36


###############################
#Mapping ezl1Smartv1

#Mapping
hisat2 --rna-strandness FR --min-intronlen 20 --max-intronlen 100 -p $THREADS $GENOME -1 $OUTPUT_DIR/${SAMPLE}_R1_001_cutadapt.cleaned.paired.min36bp.fastq -2 $OUTPUT_DIR/${SAMPLE}_R2_001_cutadapt.cleaned.paired.min36bp.fastq -S $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.sam

#Convert to .bam and sort
samtools view -bhS $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.sam | samtools sort -@ 8 -o $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.bam

#remove PCR duplicates
#samtools rmdup $OUTPUT_DIR/${SAMPLE}.HISAT2.ezl1Smartv1.bam $OUTPUT_DIR/${SAMPLE}.HISAT2.ezl1Smartv1.rmdup.bam

#filter .bam file
samtools view -b -q 30 $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.bam > $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.unique.bam
samtools view -b -F 260 $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.bam > $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.primary.bam

#index bam
samtools index $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.unique.bam
samtools index $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.bam
samtools index $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.primary.bam

#Read counts on TE
bedtools multicov -q 10 -bams $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.unique.bam -bed $TE -p > $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.unique_TE_MIN_QUAL_10.multicov.tab 
bedtools multicov -bams $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.bam -bed $TE -p > $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.TE.multicov.tab 
bedtools multicov -bams $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.primary.bam -bed $TE -p > $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.TE.F260.multicov.tab

awk -F "\t" '{print $9 "\t" $NF}' $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.unique_TE_MIN_QUAL_10.multicov.tab | awk -F ";" '{print $1 $NF}' | awk '{print $1 "\t" $NF}' \
> $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.unique_TE_MIN_QUAL_10.multicov.reform.tab
sed -i 's/ID=//g' $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.unique_TE_MIN_QUAL_10.multicov.reform.tab

awk -F "\t" '{print $9 "\t" $NF}' $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.TE.multicov.tab | awk -F ";" '{print $1 $NF}' | awk '{print $1 "\t" $NF}' \
> $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.TE.multicov.reform.tab
sed -i 's/ID=//g' $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.TE.multicov.reform.tab

awk -F "\t" '{print $9 "\t" $NF}' $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.TE.F260.multicov.tab | awk -F ";" '{print $1 $NF}' | awk '{print $1 "\t" $NF}' \
> $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.TE.F260.multicov.reform.tab
sed -i 's/ID=//g' $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.ezl1Smartv1.TE.F260.multicov.reform.tab


###############################
#Mapping MAC51
hisat2 --rna-strandness FR --min-intronlen 20 --max-intronlen 100 -p $THREADS $GENOME_MAC -1 $OUTPUT_DIR/${SAMPLE}_R1_001_cutadapt.cleaned.paired.min36bp.fastq -2 $OUTPUT_DIR/${SAMPLE}_R2_001_cutadapt.cleaned.paired.min36bp.fastq -S $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.sam

#Convert to .bam and sort
samtools view -bhS $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.sam | samtools sort -@ 8 -o $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.bam

#remove PCR duplicates
#samtools rmdup $OUTPUT_DIR/${SAMPLE}.HISAT2.mac51.bam $OUTPUT_DIR/${SAMPLE}.HISAT2.mac51.rmdup.bam

#filter .bam file
samtools view -b -q 30 $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.bam > $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.unique.bam
samtools view -b -F 260 $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.bam > $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.primary.bam

#index bam
samtools index $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.unique.bam
samtools index $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.bam
samtools index $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.primary.bam

#Read counts on GENES
bedtools multicov -q 10 -bams $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.unique.bam -bed $GENES -p > $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.mac51.unique_GENES_MIN_QUAL_10.multicov.tab 
bedtools multicov -bams $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.bam -bed $GENES -p > $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.mac51.GENES.multicov.tab
bedtools multicov -bams $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.primary.bam -bed $GENES -p > $OUTPUT_DIR/$SAMPLE.min36bp.HISAT2.mac51.GENES.F260.multicov.tab





############
#statistics
LOG_FILE=$OUTPUT_DIR/${SAMPLE}.log

TOTAL_PAIRS=$(($(wc -l < $FASTQ1) / 4))
PAIRS_MIN36bp=$(( $(wc -l < "$OUTPUT_DIR/${SAMPLE}_R1_001_cutadapt.cleaned.paired.min36bp.fastq") / 4 ))

echo "TOTAL_NUMBER_OF_READ_PAIRS=$TOTAL_PAIRS" > $LOG_FILE
echo "PAIRS_LONGER_THAN_36bp=$PAIRS_MIN36bp" >> $LOG_FILE
P=` echo "scale=2;($PAIRS_MIN36bp/$TOTAL_PAIRS)" | bc `
     echo "FRACTION_PAIRS_LONGER_THAN_36bp=$P" >> $LOG_FILE
echo "PAIRS_DISCARDED=$(($TOTAL_PAIRS - $PAIRS_MIN36bp))" >> $LOG_FILE
Q=` echo "scale=2;($(($TOTAL_PAIRS - $PAIRS_MIN36bp))/$TOTAL_PAIRS)" | bc `
     echo "FRACTION_PAIRS_DISCARDED=$Q" >> $LOG_FILE

echo "" >> $LOG_FILE
echo "" >> $LOG_FILE
echo "------------------------------------" >> $LOG_FILE
echo "Mapping of reads on TEs (ezl1Smartv1)" >> $LOG_FILE
echo "" >> $LOG_FILE

TOTAL_READS=$(($(wc -l < $OUTPUT_DIR/${SAMPLE}_R1_001_cutadapt.cleaned.paired.min36bp.fastq) / 4 + $(wc -l < $OUTPUT_DIR/${SAMPLE}_R2_001_cutadapt.cleaned.paired.min36bp.fastq) / 4))
MAPPED_READS_ezl1Smartv1=`samtools view -c -F 260 $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.bam `
MAPPED_READS_UNIQUE_ezl1Smartv1=`samtools view -c -F 260 $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.ezl1Smartv1.unique.bam `

echo "TOTAL_READS_USED_FOR_MAPPING=$TOTAL_READS" >> $LOG_FILE
echo "MAPPED_READS_ezl1Smartv1=$MAPPED_READS_ezl1Smartv1" >> $LOG_FILE
     R=` echo "scale=2;($MAPPED_READS_ezl1Smartv1/$TOTAL_READS)" | bc `
     echo "FRACTION_MAPPED_ezl1Smartv1=$R" >> $LOG_FILE
     echo "" >> $LOG_FILE
echo "MAPPED_READS_UNIQUE_ezl1Smartv1=$MAPPED_READS_UNIQUE_ezl1Smartv1" >> $LOG_FILE
     S=` echo "scale=2;($MAPPED_READS_UNIQUE_ezl1Smartv1/$TOTAL_READS)" | bc `
     echo "FRACTION_MAPPED_UNIQUELY_ezl1Smartv1=$S" >> $LOG_FILE
     echo "" >> $LOG_FILE

echo "" >> $LOG_FILE
echo "" >> $LOG_FILE
echo "------------------------------------" >> $LOG_FILE
echo "Mapping of reads on genes (mac51)" >> $LOG_FILE
echo "" >> $LOG_FILE

MAPPED_READS_mac51=`samtools view -c -F 260  $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.bam `
MAPPED_READS_UNIQUE_mac51=`samtools view -c -F 260 $OUTPUT_DIR/${SAMPLE}.min36bp.HISAT2.mac51.unique.bam `
echo "TOTAL_READS_USED_FOR_MAPPING=$TOTAL_READS" >> $LOG_FILE
echo "MAPPED_READS_mac51=$MAPPED_READS_mac51" >> $LOG_FILE
     T=` echo "scale=2;($MAPPED_READS_mac51/$TOTAL_READS)" | bc `
     echo "FRACTION_MAPPED_mac51=$T" >> $LOG_FILE
     echo "" >> $LOG_FILE
echo "MAPPED_READS_UNIQUE_mac51=$MAPPED_READS_UNIQUE_mac51" >> $LOG_FILE
     U=` echo "scale=2;($MAPPED_READS_UNIQUE_mac51/$TOTAL_READS)" | bc `
     echo "FRACTION_MAPPED_UNIQUELY_mac51=$U" >> $LOG_FILE
     echo "" >> $LOG_FILE


done

rm *.sam
