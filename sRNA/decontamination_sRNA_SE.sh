#!/bin/bash

#SBATCH --ntasks=4                      # number of MPI processes
#SBATCH --mem-per-cpu=6G               # memory; default unit is megabytes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

# Thomas Balan April 2024, adapted from Olivier Arnaiz
# Marina Giovannetti 14 October 2026

THREADS=12

MINIMUM_LENGTH=15
MAXIMUM_LENGTH=35
MINIMUM_QUALITY=20


CONTAMINANTS=( \
 /XXXX/ptetraurelia_ribosomal \
 /XXXX/mitochondrial_genome \
 /XXXX/contaminant_organisms \
 /XXXX/L4440 \
 )
CONTAMINANTS_PREFIXES=( \
 RIBO \
 MITO \
 BACTO \
 L4440 \
)
NB_CONT=${#CONTAMINANTS[@]}

MAX_MISMATCH=0

INPUT_DIR=/XXXXXXX/fastq_after_trimming

for N in $(ls $INPUT_DIR/*_R1_001_cutadapt.fastq); do

   SAMPLE=$(basename $N _R1_001_cutadapt.fastq)
   FASTQ=$INPUT_DIR/${SAMPLE}_R1_001_cutadapt.fastq
   PREFIX=$SAMPLE
   BASE=$INPUT_DIR/${SAMPLE}

   LOG_FILE=$PREFIX.log
   echo $PREFIX  >  $LOG_FILE
   echo "FASTQ=$FASTQ" >> $LOG_FILE
   NB_LINES=`cat $FASTQ | wc -l `
   let NB_READS=$NB_LINES/4
   echo "NB_READS=$NB_READS" >> $LOG_FILE


   echo "# MAPPING ON CONTAMINANTS" >> $LOG_FILE
   echo "#########################" >> $LOG_FILE
   for (( C=0; C<${NB_CONT}; C++ )); do
      CONTAMINANT=${CONTAMINANTS[$C]}
      CONTAMINANT_PREF=${CONTAMINANTS_PREFIXES[$C]}
      echo "CONTAMINANT=$CONTAMINANT ($CONTAMINANT_PREF)" >> $LOG_FILE
      bwa aln -t 12 -n $MAX_MISMATCH $CONTAMINANT.fa $FASTQ > ${SAMPLE}_R1_001_cutadapt.$CONTAMINANT_PREF.sai
      bwa samse $CONTAMINANT.fa ${SAMPLE}_R1_001_cutadapt.$CONTAMINANT_PREF.sai $FASTQ | samtools view -F 4 -uS - |samtools sort - > $PREFIX.BWA.$CONTAMINANT_PREF.se.sorted.bam
      samtools index $PREFIX.BWA.$CONTAMINANT_PREF.se.sorted.bam


      MAPPED_READS=$(samtools view $PREFIX.BWA.$CONTAMINANT_PREF.se.sorted.bam | cut -f1 | sort -u | wc -l)
      echo "MAPPED_READS=$MAPPED_READS" >> $LOG_FILE
      P=` echo "scale=2;($MAPPED_READS/$NB_READS)" | bc `
      echo "FRACTION_MAPPED=$P" >> $LOG_FILE
      echo "" >> $LOG_FILE

    done

    /XXXXX/select_not_well_mapped_reads.pl -fastq $FASTQ -suffix cleaned \
    -bam $PREFIX.BWA.${CONTAMINANTS_PREFIXES[0]}.se.sorted.bam \
    -bam $PREFIX.BWA.${CONTAMINANTS_PREFIXES[1]}.se.sorted.bam \
    -bam $PREFIX.BWA.${CONTAMINANTS_PREFIXES[2]}.se.sorted.bam \
    -bam $PREFIX.BWA.${CONTAMINANTS_PREFIXES[3]}.se.sorted.bam

    /XXXX/fastq_size_distribution.pl -fastq $FASTQ -min $MINIMUM_LENGTH -max $MAXIMUM_LENGTH \
    -bam $PREFIX.BWA.${CONTAMINANTS_PREFIXES[0]}.se.sorted.bam -label RIBO \
    -bam $PREFIX.BWA.${CONTAMINANTS_PREFIXES[1]}.se.sorted.bam -label MITO \
    -bam $PREFIX.BWA.${CONTAMINANTS_PREFIXES[2]}.se.sorted.bam -label BACTO \
    -bam $PREFIX.BWA.${CONTAMINANTS_PREFIXES[3]}.se.sorted.bam -label VECTOR  > $PREFIX.size_distribution.log


    FASTQ=${BASE}_R1_001_cutadapt.cleaned.fastq

    echo "" >> $LOG_FILE
    echo "# AFTER CONTAMINANTS" >> $LOG_FILE
    echo "####################" >> $LOG_FILE
    NB_LINES_FASTQ=`cat $FASTQ | wc -l `
    let NB_READS_LEFT=$NB_LINES_FASTQ/4
    echo "NB_READS_LEFT_FASTQ=$NB_READS_LEFT" >> $LOG_FILE
    P=$(echo "scale=4; $NB_READS_LEFT / $NB_READS" | bc -l)
    echo "PERCENT_LEFT_FASTQ=$P" >> $LOG_FILE

    fastqc $FASTQ
    rm *.sai

done
