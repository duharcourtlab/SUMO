#!/bin/bash
#SBATCH --ntasks=4                      # number of MPI processes
#SBATCH --mem=8G               # memory; default unit is megabytes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

#TB October 2024, Marina Giovannetti October 2026

REFERENCE_GENOMES=( \
 /XXXXX/ptetraurelia_mac_51 \
 /XXXXX/ptetraurelia_mac_51_with_ies \
 /XXXXX/ptetraurelia_mic2 \
 )

REFERENCE_GENOMES_PREFIXES=( \
 pt51 \
 pt51_with_ies \
 mic2 \
)

INPUT_DIR=/XXXXX/fastq_after_trimming

MINIMUM_LENGTH=15
MAXIMUM_LENGTH=35

NB_GEN=${#REFERENCE_GENOMES[@]}

MAX_MISMATCH=0

for i in $(ls $INPUT_DIR/*_R1_001_cutadapt.cleaned.fastq); do

   SAMPLE=$(basename $i _R1_001_cutadapt.cleaned.fastq)
   FASTQ=$INPUT_DIR/${SAMPLE}_R1_001_cutadapt.cleaned.fastq

   LOG_FILE=$SAMPLE.log
   echo $SAMPLE  >  $LOG_FILE
   echo "FASTQ=$FASTQ" >> $LOG_FILE
   NB_LINES=`cat $FASTQ | wc -l `
   let NB_READS=$NB_LINES/4
   echo "NB_READS=$NB_READS" >> $LOG_FILE

   echo "" >> $LOG_FILE
   echo "# MAPPING ON GENOMES" >> $LOG_FILE
   echo "#########################" >> $LOG_FILE

   for (( C=0; C<${NB_GEN}; C++ )); do
      GENOME=${REFERENCE_GENOMES[$C]}
      GENOME_PREF=${REFERENCE_GENOMES_PREFIXES[$C]}
      echo "GENOME=$GENOME ($GENOME_PREF)" >> $LOG_FILE
      bwa aln -t 12 -n $MAX_MISMATCH $GENOME.fa $FASTQ > ${SAMPLE}_R1_001_cutadapt.$GENOME_PREF.sai
      bwa samse $GENOME.fa ${SAMPLE}_R1_001_cutadapt.$GENOME_PREF.sai $FASTQ | samtools view -F 4 -uS - |samtools sort - > $SAMPLE.BWA.$GENOME_PREF.se.sorted.bam
      samtools index $SAMPLE.BWA.$GENOME_PREF.se.sorted.bam

      MAPPED_READS=$(samtools view $SAMPLE.BWA.$GENOME_PREF.se.sorted.bam | cut -f1 | sort -u | wc -l)
      MAPPED_READS_UNIQUE=$(samtools view -q 25 $SAMPLE.BWA.$GENOME_PREF.se.sorted.bam | cut -f1 | sort -u | wc -l)
      echo "$GENOME_PREF" >> $LOG_FILE
      echo "MAPPED_READS=$MAPPED_READS" >> $LOG_FILE
      P=` echo "scale=2;($MAPPED_READS/$NB_READS)" | bc `
      echo "FRACTION_MAPPED=$P" >> $LOG_FILE
      echo "MAPPED_READS_UNIQUE=$MAPPED_READS_UNIQUE" >> $LOG_FILE
      R=` echo "scale=2;($MAPPED_READS_UNIQUE/$NB_READS)" | bc `
      echo "FRACTION_MAPPED_UNIQUELY=$R" >> $LOG_FILE
      echo "" >> $LOG_FILE

    done

    /XXXXX/fastq_size_distribution.pl -fastq $FASTQ -min $MINIMUM_LENGTH -max $MAXIMUM_LENGTH \
    -bam $SAMPLE.BWA.${REFERENCE_GENOMES_PREFIXES[0]}.se.sorted.bam -label pt51 \
    -bam $SAMPLE.BWA.${REFERENCE_GENOMES_PREFIXES[1]}.se.sorted.bam -label pt51_with_ies \
    -bam $SAMPLE.BWA.${REFERENCE_GENOMES_PREFIXES[2]}.se.sorted.bam -label mic2 > $SAMPLE.size_distribution.log

done

rm *.sai
