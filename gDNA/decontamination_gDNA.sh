#!/bin/bash

#SBATCH --ntasks=16                      # number of MPI processes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

# Thomas Balan April 2024


CONTAMINANTS=( \
 /XXXXXX/ptetraurelia_ribosomal \
 /XXXXXX/mitochondrial_genome \
 /XXXXXX/contaminant_organisms \
 /XXXXXX/reference_genomes/L4440 \
 )
CONTAMINANTS_PREFIXES=( \
 RIBO \
 MITO \
 BACTO \
 L4440 \
)
NB_CONT=${#CONTAMINANTS[@]}

MAX_MISMATCH=2

INPUT_DIR=/XXXXXX
for N in $(ls $INPUT_DIR/*.fastq); do

   BASE=$(basename $N .fastq)
   PREFIX=$(basename $N .fastq)
   FASTQ=$INPUT_DIR/$BASE.fastq


   LOG_FILE=$BASE.log
   echo $BASE  >  $LOG_FILE
   echo "FASTQ=$FASTQ" >> $LOG_FILE
   NB_LINES=`cat $FASTQ | wc -l `
   let NB_READS=$NB_LINES/4
   echo "NB_READS=$NB_READS" >> $LOG_FILE


done

for M in $(ls $INPUT_DIR/*_R1.fastq); do

SAMPLE=$(basename $M _R1.fastq)
FASTQ1=$INPUT_DIR/${SAMPLE}_R1.fastq
FASTQ2=$INPUT_DIR/${SAMPLE}_R2.fastq
PREFIX=$SAMPLE
BASE=$INPUT_DIR/${SAMPLE}

for (( i=0; i<${NB_CONT}; i++ )); do


LOG_FILE=$PREFIX.log
echo "" >> $LOG_FILE
   echo "# MAPPING ON CONTAMINANTS " >> $LOG_FILE
   echo "#########################" >> $LOG_FILE
      CONTAMINANT=${CONTAMINANTS[$i]}
      CONTAMINANT_PREF=${CONTAMINANTS_PREFIXES[$i]}
      echo "CONTAMINANT=$CONTAMINANT ($CONTAMINANT_PREF)" >> $LOG_FILE
bowtie2 -p 20 -X 500 --local -x $CONTAMINANT -1 $FASTQ1 -2 $FASTQ2 -S $PREFIX.BOWTIE2.$CONTAMINANT_PREF.sam 

samtools view -F 4 -uS $PREFIX.BOWTIE2.$CONTAMINANT_PREF.sam > $PREFIX.BOWTIE2.$CONTAMINANT_PREF.bam

samtools sort $PREFIX.BOWTIE2.$CONTAMINANT_PREF.bam > $PREFIX.BOWTIE2.$CONTAMINANT_PREF.sorted.bam

samtools index $PREFIX.BOWTIE2.$CONTAMINANT_PREF.sorted.bam

MAPPED_READS=`samtools view -c $PREFIX.BOWTIE2.$CONTAMINANT_PREF.sorted.bam `
      echo "MAPPED_READS_$CONTAMINANT_PREF=$MAPPED_READS" >> $LOG_FILE
      P=` echo "scale=2;($MAPPED_READS/$NB_READS)" | bc `
      echo "PERCENT_MAPPED=$P" >> $LOG_FILE
      echo "" >> $LOG_FILE

done

 /home/thomas/bin/sRNA_TBalan/select_not_well_mapped_reads.pl -fastq $FASTQ1 -fastq $FASTQ2 -suffix cleaned \
    -bam $PREFIX.BOWTIE2.${CONTAMINANTS_PREFIXES[0]}.sorted.bam \
    -bam $PREFIX.BOWTIE2.${CONTAMINANTS_PREFIXES[1]}.sorted.bam \
    -bam $PREFIX.BOWTIE2.${CONTAMINANTS_PREFIXES[2]}.sorted.bam \
    -bam $PREFIX.BOWTIE2.${CONTAMINANTS_PREFIXES[3]}.sorted.bam  2 >> $LOG_FILE


FASTQ1=${BASE}_R1.cleaned.fastq
FASTQ2=${BASE}_R2.cleaned.fastq

   echo "" >> $LOG_FILE
   echo "# AFTER CONTAMINANTS" >> $LOG_FILE
   echo "####################" >> $LOG_FILE
   NB_LINES_FASTQ1=`cat $FASTQ1 | wc -l `
   let NB_READS_LEFT=$NB_LINES_FASTQ1/4
   echo "NB_READS_LEFT_FASTQ1=$NB_READS_LEFT" >> $LOG_FILE
   P=` echo "scale=2;($NB_READS_LEFT/$NB_READS)" | bc `
   echo "PERCENT_LEFT_FASTQ1=$P" >> $LOG_FILE
NB_LINES_FASTQ2=`cat $FASTQ2 | wc -l `
   let NB_READS_LEFT2=$NB_LINES_FASTQ2/4
   echo "NB_READS_LEFT_FASTQ2=$NB_READS_LEFT2" >> $LOG_FILE
   T=` echo "scale=2;($NB_READS_LEFT2/$NB_READS)" | bc `
   echo "PERCENT_LEFT_FASTQ2=$T" >> $LOG_FILE


rm *.sai
rm *.sam
done
