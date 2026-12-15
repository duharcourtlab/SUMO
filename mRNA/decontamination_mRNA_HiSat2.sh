#!/bin/bash

#SBATCH --ntasks=4                      # number of MPI processes
#SBATCH --mem=20G                       # memory; default unit is megabytes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

# Thomas Balan April 2024
# Marina Giovannetti September 

CONTAMINANTS=( \
/XXXX/ptetraurelia_ribosomal \
 /XXXX/mitochondrial_genome \
 /XXXXX/contaminant_organisms \
 /XXXXX/L4440 \
 )
CONTAMINANTS_PREFIXES=( \
 RIBO \
 MITO \
 BACTO \
 L4440 \
)
NB_CONT=${#CONTAMINANTS[@]}

#MAX_MISMATCH=2

INPUT_DIR=/XXXXX


for M in $(ls $INPUT_DIR/*_R1_001.cutadapt.fastq); do

SAMPLE=$(basename $M _R1_001.cutadapt.fastq)
FASTQ1=$INPUT_DIR/${SAMPLE}_R1_001.cutadapt.fastq
FASTQ2=$INPUT_DIR/${SAMPLE}_R2_001.cutadapt.fastq
PREFIX=$SAMPLE
BASE=$INPUT_DIR/${SAMPLE}


LOG_FILE=$PREFIX.log

#NB_READS  for this sample
NB_LINES=$(cat $FASTQ1 | wc -l)
let NB_READS=$NB_LINES/4
echo "NB_READS=$NB_READS" >> $LOG_FILE

for (( i=0; i<${NB_CONT}; i++ )); do


LOG_FILE=$PREFIX.log
echo "" >> $LOG_FILE
echo "# MAPPING ON CONTAMINANTS " >> $LOG_FILE
echo "#########################" >> $LOG_FILE
CONTAMINANT=${CONTAMINANTS[$i]}
CONTAMINANT_PREF=${CONTAMINANTS_PREFIXES[$i]}
echo "CONTAMINANT=$CONTAMINANT ($CONTAMINANT_PREF)" >> $LOG_FILE

hisat2 --rna-strandness RF --min-intronlen 20 --max-intronlen 100 -p 20 -x $CONTAMINANT -1 $FASTQ1 -2 $FASTQ2 -S $PREFIX.HISAT2.$CONTAMINANT_PREF.sam

samtools view -F 4 -uS $PREFIX.HISAT2.$CONTAMINANT_PREF.sam > $PREFIX.HISAT2.$CONTAMINANT_PREF.bam

samtools sort $PREFIX.HISAT2.$CONTAMINANT_PREF.bam > $PREFIX.HISAT2.$CONTAMINANT_PREF.sorted.bam

samtools index $PREFIX.HISAT2.$CONTAMINANT_PREF.sorted.bam

MAPPED_READS=$(samtools view $PREFIX.HISAT2.$CONTAMINANT_PREF.sorted.bam | cut -f1 | sort -u | wc -l)
      echo "MAPPED_READS_$CONTAMINANT_PREF=$MAPPED_READS" >> $LOG_FILE
      P=` echo "scale=2;($MAPPED_READS/$NB_READS)" | bc `
      echo "PERCENT_MAPPED=$P" >> $LOG_FILE
      echo "" >> $LOG_FILE

done

/XXXXX/select_not_well_mapped_reads.pl -fastq $FASTQ1 -fastq $FASTQ2 -suffix cleaned \
-bam $PREFIX.HISAT2.${CONTAMINANTS_PREFIXES[0]}.sorted.bam \
-bam $PREFIX.HISAT2.${CONTAMINANTS_PREFIXES[1]}.sorted.bam \
-bam $PREFIX.HISAT2.${CONTAMINANTS_PREFIXES[2]}.sorted.bam \
-bam $PREFIX.HISAT2.${CONTAMINANTS_PREFIXES[3]}.sorted.bam >> $LOG_FILE 2>&1

FASTQ1=${BASE}_R1_001.cutadapt.cleaned.fastq
FASTQ2=${BASE}_R2_001.cutadapt.cleaned.fastq

   echo "" >> $LOG_FILE
   echo "# AFTER CONTAMINANTS" >> $LOG_FILE
   echo "####################" >> $LOG_FILE
   NB_LINES_FASTQ1=`cat $FASTQ1 | wc -l `
   let NB_READS_LEFT=$NB_LINES_FASTQ1/4
   echo "NB_READS_LEFT_FASTQ1=$NB_READS_LEFT" >> $LOG_FILE
P=$(echo "scale=4; $NB_READS_LEFT / $NB_READS" | bc -l)
   echo "PERCENT_LEFT_FASTQ1=$P" >> $LOG_FILE
NB_LINES_FASTQ2=`cat $FASTQ2 | wc -l `
   let NB_READS_LEFT2=$NB_LINES_FASTQ2/4
   echo "NB_READS_LEFT_FASTQ2=$NB_READS_LEFT2" >> $LOG_FILE
T=$(echo "scale=4; $NB_READS_LEFT2 / $NB_READS" | bc -l)
   echo "PERCENT_LEFT_FASTQ2=$T" >> $LOG_FILE


#rm *.sai
#commented because no sai file created with hisat

rm *.sam
done
