#!/bin/bash

#SBATCH --ntasks=15                      # number of MPI processes
#SBATCH --mail-user=gaelle.alleon@ijm.fr
#SBATCH --mail-type=ALL

#TB April 2024
#GA December 2025

THREADS=15

# Définir les répertoires d'entrée et de sortie
INPUT_DIR=/XXXXX/
OUTPUT_DIR=/XXXXX/

#mkdir -p $OUTPUT_DIR
for i in $(ls $INPUT_DIR/*.unique.bam); do
  SAMPLE=$(basename $i.BOWTIE2.ezl1Smartv1.unique.bam)
# Compter les lectures pour les TE 
bedtools multicov -q 10 -bams $OUTPUT_DIR/${SAMPLE}.BOWTIE2.ezl1Smartv1.unique.bam -bed /XXXXX/HelitronCopies_ORF.ptet_51_EZL1_ONT_SmartDeNovo_v1_0.gff3 -p > $OUTPUT_DIR/$SAMPLE.HelitronSpecific.multicov.tab &


#Reformatage du fichier .tab 
# le .tab ne doit contenir que 2 colonnes :  l'ID et la couverture.
# le fichier reform_*.tab doit être utiliser dans R.

awk -F "\t" '{print $9 "\t" $NF}' $OUTPUT_DIR/$SAMPLE.HelitronSpecific.multicov.tab | awk -F ";" '{print $1 $NF}' | awk '{print $1 "\t" $NF}' > $OUTPUT_DIR/reform_$SAMPLE.HelitronSpecific.multicov.tab
sed -i "" 's/^ID=//g' $OUTPUT_DIR/reform_$SAMPLE.HelitronSpecific.multicov.tab

# Generate bigwigs
bamCoverage --binSize 1 \
        --smoothLength 1 \
        --minMappingQuality 1 \
        -p 15 \
        --normalizeUsing None \
        --outFileFormat bigwig \
        -b  $OUTPUT_DIR/${SAMPLE}.HelitronSpecific.multicov.tab \
        --outFileName $OUTPUT_DIR/${SAMPLE}.HelitronSpecific.multicov.tab.ezl1Smartv1.unique.None.bw

done

