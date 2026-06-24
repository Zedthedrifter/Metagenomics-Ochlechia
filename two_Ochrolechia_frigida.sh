#!/bin/bash
#SBATCH --job-name='COMPARE_REF'
#SBATCH --cpus-per-task=1     # Request 4 CPUs per task
#SBATCH --mem=4G            # we don't need much memory for this
#SBATCH --mail-user=zchen@rbge.org.uk
#SBATCH --mail-type=END,FAIL

function mapping_consensus_check {

BIN=$1
SAMPLES=$2

source $HOME/apps/conda/bin/activate easy353

mkdir extract_markers

for l in $(grep $BIN /mnt/shared/projects/rbge/zedchen/Lichens/Ochrolechia/marker_regions_extraction.txt); 

do 
echo $l; 
MARKER=$(echo $l|cut -d ',' -f 2);
REGION=$(echo $l|cut -d ',' -f 3);

  for sample in $SAMPLES; 
    do 
    echo $sample; 
    samtools consensus /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/eukarya_dedup_map/${sample}.sorted.bam --region $REGION 
    done; 
done
}

function fasta_extraction {

BIN=$1
SAMPLES=$2

source $HOME/apps/conda/bin/activate easy353

mkdir extract_markers

for l in $(grep $BIN /mnt/shared/projects/rbge/zedchen/Lichens/Ochrolechia/marker_regions_extraction.txt); 

do 
echo $l; 
MARKER=$(echo $l|cut -d ',' -f 2);
REGION=$(echo $l|cut -d ',' -f 3);

  for sample in $SAMPLES; 
    do 
    echo $sample; 
    samtools consensus /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/eukarya_dedup_map/${sample}.sorted.bam --region $REGION \
    | sed "s/^>.*/>${sample}_${MARKER}/" >> extract_markers/${MARKER}_${BIN}.fa; 
    done; 
done
}

function reverse_complement {

source $HOME/apps/conda/bin/activate Blast

BIN=bin14
for MARKER in PKS RPB2_1 RPB2_2 MCM7 elongation_factor_1  
do
seqkit seq extract_markers/${MARKER}_${BIN}.fa -p -r > extract_markers/${MARKER}_${BIN}.rc.fa
mv extract_markers/${MARKER}_${BIN}.fa extract_markers/tmp_${MARKER}_${BIN}.fa
done

BIN=bin29
for MARKER in MCM7 elongation_factor_1  
do
seqkit seq extract_markers/${MARKER}_${BIN}.fa -p -r > extract_markers/${MARKER}_${BIN}.rc.fa
mv extract_markers/${MARKER}_${BIN}.fa extract_markers/tmp_${MARKER}_${BIN}.fa
done
}

function compile {

cd extract_markers

cat beta_tubulin_bin14.fa beta_tubulin_bin29.fa > beta_tubulin.fa
cat elongation_factor_1_bin14.rc.fa elongation_factor_1_bin29.rc.fa > elongation_factor_1.fa
cat MCM7_bin14.rc.fa MCM7_bin29.rc.fa > MCM7.fa
cat PKS_bin14.rc.fa PKS_bin29.fa > PKS.fa
cat RPB1_bin14.fa RPB1_bin29.fa > RPB1.fa
cat RPB2_1_bin14.rc.fa RPB2_1_bin29.fa > RPB2_1.fa
cat RPB2_2_bin14.rc.fa RPB2_2_bin29.fa > RPB2_2.fa

cd -
}

function align_mafft {

source $HOME/apps/conda/bin/activate easy353

for MARKER in $(cat /mnt/shared/projects/rbge/zedchen/Lichens/Ochrolechia/marker_regions_extraction.txt|cut -d ',' -f 2 |sort|uniq)
  do

  mafft --maxiterate 10000 extract_markers/$MARKER.fa > extract_markers/$MARKER.aligned.fa
   
   done
}

#rm -f extract_markers/*.fa;
#fasta_extraction bin14 "97 98 99"
#fasta_extraction bin29 "100 101 102"
#reverse_complement
#compile
align_mafft