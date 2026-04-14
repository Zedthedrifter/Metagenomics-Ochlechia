#!/bin/bash

function main {

#conda create -n captus -c bioconda -c conda-forge captus iqtree -y# T

#UNIVERSAL VARIABLES
WORKDIR=$SCRATCH/Ochrolechia
SCRIPTS=/mnt/shared/projects/rbge/zedchen/Lichens/Ochrolechia
DATA=$SCRATCH/Ochrolechia/fastq_compiled #removed after cleaning reads
DB=$SCRATCH/Ochrolechia/k2_fungi_db #customer k2 db, bacterial and archea only
db=$SCRATCH/Ochrolechia/KRAKEN_DB #standard k2 db, with human and viral
NCBI_NR=$HOME/projects/rbge/dstephen/databases/CAT_nr_20241212

#CONSTANTS
sratools=$HOME/apps/manual/sratoolkit.3.2.1-ubuntu64/bin
pip=$HOME/apps/env/easy353/bin/pip
STAR=$HOME/apps/RNA_polish/bin/STAR/bin/Linux_x86_64/STAR

#subdirectories
RESULT1=$WORKDIR/01_clean_fastp
RESULT2=$WORKDIR/02_KRAKEN #WITH BACTERIA/ARCHEA REF
RESULT3=$WORKDIR/03_MEGAHIT
RESULT4=$WORKDIR/04_BINNING
RESULT5=$WORKDIR/05_KRAKEN_FUNGI

#######################
function setup_dir {

mkdir $WORKDIR
mkdir $RESULT1
mkdir $RESULT2
mkdir $RESULT3
mkdir $RESULT4
mkdir $RESULT5

}
setup_dir

#STEP_0 DOWNLOAD
#GET KRAKEN DB: https://benlangmead.github.io/aws-indexes/k2
#wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20260226.tar.gz #use this to remove prokaryotic reads

#CONFIG
$HOME/apps/conda/bin/conda init


#WORKFLOW ========================================================
#STEP 0: cleaning ARRAY

#ALTERNATIVE: FASTP CLEAN
function fastp_clean {

source $HOME/apps/conda/bin/activate salix

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=4 \
              --mem=1G \
              --job-name="CLEANING" \
              $SCRIPTS/Function_metagenomics.sh fastp_qc $DATA $RESULT1  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function kraken_build {

#only include archea and bacteria in the db
source $HOME/apps/conda/bin/activate metagenomics

JOB=$(sbatch  --cpus-per-task=24 \
              --mem=8G \
              --partition long \
              --job-name="kraken_build" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh kraken_build_specific_library $DB  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function kraken_classify {

source $HOME/apps/conda/bin/activate metagenomics

#STANDARD
#JOB=$(sbatch  --array=97-102 \
#              --cpus-per-task=8 \
#              --mem=100G \
#              --job-name="kraken_classify" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh kraken_classify $RESULT1 $RESULT2 $db  \
#              | awk '{print $4}')
 #FUNGI             
JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=80G \
              --job-name="kraken_classify" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh kraken_classify $RESULT1 $RESULT5 $DB  \
              | awk '{print $4}')
              
echo "Job $JOB submitted"
}

function kraken_classify_single {

source $HOME/apps/conda/bin/activate metagenomics

#STANDARD
#JOB=$(sbatch  --array=97-102 \
#              --cpus-per-task=8 \
#              --mem=100G \
#              --job-name="kraken_classify_single" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh kraken_classify_single $RESULT1 $RESULT2 $db  \
#              | awk '{print $4}')
#FUNGI
JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=100G \
              --job-name="kraken_classify_single" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh kraken_classify_single $RESULT1 $RESULT5 $DB  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function bracken_abundance {

#https://github.com/jenniferlu717/Bracken
source $HOME/apps/conda/bin/activate metagenomics

JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=1G \
              --job-name="bracken_abundance" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bracken_abundance $RESULT2 $RESULT2 $db  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function compile_microbiome {

INDIR=$1

cat $INDIR/*.bracken|cut -f 1|sort|uniq > microbes.txt
for SAMPLE in {97..102}
      do
        echo ${SAMPLE} > $INDIR/tmp.${SAMPLE}_clm2.txt #collect sample name
        while IFS= read -r motif; do
          {
          grep -F "$motif" $INDIR/${SAMPLE}.bracken || echo
          } >> $INDIR/tmp.${SAMPLE}_clm2.txt
        done <  microbes.txt
      cat $INDIR/tmp.${SAMPLE}_clm2.txt |cut -f 7 > $INDIR/tmp.${SAMPLE}_clm3.txt
      done

echo "SAMPLE" > tmp_microbes.txt
cat microbes.txt >> tmp_microbes.txt 
paste -d ',' tmp_microbes.txt  $INDIR/tmp.*_clm3.txt > $INDIR/bracken_abundance_compiled.csv
    
rm $INDIR/tmp.heading.txt $INDIR/tmp.*_clm2.txt $INDIR/tmp.*_clm3.txt tmp_microbes.txt -f

}
#
# ASSEMBLY WITH MEGAHIT
#PROKARYOTES
function prok_megahit {

source $HOME/apps/conda/bin/activate captus

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=4G \
              --job-name="prok_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh prok_megahit $RESULT2 $RESULT3  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#EUKARYOTES
function euk_megahit {

source $HOME/apps/conda/bin/activate captus

JOB=$(sbatch --array=97-100 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="euk_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh euk_megahit $RESULT2 $RESULT3  \
              | awk '{print $4}')
echo "Job $JOB submitted"
JOB=$(sbatch --array=101,102 \
              --cpus-per-task=8 \
              --mem=16G \
              --job-name="euk_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh euk_megahit $RESULT2 $RESULT3  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}


function tiara_bin {

source $HOME/apps/conda/bin/activate binning #incompatible with metagenomics

JOB=$(sbatch --array=97-100 \
              --cpus-per-task=8 \
              --mem=6G \
              --job-name="tiara_bin" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh tiara_bin $RESULT3 $RESULT4  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function compile_index {

INDIR=$1
OUTDIR=$2

cat $INDIR/eukarya_*euk.contigs.fa $INDIR/unknown_*euk.contigs.fa > $OUTDIR/eukarya_contigs.rep.fa #unknown and eukaryotes
cat $INDIR/bacteria_*euk.contigs.fa $INDIR/archaea_*euk.contigs.fa $INDIR/prokarya_*euk.contigs.fa > $OUTDIR/prokarya_contigs.rep.fa #bacteria, archaea and prokaryotes
cat $INDIR/plstid_*euk.contigs.fa $INDIR/mitochondrion_*euk.contigs.fa > $OUTDIR/organelle_contigs.rep.fa #unknown and eukaryotes
cat $INDIR*_*euk.contigs.fa > $OUTDIR/all_contigs.rep.fa #unknown and eukaryotes

#deduplicate
source $HOME/apps/conda/bin/activate metagenomics
#
vsearch --derep_fulllength $OUTDIR/eukarya_contigs.rep.fa \
            --sizeout --relabel uniq \
            --output $OUTDIR/eukarya_contigs.fa

vsearch --derep_fulllength $OUTDIR/prokarya_contigs.rep.fa \
            --sizeout --relabel uniq \
            --output $OUTDIR/prokarya_contigs.fa

vsearch --derep_fulllength $OUTDIR/organelle_contigs.rep.fa \
            --sizeout --relabel uniq \
            --output $OUTDIR/organelle_contigs.fa
vsearch --derep_fulllength $OUTDIR/all_contigs.rep.fa \
            --sizeout --relabel uniq \
            --output $OUTDIR/all_contigs.fa
#index
source $HOME/apps/conda/bin/activate snps_test
#
bwa index $OUTDIR/eukarya_contigs.fa
bwa index $OUTDIR/prokarya_contigs.fa
bwa index $OUTDIR/organelle_contigs.fa
bwa index $OUTDIR/all_contigs.fa

rm -f $OUTDIR/organelle_contigs.rep.fa $OUTDIR/eukarya_contigs.rep.fa $OUTDIR/prokarya_contigs.rep.fa $OUTDIR/all_contigs.fa
}

function bwa_map {

mkdir $RESULT4/all
mkdir $RESULT4/prok
mkdir $RESULT4/organelle
mkdir $RESULT4/eukarya

#actual memory ~6.5G
#JOB=$(sbatch --array=97-102 \
#              --cpus-per-task=8 \
#              --mem=8G \
#              --job-name="bwa_map_euk" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT4 $RESULT4/eukarya_contigs.fa \
#              | awk '{print $4}')
#echo "Job $JOB submitted"
#prok

#JOB=$(sbatch --array=97-102 \
#              --cpus-per-task=8 \
#              --mem=8G \
#              --job-name="bwa_map_prok" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT4/prok $RESULT4/prokarya_contigs.fa \
#              | awk '{print $4}')
#echo "Job $JOB submitted"
#JOB=$(sbatch --array=97-102 \
#              --cpus-per-task=8 \
#              --mem=8G \
#              --job-name="bwa_map_org" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT4/organelle $RESULT4/organelle_contigs.fa \
#              | awk '{print $4}')
#echo "Job $JOB submitted"
JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="bwa_map_all" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT4/all $RESULT4/all_contigs.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function concoct_bin {

#https://concoct.readthedocs.io/en/latest/usage.html
source $HOME/apps/conda/bin/activate concoct_bin #incompatible with metagenomics
#MAX RSS=0.34G
JOB=$(sbatch  --cpus-per-task=8 \
              --mem=1G \
              --job-name="concoct_bin" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh concoct_bin $RESULT4  $RESULT4 eukarya \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function download_protein_db {

JOB=$(sbatch  --cpus-per-task=8 \
              --mem=2G \
              --job-name="download_protein_db" \
              --partition long \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh download_protein_db $WORKDIR \
              | awk '{print $4}')
echo "Job $JOB submitted"
}


function BAT_classify {

source $HOME/apps/conda/bin/activate hybpiper #diamond, pyrodigal, prodigal

#mkdir $RESULT4/BAT

JOB=$(sbatch  --cpus-per-task=8 \
              --mem=40G \
              --job-name="BAT_classify" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh BAT_classify $RESULT4/concoct_output/fasta_bins  $NCBI_NR $RESULT4/BAT \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function extract_unmapped_1 {
#extract reads unmapped to the first round of megahit assembly
source $HOME/apps/conda/bin/activate snps_test 

#mkdir $RESULT4/BAT

JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="extract_unmapped_1" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh extract_unmapped $RESULT4/all .all \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function 2nd_megahit {

mkdir $RESULT3/2nd_euk_assembly
source $HOME/apps/conda/bin/activate captus

JOB=$(sbatch --array=101-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="megahit_paired" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh megahit_paired $RESULT4/all _unmap_R $RESULT3/2nd_euk_assembly  \
              | awk '{print $4}')
echo "Job $JOB submitted"

}
#EXECUTE =============================================================
#fastp_clean


#1ST SPLIT: PROK VS EUK
#kraken_build #download and build Kraken 2 Databasek2 db, fungal
#kraken_classify
#kraken_classify_single

#microbiome abundance
#bracken_abundance 
#compile_microbiome $RESULT2

#1st assembly
#prok_megahit
#euk_megahit

#IMPROVE EUK ASSEMBLY BY EXTRACTING READS UNMAPPED TO THE ASSEMBLY AND ASSEMBLE THE UNMAPPED READS AGAIN

#2ND SPLIT: PROK VS EUK
#tiara_bin
#compile_index $RESULT4  $RESULT4 #derep & index
#bwa_map
#extract_unmapped_1
2nd_megahit
#concoct_bin

#CLASSIFY BINS/ANNOTATION
#download_protein_db #GTDB/ NDBI.nr are for prokaryotes. need other DB for eukaryotes
#BAT_classify #trial with just 97-102

#ragtag_scaffolding
#BUSCO_assess
}

main