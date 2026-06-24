#!/bin/bash

function main {

#conda create -n captus -c bioconda -c conda-forge captus iqtree -y# T

#UNIVERSAL VARIABLES
WORKDIR=$SCRATCH/Ochrolechia
SCRIPTS=/mnt/shared/projects/rbge/zedchen/Lichens/Ochrolechia
DATA=$SCRATCH/Ochrolechia/fastq_compiled #removed after cleaning reads

#REF_GENOME
O_arb=/mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_arborea.fasta
O_tro=/mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta
Trebouxia=/mnt/shared/projects/rbge/zedchen/References/miscellaneous/Trebouxia_GCA_965154545.1.fasta
#DB
DB=$SCRATCH/Ochrolechia/k2_fungi_db #customer k2 db, bacterial and archea only
db=$SCRATCH/Ochrolechia/KRAKEN_DB #standard k2 db, with human and viral
NCBI_NR=$HOME/projects/rbge/dstephen/databases/CAT_nr_20241212
BUSCO_chrolophyta_db=$HOME/projects/rbge/zedchen/References/busco_downloads/lineages/chlorophyta_odb12
BUSCO_ascomycota_db=$HOME/projects/rbge/zedchen/References/busco_downloads/lineages/ascomycota_odb12
PR2=/mnt/shared/projects/rbge/zedchen/workshop/18S_metabarcoding/REF/pr2_version_5.1.1_SSU_UTAX.fasta
#LSU/28S: https://chatgpt.com/c/69fb2bf2-4784-83eb-8191-3b6e78df0e4d


#CONSTANTS
sratools=$HOME/apps/manual/sratoolkit.3.2.1-ubuntu64/bin
pip=$HOME/apps/env/easy353/bin/pip
STAR=$HOME/apps/RNA_polish/bin/STAR/bin/Linux_x86_64/STAR

#subdirectories
RESULT1=$WORKDIR/01_clean_fastp
RESULT2=$WORKDIR/02_KRAKEN #WITH BACTERIA/ARCHEA REF
RESULT3=$WORKDIR/03_MEGAHIT
RESULT4=$WORKDIR/04_BINNING
RESULT5=$WORKDIR/05_BINNING #BINNING WITH 2nd ASSEMBLY
RESULT6=$WORKDIR/06_ANNOTAT

#######################
function setup_dir {

mkdir $WORKDIR
mkdir $RESULT1
mkdir $RESULT2
mkdir $RESULT3
mkdir $RESULT5
mkdir $RESULT5/BAT
mkdir $RESULT6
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

#========================================================================================================================================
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

function 1st_completeness_prok {

function compile_index {
source $HOME/apps/conda/bin/activate Blast
mkdir $RESULT3/1st_completeness_prok
cat $RESULT3/1st_prok*/*/*fa > $RESULT3/1st_completeness_prok/all_contigs.tmp.fa
seqkit seq --remove-gaps -m 400 $RESULT3/1st_completeness_prok/all_contigs.tmp.fa > $RESULT3/1st_completeness_prok/all_contigs.rep.fa

#deduplicate
source $HOME/apps/conda/bin/activate metagenomics
#
vsearch --derep_fulllength $RESULT3/1st_completeness_prok/all_contigs.rep.fa \
            --sizeout --relabel uniq \
            --maxseqlength 1000000 \
            --output $RESULT3/1st_completeness_prok/all_contigs.fa
            
#rm -f $RESULT3/1st_prok_completeness/all_contigs.tmp.fa $RESULT3/1st_prok_completeness/all_contigs.rep.fa
#index
source $HOME/apps/conda/bin/activate snps_test
#
bwa index $RESULT3/1st_completeness_prok/all_contigs.fa
}

#compile_index

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="1st_prok_completeness" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2/classified classified_ $RESULT3/1st_completeness_prok $RESULT3/1st_completeness_prok/all_contigs.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"

}

function extract_unmapped_prok1 {
#extract reads unmapped to the first round of megahit assembly
source $HOME/apps/conda/bin/activate snps_test 

#mkdir $RESULT4/BAT
JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="extract_unmapped_prok1" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh extract_unmapped $RESULT3/1st_completeness_prok .all \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function 2nd_megahit_prok {

mkdir $RESULT3/2nd_prok_assembly
source $HOME/apps/conda/bin/activate captus

MEM=1

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=${MEM}G \
              --job-name="2nd_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh megahit_REG $RESULT3/1st_completeness_prok _unmap_R $RESULT3/2nd_prok_assembly $MEM \
              | awk '{print $4}')
#a slightly larger file

}

function 2nd_completeness_prok {

function compile_index {
source $HOME/apps/conda/bin/activate Blast
mkdir $RESULT3/2nd_completeness_prok
cat $RESULT3/1st_prok*/*/*fa $RESULT3/2nd_prok*/*/*fa > $RESULT3/2nd_completeness_prok/all_contigs.tmp.fa
seqkit seq --remove-gaps -m 400 $RESULT3/2nd_completeness_prok/all_contigs.tmp.fa > $RESULT3/2nd_completeness_prok/all_contigs.rep.fa

#deduplicate
source $HOME/apps/conda/bin/activate metagenomics
#
vsearch --derep_fulllength $RESULT3/2nd_completeness_prok/all_contigs.rep.fa \
            --sizeout --relabel uniq \
            --maxseqlength 1000000 \
            --output $RESULT3/2nd_completeness_prok/all_contigs.fa
            
#rm -f $RESULT3/1st_prok_completeness/all_contigs.tmp.fa $RESULT3/1st_prok_completeness/all_contigs.rep.fa
#index
source $HOME/apps/conda/bin/activate snps_test
#
bwa index $RESULT3/2nd_completeness_prok/all_contigs.fa
}

compile_index

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="2nd_completeness_prok" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2/classified classified_ $RESULT3/2nd_completeness_prok $RESULT3/2nd_completeness_prok/all_contigs.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"

}

#TIARRA BIN PROK
function tiara_bin_prok {

#mkdir $RESULT5/1st_assembly_bin $RESULT5/2nd_assembly_bin 
source $HOME/apps/conda/bin/activate binning #incompatible with metagenomics
#first assembly
JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="tiara_bin_1st" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh tiara_bin $RESULT3/1st_prok_assembly $RESULT5/tiarra_prok_bin_1   \
              | awk '{print $4}')
echo "Job $JOB submitted"
JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=1G \
              --job-name="tiara_bin_1st" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh tiara_bin $RESULT3/2nd_prok_assembly $RESULT5/tiarra_prok_bin_2   \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#COMPILE TIARRA READS AND MAP BEFORE CONCOCT
function compile_index_MAP_prok {

function compile_index {
source $HOME/apps/conda/bin/activate Blast
mkdir $RESULT5/concoct_prok

ls $RESULT5/tiarra_*bin_*/bacteria_*.contigs.fa
cat $RESULT5/tiarra_*bin_*/bacteria_*.contigs.fa \
    $RESULT5/tiarra_*bin_*/archaea_*.contigs.fa  \
    $RESULT5/tiarra_*bin_*/prokarya_*.contigs.fa > $RESULT5/concoct_prok/all_contigs.tmp.fa
seqkit seq --remove-gaps -m 400 $RESULT3/2nd_completeness_prok/all_contigs.tmp.fa > $RESULT5/concoct_prok/all_contigs.rep.fa

#deduplicate
source $HOME/apps/conda/bin/activate metagenomics
#
vsearch --derep_fulllength $RESULT5/concoct_prok/all_contigs.rep.fa \
            --sizeout --relabel uniq \
            --maxseqlength 1000000 \
            --output $RESULT5/concoct_prok/prokarya_contigs.fa
            
#rm -f $RESULT3/1st_prok_completeness/all_contigs.tmp.fa $RESULT3/1st_prok_completeness/all_contigs.rep.fa
#index
source $HOME/apps/conda/bin/activate snps_test
#
bwa index $RESULT5/concoct_prok/prokarya_contigs.fa
}

#compile_index
mkdir $RESULT5/concoct_prok/prokarya
JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="compile_index_MAP_prok" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2/classified classified_ $RESULT5/concoct_prok/prokarya $RESULT5/concoct_prok/prokarya_contigs.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"
}
#CONCOCT

function concoct_bin_prok {

#https://concoct.readthedocs.io/en/latest/usage.html
source $HOME/apps/conda/bin/activate concoct_bin #incompatible with metagenomics
#MAX RSS=0.34G
JOB=$(sbatch  --cpus-per-task=8 \
              --mem=32G \
              --job-name="concoct_bin" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh concoct_bin $RESULT5/concoct_prok  $RESULT5/concoct_prok prokarya \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function BAT_classify_prok {

source $HOME/apps/conda/bin/activate hybpiper #diamond, pyrodigal, prodigal

#mkdir $RESULT4/BAT
#used 120G mem
JOB=$(sbatch  --cpus-per-task=8 \
              --mem=140G \
              --job-name="BAT_classify" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh BAT_classify $RESULT5/concoct_prok/prokarya_fasta_bins/  $NCBI_NR $RESULT5/BAT_prok \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#========================================================================================================================================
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

#mkdir $RESULT5/1st_assembly_bin $RESULT5/2nd_assembly_bin 
source $HOME/apps/conda/bin/activate binning #incompatible with metagenomics
#first assembly
JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="tiara_bin_1st" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh tiara_bin $RESULT3/1st_euk_assembly $RESULT5/tiarra_bin_1   \
              | awk '{print $4}')
echo "Job $JOB submitted"
#2nd assembly
JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="tiara_bin_2nd" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh tiara_bin $RESULT3/2nd_euk_assembly $RESULT5/tiarra_bin_2   \
              | awk '{print $4}')
echo "Job $JOB submitted"
#3RD assembly
JOB=$(sbatch --array=100-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="tiara_bin_3" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh tiara_bin $RESULT3/3rd_euk_assembly $RESULT5/tiarra_bin_3   \
              | awk '{print $4}')
echo "Job $JOB submitted"
}



function compile_index {

INDIR=$1
OUTDIR=$2

#get the contigs from tiarra_bin1 and tiarra_bin2
cat $INDIR/tiarra_bin*/eukarya_*.contigs.fa \
    $INDIR/tiarra_bin*/unknown_*.contigs.fa \
    $INDIR/tiarra_bin*/plastid_*.contigs.fa \
    $INDIR/tiarra_bin*/mitochondrion_*.contigs.fa > $OUTDIR/eukarya_contigs.rep.fa #unknown, eukaryotes, organelle

cat $INDIR/tiarra_bin*/bacteria_*.contigs.fa \
    $INDIR/tiarra_bin*/archaea_*.contigs.fa \
    $INDIR/tiarra_bin*/prokarya_*.contigs.fa > $OUTDIR/prokarya_contigs.rep.fa #bacteria, archaea and prokaryotes


#deduplicate
source $HOME/apps/conda/bin/activate metagenomics
# vsearch has a max len of 50000 and doesn't perform well with long sequences, max seq len 6 digits
vsearch --derep_fulllength $OUTDIR/eukarya_contigs.rep.fa \
            --sizeout --relabel uniq \
            --maxseqlength 1000000 \
            --output $OUTDIR/eukarya_contigs.fa

#vsearch --derep_fulllength $OUTDIR/prokarya_contigs.rep.fa \
#            --sizeout --relabel uniq \
#            --maxseqlength 1000000 \
#            --output $OUTDIR/prokarya_contigs.fa
            
#vsearch --derep_fulllength $OUTDIR/organelle_contigs.rep.fa \
#            --sizeout --relabel uniq \
#            --maxseqlength 1000000 \
#            --output $OUTDIR/organelle_contigs.fa
            
#alternative method: 
#dRep dereplicate $OUTDIR -g $OUTDIR/eukarya_contigs.rep.fa --set_recursion 100000 -d #checkM error, abandon

#index
source $HOME/apps/conda/bin/activate snps_test
#
bwa index $OUTDIR/eukarya_contigs.fa
#bwa index $OUTDIR/prokarya_contigs.fa
#bwa index $OUTDIR/organelle_contigs.fa
#bwa index $OUTDIR/all_contigs.fa

rm -f $OUTDIR/organelle_contigs.rep.fa $OUTDIR/eukarya_contigs.rep.fa $OUTDIR/prokarya_contigs.rep.fa $OUTDIR/all_contigs.fa
}

function bwa_map {

source $HOME/apps/conda/bin/activate metagenomics

mkdir $RESULT5/compiled/eukarya -p
mkdir $RESULT5/compiled/organelle -p
mkdir $RESULT5/compiled/prokarya -p

#actual memory ~6.5G
#eukaryo contigs compiled from classified and unclassified assemblies
#JOB=$(sbatch --array=97-102 \
#              --cpus-per-task=8 \
#              --mem=8G \
#              --job-name="bwa_map_euk_compiled" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT5/concoct_euk/eukarya $RESULT5/concoct_euk/eukarya_contigs.fa \
#              | awk '{print $4}')
#echo "Job $JOB submitted"
#eukaryo contigs compiled from classified and unclassified assemblies and dedup
ls $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa
JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="bwa_map_euk_compiled_dedup" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT5/concoct_euk/eukarya_dedup_map $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"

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
#JOB=$(sbatch --array=97-102 \
#              --cpus-per-task=8 \
#              --mem=8G \
#              --job-name="bwa_map_all" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT4/all $RESULT4/all_contigs.fa \
#              | awk '{print $4}')
#echo "Job $JOB submitted"
}

#FOR AFTER TIARRA, 05052026, NO SIZE SELECTION
function compile_index_MAP {

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="compile_index_MAP" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh compile_index_MAP $RESULT5 $RESULT5/concoct_SAMPLE $RESULT2 unclassified_ \
              | awk '{print $4}')

echo "Job $JOB submitted"
}

function concoct_bin {

#https://concoct.readthedocs.io/en/latest/usage.html
source $HOME/apps/conda/bin/activate concoct_bin #incompatible with metagenomics
#MAX RSS=0.34G
#JOB=$(sbatch  --cpus-per-task=8 \
#              --mem=1G \
#              --job-name="concoct_bin" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh concoct_bin $RESULT5/compiled  $RESULT5/concoct2 eukarya \
#              | awk '{print $4}')
#echo "Job $JOB submitted"

#JOB=$(sbatch  --cpus-per-task=8 \
#              --mem=32G \
#              --job-name="concoct_bin" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh concoct_bin $RESULT5/concoct_euk  $RESULT5/concoct_euk eukarya \
#              | awk '{print $4}')
#echo "Job $JOB submitted"

JOB=$(sbatch  --cpus-per-task=8 \
              --mem=32G \
              --job-name="concoct_bin" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh concoct_bin $RESULT5/concoct_euk  $RESULT5/concoct_euk dedup \
              | awk '{print $4}')
echo "Job $JOB submitted"
}


function concoct_per_sample {

#https://concoct.readthedocs.io/en/latest/usage.html
source $HOME/apps/conda/bin/activate concoct_bin #incompatible with metagenomics
#MAX RSS=0.34G
JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=1G \
              --job-name="concoct_per_sample" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh concoct_per_sample $RESULT5/concoct_SAMPLE  $RESULT5/concoct_SAMPLE  \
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
#used 120G mem
JOB=$(sbatch  --cpus-per-task=8 \
              --mem=140G \
              --job-name="BAT_classify" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh BAT_classify $RESULT5//concoct_euk/dedup_bins/  $NCBI_NR $RESULT5/BAT_euk \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function CAT_classify {

BIN=$1

source $HOME/apps/conda/bin/activate hybpiper #diamond, pyrodigal, prodigal

#mkdir $RESULT4/BAT
#used 120G mem
JOB=$(sbatch  --cpus-per-task=8 \
              --mem=140G \
              --job-name="CAT_classify_${BIN}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh CAT_classify $RESULT5/concoct2/eukarya_fasta_bins/${BIN}.fa  $NCBI_NR $RESULT6/CAT/${BIN} \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function CAT_classify_FILE {

INFILE=$1
PREFIX=$2

source $HOME/apps/conda/bin/activate hybpiper #diamond, pyrodigal, prodigal

#mkdir $RESULT4/BAT
#used 120G mem
JOB=$(sbatch  --cpus-per-task=8 \
              --mem=40G \
              --job-name="CAT_classify_${PREFIX}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh CAT_classify $INFILE  $NCBI_NR $RESULT6/CAT/${PREFIX} \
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

function extract_unmapped_2 {
#extract reads unmapped to the first round of megahit assembly
source $HOME/apps/conda/bin/activate snps_test 

#mkdir $RESULT4/BAT

JOB=$(sbatch  --array=100-102 \
              --cpus-per-task=8 \
              --mem=2G \
              --job-name="extract_unmapped_2" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh extract_unmapped $RESULT3/2nd_completeness .all \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function 2nd_megahit {

mkdir $RESULT3/2nd_euk_assembly
source $HOME/apps/conda/bin/activate captus

MEM=8

JOB=$(sbatch --array=97-101 \
              --cpus-per-task=8 \
              --mem=${MEM}G \
              --job-name="2nd_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh megahit_REG $RESULT4/all _unmap_R $RESULT3/2nd_euk_assembly $MEM \
              | awk '{print $4}')
#a slightly larger file
MEM=10

JOB=$(sbatch --array=102 \
              --cpus-per-task=8 \
              --mem=${MEM}G \
              --job-name="2nd_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh megahit_REG $RESULT4/all _unmap_R $RESULT3/2nd_euk_assembly $MEM \
              | awk '{print $4}')
echo "Job $JOB submitted"

}

function 3rd_megahit {

mkdir $RESULT3/3rd_euk_assembly
source $HOME/apps/conda/bin/activate captus

MEM=10

JOB=$(sbatch --array=100-102 \
              --cpus-per-task=8 \
              --mem=${MEM}G \
              --job-name="3rd_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh megahit_REG $RESULT3/2nd_completeness _unmap_R $RESULT3/3rd_euk_assembly $MEM \
              | awk '{print $4}')
echo "Job $JOB submitted"

}

#CHECK COMPLETENESS OF THE 1st MEGAHIT ASSEMBLY (tiarra seems to drop contigs < 3000, here i remove contigs < 1000)
function 1st_completeness {

function compile_index {
mkdir $RESULT3/1st_completeness
cat $RESULT3/1st_euk*/*/*fa > $RESULT3/1st_completeness/all_contigs.tmp.fa
seqkit seq --remove-gaps -m 1000 $RESULT3/1st_completeness/all_contigs.tmp.fa > $RESULT3/1st_completeness/all_contigs.rep.fa

#deduplicate
source $HOME/apps/conda/bin/activate metagenomics
#
vsearch --derep_fulllength $RESULT3/1st_completeness/all_contigs.rep.fa \
            --sizeout --relabel uniq \
            --maxseqlength 1000000 \
            --output $RESULT3/1st_completeness/all_contigs.fa
            
rm -f $RESULT3/1st_completeness/all_contigs.tmp.fa $RESULT3/1st_completeness/all_contigs.rep.fa
#index
source $HOME/apps/conda/bin/activate snps_test
#
bwa index $RESULT3/1st_completeness/all_contigs.fa
}

#compile_index


JOB=$(sbatch --array=100-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="1st_assem_completeness" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT3/1st_completeness $RESULT3/1st_completeness/all_contigs.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#CHECK COMPLETENESS OF THE 2ND MEGAHIT ASSEMBLY
function 2nd_completeness {

function compile_index {
  source $HOME/apps/conda/bin/activate Blast
  mkdir $RESULT3/2nd_completeness
  cat $RESULT3/1st_euk*/*/*fa $RESULT3/2nd_euk*/*/*fa > $RESULT3/2nd_completeness/all_contigs.tmp.fa #combine assembly from 1st and 2nd round
  seqkit seq --remove-gaps -m 1000 $RESULT3/2nd_completeness/all_contigs.tmp.fa > $RESULT3/2nd_completeness/all_contigs.rep.fa #remove contigs < 1000
  
  #deduplicate
  source $HOME/apps/conda/bin/activate metagenomics
  #this step removes contigs > 50000kb, so it gives an underestimation (if we get >90% mapping with this then basically good)
  vsearch --derep_fulllength $RESULT3/2nd_completeness/all_contigs.rep.fa \
              --sizeout --relabel uniq \
              --maxseqlength 1000000 \
              --output $RESULT3/2nd_completeness/all_contigs.fa
              
  rm -f $RESULT3/2nd_completeness/all_contigs.tmp.fa $RESULT3/2nd_completeness/all_contigs.rep.fa
  #index
  source $HOME/apps/conda/bin/activate snps_test
  #
  bwa index $RESULT3/2nd_completeness/all_contigs.fa
}

compile_index
JOB=$(sbatch --array=100-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="2nd_assem_completeness" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT3/2nd_completeness $RESULT3/2nd_completeness/all_contigs.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function 3rd_completeness {

mkdir $RESULT3/3rd_completeness

source $HOME/apps/conda/bin/activate snps_test

#CHECK FOR INDIVIDUAL ASSEMBLY INSTEAD OF COMPILED
JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="3rd_assem_completeness" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh compile_index_MAP $RESULT3 $RESULT3/3rd_completeness $RESULT2 unclassified_ \
              | awk '{print $4}')
#JOB2=$(sbatch --array=97-102 \
#              --cpus-per-task=8 \
#              --mem=8G \
#              --job-name="3rd_assem_completeness" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT3/3rd_completeness $RESULT3/3rd_completeness/all_contigs.fa \
#              | awk '{print $4}')
echo "Job $JOB submitted"
}


#EXTRACTING BAITS AFTER BAT CLASSIFICATION

function extract_baits {

#3041=Chlorophyta
#$SCRIPTS/Function_metagenomics.sh compile_baits $RESULT4/concoct_output/eukarya_fasta_bins $RESULT4/BAT/BAT.bin2classification.txt 3041 $RESULT4/BAT
#716546 =leotiomyceta
#$SCRIPTS/Function_metagenomics.sh compile_baits $RESULT4/concoct_output/eukarya_fasta_bins $RESULT4/BAT/BAT.bin2classification.txt 716546 $RESULT4/BAT
#3041=Chlorophyta
$SCRIPTS/Function_metagenomics.sh compile_baits $RESULT5/concoct2/eukarya_fasta_bins $RESULT5/BAT2/BAT.bin2classification.txt 3041 $RESULT5/BAT2
#716546 =leotiomyceta
$SCRIPTS/Function_metagenomics.sh compile_baits $RESULT5/concoct2/eukarya_fasta_bins $RESULT5/BAT2/BAT.bin2classification.txt 716546 $RESULT5/BAT2
}

#
function extract_algal {
#extract reads unmapped to the first round of megahit assembly
source $HOME/apps/conda/bin/activate snps_test 

#USE BOTH REFERENCE AND DE NOVO ASSEMBLY FOR READ CAPTURE
ALGBAITS=$RESULT5/BAT2/3041_baits.fa
REF=$RESULT2/algal_1/REF.fa
cat $ALGBAITS $Trebouxia > $REF

bwa index $REF
mkdir $RESULT2/algal_1

JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=2G \
              --job-name="extract_algal" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh extract_mapped $RESULT2/unclassified _unclassified_ $RESULT2/algal_1 $REF \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#ITERATION2
function extract_algal2 {

mkdir $RESULT2/algal_2
#extract reads unmapped to the first round of megahit assembly
source $HOME/apps/conda/bin/activate metagenomics 

#USE BOTH REFERENCE AND DE NOVO ASSEMBLY FOR READ CAPTURE
ALGBAITS=$RESULT2/algal_2/algal_baits.fa
REF=$RESULT2/algal_2/REF.fa

cat $RESULT3/algal_1/*/*.contigs.fa > $RESULT2/algal_2/tmp.fa
vsearch --derep_fulllength $RESULT2/algal_2/tmp.fa \
            --sizeout --relabel uniq \
            --maxseqlength 1000000 \
            --output $ALGBAITS
cat $ALGBAITS $Trebouxia > $REF
rm -f $RESULT2/algal_2/tmp.fa
bwa index $REF


JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=2G \
              --job-name="extract_algal2" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh extract_mapped $RESULT2/unclassified _unclassified_ $RESULT2/algal_2 $REF \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

##

function extract_fungal {
#extract reads unmapped to the first round of megahit assembly
source $HOME/apps/conda/bin/activate snps_test 

#USE BOTH REFERENCE AND DE NOVO ASSEMBLY FOR READ CAPTURE
FUNBAITS=$RESULT5/BAT2/716546_baits.fa
REF=$RESULT2/fungal_1/REF.fa
cat $FUNBAITS $O_arb $O_tro > $REF
#
bwa index $REF
mkdir $RESULT2/fungal_1

JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=4G \
              --job-name="extract_fungal" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh extract_mapped $RESULT2/unclassified _unclassified_ $RESULT2/fungal_1 $REF \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function megahit_algal1 {

mkdir $RESULT3/algal_1
source $HOME/apps/conda/bin/activate captus

MEM=8

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=${MEM}G \
              --job-name="algal_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh megahit_REG $RESULT2/algal_1 _R $RESULT3/algal_1 $MEM \
              | awk '{print $4}')
echo "Job $JOB submitted"
}
#==#
function megahit_algal2 {

mkdir $RESULT3/algal_2
source $HOME/apps/conda/bin/activate captus

MEM=8

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=${MEM}G \
              --job-name="algal_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh megahit_REG $RESULT2/algal_2 _R $RESULT3/algal_2 $MEM \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function megahit_fungal {

mkdir $RESULT3/algal_1
source $HOME/apps/conda/bin/activate captus

MEM=8

JOB=$(sbatch --array=97-102 \
              --cpus-per-task=8 \
              --mem=${MEM}G \
              --job-name="fungal_megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh megahit_REG $RESULT2/fungal_1 _R $RESULT3/fungal_1 $MEM \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function BUSCO_algal {

INFILE=$1

source $HOME/apps/conda/bin/activate Busco

name=$(echo $INFILE|rev|cut -f 1 -d '/'|rev)

JOB=$(sbatch  --cpus-per-task=8 \
              --mem=8G \
              --job-name="BUSCO_algal_${name}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh BUSCO_assess $INFILE $RESULT6 $BUSCO_chrolophyta_db \
              | awk '{print $4}')

echo "Job $JOB submitted"
}

function BUSCO_fungal {

INFILE=$1

source $HOME/apps/conda/bin/activate Busco

name=$(echo $INFILE|rev|cut -f 1 -d '/'|rev)

JOB=$(sbatch  --cpus-per-task=8 \
              --mem=12G \
              --job-name="BUSCO_fungal_${name}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh BUSCO_assess $INFILE $RESULT6/BUSCO_neoeuk $BUSCO_ascomycota_db \
              | awk '{print $4}')

echo "Job $JOB submitted"


}

function ITS_BLAST {

source $HOME/apps/conda/bin/activate Blast

JOB=$(sbatch  --array=0-67 \
              --cpus-per-task=4 \
              --mem=1G \
              --job-name="Blast_ITS" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh ITS_BLAST $RESULT5/concoct_euk/eukarya_dedup $RESULT6/ITS_BLAST $DB/sh_general_release_dynamic_19.02.2025_dev.fasta \
              | awk '{print $4}')

echo "Job $JOB submitted"
}

function 28S_BLAST {

source $HOME/apps/conda/bin/activate Blast

JOB=$(sbatch  --array=42-67 \
              --cpus-per-task=4 \
              --mem=1G \
              --job-name="Blast_28S" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh ITS_BLAST $RESULT5/concoct_euk/eukarya_dedup $RESULT6/28S_BLAST $DB/fungi.28SrRNA.fna \
              | awk '{print $4}')

echo "Job $JOB submitted"
}

function 18S_BLAST {

source $HOME/apps/conda/bin/activate Blast

JOB=$(sbatch  --array=42-67 \
              --cpus-per-task=4 \
              --mem=1G \
              --job-name="Blast_18S" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh ITS_BLAST $RESULT5/concoct_euk/eukarya_dedup $RESULT6/18S_BLAST $PR2 \
              | awk '{print $4}')

echo "Job $JOB submitted"
}


function funannotate_prepare {

source $HOME/apps/conda/bin/activate funannotate

JOB=$(sbatch  --array=1,2,4-7,9,11,16,22,25,29,30,32,37 \
              --cpus-per-task=4 \
              --mem=1G \
              --job-name="funannotate_prepare" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh funannotate_prepare $RESULT5/concoct2/eukarya_fasta_bins $RESULT6/Funannotate \
              | awk '{print $4}')

echo "Job $JOB submitted"


}

function funannotate_predict {

source $HOME/apps/conda/bin/activate funannotate

#JOB=$(sbatch  --array=1,2,4-7,9,11,16,22,25,29,30,32,37 \
#              --cpus-per-task=8 \
#              --mem=3G \
#              --job-name="funannotate_predict" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh funannotate_predict $RESULT6/Funannotate "varicellaria_rhodocarpa" fungus \
#              | awk '{print $4}')
#echo "Job $JOB submitted"

JOB=$(sbatch  --array=15,17,31,35 \
              --cpus-per-task=8 \
              --mem=3G \
              --job-name="funannotate_predict" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh funannotate_predict $RESULT6/Funannotate chlorella other \
              | awk '{print $4}')
echo "Job $JOB submitted"


}

function funannotate_iprscan {

source $HOME/apps/conda/bin/activate funannotate

JOB=$(sbatch  --array=1-7,9-13,16,18-30,32,33,36-39 \
              --cpus-per-task=16 \
              --mem=16G \
              --job-name="interproscan" \
              --partition long \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh interproscan $RESULT6/Funannotate \
              | awk '{print $4}')

echo "Job $JOB submitted"
}

function funannotate_anno {

source $HOME/apps/conda/bin/activate funannotate

JOB=$(sbatch  --array=8,14,34,40 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="funannotate_anno" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh funannotate_anno $RESULT6/Funannotate_eukarya \
              | awk '{print $4}')

echo "Job $JOB submitted"
}


function reduce_dup {

source $HOME/apps/conda/bin/activate redundans 

JOB=$(sbatch  --array=0-67 \
              --cpus-per-task=8 \
              --mem=3G \
              --job-name="reduce assemble redundancy" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh REDUNDANS_reduce $RESULT5/concoct_euk/eukarya_bins_old \
              | awk '{print $4}')

echo "Job $JOB submitted"

}

function MetaEUk_anno {

source $HOME/apps/conda/bin/activate metagenomics 

PFAMA_DB=/mnt/shared/scratch/zchen/Ochrolechia/MetaEuk_db/Pfam-A.seed
UniProt_DB=/mnt/shared/scratch/zchen/Ochrolechia/MetaEuk_db/UniProtKB
dbCAN2_DB=/mnt/shared/scratch/zchen/Ochrolechia/MetaEuk_db/dbCAN2
JOB=$(sbatch  --cpus-per-task=16 \
              --mem=128G \
              --job-name="metaeuk dbdowonload" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/dbCAN2 $dbCAN2_DB \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"

}

function interproscan_file {

source $HOME/apps/conda/bin/activate funannotate 

JOB=$(sbatch  --cpus-per-task=16 \
              --mem=32G \
              --job-name="interproscan_file" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh interproscan_file $RESULT6/MetaEuk/Pfam_A/annotate.fas $RESULT6/MetaEuk/Pfam_A \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"
}

#
function process_combined_bins {

cat /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/eukarya_dedup/14.fa /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/eukarya_dedup/29.fa > /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/eukarya_dedup/ochrolechia_1429.fa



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

#===IMPROVE EUK ASSEMBLY BY EXTRACTING READS UNMAPPED TO THE ASSEMBLY AND ASSEMBLE THE UNMAPPED READS AGAIN
#extract_unmapped_1
#2nd_megahit
#1st_completeness
#2nd_completeness #repeat and proceed when >80% reads are captured by the assembly
#===3RD ROUND: IMPROVE 100-102 ONLY
#extract_unmapped_2
#3rd_megahit
#3rd_completeness

#2ND SPLIT: PROK VS EUK
#tiara_bin #bin each assembly
#compile_index $RESULT5  $RESULT5/compiled #derep & index  #this one also include organelle in euk
#compile_index_MAP
#concoct_per_sample
#bwa_map #map to the reads to be binned, this is required by concoct

#3RD SPLIT: CONCOCT
#concoct_bin

#CLASSIFY BINS/ANNOTATION
#download_protein_db
#BAT_classify #trial with just 97-102
#extract_baits
#ITS_BLAST

#CAPTURING READS WITH BAITS
#==============ALGAL
#extract_algal
#megahit_algal1
#extract_algal2
#megahit_algal2
#CAT_classify 40
#CAT_classify 8
#CAT_classify 14
#CAT_classify 34

#==============FUNGAL
#extract_fungal
#megahit_fungal


#==BUSCO
#BUSCO_algal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/31.fa
#BUSCO_algal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/35.fa

function fungal_assess {
#BUSCO_fungal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/34.fa
#BUSCO_fungal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/8.fa
#BUSCO_fungal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/40.fa
#BUSCO_fungal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/14.fa
#BUSCO_fungal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/10.fa
#BUSCO_fungal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/36.fa
#for i in {0..6} {12..13} {16..29} {32..33} {37..39}
for i in {0..36}
  do
  #BUSCO_fungal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct2/eukarya_fasta_bins/${i}.fa
  BUSCO_fungal /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/dedup_bins/${i}.fa
  done
  }

#fungal_assess
#

#FUNANNOTATE ================================
                                            # 
#funannotate_prepare                        #
#funannotate_predict                        #
#funannotate_iprscan                        #
#funannotate_anno                           # 
                                            # 
#============================================

#PROKARYOTES ================================
                                            # 
#1st_completeness_prok                      #
#extract_unmapped_prok1                     #
#2nd_megahit_prok                           #
#2nd_completeness_prok                      #
#tiara_bin_prok                             #
#compile_index_MAP_prok                     #
#concoct_bin_prok                           #
#reduce_dup                                 #
#BAT_classify_prok                          #
                                            # 
#============================================

#EUKARYOTES COMPILED=========================
                                            # 
#bwa_map                                    #
#concoct_bin                                #
#reduce_dup                                 #
#BAT_classify                               #
#ITS_BLAST                                  #
#28S_BLAST                                  #
#18S_BLAST                                  #
#MetaEUk_anno
#interproscan_file                          #
#CAT_classify_FILE /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/eukarya_dedup/29.fa 29_dedup
#CAT_classify_FILE /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/eukarya_dedup/14.fa 14_dedup

                                            # 
#============================================
}

main
























