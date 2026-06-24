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
PFAMA_DB=/mnt/shared/scratch/zchen/Ochrolechia/MetaEuk_db/Pfam-A.seed
#LSU/28S: https://chatgpt.com/c/69fb2bf2-4784-83eb-8191-3b6e78df0e4d


#CONSTANTS
sratools=$HOME/apps/manual/sratoolkit.3.2.1-ubuntu64/bin
pip=$HOME/apps/env/easy353/bin/pip
STAR=$HOME/apps/RNA_polish/bin/STAR/bin/Linux_x86_64/STAR

#subdirectories
RESULT1=$WORKDIR/01_clean_fastp
RESULT2=$WORKDIR/02_KRAKEN #WITH BACTERIA/ARCHEA REF
RESULT3=$WORKDIR/03_MEGAHIT
RESULT4=$WORKDIR/04_COMPILE_BIN
RESULT5=$WORKDIR/05_BINNING #BINNING WITH 2nd ASSEMBLY
RESULT6=$WORKDIR/06_ANNOTAT

#######################
function setup_dir {

mkdir $WORKDIR
mkdir $RESULT1
mkdir $RESULT2
mkdir $RESULT3
mkdir $RESULT4/euk -p
mkdir $RESULT4/prok -p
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
#STEP 0: collect contigs

function compile_contigs_euk {

for i in {97..102}
do

cat $RESULT5/tiarra_*bin_*/unknown_${i}*.fa \
    $RESULT5/tiarra_*bin_*/plastid_${i}*.fa \
    $RESULT5/tiarra_*bin_*/mitochondrion_${i}*.fa \
    $RESULT5/tiarra_*bin_*/eukarya_${i}*.fa > $RESULT4/euk/${i}.fa

done
}

function compile_contigs_prok {

for i in {97..102}
do

cat $RESULT5/tiarra_*bin_*/prokarya_${i}*.fa \
    $RESULT5/tiarra_*bin_*/bacteria_${i}*.fa \
    $RESULT5/tiarra_*bin_*/archaea_${i}*.fa > $RESULT4/prok/${i}.fa


done
}

function reduce_dup_sample {

source $HOME/apps/conda/bin/activate redundans 

JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=3G \
              --job-name="reduce assemble redundancy" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh REDUNDANS_reduce $RESULT4/euk \
              | awk '{print $4}')

echo "Job $JOB submitted"

JOB=$(sbatch  --array=97-102 \
              --cpus-per-task=8 \
              --mem=3G \
              --job-name="reduce assemble redundancy" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh REDUNDANS_reduce $RESULT4/prok \
              | awk '{print $4}')

echo "Job $JOB submitted"

}

function reduce_dup {

source $HOME/apps/conda/bin/activate redundans 

INFILE=$1
OUTFILE=$2

redundans.py -f $INFILE \
             -o $OUTFILE \
             --identity 0.95 \
             --overlap 0.95 \
             -v 
}

function MetaEUk_euk {

source $HOME/apps/conda/bin/activate metagenomics 

PFAMA_DB=/mnt/shared/scratch/zchen/Ochrolechia/MetaEuk_db/Pfam-A.seed

for i in {97..102}
do

JOB=$(sbatch  --cpus-per-task=16 \
              --mem=4G \
              --job-name="metaeuk euk ${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT4/euk/dedup_${i}/scaffolds.reduced.fa $RESULT4/euk/dedup_${i} $PFAMA_DB \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"

done
}

function prodigal_prok {

source $HOME/apps/conda/bin/activate hybpiper 
mkdir $RESULT6/prok_compiled_reduce

PFAMA_DB=/mnt/shared/scratch/zchen/Ochrolechia/MetaEuk_db/Pfam-A.seed


JOB=$(sbatch  --cpus-per-task=8 \
              --mem=1G \
              --job-name="prodigal_prok" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh prodigal_anno $RESULT5/concoct_prok/dedup/scaffolds.reduced.fa $RESULT6/prok_compiled_reduce \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"

}

function interproscan_euk {

source $HOME/apps/conda/bin/activate funannotate 

for i in {97..102}
do

JOB=$(sbatch  --cpus-per-task=16 \
              --mem=16G \
              --job-name="interproscan_file_${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh interproscan_file $RESULT4/euk/dedup_${i}/annotate.fas $RESULT6/euk/dedup_${i} \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"

done
}

function interproscan_prok {

source $HOME/apps/conda/bin/activate funannotate 
#predict.proteins.faa is annotated with prodigal
#for i in {97..102}
#do

#INFILE=$RESULT4/prok/dedup_${i}/predict.proteins.faa

#sed -i 's/\*//g' $INFILE #need to remove * first. a formatting issue with prodigal

#JOB=$(sbatch  --cpus-per-task=16 \
#              --mem=16G \
#              --job-name="interproscan_file_${i}" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh interproscan_file $INFILE $RESULT6/prok/dedup_${i} \
#              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
#echo "Job $JOB submitted"

#done

INFILE=$RESULT6/prok_compiled_reduce/predict.proteins.faa

sed -i 's/\*//g' $INFILE #need to remove * first. a formatting issue with prodigal

JOB=$(sbatch  --cpus-per-task=16 \
              --mem=16G \
              --job-name="interproscan_file_${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh interproscan_file $INFILE $RESULT6/prok_compiled_reduce \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"
}

function extract_GH_contigs_euk {

echo 'EUREKA'

for i in {97..102}
do

  awk '/<protein>/,/<\/protein>/' $RESULT6/euk/dedup_${i}/interproscan_out2.xml |awk -v RS='</protein>' '/Glycosyl hydrolase/ {print $0 "</protein>"}'|grep -E '<xref id=|ac="' > $RESULT6/euk/dedup_${i}/GH.xml
  ./process_xml.py parse_GH_fam --infile $RESULT6/euk/dedup_${i}/GH.xml --outdir $RESULT6/euk/dedup_${i}
  cat $RESULT6/euk/dedup_${i}/output.csv |cut -d ',' -f 1|tail -n +2 > $RESULT6/euk/dedup_${i}/headings.txt
  source $HOME/apps/conda/bin/activate Blast
  seqkit grep -n -f $RESULT6/euk/dedup_${i}/headings.txt $RESULT4/euk/dedup_${i}/scaffolds.reduced.fa > $RESULT6/euk/dedup_${i}/GH_contigs.fa

done
}

function extract_GH_contigs_prok {

echo 'EUREKA'

#for i in {97..102}
#do

#  awk '/<protein>/,/<\/protein>/' $RESULT6/prok/dedup_${i}/interproscan_out2.xml |awk -v RS='</protein>' '/Glycosyl hydrolase/ {print $0 "</protein>"}'|grep -E '<xref id=|ac="' > $RESULT6/prok/dedup_${i}/GH.xml
#  ./process_xml.py parse_GH_fam_prok --infile $RESULT6/prok/dedup_${i}/GH.xml --outdir $RESULT6/prok/dedup_${i}
#  cat $RESULT6/prok/dedup_${i}/output.csv |cut -d ',' -f 1|tail -n +2 > $RESULT6/prok/dedup_${i}/headings.txt
#  source $HOME/apps/conda/bin/activate Blast
#  seqkit grep -n -f $RESULT6/prok/dedup_${i}/headings.txt $RESULT4/prok/dedup_${i}/scaffolds.reduced.fa > $RESULT6/prok/dedup_${i}/GH_contigs.fa

#done

  awk '/<protein>/,/<\/protein>/' $RESULT6/prok_compiled_reduce/interproscan_out2.xml |awk -v RS='</protein>' '/Glycosyl hydrolase/ {print $0 "</protein>"}'|grep -E '<xref id=|ac="' > $RESULT6/prok_compiled_reduce/GH.xml
  ./process_xml.py parse_GH_fam_prok --infile $RESULT6/prok_compiled_reduce/GH.xml --outdir $RESULT6/prok_compiled_reduce
  cat $RESULT6/prok_compiled_reduce/output.csv |cut -d ',' -f 1|tail -n +2 > $RESULT6/prok_compiled_reduce/headings.txt
  source $HOME/apps/conda/bin/activate Blast
  seqkit grep -n -f $RESULT6/prok_compiled_reduce/headings.txt $RESULT5/concoct_prok/dedup/scaffolds.reduced.fa > $RESULT6/prok_compiled_reduce/GH_contigs.fa
}

function CAT_classify_FILE {

source $HOME/apps/conda/bin/activate hybpiper #diamond, pyrodigal

#mkdir $RESULT4/BAT

for i in {97..102}
do

JOB=$(sbatch  --cpus-per-task=8 \
              --mem=40G \
              --job-name="CAT_classify_${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh CAT_classify $RESULT6/euk/dedup_${i}/GH_contigs.fa  $NCBI_NR $RESULT6/euk/dedup_${i}/ \
              | awk '{print $4}')
echo "Job $JOB submitted"

done
}

function CAT_classify_FILE_prok {

source $HOME/apps/conda/bin/activate hybpiper #diamond, pyrodigal

#mkdir $RESULT4/BAT

JOB=$(sbatch  --cpus-per-task=8 \
              --mem=160G \
              --job-name="CAT_classify_${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh CAT_classify $RESULT6/prok_compiled_reduce/GH_contigs.fa  $NCBI_NR $RESULT6/prok_compiled_reduce \
              | awk '{print $4}')
echo "Job $JOB submitted"

}

function MAPPING_euk {

#NEED THIS TO CALCULATE CPM

mkdir $RESULT3/4_euk_map_each

source $HOME/apps/conda/bin/activate snps_test

#CHECK FOR INDIVIDUAL ASSEMBLY INSTEAD OF COMPILED

#for i in {99..102}#

#do

#bwa index $RESULT4/euk/dedup_${i}/scaffolds.reduced.fa

#JOB=$(sbatch --array=$i \
#              --cpus-per-task=8 \
#              --mem=8G \
#              --job-name="map individual $i" \
#              --mail-user=zchen@rbge.org.uk \
#              --mail-type=END,FAIL \
#              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT3/4_euk_map_each $RESULT4/euk/dedup_${i}/scaffolds.reduced.fa \
#              | awk '{print $4}')
#echo "Job $JOB submitted"
#done

for i in {97..102}

do

JOB=$(sbatch --array=$i \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="map individual $i" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2 unclassified_ $RESULT4/euk $RESULT4/euk/${i}.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"
done

}

function MAPPING_prok {

#NEED THIS TO CALCULATE CPM

mkdir $RESULT5/concoct_prok/dedup_map

source $HOME/apps/conda/bin/activate snps_test

#CHECK FOR INDIVIDUAL ASSEMBLY INSTEAD OF COMPILED
#bwa index $RESULT5/concoct_prok/dedup/scaffolds.reduced.fa
for i in {97..102}

do



JOB=$(sbatch --array=$i \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="prok map individual $i" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh bwa_map $RESULT2/classified classified_ $RESULT5/concoct_prok/dedup_map $RESULT5/concoct_prok/dedup/scaffolds.reduced.fa \
              | awk '{print $4}')
echo "Job $JOB submitted"
done

}

#######
#some quick work for the two bins
function MetaEUk_bins {

source $HOME/apps/conda/bin/activate metagenomics 

PFAMA_DB=/mnt/shared/scratch/zchen/Ochrolechia/MetaEuk_db/Pfam-A.seed

for i in 14 29
do

JOB=$(sbatch  --cpus-per-task=16 \
              --mem=4G \
              --job-name="metaeuk euk ${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/eukarya_dedup/${i}.fa $RESULT6/euk/bin_${i} $PFAMA_DB \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"

done
}

function interproscan_bin {

source $HOME/apps/conda/bin/activate funannotate 

for i in 14 29
do

JOB=$(sbatch  --cpus-per-task=16 \
              --mem=16G \
              --job-name="interproscan_file_${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh interproscan_file $RESULT6/euk/bin_${i}/annotate.fas $RESULT6/euk/bin_${i} \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"

done
}

function extract_GH_contigs_bin {

echo 'EUREKA'

for i in 14 29
do

  awk '/<protein>/,/<\/protein>/' $RESULT6/euk/bin_${i}/interproscan_out2.xml |awk -v RS='</protein>' '/Glycosyl hydrolase/ {print $0 "</protein>"}'|grep -E '<xref id=|ac="' > $RESULT6/euk/bin_${i}/GH.xml
  ./process_xml.py parse_GH_fam --infile $RESULT6/euk/bin_${i}/GH.xml --outdir $RESULT6/euk/bin_${i}
  cat $RESULT6/euk/bin_${i}/output.csv |cut -d ',' -f 1|tail -n +2 > $RESULT6/euk/bin_${i}/headings.txt
  #source $HOME/apps/conda/bin/activate Blast
  #seqkit grep -n -f $RESULT6/euk/dedup_${i}/headings.txt $RESULT4/euk/dedup_${i}/scaffolds.reduced.fa > $RESULT6/euk/dedup_${i}/GH_contigs.fa

done
}

function extract_GH_mapping_info {

for i in 14 29
do
  for sample in 97 98 99 100 101 102
  do
   for contig in $(cat $RESULT6/euk/bin_${i}/output.csv |cut -d ',' -f 1)
     do 
     grep -w $contig $RESULT5/concoct_euk/eukarya/${sample}.coverage.txt
     done >$RESULT5/concoct_euk/eukarya/${sample}.bin_${i}_GH_coverage.txt
   done
done
}

### 
#for all contigs compiled and reduced duplicate
function MetaEUk_compiled {

source $HOME/apps/conda/bin/activate metagenomics 

PFAMA_DB=/mnt/shared/scratch/zchen/Ochrolechia/MetaEuk_db/Pfam-A.seed

JOB=$(sbatch  --cpus-per-task=16 \
              --mem=4G \
              --job-name="metaeuk euk ${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/dedup_contigs.fa $RESULT6/euk_contig_compiled_reduce $PFAMA_DB \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"

}

function interproscan_compiled {

source $HOME/apps/conda/bin/activate funannotate 

JOB=$(sbatch  --cpus-per-task=16 \
              --mem=16G \
              --job-name="interproscan_file_${i}" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh interproscan_file $RESULT6/euk_contig_compiled_reduce/annotate.fas $RESULT6/euk_contig_compiled_reduce \
              | awk '{print $4}')

#$SCRIPTS/Function_metagenomics.sh MetaEUk_anno $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa $RESULT6/MetaEuk/Pfam_A $PFAMA_DB \
echo "Job $JOB submitted"
}

function extract_GH_contigs_compiled {

echo 'EUREKA'

  awk '/<protein>/,/<\/protein>/' $RESULT6/euk_contig_compiled_reduce/interproscan_out2.xml |awk -v RS='</protein>' '/Glycosyl hydrolase/ {print $0 "</protein>"}'|grep -E '<xref id=|ac="' > $RESULT6/euk_contig_compiled_reduce/GH.xml
  ./process_xml.py parse_GH_fam --infile $RESULT6/euk_contig_compiled_reduce/GH.xml --outdir $RESULT6/euk_contig_compiled_reduce
  cat $RESULT6/euk_contig_compiled_reduce/output.csv |cut -d ',' -f 1|tail -n +2 > $RESULT6/euk_contig_compiled_reduce/headings.txt
  source $HOME/apps/conda/bin/activate Blast
  seqkit grep -n -f $RESULT6/euk_contig_compiled_reduce/headings.txt  $RESULT5/concoct_euk/euk_contig_compiled_reduce/scaffolds.reduced.fa > $RESULT6/euk_contig_compiled_reduce/GH_contigs.fa

}

function CAT_classify_compiled {

source $HOME/apps/conda/bin/activate hybpiper #diamond, pyrodigal

#mkdir $RESULT4/BAT

JOB=$(sbatch  --cpus-per-task=8 \
              --mem=40G \
              --job-name="CAT_classify_dedup" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/Function_metagenomics.sh CAT_classify $RESULT6/euk_contig_compiled_reduce/GH_contigs.fa $NCBI_NR $RESULT6/euk_contig_compiled_reduce/ \
              | awk '{print $4}')
echo "Job $JOB submitted"

}

function extract_rc {

coverage_dir=$1
contigs=$2
PREFIX=$3

files=()
for sample in {97..102}
do
  for contig in $(cat $contigs|cut -d ',' -f 1)
  do
    grep -w $contig $coverage_dir/${sample}.coverage.txt
  done > $coverage_dir/${sample}.${PREFIX}_coverage.txt
  files+=("$coverage_dir/${sample}.GH_coverage.txt")
done

paste "${files[@]}" > $coverage_dir/compiled.${PREFIX}_coverage.txt
}

function extract_rc_master {

#EXTRACT coverage for GH contigs
#extract_rc $RESULT5/concoct_euk/dedup/ $RESULT6/euk_contig_compiled_reduce/output.csv GH
#EXTRACT coverage for bin26 contigs
#grep '>' $RESULT5/concoct_euk/dedup_bins/26.fa|cut -d '>' -f 2 > tmp.txt
extract_rc $RESULT5/concoct_euk/dedup/ tmp.txt bin26

#EXTRACT coverage for bin36 contigs
#grep '>' $RESULT5/concoct_euk/dedup_bins/36.fa|cut -d '>' -f 2 > tmp.txt
#extract_rc $RESULT5/concoct_euk/dedup/ tmp.txt bin36

#EXTRACT coverage for GH in proks
#extract_rc $RESULT5/concoct_prok/dedup_map $RESULT6/prok_compiled_reduce/output.csv GH

rm tmp.txt
}
#EXECUTE =============================================================

#==================PFAM=========================
#this is done with individual samples          #
#compile_contigs_euk                           #
#compile_contigs_prok                          #
#reduce_dup                                    #
#MetaEUk_euk                                   #
#interproscan_euk                              #
#extract_GH_contigs_euk                        #
#CAT_classify_FILE                             #
#MAPPING_euk                                   #
#MAPPING_prok                                  #
                                               #
#MetaEUk_bins                                  #
#interproscan_bin                              #
#extract_GH_contigs_bin                        #
#extract_GH_mapping_info                       #
                                               #
#this is done with all samples compiled euk    #
#MetaEUk_compiled                              #
#interproscan_compiled                         #
#extract_GH_contigs_compiled                   #
#CAT_classify_compiled                         #
#extract_rc_master                             #
                                               #
#all compiled prok                             #
#reduce_dup $RESULT5/concoct_prok/prokarya_contigs.fa $RESULT5/concoct_prok/dedup
#MAPPING_prok                                  #
#prodigal_prok                                 #
#interproscan_prok                             #
#extract_GH_contigs_prok                       #
CAT_classify_FILE_prok                        #
#extract_rc $RESULT5/concoct_prok/dedup_map $RESULT6/prok_compiled_reduce/output.csv GH
#==================PFAM=========================

} 

main