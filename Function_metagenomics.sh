#!/bin/bash

##########################################################################################################

#FUNCTION FASTP CLEAN
function fastp_qc {

#SKIP TRIM ADAPTOR
#annotion
INDIR=$1
OUTDIR=$2
SAMPLE=$3

#deal with paired reads

fastp -i ${INDIR}/${SAMPLE}_R1.fq.gz -I ${INDIR}/${SAMPLE}_R2.fq.gz \
      -o ${OUTDIR}/${SAMPLE}_R1.fq.gz   -O ${OUTDIR}/${SAMPLE}_R2.fq.gz \
      --unpaired1 ${OUTDIR}/${SAMPLE}_unpaired1.fq.gz \
      --unpaired2 ${OUTDIR}/${SAMPLE}_unpaired2.fq.gz \
      -h ${OUTDIR}/${SAMPLE}.html \
      --json ${OUTDIR}/${SAMPLE}.json \
      --detect_adapter_for_pe \
      --qualified_quality_phred 20 \
      --unqualified_percent_limit 40\
      -c \
      --cut_front \
      --cut_front_mean_quality 20 \
      --cut_tail \
      --cut_front_mean_quality 20 \
      --cut_right \
      --cut_right_window_size 4 \
      --cut_right_mean_quality 20 \
      --length_required 36 \
      --trim_poly_g \
      --thread 8 \
      > ${OUTDIR}/${SAMPLE}.fastp.log

#DEAL WITH SINGLE READS
cat ${OUTDIR}/${SAMPLE}_unpaired*.fq.gz ${INDIR}/${SAMPLE}_R0.fq.gz > ${OUTDIR}/tmp_${SAMPLE}_single.fq.gz

fastp -i ${OUTDIR}/tmp_${SAMPLE}_single.fq.gz  \
      -o ${OUTDIR}/${SAMPLE}_R0.fq.gz    \
      -h ${OUTDIR}/${SAMPLE}.R0.html \
      --json ${OUTDIR}/${SAMPLE}.json \
      --detect_adapter_for_pe \
      --qualified_quality_phred 20 \
      --unqualified_percent_limit 40\
      -c \
      --cut_front \
      --cut_front_mean_quality 20 \
      --cut_tail \
      --cut_front_mean_quality 20 \
      --cut_right \
      --cut_right_window_size 4 \
      --cut_right_mean_quality 20 \
      --length_required 36 \
      --trim_poly_g \
      --thread 8 \
      > ${OUTDIR}/${SAMPLE}.fastp.log



rm -f ${OUTDIR}/${SAMPLE}_unpaired*.fq.gz ${OUTDIR}/${SAMPLE}.json ${OUTDIR}/tmp_${SAMPLE}_single.fq.gz ${OUTDIR}/${SAMPLE}.fastp.log
#GENERATE fastqc report. optional
#fastqc ${OUTDIR}/${SAMPLE}_R1.fq.gz ${OUTDIR}/${SAMPLE}_R2.fq.gz ${OUTDIR}/${SAMPLE}_R0.fq.gz

# Enable 5' trimming (LEADING equivalent)
# Quality threshold for 5' trim
# Enable 3' trimming (TRAILING equivalent)
# Quality threshold for 3' trim
# Enable sliding window trim (SLIDINGWINDOW equivalent)
# Window size = 4
# Mean quality threshold = 15
# MINLEN equivalent
#--trim_poly_g                    force polyG tail trimming, by default trimming is automatically enabled for Illumina NextSeq/NovaSeq data
}

#the most basic option
function kraken_build {

OUTDIR=$1

mkdir $OUTDIR
kraken2-build --standard --threads 24 --use-ftp --db $OUTDIR
}

#ALTERNATIVELY, DOWNLOAD SPECIFIC LIBRARIES

function kraken_build_specific_library {

DBNAME=$1

kraken2-build --download-taxonomy --use-ftp --db $DBNAME --threads 24
#
#To download and install any one of reference libraries, as i don't need human
kraken2-build --download-library fungi --use-ftp --db $DBNAME --threads 24
#kraken2-build --download-library bacteria --use-ftp --db $DBNAME --threads 24

# using a fa file from private fa file (need to fix taxid format)
#kraken2-build --add-to-library myfile.fa --db $DBNAME

#Once your library is finalized, you need to build the database. This can be done with the command:
kraken2-build --build --db $DBNAME --threads 24

#added manually curated fa files: names reformatted: kraken:taxid|$TAXID|
#kraken2-build --add-to-library /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta --db $DBNAME
#kraken2-build --add-to-library /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_arborea.fasta --db $DBNAME
#kraken2-build --add-to-library /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/Varicellaria_rhodocarpa.fasta --db $DBNAME
}

function kraken_classify {

INDIR=$1
OUTDIR=$2
DB=$3
SAMPLE=$4

echo "RUNNING KRAKEN2 ON SAMPLE $SAMPLE"


kraken2 --paired ${INDIR}/${SAMPLE}_R1.fq.gz ${INDIR}/${SAMPLE}_R2.fq.gz \
        --gzip-compressed \
        --db $DB \
        --threads 16 \
        --output $OUTDIR/${SAMPLE}.stdout \
        --classified-out $OUTDIR/${SAMPLE}_classified#.fq \
        --unclassified-out $OUTDIR/${SAMPLE}_unclassified#.fq \
       --report $OUTDIR/${SAMPLE}.report \
       --confidence 0.0 

#COMPRESS
gzip $OUTDIR/${SAMPLE}_classified_1.fq
gzip $OUTDIR/${SAMPLE}_classified_2.fq
gzip $OUTDIR/${SAMPLE}_unclassified_1.fq
gzip $OUTDIR/${SAMPLE}_unclassified_2.fq
}

function kraken_classify_single {

INDIR=$1
OUTDIR=$2
DB=$3
SAMPLE=$4

echo "RUNNING KRAKEN2 ON SAMPLE $SAMPLE"


kraken2 ${INDIR}/${SAMPLE}_R0.fq.gz  \
        --gzip-compressed \
        --db $DB \
        --threads 8 \
        --output $OUTDIR/${SAMPLE}.stdout \
        --classified-out $OUTDIR/${SAMPLE}_classified_R0.fq \
        --unclassified-out $OUTDIR/${SAMPLE}_unclassified_R0.fq \
        --report $OUTDIR/${SAMPLE}_R0.report \
        --confidence 0.1 
        
gzip $OUTDIR/${SAMPLE}_classified_R0.fq
gzip $OUTDIR/${SAMPLE}_unclassified_R0.fq
}

function bracken_abundance {

INDIR=$1
OUTDIR=$2
KRAKEN_DB=$3
SAMPLE=$4

#COMBINE REPORT FOR PAIRED AND SINGLE READS
combine_kreports.py -r $INDIR/${SAMPLE}.report $INDIR/${SAMPLE}_R0.report  -o $INDIR/${SAMPLE}.kreport
#BRACKEN
bracken -d ${KRAKEN_DB} \
        -i $INDIR/${SAMPLE}.kreport \
        -o $OUTDIR/${SAMPLE}.bracken \
        -r 100 \
        -l O \
        -t 0
}

#MAPPING AND SPLITTING INTO BINS
function bwa_map {

INDIR=$1
REG=$2
OUTDIR=$3
REF=$4
SAMPLE=$5

echo 'RUNNING BWA MAPPING ON' ${SAMPLE}
bwa mem $REF \
        ${INDIR}/${SAMPLE}_${REG}1.fq.gz \
        ${INDIR}/${SAMPLE}_${REG}2.fq.gz \
        -t 8 \
        -k 20 |\
        samtools view -Sbh -@ 8 -o $OUTDIR/${SAMPLE}.all.bam



#MAPPED READS
#add heading manually to bwa outputs
  samtools view $OUTDIR/${SAMPLE}.all.bam -Sbh -F 4 -f 3 -@ 8 \
 |samtools addreplacerg \
         -r "ID:${SAMPLE}" \
         -r "SM:${SAMPLE}" \
         -r "LB:${SAMPLE}" \
         -r "PL:ILLUMINA" \
         -O bam \
         -o - \
         - \
 | samtools sort  -@ 8 -o $OUTDIR/${SAMPLE}.sorted.bam

#INDEX
echo 'RUNNING SAMTOOLS INDEXING ON' ${SAMPLE}
samtools index $OUTDIR/${SAMPLE}.sorted.bam
#rm $OUTDIR/${SAMPLE}.all.bam

}

function megahit_paired {

INDIR=$1
REGEXP=$2
OUTDIR=$3
SAMPLE=$4

#ANALYSIS
ls $INDIR/${SAMPLE}${REGEXP}1.fq.gz

mkdir $OUTDIR/${SAMPLE}_tmp
rm -rf $OUTDIR/${SAMPLE}

megahit  -1 $INDIR/${SAMPLE}${REGEXP}1.fq.gz \
         -2 $INDIR/${SAMPLE}${REGEXP}2.fq.gz \
         --out-dir $OUTDIR/${SAMPLE}\
         --out-prefix ${SAMPLE} \
         --min-contig-len 400 \
         --tmp-dir $OUTDIR/${SAMPLE}_tmp \
         --k-list 49,69,89,109,129 \
         --no-mercy \
         --prune-level 2\
         --memory 16 \
         
rm -rf $OUTDIR/${SAMPLE}_tmp
}

function euk_megahit {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

#ANALYSIS
ls $INDIR/${SAMPLE}_unclassified_1.fq.gz

mkdir $OUTDIR/${SAMPLE}_euk_tmp
rm -rf $OUTDIR/${SAMPLE}

megahit  -1 $INDIR/${SAMPLE}_unclassified_1.fq.gz \
         -2 $INDIR/${SAMPLE}_unclassified_2.fq.gz \
         -r $INDIR/${SAMPLE}_unclassified_R0.fq.gz \
         --out-dir $OUTDIR/${SAMPLE}_euk \
         --out-prefix ${SAMPLE}_euk \
         --min-contig-len 400 \
         --tmp-dir $OUTDIR/${SAMPLE}_euk_tmp \
         --k-list 49,69,89,109,129 \
         --no-mercy \
         --prune-level 2\
         --memory 16 \
         
rm -rf $OUTDIR/${SAMPLE}_euk_tmp

}

#prokaryotes
function prok_megahit {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

#ANALYSIS
ls $INDIR/${SAMPLE}_classified_1.fq.gz

mkdir $OUTDIR/${SAMPLE}_prok_tmp
rm -rf $OUTDIR/${SAMPLE}

megahit  -1 $INDIR/${SAMPLE}_classified_1.fq.gz \
         -2 $INDIR/${SAMPLE}_classified_2.fq.gz \
         -r $INDIR/${SAMPLE}_classified_R0.fq.gz \
         --out-dir $OUTDIR/${SAMPLE}_prok \
         --out-prefix ${SAMPLE}_prok \
         --min-contig-len 400 \
         --tmp-dir $OUTDIR/${SAMPLE}_prok_tmp \
         --k-list 49,69,89,109,129 \
         --no-mercy \
         --prune-level 2\
         --memory 50 \
         
rm -rf $OUTDIR/${SAMPLE}_prok_tmp

}

#BINNING
function tiara_bin {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

tiara -i $INDIR/${SAMPLE}_euk/${SAMPLE}_euk.contigs.fa \
      -o $OUTDIR/${SAMPLE}_euk.tiara \
      --probabilities \
      --verbose \
      --to_fasta all \
      -t 8 

}

#CONCOCT
function concoct_bin {

INDIR=$1
OUTDIR=$2
PREFIX=$3

cut_up_fasta.py $INDIR/${PREFIX}_contigs.fa \
                -c 10000 \
                -o 0 \
                --merge_last \
                -b $OUTDIR/${PREFIX}_10K.bed \
                > $OUTDIR/${PREFIX}_10K.fa

#Generate table with coverage depth information per sample and subcontig. This step assumes the directory ‘mapping’ contains sorted and indexed bam files where each sample has been mapped against the original contigs:

concoct_coverage_table.py $OUTDIR/${PREFIX}_10K.bed \
                          $INDIR/${PREFIX}/*.sorted.bam > $OUTDIR/${PREFIX}_coverage_table.tsv
#Run concoct:

concoct --composition_file $OUTDIR/${PREFIX}_10K.fa \
        --coverage_file $OUTDIR/${PREFIX}_coverage_table.tsv \
        --threads 8 \
        -b $OUTDIR/concoct_output/${PREFIX}

#Merge subcontig clustering into original contig clustering:

merge_cutup_clustering.py $OUTDIR/concoct_output/${PREFIX}_clustering_gt1000.csv > $OUTDIR/concoct_output/${PREFIX}_clustering_merged.csv

#Extract bins as individual FASTA:

mkdir $OUTDIR/concoct_output/${PREFIX}_fasta_bins
extract_fasta_bins.py $INDIR/${PREFIX}_contigs.fa $OUTDIR/concoct_output/${PREFIX}_clustering_merged.csv --output_path $OUTDIR/concoct_output/${PREFIX}_fasta_bins
}

#for CAT classification
function download_protein_db {

OUTDIR=$1

#Genome Taxonomy Database (GTDB) proteins.
#wget tbb.bio.uu.nl/tina/CAT_pack_prepare/20231120_CAT_gtdb.tar.gz --no-check-certificate -P $OUTDIR
wget tbb.bio.uu.nl/tina/CAT_pack_prepare/20241212_CAT_nr.tar.gz  --no-check-certificate -P $OUTDIR #NCBI.NR
cd $OUTDIR
tar -xvzf $OUTDIR/20231120_CAT_gtdb.tar.gz 
}

function BAT_classify {

INDIR=$1
DB=$2
OUTDIR=$3

mkdir -p $OUTDIR/TMP

#the db is a CAT/DIAMOND GTDB DB downloaded in previous step
CAT_pack bins  --bin_fasta $INDIR \
               --database_folder $DB/db \
               --taxonomy_folder $DB/tax \
               --bin_suffix fa \
               --out_prefix $OUTDIR/BAT \
               --tmpdir $OUTDIR/TMP \
               --aligner DIAMOND \
               --force
}

#TRY BLASTP MYSELF
function diamond_blastp {

INFILE=$1
DB=$2
OUTDIR=$3

#make db
makeblastdb -in $DB -dbtype prot -out tmp

diamond blastp -q $INFILE \
               -d tmp \
               --top 11 \
               --matrix BLOSUM62 --evalue 0.001 -o /mnt/shared/scratch/zchen//Ochrolechia/04_BINNING/BAT/BAT.concatenated.alignment.diamond -p 128 --block-size 12.0 --index-chunks 1 --tmpdir /mnt/shared/scratch/zchen//Ochrolechia/04_BINNING/BAT/TMP/ --compress 0 --quiet
}

#
function extract_unmapped {

INDIR=$1
REGEXP=$2
SAMPLE=$3
OUTDIR=$INDIR
#UNMAPPED READS
samtools view $INDIR/${SAMPLE}${REGEXP}.bam -Sbh -f 4 -@ 8 \
 |samtools addreplacerg \
         -r "ID:${SAMPLE}" \
         -r "SM:${SAMPLE}" \
         -r "LB:${SAMPLE}" \
         -r "PL:ILLUMINA" \
         - \
         -O bam \
         -o $OUTDIR/${SAMPLE}.unmap.bam
#CONVERT TO FASTQ
samtools fastq -1 $OUTDIR/${SAMPLE}_unmap_R1.fq -2 $OUTDIR/${SAMPLE}_unmap_R2.fq $OUTDIR/${SAMPLE}.unmap.bam
gzip $OUTDIR/${SAMPLE}_unmap_R1.fq $OUTDIR/${SAMPLE}_unmap_R2.fq
rm -f $OUTDIR/${SAMPLE}.unmap.bam
}
#================================================================================
#USER INPUTS
MY_FUNCTION=$1 #YOU don't need this line. just a reminder of what the first variable means
#GET SAMPLE
SAMPLE=${SLURM_ARRAY_TASK_ID}
echo "Processing SAMPLE $SAMPLE"
# Check command-line argument and call the function
case "$1" in
    download_protein_db)
        download_protein_db $2 # 
        ;;
    extract_unmapped)
        extract_unmapped $2 $3 $SAMPLE # 
        ;;
    kraken_build_specific_library)
        kraken_build_specific_library $2 # 
        ;;
    kraken_classify)
        kraken_classify $2 $3 $4 $SAMPLE # 
        ;;
    bracken_abundance)
        bracken_abundance $2 $3 $4 $SAMPLE # 
        ;;
    tiara_bin)
        tiara_bin $2 $3 $SAMPLE # 
        ;;
    kraken_classify_single)
        kraken_classify_single $2 $3 $4 $SAMPLE # 
        ;;
    concoct_bin)
        concoct_bin $2 $3 $4 # 
        ;;
    BAT_classify)
        BAT_classify $2 $3 $4 # 
        ;;
    bwa_map)
        bwa_map $2 $3 $4 $5 $SAMPLE # 
        ;;
    ragtag_scaffolding)
        ragtag_scaffolding $2 $3 $4 $SAMPLE # 
        ;;
    euk_megahit)
        euk_megahit $2 $3 $SAMPLE # 
        ;;
    prok_megahit)
        prok_megahit $2 $3 $SAMPLE # 
        ;;
    megahit_paired)
        megahit_paired $2 $3 $4 $SAMPLE # 
        ;;
    fastp_qc)
        fastp_qc $2 $3 $SAMPLE # 
        ;;
    *)
        echo "Unknown function: $1: Usage: $0 {download_protein_db|kraken_build_specific_library|kraken_classify|bracken_abundance|tiara_bin|kraken_classify_single|concoct_bin|BAT_classify|bwa_map} [args]"
        exit 1
        ;;
esac