#!/bin/bash
#SBATCH --job-name='COMPARE_REF'
#SBATCH --cpus-per-task=1     # Request 4 CPUs per task
#SBATCH --mem=4G            # we don't need much memory for this
#SBATCH --mail-user=zchen@rbge.org.uk
#SBATCH --mail-type=END,FAIL

#fastANI -q /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_arborea.fasta \
#        -r /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta \
#        -o /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/fastANI_OUT.txt \
#        --visualize

#fastANI -q /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_arborea.fasta \
#        -r /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta \
#        -o /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/fastANI_OUT.txt 

fastANI -q /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/dedup_bins/4.fa \
        -r /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta \
        -o /mnt/shared/scratch/zchen/Ochrolechia/06_ANNOTAT/fastANI_O_trochophora_4.txt 

fastANI -q /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/dedup_bins/36.fa \
        -r /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta \
        -o /mnt/shared/scratch/zchen/Ochrolechia/06_ANNOTAT/fastANI_O_trochophora_36.txt 
        
fastANI -q /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/dedup_bins/26.fa \
        -r /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta \
        -o /mnt/shared/scratch/zchen/Ochrolechia/06_ANNOTAT/fastANI_O_trochophora_26.txt 
        
fastANI -q /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/dedup_bins/26.fa \
        -r /mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/dedup_bins/36.fa \
        -o /mnt/shared/scratch/zchen/Ochrolechia/06_ANNOTAT/fastANI_36_26.txt 

fastANI -q //mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/dedup_bins/16.fa \
        -r /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta \
        -o /mnt/shared/scratch/zchen/Ochrolechia/06_ANNOTAT/fastANI_O_trochophora_16.txt 
        
fastANI -q //mnt/shared/scratch/zchen/Ochrolechia/05_BINNING/concoct_euk/dedup_bins/12.fa \
        -r /mnt/shared/scratch/zchen/Ochrolechia/k2_fungi_db/Ochrolechia_ref/O_trochophora.fasta \
        -o /mnt/shared/scratch/zchen/Ochrolechia/06_ANNOTAT/fastANI_O_trochophora_12.txt 