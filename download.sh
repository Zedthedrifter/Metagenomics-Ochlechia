#!/bin/bash


function download_sample {
OUTDIR=$1
# Base URL for the Trimmed directory
BASE_URL="https://cgr.liv.ac.uk/illum/SSP200810_fd9101b1d12eb571/Trimmed"

# Output directory (change as needed)
mkdir -p "$OUTDIR"

# Loop through sample numbers 97 to 102
for i in {97..102}; do
    SAMPLE_URL="${BASE_URL}/Sample_${i}/"
    echo "Downloading sample $i from $SAMPLE_URL"

    # Download all .fastq.gz files from the sample directory.
    # Options explained:
    #   -r          : recursive (follow links)
    #   -np         : no parent – stay inside the given directory
    #   -nd         : no directory tree – save all files in the current (OUTDIR) folder
    #   -A '*.fastq.gz' : only accept files ending with .fastq.gz
    #   -nc         : no clobber – don't overwrite existing files
    #   -P "$OUTDIR": save files directly in OUTDIR
    wget -r -np -nd -nc -A '*.fastq.gz' -P "$OUTDIR" "$SAMPLE_URL" --no-check-certificate

    # Small delay to be polite to the server
    sleep 2
done

echo "All downloads completed. Files are in $OUTDIR"
}

download_sample $SCRATCH/Ochrolechia/fastq_downloads
