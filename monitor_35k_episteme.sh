#!/bin/bash

# ==============================================================================
#                               CONFIGURATION
# ==============================================================================

BASE_MINKNOW_DIR="/var/lib/minknow/data/PNP68_PNP69/PNP69"

WORK_DIR=$(pwd)
REF_INDEX="$WORK_DIR/all_constructs_trimmed.mmi"
CHUNK_DIR="$WORK_DIR/02_mapping_chunks"
LOCAL_READS_DIR="$WORK_DIR/01_reads"

# ==============================================================================
#                           AUTO-DISCOVERY LOGIC
# ==============================================================================

echo "-----------------------------------------------------"
echo " MGF Batch Processor (35k) – Existing FASTQs FIRST"
echo "-----------------------------------------------------"

# 1. Wait for base directory
while [ ! -d "$BASE_MINKNOW_DIR" ]; do
    echo "Waiting for base directory..."
    sleep 5
done

# 2. Find newest run folder
RUN_DIR=""
while [ -z "$RUN_DIR" ]; do
    LATEST=$(ls -td "$BASE_MINKNOW_DIR"/*/ 2>/dev/null | head -1)
    if [ -n "$LATEST" ]; then
        RUN_DIR="$LATEST"
        echo "Found Run Directory: $RUN_DIR"
    else
        echo "Waiting for run directory..."
        sleep 5
    fi
done

# 3. Locate fastq_pass
WATCH_DIR="${RUN_DIR}fastq_pass"
while [ ! -d "$WATCH_DIR" ]; do
    echo "Waiting for fastq_pass folder..."
    sleep 5
done

echo "-----------------------------------------------------"
echo " LOCKED ON TARGET: $WATCH_DIR"
echo "-----------------------------------------------------"

# ==============================================================================
#                               PREP
# ==============================================================================

mkdir -p "$CHUNK_DIR" "$LOCAL_READS_DIR"

if [ ! -f "$REF_INDEX" ]; then
    echo "ERROR: Reference index not found: $REF_INDEX"
    exit 1
fi

# ==============================================================================
#                     PROCESS EXISTING FASTQ FILES
# ==============================================================================

echo "-----------------------------------------------------"
echo " Processing existing FASTQ / FASTQ.GZ files"
echo "-----------------------------------------------------"

find "$WATCH_DIR" -type f \( -name "*.fastq" -o -name "*.fastq.gz" \) | while read fullpath; do

    BARCODE_ID=$(basename "$(dirname "$fullpath")")
    FILENAME=$(basename "$fullpath")

    # Skip unclassified reads
    [[ "$BARCODE_ID" == "unidentified" ]] && continue

    LOCAL_BARCODE_DIR="$LOCAL_READS_DIR/$BARCODE_ID"
    mkdir -p "$LOCAL_BARCODE_DIR"

    LOCAL_FILE="$LOCAL_BARCODE_DIR/$FILENAME"

    # Skip if already copied
    if [[ -f "$LOCAL_FILE" ]]; then
        echo "Skipping (already processed): $BARCODE_ID/$FILENAME"
        continue
    fi

    echo "Processing: $BARCODE_ID/$FILENAME"

    # Safe copy
    cp "$fullpath" "$LOCAL_FILE"

    BAM_FILE="$CHUNK_DIR/${BARCODE_ID}_${FILENAME}.bam"

    # Mapping
    minimap2 -t 8 -ax map-ont --secondary=no "$REF_INDEX" "$LOCAL_FILE" 2>/dev/null \
      | samtools view -@ 8 -bS - > "$BAM_FILE"

    # Update dashboard
    python live_dashboard_35k_lsk.py "$BAM_FILE" "$BARCODE_ID"

    # Cleanup
    rm "$BAM_FILE"

done

echo "-----------------------------------------------------"
echo " EXISTING FILE PROCESSING COMPLETE"
echo "-----------------------------------------------------"

# ==============================================================================
#                  OPTIONAL: LIVE MONITORING (KEEP IF NEEDED)
# ==============================================================================

echo "Switching to live monitoring for new FASTQs..."

inotifywait -m -r -e close_write -e moved_to --format "%w%f" "$WATCH_DIR" | while read fullpath; do

    [[ "$fullpath" != *.fastq && "$fullpath" != *.fastq.gz ]] && continue

    BARCODE_ID=$(basename "$(dirname "$fullpath")")
    FILENAME=$(basename "$fullpath")

    [[ "$BARCODE_ID" == "unidentified" ]] && continue

    LOCAL_BARCODE_DIR="$LOCAL_READS_DIR/$BARCODE_ID"
    mkdir -p "$LOCAL_BARCODE_DIR"

    LOCAL_FILE="$LOCAL_BARCODE_DIR/$FILENAME"

    [[ -f "$LOCAL_FILE" ]] && continue

    echo "New file detected: $BARCODE_ID/$FILENAME"

    cp "$fullpath" "$LOCAL_FILE"

    BAM_FILE="$CHUNK_DIR/${BARCODE_ID}_${FILENAME}.bam"

    minimap2 -t 8 -ax map-ont --secondary=no "$REF_INDEX" "$LOCAL_FILE" 2>/dev/null \
      | samtools view -@ 8 -bS - > "$BAM_FILE"

    python live_dashboard_35k_lsk.py "$BAM_FILE" "$BARCODE_ID"

    rm "$BAM_FILE"

done

