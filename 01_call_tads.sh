#!/usr/bin/env bash
# ==============================================================================
# 01_call_tads.sh — Call TADs from Juicer .hic files using Arrowhead
#
# Runs Arrowhead TAD calling at multiple resolutions on the combined and
# per-replicate .hic files. Requires juicer_tools.jar and Java.
#
# Usage: bash 01_call_tads.sh
#
# Input:  .hic files from Juicer pipeline
# Output: TAD calls in BED-like format (one file per resolution)
# ==============================================================================
set -euo pipefail

# ---------- Configuration ----------------------------------------------------
# Juicer tools JAR (on CHPC cluster)
JUICER_TOOLS="/mnt/scratch/user/gloeb/juicer/scripts/juicer_tools.jar"

# Input .hic files
COMBINED_HIC="/mnt/scratch/user/gloeb/YA15371/juicer_run/aligned/inter_30.hic"
REP1_HIC="/mnt/scratch/user/gloeb/YA15371/rep1_juicer_run/aligned/inter_30.hic"
REP2_HIC="/mnt/scratch/user/gloeb/YA15371/rep2_juicer_run/aligned/inter_30.hic"

# Output directory
OUTPUT_DIR="/mnt/scratch/user/gloeb/YA15371/tad_calls"

# Resolutions to call TADs at (in bp)
RESOLUTIONS=(5000 10000 25000 50000)

# ---------- Setup -------------------------------------------------------------
echo "============================================"
echo "  TAD Calling with Arrowhead"
echo "============================================"
echo ""

module load CBI openjdk/25.0.2
mkdir -p "$OUTPUT_DIR"

# ---------- Call TADs ---------------------------------------------------------
call_tads() {
    local hic_file="$1"
    local label="$2"
    local resolution="$3"
    local outdir="${OUTPUT_DIR}/${label}_${resolution}bp"

    if [ ! -f "$hic_file" ]; then
        echo "  [SKIP] ${label}: .hic file not found at ${hic_file}"
        return
    fi

    echo "  Calling TADs: ${label} at ${resolution}bp resolution..."
    mkdir -p "$outdir"

    java -jar "$JUICER_TOOLS" arrowhead \
        --threads 8 \
        -r "$resolution" \
        -k KR \
        "$hic_file" \
        "$outdir"

    # Count TADs called
    if [ -f "${outdir}/${resolution}_blocks.bedpe" ]; then
        local ntads=$(wc -l < "${outdir}/${resolution}_blocks.bedpe")
        echo "  [OK] ${label} ${resolution}bp: ${ntads} TADs called"
    else
        echo "  [WARN] ${label} ${resolution}bp: no output file found"
    fi
}

# Combined dataset
for res in "${RESOLUTIONS[@]}"; do
    call_tads "$COMBINED_HIC" "combined" "$res"
done

# Per-replicate (if available)
for res in "${RESOLUTIONS[@]}"; do
    call_tads "$REP1_HIC" "rep1" "$res"
    call_tads "$REP2_HIC" "rep2" "$res"
done

# ---------- Summary ----------------------------------------------------------
echo ""
echo "============================================"
echo "  TAD calls saved to: ${OUTPUT_DIR}"
echo ""
echo "  Next: Run 02_enhancer_tad_overlap.py"
echo "============================================"
