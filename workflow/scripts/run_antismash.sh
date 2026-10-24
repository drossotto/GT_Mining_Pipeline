#!/bin/bash

# Run antiSMASH 8.0 from a family-specific Apptainer image

# Usage: run_antismash.sh <image.sif> <antismash_data_dir> <cpus> <genome.gff> <genome.fna> <outdir>

set -euo pipefail

image="$(realpath "$1")"; data_dir="$(realpath "$2")"; cpus="$3"
gff="$(realpath "$4")"; fna="$(realpath "$5")"
mkdir -p "$6"; outdir="$(realpath "$6")"

export APPTAINER_NO_MOUNT_FUSETMP=1
export APPTAINER_DISABLE_OVERLAY=1

tmp_passwd=$(mktemp)
trap 'rm -f "$tmp_passwd"' EXIT
echo "$(whoami):x:$(id -u):$(id -g)::$HOME:/bin/bash" > "$tmp_passwd"

apptainer exec \
    --bind "$tmp_passwd:/etc/passwd" \
    --bind "$data_dir:/app/venv/lib/python3.11/site-packages/antismash/modules/nrps_pks/data" \
    "$image" \
    bash -c "source /app/venv/bin/activate && antismash \
        --cpus $cpus \
        --genefinding-gff3 '$gff' \
        --genefinding-tool none \
        --hmmdetection-strictness loose \
        --cb-knownclusters \
        --cb-general \
        --cb-subclusters \
        --summary-gbk \
        --region-gbks \
        --output-dir '$outdir' \
        --logfile '$outdir/antismash.log' \
        '$fna'"