#!/usr/bin/env bash
# CRAM, matching FASTA, SVD prefix (.mu/.UD/.bed), output prefix; all supplied by config.
set -euo pipefail
if [[ $# -ne 4 ]]; then
    echo 'Usage: run_verifybamid.sh CRAM FASTA SVD_PREFIX OUTPUT_PREFIX' >&2
    exit 2
fi
mkdir -p "$(dirname "$4")"
verifybamid2 --BamFile "$1" --Reference "$2" --SVDPrefix "$3" --NumPC 4 --NumThread 1 --Output "$4"
