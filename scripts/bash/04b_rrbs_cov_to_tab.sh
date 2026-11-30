#!/usr/bin/env bash
# =============================================================================
# MethylBench - RRBS: Bismark coverage files to methylation tables
# =============================================================================
# Converts the per-strand Bismark coverage files of the RRBS samples (output of
# 04_methylseq.sh, *.bismark.cov.gz) into the space-separated tables read by
# readRRBSTab() in scripts/R/utils/helpers.R (*.methylation.tab).
#
#   Bismark coverage (input):  chr  start  end  percent_meth  count_meth  count_unmeth
#   Methylation table (output): chr  start  coverage  count_unmeth  fraction_meth
#
# Positions stay 1-based and per strand; the two strands of each CpG are
# combined when the tables are read (readPlatformCalls). The tables contain
# the same counts as the Bismark files and were used to build the matrices of
# the manuscript.
#
# Usage:
#   bash scripts/bash/04b_rrbs_cov_to_tab.sh <file_list.txt> [output_dir]
#
#   file_list.txt  one path to a *.bismark.cov.gz file per line
#   output_dir     optional; default: directory of each input file
# =============================================================================

set -euo pipefail

FILE_LIST="${1:?ERROR: file list required as \$1}"
OUTPUT_DIR="${2:-}"

[ -f "${FILE_LIST}" ] || { echo "ERROR: file list not found: ${FILE_LIST}" >&2; exit 1; }
[ -z "${OUTPUT_DIR}" ] || mkdir -p "${OUTPUT_DIR}"

while read -r cov_file; do
    [ -n "${cov_file}" ] || continue
    [ -f "${cov_file}" ] || { echo "ERROR: input not found: ${cov_file}" >&2; exit 1; }

    out_dir="${OUTPUT_DIR:-$(dirname "${cov_file}")}"
    # Sample name = file name up to the first dot (Blood1.bismark.cov.gz -> Blood1).
    sample=$(basename "${cov_file}" | cut -d '.' -f1)
    out_file="${out_dir%/}/${sample}.methylation.tab"

    echo "Converting ${cov_file} -> ${out_file}"
    zcat "${cov_file}" | awk '{print $1, $2, $5 + $6, $6, $4 / 100}' > "${out_file}"
done < "${FILE_LIST}"
