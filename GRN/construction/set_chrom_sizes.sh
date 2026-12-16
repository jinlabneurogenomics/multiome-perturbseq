#!/usr/bin/env bash
# =============================================================================
# Pre-populate chromsizes.tsv so SCENIC+'s broken download_genome_annotations
# rule doesn't fail on the NCBI eutils lookup for "GRCm39" (which doesn't
# resolve to an Id).
#
# Strategy:
#   - First, run scenicplus's own download once: it will FAIL to find Id and
#     leave us with only genome_annotation.tsv (Ensembl-sourced, which works).
#   - We then write chromsizes.tsv from our local ref/mm39.chrom.sizes.
#   - With both outputs present, Snakemake skips the rule on next submission.
# =============================================================================
set -euo pipefail

WORK_DIR="${GRN_WORK_DIR:-/path/to/work}"
OUTS_DIR="${WORK_DIR}/scplus_output/outs"
REF_CHROMSIZES="${WORK_DIR}/ref/mm39.chrom.sizes"
GENOME_ANNOT_TSV="${OUTS_DIR}/genome_annotation.tsv"
CHROMSIZES_TSV="${OUTS_DIR}/chromsizes.tsv"

mkdir -p "${OUTS_DIR}"

# 1. Get genome_annotation.tsv via scenicplus's downloader
#    The same call as the Snakefile rule; it errors on NCBI but writes the
#    Ensembl annotation just before. We re-extract that with a small Python wrapper.
if [ ! -s "${GENOME_ANNOT_TSV}" ]; then
    echo "=== Downloading mm39 gene annotation from Ensembl ==="
    python << PYEOF
import sys
import pandas as pd
from scenicplus.data_wrangling.gene_search_space import (
    download_gene_annotation_and_chromsizes,
)

# This call:
#   - downloads gene annotation from Ensembl/biomart (works)
#   - tries NCBI eutils for chromsizes (fails for "GRCm39")
#   - returns (annot_df,) on chromsize failure, falling back without UCSC mapping
result = download_gene_annotation_and_chromsizes(
    species="mmusculus",
    biomart_host="http://ensembl.org/",
)
# Tuple or single depending on whether chromsizes step succeeded.
annot = result[0] if isinstance(result, tuple) else result
annot.to_csv("${GENOME_ANNOT_TSV}", sep="\t", index=False)
print(f"Wrote {annot.shape[0]} annotation rows to ${GENOME_ANNOT_TSV}")
PYEOF
else
    echo "genome_annotation.tsv already exists"
fi

# 2. Convert Ensembl-style chromosome names ("1", "MT", "X") to UCSC-style
#    ("chr1", "chrM", "chrX") in genome_annotation.tsv. The Ensembl download
#    in step 1 produces Ensembl-style names because NCBI eutils failed to
#    resolve "GRCm39" and the UCSC conversion step was skipped. Our regions
#    and chromsizes are UCSC-style, so the intersection in get_search_space
#    would otherwise be empty.
#
#    Idempotent: detects already-converted files via the first data row.
echo "=== Ensuring UCSC-style chromosomes in ${GENOME_ANNOT_TSV} ==="
FIRST_CHROM=$(awk -F'\t' 'NR==2{print $1; exit}' "${GENOME_ANNOT_TSV}")
if [[ "${FIRST_CHROM}" =~ ^chr ]]; then
    echo "Already UCSC-style (first chromosome: ${FIRST_CHROM}). Skipping conversion."
else
    echo "Converting from Ensembl-style (first chromosome: ${FIRST_CHROM}) to UCSC..."
    TMP_OUT="${GENOME_ANNOT_TSV}.ucsc.tmp"
    awk 'BEGIN{FS=OFS="\t"}
         NR==1 { print; next }
         {
             if ($1 == "MT") $1 = "chrM"
             else if ($1 ~ /^([0-9]+|X|Y)$/) $1 = "chr" $1
             print
         }' "${GENOME_ANNOT_TSV}" > "${TMP_OUT}"
    mv "${TMP_OUT}" "${GENOME_ANNOT_TSV}"
    echo "First chromosome after conversion: $(awk -F'\t' 'NR==2{print $1; exit}' "${GENOME_ANNOT_TSV}")"
fi

# 3. Build chromsizes.tsv from local mm39.chrom.sizes
# scenicplus's get_search_space expects 3 columns: Chromosome, Start, End
# (Start always 0; End is the chromosome length).
echo "=== Building chromsizes.tsv from ${REF_CHROMSIZES} ==="
{
    echo -e "Chromosome\tStart\tEnd"
    awk 'BEGIN{OFS="\t"} {print $1, 0, $2}' "${REF_CHROMSIZES}"
} > "${CHROMSIZES_TSV}"

echo "Wrote ${CHROMSIZES_TSV}:"
head -5 "${CHROMSIZES_TSV}"
echo "..."
wc -l "${CHROMSIZES_TSV}"

echo ""
echo "Both files present:"
ls -lh "${GENOME_ANNOT_TSV}" "${CHROMSIZES_TSV}"
echo ""

