#!/usr/bin/env bash

set -euo pipefail

# WP2 folder (this script is in WP2/scripts/)
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW="$ROOT/refs/raw"

mkdir -p "$RAW"

download () {
    url="$1"
    output="$2"

    echo
    echo "=================================================="
    echo "Downloading: $output"
    echo "=================================================="

    if [ -s "$output" ]; then
        echo "File already exists: $output"
    else
        wget -c "$url" -O "$output"
    fi

    echo "Checking gzip integrity..."
    gzip -t "$output"

    echo "OK: $output"
}


# ============================================================
# HUMAN
#
# Human dataset analysed by SAMap:
# 221024LimbCellranger3annotated_filtered_adjusted_skm_lineage_raw_counts_20260817.h5ad
# 36,601 genes (var 'Accession' = Ensembl gene IDs), i.e. the 10x reference
# refdata-gex-GRCh38-2020-A, built from GENCODE v32 (= Ensembl 98).
#
# GENCODE transcripts (all biotypes, including lncRNAs), as for mouse.
# ============================================================

download \
"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.transcripts.fa.gz" \
"$RAW/Homo_sapiens.GRCh38.GENCODEv32.transcripts.fa.gz"


# ============================================================
# MOUSE
#
# Publication:
# mm10 + GENCODE vM12
# GRCm38.p5
# ============================================================

download \
"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M12/gencode.vM12.transcripts.fa.gz" \
"$RAW/Mus_musculus.GRCm38.GENCODEvM12.transcripts.fa.gz"


# ============================================================
# ZEBRAFISH
#
# Latest numbered Ensembl release:
# Ensembl 116
# Assembly GRCz11
# ============================================================

download \
"https://ftp.ensembl.org/pub/release-116/fasta/danio_rerio/cdna/Danio_rerio.GRCz11.cdna.all.fa.gz" \
"$RAW/Danio_rerio.GRCz11.Ensembl116.cdna.all.fa.gz"


echo
echo "=================================================="
echo "ALL DOWNLOADS COMPLETE"
echo "=================================================="

