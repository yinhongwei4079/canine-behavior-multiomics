#!/usr/bin/env bash
# Run in the QIIME 2 environment before task 1 of the DADA2 array.
set -euo pipefail
: "${PROJECT:?Specify the project directory}"
dir="$PROJECT/processed/qiime_qc/OWN_POLICE_DOGS"
mkdir -p "$dir"
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path "$PROJECT/manifests/OWN_POLICE_DOGS_clean19_paired.tsv" \
  --input-format PairedEndFastqManifestPhred33V2 \
  --output-path "$dir/demux.qza"
qiime tools validate "$dir/demux.qza" --level max
qiime demux summarize --i-data "$dir/demux.qza" --o-visualization "$dir/demux.qzv"

