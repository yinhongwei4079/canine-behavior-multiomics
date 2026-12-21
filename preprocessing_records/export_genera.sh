#!/usr/bin/env bash
# Run from the repository root in the QIIME 2 environment after taxonomy assignment.
set -euo pipefail
: "${PROJECT:?Specify the project directory}"
artifact="$PROJECT/processed/taxonomy_silva1382/OWN_POLICE_DOGS/taxa-level-6.qza"
mkdir -p core/input
if [[ -e core/input/genus_counts.tsv ]]; then
  echo "Preserving existing count table. Use a new analysis directory." >&2
  exit 1
fi
dest="$(mktemp -d "$PROJECT/work/level6.XXXXXXXX")"
qiime tools export --input-path "$artifact" --output-path "$dest"
biom convert -i "$dest/feature-table.biom" -o core/input/genus_counts.tsv --to-tsv

