#!/bin/bash
# Download genome FASTA, protein FASTA and GFF3 for each accession in species.tsv (NCBI Datasets API).
cd "$(dirname "$0")/data"
tail -n +2 ../species.tsv | cut -f4 | while read acc; do
  [ -s "$acc.zip" ] && continue
  curl -s -f --retry 3 --max-time 1200 -o "$acc.zip.part" "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$acc/download?include_annotation_type=GENOME_FASTA,PROT_FASTA,GENOME_GFF" && mv "$acc.zip.part" "$acc.zip"
  echo "$(date +%T) $acc $(stat -c %s $acc.zip 2>/dev/null)"
done
echo DONE
