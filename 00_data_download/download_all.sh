#!/bin/bash
cd /root/workspace/.tmp/geo
for gse in GSE19188 GSE30219 GSE72094 GSE117570; do
  pre="${gse%???}nnn"
  curl -sL --max-time 1800 -o "${gse}_matrix.txt.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/${pre}/${gse}/matrix/${gse}_series_matrix.txt.gz"
  sz=$(stat -c%s "${gse}_matrix.txt.gz" 2>/dev/null || echo 0)
  if gzip -t "${gse}_matrix.txt.gz" 2>/dev/null && ! grep -q "Object not found" <(zcat "${gse}_matrix.txt.gz" 2>/dev/null); then
    echo "$gse OK size=$sz"
  else
    echo "$gse BAD size=$sz"
  fi
done
echo "ALL_FINISHED"
