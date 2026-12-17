#!/usr/bin/env bash
# Structure-based annotation of E. coli dark-matter proteins.
# Requires: conda env "foldseek" (mamba create -n foldseek -c conda-forge -c bioconda foldseek)
set -euo pipefail
UA="Mozilla/5.0 (compatible; research-script)"   # AFDB 403s without a UA
mkdir -p af_models foldseek_db tmp
while IFS=$'\t' read -r acc gene b len tier pe tm; do
  [ "$acc" = "acc" ] && continue
  curl -sL -A "$UA" -o "af_models/${gene}_${acc}.pdb" \
    "https://alphafold.ebi.ac.uk/files/AF-${acc}-F1-model_v6.pdb" || true
done < data/dark_set.tsv
source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate foldseek
foldseek databases PDB foldseek_db/pdb tmp --threads 10
FMT="query,target,fident,alnlen,evalue,bits,prob,alntmscore,qcov,tcov,theader"
foldseek easy-search af_models foldseek_db/pdb results_pdb.tsv tmp \
  --threads 10 -s 9.5 -e 1e-3 --max-seqs 2000 --format-output "$FMT"
foldseek easy-search af_models foldseek_db/pdb results_relaxed.tsv tmp \
  --threads 10 -s 9.5 -e 1000 --max-seqs 4000 --alignment-type 1 \
  --tmscore-threshold 0.5 --format-output "$FMT"
