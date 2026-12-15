#!/usr/bin/env bash
# Negative-reinforcement experiment on every domain; logs/<domain>.log
cd "$(dirname "$0")" && mkdir -p logs
for d in signaling immunology moire-materials llm-post-training gwas-drug-targets surfactants \
         superconductivity scientific-computing collective-dynamics gene-regulatory-networks arxivdigestables; do
  t0=$(date +%s)
  SCINET_DOMAIN=$d python3 negative.py > logs/$d.log 2>&1
  echo "$d rc=$? $(( $(date +%s) - t0 ))s"
done
