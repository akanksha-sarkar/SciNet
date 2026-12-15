#!/usr/bin/env bash
# Run the random-walk experiment set on every prepared domain (inputs/<domain>/).
# Each domain's outputs go to <experiment>/results/domains/<domain>/ (and figures/...).
# A failing stage is logged and skipped; later stages of the same domain still run.
#
#   bash run_all.sh                      # all domains in DOMAINS below
#   bash run_all.sh immunology surfactants
#
# Logs: logs/<domain>.log, plus one summary line per stage in logs/stages.tsv.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
EXP="$(dirname "$HERE")"
BASE="$EXP/signaling-innovation-errw"
WEIGHTED="$EXP/signaling-innovation-errw-weighted"
DIRECTED="$EXP/signaling-innovation-errw-directed"
FIRST_VISIT="$EXP/signaling-innovation-errw-first-visit"
LOGS="$HERE/logs"
mkdir -p "$LOGS"

# smallest first, so problems show up early
DOMAINS=(collective-dynamics gene-regulatory-networks gwas-drug-targets surfactants
         superconductivity scientific-computing moire-materials immunology
         llm-post-training arxivdigestables)
[ $# -gt 0 ] && DOMAINS=("$@")

stage() {  # stage <domain> <label> <dir> <cmd...>
  local d="$1" label="$2" dir="$3"; shift 3
  local t0=$(date +%s)
  echo "### [$(date '+%F %T')] $d :: $label" >> "$LOGS/$d.log"
  (cd "$dir" && SCINET_DOMAIN="$d" "$@") >> "$LOGS/$d.log" 2>&1
  local rc=$?
  printf '%s\t%s\t%s\t%ss\n' "$d" "$label" "$rc" "$(( $(date +%s) - t0 ))" >> "$LOGS/stages.tsv"
  echo "$d :: $label -> rc=$rc ($(( $(date +%s) - t0 ))s)"
}

for d in "${DOMAINS[@]}"; do
  : > "$LOGS/$d.log"
  if [ "$d" = "signaling-alpha" ]; then       # tie-break sensitivity: literature side only
    stage "$d" base/table1 "$BASE" python3 run.py table1
    continue
  fi
  stage "$d" base/run      "$BASE"     python3 run.py table1 sweep fit corr
  stage "$d" base/order    "$BASE"     python3 order.py
  stage "$d" weighted/run  "$WEIGHTED" python3 run.py table1 sweep fit corr order
  stage "$d" weighted/frozen "$WEIGHTED" python3 frozen.py
  stage "$d" directed/run  "$DIRECTED" python3 run.py table1 sweep fit corr order
  stage "$d" directed/frozen "$DIRECTED" python3 frozen_directed.py
  stage "$d" directed/recent "$DIRECTED" python3 recent.py
  stage "$d" first_visit   "$FIRST_VISIT" python3 first_visit.py
done
echo "done"
