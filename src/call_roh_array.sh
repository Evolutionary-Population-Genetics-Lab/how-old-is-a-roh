#!/bin/bash
# Calls ROH with PLINK and RZooRoH on the simulated SNP array of one chromosome-1 simulation.
# Usage: bash src/call_roh_array.sh SIMULATION_DIR
#   SIMULATION_DIR is chr1_<scenario>_s<replicate>/ (output of src/procesar_trees.py); it must contain
#   vcf/gen<g>_chip.vcf.gz. Optional environment variables: GENS="10 20 30" (generations to call; default: all the
#   array VCFs in the folder), TMPDIR (scratch space; default /tmp).
# Writes (replacing existing files):
#   SIMULATION_DIR/calls/plink.tsv     columns gen ind start end (bp)
#   SIMULATION_DIR/calls/rzooroh.tsv   columns gen ind start end class rate (bp; class k has rate 2^k)
# PLINK: --homozyg-window-snp 30 --homozyg-window-het 1 --homozyg-snp 30 --homozyg-kb 300 --homozyg-density 30
# --homozyg-gap 1000 (one heterozygote allowed per window, the standard setting).
# RZooRoH (src/rzooroh_array.R): 10 HBD classes with rates 2, 4, ..., 1024 plus a non-HBD class; segments < 300 kb
# are dropped, the same minimum as for PLINK.
# Requires plink (1.9), Rscript with RZooRoH.
set -euo pipefail
D=${1:?usage: bash call_roh_array.sh SIMULATION_DIR}
S=$(cd "$(dirname "$0")" && pwd)
T=$(mktemp -d "${TMPDIR:-/tmp}/call_roh_array.XXXXXX"); trap 'rm -rf "$T"' EXIT
mkdir -p "$D/calls"
printf 'gen\tind\tstart\tend\n' > "$T/plink.tsv"
printf 'gen\tind\tstart\tend\tclass\trate\n' > "$T/rzooroh.tsv"

if [ -n "${GENS:-}" ]; then files=(); for g in $GENS; do files+=("$D/vcf/gen${g}_chip.vcf.gz"); done
else files=("$D"/vcf/gen*_chip.vcf.gz); fi

for v in "${files[@]}"; do
  [ -f "$v" ] || { echo "missing $v" >&2; exit 1; }
  b=$(basename "$v" .vcf.gz); g=$(echo "$b" | sed 's/gen\([0-9]*\).*/\1/')
  plink --vcf "$v" --double-id --allow-extra-chr --set-missing-var-ids @:# --make-bed --out "$T/$b" > /dev/null 2>&1
  plink --bfile "$T/$b" --allow-extra-chr --homozyg --homozyg-window-snp 30 --homozyg-window-het 1 --homozyg-snp 30 \
    --homozyg-kb 300 --homozyg-density 30 --homozyg-gap 1000 --out "$T/$b" > /dev/null 2>&1 ||
    { echo "PLINK failed on $b" >&2; exit 1; }
  awk -v g="$g" 'NR>1{print g "\t" $2 "\t" $7 "\t" $8}' "$T/$b.hom" >> "$T/plink.tsv"
  plink --bfile "$T/$b" --allow-extra-chr --recode A-transpose --out "$T/$b" > /dev/null 2>&1
  Rscript "$S/rzooroh_array.R" "$T/$b" "$g" > "$T/${b}_r.log" 2>&1 ||
    { echo "RZooRoH failed on $b:" >&2; tail -5 "$T/${b}_r.log" >&2; exit 1; }
  [ -f "$T/${b}_rzooroh.tsv" ] && cat "$T/${b}_rzooroh.tsv" >> "$T/rzooroh.tsv"
  rm -f "$T/$b".{bed,bim,fam,traw}
  echo "gen $g done" >&2
done
mv "$T/plink.tsv" "$D/calls/plink.tsv"; mv "$T/rzooroh.tsv" "$D/calls/rzooroh.tsv"
