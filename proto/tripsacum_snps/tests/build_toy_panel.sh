#!/usr/bin/env bash
# Build the FM index, the sampled suffix array, the name list and the lift of a small panel, as regsnp needs them.
#
#   build_toy_panel.sh [-B ROPEBWT3_BINARY] [-t THREADS] [-k 50] [-s 200] ASSEMBLIES.tsv OUT_DIR
#
# ASSEMBLIES.tsv  name <TAB> fasta per line; the first line is the reference. FASTA headers must be NAME_CONTIG
#                 (the lift and regsnp find a haplotype's contigs by the prefix "NAME_").
# Writes in OUT_DIR: panel.fmd, panel.fmd.ssa, panel.fmd.len.gz, panel.len.txt, panel.lift, fai/NAME.fai.
# Steps (the ones documented in the repository README, sections "Usage" and "refmap"):
#   ropebwt3 build -d   all FASTAs in the order of ASSEMBLIES.tsv -> panel.fmd (both strands, libsais)
#   ropebwt3 ssa -s8    sampled suffix array
#   names + lengths     in index order (from the .fai files), gzip -> panel.fmd.len.gz; plain copy panel.len.txt (regsnp -l)
#   ropebwt3 lift --ref-prefix=REFNAME_ -k K -s S   anchors = k-mers shared with the reference. --ref-prefix is a
#                       prefix match on sequence names: with the bare name, a haplotype called e.g. REFNAME2 would be
#                       taken as reference too, so the separator is included here.
# -k 50 is fixed inside regsnp (RS_K); -s 200 is the stride the Tripsacum panel lift was built with.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BIN="$HERE/../../../ropebwt3-dev"; T=4; K=50; S=200
while getopts "B:t:k:s:" c; do
  case $c in B) BIN=$OPTARG;; t) T=$OPTARG;; k) K=$OPTARG;; s) S=$OPTARG;; *) echo "bad option" >&2; exit 1;; esac
done
shift $((OPTIND - 1))
[ $# -eq 2 ] || { sed -n 2,5p "$0" >&2; exit 1; }
ASM=$1; OUT=$2
mkdir -p "$OUT/fai"
BASE=$(cd "$(dirname "$ASM")" && pwd)
FAS=(); REF=""
: > "$OUT/panel.len.txt"
while IFS=$'\t' read -r name fa _; do
  [ -n "$name" ] || continue
  case $fa in /*) ;; *) fa="$BASE/$fa";; esac
  [ -n "$REF" ] || REF=$name
  fai="$fa.fai"
  if [ ! -e "$fai" ]; then
    fai="$OUT/fai/$name.fai"
    python3 -c 'import sys; sys.path.insert(0, sys.argv[1]); import toylib; toylib.faidx(sys.argv[2], sys.argv[3])' "$HERE" "$fa" "$fai"
  fi
  cut -f1,2 "$fai" >> "$OUT/panel.len.txt"
  FAS+=("$fa")
done < "$ASM"
gzip -c "$OUT/panel.len.txt" > "$OUT/panel.fmd.len.gz"
"$BIN" build -t "$T" -do "$OUT/panel.fmd" "${FAS[@]}"
"$BIN" ssa -t "$T" -s8 -o "$OUT/panel.fmd.ssa" "$OUT/panel.fmd"
"$BIN" lift --ref-prefix="${REF}_" -k "$K" -s "$S" -t "$T" -o "$OUT/panel.lift" "$OUT/panel.fmd" "${FAS[0]}"
