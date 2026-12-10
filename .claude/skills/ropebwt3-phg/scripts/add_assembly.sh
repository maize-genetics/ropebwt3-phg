#!/bin/bash
# add_assembly.sh -- add one or more assemblies to an existing index, writing a NEW index (the old one is
# left untouched, so you can go back to it: an assembly cannot be removed from an index once added).
#
#   add_assembly.sh OLD_PREFIX NEW_PREFIX REF_NAME KEYFILE [THREADS]
#
#   OLD_PREFIX  the existing index, e.g. /data/pangenome/maize25 (uses maize25.fmr if present, else
#               maize25.fmd; needs maize25.fmd.len.gz)
#   NEW_PREFIX  where to write the extended index, e.g. /data/pangenome/maize26
#   REF_NAME    the reference assembly's name in the index, e.g. B73
#   KEYFILE     the NEW assemblies only: FASTA path and name per line, as for build_index.sh
#   THREADS     [8]
#
# The new assemblies are added after the existing ones (their order in the index is the keyfile order).
# The lift is rebuilt for the new index; it needs the reference FASTA, taken from OLD_PREFIX.build/renamed/
# when the old index was made by build_index.sh, otherwise set REF_FASTA=/path/to/reference.fa.
# Screen new assemblies with asmqc-fa first (references/assembly-qc.md).
# Same environment variables and resume behaviour as build_index.sh (re-run the same command to resume).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/_common.sh"

[ $# -ge 4 ] && [ $# -le 5 ] || { sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
OLD=${1%.fmd}; OLD=${OLD%.fmr}; NEW=${2%.fmd}; REF=$3; KEYFILE=$4; T=${5:-8}
[ "$OLD" != "$NEW" ] || die "NEW_PREFIX must differ from OLD_PREFIX (the old index is kept as it is)"
[ -s "$OLD.fmr" ] || [ -s "$OLD.fmd" ] || die "no index at $OLD (.fmr or .fmd)"
[ -s "$OLD.fmd.len.gz" ] || die "missing $OLD.fmd.len.gz (contig names and lengths of the old index)"
exec env BASE_PREFIX="$OLD" "$HERE/build_index.sh" "$KEYFILE" "$REF" "$NEW" "$T"
