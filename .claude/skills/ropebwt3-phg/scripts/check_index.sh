#!/bin/bash
# check_index.sh -- sanity checks for a ropebwt3 pangenome index (and its lift).
#
#   check_index.sh INDEX.fmd REF_NAME [LIFT]
#
# Checks that .fmd, .fmd.ssa and .fmd.len.gz are present and consistent (the BWT holds both strands of
# every contig listed in .len.gz, and its length matches theirs), that every contig is named
# <Assembly>_<contig>, that the reference is present and listed first and that no other assembly name
# starts with it, and lists the assemblies. With a LIFT it also runs a small end-to-end test: a 150 bp
# piece of the reference and one of the last assembly are read back with `extract` and placed with
# `refmap`; the reference piece must come back EXACT at its own position.
# The end-to-end test loads the index (RAM about the size of .fmd + .fmd.ssa); SMOKE=0 skips it.
# Environment: ROPEBWT3 (binary), SMOKE [1]. Exit status 1 if any check FAILs.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "$HERE/_common.sh"

[ $# -ge 2 ] && [ $# -le 3 ] || { sed -n '2,13p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
IDX=$1; REF=$2; LIFT=${3:-}
case "$IDX" in *.fmd) ;; *) die "give the .fmd file (got $IDX)";; esac
find_rb3
NFAIL=0; NWARN=0
pass() { echo "PASS  $*"; }
warn() { echo "WARN  $*"; NWARN=$((NWARN+1)); }
fail() { echo "FAIL  $*"; NFAIL=$((NFAIL+1)); }

# ---- files
for f in "$IDX" "$IDX.ssa" "$IDX.len.gz" ${LIFT:+"$LIFT"}; do
  if [ -s "$f" ]; then pass "present: $f ($(du -h "$f" | cut -f1))"; else fail "missing or empty: $f"; fi
done
[ $NFAIL -eq 0 ] || { echo "$NFAIL check(s) failed"; exit 1; }
for f in "$IDX.ssa" "$IDX.len.gz" ${LIFT:+"$LIFT"}; do
  if [ "$IDX" -nt "$f" ]; then warn "$f is older than $IDX: was it built for this index?"; fi
done

# ---- BWT vs .len.gz
read -r NSEQ NSYM < <("$RB3" stat -M "$IDX" 2>/dev/null | awk '/ sequences$/{s=$1} / symbols$/{y=$1} END{print s+0, y+0}')
read -r NCTG SUMLEN < <(gzip -cd "$IDX.len.gz" | awk '{n++; s+=$2} END{print n+0, s+0}')
if [ "$NSEQ" -eq $((2*NCTG)) ]; then pass "BWT has $NSEQ sequences = 2 strands x $NCTG contigs in .len.gz"
else fail "BWT has $NSEQ sequences but .len.gz lists $NCTG contigs (expected $((2*NCTG))): wrong or stale .len.gz, or an index built without both strands"; fi
if [ "$NSYM" -eq $((2*SUMLEN + NSEQ)) ]; then pass "BWT length $NSYM matches the contig lengths in .len.gz"
else fail "BWT length $NSYM != 2 x $SUMLEN bp + $NSEQ separators: .len.gz does not describe this index (order or content)"; fi

# ---- names and assemblies
BADN=$(gzip -cd "$IDX.len.gz" | awk -F'\t' 'index($1,"_")<2' | awk 'NR<=3')
[ -z "$BADN" ] && pass "every contig is named <Assembly>_<contig>" || fail "contig names without an '<Assembly>_' prefix, e.g.: $(echo $BADN)"
DUP=$(gzip -cd "$IDX.len.gz" | cut -f1 | sort | uniq -d | awk 'NR<=3')
[ -z "$DUP" ] && pass "contig names are unique" || fail "duplicate contig names, e.g.: $(echo $DUP)"
echo "      assemblies in index order (contigs, Mb):"
gzip -cd "$IDX.len.gz" | awk -F'\t' '{a=$1; sub(/_.*/,"",a); if(!(a in n)) o[++k]=a; n[a]++; s[a]+=$2}
  END{for(i=1;i<=k;i++) printf "        %3d  %-20s %6d  %10.1f\n", i, o[i], n[o[i]], s[o[i]]/1e6}'
# awk, not head: under pipefail, head closing the pipe early makes gzip die of SIGPIPE on a large .len.gz
FIRST=$(gzip -cd "$IDX.len.gz" | awk -F'\t' 'NR==1{sub(/_.*/,"",$1); print $1}')
TAXA=$(gzip -cd "$IDX.len.gz" | cut -f1 | sed 's/_.*//' | awk '!s[$0]++')
if echo "$TAXA" | grep -qxF "$REF"; then
  if [ "$FIRST" = "$REF" ]; then pass "reference $REF is present and first"; else warn "reference $REF is present but not first (first is $FIRST)"; fi
else fail "no assembly named $REF in the index (assemblies: $(echo $TAXA))"; fi
CLASH=$(echo "$TAXA" | awk -v r="$REF" '$0!=r && index($0,r)==1')
[ -z "$CLASH" ] && pass "no other assembly name starts with '$REF'" || fail "assembly name(s) starting with '$REF' (--ref-prefix=$REF would treat them as reference): $(echo $CLASH)"

# ---- end-to-end: extract a piece and place it
if [ "${SMOKE:-1}" = 1 ] && [ -n "$LIFT" ] && [ $NFAIL -eq 0 ]; then
  TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
  pick() { gzip -cd "$IDX.len.gz" | awk -F'\t' -v a="$1" 'index($1,a"_")==1 && $2>=1000 {print $1, int($2/2); exit}'; }
  LAST=$(echo "$TAXA" | tail -1)
  read -r RC RP < <(pick "$REF") || true
  read -r LC LP < <(pick "$LAST") || true
  if [ -z "${RC:-}" ]; then warn "no reference contig >= 1 kb for the end-to-end test"; else
    if "$RB3" extract "$IDX" "$RC:$RP-$((RP+150))" ${LC:+"$LC:$LP-$((LP+150))"} > "$TMP/q.fa" 2> "$TMP/extract.log"; then
      pass "extract read back 150 bp from $RC${LC:+ and $LC}"
      "$RB3" refmap --ref-prefix="$REF" --max-occ=-1 --lift="$LIFT" -t 2 "$IDX" "$TMP/q.fa" > "$TMP/q.tsv" 2> "$TMP/refmap.log" || true
      R1=$(awk -F'\t' 'NR==1{print $3, $6, $8}' "$TMP/q.tsv")
      if [ "$R1" = "EXACT $RC $RP" ]; then pass "refmap places the reference piece EXACT at $RC:$RP"
      else fail "refmap on the reference piece $RC:$RP gave '${R1:-nothing}' (see refmap stderr below)"; tail -3 "$TMP/refmap.log"; fi
      if [ -n "${LC:-}" ] && [ "$LAST" != "$REF" ]; then
        R2=$(awk -F'\t' 'NR==2{print $3, $6, $8}' "$TMP/q.tsv")
        case "$R2" in EXACT*|PLACED*) pass "refmap places a piece of $LAST ($LC:$LP): $R2";;
          *) warn "refmap gave '$R2' for a piece of $LAST ($LC:$LP); a single piece can be repetitive or absent from $REF, but if this repeats, check the lift";; esac
      fi
    else fail "extract failed: $(tail -2 "$TMP/extract.log")"; fi
  fi
fi

echo "$NFAIL fail, $NWARN warning(s)"
[ $NFAIL -eq 0 ]
