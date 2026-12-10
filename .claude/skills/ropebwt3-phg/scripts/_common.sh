# _common.sh -- helpers shared by build_index.sh, add_assembly.sh and check_index.sh (sourced, not run).

log()  { echo "[$(date '+%F %T')] $*" >&2; }
die()  { echo "ERROR: $*" >&2; exit 1; }

# The ropebwt3-phg binary: $ROPEBWT3, else `ropebwt3` on PATH.
find_rb3() {
  RB3=${ROPEBWT3:-}
  if [ -z "$RB3" ]; then RB3=$(command -v ropebwt3 || true); fi
  [ -n "$RB3" ] || die "ropebwt3 not found: set ROPEBWT3=/path/to/ropebwt3-phg/ropebwt3 (or put it on PATH)"
  [ -x "$RB3" ] || die "ROPEBWT3=$RB3 is not an executable file"
}

# need_cmds CMD...: fail unless every subcommand is listed by `ropebwt3` with no arguments.
need_cmds() {
  local listing c
  listing=$("$RB3" 2>&1 || true)
  for c in "$@"; do
    echo "$listing" | grep -qE "^ +$c +" || die "this ropebwt3 ($RB3) has no '$c' command: it is too old or not the ropebwt3-phg fork; rebuild it (see references/building.md)"
  done
}

# An assembly name becomes the prefix of every contig name (<NAME>_<contig>) and is recovered as the text
# before the first '_', so it must not contain '_' (or whitespace / odd characters).
check_name() {
  local n=$1
  [ -n "$n" ] || die "empty assembly name"
  case "$n" in *_*) die "assembly name '$n' contains '_': the name is everything before the first '_' of a contig name, so '_' is not allowed (e.g. use '${n//_/-}')";; esac
  [[ "$n" =~ ^[A-Za-z0-9.+-]+$ ]] || die "assembly name '$n' has characters other than letters, digits, '.', '+' and '-'"
}

# read_keyfile FILE: fills arrays KEY_FA and KEY_NAME (two whitespace-separated columns: FASTA path, name;
# blank lines and lines starting with '#' are skipped; paths must not contain spaces).
read_keyfile() {
  local f=$1 fa name extra
  KEY_FA=(); KEY_NAME=()
  [ -r "$f" ] || die "cannot read keyfile $f"
  while read -r fa name extra || [ -n "${fa:-}" ]; do
    case "${fa:-}" in ''|'#'*) continue;; esac
    [ -n "${name:-}" ] || die "keyfile line '$fa' has no assembly name (need: FASTA_PATH  NAME)"
    [ -z "${extra:-}" ] || die "keyfile line for '$name' has more than two columns (paths with spaces are not supported)"
    KEY_FA+=("$fa"); KEY_NAME+=("$name")
  done < "$f"
  [ ${#KEY_NAME[@]} -gt 0 ] || die "keyfile $f lists no assemblies"
}

# prefix_clash NAME OTHER: true if one name is a prefix of the other. `--ref-prefix=REF` selects every
# contig whose name starts with REF, so no other assembly name may start with the reference's name.
starts_with() { case "$2" in "$1"*) return 0;; esac; return 1; }

# precheck_fasta FASTA NAME: sequence lines may contain only A C G T N (any case); headers must be either all
# already '<NAME>_...' or none of them; contig names must be unique and non-empty. Prints the problems found.
precheck_fasta() {
  local fa=$1 name=$2
  [ -r "$fa" ] || { echo "cannot read $fa"; return 1; }
  gzip -cdf -- "$fa" | LC_ALL=C awk -v name="$name" -v fn="$fa" '
    /^>/ { h = substr($1, 2); nh++
           if (h == "") { print fn ": line " NR ": empty contig name"; bad++ }
           if (index(h, name "_") == 1) pre++
           if (h in seen) { if (dup < 3) print fn ": duplicate contig name " h; dup++; bad++ }
           seen[h] = 1; next }
    /[^ACGTNacgtn]/ { if (nbad < 5) { s = $0; gsub(/[ACGTNacgtn]/, "", s); gsub(/\r/, "\\r", s)
                        print fn ": line " NR ": unexpected character(s) [" substr(s, 1, 20) "]" }
                      nbad++ }
    END { if (nh == 0) { print fn ": no FASTA header (empty or not FASTA)"; bad++ }
          if (pre > 0 && pre < nh) { print fn ": " pre " of " nh " contig names already start with " name "_ but the rest do not"; bad++ }
          if (nbad > 0) { print fn ": " nbad " sequence line(s) with characters other than ACGTN"; bad++ }
          exit bad > 0 }'
}

# rename_fasta FASTA NAME OUT_FA OUT_LEN: write the FASTA with contigs renamed to <NAME>_<contig> (header text
# after the first word dropped; already-prefixed names kept as they are) and a "name<TAB>length" file.
rename_fasta() {
  local fa=$1 name=$2 out=$3 len=$4
  gzip -cdf -- "$fa" | LC_ALL=C awk -v name="$name" -v lenf="$len.tmp" '
    /^>/ { if (n != "") print n "\t" l > lenf
           h = substr($1, 2); n = (index(h, name "_") == 1) ? h : name "_" h; l = 0
           print ">" n; next }
    { l += length($0); print }
    END { if (n != "") print n "\t" l > lenf }' > "$out.tmp"
  mv "$out.tmp" "$out"; mv "$len.tmp" "$len"
}

# timed LABEL LOGFILE CMD...: run CMD with stderr to LOGFILE; on failure show the end of the log.
timed() {
  local label=$1 logf=$2 t0 rc; shift 2
  t0=$(date +%s)
  log "$label ..."
  set +e; "$@" 2> "$logf"; rc=$?; set -e
  if [ $rc -ne 0 ]; then
    echo "---- last lines of $logf ----" >&2; tail -n 15 "$logf" >&2
    die "$label failed (exit $rc)"
  fi
  log "$label done in $(( $(date +%s) - t0 )) s"
}
