# Sourced by the batch scripts: helpers that work with both GNU and BSD/macOS userland.
# timev [-o FILE] CMD...   run CMD under GNU time -v when there is one (/usr/bin/time on Linux, gtime from Homebrew
#                          on macOS); otherwise just run CMD (no wall time / peak memory is recorded then).
# xargs_lines ARGS...      xargs over newline-separated input (GNU xargs -d '\n' is not in BSD xargs).
if /usr/bin/time -v true >/dev/null 2>&1; then GNU_TIME=/usr/bin/time
elif command -v gtime >/dev/null 2>&1 && gtime -v true >/dev/null 2>&1; then GNU_TIME=$(command -v gtime)
else GNU_TIME=""; fi
export GNU_TIME
timev() {
  if [ -n "$GNU_TIME" ]; then "$GNU_TIME" -v "$@"; return; fi
  if [ "${1:-}" = "-o" ]; then shift 2; fi
  "$@"
}
xargs_lines() { tr '\n' '\0' | xargs -0 "$@"; }
export -f timev xargs_lines
