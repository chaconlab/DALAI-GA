#!/usr/bin/env bash
# Run every golden case with BINARY and print "<sha256>  <case>/<file>" lines.
# Usage: run.sh <path-to-dalai-binary> <work-dir>
set -euo pipefail
bin=$(readlink -f "$1"); work=$2
here=$(cd "$(dirname "$0")" && pwd)
assets=$here/../../assets
mkdir -p "$work"
cc -shared -fPIC "$here/fixtime.c" -o "$work/fixtime.so"
for ini in "$here"/cases/*.ini; do
  name=$(basename "$ini" .ini)
  d=$work/$name; rm -rf "$d"; mkdir -p "$d"
  cp "$ini" "$d/dalai_ga.ini"; cp "$assets/2bb2.int" "$assets/L162.pdb" "$d/"
  rc=0
  (cd "$d" && LD_PRELOAD="$work/fixtime.so" "$bin" > stdout.raw 2> stderr.raw) || rc=$?
  echo "$rc" > "$d/exit_code"
  # 'target natom' printed an unsigned int with %f (garbage); the value is not checked.
  grep -v 'target natom' "$d/stdout.raw" > "$d/stdout.txt" || true
  rm -f "$d/stdout.raw" "$d/dalai_ga.ini" "$d/2bb2.int" "$d/L162.pdb"
done
(cd "$work" && find . -mindepth 2 -type f ! -name stderr.raw | sort | xargs sha256sum)
