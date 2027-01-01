#!/usr/bin/env bash
# Regression tests for the bugs of ISSUES.md seen from outside the program.
# Usage: cli.sh <dalai-binary> <test-name> <work-dir>
set -euo pipefail
bin=$(readlink -f "$1"); name=$2; work=$3/$2
here=$(cd "$(dirname "$0")" && pwd)
rm -rf "$work"; mkdir -p "$work"
cc -shared -fPIC "$here/../golden/fixtime.c" -o "$work/fixtime.so"

base=$here/../golden/cases/hex_fit1.ini

fail() { echo "FAIL: $*"; exit 1; }

# job <dir> <ini> [env...]: run the program on <ini>; status goes to <dir>/rc
job() {
  local d=$work/$1 ini=$2; shift 2
  mkdir -p "$d"
  cp "$ini" "$d/dalai_ga.ini"
  cp "$here/../../assets/2bb2.int" "$here/../../assets/L162.pdb" "$d/"
  # names in the ini are limited to 79 characters: broken inputs go in by name
  find "$work" -maxdepth 1 \( -name 'bad.int' -o -name 'bad.pdb' \) -exec cp {} "$d/" \;
  local rc=0
  (cd "$d" && env "$@" timeout 120 "$bin" > stdout.txt 2>&1 < /dev/null) || rc=$?
  echo "$rc" > "$d/rc"
}
pinned="LD_PRELOAD=$work/fixtime.so"
rc() { cat "$work/$1/rc"; }
models() { (cd "$work/$1" && sha256sum best*.pdb best*.dat); }
says() { grep -qiE "$2" "$work/$1/stdout.txt" || fail "$1: no '$2' in: $(tail -3 "$work/$1/stdout.txt")"; }

case $name in
display_parity)   # issue 3
  sed 's/^DISPLAY 1/DISPLAY 0/' "$base" > "$work/quiet.ini"
  job loud "$base" "$pinned"; job quiet "$work/quiet.ini" "$pinned"
  [ "$(models loud)" = "$(models quiet)" ] || fail "DISPLAY changes the models" ;;
exit_status)      # issue 6
  job run "$base" "$pinned"
  [ "$(rc run)" = 0 ] || fail "normal end exits $(rc run)" ;;
ini_any_order)    # issue 7
  tac "$base" > "$work/reversed.ini"
  job plain "$base" "$pinned"; job reversed "$work/reversed.ini" "$pinned"
  [ "$(models plain)" = "$(models reversed)" ] || fail "parameter order changes the models" ;;
ini_missing_key)  # issue 7
  grep -v '^RADIUS' "$base" > "$work/noradius.ini"
  job run "$work/noradius.ini" "$pinned"
  [ "$(rc run)" != 0 ] || fail "accepted"; says run 'missing.*RADIUS' ;;
ini_bad_value)    # issue 7
  sed 's/^END_R .*/END_R six/' "$base" > "$work/bad.ini"
  job run "$work/bad.ini" "$pinned"
  [ "$(rc run)" != 0 ] || fail "accepted"; says run 'END_R' ;;
int_bad_line)     # issue 7
  { head -20 "$here/../../assets/2bb2.int"; echo "0.02 oops"; } > "$work/bad.int"
  sed "s|^FILEINPUT .*|FILEINPUT bad.int|" "$base" > "$work/bad.ini"
  job run "$work/bad.ini" "$pinned"
  [ "$(rc run)" != 0 ] || fail "accepted"; says run 'line 21' ;;
pdb_bad_line)     # issue 7
  { head -20 "$here/../../assets/L162.pdb"; echo "ATOM      99  C   SPH"; } > "$work/bad.pdb"
  sed "s|^FILEMODEL .*|FILEMODEL bad.pdb|" "$base" > "$work/bad.ini"
  job run "$work/bad.ini" "$pinned"
  [ "$(rc run)" != 0 ] || fail "accepted"; says run 'line 21' ;;
seed)             # issue 8 (no pinned clock: the SEED keyword alone must do)
  { cat "$base"; echo "SEED 7"; } > "$work/seed7.ini"
  { cat "$base"; echo "SEED 8"; } > "$work/seed8.ini"
  job a "$work/seed7.ini"; sleep 1; job b "$work/seed7.ini"; job c "$work/seed8.ini"
  [ "$(models a)" = "$(models b)" ] || fail "same seed, different models"
  [ "$(models a)" != "$(models c)" ] || fail "different seed, same models" ;;
*) fail "unknown test $name" ;;
esac
echo "PASS: $name"
