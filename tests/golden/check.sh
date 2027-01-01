#!/usr/bin/env bash
# Golden-output check: the binary must reproduce expected.sha256 byte for byte.
# Usage: check.sh <path-to-dalai-binary> [work-dir]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=${2:-$(mktemp -d)}; mkdir -p "$work"
"$here/run.sh" "$1" "$work" > "$work/actual.sha256"
if diff -u "$here/expected.sha256" "$work/actual.sha256"; then
  echo "GOLDEN OK ($(wc -l < "$here/expected.sha256") files)"
else
  echo "GOLDEN MISMATCH (outputs in $work)"; exit 1
fi
