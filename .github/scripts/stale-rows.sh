#!/usr/bin/env bash
# Runs stale_rows.py in CI between the merge commit and base tip, and annotates the stale rows of
# docs/accuracy.md. A stale row fails; a row left unchecked, as its references took too long, only
# warns.
set -euo pipefail

out=$RUNNER_TEMP/stale-rows.txt
code=0
uv run --project tools tools/accuracy/stale_rows.py --base HEAD^1 --jobs "$(nproc)" > "$out" ||
  code=$?
cat "$out"
sed -nE 's/^([^:]+):([0-9]+): (.*)/::error file=\1,line=\2::\3/p' "$out"
case $code in
  0 | 1) exit "$code" ;;
  2) echo "::warning::Rows of docs/accuracy.md were left unchecked (see the log)" ;;
  *)
    echo "::error::stale_rows.py failed with exit code $code"
    exit 1
    ;;
esac
