#!/usr/bin/env bash
# Only exit 3 with unchecked references is advisory.
set -euo pipefail

out=$RUNNER_TEMP/stale-rows.txt
code=0
uv run --project tools tools/accuracy/stale_rows.py --base HEAD^1 --jobs "$(nproc)" > "$out" ||
  code=$?
while IFS= read -r line; do
  if [[ $line =~ ^docs/accuracy\.md:([0-9]+):\ (.*)$ ]]; then
    message=${BASH_REMATCH[2]//%/%25}
    echo "::error file=docs/accuracy.md,line=${BASH_REMATCH[1]}::${message//$'\r'/%0D}"
  else
    echo "  $line"
  fi
done < "$out"
if grep -q '^unchecked: ' "$out"; then
  echo "::warning::Rows of docs/accuracy.md were left unchecked (see the log)"
  if (( code == 3 )); then exit 0; fi
fi
exit "$code"
