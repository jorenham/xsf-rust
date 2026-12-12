#!/usr/bin/env bash
# Compare the PR merge commit with its base and annotate stale rows in `docs/accuracy.md`.
# Stale rows exit 1. Rounding warnings alone exit 0. Unchecked domains (exit 3
# without stale rows) also produce a warning and exit 0 here.
set -euo pipefail

out=$RUNNER_TEMP/stale-rows.txt
token=$(cat /proc/sys/kernel/random/uuid)
echo "::stop-commands::$token"
code=0
uv run --project tools tools/accuracy/stale_rows.py --base HEAD^1 --jobs "$(nproc)" > "$out" ||
  code=$?
cat "$out"
printf '\n::%s::\n' "$token"

while IFS= read -r line; do
  if [[ $line =~ ^docs/accuracy\.md:([0-9]+):\ (.*)$ ]]; then
    message=${BASH_REMATCH[2]//%/%25}
    level=error
    if [[ $message == "warning: "* ]]; then level=warning; fi
    echo "::$level file=docs/accuracy.md,line=${BASH_REMATCH[1]}::${message//$'\r'/%0D}"
  fi
done < "$out"
if grep -q '^unchecked: ' "$out"; then
  echo "::warning::Rows of docs/accuracy.md were left unchecked (see the log)"
  if (( code == 3 )); then exit 0; fi
fi
exit "$code"
