#!/usr/bin/env bash
# Runs domain_diff.py in CI and writes its table to the job summary.
#
# Compares affected functions between the merge commit and base tip in the phase PHASE
# (accuracy or timing, see `--affected` and `--phase` of domain_diff.py). Exit code 1
# is a regression. Exit code 2 is a comparison that could not be made (e.g. a new function, which
# the base lacks, or a missing reference), which only warns. Exit code 3 (of the timing) is a
# function that got slower, also in a rerun, which fails unless the PR has the label
# `allow:slowdown`; re-run all timing jobs after adding or removing it (a label event starts no
# run). Exit code 4 (of the timing) is a slowdown whose rerun gave no time, which fails. The last
# line of the table tells these from a failure of the script itself (e.g. a build error).
#
# Needs PHASE, TITLE (the heading of the summary), PR (the number of the PR) and GH_TOKEN and
# GH_REPO for `gh`. Optional SHARD selects `--shard K/N`.
set -euo pipefail

table=$RUNNER_TEMP/table.md
code=0
uv run --project tools tools/accuracy/domain_diff.py \
  --base HEAD^1 --affected --max-inputs 2097152 --phase "$PHASE" --jobs "$(nproc)" \
  ${SHARD:+--shard "$SHARD"} > "$table" || code=$?
# (the log has only the rows that differ, fail, are marked SLOW or are reruns, and the count of the
# others; the summary has all; the fields are split without the last " |", and those of the timing
# are function, domain, inputs and time, whose hidden rows have no slowdown flag)
awk -F ' [|] ' -v phase="$PHASE" '{ line = $0; sub(/ [|]$/, "") }
  NR == 1 { n = NF }
  !/^\|/ || NR <= 2 || NF != n || $NF ~ /SLOW/ || $2 ~ /\(rerun\)$/ || phase != "timing" && ($3 !~ /^0 \// || $10 != "") { print line; next }
  { hidden++ }
  END { print hidden + 0 (phase == "timing" ? " rows without a slowdown flag" : " unchanged rows") " hidden (see the job summary)" }' "$table"
{
  echo "## $TITLE"
  cat "$table"
  if [[ $PHASE == accuracy ]]; then
    echo
    echo '`a` = new NaN, `None`, or panic from an accurate base,' \
      '`b` = inaccurate replacement for NaN or `None`,' \
      '`c` = net loss, `d` = new panic, `e` = large regression, `f` = new NaN for `None`.'
  fi
} >> "$GITHUB_STEP_SUMMARY"
# The final step gets its own, empty GITHUB_STEP_SUMMARY.
if [[ -s $table ]]; then
  cp "$GITHUB_STEP_SUMMARY" "$RUNNER_TEMP/domain-diff.md" ||
    echo "::warning::Could not save the PR report"
fi
case "$code:$(tail -n 1 "$table")" in
  0:*) ;;
  1:*FAIL)
    echo "::error::A function got less accurate over a domain (see the job summary and the artifact domain-diff)"
    exit 1
    ;;
  2:*INCONCLUSIVE) echo "::warning::The comparison is incomplete (see the job summary)" ;;
  3:*SLOW)
    # read live: the labels of the event are those from when the run started
    query='any(.labels[]; .name == "allow:slowdown")'
    if ! allowed=$(gh pr view "$PR" --json labels --jq "$query"); then
      echo "::error::The labels of the PR could not be read"
      exit 1
    elif [ "$allowed" != true ]; then
      echo "::error::A function got slower (see the job summary); add the label allow:slowdown and re-run the failed timing jobs if that is intended"
      exit 1
    fi
    echo "::warning::A function got slower (see the job summary); allowed by the label allow:slowdown"
    ;;
  4:*UNCONFIRMED)
    echo "::error::A rerun could not confirm or clear a slowdown (see the job summary); re-run the failed timing jobs"
    exit 1
    ;;
  *)
    echo "::error::domain_diff.py failed with exit code $code"
    exit 1
    ;;
esac
