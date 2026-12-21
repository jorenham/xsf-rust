#!/usr/bin/env bash
# Publish a report as an artifact of the pull request that triggered the workflow, tied to its
# head commit. Usage: pr-artifact.sh NAME FILE. Skips other events, forks and empty reports, and
# only warns on failure. Needs GH_TOKEN with `pull-requests: write`.
set -u
name=$1
report=$2
read -r pr sha repo < <(jq -r '.pull_request | "\(.number) \(.head.sha) \(.head.repo.full_name)"' \
  "$GITHUB_EVENT_PATH")
[[ $repo == "$GITHUB_REPOSITORY" && -s $report ]] || exit 0
args=(-F "body=@$report" -f "commit_oid=$sha")
if [[ $report == *.html ]]; then args+=(-f type=embedded_html); fi
timeout 5s gh api --silent -X PUT "repos/$GITHUB_REPOSITORY/pulls/$pr/artifacts/$name" "${args[@]}" ||
  echo "::warning::Could not publish PR artifact $name"
