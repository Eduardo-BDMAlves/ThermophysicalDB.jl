#!/usr/bin/env bash
# Chooses the tests that the files on the standard input (one path per line) need, and prints the
# outputs of the job "Changed files": `code` (is there anything to test), `files` (the test files to
# run, none for all of them) and `matrix` (the jobs).
#
#   git diff --name-only main | .github/scripts/select_tests.sh true
#
# The argument is `true` for a draft pull request, which runs only the tests of what changed, on
# Linux. Anything else runs the whole suite on Linux and macOS. A change that no rule below knows runs
# every test, so a new part of the package is tested in full until it has a rule.
set -euo pipefail

draft="${1:-false}"
code=false
all=false
selected=""  # test files, one per line
patterns=""  # what the test files to run mention, so that a new test file needs no change here

while IFS= read -r file; do
  case "$file" in
    test/test-*.jl)
      code=true
      # a file that was removed has nothing to run
      if [ -f "$file" ]; then selected+="${file#test/}"$'\n'; fi
      ;;
    src/fit/* | ext/clapeyron/* | ext/ThermophysicalDBClapeyronExt.jl | ext/ThermophysicalDBGCIdentifierExt.jl)
      code=true
      patterns+='|Clapeyron|[Ff]it[A-Z_]|[Hh]elmholtz|AbstractModel'
      ;;
    ext/plots/* | ext/makie/* | ext/ThermophysicalDBPlotsExt.jl | ext/ThermophysicalDBMakieExt.jl)
      code=true
      patterns+='|Plots|Makie'
      ;;
    ext/xlsx/* | ext/ThermophysicalDBXLSXExt.jl)
      code=true
      patterns+='|XLSX|xlsx'
      ;;
    src/outliers/*)
      code=true
      patterns+='|[Oo]utlier'
      ;;
    src/* | ext/* | test/* | Project.toml | .github/scripts/select_tests.sh | \
      .github/workflows/Test.yml | .github/workflows/TestOnPRs.yml | .github/workflows/ReusableTest.yml)
      code=true
      all=true
      ;;
  esac
done

files=""
if [ "$draft" = "true" ] && [ "$all" = "false" ] && [ -n "$selected$patterns" ]; then
  if [ -n "$patterns" ]; then
    selected+="$(cd test && grep -lE "${patterns#|}" test-*.jl)"$'\n'
  fi
  files="$(printf '%s' "${selected}test-quality.jl" | sort -u | paste -sd ' ' -)"
fi

job() { printf '{"os":"%s","suite":"%s","shard":"%s","coverage":%s}' "$1" "$2" "$3" "$4"; }
# the coverage of a part of the suite would read as a drop, so only the whole suite sends it
coverage=true
if [ -n "$files" ]; then coverage=false; fi
# every job prepares the packages again, so a few files stay in one
parts=4
if [ -n "$files" ] && [ "$(wc -w <<<"$files")" -le 4 ]; then parts=1; fi
jobs=()
for ((i = 1; i <= parts; i++)); do jobs+=("$(job ubuntu-latest full "$i/$parts" "$coverage")"); done
if [ "$draft" != "true" ]; then
  for i in 1 2 3; do jobs+=("$(job macos-latest no-quality "$i/3" false)"); done
fi

echo "code=$code"
echo "files=$files"
echo "matrix={\"include\":[$(IFS=,; echo "${jobs[*]}")]}"
