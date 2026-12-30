#!/bin/bash
# Test that banded alignment with linear gap penalties (-O 0) finishes and
# keeps every input base. The backtrack used to abort with
# "Error in lg_backtrack." when a path ran along the edge of the band.
set -e

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$PROJECT_DIR"

if [ ! -f bin/abpoa ]; then
    echo "SKIP: bin/abpoa not found (run make first)"
    exit 1
fi

ERRORS=0

check() {
    local input="$1"; shift
    local msa
    if ! msa=$(./bin/abpoa "$input" -a1 -r1 "$@" 2>/dev/null); then
        echo "FAIL: abpoa $input $* exited with an error"
        ERRORS=$((ERRORS + 1))
    elif [ "$(echo "$msa" | tr -d '-')" != "$(cat "$input")" ]; then
        echo "FAIL: abpoa $input $* changed the input sequences"
        ERRORS=$((ERRORS + 1))
    fi
}

# two overlapping reads, default band
check test_data/linear1.fa -O 0 -E 2
# short reads of uneven length, narrow band
check test_data/linear2.fa -O 0 -E 5 -M 3 -X 7 -b 5 -R

if [ $ERRORS -gt 0 ]; then
    echo "$ERRORS linear gap errors"
    exit 1
fi

echo "Linear gap alignment OK"
exit 0
