#!/bin/bash
# Control: a copy of check_exact.py with the wrong coefficient v+1, v-1 in place of v+2, v-2 in equation (3.35).
# This script succeeds only if the changed program ends with an error and reports failed checks.
dir=$(mktemp -d)
sed 's/def row335(l1, l2, v, shift=2)/def row335(l1, l2, v, shift=1)/' check_exact.py > "$dir/changed.py"
if cmp -s check_exact.py "$dir/changed.py"; then echo "the program was not changed"; exit 1; fi
if ./run_and_check.sh python3 "$dir/changed.py" > "$dir/output.txt"; then echo "the changed program passed: the control is broken"; exit 1; fi
if ! grep -q '^RESULT .* CHECKS FAILED$' "$dir/output.txt"; then echo "the changed program stopped for another reason"; tail -5 "$dir/output.txt"; exit 1; fi
grep '^RESULT' "$dir/output.txt" | sed 's/^RESULT/The changed program reports:/'
echo "CONTROL OK: the wrong coefficient is noticed"
