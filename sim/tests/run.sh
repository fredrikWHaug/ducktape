#!/bin/sh
# Each tests/*.cir carries its hand-derived answers as "* expect <column> <value>" lines.
# For a .dc sweep, <column>@<sweep value> picks a row: "* expect v(3)@1.5 2.1".
# Sweep values are plain numbers (1e-3, not 1m).
# A test passes when every expected value matches to 1e-9 relative plus 1e-15 absolute,
# or to "* tol <relative> [<absolute>]" when that line comes before the expect lines.
cd "$(dirname "$0")/.." || exit 1
fail=0
for f in tests/*.cir; do
	./sim "$f" | awk -F, '
		BEGIN { rtol = 1e-9; atol = 1e-15 }
		FILENAME == "-" && FNR == 1 { for (i = 1; i <= NF; i++) col[i] = $i; next }
		FILENAME == "-" {
			at = sprintf("%.6g", $1)   # first column is the sweep value when there is a sweep
			for (i = 1; i <= NF; i++) { got[col[i]] = $i; got[col[i] "@" at] = $i }
			next
		}
		/^\* tol / { split($0, w, " "); rtol = w[3]; if (w[4] != "") atol = w[4] }
		/^\* expect / {
			split($0, w, " ")
			key = w[3]
			p = index(substr(key, 2), "@")   # an @ after the first character marks a sweep point; @m1[id] is a column
			if (p) key = substr(key, 1, p) "@" sprintf("%.6g", substr(key, p + 2))
			d = got[key] - w[4]; if (d < 0) d = -d
			tol = rtol * (w[4] < 0 ? -w[4] : w[4]) + atol
			if (!(key in got) || d > tol) { print FILENAME ": " w[3] " = " got[key] ", expected " w[4]; bad = 1 }
		}
		END { exit bad }
	' - "$f" && echo "pass $f" || fail=1
done
exit $fail
