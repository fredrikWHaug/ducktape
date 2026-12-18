#!/bin/sh
# Each tests/*.cir carries its hand-derived answers as "* expect <name> <value>" lines.
# A test passes when every expected value matches the simulator to 1e-9 relative.
cd "$(dirname "$0")/.." || exit 1
fail=0
for f in tests/*.cir; do
	./sim "$f" | awk -F, '
		FILENAME == "-" { got[$1] = $2; next }
		/^\* expect / {
			split($0, w, " ")
			d = got[w[3]] - w[4]; if (d < 0) d = -d
			tol = 1e-9 * (w[4] < 0 ? -w[4] : w[4]) + 1e-15
			if (!(w[3] in got) || d > tol) { print FILENAME ": " w[3] " = " got[w[3]] ", expected " w[4]; bad = 1 }
		}
		END { exit bad }
	' - "$f" && echo "pass $f" || fail=1
done
exit $fail
