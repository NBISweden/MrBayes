#!/bin/sh

# Compares the results of two MrBayes programs, usually the latest
# release and the current development version.
#
# Usage:
#
#	maintenance/compare-versions.sh path-to-old-mb path-to-new-mb [case ...]
#
# Without named cases, all files maintenance/compare/*.txt are used.
#
# Each case is a file of commands, which is given to both programs on
# their standard input.  The seeds for the random numbers are fixed,
# so the files written by the two programs should be identical.  Any
# change in the calculations, or in the use of random numbers, shows as
# a difference.  Whether a difference is intended is for you to decide.
#
# There are two tests for each case:
#
#	results		all files written by the programs, and the exit status
#	messages	the text on the screen, apart from version and times
#
# Build both programs on the same machine, with the same compiler and
# the same options to "configure".  Another compiler, processor or
# option may round numbers differently, and the analyses then drift
# apart although nothing is wrong.  Example, starting in a clone of the
# repository:
#
#	git worktree add ../release v3.2.10
#	(cd ../release && ./configure --without-beagle && make)
#	./configure --without-beagle && make
#	maintenance/compare-versions.sh ../release/src/mb src/mb
#
# The likelihoods are calculated by different code depending on the
# options.  To test all of it, repeat the comparison with both programs
# configured using "--disable-fma", "--disable-fma --disable-avx", and
# "--disable-fma --disable-avx --disable-sse".
#
# Commands failing in the old program, or a crash, make a case useless,
# and are reported as a failed test.  Cases that contain wrong commands
# on purpose have the text "Errors are expected" in a comment.
#
# Environment variables:
#
#	MPIRUN		command to start the programs, if they are built with
#			MPI, for example "mpirun -np 2"
#	KEEP		if set, the output of all cases is kept
#	CPU_LIMIT	seconds of processor time allowed for one program and
#			case, in case it never ends (default 60)
#
# The exit status is 0 if there are no differences, 1 if there are, and
# 2 if any comparison could not be made.

error () {
	printf '%s\n' "$1" >&2
	exit 2
}

# Usage: absolute path-to-program
absolute () {
	[ -f "$1" ] && [ -x "$1" ] || return 1
	dir=$(cd "$(dirname "$1")" && pwd) || return 1
	printf '%s/%s\n' "$dir" "$(basename "$1")"
}

if [ "$#" -lt 2 ]; then
	error "Usage: $0 path-to-old-mb path-to-new-mb [case ...]"
fi

old_mb=$(absolute "$1") || error "Not a program: $1"
new_mb=$(absolute "$2") || error "Not a program: $2"
shift 2

maintenance=$(cd "$(dirname "$0")" && pwd) || exit 2

if [ "$#" -eq 0 ]; then
	set -- "$maintenance"/compare/*.txt
fi

for file do
	[ -f "$file" ] || error "No such case: $file"
done

# Usage: cleanup
# Stops the programs, if they are running, and removes the temporary
# directory.  MrBayes catches INT and TERM during an analysis, and then asks
# whether to stop, so HUP is used instead.
cleanup () {
	trap '' HUP INT TERM
	if [ -n "$pids" ]; then
		# pids is unquoted on purpose; there may be two
		kill -HUP $pids
		wait
	fi 2>/dev/null
	[ -n "$KEEP" ] || rm -rf "$tmpdir"
}

pids=	# process IDs of the programs running
tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/compare.XXXXXXXX") || exit 2
trap cleanup EXIT
trap 'exit 2' HUP INT TERM

# Usage: start program directory case
# Starts the program in the background, in a new directory.  The files are
# left in "files" and the text on the screen in "screen".
start () {
	mkdir -p "$2/files" || return 1
	cp "$maintenance"/../examples/*.nex "$maintenance"/compare/*.nex "$2/files" || return 1
	(
		cd "$2/files" || exit 1
		# Stop programs that never end, also if they fill the disk
		ulimit -t "${CPU_LIMIT:-60}"
		ulimit -f 200000
		# MPIRUN is unquoted on purpose; it may contain arguments
		exec $MPIRUN "$1" >../screen 2>&1
	) <"$3" &
}

# Usage: finish pid directory
# Waits for a program to end.  Saves its exit status in "files/exit-status",
# and the text on the screen, without version and times, in "messages".
finish () {
	wait "$1"
	echo "$?" >"$2/files/exit-status"
	sed	-e 's/^\( *MrBayes \)[0-9].*/\1(version)/' \
		-e 's/commref_mb[0-9][[:alnum:]._-]*\.txt/commref_mb(version).txt/g' \
		-e 's/ -- [0-9]*:[0-9][0-9]:[0-9][0-9]$/ -- (time)/' \
		-e 's/\(Analysis completed in\) .*/\1 (time)/' \
		-e 's/\(Analysis used\) .* \(seconds of CPU time\)/\1 (time) \2/' \
		"$2/screen" >"$2/messages"
}

# Usage: shorten <differences
# Prints the first lines of the output of "diff".  Replaces the start of long
# lines with "...", if the old and the new line are the same there, so that the
# difference is seen.
shorten () {
	awk '
		{ line[NR] = $0 }
		/^[0-9]/ { olds = news = 0 }
		/^</ { old[++olds] = NR }
		/^>/ && ++news <= olds && old[news] <= 12 {
			a = line[old[news]]
			b = $0
			i = 3
			while (i <= length(a) && substr(a, i, 1) == substr(b, i, 1))
				i++
			if (i > 100) {
				line[old[news]] = "< ..." substr(a, i - 50)
				line[NR] = "> ..." substr(b, i - 50)
			}
		}
		END {
			for (i = 1; i <= NR && i <= 12; i++)
				print substr(line[i], 1, 150)
		}'
}

# Usage: report description status
# Prints the result of a test, with any details from the file "details".
report () {
	if [ "$2" -gt 1 ]; then
		error "Could not compare $1: $(cat "$tmpdir/details")"
	fi
	t=$(( t + 1 ))
	if [ "$2" -eq 0 ]; then
		printf 'ok %d - %s\n' "$t" "$1"
	else
		printf 'not ok %d - %s\n' "$t" "$1"
		shorten <"$tmpdir/details" | sed 's/^/# /'
		failed=$(( failed + 1 ))
	fi
}

t=0		# current test number
failed=0	# number of failed tests
unusable=0	# number of cases not working in the old program

echo "1..$(( 2 * $# ))"

for file do
	name=$(basename "$file" .txt)
	# Start with the number of the test, since names may not be unique
	dir=$tmpdir/$(( t + 1 ))-$name
	old=$dir/old
	new=$dir/new

	start "$old_mb" "$old" "$file" && old_pid=$! && pids=$old_pid &&
		start "$new_mb" "$new" "$file" && new_pid=$! &&
		pids="$old_pid $new_pid" &&
		finish "$old_pid" "$old" && finish "$new_pid" "$new" ||
		error "Could not run case: $name"
	pids=

	# See to it that the old program did what the case is meant to test
	: >"$tmpdir/details"
	if ! grep -q 'Errors are expected' "$file"; then
		grep -n -i -B 3 -e 'error in command' -e 'error when setting' \
			-e 'could not find' -e "expecting '" \
			-e 'ambiguous command' -e 'ambiguous parameter' \
			"$old/messages" >"$tmpdir/details"
	fi
	status=$(cat "$old/files/exit-status")
	if [ "$status" -ne 0 ]; then
		printf 'Exit status %s\n' "$status" >>"$tmpdir/details"
	fi
	if [ -s "$tmpdir/details" ]; then
		report "$name: works in the old program" 1
		unusable=$(( unusable + 1 ))
		t=$(( t + 1 ))
		printf 'ok %d - %s # SKIP nothing to compare with\n' "$t" "$name"
		[ -n "$KEEP" ] || rm -rf "${dir:?}"
		continue
	fi

	(cd "$dir" && diff -r old/files new/files) >"$tmpdir/details" 2>&1
	report "$name: results" "$?"
	diff "$old/messages" "$new/messages" >"$tmpdir/details" 2>&1
	report "$name: messages" "$?"

	[ -n "$KEEP" ] || rm -rf "${dir:?}"
done

if [ -n "$KEEP" ]; then
	printf '# The output is in %s\n' "$tmpdir"
fi

[ "$unusable" -eq 0 ] || exit 2
[ "$failed" -eq 0 ]
