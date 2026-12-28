#!/bin/sh

# Shows which parts of the source code are never reached by "make check".
#
# Usage:
#
#	maintenance/coverage.sh [option for configure ...]
#
# MrBayes is built and tested in a temporary Git worktree, so your own build
# is not touched.  Only what is committed is used.
#
# The output has two parts:
#
#	- The functions that were never called, those with the most lines first.
#	- The number of lines, and how many of them were reached, for each file.
#
# There will also be a copy of each source file, with a number in front of
# each line saying how many times it was run.  Lines that were never reached
# are marked "#####".  The last line of the output says where these files are.
#
# That a line was reached does not mean that any test checks its result.
#
# The code used depends on the options, the processor, and the compiler, so no
# single run can reach everything.  Examples:
#
#	maintenance/coverage.sh --disable-sse
#	maintenance/coverage.sh --with-beagle
#	maintenance/coverage.sh --with-mpi
#	maintenance/coverage.sh CC=clang
#
# GCC and Clang count lines in different ways, so only compare numbers that
# come from the same compiler.  The numbers also vary a little from one run to
# the next, since some analyses in the tests use random seeds.
#
# On OpenBSD 8.0, nothing is recorded by programs that use libpthread, so
# "--with-beagle" does not work there.
#
# Environment variables:
#
#	GCOV	command to use instead of the "gcov" that belongs to the
#		compiler, for example "gcov-14" or "llvm-cov-18 gcov"
#	JOBS	number of jobs that "make" may run at the same time (default 4)
#
# The exit status is 0 if all tests passed, 1 if any test failed, and 2 if
# there is no result.

error () {
	printf '%s\n' "$1" >&2
	exit 2
}

# Usage: run name command [argument ...]
# Runs a command, saving its output in the file "name.log".
run () {
	log=$tmpdir/$1.log
	shift
	printf 'Running %s\n' "$*" >&2
	"$@" >"$log" 2>&1 </dev/null
}

# Usage: failed
# Shows the end of the output of the last command, and gives up.
failed () {
	tail -n 20 "$log" >&2
	error 'The last command failed'
}

# Usage: find_gcov
# Sets GCOV to the command that belongs to the compiler used.
find_gcov () {
	cc=$(sed -n 's/^CC = //p' src/Makefile)

	# cc is unquoted on purpose; it may contain options
	case $($cc --version 2>/dev/null) in
		*clang*)
			GCOV=$($cc -print-prog-name=llvm-cov)
			if ! command -v "$GCOV" >/dev/null; then
				# macOS
				GCOV='xcrun llvm-cov'
			fi
			GCOV="$GCOV gcov"
			;;
		*)
			GCOV=$($cc -print-prog-name=gcov)
	esac
}

# Usage: remove_build
# Removes the worktree.
remove_build () {
	cd "$top" && git worktree remove --force "$tmpdir/build"
} 2>/dev/null

top=$(git rev-parse --show-toplevel) || exit 2

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/coverage.XXXXXXXX") || exit 2
trap 'remove_build; rm -rf "$tmpdir"' EXIT
trap 'exit 2' HUP INT TERM

git -C "$top" worktree add -q --detach "$tmpdir/build" || exit 2
cd "$tmpdir/build" || exit 2

# Without optimization, each line of the source has its own instructions
run configure ./configure --disable-doc "$@" CFLAGS="-O0 --coverage $CFLAGS" ||
	failed
run make make -j "${JOBS:-4}" || failed

status=0
run check make -j "${JOBS:-4}" check || status=1

if [ ! -f src/mb-bayes.gcda ]; then
	[ "$status" -eq 0 ] || failed
	error 'The tests passed, but MrBayes did not record what was run'
fi

[ -n "$GCOV" ] || find_gcov

cd src || exit 2
log=$tmpdir/gcov.log
printf 'Running %s\n' "$GCOV" >&2
for file in *.c; do
	name=${file%.c}
	# GCOV is unquoted on purpose; it may contain arguments
	LC_ALL=C $GCOV -f -o . "mb-$name.gcda" >"$log" 2>&1 && [ -f "$file.gcov" ] ||
		failed
	mv -- "$file.gcov" "$tmpdir" || exit 2

	awk -v file="$file" '
		/^Function/ { name = $2; gsub("\047", "", name) }
		/^File/ { name = "" }
		/^Lines executed:0\.00%/ && name != "" {
			printf("%7d  %-12s  %s\n", $4, file, name)
		}' "$log" >>"$tmpdir/functions"
done

echo 'Functions never called:'
echo
echo '  Lines  File          Function'
sort -k 1,1nr -k 2 "$tmpdir/functions"
echo
echo 'Lines reached:'
echo
cd "$tmpdir" || exit 2
awk '
	function show (name, reached, lines) {
		printf("%-12s  %6d of %6d  %5.1f%%\n", name, reached, lines,
			lines ? 100 * reached / lines : 0)
	}
	FNR == 1 {
		if (file != "")
			show(file, reached, lines)
		file = FILENAME
		sub(/^\.\//, "", file)
		sub(/\.gcov$/, "", file)
		reached = lines = 0
	}
	{
		count = $0
		sub(/:.*/, "", count)
	}
	count ~ /[0-9]/ { reached++; all_reached++ }
	count ~ /[0-9#=]/ { lines++; all_lines++ }
	END {
		show(file, reached, lines)
		show("All", all_reached, all_lines)
	}' ./*.gcov
echo

if [ "$status" -ne 0 ]; then
	echo 'Some tests failed, so the numbers may be too low:'
	grep -E '^(FAIL|ERROR):' check.log
	echo
fi

# Keep only the files for the user
trap - EXIT
remove_build
rm -f "$tmpdir/functions" "$tmpdir"/*.log
printf 'Files with marked lines: %s\n' "$tmpdir"

exit "$status"
