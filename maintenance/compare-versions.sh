#!/bin/sh

# Compares the results of two versions of MrBayes, usually the latest
# release and the current development version.
#
# Usage:
#
#	maintenance/compare-versions.sh old [new] [-- option ...]
#
# "old" and "new" are tags, branches or commits.  Without "new", the commit
# currently checked out is used.  Both are built in temporary Git worktrees, so
# your own build is not touched.  The options are given to "configure" for
# both.  Examples:
#
#	maintenance/compare-versions.sh v3.2.10 develop
#	maintenance/compare-versions.sh v3.2.10 -- --with-beagle
#
# To compare with changes that are not committed (new files are not included):
#
#	maintenance/compare-versions.sh HEAD "$(git stash create)"
#
# Each case is a file of commands, maintenance/compare/*.txt in the
# working directory, which is given to both programs on their standard
# input.  The seeds for the random numbers are fixed, so the files
# written by the two programs should be identical.  Any change in the
# calculations, or in the use of random numbers, shows as a difference.
# Whether a difference is intended is for you to decide.
#
# There are two tests for each case:
#
#	results		all files written by the programs, and the exit status
#	messages	the text on the screen, apart from version and times
#
# The likelihoods are calculated by different code depending on the
# options.  To test all of it, repeat the comparison with the options
# "--disable-fma", "--disable-fma --disable-avx", and "--disable-fma
# --disable-avx --disable-sse".
#
# Commands failing in the old program, or a crash, make a case useless,
# and are reported as a failed test.  Cases that contain wrong commands
# on purpose have the text "Errors are expected" in a comment.
#
# Cases that MrBayes can't run with Beagle have the text "Expected to
# fail with Beagle: " and a reason in a comment.  If the programs are
# built with Beagle, their failures are marked with "# TODO" and don't
# count.
#
# Environment variables:
#
#	MPIRUN		command to start the programs, if they are built with
#			MPI, for example "mpirun -np 2"
#	CASES		names of the cases to use, for example
#			"dna-gtr clock-igr" (default all)
#	JOBS		number of jobs that "make" may run at the same time
#			(default 4)
#	KEEP		if set, the two programs and the output of all cases
#			are kept
#	CPU_LIMIT	seconds of processor time allowed for one program and
#			case, in case it never ends (default 60)
#
# The exit status is 0 if there are no differences, 1 if there are, and
# 2 if any comparison could not be made.

error () {
	printf '%s\n' "$1" >&2
	exit 2
}

# Usage: cleanup
# Stops the programs, if they are running, and removes the temporary
# worktree and directory.  MrBayes catches INT and TERM during an
# analysis, and then asks whether to stop, so HUP is used instead.
cleanup () {
	trap '' HUP INT TERM
	if [ -n "$pids" ]; then
		# pids is unquoted on purpose; there may be two
		# shellcheck disable=SC2086
		kill -HUP $pids
		wait
	fi 2>/dev/null
	git worktree remove --force "$tmpdir/build" 2>/dev/null
	[ -n "$KEEP" ] || rm -rf "$tmpdir"
}

# Usage: run command [argument ...]
# Runs a command, saving its output.  Shows the end of it, and gives up,
# if the command fails.
run () {
	printf 'Running %s\n' "$*" >&2
	"$@" >"$tmpdir/log" 2>&1 </dev/null && return
	tail -n 20 "$tmpdir/log" >&2
	error 'The last command failed'
}

# Usage: build program commit [option ...]
# Builds a commit in a temporary worktree, with the given options for
# "configure", and saves the program in the temporary directory.
build () {
	printf 'Building %s\n' "$2" >&2
	git worktree add -q --detach "$tmpdir/build" "$2" || exit 2
	(
		cd "$tmpdir/build" || exit 2
		program=$1
		shift 2
		run ./configure --disable-doc "$@"
		run make -C src -j "${JOBS:-4}"
		mv src/mb "$tmpdir/$program"
	) || exit 2
	git worktree remove --force "$tmpdir/build" || exit 2
}

usage () {
	error "Usage: $0 old [new] [-- option ...]"
}

if [ "$#" -eq 0 ] || [ "$1" = -- ]; then
	usage
fi
old_commit=$1
shift

new_commit=HEAD
if [ "$#" -gt 0 ] && [ "$1" != -- ]; then
	new_commit=$1
	shift
fi

# Leave only the options for "configure"
if [ "$#" -gt 0 ]; then
	[ "$1" = -- ] || usage
	shift
fi

for commit in "$old_commit" "$new_commit"; do
	git rev-parse -q --verify "$commit^{commit}" >/dev/null ||
		error "Not a commit: $commit"
done

beagle=no	# are the programs built with Beagle?
for option do
	case $option in
		--with-beagle=no|--without-beagle)	beagle=no ;;
		--with-beagle|--with-beagle=*)		beagle=yes ;;
	esac
done

top=$(git rev-parse --show-toplevel) || exit 2

# CASES is unquoted on purpose; it may contain several names
for name in $CASES; do
	[ -f "$top/maintenance/compare/$name.txt" ] ||
		error "No such case: $name"
done

pids=	# process IDs of the programs running
tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/compare.XXXXXXXX") || exit 2
trap cleanup EXIT
trap 'exit 2' HUP INT TERM

# Usage: start program directory case
# Starts the program in the background, in a new directory.  The files
# are left in "files" and the text on the screen in "screen".
start () {
	mkdir -p "$2/files" || exit 2
	cp "$top"/examples/*.nex "$top"/maintenance/compare/*.nex "$2/files" ||
		exit 2
	(
		cd "$2/files" || exit 1
		# Stop programs that never end, also if they fill the disk.
		# "ulimit -t" is in POSIX since 2024.
		# shellcheck disable=SC3045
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
	# Don't let the shell tell about crashes; the exit status shows them
	wait "$1" 2>/dev/null
	echo "$?" >"$2/files/exit-status"
	sed	-e 's/^\( *MrBayes \)[0-9].*/\1(version)/' \
		-e 's/commref_mb[0-9][[:alnum:]._-]*\.txt/commref_mb(version).txt/g' \
		-e 's/ -- [0-9]*:[0-9][0-9]:[0-9][0-9]$/ -- (time)/' \
		-e 's/\(Analysis completed in\) .*/\1 (time)/' \
		-e 's/\(Analysis used\) .* \(seconds of CPU time\)/\1 (time) \2/' \
		"$2/screen" >"$2/messages" || exit 2
}

# Usage: shorten <differences
# Prints the first lines of the output of "diff".  Replaces the start of
# long lines with "...", if the old and the new line are the same there,
# so that the difference is seen.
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

# Usage: report description status [reason]
# Prints the result of a test, with any details from the file "details".
# With a reason, a failure is expected, and not counted.
report () {
	if [ "$2" -gt 1 ]; then
		error "Could not compare $1: $(cat "$tmpdir/details")"
	fi
	t=$(( t + 1 ))
	if [ "$2" -eq 0 ]; then
		printf 'ok %d - %s\n' "$t" "$1"
	elif [ -n "$3" ]; then
		printf 'not ok %d - %s # TODO %s\n' "$t" "$1" "$3"
	else
		printf 'not ok %d - %s\n' "$t" "$1"
		shorten <"$tmpdir/details" | sed 's/^/# /'
		failed=$(( failed + 1 ))
	fi
}

build old-mb "$old_commit" "$@"
build new-mb "$new_commit" "$@"

set --
for name in $CASES; do
	set -- "$@" "$top/maintenance/compare/$name.txt"
done
[ "$#" -gt 0 ] || set -- "$top"/maintenance/compare/*.txt

t=0		# current test number
failed=0	# number of failed tests
unusable=0	# number of cases not working in the old program

echo "1..$(( 2 * $# ))"

for file do
	name=$(basename "$file" .txt)
	dir=$tmpdir/$name
	old=$dir/old
	new=$dir/new

	start "$tmpdir/old-mb" "$old" "$file"
	old_pid=$!
	pids=$old_pid
	start "$tmpdir/new-mb" "$new" "$file"
	new_pid=$!
	pids="$old_pid $new_pid"
	finish "$old_pid" "$old"
	finish "$new_pid" "$new"
	pids=

	reason=		# why the case is expected to fail, if it is
	if [ "$beagle" = yes ]; then
		reason=$(sed -n 's/.*Expected to fail with Beagle: \(.*\)]$/\1/p' "$file")
	fi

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
		report "$name: works in the old program" 1 "$reason"
		[ -n "$reason" ] || unusable=$(( unusable + 1 ))
		t=$(( t + 1 ))
		printf 'ok %d - %s # SKIP nothing to compare with\n' "$t" "$name"
		[ -n "$KEEP" ] || rm -rf "${dir:?}"
		continue
	fi
	if [ -n "$reason" ]; then
		printf '# %s was expected to fail with Beagle, but works\n' "$name"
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
