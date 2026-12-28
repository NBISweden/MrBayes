# Functions shared by the test scripts in this directory.
#
# Each script reads this file at its start:
#
#	. "$(dirname "$0")/functions.sh"
#
# This also creates a temporary directory and makes it the current directory.
# The directory is removed when the script ends.  The variable "examples" has
# the path of the directory with example data.
#
# Environment variables (set by "make check"):
#
#	MB		absolute path of the MrBayes executable
#	TESTS_USE_MPI	"yes" if MrBayes needs to be run using mpirun

if [ ! -x "$MB" ]; then
	echo 'Bail out! MB is not set to the path of the MrBayes executable'
	exit 1
fi

# Usage: cleanup
# Stops MrBayes, if it is running, and removes the temporary directory.
# MrBayes catches INT and TERM during an analysis, and then asks whether to
# stop, so HUP is used instead.
cleanup () {
	trap '' HUP INT TERM
	if [ -n "$pid" ]; then
		kill -HUP "$pid"
		wait "$pid"
	fi 2>/dev/null
	rm -rf "$tmpdir"
}

pid=	# process ID of MrBayes, or mpirun, while running
t=0	# current test number

examples=$(cd "$(dirname "$0")/../examples" && pwd) || exit 1
tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/$(basename "$0" .sh).XXXXXXXX") || exit 1
trap cleanup EXIT
trap 'exit 1' HUP INT TERM
cd "$tmpdir" || exit 1

# Usage: mb [argument ...]
# Runs MrBayes, saving its output in the file "output" in the temporary
# directory.  Commands are read from the file named by the variable "input", if
# it is set.
mb () {
	if [ "$TESTS_USE_MPI" = yes ]; then
		set -- mpirun -np 2 -H localhost:2 "$MB" "$@"
	else
		set -- "$MB" "$@"
	fi

	# Run in the background, since signals are not handled until a command
	# in the foreground has ended.
	"$@" >"$tmpdir/output" 2>&1 <"${input:-/dev/null}" & pid=$!
	wait "$pid"
	set -- "$?"
	pid=
	return "$1"
}

# Usage: mb_commands command [command ...]
# Runs MrBayes on a file containing the given commands.
mb_commands () {
	{
		printf '#NEXUS\nbegin mrbayes;\n'
		printf '%s;\n' "$@"
		printf 'end;\n'
	} >commands.nex
	mb commands.nex
}

# Usage: report status description
# Prints the result of a test, with the output of MrBayes if it failed.
report () {
	t=$(( t + 1 ))
	if [ "$1" -eq 0 ]; then
		printf 'ok %d - %s\n' "$t" "$2"
	else
		printf 'not ok %d - %s\n' "$t" "$2"
		sed 's/^/# /' "$tmpdir/output"
	fi
}
