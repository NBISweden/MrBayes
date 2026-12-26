#!/bin/sh

# Tests of what values are accepted for the seeds of the random number
# generators.  See issue 332.
#
# Environment variables (set by "make check"):
#
#	MB		absolute path of the MrBayes executable
#	TESTS_USE_MPI	"yes" if MrBayes needs to be run using mpirun

if [ ! -x "$MB" ]; then
	echo 'Bail out! MB is not set to the path of the MrBayes executable'
	exit 1
fi

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/seeds.XXXXXXXX") || exit 1
trap 'rm -rf "$tmpdir"' EXIT
trap 'exit 1' HUP INT TERM
cd "$tmpdir" || exit 1

t=0	# current test number

# Usage: check seed value string
# Sets the seed to the value.  The test succeeds if the output has the string.
check () {
	t=$(( t + 1 ))
	printf '#NEXUS\nbegin mrbayes;\nset %s=%s;\nend;\n' "$1" "$2" >commands.nex

	if [ "$TESTS_USE_MPI" = yes ]; then
		mpirun -np 2 -H localhost:2 "$MB" commands.nex
	else
		"$MB" commands.nex
	fi >output 2>&1 </dev/null

	if grep -q -F -e "$3" output; then
		printf 'ok %d - %s=%s\n' "$t" "$1" "$2"
	else
		printf 'not ok %d - %s=%s\n' "$t" "$1" "$2"
		sed 's/^/# /' output
	fi
}

for seed in seed swapseed; do
	for value in 1 2147483646; do
		check "$seed" "$value" "Setting $seed to $value"
	done

	# The last three don't fit in 32 bits (with and without a sign) or 64 bits.
	for value in 0 2147483647 2147483649 4294967297 99999999999999999999; do
		check "$seed" "$value" 'Error when setting parameter'
	done

	# These must not be cut to 1 and 2.
	for value in 1.5 2e9; do
		check "$seed" "$value" 'Error when setting parameter'
	done
done

echo "1..$t"
