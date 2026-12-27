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

# Usage: mb_commands command [command ...]
# Runs MrBayes on a file containing the given commands, saving its output in the
# file "output".
mb_commands () {
	{
		printf '#NEXUS\nbegin mrbayes;\n'
		printf '%s;\n' "$@"
		printf 'end;\n'
	} >commands.nex

	if [ "$TESTS_USE_MPI" = yes ]; then
		mpirun -np 2 -H localhost:2 "$MB" commands.nex
	else
		"$MB" commands.nex
	fi >output 2>&1 </dev/null
}

# Usage: report status description
# Prints the result of a test, with the output of MrBayes if it failed.
report () {
	t=$(( t + 1 ))
	if [ "$1" -eq 0 ]; then
		printf 'ok %d - %s\n' "$t" "$2"
	else
		printf 'not ok %d - %s\n' "$t" "$2"
		sed 's/^/# /' output
	fi
}

# Usage: check seed value string
# Sets the seed to the value.  The test succeeds if the output has the string.
check () {
	mb_commands "set $1=$2"
	grep -q -F -e "$3" output
	report "$?" "$1=$2"
}

# Usage: analyse seed swapseed name
# Runs a short analysis with the given seeds, and saves the samples from both
# runs in a file with the given name.  Reading the data uses random numbers, so
# the seeds are set again for the analysis itself.  The first line of each file
# with samples is an identifier that is different every time.
analyse () {
	rm -f data.nex.* "$3"
	mb_commands "set seed=$1 swapseed=$2" 'execute data.nex' \
		"set seed=$1 swapseed=$2" \
		'mcmc nruns=2 nchains=3 ngen=100 samplefreq=10 printfreq=100 diagnfreq=100 checkpoint=no' &&
	sed 1d data.nex.run1.p >"$3" &&
	sed 1d data.nex.run2.p >>"$3"
}

for seed in seed swapseed; do
	for value in 1 2147483646; do
		check "$seed" "$value" "Setting $seed to $value"
	done

	# Most of these don't fit in 32 bits (with and without a sign) or 64 bits.
	for value in 0 2147483647 2147483648 2147483649 4294967295 4294967297 \
		99999999999999999999
	do
		check "$seed" "$value" 'Error when setting parameter'
	done

	# These must not be cut to 1 and 2.
	for value in 1.5 2e9; do
		check "$seed" "$value" 'Error when setting parameter'
	done

	check "$seed" -1 "Instead found '-'"
done

cat >data.nex <<'END_DATA'
#NEXUS
begin data;
	dimensions ntax=6 nchar=8;
	format datatype=dna;
	matrix
		a ACGTACGT
		b ACGTACGA
		c ACGAACGA
		d TCGAACGA
		e TCGAACCA
		f TCGATCCA
	;
end;
END_DATA

# The smallest and largest seeds must be possible to use, not only to set.

analyse 1 1 first
report "$?" 'Analysis with smallest seeds'

for value in 2147483645 2147483646; do
	analyse "$value" "$value" largest
	report "$?" "Analysis with seeds $value"
done

# The same seeds must give the same samples, and other seeds other samples.

analyse 1 1 second && cmp first second >>output 2>&1
report "$?" 'Same seeds give same samples'

analyse 2 1 second && ! cmp -s first second
report "$?" 'Other seed gives other samples'

analyse 1 2 second && ! cmp -s first second
report "$?" 'Other swapseed gives other samples'

echo "1..$t"
