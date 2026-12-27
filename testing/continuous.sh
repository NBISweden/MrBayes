#!/bin/sh

# Tests that continuous data can be analysed, alone and together with other
# data.  The values are between 0 and 1, which MrBayes expects by default.
#
# Environment variables (set by "make check"):
#
#	MB		absolute path of the MrBayes executable
#	TESTS_USE_MPI	"yes" if MrBayes needs to be run using mpirun

if [ ! -x "$MB" ]; then
	echo 'Bail out! MB is not set to the path of the MrBayes executable'
	exit 1
fi

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/continuous.XXXXXXXX") || exit 1
trap 'rm -rf "$tmpdir"' EXIT
trap 'exit 1' HUP INT TERM
cd "$tmpdir" || exit 1

t=0	# current test number

# Usage: analyse description nchar datatype <matrix
# Analyses the data.  The test succeeds if the analysis is completed.
analyse () {
	t=$(( t + 1 ))
	{
		printf '#NEXUS\nbegin data;\n'
		printf 'dimensions ntax=5 nchar=%d;\n' "$2"
		printf 'format datatype=%s gap=- missing=?;\nmatrix\n' "$3"
		cat
		printf ';\nend;\nbegin mrbayes;\n'
		printf 'set autoclose=yes nowarnings=yes seed=1 swapseed=1;\n'
		printf 'mcmc nruns=1 nchains=2 ngen=500 samplefreq=50;\nend;\n'
	} >data.nex

	if [ "$TESTS_USE_MPI" = yes ]; then
		mpirun -np 2 -H localhost:2 "$MB" data.nex
	else
		"$MB" data.nex
	fi >output 2>&1 </dev/null

	if [ "$?" -eq 0 ] && grep -q 'Analysis completed' output; then
		printf 'ok %d - %s\n' "$t" "$1"
	else
		printf 'not ok %d - %s\n' "$t" "$1"
		sed 's/^/# /' output
	fi
}

echo 1..2

analyse 'Continuous data' 3 continuous <<'END_MATRIX'
A 0.92 0.33 0.11
B 0.97 0.29 0.14
C 0.71 0.55 0.30
D 0.12 0.84 0.73
E 0.05 0.92 0.78
END_MATRIX

analyse 'Continuous data and DNA' 11 'mixed(dna:1-8,continuous:9-11)' <<'END_MATRIX'
A ACGTACGT 0.92 0.33 0.11
B ACGTACGA 0.97 0.29 0.14
C ACGAACTA 0.71 0.55 0.30
D ACTAACTA 0.12 0.84 0.73
E ACTAGCTA 0.05 0.92 0.78
END_MATRIX
