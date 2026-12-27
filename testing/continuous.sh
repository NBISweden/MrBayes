#!/bin/sh

# Tests that continuous data can be analysed, alone and together with other
# data.  The values are between 0 and 1, which MrBayes expects by default.

. "$(dirname "$0")/functions.sh"

# Usage: analyse description nchar datatype <matrix
# Analyses the data.  The test succeeds if the analysis is completed.
analyse () {
	{
		printf '#NEXUS\nbegin data;\n'
		printf 'dimensions ntax=5 nchar=%d;\n' "$2"
		printf 'format datatype=%s gap=- missing=?;\nmatrix\n' "$3"
		cat
		printf ';\nend;\nbegin mrbayes;\n'
		printf 'set autoclose=yes nowarnings=yes seed=1 swapseed=1;\n'
		printf 'mcmc nruns=1 nchains=2 ngen=500 samplefreq=50;\nend;\n'
	} >data.nex

	mb data.nex && grep -q 'Analysis completed' output
	report "$?" "$1"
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
