#!/bin/sh

# Tests that there is no limit on the length of lines, and of the words on them.
# The words are longer than the limit of 99990 characters in earlier versions.
# See issue 113.

. "$(dirname "$0")/functions.sh"

nchar=150000

# Usage: sequence name number
# Prints a name and a sequence without spaces or line breaks.  The number
# decides where the sequence is different from those with other numbers.
sequence () {
	awk -v name="$1" -v number="$2" -v nchar="$nchar" 'BEGIN {
		printf "%s ", name
		for (i = 0; i < nchar; i++)
			printf "%s", substr("ACGT", (i + (i % 7 < number)) % 4 + 1, 1)
		print ""
	}'
}

# Usage: data
# Prints a data block with each sequence on one line.
data () {
	printf '#NEXUS\nbegin data;\n'
	printf 'dimensions ntax=4 nchar=%d;\n' "$nchar"
	printf 'format datatype=dna;\nmatrix\n'
	sequence a 0
	sequence b 1
	sequence c 2
	sequence d 4
	printf ';\nend;\n'
}

# Usage: analyse file
# Runs a short analysis of a file, and saves the samples in the file "samples".
# The first line of the file with samples is different every time.
analyse () {
	mb_commands 'set seed=1 swapseed=1' "execute $1" \
		'set seed=1 swapseed=1' \
		'mcmc nruns=1 nchains=2 ngen=20 samplefreq=5 printfreq=20 checkpoint=no' &&
	sed 1d "$1.p" >samples
}

data >long.nex
data | fold -w 80 >short.nex

# The analysis is started from another file, so this also tests that a file is
# read as before after a file with longer lines.

analyse long.nex
report "$?" 'Sequences on one line'

mv samples expect
analyse short.nex && cmp expect samples >>output 2>&1
report "$?" 'Same samples with sequences on several lines'

# Long words in comments, which are read in another way in files with samples.

sequence '' 0 >word

for suffix in p t; do
	cp "long.nex.$suffix" samples
	{
		sed 1q samples
		printf '['
		cat word
		printf ']\n'
		sed 1d samples
	} >"long.nex.$suffix"
done

mb_commands 'sump filename=long.nex nruns=1 relburnin=no burnin=0' &&
grep -q 'Model parameter summaries' output
report "$?" 'Long word in file read by sump'

mb_commands 'execute short.nex' \
	'sumt filename=long.nex nruns=1 relburnin=no burnin=0' &&
grep -q 'Summary statistics for informative' output
report "$?" 'Long word in file read by sumt'

# Without a closing quotation mark, the rest of the line is the name.  What is
# left in memory of the longer line before it must not be read.

mb_commands 'set seed=1 swapseed=1' 'execute "no file'
grep -q "Instead found 'end' in command 'Execute'" output
report "$?" 'File name without closing quotation mark'

# Commands that are typed, or read from standard input.  There are many spaces in
# the middle of a command, so the rest of it is lost if the line is cut.  The
# last line has no newline character.  This is not tested with MPI, since mpirun
# may crash at the end of input that is larger than a pipe can hold (seen with
# Open MPI 4.1.6, and with other programs than MrBayes).

input=commands.txt
{
	printf 'execute short.nex\n'
	printf 'charset'
	tr 'ACGT\n' '     ' <word
	printf 'set1 = 1-3; taxset set2 = 1-2\n'
	printf 'taxset set3 = 3-4'
} >"$input"
if [ "$TESTS_USE_MPI" = yes ]; then
	t=$(( t + 1 ))
	echo "ok $t # SKIP Long line of commands on standard input"
else
	mb
	[ "$?" -eq 0 ] &&
	grep -q 'Defining charset called .set1' output &&
	grep -q 'Defining taxset called .set2' output &&
	grep -q 'Defining taxset called .set3' output
	report "$?" 'Long line of commands on standard input'
fi

echo "1..$t"
