#!/bin/sh

# Tests of how MrBayes handles names of files.
#
# These tests use a tiny data set and very short runs.  They look at what files
# are read and written, never at the results of the analyses.
#
# Environment variables (set by "make check"):
#
#	MB		absolute path of the MrBayes executable
#	TESTS_USE_MPI	"yes" if MrBayes needs to be run using mpirun

if [ ! -x "$MB" ]; then
	echo 'Bail out! MB is not set to the path of the MrBayes executable'
	exit 1
fi

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/filenames.XXXXXXXX") || exit 1
trap 'rm -rf "$tmpdir"' EXIT
trap 'exit 1' HUP INT TERM
cd "$tmpdir" || exit 1

t=0	# current test number

# Tests that are expected to fail, by description.  Remove a test from this list
# when fixing what it tests.  Some of these fail because of buffer overflows and
# may succeed by chance, depending on the compiler and system.
cat >known_failures <<'END_KNOWN_FAILURES'
Reason for not opening file is given
Results with 99 character name are not silently overwritten
Summaries of data file with 99 character name
Summaries with 401 character name
Summaries with 405 character output name
Summaries with space in name
Summaries with space in output name
Name refused by file system: sump filename
Name refused by file system: sump outputname
Name refused by file system: sumss filename
Name refused by file system: sumt filename
Name refused by file system: sumt outputname
Plot of file with long name
Comparison of trees with long names
Log file with long name
Command reference with long name
Name refused by file system: plot filename
Name refused by file system: comparetree filename1
Name refused by file system: comparetree outputname
Name refused by file system: log start filename
Name refused by file system: manual filename
Name refused by file system: comparetree filename2
Analysis with 403 character output name
Summaries of analysis with 403 character output name
Analysis with space in output name
Name refused by file system: mcmc filename
Continue analysis with 96 character name
Checkpoint file with 404 character name
Continue analysis with 404 character name
Checkpoint file with 13 character name
Stepping-stone sampling with 403 character name
Summary of stepping-stone sampling with 403 character name
Working directory with 99 character name
Continue analysis in directory with 99 character name
Working directory with 405 character name
Continue analysis in directory with 405 character name
Name refused by file system: set dir
Execute file with 410 character path
Execute file with 415 character path containing space
Name refused by file system: execute
Need for quotes is explained
Command line: with space.nex
Command line: semi;colon.nex
Command line: (parentheses) [brackets].nex
Command line: "quotes".nex
Command line: åäö 日本.nex
Command line:  .nex
Command line: a.../b.../data.nex
Command line: a.../b.../more data.nex
Name refused by file system: command line
Command line: several names
Command line: file executing other file
END_KNOWN_FAILURES

# Usage: check description command [argument ...]
# The test succeeds if the command does.
check () {
	t=$(( t + 1 ))
	description=$1
	shift
	if "$@"; then
		printf 'ok %d - %s\n' "$t" "$description"
	else
		if grep -q -x -F -e "$description" "$tmpdir/known_failures"; then
			todo=' # TODO (known failure)'
		else
			todo=
		fi
		printf 'not ok %d - %s%s\n' "$t" "$description" "$todo"
		sed 's/^/# /' "$tmpdir/output"
	fi
}

# Usage: mb [argument ...]
# Runs MrBayes, saving its output in the file "output".
mb () {
	if [ "$TESTS_USE_MPI" = yes ]; then
		mpirun -np 2 -H localhost:2 "$MB" "$@"
	else
		"$MB" "$@"
	fi >"$tmpdir/output" 2>&1 </dev/null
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

# Usage: fails command [argument ...]
fails () {
	! "$@"
}

# Usage: output_has string
output_has () {
	grep -q -F -e "$1" "$tmpdir/output"
}

# Usage: files_exist name [name ...]
files_exist () {
	for file do
		if [ ! -f "$file" ]; then
			printf '# Missing file: %s\n' "$file"
			return 1
		fi
	done
}

# Usage: summaries_exist name
summaries_exist () {
	files_exist "$1.pstat" "$1.lstat" "$1.parts" "$1.con.tre"
}

# Usage: repeat string count
repeat () {
	awk -v s="$1" -v n="$2" 'BEGIN { while (n-- > 0) printf "%s", s }'
}

mcmc='mcmc nruns=2 nchains=1 ngen=100 samplefreq=10 printfreq=100 diagnfreq=100'

cat >data.nex <<'END_DATA'
#NEXUS
begin data;
	dimensions ntax=4 nchar=8;
	format datatype=dna;
	matrix
		a ACGTACGT
		b ACGTACGA
		c ACGAACGA
		d TCGAACGA
	;
end;
END_DATA

# Ordinary names.

mkdir dir
cp data.nex dir/data.nex
mb dir/data.nex
check 'Read file in subdirectory' output_has 'Reached end of file'

mb_commands 'execute data.nex' "$mcmc" 'sump' 'sumt'
check 'Analysis writes files named after data file' \
	files_exist data.nex.run1.p data.nex.run2.p data.nex.run1.t data.nex.run2.t data.nex.mcmc
check 'Summaries are named after data file' summaries_exist data.nex

# Quoted names containing spaces.

cp data.nex 'with space.nex'
mb_commands 'execute "with space.nex"' "$mcmc" 'sump' 'sumt'
check 'Analysis of data file with space in name' \
	files_exist 'with space.nex.run1.p' 'with space.nex.run1.t' 'with space.nex.mcmc'
check 'Summaries of data file with space in name' summaries_exist 'with space.nex'

# Files that can't be opened.

mb missing.nex
check 'Reason for not opening file is given' \
	output_has 'Could not open file "missing.nex": No such file or directory'

# Results from an earlier run must be found also when their names are long.
# The question about overwriting them is answered by "no" at end-of-file.

name=$(repeat n 99)
mb_commands 'execute data.nex' "$mcmc filename=$name"
check 'Analysis with 99 character output name' files_exist "$name.run1.p" "$name.run1.t"
mb_commands 'set nowarnings=no' 'execute data.nex' "$mcmc filename=$name"
check 'Results with 99 character name are not silently overwritten' \
	output_has 'There are results from a previous run'

# Names of data files that are just short enough to be accepted.  See issue 304.

for length in 98 99; do
	name=$(repeat d $(( length - 4 ))).nex
	cp data.nex "$name"
	mb_commands "execute $name" "$mcmc" 'sump' 'sumt'
	check "Summaries of data file with $length character name" summaries_exist "$name"
done

# Names given to the commands that summarize results.

# Usage: copy_results name
# Copies the results of the first analysis.
copy_results () {
	for suffix in run1.p run2.p run1.t run2.t; do
		cp "data.nex.$suffix" "$1.$suffix"
	done
}

long=$(repeat a 200)/$(repeat b 200)
mkdir "${long%/*}"
refused=$(repeat r 300)	# too long for the file system

copy_results "$long"
mb_commands 'execute data.nex' "sump filename=$long" "sumt filename=$long"
check 'Summaries with 401 character name' summaries_exist "$long"
mb_commands 'execute data.nex' "sump outputname=$long.out" "sumt outputname=$long.out"
check 'Summaries with 405 character output name' summaries_exist "$long.out"

copy_results 'my results'
mb_commands 'execute data.nex' 'sump filename="my results"' 'sumt filename="my results"'
check 'Summaries with space in name' summaries_exist 'my results'
mb_commands 'execute data.nex' 'sump outputname="my summary"' 'sumt outputname="my summary"'
check 'Summaries with space in output name' summaries_exist 'my summary'

for command in \
	'sump filename' \
	'sump outputname' \
	'sumss filename' \
	'sumt filename' \
	'sumt outputname'
do
	mb_commands 'execute data.nex' "$command=$refused"
	check "Name refused by file system: $command" \
		output_has "Could not open file \"$refused"
done

# Names given to other commands reading or writing files.

mb_commands 'execute data.nex' "plot filename=$long.run1.p"
check 'Plot of file with long name' output_has "parameter lines in file \"$long.run1.p\""

mb_commands 'execute data.nex' \
	"comparetree filename1=$long.run1.t filename2=$long.run2.t outputname=$long.comp"
check 'Comparison of trees with long names' files_exist "$long.comp.pairs" "$long.comp.dists"

mb_commands "log start filename=$long.log"
check 'Log file with long name' files_exist "$long.log"

mb_commands "manual filename=$long.txt"
check 'Command reference with long name' files_exist "$long.txt"

for command in \
	'plot filename' \
	'comparetree filename1' \
	'comparetree outputname' \
	'log start filename' \
	'manual filename'
do
	mb_commands 'execute data.nex' "$command=$refused"
	check "Name refused by file system: $command" \
		output_has "Could not open file \"$refused"
done

mb_commands 'execute data.nex' "comparetree filename1=data.nex.run1.t filename2=$refused"
check 'Name refused by file system: comparetree filename2' \
	output_has "Could not open file \"$refused"

# Names given to the commands that run analyses.

mb_commands 'execute data.nex' "$mcmc filename=$long.mc" 'sump' 'sumt'
check 'Analysis with 403 character output name' \
	files_exist "$long.mc.run1.p" "$long.mc.run2.t" "$long.mc.mcmc"
check 'Summaries of analysis with 403 character output name' summaries_exist "$long.mc"

mb_commands 'execute data.nex' "$mcmc filename=\"my analysis\""
check 'Analysis with space in output name' \
	files_exist 'my analysis.run1.p' 'my analysis.run2.t' 'my analysis.mcmc'

mb_commands 'execute data.nex' "$mcmc filename=$refused"
check 'Name refused by file system: mcmc filename' \
	output_has "Could not open file \"$refused"

# Continue an earlier analysis.

checkpoint='checkpoint=yes checkfreq=100'
for name in "$(repeat c 96)" "$long.ck" 'my checkpoint'; do
	mb_commands 'execute data.nex' "$mcmc $checkpoint filename=\"$name\""
	check "Checkpoint file with ${#name} character name" files_exist "$name.ckp"
	mb_commands 'execute data.nex' "$mcmc $checkpoint filename=\"$name\" ngen=200 append=yes"
	check "Continue analysis with ${#name} character name" output_has 'Analysis completed'
done

# Stepping-stone sampling writes an additional file.

mb_commands 'execute data.nex' \
	"ss nruns=2 nchains=1 ngen=1000 nsteps=4 samplefreq=10 printfreq=1000 diagnfreq=100 $checkpoint filename=$long.st" \
	'sumss askmore=no'
check 'Stepping-stone sampling with 403 character name' \
	files_exist "$long.st.ss" "$long.st.ckp"
check 'Summary of stepping-stone sampling with 403 character name' \
	output_has 'Marginal likelihood'

# The working directory.

for directory in "$(repeat w 99)" "$long.dir"; do
	mkdir "$directory"
	cp data.nex "$directory"
	mb_commands "set dir=$directory" 'execute data.nex' "$mcmc" 'sump' 'sumt'
	check "Working directory with ${#directory} character name" \
		summaries_exist "$directory/data.nex"
	mb_commands "set dir=$directory" 'execute data.nex' "$mcmc $checkpoint"
	mb_commands "set dir=$directory" 'execute data.nex' "$mcmc $checkpoint ngen=200 append=yes"
	check "Continue analysis in directory with ${#directory} character name" \
		output_has 'Analysis completed'
done

mb_commands "set dir=$refused" 'execute data.nex'
check 'Name refused by file system: set dir' output_has "Could not open file \"$refused/data.nex\""

# Names given to the execute command.  A name in the current directory, long
# paths, and a reference from one file to another.

mkdir "$long"
path=$long/data.nex
cp data.nex "$path"
mb_commands "execute $path" "$mcmc" 'sump' 'sumt'
check "Execute file with ${#path} character path" summaries_exist "$path"

path="$long/more data.nex"
cp data.nex "$path"
mb_commands "execute \"$path\"" "$mcmc" 'sump' 'sumt'
check "Execute file with ${#path} character path containing space" summaries_exist "$path"

mb_commands "execute $refused"
check 'Name refused by file system: execute' output_has "Could not open file \"$refused"

mb_commands 'execute with space.nex'
check 'Need for quotes is explained' output_has 'must be enclosed in double quotes'

# Names given on the command line.  These are used as they are.

for name in \
	'with space.nex' \
	'semi;colon.nex' \
	'(parentheses) [brackets].nex' \
	'"quotes".nex' \
	"apostrophe's.nex" \
	'åäö 日本.nex' \
	' .nex' \
	"$long/data.nex" \
	"$long/more data.nex"
do
	[ -f "$name" ] || cp data.nex "$name"
	mb "$name"
	check "Command line: $(printf '%s' "$name" | sed 's/aaa*/a.../; s/bbb*/b.../')" \
		output_has "Setting output file names to \"$name.run<i>.<p|t>\""
done

mb "$refused"
check 'Name refused by file system: command line' output_has "Could not open file \"$refused"

mb 'with space.nex' 'semi;colon.nex'
check 'Command line: several names' output_has 'Executing file "semi;colon.nex"'

printf '#NEXUS\nbegin mrbayes;\nexecute "with space.nex";\n%s;\nsump;\nsumt;\nend;\n' "$mcmc" >'my commands.nex'
rm -f 'with space.nex.'*
mb 'my commands.nex'
check 'Command line: file executing other file' summaries_exist 'with space.nex'

check 'Command line: failure is reported in exit status' fails mb missing.nex

echo "1..$t"
