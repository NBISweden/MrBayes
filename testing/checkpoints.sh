#!/bin/sh

# Tests of continuing analyses from checkpoint files.
#
# These tests use a tiny data set and very short runs.  Each analysis is run
# twice, the second time with "append=yes".  The second run must start with the
# likelihoods that the first one ended with.
#
# Environment variables (set by "make check"):
#
#	MB		absolute path of the MrBayes executable
#	TESTS_USE_MPI	"yes" if MrBayes needs to be run using mpirun

if [ ! -x "$MB" ]; then
	echo 'Bail out! MB is not set to the path of the MrBayes executable'
	exit 1
fi

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/checkpoints.XXXXXXXX") || exit 1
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

# Usage: same_likelihood run
# Compares the likelihood of the cold chain at the end of the first analysis
# (generation 100) with the one that the second analysis started with.  Also
# makes sure that the second analysis added samples to the same file.  With MPI,
# MrBayes only shows the likelihoods for the first of the two runs.
same_likelihood () {
	awk -v run="$1" '
	FNR == NR {
		if ($1 == 100) { before = $2; found++ }
		if ($1 == 200) found++
		next
	}
	/Initial log likelihoods/ { current = $NF + 0 }
	current == run && $1 == "Chain" && $2 == 1 { after = $4; found++ }
	END {
		if (found != 3) {
			printf "# Run %d: Did not find expected values\n", run
			exit 1
		}
		diff = before - after
		if (diff < -0.001 || diff > 0.001) {
			printf "# Run %d: Likelihood was %f, but continued from %f\n",
				run, before, after
			exit 1
		}
	}' "data.nex.run$1.p" output
}

# Usage: check_continue description [command ...]
# Runs an analysis using the given commands for setting up the model, and then
# continues it.  MrBayes is started anew for the second part.
check_continue () {
	t=$(( t + 1 ))
	description=$1
	shift

	rm -f data.nex.*
	if	mb_commands 'set seed=1 swapseed=1' 'execute data.nex' "$@" "$mcmc ngen=100" &&
		mb_commands 'execute data.nex' "$@" "$mcmc ngen=200 append=yes" &&
		same_likelihood 1 &&
		{ [ "$TESTS_USE_MPI" = yes ] || same_likelihood 2; }
	then
		printf 'ok %d - %s\n' "$t" "$description"
	else
		printf 'not ok %d - %s\n' "$t" "$description"
		sed 's/^/# /' output
	fi
}

mcmc='mcmc nruns=2 nchains=2 samplefreq=10 printfreq=100 diagnfreq=100 checkpoint=yes checkfreq=100'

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
begin trees;
	tree unrooted = (a:0.1,b:0.2,(c:0.3,d:0.4):0.5);
	tree rooted = [&R] ((a,b),(c,d));
end;
END_DATA

check_continue 'Continue analysis with free topology'

# Fixed topologies must be left out of the checkpoint file.  See issue 364.

check_continue 'Continue analysis with fixed topology' \
	'prset topologypr=fixed(unrooted)'

check_continue 'Continue analysis with fixed topology and branch lengths' \
	'prset topologypr=fixed(unrooted) brlenspr=fixed(unrooted)'

check_continue 'Continue clock analysis with fixed topology' \
	'prset topologypr=fixed(rooted) brlenspr=clock:uniform'

check_continue 'Continue analysis with fixed topology for one of two partitions' \
	'partition halves = 2: 1-4, 5-8' \
	'set partition=halves' \
	'unlink topology=(all) brlens=(all)' \
	'prset applyto=(1) topologypr=fixed(unrooted)'

echo "1..$t"
