#!/bin/sh

# Tests that likelihoods are correct.

. "$(dirname "$0")/functions.sh"

# MrBayes uses other functions for the likelihoods of partitions that ancestral
# states or rates of sites are reported for, instead of those using SSE (etc.)
# or the Beagle library.  The reports don't change the analysis, so all samples
# should have the same likelihoods with and without them.
#
# Different functions round numbers differently.  The analyses are kept short,
# since sooner or later such a difference decides whether a move is accepted,
# and the samples are then no longer the same.

# Usage: analyse name report-options
# Runs an analysis of two partitions.  The samples are saved in files with the
# given name.  Each command that changes the model uses random numbers, so the
# "report" command is needed also when nothing is to be reported.
analyse () {
	mb_commands 'set seed=1 swapseed=1' \
		'execute primates.nex' \
		'partition halves = 2: 1-400, 401-.' \
		'set partition=halves' \
		'lset nst=mixed rates=invgamma' \
		'unlink statefreq=(all) revmat=(all) pinvar=(all) shape=(all)' \
		'prset ratepr=variable' \
		'constraint apes = 3-7' \
		'prset topologypr=constraints(apes)' \
		"report $2" \
		"mcmc nruns=2 nchains=1 ngen=500 samplefreq=10 printfreq=500 diagnfreq=500 filename=$1"
}

# Usage: has_reports name first last
# Makes sure that ancestral states and rates are reported for the characters
# from the first to the last, and for no others of the 898 characters.
has_reports () {
	awk -F '\t' -v first="$2" -v last="$3" '
	NR == 2 {
		for (i = 1; i <= NF; i++) {
			if ($i ~ /^r\([0-9]+\)$/)
				rates[substr($i, 3) + 0]++
			if ($i ~ /^p\([ACGT]\)\{[0-9]+@apes\}$/)
				states[substr($i, 6) + 0]++
		}
	}
	END {
		for (i = 1; i <= 898; i++) {
			wanted = (i >= first && i <= last)
			if (rates[i] != wanted || states[i] != 4 * wanted) {
				printf "# Character %d: %d rates and %d states\n",
					i, rates[i], states[i]
				exit 1
			}
		}
	}' "$1.run1.p"
}

# Usage: same_likelihoods name name
# Compares the likelihoods of all 51 samples from two analyses.
same_likelihoods () {
	for run in 1 2; do
		awk -v run="$run" '
		FNR <= 2 { next }
		FNR == NR { likelihood[$1] = $2; next }
		{
			diff = $2 - likelihood[$1]
			if (!($1 in likelihood) || !(diff > -0.01 && diff < 0.01)) {
				printf "# Run %d, generation %d: Likelihood is %f, not %f\n",
					run, $1, $2, likelihood[$1]
				failed = 1
				exit
			}
			found++
		}
		END { exit failed || found != 51 }' "$1.run$run.p" "$2.run$run.p" ||
			return 1
	done
}

# Usage: check_reports description name report-options first last
check_reports () {
	analyse "$2" "$3 ancstates=yes siterates=yes" && has_reports "$2" "$4" "$5"
	report "$?" "$1: reported"
	same_likelihoods without "$2"
	report "$?" "$1: same likelihoods as without"
}

cp "$examples/primates.nex" . || exit 1

analyse without 'ancstates=no siterates=no'
report "$?" 'Analysis without reports'

check_reports 'Ancestral states and site rates for both partitions' both '' 1 898
check_reports 'Ancestral states and site rates for first partition' first 'applyto=(1)' 1 400
check_reports 'Ancestral states and site rates for second partition' second 'applyto=(2)' 401 898

echo "1..$t"
