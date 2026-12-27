#!/bin/sh

# Tests that the results of complete analyses are plausible.
#
# The ranges are wide enough for any seed.  A value outside its range means that
# something is wrong, not that the analysis was too short.  The seeds are fixed
# to make it possible to repeat a failure, but the values still differ between
# computers and compilers, since these may round numbers differently.

. "$(dirname "$0")/functions.sh"

# Usage: check_value description text field low high
# Looks for the only line of output containing the text.  The value in the given
# field of that line, where 0 is the last field, must be in the given range.
# The value is also printed, which shows in the log.
check_value () {
	awk -v text="$2" -v field="$3" -v low="$4" -v high="$5" '
	index($0, text) {
		value = field ? $field : $NF
		found++
	}
	END {
		if (found != 1) {
			printf "# Found %d lines with \"%s\", not 1\n", found, text
			exit 1
		}
		printf "# Value: %s\n", value
		exit !(value >= low && value <= high)
	}' "$tmpdir/output"
	report "$?" "$1 in [$4,$5]"
}

# Usage: analyse description ngen command [command ...]
# Runs an analysis of two partitions, using the given commands for setting up
# the rest of the model, and looks at the results.
analyse () {
	description=$1
	ngen=$2
	shift 2

	if	mb_commands 'set seed=1 swapseed=1' \
			'execute primates.nex' \
			'partition halves = 2: 1-400, 401-.' \
			'set partition=halves' \
			'lset nst=mixed rates=invgamma' \
			'unlink statefreq=(all) revmat=(all) pinvar=(all) shape=(all)' \
			"$@" "mcmc ngen=$ngen" 'sump' 'sumt' &&
		grep -q 'Analysis completed' output
	then
		report 0 "$description: analysis completed"
	else
		report 1 "$description: analysis completed"
		return
	fi

	check_value "$description: likelihood of best state" \
		'Likelihood of best state for "cold" chain of run 1' 0 -5725 -5690
	check_value "$description: mean tree length" 'TL{all}' 2 2.5 4
	check_value "$description: difference in split frequencies between runs" \
		'Average standard deviation of split frequencies = ' 0 0 0.05
	check_value "$description: average PSRF" \
		'Average PSRF for parameter values' 0 0.9 1.2
}

cp "$examples/primates.nex" . || exit 1

analyse 'Two partitions' 10000 'prset ratepr=variable'

analyse 'Relaxed clock' 20000 \
	'prset brlenspr=clock:uniform clockratepr=exp(1) clockvarpr=igr'

echo "1..$t"
