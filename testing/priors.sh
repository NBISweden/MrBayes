#!/bin/sh

# Tests that analyses without data give the priors.
#
# With "data=no", all likelihoods are the same, and the samples should follow
# the prior probabilities.  The right results are then known.  They will be wrong
# if a move does not correct for proposing some values or trees more often than
# others, which is hard to see in analyses with data.
#
# The ranges are wide enough for any seed.  The seeds are fixed to make it
# possible to repeat a failure.

. "$(dirname "$0")/functions.sh"

# Usage: analyse description ngen command [command ...]
# Runs an analysis without data, using the given commands for setting up the
# model.
analyse () {
	description=$1
	ngen=$2
	shift 2

	rm -f data.nex.*
	mb_commands 'set seed=1 swapseed=1' 'execute data.nex' "$@" \
		"mcmc data=no nruns=2 nchains=1 ngen=$ngen samplefreq=100 printfreq=$ngen diagnfreq=$ngen" \
		'sump' 'sumt minpartfreq=0'
	report "$?" "$description: analysis completed"
}

# Usage: check_mean description parameter low high
# The mean of the parameter must be in the given range.
check_mean () {
	awk -v parameter="$2" -v low="$3" -v high="$4" '
	$1 == parameter { mean = $2; found++ }
	END {
		printf "# Mean: %s\n", mean
		exit !(found == 1 && mean >= low && mean <= high)
	}' data.nex.pstat
	report "$?" "$1 in [$3,$4]"
}

# Usage: check_groups description number probability [probability ...]
# Looks at how often groups of taxa are found in the trees.  There must be the
# given number of different groups.  The first probability is that of each group
# of two taxa, the next that of each group of three taxa, and so on.
check_groups () {
	description=$1
	number=$2
	shift 2

	awk -v number="$number" -v probabilities="$*" '
	BEGIN { split(probabilities, probability, " ") }
	FNR <= 2 { next }
	FNR == NR { size[$1] = gsub(/\*/, "", $2); next }
	size[$1] - 1 in probability {
		diff = $3 - probability[size[$1] - 1]
		if (diff < 0)
			diff = -diff
		if (diff > largest)
			largest = diff
		found++
	}
	END {
		printf "# Found %d groups, largest difference: %f\n", found, largest
		exit !(found == number && largest < 0.04)
	}' data.nex.parts data.nex.tstat
	report "$?" "$description"
}

# The sequences only matter to the moves that prefer trees with few changes.
# They are very different, to give these moves a lot to correct for.

cat >data.nex <<'END_DATA'
#NEXUS
begin data;
	dimensions ntax=6 nchar=20;
	format datatype=dna;
	matrix
		a AAAAAAAAAACCCCCGGGGT
		b AAAAAAAAAACCCCCGGGTT
		c AAAAAAAAAACCCCCTTTGT
		d CCCCCAAAAAGGGGGTTTGA
		e CCCCCGGGGGTTTTTTTTGA
		f CCCCCGGGGGTTTTTTATGA
	;
end;
begin trees;
	tree given = [&U] ((a:0.1,b:0.1):0.1,c:0.1,((d:0.1,e:0.1):0.1,f:0.1):0.1);
end;
END_DATA

# The mean of a parameter with a Dirichlet prior is its share of the sum of all
# numbers given.  Small numbers make faults easy to see.

analyse 'Substitution model' 200000 \
	'lset nst=6 rates=invgamma' \
	'prset topologypr=fixed(given) brlenspr=fixed(given)' \
	'prset revmatpr=dirichlet(0.5,1,1,2,2,4) statefreqpr=dirichlet(0.5,1,2,4)' \
	'prset shapepr=exponential(1) pinvarpr=uniform(0,1)'
check_mean 'Substitution model: mean A-C rate' 'r(A<->C)' 0.02 0.08
check_mean 'Substitution model: mean G-T rate' 'r(G<->T)' 0.3 0.46
check_mean 'Substitution model: mean frequency of A' 'pi(A)' 0.03 0.1
check_mean 'Substitution model: mean frequency of T' 'pi(T)' 0.45 0.62
check_mean 'Substitution model: mean shape of gamma distribution' alpha 0.8 1.2
check_mean 'Substitution model: mean proportion of invariable sites' pinvar 0.38 0.62

# There are 105 trees for six taxa, all equally probable.  In 15 of them, two
# given taxa are separated from the other four, and in 9 of them, three given
# taxa are separated from the other three.  The groups are those without the
# first taxon, so a group of four taxa is the same as one of two.

analyse 'Trees without clock' 200000 \
	'lset nst=1' \
	'prset statefreqpr=fixed(equal) brlenspr=unconstrained:gammadir(1,0.1,1,1)'
check_mean 'Trees without clock: mean tree length' TL 8 12
check_groups 'Trees without clock: all trees equally common' 25 0.1429 0.0857 0.1429

# With a clock, all orders of the branching events are equally probable.  The
# probability of a group of k taxa out of n is 2n / (k (k + 1) C(n,k)).
#
# The moves that change the age of the tree, and the variance of the rates, are
# used more than by default, and the first one also starts with larger steps.
# Otherwise, a much longer analysis is needed.  The mean of the variance should
# be 1, but is often lower since it still changes slowly.

analyse 'Relaxed clock' 400000 \
	'lset nst=1' \
	'prset statefreqpr=fixed(equal) brlenspr=clock:uniform treeagepr=gamma(1,1)' \
	'prset clockvarpr=igr igrvarpr=exponential(1)' \
	'propset TreeStretch(V)$prob=10 TreeStretch(V)$lambda=1.3 Multiplier(IGRvar)$prob=10'
check_mean 'Relaxed clock: mean age of tree' TH 0.8 1.2
check_mean 'Relaxed clock: mean variance of rates' igrvar 0.2 3
check_groups 'Relaxed clock: all orders of branching equally common' 56 0.1333 0.05 0.04 0.0667

echo "1..$t"
