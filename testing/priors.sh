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

# Usage: analyse description data ngen command [command ...]
# Runs an analysis without data, using the given commands for setting up the
# model.  The taxa, and the number and type of the characters, are still read
# from a file.  There are no trees to summarise if the tree is fixed.
analyse () {
	description=$1
	data=$2
	ngen=$3
	shift 3

	set -- 'set seed=1 swapseed=1' "execute $data.nex" "$@" \
		"mcmc data=no nruns=2 nchains=1 ngen=$ngen samplefreq=100 printfreq=$ngen diagnfreq=$ngen filename=samples" \
		'sump'
	case "$*" in
		*'topologypr=fixed'*)	;;
		*)			set -- "$@" 'sumt minpartfreq=0' ;;
	esac

	rm -f samples.*
	mb_commands "$@"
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
	}' samples.pstat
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
	}' samples.parts samples.tstat
	report "$?" "$description"
}

# Usage: check_equal description file number
# The file, created by "sump", must list the given number of models.  The
# proportion of each must not differ from the expected one by more than half of
# it.
check_equal () {
	awk -v number="$3" '
	/^aamodel/ { probability[++found] = $2 }
	END {
		for (i = 1; i <= found; i++) {
			diff = probability[i] * number - 1
			if (diff < 0)
				diff = -diff
			if (diff > largest)
				largest = diff
		}
		printf "# Found %d, largest relative difference: %f\n", found, largest
		exit !(found == number && largest < 0.5)
	}' "$2"
	report "$?" "$1"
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
	tree clocktree = [&R] (((a:0.2,b:0.2):0.3,c:0.5):0.5,((d:0.4,e:0.4):0.4,f:0.8):0.2);
end;
END_DATA

sed 's/[AC]/0/g; s/[GT]/1/g; s/dna/restriction/' data.nex >restriction.nex

# The mean of a parameter with a Dirichlet prior is its share of the sum of all
# numbers given.  Small numbers make faults easy to see.

analyse 'Substitution model' data 200000 \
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

# All 203 ways of dividing the six substitution rates into groups are equally
# probable.  The mean number of groups is then 3.32.

analyse 'Mixed substitution models' data 100000 \
	'lset nst=mixed' \
	'prset topologypr=fixed(given) brlenspr=fixed(given)'
check_mean 'Mixed substitution models: mean number of different rates' k_revmat 3 3.6

# The last two characters are left out in the next two analyses, since only
# complete codons can be used.

analyse 'Mixed protein models' data 100000 \
	'exclude 19-20' \
	'lset nucmodel=protein' \
	'prset topologypr=fixed(given) brlenspr=fixed(given) aamodelpr=mixed'
check_equal 'Mixed protein models: all models equally common' samples.mstat 10

# The mean of the ratio x / (1 - x) is a / (b - 1) if x has a beta distribution
# with parameters a and b.  Rates for positive selection start at 1.

analyse 'Codon model' data 100000 \
	'exclude 19-20' \
	'lset nucmodel=codon nst=2 omegavar=ny98' \
	'prset topologypr=fixed(given) brlenspr=fixed(given)' \
	'prset tratiopr=beta(1,3) ny98omega3pr=exponential(1)' \
	'prset statefreqpr=fixed(equal) codoncatfreqs=dirichlet(1,2,4)'
check_mean 'Codon model: mean transition/transversion rate ratio' kappa 0.35 0.7
check_mean 'Codon model: mean rate ratio with positive selection' 'omega(+)' 1.7 2.3
check_mean 'Codon model: mean proportion with negative selection' 'pi(-)' 0.08 0.2
check_mean 'Codon model: mean proportion with positive selection' 'pi(+)' 0.48 0.66

analyse 'Covarion model' data 200000 \
	'lset nst=1 covarion=yes rates=adgamma' \
	'prset topologypr=fixed(given) brlenspr=fixed(given)' \
	'prset covswitchpr=uniform(0,1) ratecorrpr=uniform(-0.5,1)'
check_mean 'Covarion model: mean rate of switching on' 's(off->on)' 0.4 0.6
check_mean 'Covarion model: mean rate of switching off' 's(on->off)' 0.4 0.6
check_mean 'Covarion model: mean correlation of rates between sites' rho 0.15 0.35

# There are four rates with a mean of 1, listed from the lowest to the highest.

analyse 'Mixture of rates' data 100000 \
	'lset nst=1 rates=kmixture nmixtcat=4' \
	'prset topologypr=fixed(given) brlenspr=fixed(given)'
check_mean 'Mixture of rates: mean of lowest rate' 'mixturerates[1]' 0.2 0.3
check_mean 'Mixture of rates: mean of highest rate' 'mixturerates[4]' 1.88 2.28

# The mean rate of all characters is 1.  The first part has a quarter of them,
# and gets three quarters of the changes.

analyse 'Different rates for two parts' data 100000 \
	'partition parts = 2: 1-5, 6-20' \
	'set partition=parts' \
	'prset topologypr=fixed(given) brlenspr=fixed(given)' \
	'prset ratepr=dirichlet(3,1)'
check_mean 'Different rates for two parts: mean rate of first part' 'm{1}' 2.7 3.3
check_mean 'Different rates for two parts: mean rate of second part' 'm{2}' 0.23 0.43

# The frequencies at the root are either the same as in the rest of the tree, or
# have a prior of their own.

analyse 'Directional model' restriction 200000 \
	'lset coding=all statefrmod=mixed' \
	'prset topologypr=fixed(clocktree) statefreqpr=dirichlet(1,3)' \
	'propset Dirichlet(Pi)$prob=10 Slider(Pi)$prob=10' \
	'propset Dirichlet_root(Pi)$prob=10 Slider_root(Pi)$prob=10' \
	'propset RJ_Stat-Dir(Statefrmod)$prob=10'
check_mean 'Directional model: mean proportion of directional models' statefrmod 0.4 0.6
check_mean 'Directional model: mean frequency of 0' 'pi(0)' 0.2 0.3
check_mean 'Directional model: mean frequency of 0 at root' 'rootpi(0)' 0.38 0.62

# There are 105 trees for six taxa, all equally probable.  In 15 of them, two
# given taxa are separated from the other four, and in 9 of them, three given
# taxa are separated from the other three.  The groups are those without the
# first taxon, so a group of four taxa is the same as one of two.

analyse 'Trees without clock' data 200000 \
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

analyse 'Relaxed clock' data 400000 \
	'lset nst=1' \
	'prset statefreqpr=fixed(equal) brlenspr=clock:uniform treeagepr=gamma(1,1)' \
	'prset clockvarpr=igr igrvarpr=exponential(1)' \
	'propset TreeStretch(V)$prob=10 TreeStretch(V)$lambda=1.3 Multiplier(IGRvar)$prob=10'
check_mean 'Relaxed clock: mean age of tree' TH 0.8 1.2
check_mean 'Relaxed clock: mean variance of rates' igrvar 0.2 3
check_groups 'Relaxed clock: all orders of branching equally common' 56 0.1333 0.05 0.04 0.0667

echo "1..$t"
