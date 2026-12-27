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
# from a file.  Trees are not summarised if the tree is fixed, or belongs to a
# species tree, since "sumt" doesn't handle species trees safely.
analyse () {
	description=$1
	data=$2
	ngen=$3
	shift 3

	set -- 'set seed=1 swapseed=1' "execute $data.nex" "$@" \
		"mcmc data=no nruns=2 nchains=1 ngen=$ngen samplefreq=100 printfreq=$ngen diagnfreq=$ngen filename=samples" \
		'sump'
	case "$*" in
		*'topologypr=fixed'* | *'topologypr=speciestree'*)	;;
		*)	set -- "$@" 'sumt minpartfreq=0' ;;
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
# The file, created by "sump" or "sumt", must list the given number of models or
# trees.  The proportion of each must not differ from the expected one by more
# than half of it.
check_equal () {
	awk -v number="$3" '
	BEGIN { FS = "[ \t,]+" }
	/^aamodel/ { probability[++found] = $2 }
	/tree tree_/ { probability[++found] = $6 }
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

# Usage: check_group description group probability
# The group must be found in the given proportion of the trees.  Groups are
# written as in the output from "sumt", for example "**.." for the first two of
# four taxa.
check_group () {
	awk -v group="$2" -v probability="$3" '
	FNR == NR { if ($2 == group) id = $1; next }
	id != "" && $1 == id { found = $3 }
	END {
		printf "# Probability: %f\n", found
		diff = found - probability
		exit !(diff > -0.04 && diff < 0.04)
	}' samples.parts samples.tstat
	report "$?" "$1"
}

# Usage: check_age description group low high
# The mean age of the most recent common ancestor of the group must be in the
# given range.
check_age () {
	awk -v group="$2" -v low="$3" -v high="$4" '
	FNR == NR { if ($2 == group) age = "age[" $1 "]"; next }
	$1 == age { mean = $2; found++ }
	END {
		printf "# Mean: %s\n", mean
		exit !(found == 1 && mean >= low && mean <= high)
	}' samples.parts samples.vstat
	report "$?" "$1 in [$3,$4]"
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

# In 35 of the 105 trees, "a" and "b" are separated from "c" and "d".  In 5 of
# these, "e" and "f" are together.

analyse 'Constrained trees' data 200000 \
	'lset nst=1' \
	'constraint separate partial = a b : c d' \
	'constraint apart negative = e f' \
	'prset statefreqpr=fixed(equal) topologypr=constraints(separate,apart)'
check_equal 'Constrained trees: all allowed trees equally common' samples.trprobs 30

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

# The variance of the rates changes more quickly on a small tree with a fixed
# length.

for model in TK02 ILN WN IGR; do
	name=$(echo "$model" | tr '[:upper:]' '[:lower:]')
	analyse "Relaxed clock on fixed tree, $model" data 200000 \
		'delete b e f' \
		'lset nst=1' \
		'prset topologypr=fixed(clocktree) brlenspr=clock:fixed(clocktree)' \
		"prset statefreqpr=fixed(equal) clockvarpr=$name ${name}varpr=uniform(0.1,1)" \
		"propset Multiplier(${model}var)\$prob=10"
	check_mean "Relaxed clock on fixed tree, $model: mean variance of rates" "${name}var" 0.45 0.65
done

analyse 'Mixed relaxed clocks on fixed tree' data 200000 \
	'delete b e f' \
	'lset nst=1' \
	'prset topologypr=fixed(clocktree) brlenspr=clock:fixed(clocktree)' \
	'prset statefreqpr=fixed(equal) clockvarpr=mixed mixedvarpr=exponential(3)' \
	'propset Multiplier(Mixedvar)$prob=20 RJ_Clocks(MixedBrlens)$prob=1'
check_mean 'Mixed relaxed clocks on fixed tree: mean proportion of ILN models' m_RCl 0.4 0.6
check_mean 'Mixed relaxed clocks on fixed tree: mean variance of rates' mixedvar 0.15 0.7

# The sum of all branch lengths is 3.9, so there should be 3.9 changes of the
# rate if they appear at rate 1.

analyse 'CPP relaxed clock on fixed tree' data 400000 \
	'lset nst=1' \
	'prset topologypr=fixed(clocktree) brlenspr=clock:fixed(clocktree)' \
	'prset statefreqpr=fixed(equal) clockvarpr=cpp cppratepr=exponential(1)' \
	'propset Add_delete(CppEvents)$prob=20 Multiplier(Lambda_cpp)$prob=10'
check_mean 'CPP relaxed clock on fixed tree: mean rate of changes' cppRate 0.6 1.5
check_mean 'CPP relaxed clock on fixed tree: mean number of changes' n_CPP 2.3 5.8

# Two of the four taxa have the age 0.5, half of the age of the tree.  The
# common ancestor of the other two is younger than that with a probability of
# 1 - ln(2).  These two are then a group, and all orders of the remaining
# branching events are equally probable.  Otherwise, it is the same as for four
# taxa of the same age.

analyse 'Dated tips' data 200000 \
	'delete e f' \
	'lset nst=1' \
	'calibrate a=fixed(0.5) b=fixed(0.5) c=uniform(0,0.5)' \
	'prset statefreqpr=fixed(equal) brlenspr=clock:uniform treeagepr=fixed(1)' \
	'prset nodeagepr=calibrated clockratepr=lognormal(0,0.5)'
check_mean 'Dated tips: mean clock rate' clockrate 1 1.25
check_age 'Dated tips: mean age of tip' '..*.' 0.225 0.275
check_group 'Dated tips: proportion of trees with the two old tips together' '**..' 0.2563
check_group 'Dated tips: proportion of trees with the two young tips together' '..**' 0.4609
check_group 'Dated tips: proportion of trees with one old tip apart' '.***' 0.2178

# Usage: check_nodes distribution distribution distribution
# Runs an analysis where the ages of three nodes have the given distributions,
# which must all have a mean of about 1.5.  Only the ages change, not the tree.
# Larger steps than by default are needed for this.
check_nodes () {
	analyse "Dated nodes, $1 $2 $3" data 200000 \
		'lset nst=1' \
		'constraint first = a b' \
		'constraint second = c d' \
		'constraint third = e f' \
		"calibrate first=$1 second=$2 third=$3" \
		'prset statefreqpr=fixed(equal) topologypr=constraints(first,second,third)' \
		'prset brlenspr=clock:uniform nodeagepr=calibrated treeagepr=fixed(10)' \
		'propset ExtSPRClock(Tau,V)$prob=0 NNIClock(Tau,V)$prob=0' \
		'propset ParsSPRClock(Tau,V)$prob=0 TreeStretch(V)$prob=0' \
		'propset NodesliderClock(V)$delta=2'
	check_age "Dated nodes: mean age with $1" '**....' 1.25 1.75
	check_age "Dated nodes: mean age with $2" '..**..' 1.25 1.75
	check_age "Dated nodes: mean age with $3" '....**' 1.25 1.75
}

check_nodes 'lognormal(1.5,0.5)' 'gamma(1.5,0.8)' 'truncatednormal(0.5,1.4,0.6)'
check_nodes 'offsetexponential(1,1.5)' 'offsetlognormal(1,1.5,0.5)' 'offsetgamma(1,1.5,0.5)'

# These means are not the ones of the priors, since only some birth and death
# rates are likely to give a tree with exactly six taxa.  If r is the relative
# rate of extinction, and s the net rate of speciation, the probability is
# proportional to (1 - u)^2 u^4, where u = (1 - exp(-s)) / (1 - r exp(-s)).
# This gives the means 0.583 and 0.705.

analyse 'Birth-death model' data 200000 \
	'lset nst=1' \
	'prset brlenspr=clock:birthdeath treeagepr=fixed(1)' \
	'prset statefreqpr=fixed(equal) topologypr=fixed(clocktree)' \
	'prset speciationpr=exponential(1) extinctionpr=beta(3,1)' \
	'propset Slider(Net_speciation)$prob=20 Slider(Relative_extinction)$prob=20'
check_mean 'Birth-death model: mean speciation rate' net_speciation 0.43 0.73
check_mean 'Birth-death model: mean extinction rate' relative_extinction 0.64 0.77

# The taxon "c" is a fossil, and should be an ancestor of "a" in 0.393 of the
# trees, and next to it in the rest.

analyse 'Fossilized birth-death model, fixed rates' data 200000 \
	'delete d e f' \
	'lset nst=1' \
	'calibrate c=fixed(0.8)' \
	'constraint group = a c' \
	'prset brlenspr=clock:fossilization treeagepr=fixed(1)' \
	'prset statefreqpr=fixed(equal) topologypr=constraints(group)' \
	'prset nodeagepr=calibrated speciationpr=fixed(1)' \
	'prset extinctionpr=fixed(0.9) fossilizationpr=fixed(0.1)'
check_mean 'Fossilized birth-death model, fixed rates: proportion of ancestors' pr_fossil_ancestor 0.34 0.45

# Without fixed rates, their means should be 0.31, 0.69 and 0.31, for the same
# reason as above.  The fossil should be an ancestor of "a" or "b" in 0.717 of
# the trees.  In 0.193 of them, "a" and "b" should be closest to each other, and
# in 0.403, "a" and the fossil.

analyse 'Fossilized birth-death model' data 400000 \
	'delete d e f' \
	'lset nst=1' \
	'calibrate c=fixed(0.5)' \
	'prset brlenspr=clock:fossilization treeagepr=fixed(1)' \
	'prset statefreqpr=fixed(equal) nodeagepr=calibrated' \
	'prset speciationpr=exponential(1) extinctionpr=beta(3,1)' \
	'prset fossilizationpr=beta(1,3)' \
	'propset Slider(Net_speciation)$prob=50 Slider(Relative_extinction)$prob=50' \
	'propset Slider(Relative_fossilization)$prob=50'
check_mean 'Fossilized birth-death model: mean speciation rate' net_speciation 0.2 0.43
check_mean 'Fossilized birth-death model: mean extinction rate' relative_extinction 0.61 0.77
check_mean 'Fossilized birth-death model: mean fossilization rate' relative_fossilization 0.22 0.4
check_mean 'Fossilized birth-death model: proportion of ancestors' pr_fossil_ancestor 0.66 0.78
check_group 'Fossilized birth-death model: proportion of trees with "a" and "b" together' '**.' 0.193
check_group 'Fossilized birth-death model: proportion of trees with "a" and fossil together' '*.*' 0.403

# The mean age of a coalescent tree with n taxa is 4 N (1 - 1 / n), so it should
# be 3.33 here.

analyse 'Coalescence' data 200000 \
	'lset nst=1' \
	'prset statefreqpr=fixed(equal) brlenspr=clock:coalescence' \
	'prset popsizepr=gamma(4,4)' \
	'propset TreeStretch(V)$prob=20 TreeStretch(V)$lambda=1.3 Multiplier(Popsize)$prob=5'
check_mean 'Coalescence: mean population size' popsize 0.85 1.15
check_mean 'Coalescence: mean age of tree' TH 2.7 4
check_groups 'Coalescence: all orders of branching equally common' 56 0.1333 0.05 0.04 0.0667

# The tree is constrained to fit in a tree of three species.  The number of
# chains is set before the model, since a build with "--enable-debug" doesn't
# accept that it changes afterwards.

analyse 'Species tree' data 100000 \
	'mcmcp nruns=2 nchains=1' \
	'speciespartition species = first: 1-2, second: 3-4, third: 5-6' \
	'set speciespartition=species' \
	'lset nst=1' \
	'prset statefreqpr=fixed(equal) topologypr=speciestree' \
	'prset brlenspr=clock:speciestree popsizepr=gamma(4,40)' \
	'propset Distmatrixmove(Spt)$prob=20 Multiplier(Popsize)$prob=5'
check_mean 'Species tree: mean population size' popsize 0.07 0.13

echo "1..$t"
