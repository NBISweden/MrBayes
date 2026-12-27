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

# For a given tree, and given values of all parameters, there is only one
# correct likelihood.  It does not depend on random numbers, or on what
# functions are used for calculating it.  The expected values below have been
# calculated by a separate program, not by MrBayes.

# Usage: check_likelihood description expected data command [command ...]
# Compares the likelihood that an analysis starts with to the expected value.
# The tree is the one in the file "data.tre", and the commands must give fixed
# values to all parameters apart from the branch lengths.
check_likelihood () {
	description=$1
	expected=$2
	data=$3
	shift 3

	mb_commands "execute $data.nex" "execute $data.tre" "$@" \
		'startvals tau=given V=given' \
		'mcmc nruns=2 nchains=1 ngen=10 samplefreq=10 printfreq=10 diagnfreq=10' &&
	awk -v expected="$expected" '
	$1 == "Chain" && $2 == 1 {
		diff = $4 - expected
		if (!(diff > -0.01 && diff < 0.01)) {
			printf "# Likelihood is %s, not %s\n", $4, expected
			failed = 1
		}
		found++
	}
	END { exit failed || !found }' output
	report "$?" "$description: likelihood is $expected"
}

cp "$examples/replicase.nex" . || exit 1

cat >replicase.tre <<'END_TREE'
#NEXUS
begin trees;
	tree given = [&U] (((FR:0.1,MS2:0.1):0.2,GA:0.3):0.5,((SP:0.1,NL95:0.1):0.3,((M11:0.1,MX1:0.1):0.1,QB:0.2):0.3):0.5,PP7:1.0);
end;
END_TREE

cat >restriction.nex <<'END_DATA'
#NEXUS
begin data;
	dimensions ntax=5 nchar=10;
	format datatype=restriction gap=- missing=?;
	matrix
		a 0110100101
		b 0110110101
		c 0111010011
		d 100101-011
		e 1001?11010
	;
end;
END_DATA

cat >standard.nex <<'END_DATA'
#NEXUS
begin data;
	dimensions ntax=5 nchar=10;
	format datatype=standard gap=- missing=?;
	matrix
		a 0110200101
		b 0110210102
		c 0112010013
		d 100121-012
		e 1001?11210
	;
end;
END_DATA

cat >restriction.tre <<'END_TREE'
#NEXUS
begin trees;
	tree given = [&U] ((a:0.1,b:0.2):0.3,c:0.4,(d:0.5,e:0.6):0.7);
end;
END_TREE
cp restriction.tre standard.tre

sed 's/datatype=restriction/datatype=standard/' restriction.nex >binary.nex
cp restriction.tre binary.tre

cp restriction.nex directional.nex
cat >directional.tre <<'END_TREE'
#NEXUS
begin trees;
	tree given = [&R] (((a:0.1,b:0.2):0.3,c:0.4):0.2,(d:0.5,e:0.6):0.7);
end;
END_TREE

check_likelihood 'DNA, Jukes-Cantor model' -5796.3562 replicase \
	'lset nst=1 rates=gamma' \
	'prset statefreqpr=fixed(equal) shapepr=fixed(0.5)'

check_likelihood 'DNA, F81 model' -6039.8654 replicase \
	'lset nst=1 rates=gamma' \
	'prset statefreqpr=fixed(0.1,0.2,0.3,0.4) shapepr=fixed(0.5)'

check_likelihood 'DNA, HKY model' -6024.6565 replicase \
	'lset nst=2 rates=gamma' \
	'prset tratiopr=fixed(4) statefreqpr=fixed(0.1,0.2,0.3,0.4)' \
	'prset shapepr=fixed(0.5)'

check_likelihood 'DNA, GTR model with invariable sites' -6268.0018 replicase \
	'lset nst=6 rates=invgamma' \
	'prset revmatpr=fixed(1,2,3,4,5,6) statefreqpr=fixed(0.1,0.2,0.3,0.4)' \
	'prset shapepr=fixed(0.5) pinvarpr=fixed(0.2)'

check_likelihood 'DNA, covarion model' -6195.5580 replicase \
	'lset nst=2 rates=gamma covarion=yes' \
	'prset tratiopr=fixed(4) statefreqpr=fixed(0.1,0.2,0.3,0.4)' \
	'prset shapepr=fixed(0.5) covswitchpr=fixed(0.5,1.5)'

# The pairs are made up.

check_likelihood 'DNA, doublet model' -126.4327 replicase \
	'pairs 1:20,2:19,3:18,4:17,5:16,6:15,7:14,8:13,9:12,10:11' \
	'exclude 21-.' \
	'lset nucmodel=doublet nst=2' \
	'prset tratiopr=fixed(4) statefreqpr=fixed(equal)'

check_likelihood 'DNA, codon model' -5636.6783 replicase \
	'lset nucmodel=codon nst=2 omegavar=equal' \
	'prset tratiopr=fixed(4) omegapr=fixed(0.3) statefreqpr=fixed(equal)'

check_likelihood 'DNA, codon model with positive selection (Ny98)' -5578.8970 replicase \
	'lset nucmodel=codon nst=2 omegavar=ny98' \
	'prset ny98omega1pr=fixed(0.1) ny98omega3pr=fixed(3)' \
	'prset codoncatfreqs=fixed(0.5,0.3,0.2)' \
	'prset tratiopr=fixed(4) statefreqpr=fixed(equal)'

check_likelihood 'DNA, codon model with three classes (M3)' -5501.0054 replicase \
	'lset nucmodel=codon nst=2 omegavar=m3' \
	'prset m3omegapr=fixed(0.1,0.5,2) codoncatfreqs=fixed(0.5,0.3,0.2)' \
	'prset tratiopr=fixed(4) statefreqpr=fixed(equal)'

check_likelihood 'Protein, WAG model' -2823.8382 replicase \
	'lset nucmodel=protein rates=gamma' \
	'prset aamodelpr=fixed(wag) shapepr=fixed(0.5)'

check_likelihood 'Protein, WAG covarion model' -2883.5259 replicase \
	'lset nucmodel=protein rates=gamma covarion=yes' \
	'prset aamodelpr=fixed(wag) shapepr=fixed(0.5) covswitchpr=fixed(0.5,1.5)'

# Usage: shares n
# Prints n numbers with the sum 1, that are proportional to 1, 2, 3, and so on.
shares () {
	awk -v n="$1" '
	BEGIN {
		for (i = 1; i <= n; i++)
			printf "%s%.9f", (i > 1 ? "," : ""), i / (n * (n + 1) / 2)
	}'
}

check_likelihood 'Protein, GTR model' -3386.3293 replicase \
	'lset nucmodel=protein rates=gamma' \
	"prset aamodelpr=fixed(gtr) aarevmatpr=fixed($(shares 190))" \
	"prset statefreqpr=fixed($(shares 20)) shapepr=fixed(0.5)"

check_likelihood 'Restriction data, variable characters' -27.9556 restriction \
	'lset coding=variable rates=gamma' \
	'prset shapepr=fixed(0.5) statefreqpr=fixed(0.4,0.6)'

check_likelihood 'Restriction data, no characters with only zeros' -32.0756 restriction \
	'lset coding=noabsencesites rates=gamma' \
	'prset shapepr=fixed(0.5) statefreqpr=fixed(0.4,0.6)'

check_likelihood 'Restriction data, informative characters' -15.6096 restriction \
	'lset coding=informative rates=gamma' \
	'prset shapepr=fixed(0.5) statefreqpr=fixed(0.4,0.6)'

# The likelihood is wrong if the Beagle library is used for this model.

check_likelihood 'Restriction data, directional model' -29.6134 directional \
	'set usebeagle=no' \
	'lset coding=noabsencesites rates=gamma statefrmod=directional' \
	'prset shapepr=fixed(0.5)' \
	'startvals pi=(0.4,0.6,0.9,0.1)'

check_likelihood 'Standard data' -46.1076 standard \
	'ctype ordered: 4 5' \
	'lset coding=all rates=gamma' \
	'prset shapepr=fixed(0.5)'

check_likelihood 'Standard data, unequal state frequencies' -29.0973 binary \
	'lset coding=variable rates=gamma nbetacat=5' \
	'prset symdirihyperpr=fixed(1) shapepr=fixed(0.5)'

# With many taxa, the likelihood of a single site is smaller than the smallest
# number that MrBayes can store in single precision, so the likelihoods have to
# be scaled.  Different types of data have their own functions for this.

# Usage: many_taxa datatype states
# Writes a data file for 100 taxa, using the three given states.
many_taxa () {
	awk -v type="$1" -v states="$2" '
	BEGIN {
		printf "#NEXUS\nbegin data;\n\tdimensions ntax=100 nchar=24;\n"
		printf "\tformat datatype=%s;\n\tmatrix\n", type
		for (i = 1; i <= 100; i++) {
			printf "\t\tt%d ", i
			for (j = 1; j <= 24; j++)
				printf "%s", substr(states, i * j % 3 + 1, 1)
			printf "\n"
		}
		printf "\t;\nend;\n"
	}'
}

many_taxa dna ACG >many-dna.nex
many_taxa standard 012 >many-standard.nex

awk '
BEGIN {
	tree = "t1:0.1"
	for (i = 2; i <= 98; i++)
		tree = "(" tree ",t" i ":0.1):0.1"
	printf "#NEXUS\nbegin trees;\n"
	printf "\ttree given = [&U] (%s,t99:0.1,t100:0.1);\nend;\n", tree
}' >many-dna.tre
cp many-dna.tre many-standard.tre

check_likelihood 'DNA, 100 taxa, GTR model' -3578.3266 many-dna \
	'lset nst=6 rates=invgamma' \
	'prset revmatpr=fixed(1,2,3,4,5,6) statefreqpr=fixed(0.1,0.2,0.3,0.4)' \
	'prset shapepr=fixed(0.5) pinvarpr=fixed(0.2)'

check_likelihood 'DNA, 100 taxa, codon model with positive selection (Ny98)' -2996.9270 many-dna \
	'lset nucmodel=codon nst=2 omegavar=ny98' \
	'prset ny98omega1pr=fixed(0.1) ny98omega3pr=fixed(3)' \
	'prset codoncatfreqs=fixed(0.5,0.3,0.2)' \
	'prset tratiopr=fixed(4) statefreqpr=fixed(equal)'

check_likelihood 'Protein, 100 taxa, WAG model' -2011.1077 many-dna \
	'lset nucmodel=protein rates=gamma' \
	'prset aamodelpr=fixed(wag) shapepr=fixed(0.5)'

check_likelihood 'Standard data, 100 taxa' -2275.2165 many-standard \
	'lset coding=all rates=gamma' \
	'prset shapepr=fixed(0.5)'

echo "1..$t"
