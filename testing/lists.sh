#!/bin/sh

# Tests of what is set by lists of numbers.  There are two kinds.  Lists such as
# (1-3,5,7-8) choose partitions and constraints, see issue 55.  Lists such as
# "1-3 5 myset" choose characters and taxa.  No analyses are run.

. "$(dirname "$0")/functions.sh"

# Each character is a partition.  Each constraint is for the first two or more
# taxa, so all of them can be used together.
cat >data.nex <<'END_DATA' || exit 1
#NEXUS
begin data;
	dimensions ntax=11 nchar=8;
	format datatype=dna;
	matrix
		a ACGTACGT
		b ACGTACGA
		c ACGAACGA
		d TCGAACGA
		e TCGAACCA
		f TCGATCCA
		g TCGATCCG
		h TGGATCCG
		i TGCATCCG
		j TGCATACG
		k TGCATATG
	;
end;
begin trees;
	tree one = (a,b,(c,(d,(e,(f,(g,(h,(i,(j,k)))))))));
	tree two = (k,j,(i,(h,(g,(f,(e,(d,(c,(b,a)))))))));
end;
begin mrbayes;
	partition each = 8: 1, 2, 3, 4, 5, 6, 7, 8;
	set partition=each;
	lset rates=gamma;
	constraint c1 = 1-2;
	constraint c2 = 1-3;
	constraint c3 = 1-4;
	constraint c4 = 1-5;
	constraint c5 = 1-6;
	constraint c6 = 1-7;
	constraint c7 = 1-8;
	constraint c8 = 1-9;
end;
END_DATA

# The following functions print what was set according to the output, one number
# or name per line.

# Usage: partitions text
# Gets the partitions from lines like "<text> ... for partition 1".
partitions () {
	sed -n "s/^ *$1.* for partition \([0-9]*\).*/\1/p" output
}

# Usage: linked
# Gets the partitions having the same "Shape" parameter as another partition.
# The output of "showmodel" has a line with the number of the parameter used by
# each partition.
linked () {
	awk '
	$1 == "Shape" && NF == 9 {
		for (i = 2; i <= NF; i++)
			count[$i]++
		for (i = 2; i <= NF; i++)
			if (count[$i] > 1)
				print i - 1
	}' output
}

# Usage: unlinked
# Gets the partitions having a "Shape" parameter of their own.
unlinked () {
	awk '
	$1 == "Shape" && NF == 9 {
		for (i = 2; i <= NF; i++)
			count[$i]++
		for (i = 2; i <= NF; i++)
			if (count[$i] == 1)
				print i - 1
	}' output
}

# Usage: constraints
# Gets the numbers of the constraints from the output of "showmodel".
constraints () {
	sed -n 's/.*-- Hard constraint "c\([0-9]*\)".*/\1/p' output
}

# Usage: user_tree
# Gets the name of the fixed tree from the output of "showmodel".
user_tree () {
	sed -n "s/.*fixed to the topology of user tree '\(.*\)'.*/\1/p" output
}

# Usage: check commands wanted function [argument]
# Runs the commands.  The test succeeds if the function then prints what is
# wanted.
check () {
	description=$1
	wanted=$2
	shift 2

	if mb_commands 'execute data.nex' "$description" 'showmodel'; then
		found=$(echo $("$@"))
	else
		found='an error'
	fi
	printf '# Wanted: %s\n# Found:  %s\n' "$wanted" "$found"

	[ "$found" = "$wanted" ]
	report "$?" "$description"
}

# Usage: refuse command message
# Runs the command.  The test succeeds if it is refused with the message.
refuse () {
	! mb_commands 'execute data.nex' "$1" && grep -q -F -e "$2" output
	report "$?" "$1 is refused"
}

# Usage: check_lists before after function [argument]
# Runs a command with several lists.  The list is put between the first two
# strings.
check_lists () {
	before=$1
	after=$2
	shift 2

	check "$before(1,3-5,7)$after" '1 3 4 5 7' "$@"
	check "$before(1-2,4-5,7-8)$after" '1 2 4 5 7 8' "$@"
	check "$before(7-8,3-5,4-6)$after" '3 4 5 6 7 8' "$@"

	refuse "$before(5-3)$after" 'The range 5-3 is not in increasing order'
}

check_lists 'lset applyto=' ' nst=6' partitions 'Setting Nst'
check_lists 'prset applyto=' ' statefreqpr=fixed(equal)' \
	partitions 'Setting Statefreqpr'
check_lists 'report applyto=' ' ancstates=yes' \
	partitions 'Reporting ancestral states'
check_lists 'unlink shape=' '' unlinked
check_lists 'unlink shape=(all); link shape=' '' linked
check_lists 'prset topologypr=constraints' '' constraints

all='1 2 3 4 5 6 7 8'
check 'lset applyto=(all) nst=6' "$all" partitions 'Setting Nst'
check 'prset applyto=(all) statefreqpr=fixed(equal)' "$all" \
	partitions 'Setting Statefreqpr'
check 'report applyto=(all) ancstates=yes' "$all" \
	partitions 'Reporting ancestral states'
check 'unlink shape=(all)' "$all" unlinked
check 'unlink shape=(all); link shape=(all)' "$all" linked

# One list must not change how the next one is read.

check 'lset applyto=(1-2,4) nst=6; lset applyto=(1-3) rates=equal' '1 2 3' \
	partitions 'Setting Rates to Equal'
check 'link shape=(1-2,4); prset applyto=(1-3) statefreqpr=fixed(equal)' \
	'1 2 3' partitions 'Setting Statefreqpr'

# Constraints may also be given by name.  Trees are given in the same way.

check 'prset topologypr=constraints(c1,3-5,c7,8)' '1 3 4 5 7 8' constraints
check 'prset topologypr=constraints(1-2,c4,6-8)' '1 2 4 6 7 8' constraints
check 'prset topologypr=fixed(two)' 'two' user_tree
check 'prset topologypr=fixed(2)' 'two' user_tree

# A period is the last number.

check 'lset applyto=(1,6-.) nst=6' '1 6 7 8' partitions 'Setting Nst'
check 'lset applyto=(.,2) nst=6' '2 8' partitions 'Setting Nst'
check 'prset topologypr=constraints(6-.)' '6 7 8' constraints

# Other mistakes.

refuse 'lset applyto=(0) nst=6' 'Number 0 is out of range'
refuse 'lset applyto=(1,3-9) nst=6' 'Number 9 is out of range'
refuse 'lset applyto=(1-3-5) nst=6' "Instead found '-'"
refuse 'lset applyto=(1.5) nst=6' 'Number 1.5 is out of range'
refuse 'lset applyto=(1-8\3) nst=6' "Instead found '\'"
# This is 3 if only the lowest 32 bits are used.
refuse 'lset applyto=(4294967299) nst=6' 'Number 4294967299 is out of range'
refuse 'prset topologypr=constraints(0)' 'Number 0 is out of range'
refuse 'prset topologypr=constraints(9)' 'Number 9 is out of range'
refuse 'prset topologypr=constraints(1-3-5)' "Instead found '-'"

# The other kind of list, with numbers and names of characters or taxa.

cat >sets.nex <<'END_DATA' || exit 1
#NEXUS
begin data;
	dimensions ntax=10 nchar=10;
	format datatype=standard;
	matrix
		t1  0000000001
		t2  0000000011
		t3  0000000111
		t4  0000001111
		t5  0000011111
		t6  0000111111
		t7  0001111110
		t8  0011111100
		t9  0111111000
		t10 1111110000
	;
end;
begin mrbayes;
	charset five = 5;
	charset last = 8 9 10;
	taxset five = 5;
	taxset last = 8 9 10;
end;
END_DATA

# Usage: numbers text
# Gets the numbers of the characters or taxa from the lines with the text in the
# output of "charstat" or "taxastat".
numbers () {
	sed -n "/$1/s/^[ >-]* \([0-9][0-9]*\) .*--.*/\1/p" output
}

# Usage: check_sets cases text command show
# Each line of "cases" has a list, "=", and the numbers that are wanted.  The
# command is run with each list at its end.  The numbers with the text in the
# output of the commands in "show" are then compared to the wanted ones.
check_sets () {
	cases=$1
	text=$2
	command=$3
	show=$4

	# Use all lists in one run, since it takes time to start MrBayes with MPI.
	set --
	while IFS== read -r list wanted; do
		set -- "$@" 'execute sets.nex' "$command $list; $show"
	done <<END_CASES
$cases
END_CASES
	mb_commands "$@"
	mv output all_output

	n=0
	while IFS== read -r list wanted; do
		n=$(( n + 1 ))
		awk -v n="$n" '
		/Executing file "sets.nex"/ { i++ }
		i == n' all_output >output
		found=$(echo $(numbers "$text"))
		printf '# Wanted: %s\n# Found:  %s\n' "$wanted" "$found"

		[ "$found" = "$wanted" ]
		report "$?" "$command $list"
	done <<END_CASES
$cases
END_CASES
}

# All lists have the numbers 8, 9 and 10.  This makes it possible to use the
# same lists for "include" and "restore", since some characters and at least
# three taxa must be left before these are used.
without_steps='1 3-5 8 9 .=1 3 4 5 8 9 10
2 8-.=2 8 9 10
five 1-3 8-.=1 2 3 5 8 9 10
last five 1=1 5 8 9 10
1-3 five last=1 2 3 5 8 9 10
1 3 five 7 last=1 3 5 7 8 9 10'

with_steps="$without_steps
1-7\3 8 9 .=1 4 7 8 9 10
five 2-.\4 8-9=2 5 6 8 9 10
1-7\3 last=1 4 7 8 9 10"

with_all='1-3 all=1 2 3 4 5 6 7 8 9 10'
taxon='1-2 t5 7-.=1 2 5 7 8 9 10'

check_sets "$with_steps" ' Excluded ' 'exclude' 'charstat'
check_sets "$with_steps
$with_all" ' Included ' 'exclude 1-7; include' 'charstat'
check_sets "$with_steps" ' Excluded ' 'charset x =' 'exclude x; charstat'
check_sets "$with_steps
$with_all" ' Ord ' 'ctype ordered:' 'charstat'

check_sets "$without_steps
$taxon" ' Deleted ' 'delete' 'taxastat'
check_sets "$without_steps
$taxon
$with_all" ' Included ' 'delete 1-7; restore' 'taxastat'
check_sets "$with_steps
$taxon" ' Deleted ' 'taxset x =' 'delete x; taxastat'
check_sets "$with_steps
$taxon" ' \* *$' 'constraint x =' 'taxastat'
check_sets 't5 1-2=1 2 5
1-2 t5=1 2 5' ' \* *$' 'constraint x exp(-1.5) =' 'taxastat'
check_sets 't5 1-3\2: last=1 3 5
1-3\2 t5: last=1 3 5' ' + *$' 'constraint x partial =' 'taxastat'
check_sets 't10 3-7\2=3 5 7 10
3-7\2 t10=3 5 7 10' ' - *$' 'constraint x partial = 1 2:' 'taxastat'

# Only the numbers in the first division are checked.  The commands fail if a
# character or a taxon isn't in any division.

check_sets 'five 1-3, last 4 6-7=1 2 3 5
1-3 five, 4 6-7 last=1 2 3 5' ' 1 *$' \
	'partition x = 2:' 'set partition=x; charstat'
check_sets '1-.\3, 2-.\3, 3-.\3=1 4 7 10' ' 1 *$' \
	'partition x = 3:' 'set partition=x; charstat'

for list in 't5 1-7\3, B: 2-3 6 8-.' '1-7\3 t5, B: 2-3 6 t8 9-.'; do
	mb_commands 'execute sets.nex' "speciespartition x = A: $list"
	report "$?" "speciespartition x = A: $list is accepted"
done

sed 's/standard/mixed(Restriction:1-7\\3 3,Standard:2 5-6 8-.)/' sets.nex \
	>mixed.nex
mb_commands 'execute mixed.nex' 'charstat'
[ "$(echo $(numbers Rest))" = '1 3 4 7' ]
report "$?" 'format datatype=mixed(Restriction:1-7\3 3,Standard:2 5-6 8-.)'

# Mistakes.

refuse 'exclude 1-3 2' '2 defined more than once'
refuse 'delete 1-3 2' '2 defined more than once'

refuse 'exclude 0' 'Number 0 is out of range'
refuse 'exclude 1-9' 'Number 9 is out of range'
refuse 'exclude 1.5' 'Number 1.5 is out of range'
refuse 'exclude 5-3' 'The range 5-3 is not in increasing order'
refuse 'exclude 1-3-5' "Instead found '-'"
refuse 'exclude 1-8\3\2' "Instead found '\'"
refuse 'exclude 1-8\1' 'Number 1 is out of range'
refuse 'delete 5-3' 'The range 5-3 is not in increasing order'
refuse 'delete 1-8\3' "Instead found '\'"
refuse 'partition x = 2: 1-3 5, 4-.' '5 defined more than once'

echo "1..$t"
