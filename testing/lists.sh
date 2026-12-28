#!/bin/sh

# Tests of what is set by lists of numbers, such as (1-3,5,7-8), when choosing
# partitions and constraints.  See issue 55.  No analyses are run.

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

echo "1..$t"
