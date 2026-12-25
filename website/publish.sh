#!/bin/sh

# Generates the web site and pushes it to the gh-pages branch, from where
# GitHub publishes it.  Everything on the branch is replaced.
#
# Usage:
#
#	website/publish.sh [remote]
#
# The remote is "origin", unless another one is given.

error () {
	printf '%s\n' "$1" >&2
	exit 1
}

remote=${1:-origin}

cd "$(dirname "$0")" || exit 1

status=$(git status --porcelain .) || exit 1
[ -z "$status" ] || error 'Commit the changes in the website directory first'

make clean || exit 1
make || error 'Could not generate the web site'

git fetch "$remote" gh-pages || exit 1

# Usage: cleanup
# Removes the temporary working tree.
cleanup () {
	git worktree remove --force "$tmpdir/gh-pages" 2>/dev/null
	rm -rf "$tmpdir"
}

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/publish.XXXXXXXX") || exit 1
trap cleanup EXIT
trap 'exit 1' HUP INT TERM

git worktree add --detach "$tmpdir/gh-pages" FETCH_HEAD || exit 1

# Usage: pages git-command [argument ...]
# Runs git in the working tree of the gh-pages branch.
pages () {
	git -C "$tmpdir/gh-pages" "$@"
}

pages rm -r -q . || exit 1
mkdir -p "$tmpdir/gh-pages" || exit 1
cp -R build/. "$tmpdir/gh-pages" || exit 1

cat >"$tmpdir/gh-pages/README" <<'END' || exit 1
These files are generated.  Do not edit them here.

The source is in the directory "website" on the "develop" branch.
END

pages add -A -f || exit 1

if pages diff --cached --quiet; then
	echo 'The web site is up to date'
	exit 0
fi

pages commit -q -m "Update web site from $(git rev-parse --short HEAD)" || exit 1
pages show --stat --format='%n%s%n' HEAD

printf 'Push this to gh-pages on "%s"? (yes/no) ' "$remote"
read -r answer
[ "$answer" = yes ] || error 'Nothing was pushed'

pages push "$remote" HEAD:refs/heads/gh-pages
