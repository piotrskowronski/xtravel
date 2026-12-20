#!/bin/bash
# Build the Fortran TRAVEL reference from a given commit of the travel git repo,
# out of tree, and record provenance.  Usage: build_travel.sh [commit] [travel_repo]
set -euo pipefail
COMMIT=${1:-HEAD}
REPO=${2:-$HOME/cern/travel}
HERE=$(cd "$(dirname "$0")" && pwd)
HASH=$(git -C "$REPO" rev-parse --short "$COMMIT")
# Optional: PATCHES="file1.patch file2.patch" applies patches on top; build dir gets a suffix
SUFFIX=${SUFFIX:-}
OUT="$HERE/build/$HASH$SUFFIX"
rm -rf "$OUT"; mkdir -p "$OUT"
git -C "$REPO" archive "$HASH" src | tar -x -C "$OUT"
for P in ${PATCHES:-}; do patch -d "$OUT" -p1 < "$P" > /dev/null; done
cd "$OUT/src"
rm -f ./*.o ./*.mod travel          # never reuse objects committed to the repo
make travel > "$OUT/build.log" 2>&1 || { tail -30 "$OUT/build.log"; exit 1; }
{
  echo "commit:   $(git -C "$REPO" rev-parse "$HASH")"
  echo "subject:  $(git -C "$REPO" log -1 --format=%s "$HASH")"
  echo "built:    $(date -Iseconds)"
  echo "compiler: $(gfortran --version | head -1)"
  echo "flags:    $(grep '^defaultopts=' Makefile | cut -d= -f2-)"
  echo "patches:  ${PATCHES:-none}"
  echo "host:     $(uname -srm)"
  echo "sha256:   $(sha256sum travel | cut -d' ' -f1)"
} > "$OUT/build_info.txt"
cat "$OUT/build_info.txt"
