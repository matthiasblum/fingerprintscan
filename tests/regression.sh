#!/bin/sh

set -eu

binary=$1
database=$2
refdir=$(dirname $0)
outdir=$(mktemp -d)

"$binary" "$database" "$refdir/test.faa" \
    -e 0.0001 -d 10 -E 257043 84355444 -fj -o 15 \
    > "$outdir/observed.out" 2> "$outdir/observed.err"

diff "$refdir/expected.out" "$outdir/observed.out"
diff "$refdir/expected.err" "$outdir/observed.err"
rm -rf "$outdir"
echo "OK"