#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
xdrfile_dir=${1:?usage: check_xtc.sh /path/to/chemfiles/xdrfile}
build=$(mktemp -d)
trap 'rm -f "$build/xtc_reference" "$build/reference.xtc" "$build/rust.xtc"; rmdir "$build"' EXIT HUP INT TERM

cc -std=c99 -O2 -Wno-incompatible-pointer-types \
    -I"$xdrfile_dir/include" \
    "$root/tests/interop/xtc_reference.c" \
    "$xdrfile_dir/src/xdrfile.c" \
    "$xdrfile_dir/src/xdrfile_xtc.c" \
    -lm -o "$build/xtc_reference"

"$build/xtc_reference" generate "$build/reference.xtc"
cmp "$root/tests/fixtures/run.xtc" "$build/reference.xtc"

cargo run --quiet --manifest-path "$root/Cargo.toml" -p mol-cli -- \
    slice "$root/tests/fixtures/run.xtc" \
    --frames 0:100:10 \
    --xtc-precision 1000 \
    --output "$build/rust.xtc" \
    --json > /dev/null

report=$("$build/xtc_reference" inspect "$build/rust.xtc" 9)
printf '%s\n' "$report"
printf '%s\n' "$report" | grep -q 'selected=9 step=4500 time=9 '
printf '%s\n' "$report" | grep -q 'frames=10 hash=c2dd5796db297df4'
