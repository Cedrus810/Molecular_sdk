#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
build=$(mktemp -d)
trap 'rm -f "$build/h5md_reference" "$build/reference.h5" "$build/rust.h5"; rmdir "$build"' EXIT HUP INT TERM

h5cc -Wall -Wextra -O2 -o "$build/h5md_reference" \
    "$root/tests/interop/h5md_domain_reference.c"

"$build/h5md_reference" generate "$build/reference.h5"
reference=$("$build/h5md_reference" inspect "$build/reference.h5" 3)
fixture=$("$build/h5md_reference" inspect "$root/tests/fixtures/external.h5" 3)
printf '%s\n' "$reference"
printf '%s\n' "$fixture"
printf '%s\n' "$reference" | grep -q 'frames=4 natoms=2 hash=4cec8b81b0c51064'
printf '%s\n' "$fixture" | grep -q 'frames=4 natoms=2 hash=4cec8b81b0c51064'

cargo run --quiet --manifest-path "$root/Cargo.toml" -p mol-cli -- \
    slice "$root/tests/fixtures/run.xtc" \
    --frames 0:100:10 \
    --output "$build/rust.h5" \
    --json > /dev/null

report=$("$build/h5md_reference" inspect "$build/rust.h5" 9)
printf '%s\n' "$report"
printf '%s\n' "$report" | grep -q 'selected=9 step=4500 time=9 '
printf '%s\n' "$report" | grep -q 'frames=10 natoms=12 hash=4376b21fdeb38f2c'
