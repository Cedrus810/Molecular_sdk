#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")/../.." && pwd)
build=$(mktemp -d)
trap 'rm -f "$build"/*; rmdir "$build"' EXIT HUP INT TERM

tools="cargo cargo-fmt rustc rustdoc rustfmt cargo-clippy clippy-driver rustup cc ld ld.lld lld ar as ranlib nm objdump strip pkg-config git sh uname hostname sed awk grep cat mkdir rm cp mv ln chmod dirname basename readlink sort head tail wc tr cut xargs find ls touch date sleep tar gzip sha256sum file ldd cmake make perl gcc clang x86_64-linux-gnu-gcc x86_64-linux-gnu-ld x86_64-linux-gnu-as"

for tool in $tools; do
    path=$(command -v "$tool" 2>/dev/null || true)
    if [ -n "$path" ]; then
        ln -s "$path" "$build/$tool"
    fi
done

PATH="$build" /bin/sh -c '
    set -eu
    if command -v python3 >/dev/null 2>&1 || command -v python >/dev/null 2>&1; then
        echo "python unexpectedly present in restricted PATH" >&2
        exit 1
    fi
    cd "$1"
    cargo fmt --all -- --check
    cargo build --workspace --offline
    cargo test --workspace --offline
    cargo clippy --workspace --all-targets --offline -- -D warnings
    cargo xtask verify-fixtures
    cargo xtask validate-engines --output target/engine-validation.json
' sh "$root"
