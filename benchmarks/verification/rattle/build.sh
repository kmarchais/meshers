#!/usr/bin/env bash
# Reference compiler only. This produces an unverified research binary.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(realpath "${1:?pass the upstream Rattle checkout}")
output=${2:?pass a fresh output directory}
test "$(git -C "$repo" rev-parse HEAD)" = 3237c1496bb7566637d2bacf51c67d8c984d4e56
mkdir "$output"
cd "$output"
ln -s "$repo" source
mkdir input src
cp "$here/src/main.rt" src/
# Only library crates can declare a system call. Use the upstream read
# declaration as a minimal os crate, without the heap and std runtime.
grep -B1 '^pub unsafe fn read(' source/rattle/library/std/src/intrinsics.rt > input/lib.rt
cat > crates <<'EOF'
core source/rattle/library/core/src/lib.rt
os input/lib.rt
validator src/main.rt os
EOF
export ANTT="$repo/rattle/build/cargo/release/antt"
export ANTT_CACHE_DIR="$PWD/antt-cache" WORK="$PWD/work"
export JOBS=5 JOB_MEMORY=3 SOURCE_BYTES=18000 RAYON_NUM_THREADS=6
"$repo/rattle/reference/stage0/stage0.sh" --unproved "$PWD/crates" "$PWD/validator"
if grep -E '(os|validator)::' "$WORK/skipped" "$WORK/uncompiled"; then
    echo "Check the missing I/O or validator definitions above" >&2
    exit 1
fi
sha256sum validator
