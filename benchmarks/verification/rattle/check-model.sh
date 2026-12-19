#!/usr/bin/env bash
# Check the standalone mathematical model, including a rejected mutation.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(realpath "${1:?pass the upstream Rattle checkout}")
export ANTT_CACHE_DIR
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
cd "$out"
ANTT_CACHE_DIR=$out/cache
ln -s "$repo/antt/lib" std
printf '%s\n' '{"name":"Meshers","mounts":{"std":"std"}}' > antt-project.json
mkdir src
cp "$here/model/src/Lib.antt" src/
checker=$repo/rattle/build/cargo/release/antt
"$checker" check --no-cache src
sed -i 's/not (s \&\& t) \&\& beq/true \&\& beq/' src/Lib.antt
if "$checker" check --no-cache src > negative.log 2>&1; then
    echo "AnTT accepted a rule allowing two skin faces" >&2
    exit 1
fi
grep 'TypeMismatch: in `pair-correct`' negative.log
