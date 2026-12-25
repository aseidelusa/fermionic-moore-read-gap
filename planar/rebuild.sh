#!/usr/bin/env bash
set -euo pipefail
umask 077
repo=$(realpath -e -- "$1")
work=$(realpath -e -- "$2")
here=$(cd "$(dirname "$0")" && pwd -P)
echo "90be55f7bb979ae15702a798bab1eb570ac3b1bbb42903e14595df6765151abe  $repo/SHA256SUMS" | sha256sum --check --strict
bash "$repo/verify.sh" --integrity
g++ -std=c++17 -Wall -O3 -fPIC -shared "$repo/shadow4.cpp" -lgmpxx -lgmp -o "$work/shadow4.so"
python -Bu "$here/cores.py" "$repo" "$work" "$3"
