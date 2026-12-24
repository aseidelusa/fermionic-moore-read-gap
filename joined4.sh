#!/bin/bash
# Direct signed head on a fresh independent construction.
# Arguments certificate path, signed payment, rational reference, fresh directory, workers.
set -euo pipefail
umask 077
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE PYTHONSTARTUP
here=$(cd "$(dirname "$0")" && pwd -P)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
test -r "$1" && test -r "$2" && test "$5" -ge 1 && test "$5" -le "$RESEARCH_CPU_BUDGET" || exit 1
cert=$(realpath "$1")
file=$(realpath "$2")
dest=$(realpath -m "$4")
pay=$(realpath "$here")
mkdir -m700 "$dest" "$dest/out" "$dest/tmp"
cd "$dest"
export TMPDIR="$dest/tmp" XDG_CACHE_HOME="$dest/tmp"
date
g++ -std=c++17 -Wall -O3 -fPIC -shared "$here/shadow4.cpp" -lgmpxx -lgmp -o "$dest/shadow4.so"
python -u "$here/joined4.py" "$cert" "$file" "$3" "$dest" "$pay" "$5"
date
