#!/usr/bin/env bash
# Linux. Use a trusted checkout and a scratch filesystem that can load shared libraries.
set -euo pipefail
umask 077
unset CDPATH
fail() { printf '%s\n' "$*" >&2; exit 1; }
usage() { printf 'Usage: bash verify.sh PATH_TO_NPZ [WORKERS]\n       bash verify.sh --integrity\n'; }
case ${1:-} in
  -h|--help) usage; exit 0 ;;
  --integrity) [[ $# == 1 ]] || { usage >&2; exit 2; } ;;
  *)
    [[ $# == 1 || $# == 2 ]] || { usage >&2; exit 2; }
    workers=${2:-4}
    [[ $workers =~ ^[1-9][0-9]{0,5}$ ]] || fail 'WORKERS must be a positive integer.'
    if [[ -n ${RESEARCH_CPU_BUDGET:-} ]]; then
      [[ $RESEARCH_CPU_BUDGET =~ ^[1-9][0-9]{0,5}$ && $workers -le $RESEARCH_CPU_BUDGET ]] ||
        fail 'Choose a worker count within RESEARCH_CPU_BUDGET.'
    fi
    export RESEARCH_CPU_BUDGET="$workers"
    [[ -z ${PYTHONOPTIMIZE:-} || $PYTHONOPTIMIZE == 0 ]] || fail 'Unset PYTHONOPTIMIZE. Verification requires assertions.'
    [[ -f $1 && -r $1 ]] || fail "Unreadable witness: $1"
    cert=$(realpath -e -- "$1")
    tmp=$(realpath -e -- "${TMPDIR:-/tmp}")
    ;;
esac
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
cd "$root"
sha256sum --check --strict --quiet SHA256SUMS
echo 'Distribution checksums match.'
if [[ $1 == --integrity ]]; then
  echo 'Integrity only. No witness or mathematical checks were performed.'
  exit 0
fi
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME PYTHONSTARTUP
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -c 'import sys
if not __debug__ or sys.version_info < (3,10):
    sys.exit("Use Python 3.10 or later with assertions enabled.")
import numpy, scipy.linalg, flint'
printf '#include <cassert>\n#ifdef NDEBUG\n#error Verification requires C++ assertions\n#endif\n' |
  g++ -std=c++17 -Wall -O3 -fPIC -shared -E -x c++ - >/dev/null
work=$(mktemp -d -- "$tmp/mr-verify.XXXXXXXXXX")
echo "Private replay directory: $work"
export TMPDIR="$work"
if ! bash "$root/prove4.sh" "$cert" "$work/run" "$workers" 2>&1 | tee "$work/verify.log"; then
  fail "Verification failed. See $work/verify.log"
fi
expected='Verified H_N^2 >= D_{>=35} + 11399947481/1000000000000 H_N'
grep -Fxq -- "$expected" "$work/verify.log" || fail 'Expected verification message missing.'
for f in signed.res signed.json late.json; do
  [[ -s "$work/run/out/$f" ]] || fail "Missing receipt: $f"
done
echo "Verified. Receipts: $work/run/out/{signed.res,signed.json,late.json}"
