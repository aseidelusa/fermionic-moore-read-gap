#!/usr/bin/env bash
# Reproduce the v0.2 certificate. Use trusted source and a private scratch directory.
set -euo pipefail
umask 077
unset CDPATH PYTHONPATH PYTHONHOME PYTHONSTARTUP
fail() { printf '%s\n' "$*" >&2; exit 1; }
usage() {
    cat <<'USAGE'
Usage: bash verify.sh PATH_TO_CALM17H.NPZ [WORKERS]
       bash verify.sh --integrity
       bash verify.sh --angular [WORKERS]
       bash verify.sh --small [WORKERS]
The first command runs the complete planar and spherical checks. Default: 3 workers.
USAGE
}
case ${1:-} in
    -h|--help) usage; exit 0 ;;
    --integrity) [[ $# == 1 ]] || { usage; exit 2; }; mode=integrity ;;
    --angular|--small) [[ $# -le 2 ]] || { usage; exit 2; }; mode=${1#--} ;;
    -*|'') usage; exit 2 ;;
    *) [[ $# -le 2 ]] || { usage; exit 2; }; mode=full
       [[ -f $1 && -r $1 ]] || fail "Unreadable witness: $1"
       witness=$(realpath -e -- "$1") ;;
esac
workers=${2:-3}
[[ $workers =~ ^[1-9][0-9]{0,3}$ ]] || fail 'Use a positive integer worker count (1 to 9999).'
if [[ $mode != integrity && -n ${RESEARCH_CPU_BUDGET:-} ]]; then
    [[ $RESEARCH_CPU_BUDGET =~ ^[1-9][0-9]*$ && $workers -le $RESEARCH_CPU_BUDGET ]] ||
        fail 'Choose a worker count within RESEARCH_CPU_BUDGET.'
fi
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
if [[ $mode != integrity ]]; then
    scratch=$(realpath -e -- "${TMPDIR:-/tmp}")
fi
cd "$root"
sha256sum --check --strict --quiet SHA256SUMS
echo 'v0.2 distribution checksums match.'
if [[ $mode == integrity ]]; then
    echo 'Integrity only. No external witness or mathematical checks performed.'
    exit 0
fi
[[ -z ${PYTHONOPTIMIZE:-} || $PYTHONOPTIMIZE == 0 ]] || fail 'Unset PYTHONOPTIMIZE. Assertions are required.'
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 RESEARCH_CPU_BUDGET="$workers"
python -c 'import sys
if not __debug__ or sys.version_info < (3, 11):
    sys.exit("Use CPython 3.11 or later with assertions enabled. Tested on 3.12.")'
if [[ $mode == full ]]; then
    [[ $(stat -c %s -- "$witness") == 651025906 ]] || fail 'Unexpected witness size.'
    digest=$(sha256sum < "$witness")
    [[ ${digest%% *} == 7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca ]] ||
        fail 'Witness SHA-256 mismatch.'
    echo 'Original calm17h.npz size and SHA-256 verified.'
    python -c 'import numpy, scipy.linalg, flint'
    printf '#include <cassert>\n#ifdef NDEBUG\n#error C++ assertions required\n#endif\n' |
        g++ -std=c++17 -Wall -O3 -fPIC -shared -E -x c++ - >/dev/null
fi
work=$(mktemp -d -- "$scratch/mr-v02.XXXXXXXXXX")
export TMPDIR="$work"
echo "Replay directory: $work"
run_logged() {
    local name=$1
    shift
    "$@" 2>&1 | tee "$work/$name.log"
}
angular() {
    run_logged price python -Bu planar/checkjoint.py planar planar/witness.json "$workers"
    run_logged second python -Bu planar/independent.py planar planar/witness.json "$workers"
    run_logged duality python -Bu planar/duality.py
    run_logged crossprice python -Bu planar/crossprice.py
    run_logged ablation python -Bu planar/ablation.py
    grep -Fxq 'Matrices 70 positive pivots 1191' "$work/price.log"
    grep -Fxq 'checked 70 sectors 1191 pivots per certificate' "$work/second.log"
    grep -Fxq 'Polished gap in trillionths 21973974496' "$work/duality.log"
}
small_flux() {
    run_logged third python -Bu sphere/small/small_flux.py --max-L 17 --jobs "$workers" --denominator 3
    run_logged small_flux python -Bu sphere/small/small_flux.py --max-L 17 --jobs "$workers" --denominator 50
    run_logged charpoly python -Bu sphere/small/charpoly.py 12 50
    for check in third small_flux charpoly; do
        cmp "sphere/small/$check.log" "$work/$check.log"
    done
    echo 'Both flux 2-17 congruence checks and the flux 2-12 characteristic polynomial test match.'
}
if [[ $mode == angular ]]; then
    angular
    echo 'Partial replay only. The laboratory inequality and sphere checks are separate.'
    exit 0
fi
if [[ $mode == small ]]; then
    small_flux
    echo 'Partial replay only. This checks the small spherical sectors.'
    exit 0
fi
run_logged cores bash planar/rebuild.sh "$root/v0.1" "$work" "$workers"
run_logged head python -Bu planar/head.py "$root/v0.1" "$witness" "$work" "$workers"
angular
run_logged finish python -Bu planar/finish.py "$work"
cmp planar/receipt/finish.log "$work/finish.log"
run_logged inputs python -Bu sphere/inputs.py planar "$work"
small_flux
run_logged arithmetic python -Bu sphere/arithmetic.py
cmp sphere/receipt/arithmetic.log "$work/arithmetic.log"
echo 'v0.2 finite checks passed. See the two proof notes for the analytical implications.'
echo "Verification logs: $work"
