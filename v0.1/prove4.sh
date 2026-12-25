#!/bin/bash
# Complete standalone signed proof. Supply the external certificate, a
# non-existing directory on local scratch and the allocated worker count.
set -euo pipefail
umask 077
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE PYTHONSTARTUP
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
test "$#" -eq 3 && test "$3" -ge 1 && test "$3" -le "$RESEARCH_CPU_BUDGET" || exit 1
cert=$(realpath "$1")
dst=$(realpath -m "$2")
test ! -e "$dst"
n=$3
here=$(cd "$(dirname "$0")" && pwd -P)
cd "$here"
ledger=$PWD/ledger13.json
pay=$PWD
check_file() {
    read -r digest _ < <(sha256sum "$2")
    test "$digest" = "$1"
    printf '%s  %s\n' "$digest" "$2"
}
check_file 7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca "$cert"
check_file 5cd9dac27167afb45921f0c0d43871a028da0f33c362bf7f01e306b0af6cae2d "$ledger"
check_file e3c94056c3edda2cea0f728a0ed58b35a990a0d2d43003943466f9f533bcbd5a "$pay/pay_37_50_fg.json"
check_file 301c09e84e831d2b0be7ec4b26a2f550eefede6898539d5099b4686228a514ab "$pay/t53.json"
test "$(stat -c %s "$cert")" = 651025906
g=17733/1000000
bash "$here/joined4.sh" "$cert" "$ledger" "$g" "$dst" "$n"
export TMPDIR="$dst/tmp" XDG_CACHE_HOME="$dst/tmp"
cd "$dst"
python -u "$here/late4.py" "$pay" "$ledger" "$g" "$n" "$dst/out/late.json"
python -u - <<'PY'
from fractions import Fraction as Q
import hashlib,json,pathlib
if not __debug__:raise RuntimeError('enable assertions')
p=pathlib.Path('out')
a,b=[json.loads((p/file).read_text()) for file in ['signed.json','late.json']]
assert a['certificate']=='7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca'
assert a['ledger']==b['ledger']=='5cd9dac27167afb45921f0c0d43871a028da0f33c362bf7f01e306b0af6cae2d'
assert a['receipt']==hashlib.sha256((p/'signed.res').read_bytes()).hexdigest()
assert (a['K'],a['J'],a['labels'],a['nonempty'])==(17,35,936,771)
assert Q(a['gamma'])==Q(b['head'])==Q('0.017733')
assert Q(a['charge'])==Q(b['previous'])==Q('0.006648319946')
assert Q(a['coefficient'])==Q(a['gamma'])-Q(a['charge'])==Q('0.011084680054')
assert Q(b['charge'])==Q('0.006333052519')
c=Q(b['net'])
assert c==Q(b['head'])-Q(b['charge'])==Q('0.011399947481')>Q(1,100)
print('Verified H_N^2 >= D_{>=35} +',c,'H_N')
PY
date
