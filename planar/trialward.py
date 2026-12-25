"""Fixed-data tests on the signed laboratory. Run after rebuilding RC1 cores.

python -B trialward.py RC1_ROOT ORIGINAL_NPZ WORK

For each test we remove just one part of this specific witness. A negative
direction rules out this deletion with all other coefficients held fixed.
It does not rule out reoptimization or give an upper bound on the gap.

Let B be the exact unrounded principal block in RC1 divided coordinates,
after the diagonal powers of two and scaling by 2**78. Ward coefficients
are defined by truncation at 108 bits. Mixed coefficients are dyadic there.
Each scaled entry before its last floor has error below one unit, because
there are at most five floors per lifted term and 30 guard bits. The final
floor costs less than one unit more. The symmetric matrix A returned by
shadow4.assemble subtracts another 3*r from the diagonal. The row sum bound
therefore gives A <= B <= A + 6*r*I. Here <= denotes the Loewner order.
"""
import os
import sys
sys.dont_write_bytecode = True
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
             'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[name] = '1'

from fractions import Fraction
from hashlib import file_digest
from math import comb
from pathlib import Path
import json
import numpy as np

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')
if len(sys.argv) != 4:
    raise SystemExit('Usage: python -B trialward.py RC1_ROOT ORIGINAL_NPZ WORK')
repo, original, work = (Path(x).resolve() for x in sys.argv[1:])
here = Path(__file__).resolve().parent
if not (here/'input.json').is_file():
    here = here/'pack'
sys.path[:0] = [str(here), str(repo)]
import offdiag
import joined4 as rc
sh = rc.sh


def digest(path):
    with path.open('rb') as src:
        return file_digest(src, 'sha256').hexdigest()


def read_changes():
    """Preserve the order of additions specified in head.py."""
    with np.load(here/'updates.npz', allow_pickle=False) as f:
        assert set(f.files) == {'shapes','left','right'}
        shapes, left, right = f['shapes'], f['left'], f['right']
    assert shapes.ndim == 2 and shapes.shape[1] == 4 and shapes.dtype == np.int64
    for arr in (left, right):
        assert arr.dtype == np.float64 and arr.ndim == 1 and np.isfinite(arr).all()
    i = j = 0
    changes = {}
    for m, e, r, c in shapes.tolist():
        assert min(r, c) > 0
        changes.setdefault((m, e), []).append((left[i:i+r], right[j:j+c]))
        i += r
        j += c
    assert (i,j) == (len(left),len(right))
    return changes


def multipliers(source, label, scales, changes):
    """Load only the transitions which enter this one block."""
    m, d = label
    result = {}
    for ext in (0, 1):
        for down in (0, 1):
            j, e = m-ext, d-17*ext+down
            key = f'u{j}_{e}'
            if key not in source.files:
                continue
            X = source[key]
            assert X.dtype == np.float64 and X.ndim == 2
            if key in scales:
                X = X*np.float64((2**40+scales[key])/2**40)
            for l, r in changes.get((j,e), []):
                assert X.shape == (len(l),len(r))
                X += np.multiply.outer(l, r)
            assert np.isfinite(X).all()
            result[j,e] = np.ascontiguousarray(X)
    return result


def form(A, x):
    """Evaluate in Python integers, including the conservative upper shift."""
    return (sum(xi*sum(y*t for y,t in zip(x,row,strict=True))
                for xi,row in zip(x,A,strict=True)) +
            6*len(A)*sum(t*t for t in x))


# Fixed integer witnesses in the order of the RC1 pivot rows. The search
# rounded a real eigenvector. No spectral computation enters this test.
NEGATIVE = {
    (10, 100): (
        -23, -80, -36, -91, 98, -3, 637, 87, 204, -116, -52, 62, 195, 53,
        74, -29, 171, 86, 530, -80, 252, -176, -59, -10, 102, -126, -54, -58,
        172, -21, -308, -34, 57, 167, -22, 31, -119, -357, 99, 141, -29, -28,
        74, 183, -123, -22, 10, -87, -193, -188, -170, -270, -53, -56, -344, -166,
        642, 6, 68, -17, -16, -143, -83, -112, 14, -161, 175, 383, 0, -226,
        36, 15, 182, -120, -73, 221, -191, 128, -65, -193, 79, 41, -12, -94,
        -47, -17, 42, -101, 82, 115, -150, -117, -18, -81, 370, 5, 26, -52,
        -37, -111, -105, 126, 162, -82, -68, -257, -95, 85, 58, 42, 38, 268,
        43, 87, 105, -44, 12, 97, -125, 390, -5, 1, 44, 2, 57, -4,
        46, -178, 192, 52, 55, -5, 283, 84, -307, -293, -84, 201, 137, 62,
        -167, 19, 1, -15, -71, 30, 0, 92, 163, 174, -175, -231, -137, -63,
        122, -347, -10, 390, -100, -387, -320, 0, -7, -289, 56, -4, 73, 11,
        161, 104, 24, -18, 70, 194, -1, -73, -23, -9, -107, -3, 202, 46,
        -74, -138, 94, 81, -35, 61, 29, -202, -17, -139, -56, -78, -97, -23,
        -339, -37, -52, 57, 24, 137, 10, -80, -60, -4, 159, 53, 53, -127,
        120, 13, -292, 36, -55, 58, -97, -50, -287, 306, 188, 654, -47, -17,
        -80, -56, -73, -37, 179, 2, 86, 125, -75, 156, 115, 198, 23, 28,
        -59, -356, -30, -83, -74, 2, -114, 217, 406, 15, 41, -7, 156, -15,
        -119, -94, -21, 318, -118, 132, 55, -47, 345, -118, 531, -88, -34, 11,
        -282, 19, -79, -130, -267, 5, -296, -7, -240, -162, 34, 66, -68, -288,
        -133, 21, -123, -143, -115, -302, 201, -103, 115, 167, 67, -238, -44, 1,
        15, -222, 55, -6, -36, -10, 6, 166, -45, -211, -120, -36, 16, 2,
        90, 23, -51, -38, 152, -55, 70, -21, -89, 38, 30, 60, 317, 143,
        -48, -260, 1, -34, 236, -183, -102, 10, 156, -1, 76, -53, -114, -49,
        48, -160, 154, -33, 103, -6, -90, -161, 113, -18, 217, 61, -93, -33,
        -1, 209, 196, -34, 178, 32, 67, 3, 124, 36, -124, 7, 0, 44,
        75, -231, 54, -44, -208, -117, -52, -57, 392, 29, -31, -42, 213, 113,
        154, 35, 71, 24, -383, 131, -34, 73, 6, 1, 35, -264, -118, 293,
        -47, -73, -57, 89, 116, 311, -376, 0, 183, -70, -142, 85, -148, 180,
        62, -36, 639, 21, -120, -55, 113, -215, -65, 351, -104, 248, -195, -9,
        64, 111, 251, 35, 53, -82, -172, 390, 137, -23, -16, 37, -10, -66,
        -76, -43, -45, -174, 304, 248, -195, -276, -96, -122, -3, 237, 92, 174,
        -302, -54, 211, 68, 16, -76, 322, 177, 118, 285, -86, -348, -4, 196,
        140, -158, -70, -338, -45, -114, -372, -1024, 90, 23, 130, 423, -218, 56,
        3, 28, -257, 110, 140, -31, -54, 207, -181, 70, 0, 60, -250, -167,
        -60, -192, 278, 71, -34, 62, -73, -1, -81, 82,
    ),
    (11, 108): (
        -146, -227, 598, 174, 261, -551, -598, 610, -171, 37, 41, -42, -145, 27,
        -106, -108, 9, 77, -1, 122, 77, 2, 146, -41, -231, 151, 55, 301,
        -159, -232, -185, -8, 156, -104, -211, 180, -9, 340, -114, -232, 6, 19,
        -62, -57, 21, 22, -163, 137, -71, -260, -8, 35, -451, -77, -262, -65,
        73, 253, 290, 182, -16, -61, -108, -139, 315, -45, 203, 20, -58, 284,
        -15, 6, -499, -192, -79, -4, -166, -92, -65, 214, 248, 125, 153, 102,
        -49, -107, 125, 85, -81, -127, 9, 85, -2, 60, 147, -27, 4, -294,
        80, 403, -51, -7, -139, 195, -328, -36, -318, 173, 71, 94, -311, -168,
        -70, 281, 30, 397, -251, -142, -41, -339, -21, 540, 125, 8, -215, 42,
        -3, 323, -14, -39, 131, 224, 385, 85, 41, 39, 167, 56, 110, -201,
        -233, -19, 88, -265, -5, 36, 344, 88, -56, 11, -422, 115, -38, 104,
        -121, 75, 10, -314, 560, 48, -337, 123, 35, 69, -638, -70, -252, -85,
        -124, 57, 74, 87, 45, 135, 152, -243, 17, 320, 76, -41, -742, -126,
        344, -18, 332, -49, 33, 114, -316, 97, 157, -12, -19, -97, -331, 41,
        20, 331, 91, 49, -77, -247, -421, 147, -39, 252, -389, -102, 18, -137,
        -104, 209, -216, -11, 302, 12, -463, 73, 207, -35, 451, 430, -158, -96,
        -28, 190, 258, 41, -105, -503, -69, -12, 55, 387, 91, -114, 177, -106,
        15, 76, -74, 303, -44, 11, -16, -119, 179, 113, -301, -96, -117, -613,
        328, 40, 67, -242, -175, 431, -130, 419, -273, 80, 239, 71, -116, -233,
        -100, 7, -148, 910, 99, 565, -465, 66, -317, -555, 24, 40, 8, 65,
        106, 59, 44, -220, -93, -58, 137, -409, 333, 392, 24, -54, 140, -123,
        49, -428, -52, -33, 106, 259, 90, 330, 561, 50, 59, -242, -73, -45,
        -107, -161, -158, -318, 393, 316, 588, 8, -148, 105, 310, -303, 350, -97,
        84, 31, -7, -22, 581, -150, -188, 134, -480, 111, 649, 5, -40, 84,
        -126, 216, 21, -174, -83, -228, -216, 142, -319, 265, -135, 398, -4, 151,
        -208, 179, -283, -118, -80, -17, -112, -206, -36, 45, 94, 50, -200, 61,
        115, -29, 50, -218, 5, -114, 21, 4, 53, -16, 142, -101, -127, -566,
        49, -306, 195, 615, -190, 529, -181, 118, -19, -324, -7, 60, -728, 72,
        -76, 148, -51, 16, 140, -666, 114, -327, -185, 252, -322, 66, -37, -56,
        -94, 139, 48, 223, 135, -39, 353, 430, -20, -166, -789, -126, 265, -309,
        -124, -121, -38, -104, 1024, 301, -91, 34, -67, 493, 327, 9, 310, -632,
        -104, 70, 367, -15, -189, -506, 290, 346, 194, -580, -119, -32, -528, 742,
        287, 130, -15, 14, 148, -631, 564, 159, -121, 268, 131, 928, 41, -663,
        -107, 35, -25, 98, 297, -491, 18, -475, 421, -62, 838, 362, 469, 414,
        826, 53, -264, 394, -28, -64, -555, -307, 244, 54, -200, -584, 169, -166,
        -780, -429, 189, 75, -309, 86, 18, -57, -225, -380,
    ),
}


def check(source, label, scales, changes, description):
    sh.U = multipliers(source, label, scales, changes)
    pivots = sh.rows(*label)
    A = sh.assemble(*label, pivots)
    r = len(pivots)
    assert 0 < r == len(A)
    assert all(len(row) == r and all(type(a) is int for a in row) for row in A)
    assert all(A[i][j] == A[j][i] for i in range(r) for j in range(i))
    z = NEGATIVE[label]
    assert len(z) == r and all(type(t) is int for t in z)
    upper = form(A, z)
    i = max(range(r), key=lambda j: A[j][j])
    assert upper < 0 < A[i][i]
    print(description, 'sector', label, 'rank', r)
    print('squared norm', sum(t*t for t in z), 'quadratic upper bound', upper)
    print('positive index (zero-based)', i, 'quadratic lower bound', A[i][i])
    print('Indefiniteness verified.')


def main():
    pin = json.loads((here/'input.json').read_text())
    print('Input manifest', digest(here/'input.json'))
    for name in ('ledger13.json','witness.json','ward.json','updates.npz'):
        assert digest(here/name) == pin[name]
    assert digest(original) == pin['calm17h.npz'] == (
        '7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca')
    # Use the same trusted checkout and freshly built cores as the main replay.
    reference = (repo/'verification.txt').read_text()
    for m, d in [(4,35),(5,37),(6,39)]:
        path = work/'out'/f'core_17_{m}_{d}.bin'
        assert f'baseline {path.name} {digest(path)}' in reference
    scales = json.loads((here/'ward.json').read_text())
    assert all(type(x) is int and abs(x) < 2**39 for x in scales.values())
    gamma = Fraction(17733, 10**6)
    sh.masks()
    sh.setup(work)
    assert sh.K == 17 and sh.BITS == 78
    assert 5*sum(comb(18,j) for j in range(3,7)) < 2**(108-sh.BITS)
    with np.load(original, allow_pickle=False) as f:
        assert len(f.files) == len(set(f.files))
        assert len([k for k in f.files if k.startswith('u')]) == 640
        assert all(k in f.files and k.startswith('u') for k in scales)
        sh.meta = {k:list(map(int, f[k])) for k in f.files
                   if k.startswith(('rows_','cols_'))}
        assert offdiag.install(sh, here) == pin['ledger13.json']
        sh.loadlab(work, gamma)
        check(f, (10,100), scales, {}, 'Omit additive Ward updates')
        # RC1's diagonal-only loader reads exactly D and U from the ledger.
        # Load the same scaled multipliers, now with the additions retained.
        rc.potentials(here/'ledger13.json')
        assert rc.levhash == pin['ledger13.json'] and not any(rc.X)
        rc.load(work, gamma)
        check(f, (11,108), scales, read_changes(), 'Omit mixed potential')


if __name__ == '__main__':
    main()
