"""Exact signed four-electron extension of the Seidel--Tang RC1 verifier.

The ledger extends ledger13.json with rows [a,k,b,l,C] in "off108".
Each row is one UNORDERED pair (a<b, a+k=b+l). The operator contains
both orders, with the same physical U. The exact divided coefficient
C/2**108 is U*sqrt(a! k! b! l!/(4*3**(a+b))). The signed laboratory
operator subtracts this potential. Only quantize() is used in search.
"""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import comb, factorial as f, isqrt
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

SCALE = 1 << 108


def quantize(a,k,b,l,u):
    """Nearest C, ties to even. A binary float u is treated as its exact value."""
    assert 0 <= a < b <= 15 and 0 <= l < k <= 17 and a+k == b+l
    x = Q(u)*SCALE
    square = x*x*Q(f(a)*f(k)*f(b)*f(l), 4*3**(a+b))
    m = isqrt(square.numerator//square.denominator)
    delta = 4*square - (2*m+1)**2
    if delta > 0 or (delta == 0 and m % 2):
        m += 1
    assert max(0,2*m-1)**2 <= 4*square <= (2*m+1)**2
    assert not m % 2 or abs(4*square-4*m*m-1) < 4*m
    return -m if x < 0 else m


def _read(root):
    def unique(items):
        data = dict(items)
        assert len(data) == len(items)
        return data

    raw = (Path(root)/'ledger13.json').read_bytes()
    d = json.loads(raw, object_pairs_hook=unique)
    assert set(d) == {'K','head','den','D','U','X','off108'}
    assert (d['K'],d['head']) == (17,[35,37,39])
    assert type(d['den']) is int and d['den'] > 0
    assert len(d['D']) == len(d['U']) == 16 and d['X'] == [0]*119
    for row in [d['D'],d['X'],*d['U']]:
        assert type(row) is list and all(type(i) is int for i in row)
    assert all(len(row) == 18 for row in d['U'])
    assert type(d['off108']) is list
    seen = set()
    for row in d['off108']:
        assert type(row) is list and len(row) == 5 and all(type(i) is int for i in row)
        a,k,b,l,c = row
        assert 0 <= a < b <= 15 and 0 <= l < k <= 17 and a+k == b+l
        assert (a,k,b,l) not in seen
        seen.add((a,k,b,l))
    return d,sha256(raw).hexdigest()


@cache
def _reverse(a,k):
    # [x^k] (3x-1)^p (1+x)^(n-p), for every p.
    n = a+k
    return tuple(sum((-1)**(p-r)*comb(p,r)*comb(n-p,k-r)*3**r
                     for r in range(max(0,k+p-n),min(p,k)+1))
                 for p in range(n+1))


def load(root,M):
    """Return v[0:M+1], sum(d) using the relative-to-laboratory rotation."""
    d,_ = _read(root)
    assert M >= 32
    v = [Q()]*(M+1)
    for a,row in enumerate(d['U']):
        for k,u in enumerate(row):
            n = a+k
            w = [Q(3**(a+1)*f(a)*f(k)*r*r,4**(n+1)*3**p*f(p)*f(n-p))
                 for p,r in enumerate(_reverse(a,k))]
            assert sum(w) == Q(3,4)
            for p,y in enumerate(w):
                v[p] += y*Q(u,d['den'])
    for a,k,b,l,c in d['off108']:
        n = a+k
        # The factor four includes two orders and the two trimer normalizations.
        w = [Q(4*3**(a+b+1)*r*s,4**(n+1)*3**p*f(p)*f(n-p))
             for p,(r,s) in enumerate(zip(_reverse(a,k),_reverse(b,l),strict=True))]
        assert sum(w) == 0
        for p,y in enumerate(w):
            v[p] += y*Q(c,SCALE)
    assert sum(v) == Q(3*sum(map(sum,d['U'])),4*d['den'])
    return v,Q(sum(d['D']),d['den'])


@cache
def _forward(a,k):
    # [z^p] (3-z)^a (1+z)^k, by multiplication of linear factors.
    poly = [1]
    for x,y in [(3,-1)]*a + [(1,1)]*k:
        poly = [x*s+y*t for s,t in zip(poly+[0],[0]+poly)]
    return tuple(poly)


def direct(root,M):
    """Independent laboratory-to-relative rotation, summing ordered pairs."""
    d,_ = _read(root)
    assert M >= 32
    v = [Q()]*(M+1)
    pairs = {(a,k,a,k):Q(u*f(a)*f(k),d['den']*2*3**a)
             for a,row in enumerate(d['U']) for k,u in enumerate(row)}
    for a,k,b,l,c in d['off108']:
        pairs[a,k,b,l] = pairs[b,l,a,k] = Q(c,SCALE)
    assert len(pairs) == 288 + 2*len(d['off108'])
    for (a,k,b,l),w in pairs.items():
        n = a+k
        pref = Q(2,4**(n+1)*f(a)*f(k)*f(b)*f(l))
        left,right = _forward(a,k),_forward(b,l)
        col = [pref*left[p]*right[p]*3**(p+1)*f(p)*f(n-p) for p in range(n+1)]
        assert sum(col) == (Q(3**(1+a),2*f(a)*f(k)) if k == l else 0)
        for p,t in enumerate(col):
            v[p] += t*w
    return v,sum(Q(x,d['den']) for x in d['D'])


def _add_four(sh,d,A,ledger,edges):
    """Mutate one four-body block in divided units of 2^-108."""
    n = d-3
    columns = {}
    for k in range(max(0,n-15),min(n,17)+1):
        a = n-k
        tri = sh.triple(3+a)
        col = [(i,(-1)**((s>>(k+1)).bit_count())*tri[s^(1<<k)])
               for i,s in enumerate(sh.gram[4,d]) if s & (1<<k)]
        columns[k] = col
        w = Q(-ledger['U'][a][k]*SCALE*f(a)*f(k),ledger['den']*2*3**a)
        for i,r in col:
            for j,t in col:
                A[i][j] += w.numerator*r*t//w.denominator
    for a,k,b,l,c in edges:
        assert a+k == b+l == n
        # No rounding. Even on i=j the two ordered terms both occur.
        for i,r in columns[k]:
            for j,t in columns[l]:
                z = c*r*t
                A[i][j] -= z
                A[j][i] -= z
    return len(columns)


def install(sh,root):
    """Replace only shadow4.loadlab. Return the digest of the ledger used."""
    import pickle
    ledger,digest = _read(root)
    assert sh.K == 17 and sh.BITS == 78
    edges = {d:[] for d in range(3,36)}
    for row in ledger['off108']:
        edges[3+row[0]+row[1]].append(row)

    def insert(m,d,B):
        masks = sh.gram[m,d]
        n = len(masks)
        assert 0 < n < 5000 and len(B) == n and all(len(row) == n for row in B)
        assert all(row[j] == B[j][i] for i,row in enumerate(B) for j in range(i))
        width = 2 + max(abs(t).bit_length() for row in B for t in row)//8
        assert width < 4096
        buf = b''.join(bytes([int(t<0)]) + abs(t).to_bytes(width-1,'big')
                       for i,row in enumerate(B) for t in row[:i+1])
        ids = sh.to32(masks)
        sh.c.insert4(sh.T,n,ids.ctypes.data,width,sh.ct.c_char_p(buf))

    def lab(path,gamma):
        sh.T = sh.c.init4(17)
        for a,t in enumerate(ledger['D']):
            d = 3+a
            w = (Q(1-gamma,16)+Q(t,ledger['den']))*Q(SCALE*f(a),2*3**a)
            col = [sh.triple(d)[s] for s in sh.gram[3,d]]
            insert(3,d,[[w.numerator*x*y//w.denominator for y in col] for x in col])
        # Every wedge below the minimal degree 6 is zero.
        assert all(not sh.gram.get((4,d)) for d in range(3,6))
        count = 0
        for m,top in [(4,35),(5,37),(6,39)]:
            core = Path(path)/'out'/f'core_17_{m}_{top}.bin'
            # Only trusted files freshly produced by the RC1 core proof.
            raw = core.read_bytes()
            K,j,b,prec,blocks = pickle.loads(raw)
            assert (K,j,b,prec) == (17,m,top,108)
            assert sorted(blocks) == list(range(comb(m,2),top+1))
            print('baseline',core.name,sha256(raw).hexdigest(),flush=True)
            for d,A in blocks.items():
                if m == 4:
                    count += _add_four(sh,d,A,ledger,edges[d])
                insert(m,d,A)
        assert count == 288-6
        # A core floor plus at most four diagonal occupation floors.
        # Every mixed term is already an integer in these units.
        for m in range(3,19):
            assert 5*sum(comb(m,j) for j in range(3,7)) < 1 << (108-sh.BITS)
        print('signed ledger',digest,'off-diagonal pairs',len(ledger['off108']),flush=True)

    sh.loadlab = lab
    return digest
