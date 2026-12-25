"""Price the fixed diagonal-only residual exactly. Run python -B ablation.py.

The comparison keeps D, the diagonal U, angular packets and both tails
fixed. It drops the mixed entries and reoptimizes the mass-three price.
This tests the pricing step only. It assumes the diagonal-only laboratory
inequality for the purpose of comparison and makes no PSD claim about it.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError('Keep assertions enabled.')

# Accept a script in the verification folder or one level above pack/.
here = Path(__file__).resolve().parent
root = here if (here/'input.json').is_file() else here/'pack'
sys.path.insert(0,str(root))
import checkjoint as cj
import mobius
from rdcheck import asdec

I = (0,1,2,4,5,6,7,12,13,14,15,16,18,20,21)
J = (0,1,2,3,4,7,8,9,10,11,12,16,20,31,38)
FREE = (0,1,2,4)


def read_inputs():
    pin = json.loads((root/'input.json').read_bytes())
    def fetch(key):
        raw = (root/key).read_bytes()
        assert sha256(raw).hexdigest() == pin[key]
        return json.loads(raw)
    ledger,w = fetch('ledger13.json'),fetch('witness.json')
    assert len(w['m3']) == 77 and not w['P'] and not w['T']
    assert len(ledger['D']) == len(ledger['U']) == 16
    assert all(len(row) == 18 for row in ledger['U'])
    assert any(c for a,k,b,l,c in ledger['off108'])
    den = ledger['den']
    assert type(den) is int and den > 0
    # Reconstruct w exactly as in the angular verification.
    b,_ = cj.readGrams(w['grams'],76)
    for p,t,u in w['D']:
        b[p] += F(u,10**18)
    for p,row in w['m4'].items():
        b[int(p)] += mobius.certified(4,[F(u,10**18) for u in row])
    # Subtract the diagonal rotation only. Expand (3-z)^a (1+z)^k.
    for a,row in enumerate(ledger['U']):
        for k,u in enumerate(row):
            n = a+k
            col = []
            for p in range(n+1):
                r = sum((-1)**i*comb(a,i)*comb(k,p-i)*3**(a-i)
                        for i in range(max(0,p-k),min(a,p)+1))
                col.append(F(3)**(1+p-a)*F(r*r*comb(n,a),4**(n+1)*comb(n,p)))
                b[p] -= F(u,den)*col[-1]
            assert sum(col) == F(3,4)
    first = F(32*34**3,3**34)/(1-F(35**3,3*34**3))
    base = F(17733,10**6)-F(sum(ledger['D']),den)-first-cj.coherent_tail.remainder(77)
    return b,base


def solve(A):
    # Solve an augmented square system over the rationals.
    n = len(A)
    assert all(len(row) == n+1 for row in A)
    for j in range(n):
        k = next(k for k in range(j,n) if A[k][j])
        A[k],A[j] = A[j],A[k]
        A[j] = [x/A[j][j] for x in A[j]]
        for i in range(n):
            if i != j:
                A[i] = [x-A[i][j]*y for x,y in zip(A[i],A[j])]
    return [row[-1] for row in A]


def row(t,p,absolute=False):
    # R_tp is the t-th inverse Taylor coefficient for x^p multiplied
    # by 3^(t+78)/8. The signless version bounds its absolute value.
    return F(3)**(76-p)*sum((1 if absolute else (-1)**(p-i))*8**i*comb(p,i)*comb(t,i)
                             for i in range(min(p,t)+1))


def optimum(b):
    R = {t:[row(t,p) for p in range(77)] for t in I}
    assert all(tuple(R[t]) == mobius.rows(3,77)[t] for t in I)
    # Solve R[I,J]^T y = (4/3) 1. For any feasible h the Taylor rows
    # satisfy R h >= 0, hence (4/3) sum h >= sigma . h >= sigma . b.
    y = solve([[R[t][p] for t in I]+[F(4,3)] for p in J])
    assert min(y) > 0
    sigma = [F(4,3)-sum(z*R[t][p] for z,t in zip(y,I)) for p in range(77)]
    assert min(sigma) >= 0 and all(sigma[p] == 0 for p in J)
    assert set(FREE) <= set(J)
    # b vanishes above 76. From p=77 on, each absolute summand has
    # ratio (p+1)/(3*(p+1-i)) <= 78/(3*(78-21)) < 1.
    tail = F(4,3)-sum(z*row(t,77,True) for z,t in zip(y,I))
    assert tail > F('1.3333333') and 78 < 3*(78-max(I))
    lower = sum(x*s for x,s in zip(b,sigma))
    # Attainment. Solve (R h)_I = 0, fixing h_p=b_p outside J.
    h = b.copy()
    values = solve([[R[t][p] for p in J]+[-sum(R[t][p]*b[p] for p in range(77)
                                                 if p not in J)] for t in I])
    for p,u in zip(J,values,strict=True):
        h[p] = u
    assert all(h[p] >= b[p] for p in range(77) if p not in FREE)
    assert all(sum(r*x for r,x in zip(R[t],h)) == 0 for t in I)
    assert mobius.certified(3,h) == lower
    return lower,tail


if __name__ == '__main__':
    b,base = read_inputs()
    cost,slack = optimum(b)
    ceiling = base-cost
    assert cost*10**15//1 == 3898870094106
    assert ceiling*10**15//1 == 18222107184478
    assert ceiling < F(1,50)
    print('Signed coefficient before mass-three pricing',asdec(base))
    print('Dual tail slack at 77',asdec(slack))
    print('Minimum diagonal-only price over all degrees',asdec(cost))
    print('Best coefficient from this fixed comparison',asdec(ceiling))
    print('Shortfall from 0.02',asdec(F(1,50)-ceiling))
