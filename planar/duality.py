"""Rational upper and lower comparison for mass-three pricing with fixed earlier data."""
from fractions import Fraction as F
import json
from pathlib import Path
from math import comb
from hashlib import sha256
import checkjoint as cj,rdcheck as o,mobius
if not __debug__:raise RuntimeError('Keep assertions enabled.')
path=Path(__file__).resolve().parent
pin=json.loads((path/'input.json').read_text())
for k in ('ledger13.json','witness.json'):assert sha256((path/k).read_bytes()).hexdigest()==pin[k]
dat=json.loads((path/'witness.json').read_text())
v,d=o.load(path,76)
c,_=cj.readGrams(dat['grams'],76)
for p,t,r in dat['D']:c[p]+=F(r,10**18)
for p,arr in dat['m4'].items():c[int(p)]+=mobius.certified(4,[F(q,10**18) for q in arr])
q=[x-y for x,y in zip(c,v)]
W=[F(x,10**18) for x in dat['m3']]
upper=mobius.certified(3,W)
free=(0,1,2,4)
assert all(W[p]>=q[p] for p in range(77) if p not in free)
T=(0,1,2,3,5,32,38,44,45,53)
J=(0,1,2,4,9,21,34,35,60,72)
R=mobius.rows(3,77)
A=[[F(R[t][j]) for t in T]+[F(4,3)] for j in J]
for k in range(len(A)):
    i=next(i for i in range(k,len(A)) if A[i][k])
    A[k],A[i]=A[i],A[k]
    A[k]=[x/A[k][k] for x in A[k]]
    for i in range(len(A)):
        if i!=k:A[i]=[x-A[i][k]*y for x,y in zip(A[i],A[k])]
lam=[a[-1] for a in A]
s=[F(4,3)-sum(z*R[t][j] for t,z in zip(T,lam)) for j in range(77)]
print('lambda signs',[int((a>0)-(a<0)) for a in lam])
print('s<0',[(i,float(x))for i,x in enumerate(s)if x<0])
assert min(lam)>=0 and min(s)>=0 and all(s[i]==0 for i in free)
lower=sum(x*y for x,y in zip(s,q))
print('poly lower, upper, width',o.asdec(lower),o.asdec(upper),o.asdec(upper-lower))
assert 0<=upper-lower<F('3.35e-13')
def linear(mat):
    for k in range(len(mat)):
        i=next(i for i in range(k,len(mat)) if mat[i][k])
        mat[k],mat[i]=mat[i],mat[k]
        mat[k]=[x/mat[k][k] for x in mat[k]]
        for i in range(len(mat)):
            if i!=k:mat[i]=[x-mat[i][k]*y for x,y in zip(mat[i],mat[k])]
    return [a[-1] for a in mat]
WW=q.copy()
mat=[[F(R[t][j]) for j in J]+[-sum(R[t][i]*q[i] for i in range(77) if i not in J)]for t in T]
for j,w in zip(J,linear(mat)):WW[j]=w
print('violated bounds',[(i,float(z-y)) for i,(y,z) in enumerate(zip(q,WW))if i not in free and z<y])
print('violated rows',[t for t,row in enumerate(R) if sum(x*y for x,y in zip(row,WW))<0])
assert all(WW[i]>=q[i] for i in range(77)if i not in free)
assert mobius.certified(3,WW)==lower
print('exact optimum',o.asdec(lower))
# For the fixed 10 price rows, R_t(p) is defined at every angular power.
def coeff(t,p,majorant=False):
    sign=1 if majorant else -1
    return F(3)**(76-p)*sum(sign**(p-i)*8**i*comb(p,i)*comb(t,i) for i in range(min(t,p)+1))
assert all(coeff(t,p)==R[t][p] for t in T for p in range(77))
def rho(p,majorant=False):return F(4,3)-sum(l*coeff(t,p,majorant) for t,l in zip(T,lam))
assert all(rho(p)>0 for p in range(77,132))
assert rho(132,True)>0 and 3*(133-max(T))>133
print('infinite dual tail slack at 132',o.asdec(rho(132,True)))
# Each absolute summand contracts by (p+1)/(3*(p+1-i)) from p to p+1 for p>=132.
single=F(32*34**3,3**34)/(1-F(35**3,3*34**3))
late=cj.coherent_tail.remainder(77)
assert not dat['P'] and not dat['T']
net=F(17733,10**6)-d-lower-single-late
assert net*10**15//1==21973974496234
assert net*10**12//1==21973974496
print('optimal occupation applied to the fixed signed data',o.asdec(net))
print('Polished gap in trillionths',net*10**12//1)
explicit=json.loads((path/'optimal-m3.json').read_text())
assert list(map(F,explicit['h']))==WW and {int(t):F(v) for t,v in explicit['dual'].items()}==dict(zip(T,lam))
assert [F(explicit[k]) for k in ('price','R1','R2','gap')]==[lower,single,late,net]
