"""Exact matrix assembly in the scaled polynomial basis.
Use checkjoint.py as the entry point.
Generated rational witness for the improved exchange price.
The output is conditional on the signed 18-orbital comparison.
"""
from math import comb,factorial,gcd,lcm
from functools import cache
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from collections import defaultdict

from offdiag import load
if not __debug__: raise RuntimeError('Do not disable assertions.')
f=cache(factorial)

def asdec(x):
    with localcontext() as ctx:
        ctx.prec=24
        return str(Decimal(x.numerator)/x.denominator)

def beta(m,t,p):
    if not 0<=p<=t:return Q(0)
    return Q(m*comb(t,p)*m**p,(m+1)**(t+1))

@cache
def binrot(r,h):
    # Integer coefficients of (2y-1)^r(2+y)^h.
    if r>0:a,b=-1,2;old=binrot(r-1,h)
    elif h>0:a,b=2,1;old=binrot(r,h-1)
    else:return (1,)
    return tuple(a*x+b*y for x,y in zip(old+(0,),(0,)+old))

def packet(n,i,j,p,di,dj):
    # H=d+e+p-n. Sum directly over both created labels d,e.
    hmax=di[-1]+dj[-1]+p-n
    if hmax<0:return Q()
    a,b=n-i,n-j
    den=10**(len(di)+len(dj)-2)*f(hmax)
    total=0
    for d in di:
        for e in dj:
            h=d+e+p-n
            if h<0:continue
            u=d+e-i-j+2*p
            c=binrot(a,h)[e]*binrot(b,h)[d]
            factor,rem=divmod(den,10**u*f(h))
            assert rem==0
            total+=c*f(d)*f(e)*factor
    # In this basis use B_ri=5^r J_ri instead of J.
    return Q(8,5)*Q(3,40)**n*Q(5)**(n+p-i-j)*Q(total,den*f(i-p)*f(j-p))

def null_basis(B):
    # Eliminate one unrestricted column per nonzero equation with a primitive row update.
    m=len(B[0])
    U=[[int(i==j) for j in range(m)] for i in range(m)]
    for r in [4,2,1,0]:
        vals=[sum(x*y for x,y in zip(t,B[r])) for t in U]
        if not any(vals):continue
        ix=min((i for i,x in enumerate(vals) if x),key=lambda i:abs(vals[i]))
        v=U.pop(ix);p=vals.pop(ix)
        for a,(row,q) in enumerate(zip(U,vals)):
            if q:
                nxt=[p*e-q*l for e,l in zip(row,v)]
                g=gcd(*nxt)
                U[a]=[z//g for z in nxt]
    return U

def rank_psd(A):
    # Fraction-free symmetric elimination. Positivity iff all pivots
    # are nonnegative and a vanishing diagonal entails a vanishing row.
    den=1
    rank=0
    while A:
        i=max(range(len(A)),key=lambda j:A[j][j])
        r=A.pop(i);v=r.pop(i)
        assert v>=0
        for row,x in zip(A,r):
            el=row.pop(i)
            assert el==x
        if v==0:
            assert not any(r) and not any(any(row) for row in A)
            return rank
        rank+=1
        for i,row in enumerate(A):
            for j in range(i+1):
                y,rem=divmod(v*row[j]-r[i]*r[j],den)
                assert not rem
                row[j]=y
                A[j][i]=y
        den=v
    return rank

def worker(job):
    n,caps,packets,ds,paircost=job
    modes=list(range(1,n+1,2))
    # Direct two-variable expansion: 5^i(3Z-1)^i(5Z+1)^(n-i).
    B=[[sum((-1)**(i-l)*comb(i,l)*comb(n-i,k-l)*5**(k-l+i)*3**l for l in range(max(0,k+i-n),min(i,k)+1))
        for i in modes] for k in range(n+1)]
    U=null_basis(B)
    A=[[sum(v*x for v,x in zip(row,col)) for col in U] for row in B]
    assert all(not any(A[i]) for i in [0,1,2,4])
    h=[15**i*f(i)*f(n-i) for i in modes]
    k=[Q(3,40)**n*5**(n-i)*Q(1,3)**i*f(i)*f(n-i) for i in range(n+1)]
    # Metric recovery for the polynomial columns.
    a=lcm(*(b.denominator for b in k))
    metric=[int(a*b) for b in k]
    for i in range(len(modes)):
        for j in range(i+1):
            assert sum(m*r[i]*r[j] for r,m in zip(B,metric))==(h[i]*a if i==j else 0)
    W=defaultdict(Q)
    for p,t,y in caps:
        if p<=n:
            W[p,p]+=2*k[p]*beta(4,t,n-p)*y
    for i in range(n+1):
        if i in ds:
            W[i,i]+=2*k[i]*ds[i][n-i]
    if packets:
        for i,j,p,di,dj,z in packets:
            if max(i,j)<=n<=di[-1]+dj[-1]+p:
                val=z*packet(n,i,j,p,di,dj)
                W[i,j]+=val
                if i!=j:W[j,i]+=val
    X=defaultdict(Q)
    if n>=35:
        u=Q(-2,3)**(n-3)
        X[0,0]=h[0]*Q(9,4)*u*Q(16-40*(n-1)+25*comb(n-1,2),81)
        X[0,1]=X[1,0]=-Q(1125,4)*u*f(n-1)
        X[1,1]=h[1]*Q(3,4)*u
    X[0,0]+=h[0]*paircost[n]
    scale=lcm(*(v.denominator for m in [W,X] for v in m.values()))
    b=len(U)
    mid=[[0]*b for _ in A]
    for (i,j),v in W.items():
        w=v.numerator*(scale//v.denominator)
        mid[i]=[m+w*z for m,z in zip(mid[i],A[j])]
    M=[[sum(r[i]*s[j] for r,s in zip(A,mid))+sum(a[k]*d[l]*int(scale*v) for (k,l),v in X.items()) for j,d in enumerate(U)] for i,a in enumerate(U)]
    return n,b,rank_psd(M)
