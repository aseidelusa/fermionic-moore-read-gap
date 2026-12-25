"""Price verification for the reoptimized lab. Run verify.sh for the complete implication."""
from pathlib import Path
from math import factorial, comb, lcm, isqrt
from fractions import Fraction as F
from collections import defaultdict
from functools import cache
import json, hashlib, offdiag
f=cache(factorial)
import sys
if not __debug__:raise RuntimeError('assertions required')
repo=Path(sys.argv[1])
name=Path(sys.argv[2])
pin=json.loads((repo/'input.json').read_bytes())
gap=pin['gap_trillionths']
assert type(gap) is int and gap>0
raw=name.read_bytes()
assert hashlib.sha256(raw).hexdigest()==pin['witness.json']
witness=json.loads(raw)
H=len(witness['m3'])-1
assert H==76
assert hashlib.sha256((repo/'ledger13.json').read_bytes()).hexdigest()==pin['ledger13.json']
FREE=(0,1,2,4)
NMAX=120
def binomial_weight(m,t,p):
    return F(comb(t,p)*m**(p+1),(m+1)**(t+1)) if 0<=p<=t else F(0)

def positive(A):
    # At each step the integer Schur minorant lies below the exact
    # Schur complement by entrywise rounding and the row-sum bound.
    r=len(A)
    for i in range(r):A[i][i]-=r
    for k in range(r):
        h=A[k][k]
        assert h>0,(k,r,h)
        for i in range(k+1,r):
            for j in range(k+1,i+1):
                A[i][j]-=(A[i][k]*A[j][k]+h-1)//h
            A[i][i]-=r-1-k
    return r

def mul(c,s,t):
    return [s*x+t*y for x,y in zip(c+[0],[0]+c)]


@cache
def axis(d,r):
    poly=[1]
    for j in range(d):
        poly=mul(poly,-1,2) if j<r else mul(poly,2,1)
    return poly

def coef(n,p,i,j,a,b):
    # Sum the two center powers grouped by their total.
    I=i-p
    J=j-p
    w=i+j-p-n
    den=10**(a+b)*f(w+a+b)
    v=0
    for h in range(max(0,-w),a+b+1):
        coeff1=axis(J+h,n-i)
        coeff2=axis(I+h,n-j)
        aa=sum(coeff1[J+h-l]*coeff2[I+l]*f(I+l)*f(J+h-l)
               for l in range(max(0,h-b),min(a,h)+1))
        v+=aa*(den//(10**h*f(w+h)))
    return F(8,5)*F(3,8)**n*F(5)**p*F(v,den*f(I)*f(J))

def nu(m,z):
    # Taylor test after clearing the common rational denominator.
    # Expand m^2 z-1=(m^2-1)-m^2(1-z), apply the negative binomial series.
    T=2*len(z)+4
    p=len(z)-1
    x=[sum(z[j]*m**(p-j)*comb(j,k)*(m*m-1)**k*(-m*m)**(j-k) for j in range(k,p+1)) for k in range(p+1)]
    assert all(sum(c*comb(t+k,k) for k,c in enumerate(x))>=0 for t in range(T))
    assert all(sum(c*comb(T+k,k-j) for k,c in enumerate(x) if k>=j)>=0 for j in range(p+1))
    return F(m+1,m*10**18)*sum(z)
def basis(n):
    L=list(range(1,n+1,2))
    J=[[sum(comb(i,r)*3**r*(-5)**(i-r)*comb(n-i,p-r) for r in range(min(i,p)+1)) for i in L] for p in range(n+1)]
    R=[list(map(F,J[k])) for k in (0,1,2,4)]
    piv=[]
    for i in range(len(L)):
        r=len(piv)
        a=next((k for k in range(r,len(R)) if R[k][i]),None)
        if a is None:continue
        R[r],R[a]=R[a],R[r]
        R[r]=[u/R[r][i] for u in R[r]]
        for k in range(len(R)):
            if k!=r:R[k]=[u-R[k][i]*v for u,v in zip(R[k],R[r])]
        piv.append(i)
    V=[]
    for i in range(len(L)):
        if i in piv:continue
        z=[F(i==j) for j in range(len(L))]
        for j,k in enumerate(piv):z[k]=-R[j][i]
        b=lcm(*(x.denominator for x in z))
        V.append([int(y*b) for y in z])
    A=[[sum(x*y for x,y in zip(a,v)) for v in V] for a in J]
    assert all(not any(A[i]) for i in (0,1,2,4))
    return L,V,A
@cache
def exp(x):
    # Positive series with remainder estimated by the ratio of consecutive terms.
    assert 0<=x<=90
    S=1; a=F(1)
    for k in range(1,216):
        a*=x;a/=k;S+=a
    assert 2*x<216
    return 1/(S+2*x*a/216),1/S
def init(name,d):
    assert len(d['m3'])==H+1
    v,corr=offdiag.direct(repo,H)
    single=[F()]*(H+1)
    packets=[]
    for mode,b,R,I,S,B in d['grams']:
        assert mode in ('f','g') and b+2*R<=H and sorted(set(I))==I and len(S)==len(I)==len(B)
        assert len({len(v) for v in B})==1 and all(0<=i<=H and 0<=i-b<=R for i in I)
        G=[[a*F(10)**(-s) for a in r] for r,s in zip(B,S)]
        for ix,i in enumerate(I):
            for jx in range(ix,len(I)):
                j=I[jx]
                A=0 if mode=='g' else R-i+b
                C=0 if mode=='g' else R-j+b
                y=sum(xx*yy for xx,yy in zip(G[ix],G[jx]))
                if y:packets.append((b,i,j,A,C,y))
                if i==j:single[i]+=y*sum(F(3**i*comb(i-b+a,a),f(i)*f(i-b)*4**a) for a in range(A+1))
    occ=[[F() for _ in range(n+1)] for n in range(H+1)]
    for i,t,c in d['D']:
        assert 0<=i<=H and t>=0 and c>=0
        single[i]+=F(c,10**18)
        for n in range(i,H+1):occ[n][i]+=binomial_weight(4,t,n-i)*F(c,10**18)
    for ks,w in d['m4'].items():
        i=int(ks)
        assert 0<=i<=H and len(w)==H+1-i
        single[i]+=nu(4,w)
        for j,u in enumerate(w):occ[i+j][i]+=F(u,10**18)
    a=[F(x,10**18) for x in d['m3']]
    price=nu(3,d['m3'])
    assert not d.get('T')
    pc=[F()]*(H+1);dw=alpha=F()
    for k,t in d.get('P',{}).items():
        x=int(k)
        assert 22<=x<=60 and t>=0
        z=F(t,10**16)
        m=F(3*x,2)
        def top(j):
            a=exp(m)[1]*m**j/f(j)
            return F(-(-a*10**25//1),10**25)
        alpha+=z*top(33)/2
        dw+=z*top(int(m))/2
        price+=z*(1+top(33))
        for j in range(108):
            R=x*x-2*j*x+j*(j-1)
            p2=exp(x)[0]*F(x**j*R**2,2*x*x*f(j))
            p2=F(int(p2*10**26),10**26)
            for p in range(H+1):a[p]+=z*p2*binomial_weight(3,j,p)
        y=F(6*x,5)
        for n in range(7,H+1):pc[n]+=z*F(3,5)*exp(y)[0]*y**(n-1)/f(n-1)
    pc=[F(int(y*10**24),10**24) for y in pc]
    for p in range(33):a[p]+=alpha*F(8*p*p-12*p+1,(-3)**p)
    excess=sum(max(F(0),single[p]-a[p]-v[p])/binomial_weight(3,p+p//3,p) for p in range(H+1) if p not in FREE)
    one=F(32,3)*F(34**3,3**33)/(1-F(35**3,3*34**3))
    net=F('0.017733')-corr-price-excess-one-late
    assert 0<=dw<1 and alpha>=0
    net=(net-alpha*one)/(1+alpha)
    print(name,'gap',net*10**12//1,'retained',(1-dw)*10**12//(1+alpha),'excess',float(excess),'orders',len(packets), 'alpha',float(alpha),'beta',float(dw),'price',float(price),'tail',float(late), flush=True)
    assert net*10**12//1==gap and not excess and dw==alpha==0
    assert (1-dw)/(1+alpha)==1
    return packets,occ,pc
@cache
def phi(*args): return coef(*args)
def check(n,data):
    L,V,A=basis(n);r=len(V)
    if r==0:return 0
    h=[f(i)*f(n-i)*15**i for i in L]
    pdiag=[F(f(p)*f(n-p)*5**p*3**(n-p),8**n) for p in range(n+1)]
    s=[isqrt(sum(z*z*m for z,m in zip(v,h))) for v in V]
    x=y=z=0
    if n>=35:
        aa=F(2,3);b=F(5,9);u=(-aa)**(n-3)
        x=h[0]*F(9,4)*u*(aa**4-2*(n-1)*aa**2*b+comb(n-1,2)*b**2)
        y=-F(5,4)*225*f(n-1)*u;z=h[1]*F(3,4)*u
    for packets,occ,pc in data:
        W=defaultdict(F)
        for p in range(n+1):W[p,p]=2*pdiag[p]*occ[n][p]
        for b,i,j,aa,bb,q in packets:
            if j<=n<=i+j-b+aa+bb:W[i,j]+=q*phi(n,b,i,j,aa,bb)
        xx=x+pc[n]*h[0]
        den=lcm(*(u.denominator for u in list(W.values())+[xx,y,z]))
        M=[[0]*r for _ in range(n+1)]
        for (i,j),v in W.items():
            t=int(v*den)
            for k in range(r):
                M[i][k]+=A[j][k]*t
                if j!=i:M[j][k]+=A[i][k]*t
        U=[int(xx*den),int(y*den),int(z*den)]
        B=[]
        for i,v in enumerate(V):
            row=[]
            for j,w in enumerate(V[:i+1]):
                q=sum(a[i]*b[j] for a,b in zip(A,M))+U[0]*v[0]*w[0]+U[1]*(v[0]*w[1]+v[1]*w[0])+U[2]*v[1]*w[1]
                row.append(q*2**320//(den*s[i]*s[j]))
            B.append(row)
        try:positive(B)
        except AssertionError as ex:
            print('Failed',n,ex,flush=True)
            raise
    return r
# Compare the diagonal tail charges without a radical.
def check_tail(q):
    def upper(j):
        return sum(F(q**k,f(k)) for k in range(j+1))+2*F(q**(j+1),f(j+1))
    e=upper(200)
    assert 2*q<202
    w=[0,0]
    for n in range(q,121):
        u=F(-2,3)**(n-3)
        a=F(9,4)*u*(F(16,81)-F(40*(n-1),81)+F(25*comb(n-1,2),81))
        b=F(3,4)*u
        c=F(27,16)*F(5,9)**2*comb(n-1,2)*u*u
        x=0 if a>0 else n*abs(u)-a
        y=max(0,c/(a+x)-b)
        assert a+x>0 and (a+x)*(b+y)>=c
        for idx,r in enumerate([x,y]):
            k=n-(1+2*idx)
            w[idx]=max(w[idx],r*e*F(5*f(k),3*q**k))
    tail=F(5,24)*121**2*122**2*F(2,3)**118/(1-F(2,3)*F(122,121)**4)
    return w[0]+2*w[1]+tail
late=check_tail(H+1)
data=[init(name,witness)]
def work(n):
    return n,check(n,data)
import multiprocessing
nt=int(sys.argv[3])
assert nt>=1
if nt==1:
    seen=[work(k) for k in range(7,H+1)]
else:
    with multiprocessing.get_context("fork").Pool(nt) as pool:
        seen=list(pool.imap_unordered(work,range(7,H+1)))
assert sorted(n for n,r in seen)==list(range(7,H+1))
assert sum(r for n,r in seen)=={76:1191,62:757}[H]
print('checked',len(seen),'sectors',sum(r for n,r in seen),'pivots per certificate',flush=True)
