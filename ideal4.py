"""Independent construction for the standard laboratory heads.
No imports of the earlier model, quotient, synthesis or PSD checkers.
Reconstruct on the full center vacuum from explicit spectator columns.
Integer-test any proposed right inverse inside the generator span.
Only the final comparison to a freshly generated file uses pickle."""
import os,sys,hashlib,pickle,time
from functools import cache
from itertools import combinations
from math import factorial as f,prod,comb,isqrt
from fractions import Fraction as F
from flint import fmpz_mat as Z,fmpq_mat as Q,nmod_mat
from pathlib import Path
@cache
def sl(m,d):
    if m==0:return ((),) if d==0 else ()
    return tuple(v+(k,) for k in range(m-1,d-comb(m-1,2)+1)
                 for v in sl(m-1,d-k) if not v or v[-1]<k)
def alt(u,v):
    return (-1)**sum(i>j for i in u for j in v)
def nu(x):
    a,b,c=x
    return (b-a)*(c-b)*(c-a)
def splits(m,d):
    for j,x in enumerate(sl(m,d)):
        for u in combinations(x,3):
            v=tuple(x for x in x if x not in u)
            yield j,sum(u)-3,v,nu(u)*alt(u,v)
def take(A,R,C):
    return Z([[A[r,c] for c in C] for r in R]) if len(R) and len(C) else Z(len(R),len(C))
def axis(A,col=True):
    return list(range(A.ncols() if col else A.nrows()))
def piv(A):
    if not A.ncols() or not A.nrows():return []
    Y,r=nmod_mat(A.tolist(),1000003).rref()
    return [next(i for i in range(A.ncols()) if Y[j,i]) for j in range(r)]
@cache
def frame(K,m,d):
    H={}
    S=sl(m,d)
    for j,t,v,a in splits(m,d):
        if S[j][-1]<=K and t<=K-2:
            if v not in H:H[v]=[0]*len(S)
            H[v][j]=a
    if not H:return Z(len(S),0)
    G=Z(list(H.values())).transpose()
    return take(G,axis(G,False),piv(G))
@cache
def ladder(m,d):
    S=sl(m,d)
    ids={x:i for i,x in enumerate(sl(m,d-1))}
    C=Z(len(ids),len(S));B=Z(len(S),len(ids))
    for i,x in enumerate(S):
        for a,j in enumerate(x):
            if j>0 and j-1 not in x:
                k=ids[x[:a]+(j-1,)+x[a+1:]]
                C[k,i]=1;B[i,k]=j
    return C,B
def kernel(A,n):
    if A.nrows()==0:
        assert n==A.ncols()
        V=Z(n,n)
        for i in range(n):V[i,i]=1
        return V
    H,r=A.nullspace()
    assert n==r,(A.nrows(),A.ncols(),r,n)
    V=take(H,axis(H,False),range(r))
    assert A*V==Z(A.nrows(),r) and V.rank()==r
    return V
def diag(m,d):
    S=sl(m,d);D=Z(len(S),len(S))
    for j,s in enumerate(S):D[j,j]=f(d)//prod(map(f,s))
    return D
def rat(M,x):return Q(M)*x.numerator/x.denominator
def excitation(m,d):
    # dyadic targets on full intrinsic space in divided coordinates.
    size=len(sl(m,d));n=d-3
    if m==4:
        V=[0]*size
        for j,t,(v,),a in splits(m,d):V[j]+=a*(-1)**t*3**v
        v=Z([V])
        return rat(v.transpose()*v,F(-2*(8*n*n-12*n+1)*f(n),3*(-36)**n))
    if m==6:
        V=[0]*size
        for j,t,w,a in splits(m,d):V[j]+=a*nu(w)*(-1)**t
        v=Z([V])
        return rat(v.transpose()*v,F(f(n-3),2*6**(n-3)))
    assert m==5
    R=[]
    for i in (1,3):
        X=[0]*size
        for k,t,(x,y),a in splits(m,d):
            b=x+y-i
            if b<0:continue
            q=sum((-1)**(i-h)*comb(i,h)*comb(b,x-h)
                  for h in range(i+1) if 0<=x-h<=b)
            z=q*f(x)*f(y)
            assert z%f(b)==0
            X[k]+=a*(-2)**t*3**b*(z//f(b))
        R.append(X)
    V=Z(R)
    u=F(-2,3)**(n-3)*F(5,3)
    h=F(f(n-1),15**(n-1)*2**n)
    l=F(f(n-3),6*15**(n-3)*2**n)
    r=F(5,9)
    g=3*comb(n-1,2)*h*l
    root=F(isqrt(g.numerator),isqrt(g.denominator))
    assert root**2==g
    p=h*u*F(9,4)*(F(16,81)-F(8,9)*(n-1)*r+comb(n-1,2)*r*r)
    q=-F(3,4)*u*r*root
    z=l*u*F(3,4)
    W=Q(2,2)
    for i,a in enumerate([p,q,q,z]):W[i//2,i%2]=str(a)
    return Q(V.transpose())*W*Q(V)
def right(K,m,d,Y,M):
    # Project the generator span off the raised preceding generators.
    # The dimension prediction is a diagnostic only. Reconstruction
    # always checks the entire compressed equality.
    U=frame(K,m,d)
    B=ladder(m,d)[1]*frame(K-1,m,d-1)
    G=B.transpose()*M*U
    n=U.ncols()-B.ncols()
    if n==0:return None
    H=kernel(G,n)
    S=U*H
    L=Y*S
    cols=piv(L.transpose())
    if len(cols)!=n:
        T,w,r=L.transpose().rref()
        assert r==n
        cols=[next(j for j in axis(T) if T[i,j]) for i in range(r)]
    J=take(L,cols,axis(L))
    A,b=J.inv().numer_denom()
    b=int(b)
    if b<0:A=-A;b=-b
    D=S*A
    assert b>0
    I=Z(n,n)
    for i in range(n):I[i,i]=b
    assert J*A==I
    return D,b,cols
def construct(K,m,cap,dest,cmp):
    assert cap==2*K+2*m-7
    start=time.time();raw={};terms={}
    for d in range(cap,comb(m,2)-1,-1):
        S=sl(m,d);idx=[j for j,s in enumerate(S) if s[-1]<=K]
        M=diag(m,d);C=ladder(m,d)[0]
        Y=kernel(C,C.ncols()-C.nrows()).transpose()*M
        T=excitation(m,d)
        assert C*T==Q(C.nrows(),len(S))
        V=Q(Y)*T*Q(Y.transpose())
        P=Y
        for e in range(d+1,cap+1):
            P=P*ladder(m,e)[0]
            if e not in terms:continue
            D,B,h=terms[e]
            R=P*D
            V-=Q(R*B*R.transpose())/(h*m**(e-d)*f(e-d))
        data=right(K,m,d,Y,M)
        if data is not None:
            D,b,J=data
            A,h=V.numer_denom();h=int(h)
            if h<0:A=-A;h=-h
            B=take(A,J,J)
            R=Y*D
            assert R*B*R.transpose()==A*(b*b)
            terms[d]=D,B,h*b*b
            E=take(D,idx,axis(D))
            assert all(D[j,k]==0 for j,s in enumerate(S) if s[-1]>K for k in axis(D))
            N=E*B*E.transpose()
            den=h*b*b;assert den>0 and N==N.transpose()
            raw[d]=[[(int(t)<<108)//den for t in row] for row in N.tolist()]
        else:
            assert V==Q(Y.nrows(),Y.nrows())
            raw[d]=[[0]*len(idx) for _ in idx]
        print('ideal',K,m,d,len(S),len(idx),Y.nrows(),len(data[-1]) if data else 0,time.time()-start,flush=True)
    data=K,m,cap,108,raw
    name=f'core_{K}_{m}_{cap}.bin'
    if cmp!='-':
        with open(Path(cmp)/name,'rb') as file:
            old=pickle.load(file)
        for d in raw:assert old[4][d]==raw[d],d
        assert data==old
    path=Path(dest)/name
    with path.open('xb') as file:pickle.dump(data,file,protocol=5)
    print('ideal proved',K,m,cap,hashlib.sha256(path.read_bytes()).hexdigest(),time.time()-start,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    construct(*map(int,sys.argv[1:4]),*sys.argv[4:])
