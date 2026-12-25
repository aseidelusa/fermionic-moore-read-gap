"""Adversarial second K=17 direct verifier. Lab blocks are a separate input
which must have been freshly synthesized, ideally also cross-checked.
No discovery imports and no original sector, support or sign routines."""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial as fac,comb
from collections import defaultdict
from functools import cache,lru_cache
import ctypes as ct, sys,os,time,json,pickle,hashlib,multiprocessing as mp
from flint import fmpz_mat,nmod_mat
import scipy.linalg as la,numpy as np
K=17
BITS=78
gram=defaultdict(list)
V=ct.c_void_p;N=ct.c_int
def setup(path):
    global c
    c=ct.CDLL(str(path/'shadow4.so'))
    for name,out,types in [('init4',V,[N]),('insert4',None,[V,N,V,N,V]),
                   ('create4',V,[N]),('close4',None,[V]),
                   ('column4',None,[V,N,N,V,V,V,V,V,ct.c_long]),
                   ('output4',N,[V,V,V,V,N,N])]:
        f=getattr(c,name)
        f.restype=out;f.argtypes=types
def masks():
    for x in range(1<<(K+1)):
        m=x.bit_count()
        d=sum(i for i in range(K+1) if x>>i&1)
        gram[m,d].append(x)
def to32(a):
    v=np.asarray(a,dtype=np.int32,order='C')
    if v.size:assert v.min()>=-2**30 and v.max()<2**30
    return v
@cache
def triple(d):
    if d==3:return {7:2}
    # Unit divided coefficients are a common scale times these integers.
    D=defaultdict(int)
    for x,q in triple(d-1).items():
        for j in range(K):
            if (x>>j)&3==1:D[x+(1<<j)]+=(j+1)*q
    assert all(a%(d-3)==0 for a in D.values())
    assert set(D)==set(gram[3,d])
    return {x:a//(d-3) for x,a in D.items()}
@cache
def terms(d):
    return [(x,v,[(x&-x)-1, ((x&(x-1))&-(x&(x-1)))-1,(1<<(x.bit_length()-1))-1]) for x,v in sorted(triple(d).items())]
@lru_cache(maxsize=18)
def gen(k,m,d):
    out=[]
    for e in range(3,min(k+1,d)+1):
        for u in gram[m-3,d-e]:
            if u>=(2<<k):continue
            z=[(x|u,-a if sum((q&u).bit_count() for q in bits)&1 else a)
               for x,a,bits in terms(e) if not x&u]
            if z:out.append(z)
    return out
def loadlab(path,gamma):
    global T
    T=c.init4(K)
    def one(m,d,B):
        S=gram[m,d];l=len(S)
        assert len(B)==l and all(len(r)==l for r in B)
        assert all(B[i][j]==B[j][i] for i in range(l) for j in range(i))
        width=2+max(abs(t).bit_length() for row in B for t in row)//8
        buf=b''.join(bytes([int(t<0)])+abs(t).to_bytes(width-1,'big') for i,row in enumerate(B) for t in row[:i+1])
        S0=to32(S)
        c.insert4(T,l,S0.ctypes.data,width,ct.c_char_p(buf))
    for d in range(3,K+2):
        a=(1-gamma)*Q(2**108*fac(d-3),2*3**(d-3)*(K-1))
        h=[triple(d)[x] for x in gram[3,d]]
        one(3,d,[[a.numerator*p*q//a.denominator for q in h] for p in h])
    for j in range(4,7):
        top=2*K+2*j-7
        loc=path/'out'/f'core_{K}_{j}_{top}.bin'
        with loc.open('rb') as f:k,m,b,p,D=pickle.load(f)
        assert (k,m,b,p)==(K,j,top,108)
        assert sorted(D)==list(range(comb(j,2),top+1))
        for d,B in D.items():one(j,d,B)
        print('core',loc.name,hashlib.sha256(loc.read_bytes()).hexdigest(),flush=True)
def chosen(k,m,d):
    which=meta[f'cols_{k}_{m}_{d}']
    G=gen(k,m,d)
    assert which and len(which)==len(set(which)) and min(which)>=0 and max(which)<len(G)
    return [G[i] for i in which]
def rows(m,d):
    F=gen(K,m,d)
    if not F:return []
    S=gram[m,d];J=meta[f'rows_{m}_{d}']
    H=chosen(K,m,d)
    n=len(J)
    assert n==len(H) and min(J)>=0 and max(J)<len(S) and len(set(J))==n
    L=[S[i] for i in J]
    def dense(X,Y):
        pos={x:i for i,x in enumerate(Y)}
        M=[]
        for col in X:
            z=[0]*len(Y)
            for x,v in col:
                if x in pos:z[pos[x]]+=v
            M.append(z)
        return M
    A=dense(H,L)
    assert nmod_mat(A,1000003).rank()==n or fmpz_mat(A).rank()==n
    if n<min(len(F),len(S)):assert fmpz_mat(dense(F,S)).rank()==n
    return L
def projected(F,where,extend,delta):
    out=[];off=[0]
    top=1<<K
    for col in F:
        for s,v in col:
            if extend:
                if s&top:continue
                s|=top
            if not delta:
                if s in where:out.append((where[s],v))
                continue
            if delta==1:
                mask=(s&~(s>>1))&(top-1)
                while mask:
                    q=mask&-mask;mask^=q
                    if s+q in where:out.append((where[s+q],q.bit_length()*v))
            else:
                mask=(s>>1)&~s
                while mask:
                    q=mask&-mask;mask^=q
                    if s-q in where:out.append((where[s-q],v))
        off.append(len(out))
    assert all(abs(y)<(K+1)**4 for x,y in out) and len(out)<2**29
    return to32(off),to32(out)
def assemble(m,d,L):
    n=len(L);W=c.create4(n)
    where={x:i for i,x in enumerate(L)}
    try:
        for ext in (False,True):
            j=m-int(ext)
            for down in (False,True):
                e=d-K*int(ext)+int(down)
                if (j,e) not in U:continue
                X=U[j,e]
                E=chosen(K-1,j,e-1);H=chosen(K,j,e)
                assert X.shape==(len(E),len(H))
                i,a=projected(E,where,ext,int(not down))
                p,b=projected(H,where,ext,-int(down))
                t=fac(K) if ext else 1
                c.column4(W,len(E),len(H),i.ctypes.data,a.ctypes.data,p.ctypes.data,b.ctypes.data,X.ctypes.data,-t if down else t)
        width=41
        buf=bytearray(width*n*(n+1)//2)
        ix=to32(L)
        addr=ct.addressof(ct.c_char.from_buffer(buf))
        assert c.output4(W,T,ix.ctypes.data,addr,width,BITS)==0
    finally:c.close4(W)
    assert (1+sum(comb(m,j) for j in range(3,7)))*2**BITS < 2**108
    A=[[0]*n for _ in range(n)]
    u=0
    for i in range(n):
        for j in range(i+1):
            a=int.from_bytes(buf[u+1:u+width],'little')
            A[i][j]=A[j][i]=-a if buf[u] else a
            u+=width
        A[i][i]-=3*n
    assert u==len(buf)
    return A
def strong(A):
    n=len(A)
    U=la.cholesky(np.array(A,float)*(2.**-BITS))
    C=la.solve_triangular(U,np.eye(n)*2**32)
    Z=[[round(x) if i<=j else 0 for j,x in enumerate(row)] for i,row in enumerate(C)]
    assert all(row[i]!=0 for i,row in enumerate(Z))
    C=fmpz_mat(Z)
    B=C.transpose()*fmpz_mat(A)*C
    assert B==B.transpose()
    v=min(2*row[i]-sum(map(abs,row)) for i,row in enumerate(B.tolist()))
    assert v>0
    return int(v).bit_length()
def work(g):
    t=time.time();L=rows(*g);t1=time.time()
    if not L:return g,0,0,0,0,0
    B=assemble(*g,L);t2=time.time()
    q=strong(B)
    return g,len(L),q,t1-t,t2-t1,time.time()-t2
def main(path,cert,num,nt,out,labels):
    global meta,U
    start=time.time()
    assert __debug__ and nt<=int(os.environ['RESEARCH_CPU_BUDGET'])
    masks();setup(path);gamma=Q(num)
    digest=hashlib.sha256(cert.read_bytes()).hexdigest()
    with np.load(cert,allow_pickle=False) as f:
        assert int(f['version'])==3 and int(f['K'])==K==int(f['base']) and str(f['mode'])=='full'
        assert tuple(f['head'])==(35,37,39)
        assert len(set(f.files))==len(f.files)
        meta={k:list(map(int,f[k])) for k in f.files if k.startswith(('rows_','cols_'))}
        U={tuple(map(int,k[1:].split('_'))):np.ascontiguousarray(f[k]) for k in f.files if k.startswith('u')}
    for (m,d),X in U.items():
        assert 3<=m<=K+1 and comb(m,2)<d<=m*K-comb(m,2)
        assert X.dtype==np.float64 and X.ndim==2 and np.isfinite(X).all()
    print('alternate',cert.name,str(gamma),digest,len(U),time.time()-start,flush=True)
    loadlab(path,gamma)
    order=sorted([g for g,v in gram.items() if v and g[0]>=3],key=lambda g:-len(gram[g]))
    assert len(order)==936
    if labels:order=[tuple(map(int,l.split(','))) for l in labels]
    found={}
    with out.open('x') as w,mp.get_context('fork').Pool(nt) as pool:
        print(json.dumps([digest,str(gamma),len(order)]),file=w,flush=True)
        for result in pool.imap_unordered(work,order):
            g,n,*_=result
            if labels or len(found)%30==0:print('alternate unit',result,time.time()-start,flush=True)
            print(json.dumps(result),file=w,flush=True)
            assert g not in found
            found[g]=n
        assert set(order)==set(found)
        if not labels:assert sum(n>0 for n in found.values())==771
    print('alternate complete',len(found),sum(n>0 for n in found.values()),time.time()-start,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    main(*map(Path,sys.argv[1:3]),sys.argv[3],int(sys.argv[4]),Path(sys.argv[5]),sys.argv[6:])
