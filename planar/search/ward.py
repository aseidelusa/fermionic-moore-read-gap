"""Rank-one Ward modifications in RC1 multiplier coordinates, search only.

init() before forking. directions((m,d),y) for y.T@(A@A.T)@y == 1 returns
(key,left,right) triples with additive change np.outer(left,right) to u[key].
arms(key,left,right) returns all nonempty receiving physical pivot blocks g
mapped to (p,q), representing (outer(p,q)+outer(q,p))/2. It also supports
paired matrices of column vectors. Apply amplitudes in consistent units.
"""
from pathlib import Path
import ctypes as ct,os,subprocess
from functools import lru_cache
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu, cg, LinearOperator

HERE=Path(__file__).resolve().parent
CERT=None
V,N=ct.c_void_p,ct.c_int
_c=None
meta={}
keys=set()

def init(cert,build):
    global _c
    so=build/'ward_kernel.so'; cpp=HERE/'ward.cpp'
    if not so.exists() or so.stat().st_mtime<max(cpp.stat().st_mtime,(HERE/'matrix.cpp').stat().st_mtime):
        tmp=build/f'ward-{os.getpid()}.so'
        subprocess.run(['g++','-std=c++17','-march=native','-O3','-shared','-fPIC',str(cpp),'-o',str(tmp)],check=True)
        tmp.replace(so)
    c=ct.CDLL(str(so))
    for name,ret,args in [('setup_lab',None,[]),('make_columns',V,[N]*6+[V,N]+[V]*6),('end_columns',None,[V]),('ward_count',N,[N]*3),('make_ladder',V,[N]*3+[V]*4)]:
        fn=getattr(c,name);fn.restype=ret;fn.argtypes=args
    c.setup_lab()
    with np.load(cert,allow_pickle=False) as f:
        assert int(f['K'])==17 and int(f['version'])==3
        meta.clear();keys.clear()
        meta.update((k,np.ascontiguousarray(f[k],np.int32)) for k in f.files if k.startswith(('cols_','rows_')))
        keys.update(tuple(map(int,k[1:].split('_'))) for k in f.files if k.startswith('u'))
    _c=c
    columns.cache_clear();factor.cache_clear();ladder.cache_clear()

@lru_cache(48)
def columns(key,ext,down,high,full=False):
    """Normalized frame operator at the requested end; raw-column scales."""
    m,e=key
    idx=meta[f'rows_{m+ext}_{e+17*ext-down}']
    sel=meta[f'cols_{16+high}_{m}_{e-1+high}']
    if full:sel=np.arange(_c.ward_count(m,e,high),dtype=np.int32)
    scale=np.empty(len(sel))
    nnz=N();rows=ct.POINTER(N)();ptr=ct.POINTER(N)();values=ct.POINTER(ct.c_double)()
    obj=_c.make_columns(m,e,ext,down,high,len(idx),idx.ctypes.data,len(sel),sel.ctypes.data,*map(ct.byref,(nnz,rows,ptr,values)),scale.ctypes.data)
    try:
        if not nnz.value:return csc_matrix((len(idx),len(sel))),scale
        arr=np.ctypeslib.as_array
        mat=csc_matrix((arr(values,(nnz.value,)),arr(rows,(nnz.value,)),arr(ptr,(len(sel)+1,))),shape=(len(idx),len(sel)),copy=True)
        return mat,scale
    finally:_c.end_columns(obj)

def links(g):
    if _c is None:raise RuntimeError("Call init(cert,build) first.")
    m,d=g
    for ext in (0,1):
        for down in (0,1):
            key=m-ext,d-17*ext+down
            if key in keys:yield key,ext,down

@lru_cache(12)
def factor(key,high):
    """Use the unshifted frame in an unappended block to choose coordinates."""
    A,s=columns(key,0,1-high,high)
    if A.shape[0]==A.shape[1]:
        lu=splu(A)
        def solve(y):return lu.solve(y)
    else:
        lu=splu((A.T@A).tocsc())
        def solve(y):
            x=lu.solve(A.T@y)
            x+=lu.solve(A.T@(y-A@x))
            return x
    return solve
def compress(key,high,x):
    allcols,_=columns(key,0,1-high,high,True)
    return factor(key,high)(allcols@x)

@lru_cache(12)
def ladder(key,high):
    dims=(N*3)();rows=ct.POINTER(N)();ptr=ct.POINTER(N)();values=ct.POINTER(ct.c_double)()
    obj=_c.make_ladder(*key,high,dims,*map(ct.byref,(rows,ptr,values)))
    try:
        nnz,n,m=dims
        if not nnz:return csc_matrix((n,m))
        arr=np.ctypeslib.as_array
        return csc_matrix((arr(values,(nnz,)),arr(rows,(nnz,)),arr(ptr,(m+1,))),shape=(n,m),copy=True)
    finally:_c.end_columns(obj)
def smooth(key,high,x,mu):
    """Damp large ladder components in the redundant trimer frame."""
    if mu is None:return x
    B=ladder(key,high)
    def op(v):return v+B.T@(B@v)/mu
    return cg(LinearOperator((len(x),len(x)),matvec=op,dtype=x.dtype),x,maxiter=28,rtol=1e-7)[0]

def deflate(key,high,g,a,active,delta,full):
    Z=[]
    for ext in (0,1):
        for down in (0,1):
            h=key[0]+ext,key[1]+17*ext-down
            if h not in active:continue
            P,_=columns(key,ext,down,high,full)
            C=P.T@active[h]
            if C.ndim==1:C=C[:,None]
            for z in C.T:
                if z@z<1e-15:continue
                z=z/np.linalg.norm(z)
                if h==g and abs(a@z)>.99999*np.linalg.norm(a):continue
                Z.append(z)
    if not Z:return a
    Z=np.stack(Z,axis=1)
    return a-Z@np.linalg.solve(Z.T@Z+np.eye(len(Z.T))*delta,Z.T@a)

def directions(g,y,*,full=False,clip=0.,protect=None,ridge=.01,mu=None):
    """Build complete Ward dyads from a physical generalized eigenvector.

    By default each update has unit derivative at y. clip>0 limits the
    coefficient norm to 1/clip in normalized generator coordinates. For
    repeated QPs, clip=1 controls spillover from nearly inaccessible modes.
    full=True uses all trimer generators before converting the factors back
    to the chosen RC1 columns by sparse solves. protect maps adjacent sector
    labels to vectors (or column matrices) to deflate; ridge must be positive.
    mu>0 optionally damps the collective ladder, and implies full=True.
    """
    if mu is not None:
        if mu<=0:raise ValueError('mu must be positive')
        full=True
    if ridge<=0 or clip<0:raise ValueError('invalid regularization')
    updates=[]
    for key,ext,down in links(g):
        P,s=columns(key,ext,down,0,full)
        Q,t=columns(key,ext,down,1,full)
        a=P.T@y;b=Q.T@y
        if (a@a)*(b@b)<=1e-12:continue
        if protect:
            c=deflate(key,0,g,a,protect,ridge,full)
            d=deflate(key,1,g,b,protect,ridge,full)
        else:c=a;d=b
        if mu is not None:
            c=smooth(key,0,c,mu)
            d=smooth(key,1,d,mu)
        cost=np.linalg.norm(c)*np.linalg.norm(d)
        denom=(a@c)*(b@d)
        if abs(denom)<=1e-10*cost:continue
        scale=min(1.,abs(denom)/(clip*cost)) if clip else 1.
        if full:
            A,s=columns(key,ext,down,0)
            B,t=columns(key,ext,down,1)
            l=compress(key,0,c);u=compress(key,1,d)
            if (np.linalg.norm(A@l-P@c)>1e-8*np.linalg.norm(c) or
                    np.linalg.norm(B@u-Q@d)>1e-8*np.linalg.norm(d)):
                raise ArithmeticError(f'compression residual at {key}')
        else:l,u=c,d
        updates.append((key,s*(l/(a@c)),t*(u*((1-2*down)*scale/(b@d)))))
    return updates

def arms(key,left,right):
    if _c is None:raise RuntimeError("Call init(cert,build) first.")
    m,e=key
    out={}
    for ext in (0,1):
        for down in (0,1):
            g=m+ext,e+17*ext-down
            if not len(meta.get('rows_%d_%d'%g,())):continue
            P,s=columns(key,ext,down,0);Q,t=columns(key,ext,down,1)
            if not P.nnz or not Q.nnz:continue
            p=P@((left.T/s).T)
            q=Q@((right.T/t).T)
            if down:q=-q
            out[g]=(p,q)
    return out

def grouped(updates):
    """Column factors and coefficient indices in transition order."""
    groups={}
    for i,(key,l,r) in enumerate(updates):
        groups.setdefault(key,[]).append((i,l,r))
    for key,items in groups.items():
        ids,L,R=zip(*items)
        yield key,np.array(ids),np.column_stack(L),np.column_stack(R)

def pack(updates,offset=0):
    """Return {sector:(coefficient_indices,P,Q)} for a complete search."""
    out={}
    for key,ids,L,R in grouped(updates):
        for h,(P,Q) in arms(key,L,R).items():
            out.setdefault(h,[]).append((ids+offset,P,Q))
    for h,x in out.items():
        j,P,Q=zip(*x)
        out[h]=np.concatenate(j),np.hstack(P),np.hstack(Q)
    return out

def revise(u,updates,amplitudes):
    """Mutate a {(m,e):u_matrix} dict, in absolute units before truncation.

    For deterministic evaluation the additive corrections are accumulated
    in list order, in binary64, into copies of the scaled source arrays.
    """
    for (key,l,r),z in zip(updates,amplitudes,strict=True):
        if z:
            v=u[key]
            assert len(l)==v.shape[0] and len(r)==v.shape[1] and v.dtype==np.float64
            v += np.outer(l*float(z),r)
    return u
