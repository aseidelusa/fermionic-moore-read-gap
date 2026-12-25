"""Floating-point RC1 laboratory blocks for numerical optimization.

L,A,labels,W = load(m,d)
A[:,i] is the unit-normalized physical trimer with spectator mask R,
restricted to RC1 pivot rows, for labels[i] == (a,R). L contains the
three lifted cores of masses 4–6 only, and W the symmetric Ward term.
With z[i]=(1-gamma)/16 + D[a] - sum(U[a,k] for k in R), test
L + W + (A.multiply(z) @ A.T).toarray() on every nonempty sector.
Call init() before forking to share the input arrays between workers.
"""
from pathlib import Path
import ctypes as ct
import json, os, pickle, subprocess
import numpy as np
from scipy.sparse import csc_matrix

HERE=Path(__file__).resolve().parent
sectors={}
V,N=ct.c_void_p,ct.c_int
_c=None
meta={}
u={}
def init(cert, cores):
    """Compile the search kernel if needed and preload all blocks."""
    global _c,meta,u
    sectors.update({tuple(g):r for g,r,*_ in map(json.loads,(cores/'signed.res').read_text().splitlines()[1:])})
    so=cores/'matrix.so'; cpp=HERE/'matrix.cpp'
    if not so.exists() or so.stat().st_mtime<cpp.stat().st_mtime:
        tmp=cores/f'matrix-{os.getpid()}.so'
        subprocess.run(['g++','-std=c++17','-march=native','-O3','-shared','-fPIC',str(cpp),'-o',str(tmp)],check=True)
        tmp.replace(so)
    c=ct.CDLL(str(so))
    for name,ret,args in [
      ('setup_lab',None,[]),('set_core',None,[N,N,N,V]),
      ('create_sector',V,[N,N,N,V]),('free_sector',None,[V]),('read_frame',None,[V]*6),
      ('lift_cores',None,[V,V]),('add_ward',None,[V,V,N,N,N,N,N,V,N,V,V]),('finish_ward',None,[V,V])]:
        fn=getattr(c,name);fn.restype=ret;fn.argtypes=args
    c.setup_lab()
    for m,b in [(4,35),(5,37),(6,39)]:
        with (Path(cores)/f'core_17_{m}_{b}.bin').open('rb') as file:
            k,m0,b0,bits,blocks=pickle.load(file)
        assert (k,m0,b0,bits)==(17,m,b,108)
        for d,op in blocks.items():
            y=np.asarray(op,dtype=np.float64,order='C')*2.**-bits
            assert y.shape==(len(op),len(op))
            c.set_core(m,d,len(op),y.ctypes.data)
    with np.load(cert,allow_pickle=False) as f:
        assert int(f['K'])==17 and int(f['version'])==3 and tuple(f['head'])==(35,37,39)
        meta={k:np.ascontiguousarray(f[k],np.int32) for k in f.files if k.startswith(('cols_','rows_'))}
        u={tuple(map(int,k[1:].split('_'))):np.ascontiguousarray(f[k],np.float64) for k in f.files if k.startswith('u')}
    _c=c

def load(m,d,parts=False):
    """Return the four arrays L, A, labels, W. See module docstring."""
    n=sectors[m,d]
    L=np.zeros((n,n));W=np.zeros_like(L)
    if not n:return L,csc_matrix((0,0)),[],W
    if _c is None:raise RuntimeError("Initialize first.")
    rows=meta[f'rows_{m}_{d}']
    assert len(rows)==n
    b=_c.create_sector(m,d,n,rows.ctypes.data)
    try:
        lens=(N*2)()
        labels,offsets,indices=(ct.POINTER(N)() for _ in range(3))
        data=ct.POINTER(ct.c_double)()
        _c.read_frame(b,lens,*map(ct.byref,(labels,offsets,indices,data)))
        q,k=lens
        arr=np.ctypeslib.as_array
        labels=list(zip(*arr(labels,(q,2)).T.tolist()))
        A=csc_matrix((arr(data,(k,)),arr(indices,(k,)),arr(offsets,(q+1,))),shape=(n,q),copy=True)
        _c.lift_cores(b,L.ctypes.data)
        arms={}
        for ext in (0,1):
            j=m-ext
            for down in (0,1):
                e=d-17*ext+down
                if (j,e) not in u:continue
                X=u[j,e]
                low=meta[f'cols_16_{j}_{e-1}'];high=meta[f'cols_17_{j}_{e}']
                assert X.shape==(low.size,high.size)
                V=np.zeros_like(L) if parts else W
                _c.add_ward(b,V.ctypes.data,j,e,ext,down,len(low),low.ctypes.data,len(high),high.ctypes.data,X.ctypes.data)
                if parts:
                    _c.finish_ward(b,V.ctypes.data)
                    arms[j,e]=V
        if parts:return L,A,labels,arms
        _c.finish_ward(b,W.ctypes.data)
    finally:_c.free_sector(b)
    return L,A,labels,W
