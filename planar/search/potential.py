"""Numerical occupation matrices and derivatives for cuts.py."""

import ctypes as ct
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import weakref
import numpy as np
from scipy.sparse import csc_matrix

pairs=[(a,k,b,a+k-b) for a in range(16) for b in range(a+1,16) for k in range(b-a,18)]
n=304+len(pairs)
assert n==1784
here=Path(__file__).resolve().parent


def _kernel(build):
    so=build/'potential.so'
    cpp=here/'potential.cpp'
    if not so.exists() or so.stat().st_mtime_ns<cpp.stat().st_mtime_ns:
        dest=build/f'potential-{os.getpid()}.so'
        subprocess.run(['g++','-std=c++17','-march=native','-O3','-shared','-fPIC',str(cpp),'-o',str(dest)],check=True)
        dest.replace(so)
    lib=ct.CDLL(str(so))
    P,I=ct.c_void_p,ct.c_int
    for name,ret,args in [('make_sector',P,[I,P]),('drop_sector',None,[P]),
                          ('edge_count',I,[P]),('add_potential',None,[P,I]+[P]*5+[ct.c_bool]),
                          ('slopes',None,[P,I,P,P])]:
        f=getattr(lib,name)
        f.argtypes=args
        f.restype=ret
    return lib

def init(build):
    global _lib
    _lib=_kernel(build)

class Sector:
    def __init__(self,A,labels):
        A=csc_matrix(A,dtype=np.float64)
        self.r,self.q=A.shape
        p=np.ascontiguousarray(labels,np.int32).reshape((-1,2))
        if (len(p)!=self.q or self.q>=65536 or self.r>=46340 or
            np.any(p<0) or np.any(p[:,0]>=16) or np.any(p[:,1]>=2**18)):
            raise ValueError('Expected a single sector of RC1 labels')
        self.ptr=np.ascontiguousarray(A.indptr,np.int32)
        self.row=np.ascontiguousarray(A.indices,np.int32)
        self.data=np.ascontiguousarray(A.data,np.float64)
        self._handle=_lib.make_sector(self.q,p.ctypes.data)
        self._release=weakref.finalize(self,_lib.drop_sector,self._handle)
        self.nedges=_lib.edge_count(self._handle)

    def add(self,L,x,scale=1e-6,lower=False):
        """Update a symmetric dense L in place. With lower=True only L's lower triangle is valid."""
        if L.shape!=(self.r,self.r) or L.dtype!=np.float64 or not L.flags.c_contiguous or not L.flags.writeable:
            raise ValueError('L must be a writable C-order float64 sector matrix')
        x=np.ascontiguousarray(x[:n],np.float64)*scale
        if x.shape!=(n,):raise ValueError('Expected a vector of at least %d parameters'%n)
        _lib.add_potential(self._handle,self.r,self.ptr.ctypes.data,self.row.ctypes.data,
                           self.data.ctypes.data,x.ctypes.data,L.ctypes.data,lower)
        return L

    def slopes(self,Y):
        """Return unscaled slopes for columns of Y=A.T@E as a (cuts,n) array."""
        y=np.ascontiguousarray(np.asarray(Y).T,np.float64)
        if y.ndim==1:y=y[None,:]
        if y.ndim!=2 or y.shape[1]!=self.q:raise ValueError('Y must have one row per label')
        out=np.zeros((len(y),n))
        _lib.slopes(self._handle,len(y),y.ctypes.data,out.ctypes.data)
        return out
