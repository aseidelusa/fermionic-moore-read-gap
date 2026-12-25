"""Finite arithmetic for a polynomial of occupation prices.

For a mass-m center and a polynomial W(x)=sum a_p x^p, the required
test is nonnegativity of every Taylor coefficient of
    (m*m-1)/(m*(m-z)) W((m*z-1)/(m-z)).
If this holds, sum a_p s_p <= ((m+1)/m) W(1) ||F||^2.
The proof uses the crossed creation row on F.
"""
from fractions import Fraction as F
from functools import cache
from math import lcm,ceil

@cache
def rows(m,P):
    """Constraint rows after strictly positive rescaling.
    For t < 2P+4 these are the individual Taylor coefficients.
    The remaining P constraints are Newton coefficients at t=2P+4.
    """
    assert type(m)==int and m>1 and type(P)==int and P>0
    T=2*P+4
    prev=[0]*P
    B=[]
    for t in range(T+P):
        # r_p = [z^t] (m^2 z - 1)^p / (1-z)^(p+1).
        r=[1]
        for p in range(1,P):
            r.append(m*m*prev[p-1]-r[-1]+prev[p])
        B.append(tuple(x*m**(P-1-p) for p,x in enumerate(r)))
        prev=r
    out=B[:T]
    for _ in range(P):
        out.append(B[T])
        B=B[:T]+[tuple(x-y for x,y in zip(u,v)) for u,v in zip(B[T+1:],B[T:-1])]
    return tuple(out)

def certified(m,W):
    """Check the inverse weights and return the exact rational cost."""
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    assert W and all(isinstance(x,(F,int)) for x in W)
    den=lcm(*(x.denominator for x in W))
    a=[int(x*den) for x in W]
    for row in rows(m,len(a)):
        assert sum(r*x for r,x in zip(row,a))>=0
    return F(m+1,m)*sum(W)

def repair(m,W,scale=10**18):
    """Round upwards and add the smallest uniform integer offset
    satisfying all rows above. No floating point values are accepted.
    """
    assert W and all(isinstance(x,(F,int)) for x in W)
    a=[ceil(x*scale) for x in W]
    pad=0
    for row in rows(m,len(a)):
        u=sum(r*x for r,x in zip(row,a))
        if u<0:
            assert sum(row)>0
            pad=max(pad,ceil(F(-u,sum(row))))
    b=[F(x+pad,scale) for x in a]
    assert all(z>=x for z,x in zip(b,W))
    return b,certified(m,b)
