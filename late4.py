"""Replacement for the high-n geometric portion of the independently
checked direct-signed proof. Needs the same head as joined4.py.
All comparisons and band choices are exact rationals."""
import joined4 as base
from fractions import Fraction as F
from functools import cache
from math import comb,factorial as f,ceil,isqrt
import json,os,sys
from pathlib import Path
def up(x):
    assert x>=0
    if not x:return F(0)
    m=2**120
    z=F(isqrt(x.numerator*m*m//x.denominator)+1,m)
    assert z*z>=x
    return z
@cache
def norm(j,t):
    assert j in (1,3) and t>=0
    b=t+j
    q=[]
    for i in range((b+1)//2):
        z=sum((-1)**(j-u)*comb(j,u)*comb(t,i-u) for u in range(j+1) if 0<=i-u<=t)
        if z:q.append(F(z*z*f(i)*f(b-i),2**(b-1)*f(j)*f(t)))
    assert sum(q)==1
    L=sum(map(up,q))
    h=F(2,L)
    G=sum(up(v+(h*v/2)**2)+h*v/2 for v in q)
    assert G>=h
    return max(G**2/4,1+(G-h)**2/4)
def need(n):
    a=F(2,3);b=F(5,9);u=(-a)**(n-3)
    x=F(9,4)*u*(a**4-2*(n-1)*a*a*b+comb(n-1,2)*b*b)
    y=F(3,4)*u
    z2=F(27,16)*u*u*b*b*comb(n-1,2)
    if x>0:
        c=F(0);d=max(F(),z2/x-y)
    else:
        e=up(z2)
        c=max(F(),e-x);d=max(F(),e-y)
    assert c>=0 and d>=0 and x+c>=0 and y+d>=0 and (x+c)*(y+d)>=z2
    return {1:c,3:d}
def remainder(n):
    t=F(2,3)*F(n+1,n)**4
    assert t<1 and n>=35
    return F(5,24)*n*n*(n+1)**2*F(2,3)**(n-3)/(1-t)
def bands():
    total=F(0);seen=[]
    for lo,hi in [(63,80),(81,98),(99,120)]:
        grades={n:need(n) for n in range(lo,hi+1)}
        seen.extend(grades)
        for j in (1,3):
            trials=[]
            for t in range(hi-j,2*(lo-j)+9):
                w={n:F(3**(n-j+1)*2**(t-n+j)*comb(t,n-j),5**(t+1)) for n in grades}
                y=max(grades[n][j]/w[n] for n in grades)
                trials.append((y*norm(j,t),t,y))
            c,t,y=min(trials)
            assert y>=0 and c==y*norm(j,t)
            for n in grades:
                r=n-j
                assert 0<=r<=t and y*comb(t,r)*3**(r+1)*2**(t-r)>=grades[n][j]*5**(t+1)
            total+=c
            print('pair band',lo,hi,j,t,float(norm(j,t)),float(c),flush=True)
    assert seen==list(range(63,121))
    return total+remainder(121)
def run(pay,src,gamma,nt,dst):
    assert 1<=nt<=int(os.environ['RESEARCH_CPU_BUDGET'])
    base.potentials(src)
    old=base.price(pay,nt)
    new=bands();oldtail=remainder(63)
    assert 0<=new<oldtail<=old
    fee=F(ceil((old-oldtail+new)*10**12),10**12)
    net=gamma-fee
    bill=dict(ledger=base.levhash,head=str(gamma),previous=str(old),replaced=float(oldtail),new_tail=float(new),
              charge=str(fee),net=str(net),decimal=float(net))
    print('conditional on direct signed head',bill,flush=True)
    dst.write_text(json.dumps(bill,indent=1)+'\n')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    run(Path(sys.argv[1]),Path(sys.argv[2]),F(sys.argv[3]),int(sys.argv[4]),Path(sys.argv[5]))
