"""Verify the explicit rational optimum with alternate rotations and binomial expansion."""
from fractions import Fraction as Q
from math import factorial as f,comb, lcm
from pathlib import Path
import json
if not __debug__:raise RuntimeError('Keep assertions enabled.')
here=Path(__file__).resolve().parent
read=lambda name:json.loads((here/name).read_text())
cert=read('optimal-m3.json')
signed=read('ledger13.json')
dat=read('witness.json')
assert not dat['T'] and not dat['P']
H=list(map(Q,cert['h']));assert len(H)==77
Y={int(t):Q(v) for t,v in cert['dual'].items()}
assert max(Y)==53 and min(Y)>=0 and min(Y.values())>0
# Construct all of the actual coefficients of the angular residual.
import offdiag
v,d=offdiag.direct(here,76)
b=[-u for u in v]
for mode,base,R,ind,exp,L in dat['grams']:
    for i,s,vec in zip(ind,exp,L,strict=True):
        norm2=sum(x*x for x in vec)*Q(10)**(-2*s)
        M=0 if mode=='g' else R-i+base
        b[i]+=norm2*Q(3**i,f(i)*f(i-base))*sum(Q(comb(i-base+a,a),4**a) for a in range(M+1))
for i,t,u in dat['D']:b[i]+=Q(u,10**18)
for i,vs in dat['m4'].items():b[int(i)]+=Q(5*sum(vs),4*10**18)
assert all(x>=y for p,(x,y) in enumerate(zip(H,b)) if p not in (0,1,2,4))
# Independent Newton expansion in binom(t+k,k).
den=lcm(*(v.denominator for v in H))
h=[int(v*den) for v in H]
X=[sum(h[p]*3**(76-p)*comb(p,k)*8**k*(-9)**(p-k) for p in range(k,77))for k in range(77)]
assert all(sum(x*comb(t+k,k) for k,x in enumerate(X))>=0 for t in range(158))
assert all(sum(X[k]*comb(158+k,k-j) for k in range(j,77))>=0 for j in range(77))
def r(t,p):
    return Q(3)**(76-p)*sum(comb(p,i)*9**i*(-1)**(p-i)*comb(p+t-i,p)for i in range(min(t,p)+1))
dual=[Q(4,3)-sum(z*r(t,p) for t,z in Y.items()) for p in range(163)]
assert min(dual)>=0 and all(dual[p]==0 for p in [0,1,2,4])
# All absolute binomial summands after 162 decrease, by the formula on the price comparison.
assert sum(y*Q(1,3**86)*sum(8**i*comb(162,i)*comb(t,i)for i in range(t+1))for t,y in Y.items())<Q(4,3)
price=Q(4,3)*sum(H)
assert price==sum(u*v for u,v in zip(dual,b))==Q(cert['price'])
g=Q('0.017733')-Q(sum(signed['D']),signed['den'])-price-Q(cert['R1'])-Q(cert['R2'])
assert g==Q(cert['gap']) and g*10**15//1==21973974496234
print('Second exact check of explicit primal and dual passed. Price and gap in units of 1e-15',price*10**15//1,g*10**15//1)
