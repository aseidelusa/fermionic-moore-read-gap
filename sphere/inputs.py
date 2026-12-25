"""Small rational norm checks supplementary to the planar positive certificate.

Run with the extracted mixed-occupation package and its completed trusted
verification work directory. The latter contains trusted pickle files.
"""
import sys,hashlib,json,pickle
from pathlib import Path
from math import comb,factorial as f,prod,isqrt
from fractions import Fraction as F
from itertools import combinations
import numpy as np
if not __debug__:raise RuntimeError("Keep Python assertions enabled.")
p,w=[Path(x).resolve() for x in sys.argv[1:]]
def sha(path):
    with path.open('rb')as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
data=json.loads((w/'out'/'head.json').read_bytes())
assert data['positive'] and data['inputs']==json.loads((p/'input.json').read_bytes())
assert data['adjusted_npz']==sha(w/'adjusted.npz')
assert sha(w/'out'/'signed.res')==data['receipt']
assert data['inputs']['ledger13.json']=='3bdba9245c7c87b7c09145b2f37e9f2e7f7aa9f716b6da8d81346680b5f199af'
assert data['inputs']['witness.json']=='cee1e446bee368f9432b0f3cf18f30377cd1349eb6cb263b8560af821b3c745b'
for k in ('ledger13.json','witness.json'):assert sha(p/k)==data['inputs'][k]
sys.path.insert(0,str(p))
from checkjoint import readGrams
def get(name):return json.loads((p/name).read_text())
a=get('ledger13.json')
def sqrtup(x):
    return F(1+isqrt((x*10**60)//1),10**30)
u=sum(abs(x) for row in a['U'] for x in row)*F(1,a['den'])
for i,k,j,l,c in a['off108']:
    u+=2*abs(c)*sqrtup(F(4*3**(i+j),f(i)*f(k)*f(j)*f(l)))/2**108
d=sum(abs(x) for x in a['D'])*F(1,a['den'])
assert d<1 and u<1
print('d, U',float(d),float(u))
cert=get('witness.json'); h=[F(x) for x in get('optimal-m3.json')['h']]
cost,_=readGrams(cert['grams'],76)
assert sum(cost)<F(6,1000) and sum(map(abs,h))<1
assert sum(abs(x) for arr in cert['m4'].values() for x in arr)<10**18
assert sum(abs(u) for i,t,u in cert['D'])<10**18 and max(t for i,t,u in cert['D'])<=76
assert len(h)==77 and all(0<=i<=76 and i-b<=R<=76 and b+2*R<=76
        for _,b,R,I,*_ in cert['grams'] for i in I)
assert all(0<=int(k)<=76 for k in cert['m4'])
pairs=max(sum(R+b-i+1 for i in I) for _,b,R,I,*_ in cert['grams'])
assert pairs<=666
print('packets',float(sum(cost)), 'maximum number of pairs',pairs)
# Exact value of sum_t (t+1)**6 [z^t] Lambda_m(W).
# Expand at z=1 in powers of z-1, and use the falling factorial basis.
def sixth(m,poly):
    coef=[1,63,301,350,140,21,1]
    assert all((t+1)**6==sum(c*f(k)*comb(t,k) for k,c in enumerate(coef)) for t in range(7))
    powers=[sum(comb(j,r)*v for j,v in enumerate(poly)) for r in range(7)]
    return sum(c*f(k)*F(m+1,m)*sum(powers[r]*(m+1)**r*comb(k,r)
         for r in range(k+1))/(m-1)**k for k,c in enumerate(coef))
a3=sixth(3,h)
a4=sum(2*(int(i)+1)*sixth(4,[F(x,10**18) for x in a]) for i,a in cert['m4'].items())
assert 0<=a3 and 0<=a4 and a3+a4<3*10**7
print('sixth moments, mass 3 and weighted mass 4',float(a3),float(a4))
print('price, mass 4, D',float(sum(map(abs,h))),sum(abs(x)for arr in cert['m4'].values()for x in arr)/1e18,sum(abs(u)for i,t,u in cert['D'])/1e18)
def det(B):
    if len(B)==0:return F(1)
    return sum((-1)**i*x*det([r[:i]+r[i+1:]for r in B[1:]])for i,x in enumerate(B[0]))
def gram(n):
    # Gram of free rows of the odd-pair isometry up to diagonal similarity.
    modes=range(1,n+1,2); free=[0,1,2,4]
    K=lambda r:F(3,40)**n*5**(n-r)*F(1,3)**r*f(r)*f(n-r)
    H=lambda i:15**i*f(i)*f(n-i)
    B={(k,i):sum((-1)**(i-z)*comb(i,z)*comb(n-i,k-z)*5**(k-z+i)*3**z
                 for z in range(max(0,k+i-n),min(i,k)+1))for k in free for i in modes}
    return [[K(k)*sum(F(B[k,i]*B[l,i],H(i))for i in modes)for l in free]for k in free]
small=F(1)
for n in range(7,77):
    B=gram(n)
    for r in range(4,0,-1):
        v=max(det([[B[i][j] for j in I]for i in I])for I in combinations(range(4),r))
        if v:
            assert v>0
            small=min(small,v)
            break
    else:raise AssertionError
assert small>F(1,100)
print('row minors',float(small))
masks={};g={}
for S in range(1<<18):
    if S.bit_count()>6:continue
    arr=[i for i in range(18)if S>>i&1];g[S]=prod(f(i)for i in arr)
    masks.setdefault((len(arr),sum(arr)),[]).append(S)
for m,cap in [(4,35),(5,37),(6,39)]:
    file=w/'out'/f'core_17_{m}_{cap}.bin'
    assert sha(file) in ((p/'receipt'/'cores.log').read_text())
    K,m0,t,b,blocks=pickle.loads(file.read_bytes())
    assert (K,m0,t,b)==(17,m,cap,108)
    largest=0
    for degree,B in blocks.items():
        row=masks[m,degree];assert len(row)==len(B)
        denom=[isqrt(g[s]) for s in row]
        for s,values in zip(denom,B,strict=True):
            total=sum((abs(x)+y)//y for x,y in zip(values,denom,strict=True))
            largest=max(largest,(total+s-1)//s)
    assert largest < 20*2**108
    print('core',m,'row sum bound',float(F(largest,2**108)))
# In divided coordinates the integer generator for tag a wedged with R
# represents sqrt(2*3**a/(a!*g[R])) times the physical normalized input.
for S in range(1<<18):
    if S.bit_count()<=6:continue
    arr=[i for i in range(18)if S>>i&1];g[S]=prod(f(i)for i in arr)
    masks.setdefault((len(arr),sum(arr)),[]).append(S)
def scale(K,m,d,ids):
    Q=[]
    for e in range(3,min(K+1,d)+1):
        a=e-3
        for S in masks.get((m-3,d-e),[]):
            if S>=2<<K or not any(not S&T for T in masks[3,e]):continue
            x=F(2*3**a,f(a)*g[S])
            q=(x.numerator.bit_length()-x.denominator.bit_length()+2)//2
            assert F(2)**(2*q)>=x
            Q.append(q)
    return np.array(Q,dtype=np.int32)[ids]
bound=F(); size=0
digest=hashlib.sha256()
with np.load(w/'adjusted.npz',allow_pickle=False)as fl:
    for key in fl.files:
        if not key.startswith('u'):continue
        m,e=map(int,key[1:].split('_'))
        x=fl[key]
        digest.update((key+'\n').encode('ascii'))
        digest.update(np.ascontiguousarray(x,dtype='<f8').tobytes())
        assert x.dtype==np.float64 and np.isfinite(x).all()
        l=scale(16,m,e-1,fl[f'cols_16_{m}_{e-1}'])
        r=scale(17,m,e,fl[f'cols_17_{m}_{e}'])
        assert x.shape==(len(l),len(r))
        # Exact exponent bound for binary64, remains valid after truncation.
        ex=np.frexp(x)[1]+l[:,None]+r[None,:]
        if x.size:
            bound+=x.size*F(2)**int(ex.max())
            size+=x.size
assert digest.hexdigest()==data['ward_arrays']=='0473e5f11a179dff5414f1d3d618fa9ce3fa7f38aa622230bda8538d6d344037'
assert bound<10**11 and size==81045153
print('Ward coefficient count, upper bound',size,float(bound))
