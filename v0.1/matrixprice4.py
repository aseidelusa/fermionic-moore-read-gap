"""Full alternative charge for the direct K=17 objective. Uses the two
original finite payment files only as inputs of arbitrary rational numbers.
Includes no first-stage LP, projection, geometric or PSD code from earlier work."""
from plain4 import *
from functools import cache
from collections import defaultdict
import multiprocessing as mp
import os
@cache
def J(n,r):
    assert 0<=r<=n
    v=[1]
    for _ in range(r):v=mul(v,-1,2)
    for _ in range(n-r):v=mul(v,2,1)
    return v
def coef(n,p,i,j,A,B):
    # Includes the two orders and both sequential metric weights directly.
    D=i+j-p-n;L=j-p;I=i-p
    if D+A+B<0 or j>n:return F()
    den=f(D+A+B)*10**(A+B)
    total=0
    for u in range(max(0,-D),A+B+1):
        V=J(L+u,n-i);W=J(I+u,n-j)
        t=0
        for a in range(max(0,u-B),min(u,A)+1):
            b=u-a
            t+=V[L+b]*W[I+a]*f(I+a)*f(L+b)
        total+=t*(den//(10**u*f(D+u)))
    return F(8,5)*F(3,8)**n*F(5)**p*F(total,den*f(I)*f(L))
def build(data):
    global blocks,Y
    blocks=[];Y=[defaultdict(F),defaultdict(F)]
    X=defaultdict(F);bill=defaultdict(F)
    for i,t,h in data[0]['D']:
        v=F(h);assert 0<=i<=50 and t>=0 and v>=0
        Y[0][i,t]+=v;bill[i]+=v
    for key,h in data[1]['Y'].items():
        i,t=map(int,key.split(','));v=F(h)
        assert 0<=i<=62 and t>=0 and v>=0
        Y[1][i,t]+=v;bill[i]+=v
    for t,h in data[0]['X']+list(data[1]['X'].items()):
        t=int(t);v=F(h);assert t>=0 and v>=0
        X[t]+=v
    for mode,p,R,I,L in data[0]['blocks']:
        assert mode in ('f','g') and p+2*R<=50 and sorted(set(I))==I
        assert len(I)==len(L)>0 and len({len(v) for v in L})==1
        rows=[list(map(F,row)) for row in L]
        cut={}
        for a,i in enumerate(I):
            assert 0<=i<=50 and 0<=i-p<=R
            cut[i]=0 if mode=='g' else R-(i-p)
            def prod(b):return sum(x*y for x,y in zip(rows[a],rows[b],strict=True))
            bill[i]+=prod(a)*sum(F(3**i*comb(i-p+h,h),f(i)*f(i-p)*4**h) for h in range(cut[i]+1))
            for b in range(a+1):
                u=prod(b)
                if u:blocks.append((p,I[b],i,cut[I[b]],cut[i],u))
    excess=F()
    for i,z in bill.items():
        if i in (0,1,2,4):continue
        due=z-sum(x*weight(3,t,i) for t,x in X.items())
        if due>0:excess+=due/weight(3,i+i//3,i)
    return sum(X.values()),excess
def check_n(n):
    D=defaultdict(F)
    if n<=50:
        for p,i,j,a,b,u in blocks:
            if j<=n<=i+j-p+a+b:D[i,j]+=u*coef(n,p,i,j,a,b)
    test(n,Y[int(n>50)],delta[n],True,D)
    return n
def replay(pay,nt):
    global delta
    assert __debug__ and 1<=nt<=int(os.environ['RESEARCH_CPU_BUDGET'])
    data=[json.loads((pay/name).read_text()) for name in ['pay_37_50_fg.json','t53.json']]
    assert (data[0]['d'],data[0]['H'])==(37,50)
    assert (data[1]['d4'],data[1]['d5'],data[1]['end'])==(35,53,62)
    delta={}
    for source,dom in zip(data,[range(7,51),range(51,63)]):
        assert set(source['delta'])==set(map(str,dom))
        delta.update({int(k):F(v) for k,v in source['delta'].items()})
    assert min(delta.values())>=0
    x,u=build(data)
    print('input charge',float(x),float(u),len(blocks),flush=True)
    with mp.get_context('fork').Pool(nt) as pool:
        tests=pool.map(check_n,range(7,63),chunksize=1)
    assert tests==list(range(7,63))
    lost=sum(v*F(5,3)*((n+1)**2//4) for n,v in delta.items())
    n=63
    tail=F(5,24)*n**2*(n+1)**2*F(2,3)**(n-3)/(1-F(2,3)*F(n+1,n)**4)
    p=33
    single=F(32,3)*(p+1)**3*F(1,3)**p/(1-F(1,3)*F(p+2,p+1)**3)
    q=F(ceil((x+u+lost+tail+single)*10**12),10**12)
    print('matrix price',*[float(z) for z in (x,u,lost,tail,single)],q,float(q),flush=True)
    return q
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    q=replay(Path(sys.argv[1]),int(sys.argv[2]))
    if len(sys.argv)>3:assert q<=F(sys.argv[3])
