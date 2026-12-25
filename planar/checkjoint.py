"""Price verification for the reoptimized lab. Run verify.sh for the complete implication."""
from pathlib import Path
from fractions import Fraction as F
import coherent_tail
from math import factorial as f,comb,ceil
from multiprocessing import get_context
import mobius,rdcheck as o,json,sys,hashlib
if not __debug__:raise RuntimeError('Assertions must be enabled.')

def readGrams(grams,M):
    costs=[F()]*(M+1); packets=[]
    for mode,p,R,I,sc,B in grams:
        assert mode in ('f','g') and type(p)==type(R)==int and p+2*R<=M
        assert len(I)==len(sc)==len(B)>0 and sorted(set(I))==I
        assert len({len(row) for row in B})==1
        V=[]
        levels=[]
        for i,s,r in zip(I,sc,B):
            assert type(i)==type(s)==int and all(type(a)==int for a in r)
            assert 0<=i<=M and 0<=i-p<=R
            V.append([a*F(10)**(-s) for a in r])
            levels.append(range(i-p,1+(R if mode=='f' else i-p)))
        for row,(i,u,di) in enumerate(zip(I,V,levels)):
            costs[i]+=sum(a*a for a in u)*sum(F(3**i*f(d),f(i)*f(i-p)**2*f(d-i+p)*4**(d-i+p)) for d in di)
            for j,v,dj in zip(I[:row+1],V[:row+1],levels[:row+1]):
                z=sum(a*b for a,b in zip(u,v))
                if z:packets.append((i,j,p,di,dj,z))
    return costs,packets

def expminus(x):
    x=F(x)
    assert 0<=x<=100
    w=sum(x**i/f(i) for i in range(201))
    return 1/(w+2*x**201/f(201)),1/w

def verify(src,path,nt):
    pin=json.loads((src/'input.json').read_bytes())
    gap=pin['gap_trillionths']
    assert type(gap) is int and gap>0
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==pin['witness.json']
    dat=json.loads(raw)
    assert hashlib.sha256((src/'ledger13.json').read_bytes()).hexdigest()==pin['ledger13.json']
    M=len(dat['m3'])-1
    assert M==76 and nt>=1
    v,corr=o.load(src,M)
    costs,packets=readGrams(dat['grams'],M)
    print('witness',path.name,'M',M,'packets',len(dat['grams']),'terms',len(packets),flush=True)
    assert all(type(x)==int for x in dat['m3'])
    ds={}
    for k,V in dat['m4'].items():
        i=int(k)
        assert 0<=i<=M and i not in ds and len(V)==M+1-i
        assert all(type(x)==int for x in V)
        ds[i]=[F(x,10**18) for x in V]
        costs[i]+=mobius.certified(4,ds[i])
    caps=[]
    for i,t,u in dat['D']:
        assert type(i)==type(t)==type(u)==int and 0<=i<=M and t>=0 and u>=0
        caps.append((i,t,F(u,10**18)))
        costs[i]+=caps[-1][2]
    a=[F(x,10**18) for x in dat['m3']]
    assert len(a)==M+1
    price=mobius.certified(3,a)
    dweight=alpha=F()
    assert dat.get('T',{})=={}
    paircost=[F()]*(M+1)
    for name,u in dat.get('P',{}).items():
        x=int(name)
        assert 22<=x<=60 and type(u)==int and u>=0
        z=F(u,10**16)
        m=F(3*x,2)
        def poisup(j):
            w=expminus(m)[1]*m**j/f(j)
            return F(ceil(w*10**25),10**25)
        gamma=poisup(33)/2
        alpha+=z*gamma
        dweight+=z*poisup(m//1)/2
        price+=z*(1+2*gamma)
        L=expminus(x)[0]
        for t in range(108):
            P=L*F(x**t,f(t))*F(((t-x)**2-t)**2,2*x*x)
            P=F((P*10**26)//1,10**26)
            for p in range(min(t+1,M+1)):
                a[p]+=z*P*o.beta(3,t,p)
        y=F(6*x,5)
        w=F(3,5)*z*expminus(y)[0]
        for n in range(7,M+1):
            paircost[n]+=w*y**(n-1)/f(n-1)
    paircost=[F(z*10**24//1,10**24) for z in paircost]
    for p in range(33):
        a[p]+=alpha*F(8*p*p-12*p+1,(-3)**p)
    excess=sum(max(0,costs[p]-v[p]-a[p])/o.beta(3,p+p//3,p) for p in range(M+1) if p not in (0,1,2,4))
    single=F(32*34**3,3**34)/(1-F(35**3,3*34**3))
    late=coherent_tail.remainder(M+1)
    net=(F(17733,10**6)-corr-price-excess-late)/(1+alpha)-single
    retained=(1-dweight)/(1+alpha)
    print('alpha, beta',o.asdec(alpha),o.asdec(dweight))
    print('polynomial mass three',o.asdec(mobius.certified(3,[F(x,10**18) for x in dat['m3']])))
    print('combined charge, rounding correction, late tail, single',*(o.asdec(e) for e in (price,excess,late,single)))
    print('Preliminary amounts, units 1e-12. Occupation',ceil(price*10**12),'excess',ceil(excess*10**12),'gap',net*10**12//1,flush=True)
    order=sorted(range(7,M+1),key=lambda n:-sum(max(i,j)<=n<=di[-1]+dj[-1]+p for i,j,p,di,dj,z in packets))
    results=[]
    with get_context('fork').Pool(nt) as pool:
        for x in pool.imap_unordered(o.worker,[(n,caps,packets,ds,paircost) for n in order]):
            results.append(x)
            print(x,flush=True)
    assert sorted(x[0] for x in results)==list(range(7,M+1))
    assert sum(x[1] for x in results)==sum(x[2] for x in results)=={62:757,76:1191}[M]
    assert 0<=dweight<1
    assert net*10**12//1==gap and retained==1 and not excess
    print('Matrices',len(results),'positive pivots',sum(r for n,d,r in results))
    print('Verified gap, units 1e-12',net*10**12//1)
    print('Retained D >=35, units 1e-12',retained*10**12//1)
if __name__=='__main__': verify(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
