"""Standalone second proof of the signed adjustment. No sector charges,
dynamic maxima, gradient or occupation conjectures enter the PSD implication.
Directly lift all 288 signed four-body potentials. Recompute the modified
payment by a rotation in the opposite direction from sectorprice4."""
import hashlib,os,sys,pickle,time,json
from pathlib import Path
import multiprocessing as mp
from math import comb,factorial as fac,ceil
from fractions import Fraction as Q
from decimal import Decimal,getcontext
import standalone4 as base,shadow4 as sh,matrixprice4 as pay
def potentials(file):
    global U,D,X,levhash
    dat=file.read_bytes()
    levhash=hashlib.sha256(dat).hexdigest()
    a=json.loads(dat)
    assert (a['K'],a['head'])==(17,[35,37,39])
    den=a['den']
    assert type(den)==int and den>0
    def val(v):
        assert type(v)==int
        return Q(v,den)
    D=list(map(val,a['D']))
    X=list(map(val,a['X']))
    U=[list(map(val,r)) for r in a['U']]
    assert len(D)==len(U)==16 and all(len(r)==18 for r in U)
    assert min(X)>=0 and len(X)==119
    print('signed ledger',levhash,'sum d',float(sum(D)),flush=True)
def rot(a,k,p):
    # coefficient from directly expanding the two *laboratory* monomials
    n=a+k
    if p>n:return Q()
    j=sum((-1)**i*comb(a,i)*comb(k,p-i)*Q(3)**(-i)
          for i in range(max(0,p-k),min(p,a)+1))
    return j*j*Q(3**(a+p+1)*fac(p)*fac(n-p),4**(n+1)*fac(a)*fac(k))
def price(folder,nt,redo=True):
    # Charge the whole packet, diagonal and geometric remainder.
    gross=pay.replay(folder,nt) if redo else Q('0.008243269289')
    assert gross==Q('0.008243269289')
    data=[json.loads((folder/name).read_text()) for name in ['pay_37_50_fg.json','t53.json']]
    oldX,excess=pay.build(data)
    # Reconstruct the uncharged single-occupation coefficients.
    w=[Q()]*63
    for p,t,v in data[0]['D']:w[p]+=Q(v)
    for key,v in data[1]['Y'].items():w[int(key.split(',')[0])]+=Q(v)
    for kind,b,r,I,B in data[0]['blocks']:
        for i,R in zip(I,B,strict=True):
            h=i-b
            assert 0<=h<=r
            n=r-h if kind=='f' else 0
            alpha=sum(Q(3**i*fac(h+c),fac(i)*fac(h)**2*fac(c)*4**c) for c in range(n+1))
            w[i]+=alpha*sum(Q(t)**2 for t in R)
    assert all(sum(rot(a,k,i) for i in range(a+k+1))==Q(3,4)
               for a in range(16) for k in range(18))
    top=Q()
    for p,y in enumerate(w):
        if p in [0,1,2,4]:continue
        adjust=sum(U[a][k]*rot(a,k,p) for a in range(16) for k in range(18))
        gap=y-adjust-sum(pay.weight(3,t,p)*v for t,v in enumerate(X))
        if gap>0:top+=gap/pay.weight(3,p+p//3,p)
    # Only an upper rounding of the underlying geometric cost remains.
    q=gross-oldX-excess+sum(X)+top+sum(D)
    charge=Q(ceil(q*10**12),10**12)
    print('signed total',float(gross-oldX-excess),float(sum(X)),float(top),float(sum(D)),str(charge),float(charge),flush=True)
    return charge
def load(path,gamma):
    K=17
    sh.T=sh.c.init4(K)
    def block(m,d,A):
        ab=sh.gram[m,d]
        l=len(ab)
        assert len(A)==l and all(len(r)==l for r in A) and all(A[i][j]==A[j][i] for i in range(l) for j in range(i))
        # shadow4 reads a sign byte followed by width-1 magnitude bytes.
        size=max(abs(x).bit_length() for r in A for x in r)//8+2
        data=b''.join(bytes([int(v<0)])+abs(v).to_bytes(size-1,'big')
                      for i,row in enumerate(A) for v in row[:i+1])
        ids=sh.to32(ab)
        sh.c.insert4(sh.T,l,ids.ctypes.data,size,sh.ct.c_char_p(data))
    for a in range(16):
        d=3+a
        w=(Q(1-gamma,16)+D[a])*Q(2**108*fac(a),2*3**a)
        v=[sh.triple(d)[s] for s in sh.gram[3,d]]
        block(3,d,[[w.numerator*x*y//w.denominator for y in v] for x in v])
    count=0
    for m,b in [(4,35),(5,37),(6,39)]:
        file=path/'out'/f'core_{K}_{m}_{b}.bin'
        with file.open('rb') as f:k,n,t,prec,B=pickle.load(f)
        assert (k,n,t,prec)==(K,m,b,108) and sorted(B)==list(range(comb(m,2),b+1))
        print('baseline',file.name,hashlib.sha256(file.read_bytes()).hexdigest(),flush=True)
        for d,A in B.items():
            if m==4:
                for j in range(18):
                    a=d-3-j
                    if not 0<=a<=15:continue
                    count+=1
                    # Move the appended orbital j to its place on either side.
                    z=-U[a][j]*Q((2**108)*fac(a)*fac(j),2*3**a)
                    v={}
                    for i,s in enumerate(sh.gram[4,d]):
                        if s&(1<<j):
                            v[i]=(-1)**((s>>(j+1)).bit_count())*sh.triple(3+a)[s^(1<<j)]
                    for i,r in v.items():
                        for l,x in v.items():
                            A[i][l]+=z.numerator*r*x//z.denominator
            block(m,d,A)
    # Missing terms have total degree below six. Every corresponding wedge is zero.
    assert count==16*18-6
    assert all(5*sum(comb(m,l) for l in range(3,7))<2**(108-sh.BITS) for m in range(3,19))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def go(cert,ledger,g,cwd,folder,nt,labels):
    now=time.time()
    assert __debug__ and 1<=nt<=int(os.environ['RESEARCH_CPU_BUDGET'])
    potentials(ledger)
    out=cwd/'out'
    gamma=Q(g)
    if not labels:
        assert out.is_dir() and not list(out.iterdir())
        with mp.get_context('fork').Pool(min(3,nt)) as pool:
            assert pool.map(base.synth,[(m,out) for m in [6,5,4]])==[6,5,4]
    sh.loadlab=load
    receipt=out/('signed.partial.'+ledger.stem if labels else 'signed.res')
    sh.main(cwd,cert,str(gamma),nt,receipt,labels)
    q=price(folder,nt,not labels)
    if labels:
        print('pilot no conclusion',float(gamma-q),flush=True)
        return
    jobs={(m,d) for m in range(3,19) for d in range(comb(m,2),17*m-comb(m,2)+1)}
    with receipt.open() as f:
        assert json.loads(next(f))==[sha(cert),str(gamma),936]
        rows=[json.loads(t) for t in f]
    for l,r,d,*_ in rows:
        jobs.remove(tuple(l))
        assert (r==d==0) or min(r,d)>0
    assert not jobs and len(rows)==936 and sum(v[1]>0 for v in rows)==771
    assert sum(v[1]*(v[1]+1)//2 for v in rows)==81754656
    net=gamma-q
    getcontext().prec=40
    info=dict(method='direct-signed',gamma=str(gamma),certificate=sha(cert),ledger=levhash,
          receipt=sha(receipt),charge=str(q),K=17,J=35,labels=936,nonempty=771,
          coefficient=str(net),decimal=str(Decimal(net.numerator)/Decimal(net.denominator)),positive=net>0)
    (out/'signed.json').write_text(json.dumps(info,indent=1)+'\n')
    print('signed direct proof',info,time.time()-now,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    go(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],Path(sys.argv[4]),Path(sys.argv[5]),int(sys.argv[6]),sys.argv[7:])
