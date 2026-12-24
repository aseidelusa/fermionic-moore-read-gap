"""Independent exact exchange proof for the 18-orbital DIRECT head.
One price for all unmeasured exchanges. No numerical solver or old modules."""
from fractions import Fraction as F
from math import comb,factorial as f,lcm,ceil
from flint import fmpz_mat as Z
from pathlib import Path
import sys,json
def weight(m,t,j):
    return F(comb(t,j)*m**(j+1),(m+1)**(t+1)) if 0<=j<=t else F(0)
def mul(v,a,b):
    return [a*x+b*y for x,y in zip(v+[0],[0]+v)]
def rotation(n,a):
    q=[1]
    for _ in range(a):q=mul(q,-5,3)
    for _ in range(n-a):q=mul(q,1,1)
    return q
def test(n,Y,delta,blank,packet=None):
    modes=list(range(1,n+1,2));s=len(modes)
    P=Z([rotation(n,a) for a in modes]).transpose()
    h=[15**a*f(n-a)*f(a) for a in modes]
    k=[F(f(j)*f(n-j)*5**j*3**(n-j),8**n) for j in range(n+1)]
    # Verify isometry. All signs follow the polynomial axes in the note.
    def diag(v):
        A=Z(len(v),len(v))
        for i,x in enumerate(v):A[i,i]=x
        return A
    assert P.transpose()*diag([int(z*8**n) for z in k])*P==diag(h)*8**n
    A=F(2,3);b=F(5,9);u=(-A)**(n-3)
    x=h[0]*F(9,4)*u*(A**4-2*(n-1)*A*A*b+comb(n-1,2)*b*b)
    z=h[1]*F(3,4)*u
    y=-F(5,4)*225*f(n-1)*u
    assert y*y==F(27,16)*b*b*comb(n-1,2)*u*u*h[0]*h[1]
    D=[F(0)]*(n+1)
    for (p,t),v in Y.items():
        if p<=n:D[p]+=v*weight(4,t,n-p)
    W=[2*a*b for a,b in zip(k,D)]
    if n<35:x=y=z=F(0)
    extra=[] if packet is None else list(packet.values())
    den=lcm(*(v.denominator for v in W+[x,y,z,delta]+extra))
    D0=diag([int(v*den) for v in W])
    if packet:
        for (i,j),v in packet.items():
            assert i<=j<=n
            D0[i,j]+=int(v*den)
            if i<j:D0[j,i]+=int(v*den)
    G=P.transpose()*D0*P+diag(h)*int(delta*den)
    G[0,0]+=int(x*den);G[1,1]+=int(z*den);G[0,1]+=int(y*den);G[1,0]+=int(y*den)
    if blank:
        H=Z([P.tolist()[p] for p in (0,1,2,4)])
        V,d=H.nullspace()
        if not d:
            assert H.rank()==s
            return
        V=Z([r[:d] for r in V.tolist()])
        assert d+H.rank()==s and H*V==Z(4,d) and V.rank()==d
        G=V.transpose()*G*V
    assert G==G.transpose()
    assert all(a>=0 for a in (-G).charpoly().coeffs()),n
def check(data,blank=True,echo=True):
    H=data['end']
    assert (data['d4'],data['d5'])==(35,37) and 49<=H<=90
    Y={tuple(map(int,k.split(','))):F(v) for k,v in data['Y'].items()}
    X={int(k):F(v) for k,v in data['X'].items()}
    delta={int(k):F(v) for k,v in data['delta'].items()}
    assert set(delta)==set(range(35,H+1)) and min(delta.values())>=0
    assert all(0<=i<=H and t>=0 and v>=0 for (i,t),v in Y.items())
    assert all(t>=0 and v>=0 for t,v in X.items())
    for n in range(35,H+1):test(n,Y,delta[n],blank)
    pad=F(0)
    for p in range(H+1):
        if blank and p in (0,1,2,4):continue
        ask=sum(v for (k,t),v in Y.items() if k==p)
        give=sum(weight(3,t,p)*v for t,v in X.items())
        if give<ask:pad+=(ask-give)/weight(3,p+p//3,p)
    # |K(n)| <= n^2/2 (2/3)^(n-3) from the row sums, n>=35.
    # count <= 5 (n+1)^2/12. Include the whole adverse single tail.
    n=H+1
    r=F(2,3)*F(n+1,n)**4
    assert r<1
    pair=F(5,24)*n*n*(n+1)**2*F(2,3)**(n-3)/(1-r)
    p=33
    one=F(32,3)*(p+1)**3*F(1,3)**p/(1-F(1,3)*F(p+2,p+1)**3)
    lost=sum(F(5,3)*((n+1)**2//4)*v for n,v in delta.items())
    terms=[sum(X.values()),pad,lost,pair,one]
    q=F(ceil(sum(terms)*10**12),10**12)
    if echo:print('standalone price',H,'zeros',blank,*map(float,terms),q,float(q),flush=True)
    return q
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    for p in sys.argv[1:]:
        v=json.loads(Path(p).read_text())
        check(v,v.get('zeros',True))
