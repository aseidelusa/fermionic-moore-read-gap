"""Cross-check real NPZ coefficients by direct Slater sums and exact Bareiss pivots.

Usage: python3 -B spotcheck.py CHECKOUT RUN_DIRECTORY ADJUSTED_NPZ [m,d ...]
RUN_DIRECTORY must contain shadow4.so and the three freshly generated
out/core_17_*.bin files. Only run on trusted verifier sources and fresh cores.
The external NPZ is read lazily. This secondary check covers a principal submatrix of each
positive-rank sector. Optional labels restrict it to a smoke test.
"""
import os
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import prod,factorial as f,comb
from pathlib import Path
import pickle,sys,numpy as np,json,hashlib
import offdiag
if not __debug__:raise RuntimeError("Enable assertions.")
root,fresh,cert=map(lambda x:Path(x).resolve(),sys.argv[1:4])
sys.path.insert(0,str(root))
import shadow4 as sh
here=Path(__file__).resolve().parent
with cert.open('rb') as reader:
    h=hashlib.sha256()
    for buf in iter(lambda:reader.read(1<<20),b''): h.update(buf)
report=(fresh/'out/signed.res').read_bytes()
header,*rows=map(json.loads,report.splitlines())
assert header[0]==h.hexdigest() and header[2]==len(rows)==936
g=Q(header[1])
head=json.loads((fresh/'out/head.json').read_bytes())
assert head['positive'] and head['adjusted_npz']==h.hexdigest()
assert Q(head['gamma'])==g and head['receipt']==hashlib.sha256(report).hexdigest()
print('Verified witness digest',h.hexdigest(),flush=True)
q=1<<108
reference=(root/'verification.txt').read_text()
raw=(here/'ledger13.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()==head['inputs']['ledger13.json']
ledger=json.loads(raw)
mixed={}
for a,k,b,j,c in ledger['off108']:
    assert a+k==b+j and k>j
    mixed[a+k+3,k,j]=mixed[b+j+3,j,k]=c
assert len(mixed)==2*len(ledger['off108'])
def mask(P):return sum(1<<i for i in P)
def metric(P):return prod(f(i) for i in P)
def nu(P):return prod(b-a for a,b in combinations(P,2))
def sign(A,B):return (-1)**sum(i>j for i in A for j in B)
def remove(X,S):return tuple(x for x in X if x not in S)
@cache
def groups(k,m):
    by=defaultdict(list)
    for s in combinations(range(k+1),m):by[sum(s)].append(s)
    for v in by.values():v.sort(key=mask)
    return by
def configs(k,m,d):return groups(k,m).get(d,[])
@cache
def ix(m,d):return {a:i for i,a in enumerate(configs(17,m,d))}
lab={}
for m in [4,5,6]:
    file=fresh/'out'/('core_17_%d_%d.bin'%(m,27+2*m))
    assert hashlib.sha256(file.read_bytes()).hexdigest() in reference
    _,_,_,_,blocks=pickle.loads(file.read_bytes())
    lab[m]=blocks
@cache
def wedged(S):
    # Move the distinguished orbital to the front; the three
    # transpositions relative to appending cancel between the two legs.
    return [(k,(-1)**i*nu(S[:i]+S[i+1:])) for i,k in enumerate(S)]
def normal(S,T):
    l=len(S)
    d=sum(S)
    if l==3:
        a=d-3
        if a>15:return 0
        c=Q(1-g,16)+Q(ledger['D'][a],ledger['den'])
        return (q*c*nu(S)*nu(T)*f(a))//(2*3**a)
    if d>27+2*l:return 0
    z=lab[l][d][ix(l,d)[S]][ix(l,d)[T]]
    if l==4:
        for a in set(S).intersection(T):
            t=d-a-3
            if not 0<=t<=15:continue
            c=Q(-ledger['U'][t][a],ledger['den'])
            x=remove(S,[a]);y=remove(T,[a])
            z+=(q*c*nu(x)*nu(y)*sign([a],x)*sign([a],y)*f(a)*f(t))//(2*3**t)
        z-=sum(x*y*mixed.get((d,k,j),0) for k,x in wedged(S) for j,y in wedged(T))
    return z
def baseline(S,T):
    total=0
    for l in range(3,min(6,len(S))+1):
        for u in combinations(set(S).intersection(T),len(S)-l):
            if sum(S)-sum(u)>(18 if l==3 else 27+2*l):continue
            A=remove(S,u);B=remove(T,u)
            total+=sign(u,A)*sign(u,B)*metric(u)*normal(A,B)
    return total
def frames(k,m,d):
    result=[]
    for e in range(3,k+2):
        for active in configs(k,m-3,d-e):
            h={tuple(sorted(P+active)):nu(P)*sign(P,active)
               for P in configs(k,3,e) if set(active).isdisjoint(P)}
            if h:result.append(h)
    return result
def shift(W,d):
    Z=defaultdict(int)
    for T,c in W.items():
        for i,y in enumerate(T):
            if y+d not in T and 0<=y+d<=17:
                Z[T[:i]+(y+d,)+T[i+1:]]+=c*(y+1 if d==1 else 1)
    return {k:v for k,v in Z.items() if v}
def append(W):return {S+(17,):v for S,v in W.items() if 17 not in S}
def exponent(S):return (metric(S).bit_length()+1)//2
def pivots(A):
    # Symmetric fraction-free Gaussian elimination. Every new diagonal pivot
    # is the corresponding leading principal minor of the original matrix.
    M=[list(r) for r in A]
    prev=1
    for k in range(len(A)):
        p=M[k][k]
        assert p>0,(k,p)
        for i in range(k+1,len(A)):
            for j in range(k+1,i+1):
                n,r=divmod(M[i][j]*p-M[i][k]*M[j][k],prev)
                assert not r
                M[i][j]=n
        prev=p
    return prev.bit_length()
def matcols(k,m,d,idx,labels,ext,direction):
    # Recreate the frame by wedging the explicit Vandermonde triples.
    cols=frames(k,m,d)
    inv=defaultdict(list)
    for i,u in enumerate(idx):
        col=cols[u]
        if ext:col=append(col)
        if direction:col=shift(col,direction)
        for s,v in col.items():
            if s in labels:inv[s].append((i,v))
    return inv
def independent_minor(cols,rows):
    # Test the chosen projection by elimination over a different prime.
    p=1000000007
    A=[[c.get(s,0)%p for s in rows] for c in cols]
    assert len(A)==len(rows)
    for i in range(len(A)):
        j=next(a for a in range(i,len(A)) if A[a][i])
        A[i],A[j]=A[j],A[i]
        v=pow(A[i][i],-1,p)
        for j in range(i+1,len(A)):
            if A[j][i]:
                q=A[j][i]*v%p
                A[j]=[(a-q*b)%p for a,b in zip(A[j],A[i])]
def audit(m,d,sample=None):
    allkeys=configs(17,m,d)
    picks=list(map(int,source[f'rows_{m}_{d}']))
    rank=len(picks)
    assert rank==ranks[m,d]
    used=picks if sample is None else [picks[i*(rank-1)//(sample-1)] for i in range(sample)]
    P=[allkeys[i] for i in used]
    assert len(set(P))==len(P)
    if sample is None:
        ff=frames(17,m,d)
        idx=list(map(int,source[f'cols_17_{m}_{d}']))
        independent_minor([ff[z] for z in idx],P)
    W=defaultdict(int)
    sh.meta={};sh.U={}
    counts=0
    for ext in [False,True]:
        for down in [False,True]:
            n=m-int(ext);e=d-17*int(ext)+int(down)
            name=f'u{n}_{e}'
            if name not in keys: continue
            counts+=1
            low=f'cols_16_{n}_{e-1}';high=f'cols_17_{n}_{e}'
            ai=list(map(int,source[low]));bi=list(map(int,source[high]))
            sh.meta[low]=ai;sh.meta[high]=bi
            X=np.ascontiguousarray(source[name])
            assert X.shape==(len(ai),len(bi)) and X.dtype==np.float64
            sh.U[n,e]=X
            L=matcols(16,n,e-1,ai,set(P),ext,0 if down else 1)
            R=matcols(17,n,e,bi,set(P),ext,-1 if down else 0)
            factor=(-1 if down else 1)*(f(17) if ext else 1)
            # Compute each Ward coefficient by Python integer-ratio conversion.
            for s,h in L.items():
                for t,k in R.items():
                    c=sum(x*y*int(Q(float(X[i,j]))*q) for i,x in h for j,y in k)
                    W[s,t]+=c*factor;W[t,s]+=c*factor
    # Compare reduced rows only for the large block spot checks, correcting
    # the safety shift to the rank of the full sector in that case.
    ref=sh.assemble(m,d,list(map(mask,P)))
    sh.gen.cache_clear()
    A=[]
    for i,s in enumerate(P):
        row=[]
        for j,t in enumerate(P[:i+1]):
            val=W[s,t]+2*baseline(s,t)
            scaled=val//(1<<(109-78+exponent(s)+exponent(t)))
            assert scaled-3*len(P)*(i==j)==ref[i][j],(m,d,i,j)
            row.append(scaled-3*rank*(i==j))
        A.append(row)
    bits=pivots(A)
    text=f'sector {m} {d} rank {rank} tested {len(P)} arms {counts} det-bits {bits}'
    with output_lock:
        print(text, flush=True)
    return len(P)*(len(P)+1)//2
sh.masks()
sh.setup(fresh)
assert offdiag.install(sh,here)==head['inputs']['ledger13.json']
sh.loadlab(fresh,g)
ranks={tuple(r[0]):r[1] for r in rows}
assert len(ranks)==936 and ranks=={tuple(r[0]):r[1] for r in map(json.loads,(root/'signed.res').read_text().splitlines()[1:])}
def cutoff(m):
    return 80 if m<=5 else 69 if m==6 else 32 if m==7 else 12
full=[(m,d) for (m,d),r in sorted(ranks.items()) if 0<r<=cutoff(m)]
extra=[(m,d) for (m,d),r in sorted(ranks.items()) if r>cutoff(m)]
assert len(full+extra)==len(set(full+extra))==771
def take_n(m,d):return 12 if ranks[m,d]>=1400 else 6
def init_worker():
    global source,keys
    source=np.load(cert,allow_pickle=False)
    keys=set(source.files)
def job(label):
    m,d=label
    return label,audit(m,d,None if label in full else take_n(m,d))
if __name__=='__main__':
    from multiprocessing import get_context
    if sys.argv[4:]:
        subset={tuple(map(int,x.split(','))) for x in sys.argv[4:]}
        assert subset and subset<=set(full+extra)
        full=[r for r in full if r in subset]
        extra=[r for r in extra if r in subset]
        print('Restricted Slater audit',sorted(subset),flush=True)
    output_lock=get_context('fork').Lock()
    with get_context('fork').Pool(int(os.environ.get('CHECK_WORKERS','1')),initializer=init_worker) as pool:
        results=dict(pool.imap_unordered(job,sorted(full+extra,key=lambda g:-ranks[g])))
    assert set(results)==set(full+extra)
    total=sum(results[r] for r in full)
    extra_count=sum(results[r] for r in extra)
    print('FULL',len(full),'blocks',total,'triangular entries',sum(ranks[k] for k in full),'positive pivots',flush=True)
    print('SUBMATRICES',len(extra),'blocks',extra_count,'triangular entries',sum(take_n(*k) for k in extra),'positive pivots',flush=True)
    print('COMBINED',len(full)+len(extra),'labels',total+extra_count,'entries',flush=True)
