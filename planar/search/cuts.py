"""Generate one numerical cut per sector after a successful exact run.
Usage: python cuts.py COMPLETED_WORK_DIRECTORY OUTPUT_NPZ WORKERS
Only use the cores freshly written by the proof workflow.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import assembly as lab, potential, ward
import numpy as np
import scipy.linalg as la
import sys,json,multiprocessing as mp,hashlib,math
base=Path(__file__).resolve().parents[1]
def block(g):
    L,A,labels,arms=lab.load(*g,parts=True)
    S=potential.Sector(A,labels)
    S.add(L,params,scale=1.,lower=True)
    for arm in arms.values():L+=arm
    eig,vec=la.eigh(L,(A@A.T).toarray(),subset_by_index=[0,0],lower=True,check_finite=False)
    y=vec[:,0]
    v=A.T@y
    slope=np.zeros(potential.n+len(keys)+len(amp))
    slope[:potential.n]=S.slopes(v)[0]
    assert abs(slope[:16].sum()-1)<1e-4
    for k,arm in arms.items():slope[potential.n+keys.index(k)]=y@arm@y
    if g in extra:
        j,p,q=extra[g]
        slope[j]=(y@p)*(y@q)
    return g,eig[0],slope
def setup(work):
    global keys,extra,params,amp
    cert=work/'adjusted.npz';build=work/'out'
    receipt=json.loads((build/'head.json').read_text())
    assert receipt['positive'] and receipt['inputs']==json.loads((base/'input.json').read_text())
    for f in (cert,base/'ledger13.json',base/'updates.npz'):
        with f.open('rb') as h:
            assert hashlib.file_digest(h,'sha256').hexdigest()==(receipt['adjusted_npz'] if f==cert else receipt['inputs'][f.name])
    data=json.loads((base/'ledger13.json').read_text())
    assert [tuple(r[:4]) for r in data['off108']]==potential.pairs
    f=math.factorial
    mixed=[C/2**108*math.sqrt(4*3**(a+b)/(f(a)*f(k)*f(b)*f(l)))for a,k,b,l,C in data['off108']]
    params=np.r_[np.array(data['D'])/data['den']+(1-.017733)/16,np.ravel(data['U'])/data['den'],mixed]
    lab.init(cert,build)
    potential.init(build)
    ward.init(cert,build)
    keys=sorted(lab.u)
    amp=np.array(json.loads((base/'search'/'amplitude.json').read_text()))
    with np.load(base/'updates.npz',allow_pickle=False) as h:
        i=j=0; updates=[]
        L,R=h['left'],h['right']
        for (m,e,r,c),u in zip(h['shapes'].tolist(),amp,strict=True):
            updates.append(((m,e),L[i:i+r]/u,R[j:j+c]))
            i+=r;j+=c
        assert (i,j)==(len(L),len(R))
    extra=ward.pack(updates,offset=potential.n+len(keys))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Keep assertions enabled.")
    setup(Path(sys.argv[1]).resolve())
    gs=[g for g in sorted(lab.sectors,key=lambda g:-lab.sectors[g])if lab.sectors[g]]
    with mp.get_context('fork').Pool(int(sys.argv[3])) as pool:
        result=sorted(pool.imap_unordered(block,gs),key=lambda w:w[1])
    assert len(result)==771
    labels,slack,slopes=map(np.array,zip(*result))
    print('Smallest generalized margins, search diagnostics only')
    for g,v in zip(labels[:12],slack):print(*g,'%.10g'%v)
    with open(sys.argv[2],'xb') as dest:
        np.savez_compressed(dest,labels=labels,slack=slack,slopes=slopes,keys=np.array(keys),
                            pairs=np.array(potential.pairs),amplitude=amp)
