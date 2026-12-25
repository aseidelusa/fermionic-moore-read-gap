"""Rebuild the signed test with a new occupation ledger and scaled Ward arrays.
Inputs are the RC1 source, original witness, fresh work directory and worker count.
"""
from pathlib import Path
import hashlib,sys,os,json
from math import comb
from fractions import Fraction as Q
import numpy as np
if not __debug__: raise RuntimeError("Keep assertions enabled")
here=Path(__file__).resolve().parent
repo,original,work=map(lambda x:Path(x).resolve(),sys.argv[1:4])
nt=int(sys.argv[4])
sys.path.insert(0,str(repo))
import joined4 as j
import offdiag
def sha(p):
    with p.open('rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()
def build():
    pin=json.loads((here/'input.json').read_text())
    for k in ['ledger13.json','ward.json','witness.json','updates.npz']:
        assert sha(here/k)==pin[k]
    assert sha(original)==pin['calm17h.npz']=='7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca'
    factors=json.loads((here/'ward.json').read_text())
    assert all(type(t)==int and abs(t)<2**39 for t in factors.values())
    batches={}
    with np.load(here/'updates.npz',allow_pickle=False) as u:
        assert set(u.files)=={'shapes','left','right'}
        shapes=u['shapes']
        left,right=u['left'],u['right']
    assert shapes.ndim==2 and shapes.shape[1]==4 and shapes.dtype==np.int64
    for v in (left,right):
        assert v.dtype==np.float64 and v.ndim==1 and np.isfinite(v).all()
    i=j=0
    for m,e,rows,cols in shapes.tolist():
        assert rows>0 and cols>0
        batches.setdefault(f'u{m}_{e}',[]).append((left[i:i+rows],right[j:j+cols]))
        i+=rows
        j+=cols
    assert i==len(left) and j==len(right)
    print('Separable Ward changes',len(shapes),'on',len(batches),'transitions',flush=True)
    new=work/'adjusted.npz'
    digest=hashlib.sha256()
    with np.load(original,allow_pickle=False) as f:
        assert len(f.files)==len(set(f.files)) and len([k for k in f.files if k.startswith('u')])==640
        assert all(k in f.files and k.startswith('u') for k in factors)
        assert batches.keys()<=set(f.files)
        arrays={}
        for k in f.files:
            X=f[k]
            if k in factors:
                assert X.dtype==np.float64 and X.ndim==2
                X=X*np.float64((2**40+factors[k])/2**40)
            if k in batches:
                assert X.dtype==np.float64 and X.ndim==2
                for l,r in batches[k]:
                    assert X.shape==(len(l),len(r))
                    X+=np.multiply.outer(l,r)
                assert np.isfinite(X).all()
            if k.startswith('u'):
                digest.update((k+'\n').encode('ascii'))
                digest.update(np.ascontiguousarray(X,dtype='<f8').tobytes())
            arrays[k]=X
        assert not new.exists()
        np.savez(new,**arrays)
    print('Reweighted Ward arrays',len(factors),'array digest',digest.hexdigest(),flush=True)
    return new,digest.hexdigest(),pin
if __name__=='__main__':
    new,udigest,pin=build()
    j.potentials(here/'ledger13.json')
    assert j.levhash==pin['ledger13.json'] and not any(j.X)
    assert len(j.D)==16 and len(j.U)==16
    receipt=work/'out'/'signed.res'
    g=Q(17733,10**6)
    assert offdiag.install(j.sh,here)==j.levhash
    j.sh.main(work,new,str(g),nt,receipt,[])
    labels={(m,d) for m in range(3,19) for d in range(comb(m,2),m*17-comb(m,2)+1)}
    assert len(labels)==936
    with receipt.open() as f:
        header=json.loads(next(f));assert header==[sha(new),str(g),936]
        rows=[json.loads(t) for t in f]
    for label,r,b,*_ in rows:
        labels.remove(tuple(label))
        assert r==b==0 or min(r,b)>0
    nonempty=sum(r>0 for _,r,*_ in rows)
    rank=sum(r for _,r,*_ in rows)
    entries=sum(r*(r+1)//2 for _,r,*_ in rows)
    assert not labels and (len(rows),nonempty,rank,entries)==(936,771,196132,81754656)
    info=dict(inputs=pin,adjusted_npz=header[0],ward_arrays=udigest,gamma=str(g),receipt=sha(receipt),
              labels=len(rows),nonempty=nonempty,rank=rank,entries=entries,positive=True)
    (work/'out'/'head.json').write_text(json.dumps(info,indent=2)+'\n')
    print('FULL SIGNED HEAD PASSED',nonempty,rank,entries,flush=True)
