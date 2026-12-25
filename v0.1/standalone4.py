"""One independent end-to-end check of the direct 18-orbital implication.
Only source dependencies are ideal4, shadow4 and matrixprice4 with plain4.
Regenerates every intrinsic operator, then the full PSD tests, then the charge."""
import os,sys,time,json,hashlib,multiprocessing as mp
from pathlib import Path
from math import comb
from fractions import Fraction
from decimal import Decimal,getcontext
import ideal4,shadow4,matrixprice4
def synth(task):
    m,path=task
    ideal4.construct(17,m,27+2*m,path,'-')
    return m
def run(cert,gamma,cwd,pay,nt):
    if not __debug__:raise RuntimeError('run with assertions enabled')
    assert 1<=nt<=int(os.environ['RESEARCH_CPU_BUDGET'])
    g=Fraction(gamma);start=time.time()
    out=cwd/'out'
    assert out.is_dir() and not list(out.iterdir())
    fp=hashlib.sha256(cert.read_bytes()).hexdigest()
    print('start',fp,str(g),nt,flush=True)
    with mp.get_context('fork').Pool(min(3,nt)) as pool:
        assert pool.map(synth,[(m,out) for m in [6,5,4]])==[6,5,4]
    print('operators',time.time()-start,flush=True)
    rec=out/'alternate.res'
    shadow4.main(cwd,cert,str(g),nt,rec,[])
    labels={(n,j) for n in range(3,19) for j in range(comb(n,2),17*n-comb(n,2)+1)}
    assert len(labels)==936
    rows=entries=count=0
    with rec.open() as f:
        assert json.loads(next(f))==[fp,str(g),936]
        for line in f:
            a,n,t,*_=json.loads(line)
            labels.remove(tuple(a))
            assert (n==t==0) or (n>0 and t>0)
            count+=int(n>0)
            rows+=n
            entries+=n*(n+1)//2
    assert not labels and count==771 and rows==196132 and entries==81754656
    print('head passed',count,rows,entries,time.time()-start,flush=True)
    z=matrixprice4.replay(pay,nt)
    assert z==Fraction('0.008243269289')
    c=g-z
    getcontext().prec=40
    info=dict(certificate=fp,K=17,caps=[35,37,39],J=35,labels=936,nonempty=count,
        rows=rows,entries=entries,gamma=str(g),charge=str(z),hidden='0',coefficient=str(c),
        decimal=str(Decimal(c.numerator)/Decimal(c.denominator)),positive=bool(c>0))
    (out/'standalone.json').write_text(json.dumps(info,indent=1)+'\n')
    print('standalone check',info,time.time()-start,flush=True)
if __name__=='__main__':
    run(Path(sys.argv[1]),sys.argv[2],Path(sys.argv[3]),Path(sys.argv[4]),int(sys.argv[5]))
