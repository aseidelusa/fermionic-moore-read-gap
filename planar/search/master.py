"""One linearized joint search step. Its output is not a PSD certificate."""
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial as f
import sys,os,json,math
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
import checkjoint as cj, mobius,rdcheck as o
def rot(a,k,p):
    n=a+k
    if p>n:return F(0)
    v=sum(comb(a,i)*comb(k,p-i)*F(-1,3)**i for i in range(max(p-k,0),min(p,a)+1))
    return F(3**(1+p+a)*comb(n,a),4**(n+1)*comb(n,p))*v*v
def main():
    source,output=map(Path,sys.argv[1:3])
    radius=float(sys.argv[3]) if len(sys.argv)>3 else 2.
    assert radius>0
    with np.load(source,allow_pickle=False) as a:
        slack=a['slack']; A=a['slopes']; keys=a['keys']; pairs=a['pairs']; amp=a['amplitude']
    assert len(slack)==771 and A.shape==(771,304+len(pairs)+len(keys)+len(amp))
    dim=A.shape[1]
    data=json.loads((root/'witness.json').read_text())
    w,_=cj.readGrams(data['grams'],76)
    for i,t,u in data['D']:w[i]+=F(u,10**18)
    for i,z in data['m4'].items():w[int(i)]+=mobius.certified(4,[F(x,10**18) for x in z])
    v,d=o.load(root,76)
    # Variables are changes in d, U and relative Ward scalings followed by absolute occupation prices.
    # All variables use 1e-6 units. The moment constraints are rescaled by positive row factors.
    rhs=1e6*np.array([float(q-r) for q,r in zip(w,v)])
    B=np.zeros((77,dim))
    B[:33,16:304]=np.array([[rot(a,k,p)for a in range(16) for k in range(18)]for p in range(33)],float)
    def O(a,k,p):
        n=a+k
        if p>n:return 0.
        t=sum((-1)**i*comb(a,i)*comb(k,p-i)*3**(a-i) for i in range(max(p-k,0),min(p,a)+1))
        return t*math.sqrt(3**(p-a+1)*comb(n,a)/(4**(n+1)*comb(n,p)))
    for i,(a,k,b,l) in enumerate(pairs.tolist()):
        B[:33,304+i]=[2*O(a,k,p)*O(b,l,p) for p in range(33)]
    I=[p for p in range(77) if p not in (0,1,2,4)]
    R=np.array(mobius.rows(3,77),float)
    R/=np.abs(R).max(axis=1)[:,None]
    C=sp.bmat([[sp.csr_matrix(-A),None],[sp.csr_matrix(-B[I]),-sp.eye(77,format='csr')[I]],[None,sp.csr_matrix(-R)]],format='csr')
    charge=np.r_[np.ones(16),np.zeros(dim-16),np.full(77,4/3)]
    r=linprog(charge,A_ub=C,b_ub=np.r_[slack*1e6-.05,-rhs[I],np.zeros(len(R))],bounds=[(-radius,radius)]*dim+[(None,None)]*77,method='highs-ds',options={'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
    assert r.success,r.message
    z=r.x*1e-6
    print('Numerical proposal only. Each sector needs a new eigenvector scan and exact check.')
    print('Active laboratory inequalities',int((r.ineqlin.residual[:771]<1e-6).sum()))
    with output.open('xb') as fp:
        np.savez(fp,delta_d=z[:16],delta_U=z[16:304].reshape((16,18)),ward_keys=keys,
                 pairs=pairs,delta_off=z[304:1784],relative_ward_change=z[1784:1784+len(keys)],
                 delta_amplitude=z[1784+len(keys):dim],amplitude=amp,mass_three=z[dim:])
if __name__=='__main__':main()
