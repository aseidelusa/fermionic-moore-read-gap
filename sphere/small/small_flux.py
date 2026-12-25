#!/usr/bin/env python3
"""Exact small-flux Moore--Read inequality on the sphere, all particle counts.

Usage: python small_flux.py [--max-L 17] [--jobs 3] [--denominator 50]
Requires python-flint and numpy. Numpy only proposes an integer congruence.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key] = "1"
from argparse import ArgumentParser
from itertools import combinations
from math import comb, gcd, lcm, prod
from multiprocessing import Pool
import numpy as np
from flint import fmpz_mat, ctx

ctx.threads = 1


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def central(L, N):
    """Return integer M=D*H in basis f_k=sqrt(binomial(L,k))*e_k and metric g."""
    A = 3 * L - 6
    B = L * comb(L, 2)
    D = B * lcm(*(comb(A, a) for a in range(A + 1)))
    C = [comb(L, i) for i in range(L + 1)]
    orbitals = range(L + 1)
    triples = [[] for a in range(A + 1)]
    for i,j,k in combinations(orbitals, 3):
        a = i+j+k-3
        u = (j-i)*(k-i)*(k-j)//2
        triples[a].append(((i,j,k), u, C[i]*C[j]*C[k]))
    for a, group in enumerate(triples):
        require(sum(u*u*g for _,u,g in group) == B*comb(A,a), "trimer norm")

    degree = L*N // 2
    states = [s for s in combinations(orbitals,N) if sum(s) == degree]
    metric = [prod(C[i] for i in s) for s in states]
    index = {s:i for i,s in enumerate(states)}
    M = [[0]*len(states) for _ in states]
    for rest in combinations(orbitals,N-3):
        a = degree-sum(rest)-3
        if not 0 <= a <= A:
            continue
        column = []
        for S,u,g in triples[a]:
            if set(S).isdisjoint(rest):
                i = index[tuple(sorted(S+rest))]
                sign = (-1)**sum(x>y for x in S for y in rest)
                column.append((i,sign*u,g))
        scale = D//(B*comb(A,a))
        for i,ui,_ in column:
            for j,uj,gj in column:
                M[i][j] += scale*ui*uj*gj

    divisor = gcd(D, *(x for row in M for x in row))
    M = fmpz_mat([[x//divisor for x in row] for row in M])
    return M, D//divisor, metric


def proposal(S, r):
    """Propose r coordinate rows by pivoted Cholesky, then an integer basis."""
    n = S.nrows()
    arr = np.array(S.tolist(), dtype=float)
    norm = np.sqrt(np.maximum(np.diag(arr),1))
    arr = arr/norm[:,None]/norm[None,:]
    if r == n:
        keep = list(range(n))
    else:
        keep = []
        work = arr.copy()
        for _ in range(r):
            i = int(np.argmax(np.diag(work)))
            keep.append(i)
            u = work[:,i]/np.sqrt(work[i,i])
            work -= np.outer(u,u)
            work[i,i] = -1
    block = arr[np.ix_(keep,keep)]
    upper = np.linalg.inv(np.linalg.cholesky(block).T)
    upper /= norm[keep,None]
    upper /= np.max(np.abs(upper),axis=0)
    C = fmpz_mat(np.rint(np.triu(upper)*2**56).astype(np.int64).tolist())
    return keep, C


def positive(S, r):
    """Check exactly that S has an r-dimensional strictly positive subspace."""
    require(S == S.transpose(), "symmetry")
    if r == 0:
        require(S.is_zero(), "rank zero")
        return
    keep,C = proposal(S,r)
    require(len(set(keep)) == r and min(keep)>=0 and max(keep)<S.nrows(),"rows")
    require(C.nrows()==r and C.ncols()==r, "shape")
    require(all(C[i,i] and all(C[i,j]==0 for j in range(i)) for i in range(r)), "triangular")
    block = fmpz_mat([[S[i,j] for j in keep] for i in keep])
    check = C.transpose()*block*C
    # If needed a second exact diagonal congruence balances the integer columns.
    rows = check.tolist()
    if all(row[i] > sum(abs(v) for j,v in enumerate(row) if i!=j) for i,row in enumerate(rows)):
        return
    bits = [int(check[i,i]).bit_length()//2 for i in range(r)]
    shifts = [max(bits)-b for b in bits]
    for i,row in enumerate(rows):
        require((row[i]<<shifts[i]) > sum(abs(v)<<shifts[j] for j,v in enumerate(row) if i!=j), "dominance")


def verify(case):
    L,N,K = case
    M,D,g = central(L,N)
    n = M.nrows()
    r = M.rank()
    GM = fmpz_mat([[g[i]*x for x in row] for i,row in enumerate(M.tolist())])
    require(GM==GM.transpose(), "weighted symmetry")
    S = K*(GM*M)-D*GM
    # S = G (K M - D I) M, hence rank(S) <= rank(M) = r.
    # A strictly positive r-dimensional subspace excludes any negative eigenvalue.
    positive(S,r)
    return L,N,n,r,n-r


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--max-L",type=int,default=17)
    p.add_argument("--denominator",type=int,default=50)
    p.add_argument("--jobs",type=int,default=1)
    opts = p.parse_args()
    require(opts.max_L>=2 and opts.denominator>0 and opts.jobs>0, "arguments")
    cases = [(L,N,opts.denominator) for L in range(2,opts.max_L+1) for N in range(3,L+2)]
    print(f"Testing {opts.denominator} H^2 >= H on the central weight at each L,N")
    print(" L   N   dim   rank   nullity",flush=True)
    results=[]
    with Pool(opts.jobs) as pool:
        for row in pool.imap(verify,cases):
            print("%2d  %2d  %4d   %4d   %4d" % row,flush=True)
            results.append(row)
    require(len(results)==len(cases),"cases")
    print(f"PASS  L=2..{opts.max_L}  N=3..L+1  sectors={len(results)}  "
          f"dim={sum(x[2] for x in results)}  maxdim={max(x[2] for x in results)}  "
          f"rank={sum(x[3] for x in results)}  nullity={sum(x[4] for x in results)}")
    print(f"Every positive eigenvalue exceeds 1/{opts.denominator}. For N<3 the Hamiltonian vanishes.")


if __name__ == "__main__":
    main()
