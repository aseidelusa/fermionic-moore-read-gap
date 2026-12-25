#!/usr/bin/env python3
"""Independent integer characteristic polynomial test on the same central blocks."""
import sys
from small_flux import central, require
from flint import fmpz_poly

def check(L, N, K):
    M,D,_ = central(L,N)
    n = M.nrows()
    coeff = M.charpoly().coeffs()
    k = next(i for i,x in enumerate(coeff) if x)
    r = n-k
    # If positive eigenvalues of M are mu then polynomial = product(y + K*mu - D).
    p = fmpz_poly([c*(-K)**(r-i) for i,c in enumerate(coeff[k:])])
    translated = p(fmpz_poly([-D,1]))
    require(translated.degree()==r and all(c>0 for c in translated.coeffs()), "coefficient check")
    return n,r,k

def main():
    Lmax = int(sys.argv[1]) if len(sys.argv)>1 else 12
    K = int(sys.argv[2]) if len(sys.argv)>2 else 50
    require(Lmax>=2 and K>0,"arguments")
    print(f"Testing {K} H^2 >= H by central weight characteristic polynomials")
    print(" L   N   dim   rank   nullity",flush=True)
    results=[]
    for L in range(2,Lmax+1):
        for N in range(3,L+2):
            row = L,N,*check(L,N,K)
            print("%2d  %2d  %4d   %4d   %4d" % row,flush=True)
            results.append(row)
    print(f"PASS  L=2..{Lmax}  N=3..L+1  sectors={len(results)}  "
          f"dim={sum(x[2] for x in results)}  maxdim={max(x[2] for x in results)}  "
          f"rank={sum(x[3] for x in results)}  nullity={sum(x[4] for x in results)}")
    print(f"Every positive eigenvalue exceeds 1/{K}. For N<3 the Hamiltonian vanishes.")

if __name__ == '__main__':
    main()
