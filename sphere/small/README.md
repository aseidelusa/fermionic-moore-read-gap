# Exact small-flux spherical checks

The tests use Python 3.10 or later, python-flint and NumPy. The recorded run used python-flint 0.9.0 and NumPy 2.3.5. Run in this directory with these packages on the Python path.

```sh
python small_flux.py --max-L 17 --jobs 3 --denominator 50
python small_flux.py --max-L 17 --jobs 3 --denominator 3
python charpoly.py 12 50
```

The corresponding outputs are `small_flux.log`, `third.log` and `charpoly.log`. Both congruence tests were replayed in full through flux 17, covering all 136 sector labels apiece. The checks cover every allowed particle count. For zero, one or two electrons the Hamiltonian vanishes.

## Why the central weight suffices

Each spectral subspace of the rotationally invariant Hamiltonian is a sum of irreducible SU(2) representations with the same central parity as the particle space. Every such representation contains the weight of degree floor(NL/2). Thus this block contains every eigenvalue. Multiplicities reported in the logs are for this block.

## Integer Hamiltonian

Use the orthogonal basis f_k equal to the normalized orbital times the square root of binomial(L,k). Its metric is binomial(L,k). The generator increasing k acts by (k+1) times the next basis element. Applying its a-th divided power to the determinant 012 gives coordinates (j-i)(k-i)(k-j)/2 on triples i<j<k with i+j+k=a+3. Indeed the determinant of the three binomial functions of orders 0,1,2 gives this Vandermonde factor. The squared norm is B binomial(A,a), where A=3L-6 and B=L binomial(L,2), checked separately at every level.

For each common spectator determinant, add the outer product of these coordinates with the shuffle signs, weighting the input by the triple metric and dividing by the squared norm. A common denominator D gives the integer matrix M=D H. The product G M is symmetric, with G the diagonal Slater metric.

## Positivity test

With denominator K the tested matrix S is G(K M^2-D M), representing D^2 times the form K H^2-H. Its rank is at most the exact FLINT rank r of M. NumPy proposes r distinct rows and a triangular integer matrix C from a scaled inverse Cholesky factor. Every acceptance test uses integers. If needed, a second diagonal congruence by powers of two balances the column scales. The exponent for a diagonal entry is the maximum half bit length minus the half bit length of that entry, rounding both half lengths down. The congruence of the selected principal block by C must have strictly positive diagonal and strict row diagonal dominance. This proves that S has at least r positive eigenvalues and therefore no negative ones. In particular no positive eigenvalue of H equals 1/K.

The second script uses the same integer Hamiltonian and a separate spectral check. It divides the characteristic polynomial of M by its full power of x, then shifts and scales the polynomial to obtain the product of y+K mu-D over positive eigenvalues mu of M. Strictly positive coefficients exclude roots at every nonnegative y. This gives the same strict bound without computing ranks, choosing a submatrix or using floating-point proposals.
