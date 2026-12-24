# From spectator columns to an integer positivity test

**Alexander Seidel and Xiang Tang**

The [proof](THEOREM.md) needs laboratory operators with prescribed center traces and a certificate that their corrected sum is positive. The first part uses exact rational arithmetic. For the second, the verifier encloses rounding errors and proves strict diagonal dominance after an integer congruence.

## Intrinsic targets

Write $g(S)=\prod_{k\in S}k!$. For each ordered Slater configuration $S$ use divided coordinates, so that a column entry $q_S$ corresponds to the physical amplitude $q_S/\sqrt{g(S)}$. A dyad then carries one inverse square root on each side. In these coordinates center lowering, without the mass normalization, has coefficient one for each allowed lowering of an orbital. Raising orbital $i$ has coefficient $i+1$.

Let $T$ be an increasing triple of orbital indices and $\nu(T)=\prod_{i<j\in T}(j-i)$. At center level $t=\sum T-3$ the normalized trimer column is

$$
\nu(T)\sqrt{\frac{t!}{2\cdot3^t}}.
$$

Indeed raising the determinant $012$ by $t$ powers of the sum of the coordinates and dividing by $\sqrt{3^t t!}$ gives this coefficient. The determinant of the three falling factorials of orders $0,1,2$ evaluated on $T$ is the Vandermonde. When splitting an increasing determinant into a triple $T$ followed by its spectators, multiply by the sign of the sorting permutation. In the following formulas sum over all such splits. Write $d$ for electronic degree and $n=d-3$.

**Four particles.** With a single spectator $x$, use $\nu(T)(-1)^t 3^x$ with the shuffle sign. The common squared amplitude is $n!/(2\cdot12^n)$, obtained by expanding the relative power on the trimer and spectator axes. Multiply this by $-k_n$ from [the exchange formula](PLAIN.md) and the [center factor](CENTER.md) $4/3$. The coefficient of the resulting integer dyad is $-2(8n^2-12n+1)n!/(3(-36)^n)$.

**Five particles.** With sorted pair $x<y$ and odd internal level $i=1,3$, put $b=x+y-i$. Omit $b<0$. Each split contributes the following integer with the same shuffle sign.

$$
\nu(T)(-2)^t3^b\frac{x!y!}{b!}[z^x](z-1)^i(z+1)^b .
$$

The common squared amplitude is $(n-i)!/(15^{n-i}i!2^n)$. To obtain this formula, expand the pair in the axes $(z_1-z_2)/\sqrt2,(z_1+z_2)/\sqrt2$, using a factor $\sqrt2$ for the sorted Slater coefficient. Couple the pair center to the trimer center with coefficients $\sqrt{3/5},-\sqrt{2/5}$ at relative degree $n-i$. The two columns are contracted with the entire signed matrix $K(n)$ of [the exchange formula](PLAIN.md), including both off-diagonal entries. The verifier checks the mixed radical after multiplication of the amplitude factors by squaring its proposed rational value. The center factor here is $5/3$.

**Six particles.** Put $j=d-6$. Sum $\nu(T_1)\nu(T_2)(-1)^{\sum T_1-3}$ over the twenty ordered splits into triples, with the sorting sign. The squared factor $j!/(4\cdot6^j)$ follows by expanding the normalized relative power of the two trimer centers. Interchanging the triples cancels the column at even $j$. The center factor $6/3$ gives the final squared scale $j!/(2\cdot6^j)$.

## Reconstructing the laboratory dyads

For each mass $m=4,5,6$, let $Q_d$ be the target in degree $d$ just constructed, including the factor $m/3$. Write $d_{\max}=35,37,39$, respectively. The program `ideal4.py` enumerates all sorted determinants of degree $d$ without an orbital cutoff, by appending their largest index. It checks that the center lowering matrix $C_d$ annihilates $Q_d$. The matrix $C_d$ has full row rank because its physical adjoint is multiplication by the sum of the variables, which is injective. Use a full integer matrix $V$ of kernel columns, checking its dimension, rank and annihilation, including the possibility of a zero-dimensional kernel.

Set $M_d=\operatorname{diag}(d!/g(S))$ and $Y_d=V^TM_d$. For this fixed $d$, use $Y_e=Y_{e-1} C_e$ for $e>d$. With $A_e$ the unrounded laboratory dyads supported on the window, the exact identity to check is

$$
Y_d Q_d Y_d^T
= \sum_{e=d}^{d_{\max}}
\frac{Y_e A_e Y_e^T}{m^{e-d}(e-d)!}.
$$

This follows by raising each center-vacuum vector by $e-d$ quanta before taking its matrix element. The common $d!$ in the metric on each side cancels. The identity tests the required center trace on every intrinsic vector, including those with support outside the window.

For each $d$ in descending order let $R$ be $Y_d Q_d Y_d^T$ minus the higher contributions in the vacuum formula above. For $K=17$, generate a laboratory matrix $U$ by wedging each trimer column through center level $K-2$ with the allowed spectator configurations in the window. For economy select a subset of its columns by modular elimination. Off-window entries are zero. Let $B$ consist of raised columns from the preceding window one degree down. Choose $F=U H$ with $H$ an integer kernel of $B^T M_d U$. The choice projects off $B$. Any linear combinations of columns of $U$ would suffice if they pass the following equality. No completeness of the columns chosen by modular elimination or dimension formula for the projected image is used in the implication.

For chosen rows $J$ invert the corresponding square part of $Y_d F$ over the rationals to obtain $D/b=F(Y_d F)_{J,:}^{-1}$. Write $R=A/h$ with integer entries in $A$. On the *full* vacuum basis require

$$
(Y_d D) A_{J,J} (Y_d D)^T = b^2 A .
$$

If there are no chosen columns require the full residual to vanish. Otherwise the lab dyad is $D A_{J,J} D^T/(hb^2)$. Check the support and symmetry. This is the actual unrounded matrix whose entries are floored after multiplying by $2^{108}$. For each lower residual only the unrounded factored expression is used. In particular no physical assertion about a rounded nullspace is needed. At all higher degrees the compiled laboratory operator contributes zero. This proof does not require a theorem about the rank of any incomplete window.

## Constructing the finite matrices

The programs `shadow4.py` and `shadow4.cpp` generate number states in increasing integer mask order. In equal cardinality and degree this is the order by largest differing orbital. Frame columns use integer coefficients generated by the raising recurrence from $2$ at $012$ with division by $a$ at step $a$. This yields the Vandermonde column. Wedge with the listed spectator configuration by counting lower set bits. Drop the zero columns. The certificate chooses independent columns and rows of the $K=17$ frame. Full rank modulo 1000003 suffices to prove the lower bound, and the integer rank of the whole frame is checked whenever dimension does not already prove the upper bound. The $K=16$ columns need only be genuine generators.

For each output label, identify its possible input transitions by going back one electron or staying at the same mass, and from the high or low side of a degree step. Extract the actual two generators. Append the top orbital when called for, then move one bit up with coefficient its new index, or down with coefficient one. Pauli blocking and the occupation of the newly appended orbital are included. Restrict to the chosen rows. The C++ code multiplies the multiplier by these columns one low vector at a time. The signed factor is plus for the raised low side and minus for the lowered high side. It includes the top factorial for the appended case. This fixes the sign convention for the Ward sum. Decode binary64 by sign, exponent and mantissa then shift the absolute integer and restore the sign, obtaining truncation at 108 fractional bits. Even the largest subnormal truncates to zero. The identical choice is made at all uses.

Form the sum with its transpose exactly in units $2^{-109}$. Each output determinant enumerates every nonempty submask. On a matching supported lab label, group this determinant by the complementary mask. All members of one such group share exactly the spectator set, and the total degree and mass determine the active label. Each lab contribution is doubled because it was floored in units $2^{-108}$. The [signed occupation correction](SECTOR.md) contributes at most four additional such floors per four-electron entry. On each side of the four-electron dyad, `joined4.py` puts the orbital appended to the trimer in its proper place, counting the trimer orbitals above it. A second permutation enters when we lift a laboratory dyad to the full window. On each side, `shadow4.cpp` counts, for each active orbital, the spectator orbitals below it to obtain the shuffle sign. The spectator factorial product is exact. All products involving coefficients are arbitrary-precision integers. The top factorial fits a signed 64-bit integer. Column factors are bounded by $18^4$ per entry before summing. The dimensions and offsets used with fixed-width storage are checked.

For the diagonal congruence let $e(S)$ be the ceiling of half the bit length of the product of occupant factorials. The common spectator factorial divided by $2^{e(S)+e(T)}$ is at most one. Each entry has at most $\sum_{\ell=3}^6 \binom{m}{\ell}$ lab terms, so at 78 fractional bits the incoming error is bounded in last-place units by $5\sum_{\ell=3}^6\binom{18}{\ell}2^{-30}<1$. The final floor costs less than another unit. Subtract three units times the rank from the diagonal, safely covering the error in operator norm. This check seeks strict positive definiteness of the result. Call the resulting matrix $A$ and let $C$ be the upper triangular integer matrix proposed from the inverse Cholesky and a $2^{32}$ scale, with all diagonal elements nonzero. Test $C^T A C$ for strict diagonal dominance and positive diagonal, using exact entries. This implies positivity before subtracting the error allowance. A failed test has no converse.

The [Ward identity](CENTER.md) ensures that the commutator terms make zero contribution after center reduction. All uses of a given multiplier must therefore agree exactly, including the copy with the top orbital appended.

At window particle count $m=3,\ldots,18$ the possible total degrees run from $\binom m2$ to $17m-\binom m2$. The verifier requires all 936 labels exactly once, including labels where the trimer span vanishes. The 771 nonempty blocks have a total of 81,754,656 independent symmetric entries. The full replay through `verify.sh` in the repository root also checks the [exchange remainder](PLAIN.md) and [pair estimates](PAIRWEIGHTS.md).
