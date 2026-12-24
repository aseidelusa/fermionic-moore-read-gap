# A uniform gap for the planar fermionic Moore–Read Hamiltonian

**Alexander Seidel and Xiang Tang**

The proof uses a finite set of orbitals to test an operator inequality. The distinction between this local test and a truncation of the many-electron problem is essential. The operator may act on any electrons occupying those orbitals, with arbitrary occupations outside. A partial trace over the collective center of mass then restores translation invariance while preserving positivity. The remaining estimates involve the exchange of one or two electrons between a marked triple and its spectators.

**Theorem.** In the fermionic planar lowest Landau level let $H_N$ be the sum over unordered triples of the orthogonal projector onto internal degree three, with the identity on the center. Write $D_{\ge35}$ for the sum of the ordered disjoint terms resolved into relative trimer powers $j\ge35$, as defined below. On every particle sector, at every angular momentum,

$$
\boxed{\displaystyle H_N^2 \ \succeq\ D_{\ge35}+
 \frac{11399947481}{10^{12}}\,H_N .}
$$

In particular $H_N$ has no spectrum in $(0,1/100]$. The constant in the box is a certified lower bound. No assertion of optimality is made.

The proof combines the analytical arguments below with finite checks of the supplied certificate. For a replay use `verify.sh` in the repository root with the witness `calm17h.npz` as described in the repository instructions. The search for the witness plays no role in the implication.

## 1. Normalize the square

Write $H=H_N$. Use normalized Slater determinants on the one-particle monomials $z^k/\sqrt{k!}$, with the Gaussian Bargmann inner product. Let $T_a$ remove the normalized triple with center-of-mass occupation $a$ and the same internal state as the determinant occupying orbitals $0,1,2$. The number-state expansion in [SHADOW](SHADOW.md) fixes its phase. Thus $H=\sum_a T_a^\dagger T_a$. The formula follows by normalized exterior lifting, with no $3!$ factor. Work first at finite degree. For an arbitrary vector $\psi$ write $h=\langle \psi,H\psi\rangle$. For $h>0$ take the normalized tag

$$
G=h^{-1/2}\sum_a |a\rangle\otimes T_a\psi.
$$

The first factor of $G$ records the center of the removed triple, which we call the tag. Its oscillator has mass three in units of the electron mass. Choosing three labels, expanding the alternating wavefunction in the first triple and multiplying by $\sqrt{\binom N3}$ gives the same map. In particular a simultaneous oscillator displacement on the parent displaces this tag by $\sqrt3$ times the single electron displacement. This also follows by factoring out the center before taking the internal trimer inner product. Subsequent marks rotate the tag and an electron into relative and common axes and retain the entire common oscillator. Their squared norms count actual spectators with no assumption about the others.

Group the ordered terms of $H^2$ by size of their union. The size-three term is $H$. For sizes four and five keep all signed terms, denoting their intrinsic operators by $Q_4,Q_5$. For six the lift of the intrinsic operator $Q_6$ is $\sum_{a,b}(T_bT_a)^\dagger(T_bT_a)$. This identity follows by placing both annihilations on the right in the term with no contractions, or by expanding both projected labeled triples on a normalized Slater. The two orders occur even though the two annihilations anticommute. Define $D_{\ge J}$ by applying the unitary rotation from the two trimer centers to their sum and difference divided by $\sqrt2$, then keeping the squared norms at relative powers $j\ge J$ with **all** common-center powers. This is positive. Even $j$ vanish and $6+j\ge15$ on the six-body intrinsic space.

Define $A$ as $H$ plus the lifts of the intrinsic parts of $Q_4,Q_5,Q_6$ through electronic degrees $35,37,39$ respectively. An intrinsic cutoff always carries the center identity. The full decomposition and the single and pair exchange kernels are derived in [PLAIN](PLAIN.md). Use its $s_p$ and unordered pair matrices $Y_n$, including their off-diagonal entries. In particular

$$
h^{-1}\langle H^2-D_{\ge35}-A\rangle
 =-\sum_{p\ge33}k_p s_p+\sum_{n\ge35}\operatorname{tr}\big(K(n)Y_n\big).
$$

The degree in either marked variable is counted **after** subtracting three. The disjoint part used in $A$ ends at odd $j=33$. No disjoint term will be charged again.

## 2. A finite signed inequality

Use only orbitals $0,\ldots,17$ in a laboratory operator. Let $L_4,L_5,L_6$ be the exact rational matrices of dyads in divided coordinates constructed and checked by `ideal4.py`. The physical Slater coefficient of a divided column at $S$ is its stored coefficient divided by $\sqrt{g(S)}$, where $g(S)=\prod_{i\in S}i!$. The center trace of $L_m$ is $m/3$ times the corresponding cut intrinsic operator. [SHADOW](SHADOW.md) derives the dyads and the exact full vacuum tests, including every zero target. The unrounded rational expressions define $L_m$. Denote by $d_a,u_{ak},x_t$ the entries `D`, `U`, `X` of `ledger13.json` divided by its positive denominator. Let $\gamma=17733/10^6$.

The finite assertion checked by `joined4.py` is that the following operator is positive semidefinite on the entire Fock space of the eighteen orbitals.

$$
\mathcal L =\sum_{m=4}^6\operatorname{Lift} L_m+
 \sum_{a=0}^{15}((1-\gamma)/16+d_a)T_a^\dagger T_a
 -\sum_{a=0}^{15}\sum_{k=0}^{17}u_{ak}T_a^\dagger n_k T_a
 +\mathcal W .
$$

Here $n_k=c_k^\dagger c_k$ and $\mathcal W$ is the Hermitian Ward sum described in [CENTER](CENTER.md) and [SHADOW](SHADOW.md). To fix the convention, for each entry of the certificate take the high ket $z$ and low ket $w$ in sectors of fixed window occupation specified by its two chosen generator indices, with the low ket from the window through 16. Add the Hermitian part (average with the adjoint) of minus the lowering commutator of $|z\rangle\langle w|+|Rz\rangle\langle Rw|$, weighted by the binary64 entry truncated toward zero at 108 fractional bits. The contribution of the low side is raised with a plus sign and the high side is lowered with a minus sign. $R$ appends orbital 17 in physical normalization, giving the factor $17!$ on its divided dyad. Missing multipliers are free choices of zero.

Here is why the small principal matrices suffice. For each exact particle count and total degree inside the window, use the span of a complete trimer with center through 15 wedged with arbitrary remaining window orbitals. Every lifted $L_m$ has both legs there by construction, and the occupation term is also of this form. Lowering preserves the span by the exterior derivation rule and trimer center lowering. Raising the low leg uses a complete trimer through 14 and spectators through 16, hence fits the larger window. On its appended copy the top orbital cannot be raised within the window and collisions give zero. The boundary commutator vanishes by [CENTER](CENTER.md). Thus both legs of every Ward term lie in the same span. This argument is for the exact operator before flooring. Empty spans give the zero operator. For rank $r$ the checked row selection is invertible on the span in divided coordinates. A Hermitian matrix supported there is $F B F^*$ for a basis $F$, so positivity of this principal matrix implies positivity everywhere by an invertible congruence on $B$.

The rank tests, entry arithmetic and diagonal rescaling are specified in [SHADOW](SHADOW.md) and the last part of [SECTOR](SECTOR.md). At 78 fractional bits the laboratory floor error per entry is at most $5\sum_{\ell=3}^6\binom{18}{\ell}2^{-30}<1$ in units of the last place. The final floor costs less than one more unit. Subtracting $3r$ units from the diagonal covers the operator error by the row sum bound. The dense congruence proposed by floating point is checked as a nonsingular integer triangular matrix. Strict positive diagonal dominance is checked with integers. All 936 labels are required exactly once, with 771 nonempty and 81,754,656 independent matrix entries. Sectors with count below three vanish. The test allows complex physical vectors since the matrices are real symmetric.

## 3. Return to the full Hilbert space and bound the omitted exchanges

Extend the finite operator by identity on the exterior. It is positive there as it is even. Apply the positive center reduction $3\,\operatorname{ct}_N/N$ of [CENTER](CENTER.md). This traces the total center, irrespective of how many particles were outside. It takes each finite $m$-body lift to the intrinsic lift of its own center trace times $3/m$, kills the Ward sum exactly and takes each $T_a^\dagger T_a$ to $H$. Restore the total-center identity. By the trimer-electron rotation in [SECTOR](SECTOR.md), $T_a^\dagger n_k T_a$ has normalized reduced expectation $\sum_p V(a,k,p)s_p$. In particular the factor $3/4$ is included in $V$. Therefore

$$
\frac{\langle A\rangle}{h}\ \ge\
 \gamma-\sum_a d_a+\sum_p v_p s_p,\qquad
 v_p=\sum_{a,k}u_{ak}V(a,k,p).
$$

Only this expectation formula uses the signed potential. No individual occupation inequality has been assumed for a postulated density.

For the rest use [PLAIN](PLAIN.md), including its full matrix of holes. That proof forms a Gram of rows with one electron created after marking another. The canonical anticommutation relations (CAR) express it as diagonal single occupations minus an ordered pair form with crossed indices. Positivity bounds the latter from above by the diagonal, even if the crossed matrix is indefinite. Use both packet modes through $n=50$, include the degrees $7\le n<35$ with zero exchange target, and use the second diagonal family on $51\le n\le62$. Within these ranges the *sum* of the exchange, crossed and diagonal capacity matrices and a scalar shift is tested positive on the exact kernel of the four vanishing rows. Each shift has its own pair count bound. The verification uses integer characteristic polynomials. The four row zeros follow from the marked vector itself, so the kernel restriction is legitimate for the full pair density. All 56 degrees are covered. The full diagonal costs of the packets and both diagonal families yield $w_p$ in `joined4.price`. The single tail runs from $p=33$ to infinity. The pair tail starts at 63. For the stronger result replace the entire geometric estimate from 63 by the three verified bands $63$–$80$, $81$–$98$, $99$–$120$ and a geometric estimate from 121, as proved in [PAIRWEIGHTS](PAIRWEIGHTS.md).

Writing $r$ for the shifts, the single tail and the chosen pair tail together, this gives

$$
\frac{\langle H^2-D_{\ge35}-A\rangle}{h}
 \ \ge\ -r-\sum_p w_p s_p .
$$

Combine before estimating $s_p$. For the binomial capacities $B$ of [PLAIN](PLAIN.md) use the nonnegative $x_t$ and cover any excess by another copy of a capacity. This proves a complete deduction at most

$$
r+\sum_a d_a+\sum_t x_t+
 \sum_{\substack{0\le p\le62\\ p\notin\{0,1,2,4\}}}
 \frac{\left[w_p-v_p-\sum_t x_t B(3,t,p)\right]_+}
 {B(3,p+\lfloor p/3\rfloor,p)}.
$$

Indeed $v_p=0$ above 32 and $w_p=0$ above 62. The four exceptions are physical zeros. This derivation uses one and the same $G$ throughout. Upper bounds on capacities are multiplied only by nonnegative weights. The signed variables are paid through the laboratory inequality.

In the rational implementation, start with the entire upward-rounded unsigned charge .008243269289, subtract its exact $X$ and excess terms, and add the displayed signed costs instead. The sum of $d_a$ is .003745262569254, the sum of $x_t$ is .002585409292468, and the excess is less than $10^{-14}$. The shifts here all vanish. Rounding up gives .006648319946. Replacing the exact geometric pair component (about .000317647964201) by the three bands and final tail (together about .000002380536294) and rounding up again gives **.006333052519**. The two intermediate upward roundings only add slack. Exact rational values determine the result. Subtract this last deduction once from .017733 to get the stated constant.

For $N<3$ the assertion is vacuous. If $h=0$, every trimer removal vanishes, as do both sides. The proof for finite degree gives the operator inequality on the direct sum by boundedness at fixed $N$. Positivity of $D_{\ge35}$ and the spectral theorem give the gap. No compression of the physical parent, restriction on its center power, or lower bound on a filling fraction has entered.

## 4. Scope of the verification

The geometric tail alone gives $0.017733-0.006648319946=0.011084680054$, already sufficient for the bound $1/100$. The final refinement improves the constant in the theorem. The argument applies on the plane with one unit projector per unordered triple. We make no claim here about other geometries.

The verifier uses floating point to propose changes of basis. Its acceptance tests use integers, rational arithmetic and explicit error bounds. The proof relies on the correctness of the analytical reductions and the implementation, including the arithmetic libraries. It has not been formally verified.
