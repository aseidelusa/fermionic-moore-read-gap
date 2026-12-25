# Center-of-mass reduction and the local Ward identity

**Alexander Seidel and Xiang Tang**

The laboratory inequality in the [theorem](THEOREM.md) involves only eighteen orbitals. Here we show how its positivity implies a translation-invariant inequality for arbitrarily many electrons in the plane.

## Center reduction

Use the oscillator number states of the Bargmann plane and normalized exterior products. The m-body lift of a dyad $|u\rangle\langle v|$ is $a(u)^\dagger a(v)$ with annihilators in reverse Slater order. On N particles this is the sum over unordered m-subsets. Equivalently compress the action on the first m particles to the alternating space and multiply by $\binom Nm$. To check the convention expand one normalized determinant into the two groups. Each ordered choice of the subset of orbital labels with the complement has amplitude its shuffle sign divided by $\sqrt{\binom Nm}$. A repeated spectator contributes zero.

On m particles make an orthogonal coordinate change putting the normalized sum first. The other coordinates give the intrinsic Hilbert space with its permutation action. Antisymmetrization acts on this factor alone. Write $\operatorname{ct}_m$ for partial trace over the first oscillator, without any initial factor. Intrinsic operators on m particles act independently of their center, i.e. they carry the identity on this oscillator.

**Trace lemma.** For an operator L with finite orbital matrix on m particles, $1\le m\le N$, let $L^{[N]}$ denote this lift. As a quadratic form on intrinsic N-particle vectors of finite degree,

$$
\frac3N\,\operatorname{ct}_N L^{[N]}
 = \frac3m \left(I_{\rm center}\otimes\operatorname{ct}_m L\right)^{[N]}_{\rm intrinsic}.
$$

On the right one takes the ordinary subset lift then removes the identity on the N-center. Both sides are zero for a lift with $m>N$. In particular the rule sends a positive laboratory operator on the N-sector to a positive intrinsic operator, also for finite sums of signed terms of possibly different masses. In this last statement the **sum** must be positive.

To prove the lemma, use the subset expansion first. For $m<N$ the participating center c and remaining center s mix into total a and relative b with coefficients $\sqrt\eta,\sqrt{1-\eta}$ in a, where $\eta=m/N$. The other internal coordinates do not participate. For a positive finite-rank F on c, the trace over a of $F_c\otimes I_s$ is $(\operatorname{tr} F) I_b/\eta$. Indeed in a normalized coherent state z on b its diagonal equals

$$
\int_{\mathbb C}\langle \sqrt\eta\,w+\sqrt{1-\eta}\,z|F|
               \sqrt\eta\,w+\sqrt{1-\eta}\,z\rangle\,d^2w/\pi
 =(\operatorname{tr}F)/\eta .
$$

Here the coherent resolution follows by integrating the monomials in the exponential state. The rotation acts on products of coherent states by rotating their arguments. All terms of the number-state trace are nonnegative. Averaging over the argument of z gives an absolutely convergent series with coefficients the number-state diagonals divided by their factorials after multiplying by $\exp(|z|^2)$. Those diagonals are all equal to the stated constant. Cauchy–Schwarz now controls the off-diagonal series, so uniqueness of the coefficients in z and its conjugate proves the operator identity. Polarize to finite matrices and carry the spectator identities along. Projection to the alternating space commutes with the total-center trace. This proves the formula, with the case $m=N$ immediate. It applies unchanged to distinguished tags of integer mass, counting that mass when forming the centers and summing subsets only over actual spectator electrons. In particular finite matrices on the tag tensored with spectator identities are allowed.

A number-preserving finite-window operator whose vacuum value is zero is a sum of such lifts. This follows by inserting the vacancy projectors or inductively subtracting its successive particle sectors. On each fixed N the trace exists term by term. Hence the center reduction of a positive exclusive matrix on the full window remains positive on *all* physical parents. No parent particle is confined to this window.

## Why the commutator contributes zero

Let C be the unnormalized total lowering and W an even finite-window number-preserving transition, zero on the vacuum. On finite vectors, for a lift one has

$$
[C_N,L^{[N]}]=[C_m,L]^{[N]}.
$$

Each commutator on the right has finite support and center trace zero by ordinary finite telescoping since $C_m=\sqrt m\,a_{\rm center}$. By the trace lemma every such full commutator makes zero contribution, also after taking the Hermitian part. This proves the required Ward null identity without differentiating an averaged functional.

To evaluate the commutator inside the window, choose $W=|z\rangle\langle w|+|Rz\rangle\langle Rw|$ in exclusive coordinates, extended by identity on the exterior. The ket w does not contain the top orbital K. R appends it on the right and vanishes if it is present. Creation in $K$ acts as $(-1)^m R$ on a determinant with $m$ particles. Since $z$ and $w$ have the same particle count, the two terms of $W$ give $Wc_K^\dagger=c_K^\dagger W$ even when $z$ has a component containing $K$. The boundary term of lowering is a multiple of creation in K and annihilation in K+1. It commutes with W. All remaining exterior terms commute as well, leaving just window lowering. This gives the two signs and the appended copy in the finite check. Choosing the negative commutator yields a positive raised-low contribution and negative lowered-high contribution after symmetrizing.

## Assembling the inequality

Write $Q_m$ for the signed union term of $H^2$ on m electrons. On three this is the unit triple projector. For $m=4,5,6$ the [laboratory tests](SHADOW.md) give unrounded $L_m$ with

$$
\operatorname{ct}_m L_m=\frac m3 Q_m^{\le d_m}
$$

where the right side is the intrinsic compression at electronic degrees up to the chosen cap. This includes **every** degree below the cap, including zero targets. Above the cap the trace vanishes by degree.

The trimer term in the [signed laboratory inequality](THEOREM.md) contains the mean of the trimer projectors at center levels $0$ through $15$, multiplied by $1-\gamma$. Its center trace is $1-\gamma$ times the unit intrinsic trimer projector. The extra weights $d_a$ contribute $(\sum_a d_a)H$. The terms involving the occupations after trimer removal give the [signed correction](SECTOR.md). The trace lemma and the vanishing of the Ward sum therefore give, after restoring the identity on the total center,

$$
\frac{\langle A\rangle}{h}
 \ge \gamma-\sum_a d_a+\sum_p v_p s_p,\qquad h=\langle H\rangle>0.
$$

Here $A$ comprises $H$ and the intrinsic lifts of the three cut union terms. The six-electron term is the ordered disjoint sum. Its columns are exterior products of normalized trimers at center levels $a,b$. Rotate the centers unitarily to common and relative coordinates. Interchanging $a,b$ negates the exterior product, so only odd relative powers $j$ survive. The intrinsic degree is $6+j$, with $j\ge9$ by antisymmetry. A degree cutoff of $39$ retains all odd powers through $33$ in $A$ and leaves the positive sum $D_{\ge35}$ in the full square. The remaining terms at masses four and five are estimated in [the exchange calculation](PLAIN.md).

The trace lemma applies also to the distinguished tag and the remaining spectators. One uses the total mass in the denominator of the reduction and the mass of the participating cluster for the factor on the right. This accounts for the factors $3/4$ and $3/5$ in the single- and two-electron estimates.
