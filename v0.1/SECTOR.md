# Conditioning the occupation of a spectator on the trimer

**Alexander Seidel and Xiang Tang**

The [exchange calculation](PLAIN.md) produces a penalty $\sum_p w_p s_p$ in terms of the occupations of a spectator relative to the trimer. We can offset part of this penalty by including a potential in the finite laboratory inequality. Its expectation, after [center reduction](CENTER.md), depends on precisely the same occupations.

## The laboratory operator

Use orbitals $0,\ldots,17$. A trimer $T_a$ with center level $a$ has total degree $a+3$. Since the two lowest distinct orbitals have sum at least one, its largest orbital is at most $a+2$. Thus every trimer with $0\le a\le15$ fits in the window. For the coefficients $d_a,u_{ak}$ in the [theorem](THEOREM.md), include the following correction to the finite operator.

$$
\sum_{a=0}^{15} d_a T_a^\dagger T_a
-\sum_{a=0}^{15}\sum_{k=0}^{17}u_{ak} T_a^\dagger n_k T_a .
$$

The occupation $n_k=c_k^\dagger c_k$ is measured **after** removing the trimer. For a configuration $S$ of four electrons, the divided coefficient of the associated removal column vanishes unless $k\in S$. Otherwise it is the Vandermonde of $S\setminus\{k\}$ times the shuffle sign and the positive factor $\sqrt{a!k!/(2\cdot3^a)}$, provided $\sum S=3+a+k$. The sign is $(-1)^{\#\{i\in S:i>k\}}$. This follows by appending orbital $k$ to the [trimer column](SHADOW.md).

In `joined4.py` the corresponding dyad of the signed integer column has coefficient $-u_{ak}a!k!/(2\cdot3^a)$. The six choices with $3+a+k<6$ give zero by antisymmetry. For each remaining matrix entry, at most four terms contribute because $k$ must occur on both sides. The separate three-body coefficient becomes $(1-\gamma)/16+d_a$. These contributions are included in the full positivity test, with the rounding allowance in [the arithmetic argument](SHADOW.md). No sign condition on $d_a$ or $u_{ak}$ is required.

## Change of coordinates

Let $c,x$ be the normalized trimer center and the electron coordinate. Denote the common center by $w$ and the relative coordinate by $z$. Then

$$
c=(\sqrt3 w-z)/2,\qquad x=(w+\sqrt3 z)/2.
$$

In a product state at laboratory levels $a,k$, distinct relative powers $p$ have distinct common-center powers $a+k-p$. Taking the center trace removes their interference. Including the factor $3/4$ from the trace lemma, the resulting expectation of $T_a^\dagger n_k T_a$, divided by $h=\langle H\rangle$, is $\sum_p V(a,k,p)s_p$, where

$$
V(a,k,p)=\frac{3\,p!(a+k-p)!}{4^{a+k+1}a!k!}
\left([z^p](\sqrt3-z)^a(1+\sqrt3 z)^k\right)^2 .
$$

The value is zero unless $0\le p\le a+k$. The polynomial coefficient equals

$$
3^{(a+p)/2}\sum_i (-1)^i\binom ai\binom{k}{p-i}3^{-i}.
$$

Hence the squared expression is rational. The verifier checks $\sum_p V(a,k,p)=3/4$. For $a=0$ this is the binomial capacity weight $B(3,k,p)$. The exterior orbitals play no role in this change of coordinates and their occupations are unrestricted.

## Combining the estimates

Put $v_p=\sum_{a,k}u_{ak}V(a,k,p)$. The finite inequality, after center reduction, contributes $\gamma-\sum_a d_a+\sum_p v_p s_p$. The remainder contributes at least $-r-\sum_p w_p s_p$, where $r$ contains the shifts and both infinite remainders. The combined coefficient to bound is therefore $w_p-v_p$.

For the nonnegative $x_t$ in `ledger13.json`, the mass-three capacities imply

$$
\sum_p(w_p-v_p)s_p\le \sum_t x_t+
\sum_{\substack{0\le p\le62\\p\notin\{0,1,2,4\}}}
\frac{[w_p-v_p-\sum_t x_t B(3,t,p)]_+}{B(3,p+\lfloor p/3\rfloor,p)} .
$$

Indeed, use the capacity at $t=p+\lfloor p/3\rfloor$ separately for each positive excess. This denominator is positive. The excluded occupations vanish identically, $v_p$ vanishes above 32 and $w_p$ above 62.

The program subtracts the **exact** earlier mass-three cost and excess from the upward-rounded intermediate deduction in the [exchange calculation](PLAIN.md). It then adds $\sum_a d_a$ and the right side above. Upward rounding to $10^{-12}$ gives $0.006648319946$. The final [pair estimate](PAIRWEIGHTS.md) alters only the pair remainder included in $r$.
