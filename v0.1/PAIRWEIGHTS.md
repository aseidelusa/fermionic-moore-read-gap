# Weighted pair removals at large relative degree

**Alexander Seidel and Xiang Tang**

This step of the [theorem](THEOREM.md) refines only the geometric pair estimate from $n=63$ onward. It leaves the [conditional occupation terms](SECTOR.md), the single-electron tail, all matrices through $n=62$, and the retained disjoint contacts unchanged.

## An analytic product weight

Suppose a pair annihilator is a sum over disjoint pairs of laboratory orbitals, called sites, with coefficient moduli $x_i>0$, $\sum_i x_i^2=1$. Arbitrary singly occupied sites are allowed. In each sector of blocked sites the nonzero actions remove a full pair at some site i. Taking absolute values and extending the blocked sites by permanently empty ones bounds its norm above by the norm of the nonnegative incidence matrix A on all subsets S of the sites. Its edges from S to $S\setminus\{i\}$ have coefficient $x_i$. Signs of intervening orbitals cannot increase the norm. The empty and fully occupied sets are included.

For any $h>0$ define

$$
g_i=\sqrt{x_i^2+(h x_i^2/2)^2}+ h x_i^2/2,\qquad
 G=\sum_i g_i .
$$

A bound for the squared operator norm is

$$
\max\{G^2/4,\,1+(G-h)^2/4\}.
$$

Indeed use the strictly positive product weight $v(S)=\prod_{i\in S}g_i/x_i$ on the columns of A. Write $z=\sum_{i\in S}g_i$, $s=\sum_{i\in S} x_i^2$. The diagonal of $A^*A$ at S is s. A transition replaces an i in S by a j outside it with coefficient $x_i x_j$. Thus

$$
(A^*A v)(S)/v(S)=s+(z-hs)(G-z)\le s+(G-hs)^2/4
$$

using $x_i^2/g_i=g_i-hx_i^2$. The last bound is convex in $0\le s\le1$. Conjugating by the positive diagonal weight proves the claim by row sums. Since $g_i\ge h x_i^2$, increasing G to a rigorous upper bound increases both endpoint bounds. In `late4.py` all square roots are bounded upwards by a checked rational at 120 binary places. Take h equal to two divided by an upper bound on $\sum x_i$. There is no optimality assumption in this choice.

## Pair mark capacities

Use the unordered pair matrix $Y_n$ and signed two-mode matrix $K(n)$ of [the exchange estimate](PLAIN.md). For each $n=63,\dots,120$ let $a=K_{11}$, $b=K_{33}$ and $z^2=K_{13}^2$. Choose nonnegative $e_{1,n},e_{3,n}$ so that

$$
a+e_{1,n}\ge0,\quad b+e_{3,n}\ge0,\quad
 (a+e_{1,n})(b+e_{3,n})\ge z^2.
$$

These are exact rational tests. They upper bound the adverse part of the exchange expectation by $\sum_{j\in\{1,3\}}e_{j,n} Y_n(j,j)$. All other entries of the kernel vanish.

For each odd j in the test, take a normalized laboratory pair at internal power j and pair center level t. Its ordered-coordinate polynomial is proportional to $(x-y)^j(x+y)^t$. Writing $u_i=[z^i](z-1)^j(1+z)^t$ gives disjoint pairs $i<j+t-i$ with

$$
x_i^2=\frac{u_i^2 i!(j+t-i)!}{2^{j+t-1}j!t!}.
$$

This uses normalized **unordered** Slater vectors, whence the factor two relative to a single ordered coefficient. It also follows by changing to the two normalized axes. Zero sites are removed and the sum of the squares is tested.

Take the trimer tag in its laboratory center vacuum and annihilate this pair. Its norm is bounded using the previous result. Apply the mass-three center reduction of [the center trace lemma](CENTER.md). The squared mixing proportions of the mass-two pair center onto relative and common axes are $3/5,2/5$. Unequal relative levels give different common center powers, so cross terms disappear. This proves

$$
\sum_{r=0}^{t}\binom tr \frac{3^{r+1}2^{t-r}}{5^{t+1}}Y_{j+r}(j,j)
 \le \|A\|^2 .
$$

Choose t and a nonnegative multiplier for this inequality **once** per j and band so that each needed coefficient is covered. All other terms on the left are nonnegative. Every test in `late4.py` is repeated with exact fractions at the selected t. The bands are 63 to 80, 81 to 98, and 99 to 120 inclusive. At 121 restart the infinite geometric argument of [the exchange estimate](PLAIN.md). Because the direct signed price contains the exact old geometric cost plus an upward rounding, one may subtract this exact cost and add the new bound before a final upward rounding at $10^{-12}$.
