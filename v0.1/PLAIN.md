# Exchange estimates from the marked triple

**Alexander Seidel and Xiang Tang**

The [theorem](THEOREM.md) uses intrinsic electronic degree cutoffs $(35,37,39)$ for terms involving four, five and six particles, respectively. We estimate the first two remainders using the occupations of electrons relative to a marked triple. These estimates leave all disjoint contacts untouched.

## Marked vectors and the two exchanges

Let $T_b$ annihilate one normalized compact trimer in center level b. Each b contributes once. On the state $\psi$ with $h=\langle H\rangle>0$, form

$$
G=\sum_b |b\rangle T_b\psi/\sqrt h .
$$

It is a unit vector with a mass-three center and the remaining alternating electrons. For a mass-m center, mark a further electron by annihilation and the orthogonal Jacobi transformation to the relative electron and the common center. Write $A^{(m)}_p$ for the map retaining relative level p and all common-center levels. In particular

$$
g_p=A^{(3)}_pG,\qquad s_p=\|g_p\|^2,\qquad
C^n_{pp}=\|A^{(4)}_{n-p} g_p\|^2 .
$$

Take the electron axis toward the appended electron. The trimer antisymmetrized with this one spectator has intrinsic degree $3+p$. Thus $s_p=0$ at $p=0,1,2,4$, using the minimal alternating degree six and the absence of an intrinsic symmetric linear polynomial.

Write $Y_n$ for the marked unordered pair density at relative total degree n in odd internal powers of $(x-y)/\sqrt2$ and powers of the other axis pointing to the pair center, tracing out the common center and all remaining electrons. Its trace sums over n to the binomial count of remaining pairs. We will also need the interference between two different ways of removing the electrons in succession. Let $u_\ell$ be the vector left over in pair channel $\ell$, with the common center retained, and write $(Y_n)_{\ell\ell'}=\langle u_\ell,u_{\ell'}\rangle$. If $P$ rotates the pair axes to the axes for successive removals, the full Gram matrix is

$$
C^n_{ij}=\big\langle A^{(4)}_{n-i}g_i,A^{(4)}_{n-j}g_j\big\rangle
       =2(PY_nP^*)_{ij},\qquad 0\le i,j\le n.
$$

Indeed, the normalized pair of orbitals $r<s$ has ordered wave function $(|r,s\rangle-|s,r\rangle)/\sqrt{2}$. Successive annihilation in $r$ and $s$ extracts the full Slater amplitude, hence $\sqrt{2}$ times its ordered component. Changing to the sequential axes rotates both sides of the inner product by the same real matrix $P$. The factor of two thus applies to the off-diagonal entries as well, even for complex parent states.

Expanding the square by ordered pairs of triples gives the diagonal H, a single transposition term from unions of four labels, a pair of transpositions from unions of five labels and the ordered disjoint sum. To see the coefficients, fix the first triple in each overlap. For a fixed remaining electron there are three choices of its partner within the triple. For a fixed unordered remaining pair there are three choices of the omitted member of the triple. Under a permutation interchanging one or two chosen electrons, the sign of the original alternating vector is respectively minus or plus. Insert the fixed triple projection on each side of the permutation, using $P_{\sigma I}\psi=\operatorname{sgn}(\sigma)U_\sigma P_I\psi$. Multiplication by the number of choices of the first triple converts exactly to the marked norm convention above. All spectator center degrees remain free. Each choice of pairing in a double interchange gives the same expression by antisymmetry on either side.

For the triple $(z_1,z_2,z_3)$ use the internal pair axis $u=(z_1-z_2)/\sqrt2$ and $v=(z_1+z_2-2z_3)/\sqrt6$ pointing toward that pair. The normalized compact polynomial has coefficients $\sqrt3/2,-1/2$ in powers $(1,2),(3,0)$ up to common sign. Indeed the Vandermonde is proportional to $u(3v^2-u^2)$ on these axes. Interchanging the single electron opposite the pair fixes u. On v and the first spectator axis the Jacobi reflection has diagonal $1/3,-1/3$ and off-diagonal modulus $\sqrt8/3$. Interchanging the pair with the outside pair interchanges their internal coordinates. On v and the outside center-relative axis the diagonal is $2/3,-2/3$ and the off-diagonal modulus $\sqrt5/3$. These follow from dot products of normalized axes in the four or five particle coordinates. The two internal v powers are even, so reversing both off-diagonal signs gives the same entries.

Consequently the four-body exchange at intrinsic degree $3+p$ is $-k_p s_p$ with $k_p=(8p^2-12p+1)/(-3)^p$. To check the scalar, if $R_{ij}^{(a)}$ denotes the normalized oscillator element of a reflection at total degree a with i,j quanta on the first axis, use $3(3R_{22}^{(p+2)}+R_{00}^{(p)})/4$. The five-body exchange at degree $3+n$ is $\operatorname{tr}(K(n)Y_n)$ with support at pair levels 1 and 3. Using the second reflection, its entries are $c_i c_j R_{3-i,3-j}^{(n+3-i-j)}$ for $c_1=3/2,c_3=-\sqrt3/2$. The [laboratory construction](SHADOW.md) uses these same kernels. The permutations preserve the common center, so the degrees are precisely those used to cut the laboratory targets. The unmeasured ranges here are $p\ge33$ and $n\ge35$.

For the formulas used below let $a=2/3,b=5/9,u=(-a)^{n-3}$. Expanding the normalized powers gives

$$
K_{11}=\tfrac94 u(a^4-2(n-1)a^2 b+\tbinom{n-1}2 b^2),\quad
 K_{33}=\tfrac34u,\quad
 K_{13}=-\tfrac{3\sqrt3}4 b\sqrt{\tbinom{n-1}2}u .
$$

## Capacities, including all angular momenta

For an arbitrary tagged vector F at mass m, the bound from the canonical anticommutation relations gives

$$
\sum_j B(m,t,j)\|A^{(m)}_jF\|^2\le\|F\|^2,\qquad
 B(m,t,j)=\binom tj\frac{m^{j+1}}{(m+1)^{t+1}}.
$$

Project the tag onto its center vacuum and annihilate laboratory orbital t. Its norm is at most one on the remaining Fock space. Use the [center trace lemma](CENTER.md) with numerator $m$, or equivalently integrate after common translation with measure $m\,d^2z/\pi$. The right side traces the m-center and the left side traces the $(m+1)$-center with factor $m/(m+1)$. In a product of vacuum and orbital t the squared Jacobi coefficients are binomial with parameter $m/(m+1)$. Distinct relative powers in that product give distinct common-center levels and their cross terms integrate to zero. This argument applies to both G and every $g_p$. It only uses square-integrable center matrix elements. At fixed angular momentum the original vectors have finite support.

Also $s_p\le4(p+1)/3$ and $\operatorname{tr}Y_n\le (5/3)\lfloor(n+1)^2/4\rfloor$. Insert the common-center vacuum before translation averaging. Bound the projection by the whole laboratory degree-p or degree-n sector. There are respectively p+1 choices of the appended orbital and $\lfloor(n+1)^2/4\rfloor$ choices of distinct increasing orbitals with sum at most n. The trimer center level is forced. Each ordered Slater annihilator in this increasing convention is a contraction. The change of center trace gives the displayed factors.

## Finite exact test

Take nonnegative rational $Y(p,t)$ as multipliers for the capacities of $g_p$, distinct from the pair density $Y_n$. Put $D^n_p=\sum_t Y(p,t)B(4,t,n-p)$. To see the role of these diagonal terms, first consider the matrix inequality at degree $n$

$$
K_{\rm tail}(n)+2P^*\operatorname{diag}(D^n)P+\delta_n I\succeq0 .
$$

Here $K_{\rm tail}(n)$ is zero below $35$ and $K(n)$ from $35$ onward. We restrict the test to the kernel of the rows of $P$ indexed by $0,1,2,4$. The ordered-pair equality and $g_p=0$ imply that the range of $Y_n$ lies there. The actual test below adds a matrix of crossed terms to the left side.

Summing the diagonal terms against $Y_n$ costs at most $\sum_p s_p\sum_t Y(p,t)$ by the capacities at mass four. Dropping contributions outside the tested range is legitimate since these diagonal terms are positive. Each $\delta_n\ge0$ is multiplied by the upper bound for $\operatorname{tr}Y_n$. The [signed correction](SECTOR.md) enters only after collecting the coefficients of the $s_p$.

Here is the rational conversion. The ordered axes are the normalized pair axes rotated with first row $(\sqrt{3/8},\sqrt{5/8})$ and second row $(-\sqrt{5/8},\sqrt{3/8})$. Put $h_i=15^i i!(n-i)!$, $k'_p=p!(n-p)!5^p3^{n-p}/8^n$. Let J have column i given by coefficients in increasing powers of z of $(3z-5)^i(1+z)^{n-i}$. Substituting the axes gives $P_{pi}=J_{pi}\sqrt{k'_p/h_i}$. Congruence by $\operatorname{diag}(\sqrt h)$ clears every radical. In particular the off-diagonal entry of the exchange becomes $-(5/4)225(n-1)!\,u$. The checker also tests the full isometry. After clearing denominators and restriction to the kernel in integer coordinates, check that $\det(xI+A)$ has nonnegative coefficients. This excludes a positive root and therefore a negative eigenvalue.

For $n\ge35$ the operator norm is at most $(n^2/2)(2/3)^{n-3}$. Divide the above entries by $|u|$. The first diagonal is bounded by $25 n^2/72+10 n/9+4/9$, the second by one, and the off-diagonal by n. The maximum absolute row sum is at most $n^2/2$. Starting at any degree $q\ge35$, multiplying by the pair-count bound and summing a geometric majorant gives a total cost of at most

$$
\frac{5q^2(q+1)^2}{24}\left(\frac23\right)^{q-3}
 \bigg/\left(1-\frac23\bigg(\frac{q+1}{q}\bigg)^4\right).
$$

For the single tail from $p=33$ use $(32/3)(p+1)^3 3^{-p}$ for the first term and ratio $(p+2)^3/(3(p+1)^3)$ thereafter. These are full infinite sums. The total is rounded **up** at $10^{-12}$.

## Keeping the full matrix of holes

The following additional terms keep the off-diagonal entries of a Gram matrix. The calculation in `matrixprice4.py` uses `pay_37_50_fg.json` and `t53.json` as rational inputs and `plain4.py` for the rotation, finite positivity test and binomial coefficients.

Apply the positive map in [the center trace lemma](CENTER.md) on the mass-three tag plus spectators with numerator 3. Let $U_{ia}$ consume the tag and one electron in relative level i and center level a, leaving all other electrons. Use $\sqrt{4/3}\,U_{ia}$ in the following rows. Equivalently use the laboratory trimer-electron annihilator with the same scale and work on the original parent divided by $\sqrt h$. By the center trace the squared norm after averaging is $s_i$. For one fixed integer p set $I=i-p\ge0$ and take a finite row

$$
\sqrt{4/3}\sum_{a=0}^{A_i} x_i(a)\,c^\dagger_{I+a} U_{ia},
 \qquad x_i(a)^2=\frac{3^i(I+a)!}{i!(I!)^2a!\,4^a},\qquad x_i(a)>0 .
$$

With a packet cutoff R let $A_i=R-I$ in mode f and zero in mode g, with $0\le I\le R$. Take the expectation of the positive Gram and pair with a PSD coefficient matrix V supplied as a rational rectangular factor times its transpose. To see which electron is removed on either side, put $L=j-p$, $k=I+a$, $l=L+b$, $X=U_{ia}G$ and $Y=U_{jb}G$. The anticommutation relations give

$$
\langle c_k^\dagger X,c_l^\dagger Y\rangle
=\delta_{kl}\langle X,Y\rangle-\langle c_l X,c_k Y\rangle.
$$

The orbital inserted on one side is thus removed on the other. Positivity of the original Gram matrix bounds the crossed term by the diagonal contribution after summing over all degrees. This explains its plus sign in the matrix test. In the diagonal term the center trace forces $a=b$ and the orbital equality then forces $i=j$. Thus the total diagonal is $\sum_i V_{ii}\sum_a x_i(a)^2 s_i$.

In the subtracted term at $i\le j$ write $r=n-i$, $s=n-j$, $u=a+b$ and $D=i+j-p-n$. Couple $U_{ia}$ with electron $L+b$, and $U_{jb}$ with electron $I+a$. At intrinsic degree n after trimer removal both orders have common center $D+u$, which must be nonnegative. The electron-relative coefficient in the first coupling is

$$
O_1=J_1\sqrt{\frac{(L+b)!\,a!}{r!(D+u)!5^{L+u}}},
 \qquad J_1=[z^{L+b}](2z-1)^r(2+z)^{D+u}.
$$

This follows by expanding the normalized relative and center creations on masses four and one. For $O_2$ exchange $(i,a,I,r)$ and $(j,b,L,s)$. The trace factor on the five-electron side is $(4/3)(3/5)=4/5$. The crossed term involves $C^n_{ij}$. The factor of two in the Gram identity therefore combines with the trace factor to give $8/5$ also when $i\ne j$. In the integer polynomial rotation convention the coefficient to add in position $i,j$ of the middle matrix, before sandwiching by J, is $V_{ij}W^n_{ij}$, where

$$
\begin{split}
 W^n_{ij}
 &=2\sqrt{k'_i k'_j}\frac45\sum_{a,b} x_i(a)x_j(b) O_1 O_2\\
 &=\frac85(3/8)^n5^p
 \sum_{a,b}\frac{J_1J_2(I+a)!(L+b)!}{I!L!\,10^u(D+u)!}.
\end{split}
$$

Only $n\ge j$ and $D+u\ge0$ contribute. The transpose gets exactly the same value off the diagonal. There are no terms with $n>p+2R$. The code groups this last sum by u, using $10^{A_i+A_j}(D+A_i+A_j)!$ as common denominator when there are any terms.

The complete signed test is on $7\le n\le50$ including zero exchange target below 35. The minimum five-particle electronic degree ten gives the lower bound seven. Every packet is supported through 50. Diagonal terms from the first file are used only through 50, those from the second only at 51 through 62. All discarded diagonal capacity terms have favorable sign. Collect the costs from both files and all packets into a single coefficient $w_p$ of each $s_p$. Each matrix receives the shift from its own file, tested nonnegative. On both ranges test the four annihilation zeros by integer nullspace.

For clarity, write $C_n$ for the crossed term in the pair basis at level $n$. The full test on the specified support is

$$
K_{\rm tail}(n)+C_n+2P^*\operatorname{diag}(D^n)P+\delta_n I\succeq0.
$$

Here $C_n=0$ above $50$. Applying the bound on the sum of crossed terms and the mass-four capacities gives

$$
\sum_{n=35}^{62}\operatorname{tr}(K(n)Y_n)
\ge -\sum_p w_p s_p-\sum_{n=7}^{62}\delta_n\frac53\left\lfloor\frac{(n+1)^2}4\right\rfloor .
$$

The verifier first uses the geometric bound from $q=63$ and the original mass-three multipliers. This gives the intermediate deduction $0.008243269289$, rounded upward. The [signed occupation estimate](SECTOR.md) changes the mass-three terms, and the [weighted pair estimate](PAIRWEIGHTS.md) replaces the geometric bound from $63$ by a sharper one.

## Independent coordinate derivation of the packet normalization

Let c denote the original trimer center and x,y the two ordered electrons. Introduce first relative z and first common w by $x=(w+\sqrt3 z)/2$, $c=(\sqrt3 w-z)/2$. The complete normalized center coordinate is $(2w+y)/\sqrt5$. An unordered pair basis of odd internal level l, after multiplying by $\sqrt{h_l}$, has polynomial

$$
(\sqrt{15/2}(x-y))^l
 \left(\sqrt{3/10}(x+y)-\sqrt{2/5}\,c\right)^{n-l}.
$$

Use it as an ordered-coordinate antisymmetric wavefunction, preserving its original norm before the indicated scaling. Substitute $z=\sqrt3 Z$ in the new coordinates and put $q=2y-w$. It becomes

$$
(3/40)^{n/2}5^l(3Z-q)^l(5Z+q)^{n-l}.
$$

The coefficient of $Z^i$ after dropping $(3/40)^{n/2}$ is $5^i J_{il} q^{n-i}$. This follows by substituting $5Z/q$ into the rotation polynomial of the finite test. Undoing $z=\sqrt3 Z$ gives another $3^{-i/2}$. Multiply by the normalized complete center power with exponent $H=D+a+b$. Project onto powers $z^i w^a y^{L+b}$ by multiplying by $\sqrt{i!a!(L+b)!}$. Multiply by the packet weight $x_i(a)$. The answer in this convention is

$$
(3/40)^{n/2}
 \frac{5^i J_{il} J_1}{5^{H/2}}
 \frac{\sqrt{(I+a)!(L+b)!}}{I!2^a\sqrt{H!}}.
$$

Multiplying this by the corresponding expression for $j,b$ and the other column of the pair basis, and including $2\cdot4/5$, reproduces the middle-matrix formula in the preceding section. In particular the exponent of 5 reduces by $i+j-H-n=p-a-b$. This calculation fixes the relative signs and powers without taking square roots of ratios of rotation weights.
