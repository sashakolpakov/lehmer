# A spectral bound for Frobenius on the individual conjugates

We give a finite strengthening of the prime resultant bound using arbitrary real functions on the conjugates. At the leading coefficient $9/4$ it forces contraction on the entire orthogonal complement of the constants, with **mean squared norm at most $3/8+o(1)$**. At a large reciprocal degree record the norm even tends to zero pointwise on a subspace of codimension at most a power of the logarithm. The latter assertion needs no assumption of equality in the degree bound.

## The matrices and the bound

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, with roots $`z_1,\ldots,z_d`$. Suppose no quotient of distinct roots is a root of unity. Write $H=\ln M(P)$ and let $\mathcal G$ be the Galois group of the splitting field. For each prime $p$ fix an extension $`v_p`$ of the valuation at $p$, normalized by $`v_p(p)=1`$. Form the matrices

~~~math
 B_p(i,j)=\frac1{|\mathcal G|}
       \sum_{\sigma\in\mathcal G} v_p\big(\sigma(z_i-z_j^p)\big),
 \qquad T_p=B_p/s_p,\qquad
 s_p=\frac1d\sum_{i,j} B_p(i,j).
~~~

These matrices are independent of the chosen extension. The arguments are nonzero by the distinct positive heights of $\alpha$ and $\alpha^p$. All entries are nonnegative. Both row and column sums of $`B_p`$ are $`s_p`$ by transitivity, and $`s_p\ge1`$ since $`P(z_j^p)\equiv P(z_j)^p=0\bmod p`$ in the ring of integers. Thus $`T_p`$ is doubly stochastic and a Euclidean contraction by Jensen. It is defined also for ramified $p$.

We also use the doubly stochastic matrix $`F_p`$ obtained by averaging the permutation of the roots induced by a Frobenius element over its conjugacy class in $\mathcal G$. At ramified primes choose any lift of residue Frobenius in the decomposition group.

Put

~~~math
 Z=(9/(4H))^{1/3},\quad L=\ln Z,\quad W=ZL,\quad Y=4Z^2L/3,
 \qquad S_Y=\sum_{p\le Y}(\ln p)^2 .
~~~

At the [leading rate](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), meaning $H\to0$ and $\ln d\sim W$, we have

~~~math
 \boxed{\displaystyle
    \sup_{x\perp\mathbf1,\ \|x\|=1}
        \frac1{S_Y}\sum_{p\le Y}(\ln p)^2\|T_p x\|^2
                  \le 3/8+o(1).}                                   \tag{1}
~~~

The same estimate holds with all matrices transposed, or with $`F_p`$ in place of $`T_p`$ in either direction. Here and below sums indexed by $p$ run over primes. Unweighted averaging gives the same result since $\ln p\sim\ln Y$ except on a set of relative size tending to zero. Consequently on the space perpendicular to the constants the product of $k$ independent uniformly sampled matrices takes any fixed unit vector to one of expected squared norm at most $(3/8+o(1))^k$, by conditioning after each step. This goes to zero for any $k\to\infty$.

For example if the left side in (1) exceeds $3/8$ by any fixed positive margin as $H\to0$, then $\ln d/W$ has lower limit strictly above one, by (1) and the general degree bound. This improves the lower bound on $H(\ln d/\ln\ln d)^3$ by a fixed margin in that case.

## A finite inequality with vector coefficients

Use a finite set of primes and the additional index $1$. For each index $m$ choose $`a_m\ge0`$ and a real vector $`x_m\perp\mathbf1`$ in $\mathbb R^d$ with $`\|x_m\|\le a_m`$. Put $`A=\sum a_m`$, $`D=\sum m a_m`$ and $`J_\tau=-\ln(1-e^{-\tau})`$ for $\tau>0$. Then

~~~math
 \boxed{\begin{aligned}
 2\sum_p(\ln p)\big(a_1a_p+\langle x_1,T_p x_p\rangle\big)
   &\le J_\tau\sum_m(a_m^2+\|x_m\|^2)
                  +2HAD+\frac{\tau d}{2}A^2 .
 \end{aligned}}                                                      \tag{2}
~~~

The vectors have no cost in the term containing $H$. This uses their zero sums and the cancellation of the signed log radii within each list.

For the proof use the [positive kernel for log distances](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#a-positive-kernel-for-the-log-distances) and its Gram vector $v(z)$. For distinct $z,y$ it satisfies

~~~math
 \langle v(z),v(y)\rangle
 \le \ln^+|z|+\ln^+|y|+\tau/2-\ln|z-y|,
 \qquad \|v(z)\|^2=|\ln|z||+J_\tau .
~~~

All the $`z_i^m`$ are distinct by the torsion hypothesis and their heights. Add the following two nonnegative quantities, using a uniform $\sigma\in\mathcal G$ acting by permutation of coordinates,

~~~math
  \frac1d\left\|\sum_{m,i}a_m v(z_i^m)\right\|^2
   +\mathbb E_\sigma
        \left\|\sum_{m,i}(\sigma x_m)_i\,v(z_i^m)\right\|^2 .
~~~

The coefficient of each ordered pair in this expansion is

~~~math
 C_{mn}(i,j)=a_ma_n/d+
              \mathbb E_\sigma(\sigma x_m)_i(\sigma x_n)_j.
~~~

It is invariant under simultaneous Galois permutation and nonnegative by Cauchy–Schwarz, since $`\mathbb E(\sigma x_m)_i^2=\|x_m\|^2/d`$. Its row and column sums are $`a_ma_n`$. Each diagonal entry $`C_{mm}(i,i)`$ equals $`(a_m^2+\|x_m\|^2)/d`$. Therefore on the diagonal replacing $`|\ln|z_i^m||`$ by $`2\ln^+|z_i^m|`$ preserves the sum by the unit norm. The total contribution of log radii is $2HAD$. The diagonal constant costs $`J_\tau\sum_m(a_m^2+\|x_m\|^2)`$ and allowing $\tau/2$ on every pair costs $\tau d A^2/2$.

On each orbit of ordered distinct nodes the product of differences is a nonzero rational integer. Its log absolute value is nonnegative, and for $m=1,n=p$ it is at least $\ln p$ times the sum of the entries of $`B_p`$ there. Thus in each such pairing we can retain the saving

~~~math
 (\ln p)\sum_{i,j} C_{1p}(i,j)T_p(i,j)
       =(\ln p)\big(a_1a_p+\langle x_1,T_p x_p\rangle\big).
~~~

Here we used $`s_p\ge1`$ and invariance of $`T_p`$. The reverse pairing gives the same saving, proving (2).

## The leading rate

Set $\tau=1/(d Z^4)$, $`a_1=1`$ and $`a_p=3(1-p/Y)/(2Z)`$ for $p\le Y$. The [prime weight sums (7)](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#the-cancellation-at-one-polynomial) give

~~~math
 A\sim Z/2,\quad D\sim 2Z^3L/9,\quad
 \sum_m a_m^2\sim3/2,\quad
 \sum_p a_p\ln p\sim W,\quad S_Y\sim 8W^2/3 .
~~~

At the leading rate $`J_\tau\sim W`$ and $2HAD\sim W/2$, so the scalar terms in (2) cancel up to $o(W)$. Fix $`0<\eta<1`$ and put $`x_1=c x`$ for any unit vector perpendicular to the constants. Choose

~~~math
 x_p=c\,\frac{\ln p}{J_\tau}T_p^{\mathsf T}x
             \quad(p\le(1-\eta)Y),\qquad x_p=0\quad\text{otherwise}.
~~~

The choice $c=\eta/3$ is admissible for all sufficiently large $Z$, since $`\ln Y/J_\tau\sim2/Z`$. Hence (2) gives

~~~math
  \sum_{p\le(1-\eta)Y}(\ln p)^2\|T_p^{\mathsf T}x\|^2
                     \le J_\tau^2+o_\eta(W^2).
~~~

The error is uniform in $x$. Each omitted squared norm is at most one. Letting $\eta$ tend to zero gives the transpose assertion.

## Passing to ordinary Frobenius

Let $`\delta_p`$ be the fraction of roots whose reductions at the chosen place are multiple roots of the reduction of $P$. Write $\mathfrak D$ for the absolute polynomial discriminant. Then

~~~math
   \delta_p\le 2v_p(\mathfrak D)/d .
~~~

Indeed a root of multiplicity $l\ge2$ contributes at least $l-1\ge l/2$ to the degree of the gcd of the reductions of $P$ and $P'$. This degree equals the nullity modulo $p$ of the Sylvester matrix and thus is at most $`v_p(\mathfrak D)`$. The nullity formula also holds if the derivative drops degree or vanishes, by monic division by $P$.

For a root $`z_j`$ with simple reduction the only factor in $`P(z_j^p)`$ of positive valuation corresponds to $`z_i`$ equal to its Frobenius image. That factor has valuation at least one. In the Frobenius permutation matrix delete the columns for multiple reductions and average over conjugation by $\mathcal G$. The resulting matrix has all row and column sums $`1-\delta_p`$ and is entrywise bounded by both $`F_p`$ and $`B_p`$. Divide it by $`s_p`$ to obtain a common part of $`F_p`$ and $`T_p`$. A nonnegative matrix with constant row and column sums has Euclidean operator norm equal to that sum, giving

~~~math
   \|F_p-T_p\|\le 2(1-(1-\delta_p)/s_p)
                        \le 2(\delta_p+s_p-1).                       \tag{3}
~~~

In (2) at $`x_m=0`$ the saving could retain $`s_p`$ as a factor of the summand. The scalar cancellation therefore gives $`\sum_p a_p(s_p-1)\ln p=o(W)`$. Also $`\sum_p\delta_p\ln p\le 2\ln\mathfrak D/d=O(W)`$ by the ordinary Vandermonde bound $\ln\mathfrak D\le d\ln d+2(d-1)H$. For fixed $\eta>0$ we have $`\ln p\ll_\eta W a_p`$ up to $(1-\eta)Y$. Using (3) and then letting $\eta$ tend to zero gives

~~~math
        S_Y^{-1}\sum_{p\le Y}(\ln p)^2\|F_p-T_p\|=o(1).
~~~

This transfers the transpose estimate to $`F_p`$. Each $`F_p`$ commutes with its transpose since both are averages over conjugacy classes in the group algebra. Thus $`\|F_p x\|=\|F_p^{\mathsf T}x\|`$ for each $x$, proving (1) by transfer back to $`T_p`$.

Equivalently, for **every nontrivial irreducible complex character** $\chi$ occurring in the permutation action on the roots,

~~~math
  \boxed{\displaystyle
   \frac1{S_Y}\sum_{p\le Y}(\ln p)^2
      \left|\frac{\chi(\sigma_p)}{\chi(1)}\right|^2
                  \le 3/8+o(1),}                                    \tag{4}
~~~

where $`\sigma_p`$ denotes the chosen Frobenius lift. Indeed a class average acts on an irreducible representation by a scalar, which is the displayed ratio by taking traces. The real quadratic estimate extends to complex vectors by summing the estimates on their real and imaginary parts. The error is uniform in the character and the choices at ramified primes. This includes the permutation action on embeddings of any subfield of $\mathbb Q(\alpha)$ by lifting functions to the roots. A nontrivial one-dimensional constituent is impossible since its character has modulus one.

## A pointwise estimate away from a small subspace

Now let $P$ be a reciprocal [strict degree record](../2026-12-22/the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices) of sufficiently large degree. Thus every nontorsion unit of smaller degree has log measure strictly larger than $H$. The torsion quotient hypothesis holds automatically. There is a common invariant subspace $U$ containing the constants, of dimension at most $O(H^2(\ln(3d))^{26})$, such that

~~~math
  \boxed{\displaystyle
   \left\|T_p\big|_{U^\perp}\right\|
    \ll \frac{pH/d+\sqrt{(\ln(2d)+pH)\ln(2d)/d}}{\ln p}
                          +\frac{(\ln(3d))^{26}}d .}                 \tag{5}
~~~

The same is true of $`T_p^{\mathsf T}`$. This tends to zero uniformly over $p\le Y$ as $H\to0$, since $YH\to0$. At the leading rate, (3) and the averaged comparison also give vanishing mean norm on $U^\perp$ for the ordinary Frobenius matrices.

First bound the fraction $`f_p`$ of transitions of $`T_p`$ in the same inverse pair. Explicitly it is $1/d$ times the sum of its entries with $`z_i\in\{z_j,z_j^{-1}\}`$. Since $`s_p\ge1`$, taking the two products of differences and using the unit norm gives

~~~math
 f_p\ln p \le \frac1d\sum_{m=p-1,p+1}
              \ln|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^m-1)| .
~~~

For every $m\ge1$ let $`P_m`$ be the polynomial on the powers of exponent $m$ and use the positive kernel above at $\tau=1/d$. Its sum $`v(P_m)`$ of Gram vectors satisfies
$`\|v(P_m)\|^2\ll d(\ln(2d)+mH)`$ by [the discriminant estimate (6)](mixed-resultants-of-ordinary-minima-at-the-leading-rate.md#a-positive-kernel-for-the-log-distances), since the roots are distinct. Since $`\|v(1)\|^2\ll\ln(2d)`$, pairing with $v(1)$ gives

~~~math
 \ln|P_m(1)|\le mH+\tfrac12-\langle v(P_m),v(1)\rangle
          \ll mH+\sqrt{d(\ln(2d)+mH)\ln(2d)} .
~~~

This gives the first term of (5) for $`f_p`$.

Use the [alternating blocks and sign dichotomy](../2026-12-22/the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices). The inverse pairs are partitioned into $t\ll H^2(\ln(3d))^{26}$ blocks of size $b=d/(2t)$, and the Galois action on the pairs contains the independent alternating groups on the blocks. Split functions on roots into the even and odd parts under inversion. Both are preserved by $`T_p`$ because simultaneous inversion preserves valuations of differences of units. In orthonormal pair bases, an even matrix entry is the sum of the two transition entries from one chosen root to the given pair, and the odd entry is their difference. The even matrix is doubly stochastic, its diagonal is constant $`f_p`$ by transitivity, and it dominates the odd matrix entrywise in absolute value.

On the even part put the block constants in $U$. Within each block the matrix has constant diagonal and constant off-diagonal by double transitivity. Between different blocks it is constant by independence. Thus on vectors of sum zero on each block it has norm at most $`f_p+1/(b-1)`$, since every within-block off-diagonal is at most $1/(b-1)$.

If independent even sign changes are present on each block, the odd matrix is diagonal. Indeed flipping one of two distinct coordinates and a third coordinate in its block fixes the other chosen coordinate and reverses the sign of the corresponding entry. The norm is then at most $`f_p`$. In the other case orient the pairs as in the sign dichotomy, so the pure independent alternating groups act without sign changes. Put the odd block constants in $U$ as well. The same constant-entry argument applies to the odd matrix by absolute domination. These arguments also work for the transposes. This proves (5) since $H$ is bounded at a record and $\dim U\le2t$.

## Scope of the estimate

For the [two-evaluation count](counting-the-two-evaluation-relations-and-an-abel-test-for-their-lengths.md) the pointwise estimate applies whenever the selected factor is a reciprocal strict degree record. The leading-rate estimate requires the additional asymptotic relation between $d$ and $H$. Neither estimate rules out a sequence with $H\to0$. For example, when the only block constants are the global constants, (5) already allows the left side of (1) to tend to zero.
