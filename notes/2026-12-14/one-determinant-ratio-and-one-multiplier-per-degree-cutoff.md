# One determinant ratio and one multiplier per degree cutoff

At each integer cutoff $D\ge23$, two integer determinants select one polynomial. A rule using multiplicative orders then selects one prime and one root. The frequency count at this single root recovers the optimal exponent of the full near-maximal exponential-sum problem in the limit. The selection uses neither the frequency count nor a Mahler measure as input. There is also an equivalent inequality entirely in integer matrices.

## The integer inequality to prove

Form the finite list of monic irreducible reciprocal polynomials $P\in\mathbb Z[T]$ of even degree $8\le d\le D$, with constant term one, coefficients of magnitude at most $2^{d+1}$, and with no quotient of two distinct complex roots a root of unity. The last condition is a finite test. For each $2\le q\le 2d^4$, check that the polynomial with roots $\alpha_1^q,\ldots,\alpha_d^q$ is squarefree. A torsion quotient of order $q$ has $\varphi(q)\le d^2$ by adjoining the two roots, and $q\le2\varphi(q)^2$ by the prime-power formula.

Write $P=\sum_{i=0}^d c_iT^i$ and set $c_i=0$ outside $[0,d]$. Define

```math
 A_k(P)_{ij}=\sum_{t\in\mathbb Z}c_t c_{t+i-j}
 \quad(0\le i,j\lt k),\qquad
 \Delta_k(P)=\det A_k(P),\qquad \Delta_0(P)=1.
```

These are positive integer determinants of symmetric Toeplitz matrices. **The remaining inequality is to prove that there is an absolute $\epsilon>0$ such that for every sufficiently large $D$ and every polynomial on its list,**

```math
             \Delta_{D^2}(P)\ \ge\ (1+\epsilon)\Delta_{D^2-1}(P).       \tag{1}
```

It suffices to test one index $k=D^2$ for each list. A finite computation can compare all the ratios exactly. Choose $P_D$ giving the smallest one, resolving ties by degree and then lexicographic order of coefficients starting with the constant term.

## Why the last determinant ratio suffices

Let $H(P)=\ln M(P)=\sum_i\ln\max(1,|\alpha_i|)$, and let $h_D$ be the minimum $H$ on the list. Write $c_0=\ln(6/5)$. Then $0<h_D<c_0$. We use the following bounds from the earlier reduction. A degree-ten example has a noncyclotomic irreducible factor with $0<H<c_0$, and every irreducible unit polynomial of degree at most seven has measure greater than $121/100$ unless it is cyclotomic. At measure strictly between $1$ and $6/5$, an irreducible integer polynomial with nonzero constant coefficient is, up to sign, monic reciprocal with constant term one. Its coefficient magnitudes are at most $\binom di M(P)<2^{d+1}$. [Degree-ten example and finite obstruction](one-order-interval-for-near-maximal-exponential-sums.md) · [Small-degree and reciprocity bounds](near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)

The restriction on root quotients preserves the minimum. Partition the conjugates of a reciprocal nontorsion unit according to whether their quotient is a root of unity. Galois conjugation permutes the classes transitively, so they all have the same size $s$. Take the product within each class. It equals a root of unity times the $`s`$th power of any member. Products from different classes therefore have nontorsion quotient. These distinct products form a full conjugacy orbit of units, closed under inversion. Their irreducible polynomial has degree at most the original degree and the same $H$, since the conjugates within each class have equal modulus. A source with $0<H<c_0$ thus gives a member of our list at the same cutoff. In particular $h_D$ is the logarithm of the least nontrivial Mahler measure up to degree $D$, for primitive irreducible integer polynomials with nonzero constant term.

For $K=D^2$ put $u_D=\frac12\ln(\Delta_K(P_D)/\Delta_{K-1}(P_D))$. We have the explicit bounds

```math
 h_D\le H(P_D)\le u_D\le h_D+\sigma_D,\qquad
 \sigma_D=\frac{(D-1)c_0+(D/2)\ln(D^2+D)}{D^2}.                       \tag{2}
```

To prove them, take the coefficient columns of $P,TP,\ldots,T^{k-1}P$ in $k+d$ rows. Their Gram matrix is $A_k$. The squared distance of the last column from the span of the preceding ones is $\Delta_k/\Delta_{k-1}$. Its square root is the least coefficient norm of $PQ$ over monic real $Q$ of degree $k-1$. This norm is at least $M(P)$ by Jensen and Parseval. Multiplication of a previous minimizer by $T$ shows that the distances are nonincreasing. Consequently

```math
 M(P)\le\sqrt{\Delta_K/\Delta_{K-1}}\le \Delta_K^{1/(2K)}.            \tag{3}
```

For the opposite estimate let $V$ have rows the coefficients of $T^j\bmod P$, $0\le j<K+d$. The columns of $V$ are orthogonal to the $K$ shift columns. Complementary maximal minors of these two full-rank matrices agree up to sign. Indeed their exterior products span complementary orthogonal lines under the Hodge star, and the proportionality factor has absolute value one since the top $d$ rows of $V$ form the identity and the bottom $K$ rows of the shift matrix are triangular with diagonal one. Cauchy–Binet gives $\Delta_K=\det(V^{\mathsf T}V)$. Multiplying $V$ by the square Vandermonde matrix of the roots gives the columns $(\alpha_i^j)_{j<K+d}$. Hadamard's inequality and the nonzero integral discriminant yield

```math
 \sqrt{\Delta_K}\le
 \frac{(K+d)^{d/2}e^{(K+d-1)H(P)}}{\sqrt{|\mathop{\mathrm{disc}}P|}}.
```

Evaluate (3) at a minimizer of $H$ and use the definition of $P_D$ to obtain (2). In particular $`u_D\to h_*=\inf_D h_D`$. This proves that (1) is equivalent to $`h_*>0`$, with $`\exp(2h_*)`$ the limiting minimum determinant ratio. The bound in (2) compares two quantities at the same finite cutoff. It gives no rate at which $h_D$ approaches $`h_*`$.

**For positivity alone it suffices to set $D=d$.** Thus each polynomial needs only the single comparison at its own degree squared. Indeed if $`h_*=0`$, there are listed polynomials of degrees $d\to\infty$ with $H\to0$, by finiteness through every fixed degree. For each of them the bounds above at $k=d^2$ give

```math
 H\le\frac12\ln\frac{\Delta_{d^2}}{\Delta_{d^2-1}}
 \le H+\frac{(d-1)H+(d/2)\ln(d^2+d)}{d^2}\ \longrightarrow\ 0.
```

Conversely, if $`h_*>0`$, (3) gives a common factor $`e^{2h_*}`$ at every index. One can therefore use different positive constants in a fixed finite partition of the polynomials and take their minimum. The outstanding task is to bound the ratio uniformly on every part.

## One prime, one root, and two choices of width

Set $p_{22}=2$. Let $p_D$ be the least prime greater than both $p_{D-1}$ and $2^{2^{D^2}}$ at which $P_D(T^{D!})$ splits into distinct linear factors and every root of $P_D$ and every quotient of two distinct roots of $P_D$ has multiplicative order greater than $\sqrt{p_D}$. Let $x_D$ be the least positive root of $P_D$ modulo $p_D$. Every one of the indicated orders divides $(p_D-1)/D!$, since the field contains all the $`D!`$th roots of each marked root, as well as the $`D!`$th roots of unity.

This search terminates for each $D$. Fix its polynomial and the splitting field of $P_D(T^{D!})$. Completely split primes have positive density by Chebotarev. Each of the finitely many characteristic-zero roots and quotients is a nontorsion unit. For a unit with minimal polynomial $Q$, the nonzero resultants with $T^j-1$ have logarithm at most $(\deg Q)\ln2+j\ln M(Q)$. For $X<p\le2X$ their product through $j=\lceil\log_2(2X)\rceil$ therefore excludes only $O_Q((\ln X)^2)$ primes. This disposes of the smallest orders. On a density-one set of primes the short-relation theorem excludes all remaining orders through $\sqrt p$ for every root of this fixed $Q$, because its degree and coefficients eventually fall inside the theorem's relation box. Apply this to the finite list and then intersect with the split primes. The prime density may depend on the fixed cutoff. [Short-relation sieve through square-root order](the-independent-phase-count-at-every-order-through-the-square-root-on-typical-primes.md#excluding-short-congruences-at-all-these-orders)

For either $b=D^2$ or the original width $b=\lfloor\log_2\lceil\log_2 p_D\rceil\rfloor$, define

```math
 E_{D,b}=-\frac1b\ln\left(\frac1{p_D}
 \#\left\{\xi\bmod p_D:
  \left|\sum_{j=0}^{b-1}\exp(2\pi i\xi x_D^j/p_D)\right|\ge b-1\right\}\right).
```

For both choices,

```math
 h_D\le E_{D,b}\le h_D+\sigma_D+
                  \frac{\ln(\sqrt2\,\pi)+(3/2)\ln D}{D}.                \tag{4}
```

For the upper bound in (4) use the ellipsoid estimate for a marked polynomial of degree $d$. Its lattice proof applies at any width $b\ge d$ and gives

```math
 E_{D,b}\le (1-1/b) H(P_D)+
                 \frac d b\ln(\sqrt2\,\pi\sqrt{bd}).
```

Use $d\le D$, $b\ge D^2$, and that $`\ln(\sqrt2\,\pi\sqrt{bD})/b`$ decreases there. [Ellipsoid estimate and proof](the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#a-lower-bound-from-any-marked-unit-polynomial)

For the lower bound let $m=b-1$. Every integer relation $Q(x_D)=0\bmod p_D$ of degree below $m$ and coefficient magnitudes at most $m^6$ is divisible by $P_D$ over the integers. Otherwise $p_D$ divides a nonzero resultant with logarithm at most $bH(P_D)+7D\ln b<20b^2<\ln p_D$. Here $H(P_D)\le\ln((D+1)2^{D+1})$ by the coefficient bound. The last comparison holds for both stated widths since the natural width is at least $D^2\ge529$. Thus the short Fourier labels all lie in the lattice of multiples of $P_D$. The Fourier estimate for this lattice, with width $b$ and kernel cutoff $m^6$, gives

```math
 e^{-bE_{D,b}}\le (59/2)(8/15)^d
                    \max\{e^{-H(P_D)},4/5\}^{b-1-d}.
```

In detail, adjacent phase differences from a counted frequency have a lift of norm at most $1/2$. The periodized kernel with the Fejér cutoff bounds the mass of that ball by $59/2$ times a sum of nonnegative Fourier coefficients. In the $d$ directions orthogonal to the shifts each coefficient contributes the kernel value $8/15$ at zero. Along each shift direction the one-dimensional progression sum is at most the larger of $4/5$ and the reciprocal Gram–Schmidt length. Each such length is at least $M(P_D)$ by (3). The exclusion of nonmultiple labels above justifies extending the sum to the whole shift lattice at either width. Since $\lambda=e^{h_D}<6/5$, multiplication by $\lambda^b$ bounds the right side by $(59/2)(6/5)(16/25)^8<1$, proving (4). [Fourier estimate for polynomial multiples](near-maximal-frequency-counts-at-orders-with-small-totient.md#the-finite-resultant-test)

Finally, a violation of the full bound at an exponent $0<c\le c_0$ and sufficiently large natural width produces a fixed irreducible unit polynomial with $0<H<c$. The class-product argument puts its measure in some finite list, so every $`c\le h_*`$ works on the full range. Conversely every $`c>h_*`$ fails at the chosen root for every sufficiently large $D$, by (4) at the natural width. Hence either choice of width at this single root per stage has **exactly the same admissible positive exponents**, including the endpoint if it is positive, as the original estimate at every sufficiently large prime and every eligible multiplier. Equation (1) and the positivity of this exponent remain open. [Full-order obstruction](one-order-interval-for-near-maximal-exponential-sums.md#how-a-failed-exponent-gives-a-fixed-polynomial)
