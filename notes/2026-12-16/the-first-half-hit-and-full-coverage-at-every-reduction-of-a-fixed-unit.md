# When the target theta series reaches a linear Fourier index

Fix a monic irreducible integer polynomial $P$ of a nontorsion unit. Write $d=\deg P$, $M=M(P)$, $H=\ln M>0$, and let $u$ be the number of conjugates on the unit circle, counting both members of a nonreal pair. Take any odd prime $p$ and any $x\in\mathbb F_p$ with $P(x)=0$. For a residue $y$ define
~~~math
 V_w(y)=\min\left\{\sum_{j=0}^{w-1}(2v_j-1)^2:
 v\in\mathbb Z^w,\quad \sum_{j=0}^{w-1}v_jx^j=y\pmod p\right\}.
~~~
This is the first Fourier index of the series which sums $q^{\sum_j(2v_j-1)^2}$ over those words. At even $w$ it is a holomorphic modular form of weight $w/2$ on $\Gamma(16p^2)$. The cost $w$ corresponds exactly to ordinary binary words. [Theta transformation for this coset](the-first-fourier-index-of-a-target-theta-series-at-the-benchmark-width.md#modularity-and-a-value-at-the-square-torus)

Fix **any** real $E>M^2$. Let $T$ be the first width with $V_w(1/2)\le Ew$ and $C$ the first width with $\max_y V_w(y)\le Ew$. As $p\to\infty$ through primes admitting a root, both satisfy
~~~math
 T,\ C=\frac{\ln p-\tfrac12(d+u)\ln\ln p}{H}+O_{P,E}(1).             \tag{1}
~~~
The error is uniform in the choice of root and the same formula holds when only even widths are used. In particular $0\le C-T=O_{P,E}(1)$. The statement concerns weighted integer words. If $E=7/5$, at most $w/20$ digits in any qualifying word can lie outside $\{0,1\}$, because each such digit costs at least nine.

For the degree-ten benchmark $P_0(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$, the measure $\tau$ satisfies $\tau^2<7/5$, and $u=8$. Thus at **every** root of $P_0$ modulo an odd prime, the first half hit and full coverage at budget $7w/5$ occur at $(\ln p-9\ln\ln p)/\ln\tau+O(1)$. This includes roots of unrestricted multiplicative order. The coefficient nine comes from the ten dimensions of the number field and the eight unit-circle conjugates.

## Separating the two contributions to the first index

For $w\ge d$, put $k=w-d$ and
~~~math
 S_w=\prod_{P(\alpha)=0}\Big(\sum_{j<w,\ j\ge0}|\alpha|^{2j}\Big)^{1/2},
 \qquad R_w=(p/S_w)^{1/d}.
~~~
Let $\Delta_i$ be the Gram determinant of the coefficient vectors of $P,XP,\ldots,X^{i-1}P$, starting with $\Delta_0=1$. Then
~~~math
 \max(w,R_w^2/4)\ \le\ V_w(1/2)\ \le\ \max_y V_w(y)
 \ \le\ \sum_{i=1}^k\frac{\Delta_i}{\Delta_{i-1}}+O_P(R_w^2).       \tag{2}
~~~
In particular, the two costs in the middle are each comparable, with constants depending only on $P$, to
~~~math
                         w+(p e^{-wH}w^{-u/2})^{2/d}.                 \tag{3}
~~~

To see the lower bound, write $F(X)=\sum_jv_jX^j$ for any half hit. The integer norm of $2F(\alpha)-1$ is nonzero since $1/2$ is not an algebraic integer. It is divisible by $p$ by the common root modulo $p$. At each conjugate, bound this value by its evaluation row norm times $\|2v-e_0\|_2$. If $v$ minimizes the cost, this last factor is at most $\sqrt{V_w(1/2)}+\sqrt{w-1}\le2\sqrt{V_w(1/2)}$. Multiplying over the conjugates proves the claim.

For the upper bound let $L$ be the kernel in $\mathbb Z^w$ of evaluation at $x$ modulo $p$, and let $U$ be the lattice spanned by the $k$ consecutive shifts of $P$. Monic division shows that $U$ is saturated and consists of all integer vectors vanishing at $\alpha$. Project orthogonally off its real span by $\pi$. The projected lattice $\pi L$ has rank $d$ and covolume $p/\sqrt{\Delta_k}$, by extending a basis of $U$ to one of $L$. Each nonzero vector of $\pi L$ has norm at least $R_w$ by the same resultant argument, since projection preserves all evaluations. The complementary Vandermonde determinant gives $\sqrt{\Delta_k}\asymp_P S_w\asymp_P e^{wH}w^{u/2}$. Hence the product of the $d$ successive minima of $\pi L$ is $O_P(R_w^d)$ by Minkowski's second theorem. Its last minimum and covering radius are both $O_P(R_w)$, the latter by rounding in the parallelepiped of $d$ independent short vectors. This works for ramified primes as well. [Gram determinant estimate](../2026-12-15/the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#the-cost-of-each-independent-modular-relation-outside-the-characteristic-zero-kernel) · [Minkowski's second theorem](https://cseweb.ucsd.edu/~daniele/papers/bookChap1.pdf#page=13)

For each residue $y$ start with any integer representative word. Add an element of $L$ to bring its projection within $O_P(R_w)$ of $\pi(\mathbf1/2)$. Then subtract integer multiples of the shifts of $P$, in reverse basis order, rounding each Gram–Schmidt coordinate to the nearest integer. This preserves both the residue and the projection. The squared displacement from $\mathbf1/2$ within the span of $U$ is at most $\frac14\sum_{i=1}^k\Delta_i/\Delta_{i-1}$. The two displacements are orthogonal. Multiplication by four proves (2).

For completeness the sum of squared lengths here is $M^2k+uM^2\ln k+O_P(1)$ as $k\to\infty$. Indeed $r_i=\Delta_i/\Delta_{i-1}$ decreases by shift invariance of the projection problem and is at least $M^2$ by Jensen and Parseval. The estimate for $\Delta_k$ gives $\sum_{i\le k}\ln(r_i/M^2)=u\ln k+O_P(1)$. Subtract the partial sum at $\lfloor k/2\rfloor$ and use monotonicity to obtain $\ln(r_k/M^2)=O_P(1/k)$. The quadratic Taylor remainders are summable, proving the formula. [Gram ratios and their variational characterization](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## Locating the first width

Write $Q=\ln p$ and $w_0=(Q-(d+u)\ln Q/2)/H$. Since $S_w\asymp_P e^{wH}w^{u/2}$,
~~~math
 \frac{R_w^2}{w}\asymp_P
       \big(p e^{-wH}w^{-(d+u)/2}\big)^{2/d}.
~~~
At $w=w_0+s+O(1)$ this is bounded above and below by positive $P$-dependent constant multiples of $e^{-2sH/d}$, for each fixed $s$ as $p$ tends to infinity. A sufficiently large positive $s$ makes the projection contribution in (2) smaller than $(E-M^2)w/2$, so every target passes. At a sufficiently negative $s$ even the half target fails by (2). Appending a zero to a word adds one to its cost, so passing the linear budget persists at all greater widths. Rounding to even widths costs at most two sites. This proves (1).

The fixed-polynomial constants in (1) depend on the source. A separate uniform estimate permits its use when the degree grows. [Projection bounds at growing degree](uniform-covering-of-target-theta-cosets-at-growing-source-degree.md) · [A finite-field test at the earlier width](a-shorter-fourier-window-for-the-first-drop-after-a-binary-collision.md)
