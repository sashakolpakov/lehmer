# Rare interval hits force exponential subset-sum growth at every prime

Let $n=\lceil\log_2p\rceil$, where $p$ is prime, and suppose $\operatorname{ord}_p(x)\ge n$. Let $Z=\sum_{i=0}^{n-1}b_ix^i$ with independent fair bits and $S=\operatorname{supp}(Z)$. Use natural logarithms in
~~~math
                   W(n)=n\left(\frac{\log\log n}{\log n}\right)^4.
~~~
Fix a positive integer $D$ and $0<\delta<1$. There are constants $c,c'>0$ and a finite list of monic irreducible nontorsion unit polynomials, depending only on $D,\delta$, with the following property at every sufficiently large prime. If a polynomial $f$ of degree $D$ sends $Z$ into a translated arithmetic progression of length at most $p^{1-\delta}$ with probability at least $e^{-cW(n)}$, then $x$ is a root of a polynomial on the list modulo $p$, and
~~~math
                              |S|\ge e^{c'n}.                       \tag{1}
~~~
The progression may have any nonzero step. The statement holds for a translated progression of any fixed rank $r$ and parameter volume at most $p^{1-\delta}$, with constants allowed to depend also on $r$. It requires no condition on the first few powers. The previous unconditional finite-list theorem allowed any inverse polynomial in $n$ as the capture probability. [Previous inverse and fixed-source transfer](inverse-polynomial-mass-in-short-progressions-of-polynomial-word-values.md)

For example let $\tau=1.1762808\ldots$ be the degree-ten benchmark measure. For every fixed $K<2^{47}$ there is $c_K>0$ such that
~~~math
 |A+A|\le K|A|,\quad \Pr(Z\in A)\ge e^{-c_K W(n)}
       \quad\Longrightarrow\quad |A|\ge p^{\log_2\tau-o(1)}.         \tag{2}
~~~
The exponent is sharp for $2^{10}\le K<2^{47}$. In particular (1) gives exponential growth of the ordinary subset sums, even when the observed mass is smaller than every fixed power of $1/n$. The growth problem also asks about multipliers for which all these tests have smaller mass.

## From the observed words to a marked polynomial

It is enough first to work with an interval, absorbing its step into $f$. We use a sequential formulation to keep track of the constants. Put $u=\log(2/\Pr(f(Z)\in I))$. We show that along any sequence $p\to\infty$ with $u=o(W(n))$, a marked polynomial can be taken to have degree bounded by an absolute function of $D,\delta$. In the proof this eventual degree bound is the same fixed constant for every sequence. A diagonal contradiction then gives $c>0$ and a uniform onset for the theorem.

First obtain a *linear* interval hit on a contiguous block of length $\ell\ge(1-\delta/8)n$, with log inverse probability $O_D(u)$ and length $O_D(p^{1-\delta})$. For $D>1$ take $D-1$ initial disjoint blocks of length $\lfloor\delta n/(8D)\rfloor$ and use the remainder as the last block. Draw two independent sums on each initial block. By successive Cauchy–Schwarz and Jensen, all $2^{D-1}$ corner evaluations, using the same last-block sum, hit $I$ with probability at least $\Pr(f(Z)\in I)^{2^{D-1}}$. Each initial block has largest atom at most $\exp[-c_{D,\delta} n(\log\log n/\log n)^3]$. Indeed at logarithmic width $b$ and order at least $b$ a set of $\gg b(\log\log b/\log b)^3$ of its sites has distinct binary sums. Condition on the other bits. The chance of an equal pair on any initial block is therefore negligible compared with the simultaneous-hit probability. Fix unequal initial pairs retaining at least half the latter probability over the last block. The alternating sum of the corners is affine linear on that block with nonzero slope, since the slope includes $D!$, the leading coefficient and the product of the nonzero differences. Its readings lie in the alternating sum of the intervals. For $D=1$ use the full block. [All-prime dissociation estimate](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width) · [Corner identity](inverse-polynomial-mass-in-short-progressions-of-polynomial-word-values.md#two-consequences-of-the-discrete-inverse-theorem)

Denote the linear interval length by $M$. Select a maximal subset of the $\ell$ scalar power coefficients whose distinct binary sums have pairwise circular distance greater than $M$ in $\mathbb F_p$. If the subset has size $b$, conditioning on the other bits gives hit probability at most $2^{-b}$, so $b=O_D(u)$. By maximality every coefficient is a signed sum of the selected ones plus a residue of absolute value at most $M$. Indeed a collision within distance $M$ upon adjoining a site must use that site with coefficient $1$ or $-1$. The selected sites themselves have the same representation without an error.

There is a single nonzero scalar giving least integer readings $y_i$ of scalar multiples of $1,x,\ldots,x^{\ell-1}$ with
~~~math
                   |y_i|\le p\exp[-c_{D,\delta} n/(u+1)].
~~~
For $b>0$ use the integers $0,\ldots,\lfloor p^{\delta/2}\rfloor$ and pigeonhole the $b$ selected phases in a grid of $\lfloor p^{\delta/(3b)}\rfloor$ intervals per coordinate. The positive difference $t$ makes each selected phase have distance $O(p^{-\delta/(3b)})$ to an integer. The sum of these errors costs a factor $b$, absorbed since $n/(u+1)\gg\log n$. The original reading error costs $tM=O_D(p^{1-\delta/2})$. At $b=0$ take $t=1$. Include the common linear slope and the shift of the original block in the scalar.

Choose an integer $a=\lceil C_{D,\delta}(u+1)\rceil$ with sufficiently large constant. Every $(a+1)$-minor of the Hankel matrix with rows $(y_i,\ldots,y_{i+a})$ is divisible by $p^a$, by its rank one modulo $p$. Hadamard's inequality or the determinant expansion and the last reading bound make its absolute value strictly less than $p^a$, since $a\log(2a)=o(n)$. There is a nonzero rational recurrence of order at most $a$. Trim its first and last zero coefficients and extend the corresponding initial readings by this recurrence. The extended sequence agrees with at least $\ell-a$ consecutive true readings. Its primitive integral least annihilator $G$ has degree between one and $a$ and satisfies $G(x)=0\bmod p$ by evaluation on the agreement block.

Take $k=\lfloor(1-\delta/2)n\rfloor$. Every difference $B$ of two width-$k$ binary words vanishing at $x$ annihilates this same rational sequence. On the first $a$ shifts in the agreement block its integer readings are multiples of $p$ of absolute value at most $k\max|y_i|<p$. The resulting $a$ zeros propagate by the recurrence, so $G\mid B$ over $\mathbb Q$. A collision must exist at width $k$, since otherwise the affine block has maximum atom at most $2^{-k}$ and its interval hit probability is at most $M2^{-k}=\exp(-\Omega_\delta(n))$. Choose a primitive irreducible factor $P$ of $G$ marked by $x$. Dividing a nonzero signed word makes $P$ monic up to sign, with unit constant term after excluding the factor $T$. Its roots all have modulus less than two. It is nontorsion: a cyclotomic conductor $s$ would satisfy $s\ge\operatorname{ord}_p(x)\ge n$ and $\varphi(s)\gg n/\log n$, whereas $d=\deg P\le a=o(n/\log n)$. Here $\varphi(s)\ge s/(1+\log_2s)$ follows by ordering the distinct prime factors. [Exact recurrence and transfer of signed returns](projective-intervals-of-every-fixed-sublinear-power-at-the-original-binary-width.md#the-affine-case-gives-a-bounded-degree-linear-recurrence)

Write $\alpha$ for a root and $H=\log M(P)$. Every modular fiber on the first $k$ bits lies in a single fiber over $\alpha$, by $G\mid B$. The native maximal atom is at most $e^{-k I(H)}$, where $I(H)\sim H$ at zero and increases to $\log2$ at infinity. Conditioning on the rest of the affine block gives its hit probability at most $M e^{-k I(H)}$. Thus $I(H)\le ((1-\delta)n\log2+O_D(u+1))/k$, bounded strictly below $\log2$. We have obtained $H\le H_\delta$ for a fixed constant, and $d=O_{D,\delta}(u+1)$. [Native maximum-atom bound and formula for $I$](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Why successful differences miss a positive fraction of the dimension

Return to the original polynomial event. Use $D$ consecutive blocks of length $m=\lfloor b_0n\rfloor$, with $b_0>0$ sufficiently small depending on $D,\delta,H_\delta$. Freeze remaining bits to preserve the event probability. On each block draw a pair of independent native sums $X_j,X'_j$ using $1,\alpha,\ldots,\alpha^{m-1}$. The block offsets are handled by powers of $x$ after reduction. The event that all $2^D$ corners succeed has probability at least $\Pr(f(Z)\in I)^{2^D}$. On success the native product
~~~math
                       w=\prod_{j=1}^D(X_j-X'_j)
~~~
has $|\lambda w(x)|_p\le 2^D p^{1-\delta}$ for one nonzero scalar $\lambda$ independent of the choices. This is the $D$th mixed difference of $f$. Each $w$ is an integer polynomial in $\alpha$ of degree at most $Dm$ and coefficient length at most $(2m)^D$.

Let $V$ be the rational span of the successful $w$ in $\mathbb Q(\alpha)$. For all sufficiently large $d$ depending only on $\delta$, its dimension is at most $(1-\kappa)d$ for a fixed $\kappa>0$ depending only on $\delta$. Otherwise choose $r$ independent successful values with $r-1\ge(1-\delta/2)d$. Let $y_j$ be their small integer readings modulo $p$, bounded by $M_0=2^D p^{1-\delta}$. Take $T=\lceil(4rM_0)^{1/(r-1)}\rceil$. The $(T+1)^r$ parameter vectors in $[0,T]^r$ have at most $2rTM_0+1$ different integer readings. Their difference gives a nonzero native algebraic integer $v=\sum_j c_jw_j$ with $|c_j|\le T$ and $v(x)=0$. Its integer norm is divisible by $p$. On the other hand,
~~~math
 \log|N(v)|\le d\log\big(rT(2m)^D\big)+DmH
   \le \frac{1-\delta}{1-\delta/2}\log p+O_D(d\log n)+Db_0nH_\delta .
~~~
Since $d\log n=o(n)$, taking $b_0$ small gives a contradiction. For example $\kappa=\delta/4$ works once $d\ge 8/\delta$. Divisibility of the norm follows by reducing the multiplication matrix of $v$ on $\mathbb Z[\alpha]$ and evaluating at $x$.

For any rational subspace $V$ of codimension $l$, the probability that the product $w$ belongs to $V$ is at most $D$ times the largest probability that $X_1$ belongs to a rational affine subspace of codimension $l$. A zero difference on any of the first $D-1$ blocks is bounded by this same maximum. Otherwise multiplication by their product is invertible. Freeze it and the independent copy on the last block.

A first bound on that affine probability is $(C/\sqrt{\lfloor m/d\rfloor})^l$ for an absolute $C$. Map to the quotient by the subspace, clearing denominators in rational coordinates. Each full block of $d$ consecutive powers spans the field, so select $l$ independent projected integer columns from it. Fourier inversion bounds an atom by the integral of the product of absolute cosine factors. Drop the unselected factors and use Hölder across the $\lfloor m/d\rfloor$ blocks. Within each block the independent integer columns send Haar measure on the $l$-torus to Haar measure. The bound follows from $\int_0^1|\cos(\pi t)|^j\,dt\le C/\sqrt{j}$. In particular, from the success probability and $d=O(u+1)$,
~~~math
                 d\log(n/d)\ll_{D,\delta} u+1                           \tag{3}
~~~
whenever $d\ge8/\delta$. Since $u=o(W(n))$, we have $\log(n/d)\gg\log\log n$, and consequently
~~~math
                 d\log n=o\left(n(\log\log n/\log n)^3\right).          \tag{4}
~~~

## A second bound on the same affine concentration

For $X=\sum_{i<m}b_i\alpha^i$, suppose a rational affine subspace of dimension $s\le(1-\kappa)d$ contains mass $\rho$. For all these marked units and fixed $H_\delta,\kappa$, if $d\log(2m)=o(mH)$ and $m\ge d$, then
~~~math
                         \rho\le e^{-c_{\kappa,H_\delta}mH}             \tag{5}
~~~
eventually, uniformly over the affine subspace.

To prove this, take a fixed positive integer $J$ and let $Y$ be the sum of $J$ independent copies of $X$. The resulting affine subspace of the same dimension contains mass at least $\rho^J$. Its number of possible native endpoints there is at most
~~~math
                         (1+4Jm e^{mH/d})^s.
~~~
Indeed scale each conjugate coordinate $\sigma$ by $Jm\max(1,|\sigma\alpha|^m)$, counting both entries of complex pairs. All endpoints have scaled supremum norm at most one. Any two distinct ones have scaled distance at least $(Jm)^{-1}e^{-mH/d}$ by the nonzero integral norm of their difference. Disjoint balls inside the real $s$-dimensional direction space give the claim by comparison of volumes, centering at one of the occupied points. Thus their log count is at most $(1-\kappa)mH+O_J(d\log(2m))$.

For small $H$ the native maximum-atom bound already gives $I(H)\ge(1-\kappa/4)H$ with $J=1$. For the remaining compact range $0<h_0\le H\le H_\delta$ take $J$ fixed and even, sufficiently large in terms of that range and $\kappa$. The centered binomial digit of $Y$ has mass $b(k)\le b(0)e^{-a k^2}$ at each integer, where $a=2/(J+1)$. In fact, for $0\le k<J/2$ its consecutive mass ratio is $(J/2-k)/(J/2+k+1)\le\exp[-a(2k+1)]$ by $\operatorname{arctanh}t\ge t$. Also $b(0)\vartheta(a)\to1$ as $J\to\infty$, where $\vartheta(v)=\sum_{z\in\mathbb Z}e^{-v z^2}$. The shifted Gaussian estimate for the lattice of native relations bounds the largest atom of $Y$ by
~~~math
                  b(0)^m\vartheta(a e^{2H})^{m-d}
                       \le [b(0)\vartheta(a e^{2H})]^m .
~~~
The deterministic centering shift does not affect atoms. The Gaussian estimate uses the primitive outer factor of the minimal polynomial and applies uniformly to every translated lattice fiber. Gaussian Riemann summation gives $\vartheta(a e^{2H})/\vartheta(a)\to e^{-H}$ uniformly on the compact range. Choose $J$ so the last bound is at most $e^{-(1-\kappa/4)mH}$. Multiplying by the endpoint count and then taking the $J$th root proves (5). [Shifted Gaussian estimate, equation (3)](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#a-triangular-gaussian-sum)

Dobrowolski's lower bound and $d\le n$ give $H\gg(\log\log n/\log n)^3$ for the marked units of sufficiently large degree, with bounded degrees handled by finiteness. Hence (4) implies $d\log(2m)=o(mH)$. By (5) the corner success probability is at most $D e^{-c_{\kappa,H_\delta}mH}$ if $d\ge8/\delta$. This contradicts $u=o(W(n))$, since $m$ is a fixed positive fraction of $n$. Thus every such sequence eventually has a marked unit of degree less than $8/\delta$, up to integer rounding. The roots have modulus less than two, so these degrees give a single finite coefficient list. For each fixed source on this list all modular collisions lift through width $\lfloor b n\rfloor$ for a sufficiently small fixed $b>0$. Indeed any signed difference $B$ at that width with $P\nmid B$ has a nonzero integer resultant of absolute value at most $n^d e^{bnH}<p$. At an expanding conjugate choose a fixed stride whose power has modulus at least two. At that stride the largest term in a signed difference strictly dominates all the preceding terms, so the bit sums are distinct. Taking the minimum growth exponent on the finite list proves (1) for every marking at large primes. For the diagonal argument, failure for each $c=1/j$ at arbitrarily large primes would give a sequence outside this same list with $u/W(n)\to0$. [Dobrowolski's degree-dependent bound](https://doi.org/10.4064/aa-34-4-391-401)

## Small doubling and cusp orders

A fixed-rank box of volume $V\le p^{1-\delta}$ dilates into a translated interval of length at most $p^{1-\delta/(3r)}$ at large $p$. Subdivide the circle of the $j$th generator into $\lceil L_j p^{\delta/(2r)}\rceil$ intervals for side length $L_j$. There are fewer than $p$ product cells, and subtracting two equal-cell readings yields the desired dilation up to a fixed constant, absorbed by a slightly smaller deficit. Apply the interval theorem to the scaled polynomial. Once the source belongs to the finite list, the fixed-source transfer on the original generators enlarges that box by $p^{o(1)}$ in volume to cover every bounded-digit word through width $D(n-1)+1$ after a common dilation. It applies because $\log(2/\Pr(f(Z)\in B))=o(n)$. [Transfer on the original generators](inverse-polynomial-mass-in-short-progressions-of-polynomial-word-values.md#bounded-rank-and-the-original-progression-generators)

For a fixed doubling bound $2^r\le K<2^{r+1}$ and any fixed positive size deficit, the rectification and covering theorem supplies a bounded number of rank-at-most-$r$ boxes of volume $O_K(|A|)$, covering $A$. One box retains the required mass up to a fixed factor. The preceding result therefore preserves the exact profile for any threshold with $\log(2/\eta)=o(W(n))$. The supremum of the attainable size deficits at degree $D$ remains
~~~math
             \sup_P \min(r,\deg P)\,
                    \frac{(1-D\log_2M(P))_+}{\deg P}.
~~~
Indeed the two full-word bounds for the recovered source apply to the enlarged box at the same exponent. The examples achieving the supremum in the limiting sense already capture every word. For (2) a single fixed size cutoff, for example $|A|\le p^{1/2}$, suffices before using the theorem. Therefore one fixed positive $c_K$ is allowed. For $K<2$ use the conclusion at $K=2$. [Rank profile and degree-ten plateau](additive-collision-doubling-after-independent-noise.md#the-exact-exponent-for-small-doubling-sets)

There is also a consequence for the Siegel unit of the original list. Under the capture hypothesis of (1), the fraction of frequencies $t$ satisfying $\sum_{i<n}\|tx^i/p\|^2\le n/24$ is exponentially small in $n$, at every sufficiently large prime. These quantities are orders at cusps of one modular unit. This follows from (1) and the translated dissociated-set estimate for the power progression. The result supplies an arithmetic condition on the word law that enforces exponential decay at these cusps. Whether every possible slow mark can be excluded remains open. [Cusp orders and binary growth](../2026-12-15/a-siegel-unit-counting-ordinary-binary-sums-in-one-prime-cycle.md#recovering-support-estimates-from-the-cusp-orders)
