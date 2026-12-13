# The joint Fourier law of two windows of consecutive powers

Put $n=\lfloor\log_2 p\rfloor$ and let $K_2(y)$ be the reciprocal collision probability of the ordinary fair binary sum on $1,y,\ldots,y^{n-1}$ in $\mathbb F_p$. Put $X_i=(\xi y^i\bmod p)/p$ in the circle, using one uniform $\xi\in\mathbb F_p$. We consider two windows with sites $gI$ and $v+gJ$, where $I,J\subset[0,B]\cap\mathbb Z$, $g\ge1$, and the sites are distinct and belong to $[0,n)$. A common translation of both windows gives the same law. We take $0\le v<n$ and $g\le n$.

Fix an integer $B\ge1$ and $\kappa>0$. There are constants $\rho,\eta>0$ depending only on them, and a set of primes of relative density one, with the following property at all sufficiently large primes of that set. It holds simultaneously for all $y$ with $\operatorname{ord}_p(y)>p^{1/3}$ and $K_2(y)\le p^\rho$.

* For each $g,I,J$, at all but $O_{B,\kappa}(n^\kappa)$ displacements $v$, the joint distribution of the two windows differs from uniform product measure on every product of arcs by at most $O_B(p^{-\eta})$.
* At every displacement there is an explicit description up to the same error. Either the reference law is uniform product measure, or it is uniform measure on a subtorus defined by a single rational function $f(t)$ of degree at most $B$ with $f(t)f(1/t)=1$. For an integer frequency vector, write its two coordinate polynomials as $P(t)=\sum_{i\in I}a_i t^i$ and $Q(t)=\sum_{j\in J}b_jt^j$. The subtorus annihilates exactly the frequencies satisfying $P+fQ=0$ in $\mathbb Q(t)$. Its marginal on either window is uniform product measure. The rational function satisfies $f(y^g)=y^v\bmod p$.
* If $(I-I)\cap(J-J)=\{0\}$, the uniform product law applies at every displacement. For example one may take $I=\{0,\ldots,k-1\}$ and $J=\{0,k,\ldots, (l-1)k\}$ whenever the stated width condition holds.

The exponent $\rho$ can decrease as the window span or the requested saving increases. A statement about a fixed number of windows leaves open the exponential lower bound at all high-order marks.

## A sieve for the coefficient polynomials

Choose a positive integer $s$ with $B/s\le\kappa$, and put $L=2sB$. For each $D\ge1$ there is $m_D>0$ such that every nontorsion algebraic unit $z$ of degree at most $D$ has $\ln M(z)\ge m_D$. Indeed the monic integral polynomials of bounded degree and measure at most two have bounded coefficients. Kronecker's theorem excludes measure one, leaving a finite set to minimize over.

If $\alpha$ is an algebraic unit, $E=\mathbb Q(\alpha^g)$, $d=[\mathbb Q(\alpha):E]$, and $w=N_{\mathbb Q(\alpha)/E}(\alpha)$, then $w^g=(\alpha^g)^d$. For absolute logarithmic height this gives $h(w)=d h(\alpha)$ and

$$
     \ln M(\alpha)=[E:\mathbb Q]h(w)\ge\ln M(w).
$$

Thus every nontorsion unit root of a nonzero $R(X^g)$, $\deg R\le L$, has log measure at least $m_L$. This applies even when the dilation $g$ grows with $p$.

For the second family put $P^\#(t)=P(1/t)$ and similarly for $Q$. Suppose $P,Q$ are supported in $[0,B]$ and $PP^\#\ne QQ^\#$ as Laurent polynomials. A reciprocal nontorsion unit root $\alpha$ of $P(X^g)+X^vQ(X^g)$ also vanishes under that polynomial at $\alpha^{-1}$. Multiplication eliminates $\alpha^v$ and yields $(PP^\#-QQ^\#)(\alpha^g)=0$. After multiplying by $t^B$ this is a nonzero polynomial of degree at most $2B$. Hence $\ln M(\alpha)\ge m_{2B}$. A nonreciprocal nontorsion unit has measure at least the plastic number by Smyth's theorem. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For either family this gives a number $c=c_{B,s}>0$ such that every nonzero nontorsion algebraic root of a label has native binary collision probability at most $\exp(-cn)$ at width $n$. For any nonunit root the binary map is injective, since a nonzero difference of binary words, after trimming a monomial, is monic up to sign with constant term $\pm1$. For a unit root of measure $M>1$ use the bound $\exp[-n(1-M^{-2})/2]$ on its largest atom. The collision probability is at most that largest atom. [Finite Gaussian bound for ordinary binary words](three-fourier-phases-at-high-order-multipliers-with-small-binary-support.md)

Take $0<\rho<\min(1/4,c/(2\ln2))$ and $\eta=1/[16(s+1)^2(B+1)]$. On a dyad $X=2^n\le p<2X$ put $T=\lfloor X^\eta\rfloor$. At all but a relative-density-zero set of primes, no eligible $y$ with $K_2(y)\le p^\rho$ can satisfy any of the following congruences:

1. $R(y^g)=0$ for a nonzero $R$ of degree at most $L$ and coefficient height at most $2((B+1)T)^{2s}$.
2. $P(y^g)+y^v Q(y^g)=0$ with $PP^\#\ne QQ^\#$, with degrees at most $B$ and coefficient height at most $T$, and with the nonzero terms in the two windows at disjoint original sites.

To check the prime count, enumerate all the labels in both families, allowing $g\le n$ and $0\le v<n$. There are at most $O_{B,s}(n^2 X^{1/4})$, since the first family's exponent in $X$ is $2s(2sB+1)\eta<1/4$ and the second's is $2(B+1)\eta<1/4$. After division by their content and removal of an initial monomial each label is nonzero integral, has degree $O_{B,s}(n)$ and log measure $O_{B,s}(n)$. No removed content is divisible by $p$ for large $p$: the coefficient caps are smaller than $X$, and the disjoint-site condition prevents overlapping terms in the second label.

For a fixed irreducible factor $H$ and a fair word difference $F$ not divisible by $H$, the nonzero integer resultant has magnitude at most $n^{\deg H} M(H)^{n-1}$. Its logarithm is $O_{B,s}(n^2)$, so it has $O_{B,s}(n)$ prime divisors in the dyad. A cyclotomic factor cannot mark one of the eligible $y$, since a cyclotomic polynomial of degree at most $O_{B,s}(n)$ has order $O_{B,s}(n^2)$. For any other factor the probability $H\mid F$ is at most $e^{-cn}$. Choose one eligible root per offending prime before taking the expectation over $F$. Its collision probability exceeds the native probability by at least $\tfrac12(2X)^{-\rho}$ for large $X$. The resultant count bounds the sum of these excesses by $O_{B,s}(n)$. After allowing $O_{B,s}(n)$ factors per label, all offending primes number $O_{B,s}(n^4 X^{1/4+\rho})$. This is a relative-density-zero set after summing the dyads.

## The distribution for a fixed displacement

Write $t_0=y^g$ and $z=y^v$. A frequency $(P,Q)$ survives averaging over $\xi$ precisely when $P(t_0)+zQ(t_0)=0$. If its coefficients have magnitude at most $T$ and it is nonzero, both $P(t_0)$ and $Q(t_0)$ are nonzero by the first exclusion. The second exclusion forces $PP^\#=QQ^\#$. If $(P_0,Q_0)$ is one such frequency then any other short surviving frequency has

$$
                 (P Q_0-P_0Q)(t_0)=0 .
$$

This polynomial has degree at most $2B$ and coefficient height at most $2((B+1)T)^2$, so the first exclusion makes the identity exact in $\mathbb Q[t]$. Conversely every integral pair satisfying that identity survives, by $Q_0(t_0)\ne0$. Consequently all Fourier coefficients through height $T$ agree with those of uniform measure on the annihilator of the rational subspace $P+fQ=0$, with $f=-P_0/Q_0$. This annihilator is a connected subtorus since the integral points of the subspace form a saturated lattice. The function is defined modulo $p$ at $t_0$ using the displayed denominator. It obeys $f f^\#=1$. Its degree as a rational map is at most $B$. There is no nonzero annihilating frequency within a single window, hence both window marginals of this reference law are product measure. When there is no nonzero short surviving frequency, use product measure on all coordinates.

For completeness the passage to arcs loses $O_B(1/T)$. On the circle smooth each interval indicator by the normalized square of the Fejér kernel of order $\lfloor T/2\rfloor$. The smoothing kernel is nonnegative of mass one and degree at most $T$, and is $O(\min(T,T^{-3}\|x\|^{-4}))$ by the sine formula and its normalization. Its first absolute moment is $O(1/T)$. Translating an arc by $x$ changes its indicator on a set of measure at most $2\|x\|$ and of uniform prime-grid mass at most $2\|x\|+O(1/p)$. Both laws therefore admit the smoothing with $O_B(1/T)$ error by telescoping the product of the bounded functions. The smoothed expectations agree by the frequency calculation. Finally, $PP^\#=QQ^\#$ forces identical support spans of $P$ and $Q$, as the extreme terms have nonzero coefficients. Under the difference-set assumption the spans must both be zero. Then $f=\pm t^b$ and $y^v=\pm y^{gb}$ would make two distinct original sites equal up to sign, which the order bound precludes. This proves the third assertion.

## Counting the displacements with a surviving short frequency

Choose one $f_v=-P_v/Q_v$ as above for each such $v$. The rational functions are distinct even up to sign: their reductions are $y^v$ and all these values are distinct up to sign for $0\le v<n$. Their divisors on the projective line over $\mathbb Q$ are antisymmetric under $t\mapsto1/t$ since $f_v f_v^\#=1$. Keep one closed point from each two-element orbit of that involution. In those integer coordinates every divisor has sum of absolute values at most $B$: its total degree of zeros, counting their field degrees, is the degree of the map, at most $B$. Fixed points of the involution have zero coordinate. Rational functions with the same divisor differ by a rational constant, which here must be $\pm1$. Thus these divisor vectors are distinct.

If two subsets of $s$ displacements have the same integer sum, the products of the corresponding $f_v$ are equal at $t_0$. Clearing denominators using the chosen pairs gives a polynomial of degree at most $2sB$ and coefficient height at most $2((B+1)T)^{2s}$. The first exclusion shows it vanishes identically. Hence their sums of divisor vectors agree over the integers.

Let $r$ be the rational rank of the divisor vectors. Choose $r$ independent ones. The sums of their $s$-element subsets are all different, so the sums of the corresponding $s$ displacements are different integers in $[0,sn]$. Thus $\binom rs\le sn+1$ and $r=O_s(n^{1/s})$, which includes $r<s$. Project the rational span to $r$ pivot coordinates so the projection is injective. The projected integer vectors still have sum of absolute values at most $B$, and there are at most $O_B((r+1)^B)$ such vectors, by encoding each as a sum of at most $B$ signed unit vectors. It follows that there are $O_{B,s}(n^{B/s})$ exceptional displacements, as asserted. The estimates are uniform for the entire cyclic list at a given eligible $y$.
