# Which rational dilates of a subgroup contain deficient binary multipliers?

For a prime $p$ put $n=\lceil\log_2p\rceil$. Let $K_p(x)$ be the reciprocal probability that two independent fair sums of subsets of $1,x,\ldots,x^{n-1}$ coincide. Their support has cardinality at least $K_p(x)$ by Cauchy–Schwarz. Call a nonzero multiplier deficient if
~~~math
                K_p(x)\le D(p)=\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.
~~~
Fix a height cap $T(p)\ge2$ with $\ln T(p)=o(\ln p)$. The height of a positive reduced rational $a/b$ is $\max(a,b)$. All cosets are multiplicative.

**Theorem.** Fix an integer $k\ge2$ and a nonnegative function $\eta(p)\to0$. On a density-one set of primes, for every sufficiently large $p$, take any subgroup $H$ of size at most $p^{k/(k+1)+\eta(p)}$ and any $z\in\mathbb F_p^\times$. Form the set of positive rationals
~~~math
       E=\{q:\mathrm{height}(q)\le T(p),\quad
                   zqH\text{ contains a deficient point}\}.
~~~
If $E$ is nonempty, then for any $q_0\in E$ the rational numbers $q/q_0$ for $q\in E$ generate a multiplicative group of rank at most $k-1$. If $H$ contains a deficient point of multiplicative order at least $n$, the bound improves to $k-2$. These ranks are taken before reduction. Only the additional point used for the improvement needs the order hypothesis.

In particular, among all prime numbers $q\le T(p)$ at most $k$ of the cosets $zqH$, counted by their prime labels, can contain even one deficient multiplier. With the extra point in $H$, at most $k-1$ can. Indeed ratios of any $s$ distinct primes to a further prime are multiplicatively independent by their valuations.

For $|H|\le p^{2/3+\eta(p)}$, a deficient point of order at least $n$ in $H$ forces $|E|\le1$ for every $z$. Consequently if $x$ is that point and $y$ is *any* deficient point, **every** multiplier in $qyH$ has more than $D(p)$ ordinary sums for every positive rational $q\ne1$ of the indicated height. Take $z=y$ and use $1\in E$. For $H=\langle x\rangle$, this includes all $qy x^j$ across the whole period. Earlier rational-multiple estimates allowed bounded lists of exponent patterns, and the subgroup test required rational witnesses inside the subgroup. [Rational products and binary collisions](../2026-12-11/binary-growth-at-rational-multiples-of-products-of-slow-multipliers.md) · [Small rationals inside a subgroup](full-width-binary-growth-in-subgroups-containing-small-rationals.md)

## Counting independent directions in the same subgroup

On a dyad $X<p\le2X$ put $L=\ln X$. Outside $o(X/L)$ primes, every deficient point $y$ is a root modulo $p$ of a monic irreducible unit polynomial from a common list of size $\exp(O(L/\ln L))$. The degrees are $O(L)$ and the log Mahler measures are bounded by an absolute constant. Cyclotomic polynomials may be kept. The inverse theorem at the floor width applies since adjoining another independent bit can only decrease collision probability. At the same primes we can require a nontorsion unit label for every deficient point of order at least $n$ by excluding small totients of divisors of $p-1$. [Catalogue for the square-root collision threshold](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Excluding cyclotomic labels at eligible orders](../2026-12-15/the-typical-binary-collision-exponent-at-every-exact-order.md#the-first-moment-within-one-order)

For the first bound take $q_0,\ldots,q_k$ from $E$ with $q_i/q_0$, $1\le i\le k$, independent, choosing one deficient $y_i$ from each $zq_iH$. For the improved bound use $k-1$ independent ratios and a deficient point $x\in H$ of order at least $n$. Choose unit labels for the $y_i$ and a nontorsion one for $x$ in the second case. At a single place above $p$ of their common splitting field, choose complex roots $\beta_i,\alpha$ reducing respectively to $y_i,x$. Such choices exist by factoring each monic polynomial before reducing at the place.

In both cases we obtain $k$ algebraic numbers reducing into $H$. These are
~~~math
              \frac{q_0\beta_i}{q_i\beta_0}
~~~
for the chosen independent ratios, together with $\alpha$ in the second case. They are multiplicatively independent. In any relation, the product of the rational contributions would be an algebraic unit because the $\beta_i$ and $\alpha$ are units. The only positive rational unit is one. Independence of the rational ratios now kills all the exponents of those ratios, and any remaining power of the nontorsion $\alpha$ must have exponent zero.

For a subgroup of size at most $Y$ put $V=\lceil Y^{1/k}\rceil$. Two among the $(V+1)^k$ products of the reductions with exponents in $[0,V]$ coincide. For some nonzero integer vector of norm at most $V$ in the maximum norm, the product of powers equals one modulo $p$. Write the scalar rational part of that product as $A/B$ in lowest terms. If $T_X$ bounds the rational heights in the dyad, then $\ln\max(A,B)\ll_k V\ln(2T_X)$. The integer
~~~math
           N_{F/\mathbb Q}(A u-B)
~~~
is nonzero by independence and divisible by $p$. Here $u$ is the corresponding product of powers of unit roots and $F$ is the field generated by the chosen tuple of roots. Each unit and its inverse have all conjugates bounded by a constant, by the uniform measure bound. Their exponents sum in absolute value to $O_k(V)$. Thus the log absolute norm is at most $O_k([F:\mathbb Q]V\ln(2T_X))$, and $[F:\mathbb Q]\le (C L)^{k+1}$.

There are at most $X^{o(1)}$ tuples of roots and rationals, uniformly for the prescribed height function: one may take $T_X=\max_{X<p\le2X}T(p)=X^{o(1)}$. Summing over those tuples and the $O_k(V^k)$ vectors gives total log prime weight at most $A_X Y^{(k+1)/k}$ with $A_X=X^{o(1)}$ independent of $Y\ge1$. This sum uses only the tuples with the stated independence and, where needed, nontorsion. It covers every $z$ and every eligible subgroup without counting either of them.

Take $\rho=k/(k+1)$ and $Y=X^\rho e^{-w}$ with $w=o(L)$ tending to infinity and $\ln(2A_X)=o(w)$. This excludes $o(X/L)$ primes through $Y$. For larger subgroup orders up to $(2X)^{\rho+\sup\eta(p)}$, the complementary divisor of $p-1$ must lie in an interval whose endpoints are both $X^{1-\rho+o(1)}$ with logarithmic ratio $o(L)$. Since $1-\rho<1/2$, Ford's shifted-prime divisor estimate removes $o(X/L)$ further primes. The sup is over the given dyad. Summing dyads proves the theorem. [Shifted-prime endpoint argument](full-width-binary-growth-in-subgroups-containing-small-rationals.md#the-endpoint-in-the-order-interval) · [Ford, Theorems 1 and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf)

## Separation along the cosets of powers of two

Fix $0<\rho<2/3$ and $\gamma>0$ with $2\gamma+3\rho/2<1$. On density-one primes suppose $|H|\le p^\rho$ and $H$ contains a deficient point $x$ of order at least $n$. For every $z\ne0$, if two distinct integer indices $t,t'$ have deficient points in $2^t zH$ and $2^{t'}zH$ respectively, then
~~~math
                         |t-t'|>p^\gamma .
~~~
This applies to arbitrary integer indices, including repeats of the same coset. In particular among any block of $\lfloor p^\gamma\rfloor+1$ successive indices at most one coset, counted by index, contains any point with $K_p\le D(p)$.

Indeed take $t>t'$, $d=t-t'$, $q_1/q_0=2^d$ and use the two independent directions in the preceding proof. It is enough to take $q_0=1$ by absorbing the original starting coset into $z$. For $d\le(2X)^\gamma$ the list of integer differences has size $O(X^\gamma)$ and each scalar rational product in a norm has log height $O(VX^\gamma)$. The other lists cost $X^{o(1)}$, giving total log prime weight at most $X^{2\gamma+3\rho/2+o(1)}$ with $Y=(2X)^\rho$. This is $o(X)$, as required.

These conclusions constrain which other cosets a deficient input can reach. Establishing a deficient point in a second rational dilate for every candidate subgroup, or ruling out deficiency at the original point by other means, remains open.

## A bound at subgroup sizes approaching the full exponent

There is an absolute constant $C>0$ such that on a density-one set of primes the following holds simultaneously for **all**
~~~math
 |H|\le p\exp\!\left(-\frac{C\ln p}{\sqrt{\ln\ln p}}\right),
 \qquad z\in\mathbb F_p^\times .
~~~
Among the prime numbers $q\le\exp(\ln p/\ln\ln p)$, at most $\sqrt{\ln\ln p}+1$ give a coset $zqH$ containing a deficient multiplier. Every multiplier in each remaining coset gives more than $D(p)$ distinct ordinary subset sums. Both the subgroup and its translate are unrestricted within the displayed size condition.

To keep track of constants, take $L=\ln X$ and $k=\lfloor\sqrt{\ln L}\rfloor$ for the whole dyad. Use the unanchored proof with rational height bounded by $\exp(2L/\ln L)$. The number of choices for all the labels, their roots, and the rational tuple has logarithm $O(kL/\ln L+k\ln(2L))$ with absolute constants. The degree of their compositum is at most $(C_1L)^{k+1}$. The archimedean bound in any embedding for the logarithm of the norm factor before forming its norm is $O(k V(1+L/\ln L))$ since the unit ratios have uniformly bounded conjugate moduli and inverses. For $Y\ge1$ the number of vectors is at most $(5Y^{1/k})^k$. Combining the bounds, the logarithm of the total log prime weight is at most
~~~math
  (1+1/k)\ln Y+C_2(kL/\ln L+k\ln(2L))
~~~
with an absolute $C_2$. Choose $Y=X\exp(-C_3 L/\sqrt{\ln L})$ with a sufficiently large absolute $C_3$. The last upper bound is at most $L-L/\sqrt{\ln L}$ for all sufficiently large $X$. Its dyadic prime divisors number $o(X/L)$. Enlarging the absolute constant in the claimed subgroup cutoff covers the variation of $p$ within a dyad. The rank argument now excludes $k+1$ distinct bad prime labels, proving the bound.

Distinct labels also give a lower bound on the number of **distinct** certified cosets. Let $T=\exp(\ln p/\ln\ln p)$ and use the integer $k$ from this dyad. Each coset of $H$ can contain at most $k$ primes from $[2,T]$. Indeed translate that coset to $H$ and apply the uniform bound to the translated prime labels, since $1\in H$ has at most $n+1$ subset sums and is deficient for large $p$. It follows that every $z$ gives at least $(\pi(T)-k)/k$ distinct cosets $zqH$ consisting entirely of multipliers above the threshold.
