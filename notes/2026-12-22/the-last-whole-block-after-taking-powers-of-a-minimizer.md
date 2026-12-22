# The last whole block after taking powers of a minimizer

For an $n$-bit prime $p$ let $`Y_l(u)`$ be the subset sums of $1,u,\ldots,u^{l-1}$ modulo $p$. Use natural logarithms and put

~~~math
   P=\ln p,\quad s_u=\frac1n\ln|Y_n(u)|,\quad
   J_u=\left\lfloor\frac{P}{ns_u}\right\rfloor,\qquad
   D_u=1-\frac{\ln|Y_{J_u n}(u)|-ns_u}{P}.
~~~

Let $x$ minimize $`s_x`$ among the multipliers of order at least $n$ at this prime. Write $`s=s_x`$ and $`J=J_x`$. Suppose $`s\sim h_n\to0`$, where $`h_n`$ is the least positive log Mahler measure of a unit of degree at most $n$. The [finite Abel test](a-finite-abel-test-at-the-last-whole-block.md#why-the-strict-inequality-suffices) gives such inputs under failure of uniform growth. There may be ties at a given prime. In this regime $`D_x\to0`$ by the same argument.

## One progression at a time

The following holds for **every** such minimizing multiplier. Take $k=o(J)$ satisfying both conditions below.

* Either $k=2$ or $k$ is odd.
* No two distinct prime factors $l,r$ of $k$ satisfy $l\mid r-1$.

This includes every prime, every power of an odd prime, and products with arbitrary multiplicities from any single interval $[B,2B]$ of primes with $B>2$. For the latter, note that the quotient $(r-1)/l$ would have to be even.

Write $`A_l(u)`$ for minus the log of the peak probability on independent fair bits. Then $x^k$ is eligible, and uniformly in integers $l$ with $n\le kl\le Jn$,

~~~math
         \boxed{\displaystyle
                A_l(x^k)\sim\ln|Y_l(x^k)|\sim kls .}                 \tag{1}
~~~

In particular

~~~math
      \boxed{\displaystyle
         s_{x^k}\sim ks,\qquad J_{x^k}\sim J/k,\qquad D_{x^k}\to0.}   \tag{2}
~~~

Thus the finite Abel average approaches $1/e$ again on passing to any of these powers, even if the new initial rate is an unbounded multiple of the minimum. The conclusion concerns the same prime throughout.

## Which powers can identify two roots

Use the monic polynomial $G$ from the [slope estimate (3)](a-finite-abel-test-at-the-last-whole-block.md#a-slope-forced-by-the-last-block). By the [exclusion of substitutions (6)](the-log-count-on-a-repeated-pattern-at-prime-periods.md#no-substitution-at-an-actual-minimum), it has a sole noncyclotomic irreducible factor $F$, simple, through $x$. Its log measure $H$ satisfies $`H\sim h_n`$. The gcd of the positive exponents of $F$ is one. By the [prime degree argument (4)](the-log-count-on-a-repeated-pattern-at-prime-periods.md#two-possibilities-near-the-minimum), no prime identifies distinct roots of $F$ under powering.

Suppose some allowed $k$ identifies two roots. Choose the smallest divisor $m>1$ of $k$ doing so, and write $`l_0`$ for its smallest prime factor. For a root $z$ of $F$ put $K=\mathbb Q(z^m)$ and $e=[\mathbb Q(z):K]>1$. The $e$ conjugates over $K$ have pairwise ratios of exact order $m$ by minimality. Writing them as $`z\zeta_m^j`$, the indices are all distinct modulo $`l_0`$. Thus $`e\le l_0`$.

In fact $e\mid m$. Put $g=\gcd(e,m)$ and $`w=N_{\mathbb Q(z)/K}(z)`$. Since $w^m=(z^m)^e$, a product of integer powers of $w$ and $z^m$ in $K$ equals $z^g$ times a root of unity. It is a nontorsion unit with log measure at most $(g/e)H$, by the absolute height formula. If $`g<e`$ then $g/e\le1/2$, contrary to $`H\sim h_n`$. Hence $`e=l_0`$.

The Galois group of the splitting field of $X^m-z^m$ over $K$ acts on the indices by affine maps $j\mapsto uj+v$ modulo $m$, with $u$ invertible. It acts transitively on this set of $`l_0`$ conjugates. For any other prime $r\mid m$ the indices remain distinct modulo $r$. The affine image modulo $r$ has an orbit of size $`l_0`$, forcing $`l_0\mid r(r-1)`$ by the group order. This is excluded.

It remains to consider $`m=l_0^a`$ with $a\ge2$, since the prime case is already excluded. The permutation group on these $`l_0`$ conjugates contains an $`l_0`$-cycle by transitivity and Cauchy's theorem. Lift this cycle to an affine map as above. It acts as an $`l_0`$-cycle modulo $`l_0`$, so $`u\equiv1\bmod l_0`$ and $`v\not\equiv0\bmod l_0`$ since an affine map with slope different from one has a fixed point. Its $`l_0`$th iterate at zero is

~~~math
      v(1+u+\cdots+u^{l_0-1})\equiv v l_0\not\equiv0\bmod l_0^2
~~~

by expanding $`u=1+l_0 c`$ and using oddness. But the index zero must return modulo $m$. This contradiction proves that $z^k$ preserves degree for every indicated $k$.

## The transfer to one progression

The [whole-polynomial estimates (4)–(5)](the-critical-sample-size-after-the-last-whole-block.md#how-many-integral-readings-can-meet-one-residue) in width $kl$ give log support at most $kls+o(kls)$ modulo $G$ over the integers, and at most $\exp(o(kls))$ such readings per residue. These apply also on just the progression by fixing omitted positions to zero. Since $F\mid G$, every reading modulo $G$ determines one at $z$. At $z^k$ the log measure is $kH=o(1)$ by degree preservation. All sublattices of relations there have log determinant at least $kH$ times rank by scalar Jensen. Therefore the [scalar Fourier estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/(kH)\rfloor$ gives negative log peak at least $(1-o(1))lkH$. Use the fiber bound to transfer this to $x^k$, proving (1).

The order $r$ of $x$ satisfies $P\le rH+(\deg F)\ln2$ by the norm of $z^r-1$. Since $\deg F=o(n)$, we have $r\ge(1-o(1))Jn$, and $x^k$ has order at least $r/k>n$ eventually. Take $l=n$ in (1) for the first two conclusions of (2). Then take $`l=n\min(J_{x^k},\lfloor J/k\rfloor)`$. We have $kls\sim P$, proving the last conclusion by monotonicity.

## A test using only ordinary binary counts

At each sufficiently large dyadic width $n=2^j$ minimize the triple $`(|Y_n(x)|,p,x)`$ lexicographically over $n$-bit primes and multipliers of order at least $n$, using positive representatives. Write $J$ for this pair's last whole block. When $J$ is large, put

~~~math
       k=\text{least prime greater than }\sqrt J,\qquad
       l=n\lfloor J/k\rfloor .
~~~

The following assertion is equivalent to uniform exponential growth.

> There are constants $\epsilon>0$ and $`J_0`$ such that for every sufficiently large $j$ with $`J\ge J_0`$, the selected pair satisfies
>
> ~~~math
>                  |Y_l(x^k)|\le p^{1-\epsilon}.                     \tag{3}
> ~~~

Uniform growth bounds $J$. Conversely, under failure the [dyadic comparison](the-growth-after-matching-on-half-the-positions.md#what-is-still-needed) supplies arbitrarily large $j$ with $`s\sim h_n\to0`$ for the minimizing pair. Bertrand's postulate gives $k=O(\sqrt J)$, so (1) yields $`\ln|Y_l(x^k)|\sim P`$ on this sequence. This contradicts (3). The test uses about $n\sqrt J$ terms of the progression ending within the first $Jn$ positions. It still ranges over unbounded widths. The fixed loss in (3) remains open.
