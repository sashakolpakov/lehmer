# When small binary supports recur under smooth powers

If both $`y`$ and $`y^m`$ in a prime field have small binary subset sums at logarithmic length, a large smooth exponent forces a split of the signed relations at $`y`$ into exponent classes. The assertion holds on a density-one set of primes, simultaneously for all starting points and all exponents in a polynomial range supported on any fixed finite set of primes.

## Degree loss under powering

Let $`\alpha\ne0`$ be algebraic over the rationals, with monic minimal polynomial $`P`$. Let $`g`$ be the gcd of its positive exponents with nonzero coefficient. For an integer $`m\ge1`$ set $`a=\gcd(m,g)`$, $`u=m/a`$, and

```math
 c(u)=2^{\mathbf 1_{4\mid u}}\prod_{\ell\mid u,\ \ell\ \mathrm{prime}}(\ell-1),
 \qquad v(u)=2^{\mathbf 1_{4\mid u}}\mathrm{rad}(u).
```

The empty product and $`\mathrm{rad}(1)`$ are one. Writing $`\mu_v`$ for the $`v`$th roots of unity, we have

```math
 \mathbb Q(\alpha^a)\subseteq\mathbb Q(\alpha^m,\mu_{v(u)}),
 \qquad
 [\mathbb Q(\alpha):\mathbb Q(\alpha^m)]\ \mid\ a c(u).
 \tag{1}
```

Indeed $`[\mathbb Q(\alpha):\mathbb Q(\alpha^a)]=a`$. The minimal polynomial of $`\beta=\alpha^a`$ is obtained by dividing the exponents of $`P`$ by $`a`$, since substitution back would factor $`P`$ if that polynomial were reducible. Its exponent gcd is coprime to $`u`$. For each prime $`q\mid u`$, the set $`\beta\mu_q`$ cannot consist entirely of conjugates of $`\beta`$. Otherwise transporting this set to every other root shows that the roots form a union of complete $`\mu_q`$-orbits, forcing all exponents to be divisible by $`q`$.

Over $`\mathbb Q(\beta^u)`$, the Galois group of the splitting field of $`T^u-\beta^u`$ acts on the labels of $`\beta\mu_u`$ by affine permutations $`z\mapsto bz+t`$ modulo $`u`$, with $`\beta`$ labelled zero. Consider an element fixing $`\mu_{v(u)}`$. In each coordinate modulo $`\ell^h\Vert u`$, its slope is one modulo $`\ell`$, and one modulo four if $`\ell=2`$ and $`h\ge2`$. The subgroup of affine maps with these slopes has prime-power order, a power of $`\ell`$.

If the offset is nonzero in some $`q`$-coordinate, raise the element to the product of the orders of its other coordinate actions. This fixes those coordinates and multiplies the $`q`$-offset by a unit, since the exponent is coprime to $`q`$ and the slope is one modulo $`q`$. In the $`q`$-coordinate, passing to the $`q`$th power multiplies the offset by $`1+b+\cdots+b^{q-1}`$, which has $`q`$-adic valuation exactly one. For odd $`q`$ expand $`b=1+qz`$ modulo $`q^2`$. For $`q=2`$ use the congruence modulo four. In a coordinate modulo two alone, a nonzero offset already gives the full group. Iterating until the offset has valuation $`h-1`$ produces an orbit through zero containing the full order-$`q`$ subgroup in that coordinate, since the slope is one modulo $`q`$. This would put $`\beta\mu_q`$ among its conjugates. Every element fixing $`\mu_{v(u)}`$ therefore fixes $`\beta`$, proving the containment. The cyclotomic extension over $`\mathbb Q(\beta^u)`$ has degree dividing $`\varphi(v(u))=c(u)`$, which gives (1).

For example, if $`P`$ has an odd exponent then $`[\mathbb Q(\alpha):\mathbb Q(\alpha^{2^k})]\le2`$ for every $`k`$. The bound two is attained by the nontorsion unit $`\alpha=\zeta_8(1+\sqrt2)`$, where $`\zeta_8=e^{\pi i/4}`$. Its four conjugates are distinct, none equals $`-\alpha`$, and its fourth power generates $`\mathbb Q(\sqrt2)`$.

Write $`H(\alpha)=\log M(\alpha)`$ for a nontorsion algebraic unit. Since its absolute logarithmic height multiplies by $`m`$, inequality (1) gives $`H(\alpha^m)\ge uH(\alpha)/c(u)`$. A nonzero signed return on an exponent progression of step $`m`$ with $`s`$ nonzero digits gives $`H(\alpha^m)\le\tfrac12\log s`$ by multiplicativity of Mahler measure and the Euclidean coefficient bound. Consequently

```math
             \frac{m}{\gcd(m,g)}\le\frac{c(u)\log s}{2H(\alpha)}.
 \tag{2}
```

For a fixed set of prime divisors of the step, $`c(u)`$ is bounded independently of their exponents.

## Recurrence at a prime

Fix $`C>0`$ and a sufficiently small positive $`\delta<\min(1/3,C\log 2)`$. Put $`n=\lceil C\log p\rceil`$. Call $`y\in\mathbb F_p^\times`$ exceptional if its multiplicative order is at least $`(\log_2p)^2`$ and the binary subset sums of $`1,y,\ldots,y^{n-1}`$ number at most $`p^\delta`$. Outside a set of primes of density zero, the full-window classification gives each exceptional $`y`$ a unique source from its list, a monic irreducible nontorsion unit polynomial $`P`$ of degree below $`n`$ and bounded logarithmic Mahler measure. Every signed word on the first $`n`$ positions vanishes at $`y`$ precisely when it vanishes at a root of $`P`$. The candidate polynomials on $`X<p\le 2X`$ belong to a list of size $`X^{\Gamma+o(1)}`$ formed before reduction. One may take $`\Gamma=\Gamma_C(\delta)`$ from the fixed-exponent count, or the improved bound for the same list from the coupled degree and entropy estimate. [Full-window classification](counting-small-binary-supports-at-a-fixed-positive-exponent.md) · [Coupled degree and entropy estimate](coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md)

Fix a finite set of primes $`S`$ and $`0<\eta<1-2\Gamma`$. On a density-one set of primes, the following holds simultaneously for every exceptional $`y`$ and every positive $`m\le p^\eta`$ supported on $`S`$ for which $`y^m`$ is exceptional. Let $`P,Q`$ be their respective sources and $`\alpha`$ a root of $`P`$. With $`g,a,u`$ as in (1),

```math
 Q\text{ is the minimal polynomial of }\alpha^m,\qquad
 \frac{m}{a}
 \le c(u)\frac{H(\alpha^m)}{H(\alpha)}
 \ll_{C,\delta,S}
 \left(\frac{\log\log p}{\log\log\log p}\right)^3.
 \tag{3}
```

Let $`P^{[m]}(T)=\prod_{P(z)=0}(T-z^m)`$, with multiplicities. The resultant with $`Q`$ vanishes modulo $`p`$ since $`y^m`$ is a common root. If the resultant is nonzero over the integers, its log absolute value is at most

```math
  \deg P\deg Q\log2+m\deg Q\,H(\alpha)+\deg P\,H(Q),
```

where $`H(Q)=\log M(Q)`$. This follows by bounding each root difference in the resultant product. There are $`O_S((1+\log X)^{|S|})`$ smooth exponents through $`(2X)^\eta`$. Summing over these and all candidate pairs discards at most $`X^{2\Gamma+\eta+o(1)}`$ primes on the dyad. At all remaining primes the resultant is zero over the integers, so irreducibility identifies $`Q`$. Apply (1) and Dobrowolski's lower bound with $`\deg P<n`$ to obtain (3). Northcott's theorem covers bounded degrees. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

For each such hit the partition at $`y`$ factors across the exponent classes modulo $`a`$. The first $`a`$ powers of $`\alpha`$ form a basis over $`\mathbb Q(\alpha^a)`$, so a signed return is equivalent to the vanishing of its $`a`$ class subsums. Each equality transfers at the same window to $`y`$. In particular, if there is a signed return at $`y`$ whose even and odd parts do not both vanish, then every later exceptional $`y^{2^t}`$ with $`2^t\le p^\eta`$ satisfies

```math
 t\le 3\log_2\!\left(\frac{\log\log p}{\log\log\log p}\right)+O_{C,\delta}(1).
```

Only the two endpoints need to be exceptional. A large divisor $`a`$ can account for a large drop in degree because passing from a root of an irreducible $`P(T)=R(T^a)`$ to its $`a`$th power removes exactly the factor $`a`$ from the degree and preserves the logarithmic Mahler measure.

## A fixed threshold for doubling

With $`C,\delta,\eta`$ fixed as above, Lehmer's conjecture is equivalent to the existence of an integer $`T`$ and a density-one set of primes with the following property. Whenever an exceptional $`y`$ admits a signed return in the first $`n`$ positions whose even and odd parts do not both vanish, every $`y^{2^t}`$ with $`T\le t\le\eta\log_2p`$ fails to be exceptional. A uniform Mahler gap gives this immediately from the middle bound in (3), as the initial source has odd exponent gcd.

Conversely, suppose the gap fails and prescribe any fixed $`t`$. Choose a nontorsion unit $`\alpha`$ of sufficiently small positive $`H`$ with all powers of full degree, in particular $`2^tH<\delta/C`$. Such sources are obtained by grouping conjugates by root-of-unity ratios and taking the product in each class; the logarithmic Mahler measure is preserved. For a fixed unit $`z`$ let $`h(z)`$ be the limiting binary support rate. The embedding box bound gives $`h(z)\le H(z)`$. The native lower bound gives $`h(\alpha^2)\ge 2H-O(H^2)>H`$, since the square has full degree. If all signed returns at $`\alpha`$ split into their even and odd parts, then the binary support on $`2k`$ positions is the product of the two support sizes at $`\alpha^2`$ on $`k`$ positions. This would give $`h(\alpha)=h(\alpha^2)`$. Fix one finite return witnessing the failure of that split. [Power reduction](harmonic-incidences-at-the-last-small-power-of-a-nonsplit-parameter.md) · [Native entropy bound](binary-entropy-at-small-mahler-measure.md)

On the positive-density set of primes splitting completely in the normal closure, reduce $`\alpha`$ to $`y`$. Outside the finitely many primes dividing the nonzero norm of a class subsum, the fixed return still witnesses mixing. For every $`0\le j\le t`$, the strict bound $`h(\alpha^{2^j})\le 2^j H<\delta/C`$ gives the required small support after reduction for all large primes. To impose the order condition on every one of these powers, discard primes on $`(X,2X]`$ dividing any $`\mathrm N(\alpha^l-1)`$ with $`1\le l\le2^t(\log_2(2X))^2`$. For this fixed source and $`t`$, the log product is polynomial in $`\log X`$, so the split primes retain their positive density. Thus every prescribed fixed lag occurs on a positive-density set if the gap fails. The choice of source and that density may depend on the lag.
