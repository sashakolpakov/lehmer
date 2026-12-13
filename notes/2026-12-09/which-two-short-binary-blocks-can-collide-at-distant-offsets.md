# Which two short binary blocks can collide at distant offsets

Let $\alpha$ be a nontorsion reciprocal algebraic unit of degree $d$. Use two disjoint binary windows of $m$ sites, beginning at $0$ and $h\ge m$. If $2m-2<d$, all but $O(3^m m^{1+C})$ of the infinitely many offsets have every one of their $4^m$ binary readings distinct. Here $C=\ln 2/(2\ln\vartheta)$, with $\vartheta$ the real root of $X^3-X-1$. If $q_h$ is the fair collision probability on these two windows, then

```math
             \sum_{h\ge m}(q_h-4^{-m})\le 2m^{1+C}(3/8)^m .
```

There is also an original-width prime certificate below. A single coincidence of two signed blocks with different integral autocorrelations, observed in both the forward and reverse directions, certifies growth controlled by the short block length regardless of their separation.

## The reciprocal autocorrelation

For a signed difference on each of the two windows one can absorb its sign so that a nontrivial coincidence has the form $F(\alpha)=\alpha^hG(\alpha)$, where $F,G$ have coefficients in $`\{-1,0,1\}`$ and degree below $m$. If one is zero then both are zero by $m\le d$. Apply the automorphism $\alpha\mapsto\alpha^{-1}$ and multiply. The Laurent difference $F(T)F(T^{-1})-G(T)G(T^{-1})$, after multiplying by $T^{m-1}$, is an integral polynomial of degree at most $2m-2$. Its value at $\alpha$ is zero, so it vanishes identically.

For a fixed nonzero $F$, strip the smallest monomial from $F$ and $G$ and normalize their leading signs. Both resulting polynomials are monic with unit constant term. In the autocorrelation identity, each reciprocal irreducible factor has forced multiplicity in $G$. For a distinct monic reciprocal pair of nonreciprocal irreducible factors occurring a total of $e$ times in $F$, there are at most $e+1\le2^e$ choices of the multiplicities in $G$. Every such nonreciprocal factor has Mahler measure at least $\vartheta$. Since $`M(F)\le\|F\|_2\le\sqrt m`$, their total multiplicity is at most $\ln m/(2\ln\vartheta)$. Restoring the sign and initial monomial gives at most $2m^{1+C}$ candidates for $G$. This bounds coefficients by allowing all integral factorizations, including choices whose coefficients would fail the digit restriction. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For each such ordered pair $(F,G)$ at most one positive $h$ can give an equality, since $F(\alpha),G(\alpha)$ are nonzero and $\alpha$ is nontorsion. Counting all $F$ proves the exceptional-offset estimate. The constant coefficient of the autocorrelation is the number of nonzero signed digits, so the two polynomials have the same Hamming weight. The probability of a fixed signed difference $F$ of weight $w$ for two independent fair binary words is $2^{-m-w}$. Thus each permitted pair contributes $\Pr(F)^2$ at its one possible offset. Summing $\Pr(F)^2$ over the ternary words gives $(3/8)^m$; the zero pair contributes the diagonal $4^{-m}$ separately at every offset. This proves the weighted estimate.

For example let $P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$ be Lehmer's polynomial. The two signed four-site blocks $F=1-T^2-T^3$ and $G=-1-T+T^3$ are reversals. Direct expansion gives $T^8G-F=(T-1)P$. Thus their equality at distance eight is native, and the equal-autocorrelation alternative really occurs even with $2m-2<d$.

## A certificate for the ordinary binary support

Let $n=\lfloor\log_2 p\rfloor$, $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$ and $1\le m\le n$. Suppose there are signed polynomials $F,G$ of degrees below $m$ with *unequal* integral autocorrelations, and some integer $h$ for which

```math
    F(y)=y^hG(y),\qquad F(y^{-1})=y^{-h}G(y^{-1}) .
```

The two equalities imply that $y$ is a root modulo $p$ of the nonzero autocorrelation-difference polynomial just used. Its degree is at most $2m-2$ and its coefficient one-norm is at most $2m^2$. With absolute implied constants and every sufficiently large eligible prime,

```math
  \frac{\ln |S_n(y)|}{n}
        \gg \left(\frac{\ln\ln(3m)}{\ln(3m)}\right)^3 .
```

Indeed write $u=\ln |S_n(y)|/n$. Unless $u$ is bounded below absolutely, the marked-unit theorem at the given prime supplies a nontorsion unit with log measure $H\ll u$ and degree $d\ll un$ that vanishes through its minimal polynomial at $y$. These bounds follow from the collision-entropy form of that theorem, since the collision exponent per site is at most $u$. If the nonzero test polynomial were nonzero at the unit, its absolute norm would be a positive multiple of $p$, with log size at most $d\ln(2m^2)+(2m-2)H$. Thus it vanishes at the unit unless $u\gg1/\ln(2m)$, an alternative already giving the result. In the former case $d\le2m-2$, and Dobrowolski's lower bound on $H$ proves the assertion after adjusting absolute constants at bounded degrees. [Every-prime marked factor and degree estimates](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

On a density-one prime set, any subpower sequence $|S_n(y)|=p^{o(1)}$ has one marked reciprocal unit that also lifts all single-direction tests $F(y)=y^hG(y)$ simultaneously for $m=o(n)$ and $|h|\le p^{1/2-\epsilon}$, for each fixed $\epsilon>0$. For a dyad $X=2^n$ and support level $e=\max(1,\lceil\ln |S_n(y)|\rceil)$, the catalogue has $\exp(O(1+e^2/n))$ polynomials. Restrict to reciprocal nontorsion units of degree at most $n$ and $H\le1$. There are $O(9^m L)$ polynomial tests through offsets $|h|\le L$. After multiplying by a monomial each has degree at most $L+m$ and coefficient one-norm at most $2m$. Each nonzero native value costs at most $O(\ln(2m)+L/n)$ dyadic primes by the field norm. Over integer $e,m$ and dyadic $L\le2X$, Markov's inequality outside $O(X/n^3)$ primes per dyad bounds the number of failing tests per mark by

```math
    \frac{O(n^6)}{X}\exp(O(1+e^2/n))9^m L[\ln(2m)+L/n] .
```

This is less than one in the asserted range. Reciprocity then supplies the reverse identity at the marked unit. For any fixed upper bound on $m$, encountering unequal spectra even in the forward reading by this length forces $|S_n(y)|>p^{\delta}$ for some $\delta>0$ depending on that bound and $\epsilon$: take $e\le\delta\ln p$ in the same sieve, then use $d\le2m-2$ and the positive bounded-degree minimum for $H$. The argument does not force such a pair to exist at every multiplier. [Catalogue and dyadic sieve](how-long-ratios-of-power-differences-identify-their-exponents-at-a-slow-multiplier.md)
