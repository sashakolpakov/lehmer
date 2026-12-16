# Packing a prime cycle by short sums of distinct reciprocal powers

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and $Y_n(x)$ the number of subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. The following statements hold simultaneously on a set of primes of relative density one. Suppose

~~~math
  \operatorname{ord}_p(x)>2n^2,\qquad
  Y_n(x)\le\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p}.                     \tag{1}
~~~

There is an explicit set $\mathcal B_n\subset[n^4/32,n^4]$, independent of $x,p$ at fixed $n$, of cardinality $G\asymp n^4/(\ln n)^5$. Every $b\in\mathcal B_n$ is coprime to $p-1$, so $x^{1/b}$ denotes its unique $b$th root in $\mathbb F_p^\times$. Each of these roots generates the same multiplicative subgroup as $x$. Take $k$ least with $\binom Gk\ge2^n$. Then

~~~math
 k\sim \frac{\ln p}{3\ln n},\qquad
 \left|\left\{\sum_{b\in A}x^{1/b}:
          A\subset\mathcal B_n,\ |A|=k\right\}\right|
             \ \ge\ p\,\exp(-C n/\ln n).                               \tag{2}
~~~

In fact the same lower bound holds for the reciprocal collision probability when $A$ is a uniform $k$-element set. The number of summands in (2) is optimal to first order even if every integer denominator through $n^4$ is allowed. If a high-order $x$ fails the packing estimate, it already exceeds the square-root threshold at the original multiplier.

## Construction and collision estimate

Let $\mathcal R$ be the primes in $(z/2,z]$, with $z=n^{4/5}$. Use as $\mathcal B_n$ the products of five distinct members of $\mathcal R$. Unique factorization and the prime number theorem give the asserted size and denominator range. Their least common multiple $L$ divides the product of $\mathcal R$, so $\ln L=O(z)$. On a dyad $X=2^{n-1}<p<2X$, Brun–Titchmarsh shows the proportion of primes with any $r\in\mathcal R$ dividing $p-1$ is $O(\sum_{r\in\mathcal R}1/(r-1))=O(1/\ln z)$. Discard these primes. [Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)

Under (1) the inverse theorem on density-one primes gives a nontorsion algebraic unit $\alpha$ whose minimal polynomial $P$ has $P(x)=0$ modulo $p$, degree $d<n$, and $H=\ln M(P)<1$. The dyad requires only $\exp(O(n/\ln n))$ such polynomials. Put $E=\mathbb Q^{\rm ab}(\alpha)$. The integers $m$ with $\alpha^{1/m}\in E$ are precisely the divisors of an integer $w\ll(\ln(2n))^4$. The relative Kummer characters of two rational powers over $E$ agree precisely when their exponents differ by an element of $w^{-1}\mathbb Z$. All the fractions $1/b$ are distinct and lie in an interval of length less than $1/w$. Thus all the corresponding radicals, with any root-of-unity twists, are linearly independent over $E$. This applies to every conjugate of $\alpha$. [Square-root inverse](../2026-12-11/when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold) · [Dyadic catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Character decomposition and the bound for $w$](the-first-exponent-span-of-a-relation-among-fractional-powers.md#proof-of-the-least-span-formula)

For different sets $A,B$ of the chosen size, define

~~~math
   F_{A,B}(Z)=\sum_{b\in A} Z^{L/b}-\sum_{b\in B}Z^{L/b}.
~~~

At every root of $P(Z^L)$ the value is nonzero by the independence just proved. The nonzero integer $\operatorname{Res}(P(Z^L),F_{A,B})$ has log absolute value at most

~~~math
       dL\ln(2k)+ L H.
~~~

This follows by bounding $F$ at each root by $2k\max(1,|Z|)^{\deg F}$ and using $M(P(Z^L))=M(P)$. If the two modular sums coincide, the prime divides this integer: substitute the unique $L$th root of $x$. In particular the number of primes on the dyad that can give a collision for any marked root of this $P$ is $\exp(O(z+\ln n))$, uniformly for each fixed $A\ne B$.

For a prime on the dyad let $e_p$ be the maximum, over the marks of (1), of the probability that two independent uniform $k$-subsets are distinct and have the same sum. Use zero if there are no marks. For each prime, an event at any mark requires divisibility of the resultant for at least one $P$ on the catalogue. Taking expectation over the two sets, summing over $p$ and then summing the last bound over $P$ gives

~~~math
                   \sum_{X<p<2X} e_p
                     \le \exp(O(z+n/\ln n)).                           \tag{3}
~~~

Since $z=o(n/\ln n)$, discarding $o(X/\ln X)$ primes gives $e_p\le p^{-1}\exp(Cn/\ln n)$ for a sufficiently large absolute $C$. The diagonal probability is $\binom Gk^{-1}\le2^{-n}$. Cauchy–Schwarz gives (2). Summing the dyadic exceptions gives relative density one. This argument also handles any polynomial number of prescribed set sizes or laws of the subsets on each dyad, with the corresponding native diagonal probability.

Here $\ln\binom Gk=k(\ln G-\ln k+O(1))$ at $k\asymp n/\ln n$ by the factorial bounds. Since $\ln G=4\ln n+O(\ln\ln n)$, the least $k$ is asymptotic to $(n\ln2)/(3\ln n)$. Conversely, from at most $n^4$ distinct reciprocals, choosing $k\le(1-\epsilon)(n\ln2)/(3\ln n)$ terms gives at most $\binom{\lfloor n^4\rfloor}{k}\le p^{1-\epsilon+o(1)}$ possible sums, for fixed $0<\epsilon<1$. This also excludes near-full support if at most that many terms are used, by summing the binomial bound.

## The size of the first signed relation

Let $h$ be the smallest support of a nonzero modular relation on this grid with coefficients in $\{-1,0,1\}$. On the same kind of density-one set, all the marks in (1) satisfy

~~~math
       (1-o(1))\,\frac{\ln p}{3\ln n}
          \ \le\ h\ \le\
       (2+o(1))\,\frac{\ln p}{3\ln n}.                                \tag{4}
~~~

For the lower bound union over the at most $\sum_{j\le s}\binom Gj2^j$ nonzero signed words of size through $s$, using the same nonzero resultant for each word. The catalogue and dyadic prime divisor costs are $\exp(O(n/\ln n))$. At $s=\lfloor(1-(\ln n)^{-1/3})n\ln2/(3\ln n)\rfloor$ the log word count is at most $(1-(\ln n)^{-1/3})n\ln2+O(n\ln\ln n/\ln n)$. The union consequently costs $o(X/\ln X)$ primes. For the upper bound there are more than $p$ sets of size $k$ by $2^n>p$ for odd primes; a collision between two different sets has support at most $2k$.

## Fewer terms with subpower denominators

Prescribe any $f(n)\to\infty$ with $f(n)\le\sqrt n$ eventually. Put $z=n/f(n)$ and now take **all** nonempty products of distinct primes from $(z/2,z]$. The grid has $G=2^{|\mathcal R|}-1$ fractions with denominators at most $\exp(O(z))=p^{o(1)}$. Taking the least $k$ with $\binom Gk\ge2^n$ gives

~~~math
 k=(2+o(1))\,f(n)\ln(n/f(n)),\qquad
 \left|\left\{\sum_{b\in A}x^{1/b}:|A|=k\right\}\right|
    \ge p\exp\big(-C(n/\ln n+n/f(n))\big).                            \tag{5}
~~~

The prime number theorem gives $\ln G=(\ln2+o(1))z/(2\ln z)$, and $\ln k=O(\ln n)=o(\ln G)$ at the displayed scale. Every reciprocal is at most $2/z=o(1/w)$, and the common denominator has log size $O(z)$. Thus (3) and the diagonal probability imply the same lower bound on reciprocal collision probability. The prime set may depend on the prescribed function. In particular the number of summands can be an arbitrarily slowly divergent multiple of $\ln n$ while still giving $p^{1-o(1)}$ endpoints.

## Why a fixed-span collision need not occur below the square-root bound

For a fixed nontorsion unit $\alpha$, let $s(\alpha)$ be the least positive span of a nondegenerate rational relation among root-of-unity twists of its rational powers, as in the character theorem. Rescaling every exponent gives exactly $s(\alpha^{a/b})=|b/a|s(\alpha)$ for nonzero integers $a,b$. This exhibits an obstruction to forcing a bounded-span relation at **every** mark in (1).

For example let $\theta$ be the real root of $T^3-T-1$. It lies in $(1,\sqrt2)$ and its two nonreal conjugates have modulus $\theta^{-1/2}$, so $\ln M(\theta)=\ln\theta<(\ln2)/2$. For any fixed positive integer $r$, choose $\beta^r=\theta$. Its log measure is at most $\ln\theta$ by $\deg\beta\le r\deg\theta$ and $h(\beta)=h(\theta)/r$. At reductions of this fixed $\beta$ all native binary words give $Y_n(x)\le(6n)^{\deg\beta}e^{n\ln\theta}$, which satisfies the upper bound of (1) eventually. The set of primes with a reduction of order at most $2n^2$ has density zero: on each dyad they divide $\prod_{j\le 2n^2}N_{\mathbb Q(\beta)/\mathbb Q}(\beta^j-1)$, whose log absolute value is polynomial in $n$.

Fix any $A>0$ and take $r>A/s(\theta)$. The least modular span equals $s(\beta)=r s(\theta)>A$ on a positive-density family of splitting primes, for the earlier test allowing $k\le n/(\ln n)^2$, numerators and denominators through $n^4$, and coefficients up to $p^{(1-(\ln n)^{-1/2})/k}$. In particular no relation in that test has positive span at most $A$ there, despite (1). [Finite-prime detection of the least span](the-first-exponent-span-of-a-relation-among-fractional-powers.md#what-a-fixed-span-makes-finite) · [Native binary upper bound](the-eisenstein-period-and-the-pole-mass-of-ordinary-cyclic-subset-sums.md#the-pole-mass-from-large-denominators)

More generally, if there are units of arbitrarily small positive log measure, fix any $\epsilon>0$ and any finite $A$. Start with such a unit $\theta$ with $\ln M(\theta)<\min(\epsilon,(\ln2)/2)$, choose a large enough fixed $r$, and run exactly the same argument. On a positive-density set of primes some mark then has $\ln Y_n(x)/n<\epsilon$, order above $2n^2$, and least modular span greater than $A$. The packing conclusions (2)–(5) still hold there on intersecting with their density-one prime sets. Proving positive growth for the original multiplier in the presence of these large fractional sumsets remains open.
