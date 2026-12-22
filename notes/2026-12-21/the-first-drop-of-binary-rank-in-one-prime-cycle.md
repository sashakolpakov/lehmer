# The first drop of binary rank in one prime cycle

## Two ranks to compare

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. For every length $m$ form the matrix over $`\mathbb F_p`$ with rows

~~~math
                (c_0,\ldots,c_{m-1})\in\{-1,0,1\}^m,\qquad
                \sum_i c_i x^i=0\bmod p .
~~~

Write $`R_m`$ for its nullity. Equivalently, this is the dimension of the space of labelings of the positions that preserve every equality between binary subset sums. Put

~~~math
                 u=\left\lfloor\frac{n}{4\lceil\log_2 n\rceil}\right\rfloor.
~~~

Keep just the inputs with $`R_u<u`$, meaning that there is at least one collision at this short length.

**Theorem.** Uniform exponential growth of the ordinary binary subset sums is equivalent to the following assertion involving only two matrix ranks.

> There is a fixed positive integer $C$ such that at arbitrarily large bit lengths $n$, for every kept input, $`R_{Cn}<R_u`$.

One can also require the assertion at **every** sufficiently large bit length. Under failure, for every fixed $C$ and every sufficiently large bit length, a kept input has $`R_{Cn}=R_u`$. Even imposing order greater than $p^{1/3}$ gives the same test.

Once $`R_u<u`$, the nullity cannot increase. A nonzero signed row can be shifted to end at the last site. Its next shift adds one new independent equation as one position is added. Define

~~~math
       T(p,x)=\max\{m\ge u:R_m=R_u\},\qquad
       T_n=\max_{p,x} T(p,x)
~~~

using kept inputs, with zero for the empty maximum. We prove finiteness for large $n$. Write $h$ for the infimum of positive log Mahler measures of algebraic units. With $1/0=+\infty$, the precise formula is

~~~math
      \boxed{\displaystyle
         \lim_{n\to\infty}\max\!\left(68,\frac{T_n}{n}\right)
                       =\max\!\left(68,\frac{\ln2}{h}\right).}       \tag{1}
~~~

In particular the target is a linear upper bound on $`T_n`$. We obtain

~~~math
                T_n\ll n\left(\frac{\ln n}{\ln\ln n}\right)^3 .      \tag{2}
~~~

The linear bound remains open. The cutoff 68 in (1) comes from a sufficient determinant condition. The formula leaves the untruncated limit undetermined when $\ln2/h$ is below 68.

## Exact transfer until the rank decreases

Fix a kept input. By the [prefix gcd argument](one-reflection-for-the-labels-of-ordinary-subset-sums.md#replacing-doubling-by-the-change-in-rank) there is a monic irreducible polynomial $P$ of a nontorsion unit $\beta$ with

~~~math
         P(x)=0\bmod p,\qquad 2\le d=\deg P\le R_u\lt u,
                \qquad H=\ln M(P)>0,
~~~

dividing **all** signed relations of width $u$ over the integers. Recall that the rational gcd belongs to the span of their first $u$ shifts in width $2u$. A nonzero maximal minor has magnitude at most $`u^u<p`$, so the gcd vanishes at $x$. The order assumption excludes cyclotomic factors through $x$.

Suppose $t\ge u$ and $`R_t=R_u`$. Every signed relation $F$ of width at most $t$ is divisible by $\bar P$ modulo $p$. Indeed the shifts of the initial signed relations already have dimension at least $`t-R_u`$ by the last-site argument, so they span all the relations at width $t$. Thus multiplication by $F(\beta)$ on $\mathbb Z[\beta]$ reduces to the zero endomorphism modulo $p$. Its determinant is divisible by $p^d$.

This divisibility suffices to lift the entire partition even when $t$ is much larger than $n$. Write

~~~math
         A=\max_{\alpha:\,P(\alpha)=0}\big|\ln|\alpha|\big|,\qquad
         k=\left\lceil\frac{\ln2}{A}\right\rceil .
~~~

A signed multiple with unit ends puts every conjugate strictly between radii $1/2$ and $2$, by geometric domination including at the two endpoints. Thus $`0<A<\ln2`$, $k\ge2$. The product formula gives $2H\le dA$. Uniformly, for an absolute $\delta>0$,

~~~math
                         kH\le (1-\delta)d\ln2 .                    \tag{3}
~~~

For $k\ge3$ use $`kA<k\ln2/(k-1)\le(3/2)\ln2`$. At $k=2$ the inequality $`2H<d\ln2`$ is strict, and the [inner-circle Jensen estimate](one-reflection-for-the-labels-of-ordinary-subset-sums.md#replacing-doubling-by-the-change-in-rank) gives $2H\le1+\ln(d+1)$. Only bounded degrees need the strict inequality, and there are finitely many polynomials at these degrees with all radii below two.

The [degree estimate (3)](the-second-term-in-the-fourth-root-bound.md) gives $1/H\ll(\ln n/\ln\ln n)^3$ uniformly for $d\le n$, using finiteness at bounded degree and bounded measure. Thus $k\le1+d(\ln2)/(2H)$ grows at most polynomially in $n$. For any signed relation $F$ of width at most $\min(t,kn)$ with $F(\beta)\ne0$, we would have

~~~math
      d\ln p \le\ln|\mathop{\mathrm{Norm}}F(\beta)|
                     \le d\ln(kn)+knH \lt d\ln p
~~~

by (3). So every such relation vanishes at $\beta$, and the converse holds by reduction.

If $t\ge k(n-1)+1$, take positions $0,k,\ldots,(n-1)k$. In an embedding attaining $A$, the common ratio has modulus at least two or at most $1/2$. Even at equality a finite geometric tail is strictly smaller than its leading term. All $2^n$ binary readings would be distinct at $\beta$ and hence in $`\mathbb F_p`$, impossible. This proves

~~~math
  \boxed{\displaystyle
       T(p,x)\le k(n-1),\qquad
       \text{the binary partitions at }x\text{ and }\beta
       \text{ coincide through }T(p,x).}                            \tag{4}
~~~

This step uses no smallness assumption on the initial support or its doubling.

## Duration and the Abel limit

Suppose $t=T(p,x)\ge68n$. Then $k>68$ by (4), so $`A<a=(\ln2)/68`$. Group the contracting conjugates into real singletons and complex conjugate pairs. The sum of their losses $`-\ln|\alpha|`$ is $H$. Each block has loss less than $`2a<\ln(49/48)`$.

If $H\ge a$, select one block of loss at least $a$ if available, and otherwise accumulate blocks until the total first reaches $a$. The selected loss $b$ lies in $[a,2a)$. On the real space of those coordinates, multiplication by the conjugates is contracting, with absolute determinant $e^{-b}>48/49$, and the vector of ones is cyclic by Vandermonde. The [triangular rounding theorem (2)](../2026-12-20/a-larger-determinant-range-for-triangular-rounding.md) gives a binary attractor of positive volume by translating and rescaling the sign attractor. Its length-$`t`$ cylinders cover it, each of volume $e^{-tb}$ times the whole. This gives at least $e^{tb}\ge2^n$ native readings, contradicting (4).

Consequently $`H<a`$. Using all contracting coordinates now gives

~~~math
                            tH\le\ln p .                             \tag{5}
~~~

This proves (2) and the upper bound in (1).

For the other direction take any fixed nontorsion unit with $`H<(\ln2)/68`$. For any $`68<c<(\ln2)/H`$, at all sufficiently large $n$ we can reduce at an $n$-bit prime to an $x$ of order greater than $p^{1/3}$ by the [prime ideal count](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width). All signed relations through width $\lfloor cn\rfloor$ lift since

~~~math
                        d\ln(cn)+cnH<\ln p .
~~~

To check the ranks it suffices to stabilize at one fixed width for this unit. The native binary sets have log size at most $`mH+O_d(\ln m)`$ at width $m$ by the [zonotope bounds (3) and (4)](recovering-the-degree-by-rounding-a-single-doubling-ratio.md#counting-the-lattice-points-with-a-relative-error), using only the unit-cell upper bound at digit size one. Thus some signed relation exists since $`H<\ln2`$. The rational nullities for these native relations are then nonincreasing integers and eventually constant, say equal to $r$ from width $`m_0`$ on, with $`r<m_0`$. A fixed nonzero maximal minor at $`m_0`$ stays nonzero for all large primes. In every larger width the modular nullity of the native equations is at least $r$ by reduction of minors, and at most $r$ by shifting from $`m_0`$. Since the partitions transfer, for large $n$ we have

~~~math
                         R_u=R_{\lfloor cn\rfloor}=r\lt u.
~~~

Letting $c$ increase to $(\ln2)/H$ and taking the infimum over the fixed units proves (1). By the [ordinary finite-group equivalence](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments), $h>0$ is precisely uniform exponential growth. This proves both quantifier versions of the test.

The same proof works with any integer prefix length tending to infinity, however slowly, bounded above by the displayed $u$. For example one may use $\lceil\ln n\rceil$ and improve (2) to $O(n(\ln\ln n/\ln\ln\ln n)^3)$ since $d$ is bounded by that shorter prefix.

For a bounded sequence of coefficients put $`a_n=n/\max(68n,T_n)`$ for large $n$, and use zero at any omitted initial indices. Then

~~~math
  \boxed{\displaystyle
       \lim_{z\uparrow1}(1-z)\sum_{n\ge1} a_n z^n
        =\lim_{N\to\infty}\frac1N\sum_{n\le N}a_n
        =\lim_{n\to\infty}a_n
        =\min\!\left(\frac1{68},\frac h{\ln2}\right).}             \tag{6}
~~~

This is the Abelian direction. The rank argument already proves the ordinary limit. For either average, split off a fixed finite prefix of vanishing weight and use the uniform error bound on the remaining tail. In particular strict positivity of even a subsequential upper limit in (6) would suffice. Existence of the limits by itself gives no positivity.

## From the first drop to nullity one

Use the shorter prefix $u=\lceil\ln n\rceil$. There is a uniform description for **every** kept input with $T=T(p,x)\ge300n$. Write $J=T+1$ for the first drop, and take $P,d,H$ as in (4). Then

~~~math
  \boxed{\begin{gathered}
          R_u=d,\qquad
          \ln p-d\ln J\le JH\le\ln p+H,
          \\ R_m=1\qquad(m\ge J+d-2).
  \end{gathered}}                                                     \tag{7}
~~~

In particular $J=(\ln p)/H+O(d\ln n/H)$, and after at most $d-2$ additional positions the only labelings left are scalar multiples of the powers themselves.

Indeed $`H\le(\ln2)/300<1/400`$ by (5). Since $d\le\lceil\ln n\rceil$, we have $\sqrt d\ln(2d)=o(\ln n)$. Apply the [binary rank theorem (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) at width $n$ using (4). Thus $`R_n=d`$, and all fitting multiples of $\bar P$ belong to the signed row span there, by dimension. They continue to do so at every larger width by shifting. Since $`R_n=R_u`$, the initial nullity is $d$.

At width $J$ the row span has dimension greater than $J-d$. Hence some signed relation $F$ is not a multiple of $\bar P$. It has nonzero norm at $\beta$, divisible by $p$ because $P(x)=F(x)=0\bmod p$. We have

~~~math
        \ln p\le\ln|\mathop{\mathrm{Norm}} F(\beta)|
                \le d\ln J+JH
                \le d\ln J+\ln p+H <2\ln p .
~~~

The last two inequalities follow from (5), (2) and $d\le\lceil\ln n\rceil$. This proves the timing in (7). The norm has exactly one factor of $p$. Hence multiplication by $\bar F$ on $`\mathbb F_p[X]/\bar P`$ has kernel dimension exactly one by Smith normal form, even if $\bar P$ has repeated factors. Its image is the ideal generated by $\bar F$, of dimension $d-1$. The first $d-1$ shifts of $\bar F$ span that ideal, since the annihilator is generated by $\bar P/\gcd(\bar P,\bar F)$ of degree $d-1$.

At width $J+d-2$ all these shifts fit, in addition to all fitting multiples of $\bar P$. This leaves nullity at most one. The power vector always survives, proving (7).

Thus in the shorter-prefix version one can also ask for a fixed integer $C>300$ such that $`R_{Cn}=1`$ whenever $`R_u=R_{300n}<u`$. A linear bound in (1) implies this by (7), and under failure the fixed-unit examples keep nullity at least two through $Cn$. This is a second form of the open linear bound.

## One pair of binary words separated by reversal

There is a version without nullities. Write $`Y_m(x)`$ for the set of binary readings and choose **any** integer $v=v(n)\to\infty$ with

~~~math
                     v\le\left\lfloor\frac n{4\lceil\log_2 n\rceil}\right\rfloor .
~~~

One can take $v=\lceil\ln n\rceil$, so the initial count then involves only $O(n^{\ln2})$ words.

**Equivalent problem.** Find an absolute positive integer $C$ such that at arbitrarily large $n$, for every $n$-bit prime $p$ and every $x$ of order at least $n$ with

~~~math
                        \ln|Y_v(x)|\le v/1000,                      \tag{8}
~~~

two binary words of length $Cn$ have the same reading, but their reversals have different readings. Equivalently, find coefficients $`c_i\in\{-1,0,1\}`$ with

~~~math
               \sum_{i\lt Cn}c_i x^i=0,\qquad
               \sum_{i\lt Cn}c_i x^{-i}\ne0 \qquad\bmod p.             \tag{9}
~~~

Indeed reversal multiplies the second reading by $x^{Cn-1}$. A witness at any smaller length works by padding.

Here are the bounds in both directions. For every input satisfying (8) at sufficiently large $n$, the first length $`J_*`$ at which reversal separates a collision satisfies

~~~math
     \boxed{\begin{gathered}
              \ln p-d\ln J_*\le J_*H\le \ln p+H,
              \\ J_*\ll n\left(\frac{\ln v}{\ln\ln v}\right)^3 ,
                     \qquad \ln|Y_n(x)|\ge nH ,
     \end{gathered}}                                                  \tag{10}
~~~

for a nontorsion unit through $x$ of degree $d\le v$ and log measure $H\le1/1000$. Thus (9) implies at this particular input

~~~math
                  \ln|Y_n(x)|\ge\left(\tfrac34\ln2-o(1)\right)n/C
~~~

for fixed $C$. For $v=o(n/\ln n)$ the coefficient improves to $\ln2-o(1)$.

To prove this, take the prefix polynomial $P$ at $v$ by the same gcd argument as in (4). At this length the partitions coincide. The [small-count converse](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives $H\le1/1000$. The polynomial is reciprocal by [Smyth's nonreciprocal bound (15)](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7), so both $x$ and $x^{-1}$ are roots modulo $p$. They are distinct by the order hypothesis. The partitions still coincide at length $n$ because $`d\ln n+nH<\ln p`$. The volume bound gives the last inequality of (10).

Let $j$ be the first length where a signed relation $F$ at $x$ fails to vanish at the unit. Such a failure occurs by $\lceil(\ln p)/H\rceil$. Indeed the [endpoint gain (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives more than $p$ native readings there. The degree bound gives the asserted upper estimate on $j$ in terms of $v$, so $\ln j\le(1+o(1))\ln n$. Now

~~~math
       \ln p\le \ln|\mathop{\mathrm{Norm}}F(\beta)|
          \le d\ln j+jH\le(\tfrac54+o(1))\ln p<2\ln p .
~~~

Here $\beta$ is a root of $P$. If $F$ vanished also at $x^{-1}$, the reduction of multiplication by $F(\beta)$ would have kernel dimension at least two, and the norm would be divisible by $p^2$. Thus this first failure breaks reversal. All earlier signed relations vanish on both roots by divisibility by $P$. This proves $`J_*=j`$ and (10). For $v=\lceil\ln n\rceil$, the rank theorem at $n$ also gives $`R_n=d`$, so $`J_*`$ is exactly the first nullity decrease after $n$, even if there were decreases between $v$ and $n$.

Finally if $h>0$, the bound $`J_*\le\lceil(\ln p)/H\rceil`$ supplies a single $C$ for every sufficiently large $n$. If $h=0$, fix $C$ and choose a nontorsion unit with $`H<\min(1/2000,(\ln2)/(2C))`$. At all sufficiently large bit lengths use the same prime reductions as for (1). All binary equalities lift through $Cn$ by the norm bound, and the polynomial is reciprocal. The fixed-unit upper bound $`vH+O_d(\ln v)`$ gives (8) eventually. These inputs admit no witness (9). This proves the equivalence. It remains to force a reversal failure within a fixed multiple of the bit length.
