# An eight-variable correlation at the original prime

At an odd $n$-bit prime $p$ take $x$ of order at least $n$. Let $S$ be the set of sums of subsets of $1,x,\ldots,x^{n-1}$, put $s=|S|$ and count each distinct value once. Write

~~~math
 \begin{aligned}
      T&=s^{-3}\#\{(a,b,c,d)\in S^4:a-b=c-d\},
      \\ R_m&=s^{-6}\#\{(a,b,c,d,e,f,g,h)\in S^8:
                  (a-b)(g-h)=x^m(c-d)(e-f)\ne0\}.
 \end{aligned}
~~~

Inserting $x^m$ in the [critical second moment](the-critical-moment-of-ratios-of-binary-differences.md#one-equation-in-the-prime-field) tests the position in the original geometric sequence. In terms of the normalized counts $`q(y)=s^{-3}\#\{a-b=y(c-d)\ne0\}`$ in $S^4$ we have

~~~math
                   R_m=\sum_{y\ne0} q(y)q(x^m y) .
~~~

This is a multiplicative correlation of the ratio counts. In particular $R_m$ involves only two slopes.

## A bound with no exceptional primes

Suppose $s^{68}\le 2^n$ and put $K_n=\lceil192\ln(2n)\rceil$. Then

~~~math
    \boxed{\displaystyle
               T^{K_n}s^{-m/n}\ \le R_m\le\ T^{-K_n}s^{-m/n}
                        \qquad(0\le m\le n/2).}                       \tag{1}
~~~

The upper bound holds through $m=n$. There is no hypothesis of a fixed number field. In particular if $T\ge e^{-B}$ and $0<m\le n/2$, the quantity $-(\ln R_m)/m$ differs from $(\ln s)/n$ by at most $BK_n/m$.

The following consequence removes the loss on the upper side by counting further additive equations. Take any integers $m=m(n)$ with $m/\ln n\to\infty$ and $m\le n/2$. At each prime let

~~~math
        W_{p,m}= \sum_{\substack{x:\ \mathrm{ord}_p(x)\ge n
                                  \\ s^{68}\le2^n}}
                               T^{K_n+1}R_m .
~~~

Each factor $T$ is the probability that $a-b+c\in S$ for three independent uniform draws from $S$. Thus the extra weight asks for $K_n+1$ independent successes of this kind. Use $u=(\ln2)/68$ and let $\overline W_{n,m}$ be the arithmetic mean of $W_{p,m}$ over the $n$-bit primes. If $`h_*`$ is the infimum of positive log Mahler measures of algebraic units, then

~~~math
        \boxed{\displaystyle
        \lim_{n\to\infty}-\frac1m
                 \ln\left(e^{-um}+\overline W_{n,m}\right)
                         =\min(u,h_*).}                               \tag{2}
~~~

In particular one can take $m=\lceil(\ln n)^2\rceil$. Any positive exponential decay rate in **this shift**, along any unbounded subsequence of bit lengths, would suffice for the uniform positive gap. We prove a subexponential estimate below.

## Elementary packing in two projective coordinates

Use the marked unit $\beta$ from [the degree bound on additive energy](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#uniform-bound-at-a-single-prime), with $d=[\mathbb Q(\beta):\mathbb Q]$ and $H=\ln M(\beta)$. The bounds needed are

~~~math
                nH\le\ln s\le nu,\quad n\ge68,\qquad T\le e^{-d/16}.   \tag{3}
~~~

In its field write $O$ for the ring of integers. For a nonzero slope $z=a/b$ let

~~~math
 J=aO+bO,\qquad B(z)=\frac{\prod_\sigma\max(|\sigma a|,|\sigma b|)}
                                  {\mathrm N J},\qquad
 D(z)=\frac{|\mathrm N_{K/\mathbb Q}(ab)|}{(\mathrm N J)^2},
               \qquad K=\mathbb Q(\beta).
~~~

Both are independent of the representative. The product is over embeddings, counting each complex pair twice. We have $D(z)\ge1$ by ideal inclusion. Since $\beta$ is a unit, pairing the numerator of one height with the denominator of the other at each embedding gives

~~~math
                      B(z)B(\beta^m z)\ge e^{mH}D(z).                  \tag{4}
~~~

Indeed where $|\sigma\beta|>1$ keep $b$ in the first maximum and $\beta^m a$ in the second, and elsewhere keep $a$ and $b$ respectively.

We claim that uniformly in the field,

~~~math
                   \sum_{\substack{z\ne0\\B(z)\le e^n}}
                              \frac1{D(z)}\le (2n)^{5d}.              \tag{5}
~~~

At each real or complex place $v$ use the ordinary absolute value, with local dimension $d_v=1$ or $2$. Choose $z$ or $1/z$ as local coordinate of modulus $\rho_v\le1$. Then $D=B^2\prod_v\rho_v^{d_v}$, so $\rho_v\ge e^{-2n}$. Group by chart, by $U/2<B\le U$ and by $r_v/2<\rho_v\le r_v$, using powers of two. Put $R=\prod_v r_v^{d_v}$. On each nonempty group $U^2R\ge1$.

For two distinct points the product of local coordinate distances raised to $d_v$ is at least $1/(BB')\ge1/U^2$. This follows by taking the norm of the nonzero determinant $ab'-ba'\in JJ'$ and dividing at each embedding by the two maximal coordinate moduli. Divide each real interval or complex enclosing square of radius $r_v$ into $L=\lceil4(U^2R)^{1/d}\rceil$ parts per real coordinate. In one product cell that product of distances would be at most $(3/L)^d R<1/U^2$. Thus there are at most $L^d\le 5^d U^2R$ points per group. Since $D>U^2R/2^{d+2}$, the contribution per group is at most $4\cdot10^d$. There are at most $2n$ choices for $U$ and $8n$ choices at each place including the chart. This proves (5) for $n\ge68$.

Compared with [the three-factor product](three-simultaneous-energies-after-the-same-shift.md#counting-three-norms), two factors allow infinitely many units with $D=1$ in this field. The height cutoff and the logarithmic number of additional trials in (2) pay for those units.

## A uniform estimate in the original field

For this section use all $0\le m\le n$. First suppose $d\ln(2n)\le n/20$. Set $V=n^d e^{nH}$ and lift binary sums to the order $\mathbb Z[\beta]$. Their differences have embedding bounds $n\max(1,|\sigma\beta|)^n$, of product $V$. Every nonzero difference, determinant of two pairs of differences, or expression of the form

~~~math
                     ab'-\beta^m a'b
~~~

on those differences has absolute norm at most $2^d n^{2d}e^{3nH}<p$ by (3) and the degree condition. A nonzero element reducing to zero would have norm at least $p$ by the index of its principal ideal in the order. Consequently binary sums and ratios of nonzero differences lift uniquely, with the ratio multiplicities preserved. Whenever both terms in $q(y)q(x^m y)$ are positive, the second lifted ratio equals $\beta^m z$ for $z$ the first lifted ratio.

Each lifted ratio satisfies $B(z)\le V<e^n$ by its two coordinates. For a difference $w$ with $zw$ also a difference we have

~~~math
    w\in I=O\cap z^{-1}O,\qquad
    |\sigma w|\le\frac{n\max(1,|\sigma\beta|)^n}{\max(1,|\sigma z|)},
        \qquad \mathrm N I\prod_\sigma\max(1,|\sigma z|)=B(z).
~~~

The last identity follows by prime ideal valuations. After dividing by the radii, any two possible $w$ are separated in maximum norm by at least $(B(z)/V)^{1/d}$ since the norm of a nonzero difference is at least $\mathrm N I$. Packing gives at most $(1+2(V/B(z))^{1/d})^d\le3^d V/B(z)$ possibilities. Each gives at most $s^2$ quadruples. Since $e^{nH}\le s$, we obtain

~~~math
                           q(y)\le(3n)^d/B(z).
~~~

Also $s\le (3n)^d e^{nH}$ by packing the original binary sums with $I=O$. By (4) and (5),

~~~math
             R_m\le (3n)^{2d}(2n)^{5d} e^{-mH}
                       \le(2n)^{12d}s^{-m/n}.                         \tag{6}
~~~

If $d\ln(2n)>n/20$, then $R_m\le\sum_y q(y)\le s$, which implies (6) directly since $s^2\le e^{2nu}$. Finally $(2n)^{12d}\le T^{-K_n}$ by (3).

## Lower bound from one slope

Now take $0\le i\le m\le n/2$. The native sums for $S+x^i S$ have radii $2n\max(1,|\sigma\beta|)^{n+i}$. The same packing and (3) give $|S+x^i S|\le(5n)^d s^{1+i/n}$, even without a degree cutoff. Cauchy–Schwarz on the representation counts gives

~~~math
          q(x^i)\ge\frac{s}{|S+x^i S|}-\frac1s
                       \ge(5n)^{-d}s^{-i/n}-\frac1s .
~~~

If $\sqrt{s}\ge 2(5n)^d$, the product at $i=0,m$ contributes at least $\tfrac14(5n)^{-2d}s^{-m/n}$ to $R_m$.

Otherwise use the identities $x^i-0=x^i(1-0)$ with all four entries in $S$. They give $q(x^i)\ge s^{-3}$, so $R_m\ge s^{-6}>(2(5n)^d)^{-12}$. For the required exponent we can improve this trivial estimate by using only the identity at $i=m$. Indeed $q(1)\ge s(s-1)/s^3\ge1/(2s)$ from equal ordered pairs. Thus

~~~math
      R_m\ge 1/(2s^4) > 1/(512(5n)^{8d})
                               \ge (2n)^{-12d}s^{-m/n}
~~~

for $n\ge68$. The latter lower bound holds in the first case as well, proving (1) by (3).

## Summing over the degree

There are $O(e^{0.0052d})$ possible marked multipliers of degree $d$ at each prime by [the polynomial count (4)](the-total-contribution-of-large-degrees-to-binary-collisions.md#counting-the-candidate-degrees). In particular $T\le e^{-d/16}$ gives for every $D\ge1$

~~~math
       \sum_{x:\ d\ge D}T^{K_n+1} R_m
            \ll \sum_{d\ge D}e^{-(1/16-0.0052)d-m h_d}
            \ll e^{-D/18-m h_*},                                    \tag{7}
~~~

with the same eligibility and support restrictions as in $W_{p,m}$, where $h_d$ is the infimum at degree exactly $d$. Here we used the upper bound in (1) and $\ln s\ge nH$. This holds even for $m$ up to $n$.

For the other direction take any fixed nontorsion unit with $H<u$. It has large-order reductions at a positive proportion of primes at each large bit length by [the splitting and order argument](the-critical-moment-of-ratios-of-binary-differences.md#what-a-small-unit-forces). At these inputs $\ln s=nH+O_\beta(\ln n)$ by the packing upper bound in the proof of (6) and the [binary lower bound](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) at the fixed unit, since a nonzero native difference has norm at most $n^d e^{nH}<p$. In particular they satisfy the cutoff. We also have $T\gg_\beta1$. Indeed $|S+S|\ll_\beta s$ by the [embedding box count (3)](a-power-saving-for-the-exceptional-geometric-lists.md#the-size-at-a-prescribed-count), using the lower bound at the central cardinality and the upper bound with doubled radii. Its strict hypothesis holds since $2^{1/34}<49/48$. Thus $T\ge s/|S+S|$ is bounded below.

Now the lower bound in (1) gives $\overline W_{n,m}\ge\exp(-mH-O_\beta(\ln n))$. Take the limit with $m/\ln n\to\infty$, then the infimum over all fixed $H<u$. If there is no such $H$ the explicit term $e^{-um}$ suffices. Together with (7) this proves (2).

There is an unconditional decay estimate depending on the shift alone. For every sufficiently large $m\le n$, uniformly at every prime,

~~~math
               W_{p,m}\ll\exp\left[-(9/4-o(1))\,m
                       \left(\frac{\ln\ln m}{\ln m}\right)^3\right].    \tag{8}
~~~

For $d>m$ use the geometric degree tail in (7). For $d\le m$ the [Dobrowolski–Louboutin lower bound as stated in Dubickas and Konyagin](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1) gives $h_d\ge(9/4-o(1))(\ln\ln m/\ln m)^3$ uniformly, by eventual monotonicity and positivity at each bounded degree. Use the first sum of (7). Turning (8) into decay with a fixed positive coefficient of $m$ is the outstanding step.
