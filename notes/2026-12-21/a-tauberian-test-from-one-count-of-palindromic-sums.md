# A Tauberian test from one count of palindromic sums

## The finite statistic

At an $n$-bit prime $p$ take $x$ of order at least $n$. For $m\ge1$ set

~~~math
         P_m(x)=\sum_{i=1}^m\{0,x^i+x^{-i}\}\subseteq\mathbb F_p.
~~~

The middle bit is omitted. Use $`u=\lfloor\log_2\log_2 n\rfloor`$. Keep an input if for **some** $1\le v\le u$ we have

~~~math
                          \ln|P_v(x)|\le v/4000 .                    \tag{1}
~~~

At every kept input compute

~~~math
                  k(p,x)=\left\lfloor
                          \frac{\ln p}{\ln|P_n(x)|}\right\rfloor .
~~~

Thus $k(p,x)$ is obtained by integer comparisons of powers of the cardinality with $p$. Define $`a_n`$ to be its maximum over kept inputs, with zero for the empty maximum or for $`n<4`$. Small initial indices where the denominator could vanish are omitted by setting $`a_n=0`$ there as well.

**Theorem.** For all sufficiently large $n$, $k(p,x)$ is exactly the largest positive integer $k$ for which, at $m=\lfloor kn/2\rfloor$, **either** of the following tests succeeds. They have the same answer at every such block boundary.

* The map $(a,b)\mapsto a+xb$ on $`P_m(x)\times P_m(x)`$ is injective.
* $`|P_m(x)|^2\le p`$.

The sequence $`a_n`$ is eventually nondecreasing and can eventually increase only at $`N_j=2^{2^j}`$. In particular the following are equivalent.

1. For some absolute $c>0$, every sufficiently large $n$-bit prime and every multiplier of order at least $n$ give at least $\exp(c n)$ ordinary binary sums on the first $n$ powers.
2. The integers $`a_n`$ are bounded.
3. For **one** complex number $\zeta$ of modulus one, the following expression has a finite limit as $r\uparrow1$,

~~~math
                  (1-r\zeta)\sum_{n\ge1}a_n(r\zeta)^n.               \tag{2}
~~~

The last implication is Tauberian. The forward Abelian implication holds even at every angle. The open part is to prove the regularity in (2) or to force failure of the finite injectivity test by a fixed block number. The [binary nullity test](the-integer-part-of-the-last-constant-nullity-length.md#the-finite-statistic) uses matrices of signed relations. Here the same type of radial test uses distinct cardinalities only.

## The short prefix and the lift

Write $`Y_j(z)=\sum_{i=0}^{j-1}\{0,z^i\}`$, using the same notation over a number field. Put $`c_i=z^i+z^{-i}`$. The identity

~~~math
                (z-z^{-1})z^i=z c_i-c_{i-1}\qquad(i\ge2)
~~~

gives $`|Y_{v-1}(x)|\le|P_v(x)|^2`$. For $n$ large the order implies $`|P_1(x)|=2`$ and $x^2\ne1$. Thus (1) gives $v\ge2$ and $`\ln|Y_{v-1}(x)|\le(v-1)/1000`$.

The [short-prefix argument for reversal](the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal) now gives a reciprocal nontorsion algebraic unit $\alpha$ reducing to $x$, with

~~~math
          d=[\mathbb Q(\alpha):\mathbb Q]\lt v,\qquad
                 0\lt H=\ln M(\alpha)\le1/1000 .
~~~

Only the finite prefix argument is needed. Indeed all its signed relations have a common factor through $x$ by the [prefix gcd proof](one-reflection-for-the-labels-of-ordinary-subset-sums.md#replacing-doubling-by-the-change-in-rank), since $`v^v<p`$. Cyclotomic factors through $x$ are excluded by the order. Every equality of readings lifts and the [small-count converse](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) then gives the measure bound. Reciprocity follows by Smyth's theorem as in the reversal proof. In particular the involution $\iota$ of $F=\mathbb Q(\alpha)$ sending $\alpha$ to $\alpha^{-1}$ fixes every element of $`P_m(\alpha)`$.

## Counting after pairing the powers

For every $m\ge1$ one has

~~~math
               \big|\ln |P_m(\alpha)|-mH\big|\ll d\ln(2m).          \tag{3}
~~~

For the lower bound, the ordinary sums $`y=\sum_{i=1}^m\epsilon_i\alpha^i`$ take at least $e^{mH}$ distinct values by [the volume bound (5)](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain). Map each to $y+\iota y$. Within a fiber any difference $z$ satisfies $\iota z=-z$. Thus $`|\sigma z|\le m`$ at every embedding $\sigma$, using the ordinary word at embeddings with $`|\sigma\alpha|\le1`$ and its inverse partner at all others. Subtract a fixed member of the fiber. There are at most $(8m)^d$ algebraic integers in this box, since distinct ones differ by at least one at some embedding by the integer norm. Use intervals of length $1/2$ for real coordinates and squares of side $1/2$ for complex ones.

For the upper bound let $E$ be the fixed field of $\iota$. Each embedding of $E$ has two extensions to $F$, taking $\alpha$ to a pair $\gamma,\gamma^{-1}$. At that embedding the absolute value of a member of $`P_m(\alpha)`$ is at most $`2m\max(|\gamma|,|\gamma|^{-1})^m`$. The sum of the logarithms of those maxima over the $d/2$ embeddings is exactly $H$. The same packing argument in $E$ proves the upper bound. Moreover reduction on this set is injective whenever

~~~math
                        mH+(d/2)\ln(4m)<\ln p .                      \tag{4}
~~~

Indeed a nonzero difference has absolute norm in $E$ bounded by $\exp(mH)(4m)^{d/2}$, and identification on reduction would make this integer divisible by $p$. In particular (3) holds at $x$ for $m=n$ and for all the short prefixes.

The native map $(a,b)\mapsto a+\alpha b$ on $`P_m(\alpha)^2`$ is injective since $\alpha\notin E$. A difference of its values multiplied by $\alpha^m$ is an integral polynomial in $\alpha$ of degree at most $2m+1$ and coefficient one-norm at most $4m$. Thus the map remains injective on the residue pairs if

~~~math
                       (2m+1)H+d\ln(4m)<\ln p .                      \tag{5}
~~~

Conversely, under (4) and $2mH-2d\ln(8m)>\ln p$ the map cannot be injective, since by the lower bound in (3) there are more pairs than residues. Both tests in the theorem are monotone in the radius since the sets are nested.

## Why both integer thresholds agree exactly

Write $K=\lfloor(\ln 2)/H\rfloor$. By the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md), $K\ll(\ln(2u))^3$, allowing a constant for bounded degrees. The number $M=e^H$ is an algebraic unit, up to sign the product of the conjugates outside the circle. Its degree $D$ is at most $3^{d/2}$, since a Galois translate chooses at most one member of each reciprocal pair. Every conjugate has modulus at most $M$. As $`d\le\log_2\log_2 n`$,

~~~math
             D\ll(\ln n)^{(\ln3)/(2\ln2)}=o(\ln n).
~~~

For **both** $l=K,K+1$ the algebraic integer $2-M^l$ is nonzero since $2$ is not a unit. Each factor of its norm has magnitude at most $`2+2e^H<5`$. Thus

~~~math
              |lH-\ln2|\ge \tfrac13|2-M^l|
                         \ge \tfrac13 5^{1-D}=n^{-o(1)}              \tag{6}
~~~

by the mean value theorem. This is the [integer threshold argument](the-integer-part-of-the-last-constant-nullity-length.md#proof-of-the-integer-equality) applied to the two neighbors.

Since $\ln p=n\ln2+O(1)$, (3) at $x$ gives

~~~math
             K\ln|P_n(x)|<\ln p<(K+1)\ln|P_n(x)| .
~~~

Indeed the errors $O((K+1)d\ln(2n)+1)$ are smaller than the margin $n^{1-o(1)}$ from (6). Hence $k(p,x)=K$. At $m=\lfloor Kn/2\rfloor$, the same margin proves (5). At $m=\lfloor(K+1)n/2\rfloor$, (4) still holds by $mH\le n(\ln 2+H)/2$, while $2mH-2d\ln(8m)>\ln p$ by (6). This proves both tests.

There is a finer estimate for the two first failures, in units of one site. If $R$ is the first radius with a repeated value of the map on distinct pairs and $R'$ the first with more pairs than residues, then

~~~math
       \frac{\ln p-O(d\ln n)}{2H}\le R\le R'
                      \le\frac{\ln p+O(d\ln n)}{2H}.                 \tag{7}
~~~

Use (5) below the lower endpoint and (4) and the lower count at the upper endpoint, rounding outwards. These radii are $O(n(K+1))$. In particular $2R$ and $2R'$ differ from the [first length breaking reversal](the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal) by at most $O(d\ln n/H)$.

## The jump sequence and its Abel average

For a positive integer $j$ let $`A_j`$ be the maximum of $\lfloor(\ln 2)/H\rfloor$ over reciprocal nontorsion algebraic units $\alpha$ with $d\le j$, $H\le1/1000$ and $`\ln|P_v(\alpha)|\le v/4000`$ for some $1\le v\le j$. Use zero for the empty maximum. This is finite since the minimal polynomial coefficients are bounded by $2^d e^H$. The sets are nested. For every sufficiently large $n$,

~~~math
                              a_n=A_u .                              \tag{8}
~~~

The upper bound follows from the lift, (4) at the testing prefix and (6). For the reverse, any maximizing unit has a degree-one reduction at an $n$-bit prime with order greater than $p^{1/3}$ by the [moving-field prime count](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width). Its condition $`\ln|D_F|+d\ln d=o(n)`$ holds by the power basis discriminant bound $`|D_F|\le d^d e^{2(d-1)H}`$. The prefix passes on reduction, and the proof of (3)–(6) applied to this unit gives $`k(p,x)=A_u`$. This proves (8) even with the stronger order cutoff.

The [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives the equivalence of uniform exponential growth with a positive infimum of the log measures. Such a bound makes $`A_j`$ bounded. If the infimum is zero, take reciprocal units of arbitrarily small positive $`H<1/8000`$. Each fixed unit eventually passes the native prefix test by (3). Thus $`A_j`$ is unbounded.

Finally let $`F(z)=(1-z)\sum_{n\ge1}a_nz^n`$. By (8) there is a polynomial $Q$ with

~~~math
              F(z)=Q(z)+\sum_{j\ge j_0}(A_j-A_{j-1})z^{N_j}.
~~~

The coefficients are nonnegative integers beyond the polynomial and are $O((\ln(2j))^3)$. At $`r_j=\exp(-N_j^{-5/4})`$, uniformly on the unit circle,

~~~math
       F(r_j\zeta)-F(r_{j-1}\zeta)
                  =(A_j-A_{j-1})\zeta^{N_j}+o(1).
~~~

Indeed the preceding terms vary by at most $`O(A_{j-1}N_{j-1}^{-1/4})`$ apart from the fixed polynomial. At $`N_j`$ the factors are $`e^{-N_j^{-1/4}}`$ and $`e^{-N_j^{3/8}}`$. The tail is exponentially small since $`N_{j+1}=N_j^2`$. If (2) has a finite limit, the integer increments tend to zero and hence vanish eventually. Conversely boundedness makes $F$ a polynomial by monotonicity. This proves the equivalences.

## A dichotomy for all short rational functions at once

There is a version of the injectivity test with many choices of slope. Fix $`0<\epsilon<1`$. Take any $A,B\in\mathbb Z[T]$ of degrees at most $l=\lceil n^{1-\epsilon}\rceil$ with sums of absolute coefficients at most $e^l$ and $B(x)\ne0$. Set $g=A/B$. Then $B(x^{-1})\ne0$, and exactly one of the following alternatives holds, uniformly over the choices.

* If $g(x)\ne g(x^{-1})$, the last injective block for $(a,b)\mapsto a+g(x)b$ is **exactly the same** $k(p,x)$.
* If $g(x)=g(x^{-1})$, already at radius $n$ some value has $`|P_n(x)|^{1-o(1)}`$ distinct pairs giving that value.

More precisely, put $q=2$ in the first case and $q=1$ in the second. Let $`N_m`$ be the largest number of distinct pairs in one fiber on $`P_m(x)^2`$. At every radius $m\ge1$, with $`E_0=d(l+\ln n)`$,

~~~math
 \begin{aligned}
      \ln |P_m(x)| &=\min(mH,\ln p)+O(d\ln n),
      \\ \ln |P_m(x)+g(x)P_m(x)| &=\min(qmH,\ln p)+O(E_0),
      \\ \ln N_m &=2\min(mH,\ln p)-\min(qmH,\ln p)+O(E_0).
 \end{aligned}
~~~

For the first line use (3)–(4) up to $m=\lfloor(\ln p-Cd\ln n)/H\rfloor$ with sufficiently large $C$, and monotonicity beyond. All radii up to this point have $\ln(2m)=O(\ln n)$ by the degree bound. In proving the other two lines we can assume $mH\le\ln p$. For larger $m$, use the first line and $`|P_m(x)|\le |P_m(x)+g(x)P_m(x)|\le p`$ together with $`|P_m(x)|^2/p\le N_m\le |P_m(x)|`$.

Every nonzero evaluation at $\alpha$ of $T^lB(T^{-1})$ or of

~~~math
                  T^l(A(T)B(T^{-1})-A(T^{-1})B(T))
~~~

has norm with log magnitude $`O(dl)<\ln p`$, by the degree and coefficient bounds. The first is nonzero by inversion of $B(\alpha)\ne0$. This proves the denominator assertion and shows $q=1$ exactly when $g(\alpha)\in E$.

In that case multiply all native outputs by $B(\alpha)B(\alpha^{-1})$. Their values are algebraic integers in $E$ and the multiplier reduces to a nonzero scalar. At an embedding of $E$ as in (3) each value has magnitude at most

~~~math
                   4m e^{2l}\max(|\gamma|,|\gamma|^{-1})^{m+2l}.
~~~

Packing bounds their log count by $`mH+O(E_0)`$. The lower bound follows from the first line. For $`N_m`$ use the average fiber as a lower bound and $`|P_m(x)|`$ as an upper bound. At $m=n$, $`E_0=o(nH)`$ by the degree bound.

For $q=2$ the native map is injective. Clear the denominator and choose a single native representative for each residue in $`P_m(x)`$. The outputs on these pairs are distinct algebraic integers in $F$, with absolute values at each embedding $\sigma$ bounded by

~~~math
        R_\sigma=4m e^l\max(|\sigma\alpha|,|\sigma\alpha|^{-1})^{m+l},
              \qquad \sum_\sigma\ln R_\sigma\le 2mH+O(E_0).
~~~

Two in the same residue class have difference of absolute norm at least $p$. Thus there is exact injectivity if $`2mH+O(E_0)<\ln p`$ with sufficiently large implied constant. This holds at $m=\lfloor Kn/2\rfloor$ by (6), and the first failing block follows by the same pair count as before.

To count a fiber in general, divide every coordinate by its $`R_\sigma`$. Distinct points of the fiber now have sup distance at least $`(p/\prod_\sigma R_\sigma)^{1/d}`$ by the norm inequality. Packing in the unit box, with the complex coordinates counted twice, gives

~~~math
                N_m\le C^d\max\left(1,\frac{\prod_\sigma R_\sigma}{p}\right).
~~~

Thus $`\ln N_m\le (2mH-\ln p)_++O(E_0)`$. Counting the pairs and using the first line gives both matching bounds. This proves the dichotomy.
