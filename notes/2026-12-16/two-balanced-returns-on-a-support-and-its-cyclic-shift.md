# Two balanced returns on a support and its cyclic shift

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have multiplicative order at least $n$. Write $Y_n$ for the number of distinct binary subset sums of $1,x,\ldots,x^{n-1}$, $g=(\ln Y_n)/n$, and $C_n$ for the probability that two independent fair binary subsets have the same sum. Their collision entropy $E=-\ln C_n$ satisfies $E\le\ln Y_n$ by Cauchy–Schwarz.

Take $m$ to be the largest power of two at most $n$, and $k$ the even integer nearest to $2(m-1)/3$. Below we take $m\ge4$ so $0<k<m$. Choose a uniform $k$-subset $S$ of $\{0,\ldots,m-1\}$. Let $S^+$ be its one-step cyclic shift, so site $m-1$ moves to site zero. Independently given $S$, sign $S$ and $S^+$ uniformly with exactly $k/2$ of each sign. Write $W,V\in\mathbb Z[T]$ for the two signed polynomials in that order and $R$ for the event $W(x)=V(x)=0$. Define
~~~math
 J_1(p,x)=\Pr(R\mid m-1\in S),\qquad
 J_0(p,x)=\Pr(R\mid m-1\notin S).
~~~

The position of the wraparound site imposes a strong restriction on a slow multiplier. On every dyadic interval as $X\to\infty$,
~~~math
 \sum_{X\le p<2X}
 \ \sum_{\substack{x\in\mathbb F_p^\times,\ \operatorname{ord}_p(x)\ge n\\
                         \ln Y_n\le n/55}} J_1(p,x)
                       \le X^{o(1)}.                                      \tag{1}
~~~
In the other case, absolute constants $c_0,c_1>0$ give, at each sufficiently large prime,
~~~math
 E\le c_0 n\quad\Longrightarrow\quad
                 J_0(p,x)\ge c_1\frac{C_n^4}{(1+E)^2}.                  \tag{2}
~~~
In particular, fix $0<\varepsilon<1$. There exists $\delta>0$ depending only on $\varepsilon$ such that, outside $O(X^\varepsilon)$ primes in $[X,2X)$, every eligible $x$ with $Y_n\le p^\delta$ satisfies
~~~math
                     \Pr(m-1\in S\mid R)<p^{-\varepsilon/4}.            \tag{3}
~~~
The unconditional probability of selecting this site is $k/m\to2/3$.

There is also a deterministic certificate at **every prime**. If any such pair of balanced signings returns with $m-1\in S$ and has at most $16{,}384$ sign disagreements after cyclically matching the sites, then $Y_n>\exp(n/55)$. The proof below in fact permits $50{,}000$ disagreements. Estimates (1)–(3) leave open whether every eligible multiplier has exponential ordinary subset growth.

## The obstruction at an occupied wraparound site

Coefficient parity records exactly the selected support. At an occupied wraparound site, the interior terms of $TW-V$ therefore cancel modulo two, while the constant and degree-$m$ coefficients are both odd. Hence
~~~math
               TW-V\equiv T^m-1=(T-1)^m\pmod 2.                         \tag{4}
~~~

Suppose $g\le1/55$. The fixed-scale inverse theorem supplies a monic irreducible integer polynomial $P$ of a nontorsion algebraic unit, with $P(x)=0\bmod p$, $d=\deg P\le(\ln p)/12$, and $H=\ln M(P)<0.019$, where $M(P)$ is its Mahler measure. Such a mark has $n\ge256$ by the elementary support bound. Fix one allowed $P$ for each such pair $(p,x)$. [All-prime fixed-scale inverse and estimates](../2026-12-15/when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts)

The reduction $\bar P$ cannot divide $(T-1)^m$. Indeed divisibility would force $\bar P=(T-1)^d$. For the integral companion matrix $A$ and the smallest power of two $q\ge d$, Cayley–Hamilton in characteristic two gives $A^q\equiv I\bmod2$. Squaring gives $A^{2q}\equiv I\bmod4$. Nontorsion gives a nonzero determinant, so the conjugate product bound implies
~~~math
  4^d\le|\det(A^{2q}-I)|\le2^d e^{2qH},
  \qquad H\ge\frac{d\ln2}{2q}>\frac{\ln2}{4}.
~~~
Here $q<2d$. This contradicts the selected height cap. In particular $P$ cannot divide $TW-V$ over $\mathbb Z$, and at least one of $W,V$ fails to vanish at a complex root of $P$. [A stronger pure-power residue bound](../2026-12-14/selection-from-the-boolean-degree-and-reflection-of-a-coefficient-mask.md#complementary-reflection-covers-every-reciprocal-factor)

## Counting the occupied returns across primes

Split $[X,2X)$ by the value of $n$, with at most two groups. Within a group the conditional experiment at an occupied wraparound site is the same finite sampling of integer words for every prime and multiplier. Fix its draw $(W,V)$ before summing over the primes. The possible polynomials $P$ belong to a catalogue of size $X^{o(1)}$, since their degrees are $O(\ln X)$ and their measures are bounded absolutely. [Subexponential count of bounded-measure polynomials](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For each $P$ used in the group take $B=W$ if $P\nmid W$, and $B=V$ otherwise. By (4) and the height gap, $B$ has nonzero resultant with $P$. Every pair assigned to $P$ at which the draw returns has both $P(x)=0$ and $B(x)=0$ modulo $p$. If there are $s$ such distinct $x$ at one prime, the nullity of multiplication by $B$ on $\mathbb F_p[T]/\bar P$ is $\deg\gcd(\bar P,\bar B)\ge s$. Smith normal form of its integral lift thus gives $p^s\mid\operatorname{Res}(P,B)$, including primes at which $\bar P$ has repeated roots. The product over the complex roots of $P$ gives
~~~math
  \ln|\operatorname{Res}(P,B)|
          \le d\ln k+(m-1)H=O(\ln X\,\ln\ln X).
~~~
Charging $\ln p$ for each returning pair therefore costs at most $O(\ln\ln X)$ pairs per polynomial. Sum over the catalogue and average over the original draw. This proves (1).

## Counting the returns when the last site is empty

Conditional on $m-1\notin S$, the support is a uniform $k$-subset of the first $m-1$ sites. Write $b(S)$ for the probability that a balanced signing of $S$ vanishes at $x$. Shifting this signing now multiplies its sum by $x$. The independent signing on $S^+$ consequently has the same conditional return probability, and Jensen gives
~~~math
                      J_0=\mathbb E b(S)^2\ge(\mathbb E b(S))^2 .
~~~
The mean here is the balanced return probability at active count $k=2(m-1)/3+O(1)$ on a word of length $m-1$. The two-stage estimate at this composition bounds it below by an absolute constant times $C_{m-1}^2/(1+E_{m-1})$ whenever $m-1\ge A(1+E_{m-1})$ for a sufficiently large absolute $A$. Indeed each of the two pools has size comparable to $m-1$, the condition needed for the fixed-distance estimate in that proof. Adding independent binary digits decreases the squared two-norm, so $C_{m-1}\ge C_n$ and $E_{m-1}\le E$. Since $m>n/2$, choosing $c_0$ sufficiently small proves (2). [Two-stage comparison at a prescribed number of holes](balanced-signed-returns-with-a-prescribed-number-of-holes.md#filling-the-unused-sites-down-to-the-collision-entropy)

For (3), (1) removes at most $X^{\varepsilon/2+o(1)}$ primes at which any mark under the $1/55$ cap has $J_1>X^{-\varepsilon/2}$. Take
~~~math
        0<\delta<\min\{\varepsilon/32,1/(55\ln2),c_0/\ln2\}.
~~~
The support bound $Y_n\le p^\delta$ ensures both rate hypotheses and $C_n\ge p^{-\delta}$. By (2), $J_0\gg p^{-4\delta}/(1+\delta\ln p)^2>0$. Thus the conditional probability exists. Bayes' formula bounds it by $[k/(m-k)]J_1/J_0$. The bracket is bounded absolutely for large $n$, and the resulting $p^{-\varepsilon/2+4\delta+o(1)}$ is smaller than $p^{-\varepsilon/4}$.

## An all-prime certificate from nearly matching signs

Take an occupied pair that returns at $x$ and let $B$ denote its number of sign disagreements after matching site $i$ with site $i+1\bmod m$. The integer polynomial $F=TW-V$ has two end coefficients of absolute value one. Its interior coefficients have absolute value two exactly at disagreements there. Thus $\|F\|_1\le2+2B$ and $\deg F=m$. We have $F(x)=0$ while (4) ensures $P\nmid F$ for every $P$ supplied by the slow-multiplier theorem. Consequently the nonzero resultant would obey
~~~math
       \ln p\le\ln|\operatorname{Res}(P,F)|
               \le d\ln(2+2B)+mH
               < \tfrac{\ln p}{12}\ln(2+2B)+0.019n.
~~~
For $B\le50{,}000$, use $\ln(100002)<11.52$ and $\ln p>(n-1)\ln2>0.68n$ at a slow mark. The last expression is less than $(0.96+0.019/0.68)\ln p<\ln p$, a contradiction. This proves the deterministic certificate, independently of the frequency of such pairs.
