# The best relative modular approximation at two Fricke-related heights

Let $G_k$ be the least value of $2^{\deg P}\|P^{[k]}\|_1$ over minimal polynomials of nontorsion algebraic units. Here $P^{[k]}$ raises every root to the $k$th power, with multiplicity. The first-drop selector is $c_m=(G_{64m^6}/1024)\bmod 2$, taking values zero and one. Its Lambert series and benchmark are

~~~math
 L(z)=\frac54+\sum_{m\ge1}m c_m\frac{q^m}{1-q^m},\qquad
 E_{31}(z)=\frac{31E_2(31z)-E_2(z)}{24},\qquad q=e^{2\pi iz}.
~~~

Here $E_2(z)=1-24\sum_{m\ge1}m q^m/(1-q^m)$. The benchmark selector is $\mathbf1_{31\nmid m}$. Its period comes from the two irreducible quintic factors of the degree-ten polynomial modulo two, whose roots have order 31. If a smaller unit exists, $c_m$ agrees with the benchmark up to its first omission $M$ and vanishes for $m\ge bM$, where $b=(17/6)^{1/6}$. Otherwise $L=E_{31}$. [Derivation of the level](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial) · [Transition bound for the minimum](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

The best uniform relative error on the imaginary axis satisfies the exact alternative

~~~math
 \inf_{F\in M_2(\Gamma_0(31))}
   \sup_{y>0}\frac{|L(iy)-F(iy)|}{E_{31}(iy)}
 =\begin{cases}0&\text{if the benchmark always wins},\\
                 1/2&\text{if there is a first drop}.
   \end{cases}                                                        \tag{1}
~~~

The space has trivial character. In particular an independent global approximation with any fixed error strictly below one half would prove optimality of the degree-ten benchmark. On every fixed compact interval of heights the relative error against the benchmark itself can be exponentially small in a hypothetical late $M$, by summing its missing Lambert terms. The supremum in (1) includes heights tending to the two cusps.

## The distance at two points

For $\ell=3,31$, define $E_\ell=(\ell E_2(\ell z)-E_2(z))/24$ and $C_\ell=(\ell-1)/24$. For any subset $S$ of the positive integers prime to $\ell$ let

~~~math
 L_S(z)=C_\ell+\sum_{m\in S}m\frac{q^m}{1-q^m},\quad
 R_S(y)=\frac{L_S(iy)}{E_\ell(iy)},\quad
 y_+=N/\sqrt\ell,\quad y_-=1/(N\sqrt\ell),\quad N\ge1 .
~~~

Both denominator values are positive. Every $F\in M_2(\Gamma_0(\ell))$ satisfies $F(iy_-)=N^2 F(iy_+)$. For the Eisenstein line this follows from the transformation of $E_2$. At level three there are no weight-two cusp forms since $X_0(3)$ has genus zero, as witnessed by its eta-quotient coordinate. At level 31 the cusp space consists of the two embeddings of one newform, both of Fricke sign $-1$. Equivalently the weight-two slash operator of the Fricke involution is $-1$ on the entire space at each of these two levels. [Coordinate at level three](a-cubic-modular-equation-at-any-fixed-growth-threshold.md#the-level-three-identity) · [Level-31 space](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/) · [Fricke sign of its newform orbit](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/)

Consequently the best two-point relative error is

~~~math
 d_N(S)=\inf_F\max_{y\in\{y_-,y_+\}}
         \frac{|L_S(iy)-F(iy)|}{E_\ell(iy)}
       =\frac12\,|R_S(y_+)-R_S(y_-)| .                                 \tag{2}
~~~

Indeed $F/E_\ell$ takes the same value at both points. The midpoint of the two observed ratios attains the infimum, as a scalar multiple of $E_\ell$. For finite $S$, $R_S(y_+)\to1$ and $R_S(y_-)\to0$ as $N\to\infty$. The latter follows from $L_S(iy)=O_S(1/y)$ at zero and the exact weight-two transformation of $E_\ell$. These limits give the lower bound in (1). The form $E_\ell/2$ gives the matching upper bound since $0\le R_S(y)\le1$ at every height.

For the positive-gap question at a prescribed threshold $t>1$, take $\ell=3$ and $S=\{3\nmid m:G_m\ge t^m\}$. If all measures are at least $t$, then every eligible index belongs to $S$. A fixed polynomial $P$ of degree $d$ with $M(P)<t$ gives $G_m\le4^d M(P)^m<t^m$ eventually, so $S$ is finite. Thus (1) at level three is also exactly zero or one half, according as every measure is at least $t$ or a smaller one exists. An upper bound strictly below one half at **one** fixed $t>1$ would suffice for a positive gap. [Threshold series and arithmetic comparison](a-cubic-modular-equation-at-any-fixed-growth-threshold.md#the-first-missing-factor)

## Uniform precision for a first reaching width

Take $S=\{m:1\le m<w,\ \ell\nmid m\}$ with integer $w\ge1$. Define

~~~math
 \alpha=2\pi/\sqrt\ell,\qquad
 J(t)=\frac6{\pi^2}\int_t^\infty\frac{u}{e^u-1}\,du .
~~~

As $N\to\infty$, **uniformly in all $w$**, even when $w/N\to\infty$,

~~~math
             2d_N(S)=J(\alpha w/N)(1+O_\ell(1/N)).                      \tag{3}
~~~

In particular two values at scale $N$ determine $w$ up to $O_\ell(1)$ by inverting the fixed function $J$. This precision refers to exact input values. When $w/N$ is large the distance itself is exponentially small.

To prove (3), set $h(u)=u/(e^u-1)$ with $h(0)=1$. For every $t,v\ge0$,

~~~math
               e^{-v}h(t)\le h(t+v)\le e^{-v/2}h(t).
~~~

Indeed $e^u h(u)=u/(1-e^{-u})$ increases and $e^{u/2} h(u)=u/(2\sinh(u/2))$ decreases. Thus $h(t)\le\int_t^\infty h\le2h(t)$. At $y_-$ the missing Lambert tail is $(N/\alpha)\sum_{m\ge w,\ \ell\nmid m}h(\alpha m/N)$. The indicator has mean $1-1/\ell$ on every period and bounded discrepancy on all intervals. Partial summation and monotone integral comparison give

~~~math
 \sum_{m\ge w,\ \ell\nmid m} h(\alpha m/N)
   =(1-1/\ell)(N/\alpha)\int_{\alpha w/N}^\infty h
      +O_\ell(h(\alpha w/N)).
~~~

The error is relative $O_\ell(1/N)$ for all $w$. The analogous full sum, including $C_\ell$ with its original scaling, normalizes the integral by $\int_0^\infty h=\pi^2/6$. At $y_+$ the relative missing tail is $O_\ell(w e^{-\alpha Nw})$. Since $J(t)\gg (1+t)e^{-t}$, this is $O_\ell(e^{-\alpha N/2})J(\alpha w/N)$ uniformly for all integers $w\ge1$ at large $N$. Formula (2) proves (3). Finally $1/2\le-(\log J)'\le1$, so the relative error in (3) gives the asserted additive width error. One may cap the argument of $J^{-1}$ at one at the left endpoint.

One can resolve the bounded ambiguity in the inverse analytically. Write $k$ for the element of $[0,\ell-1]$ congruent to $-w$ modulo $\ell$. Then
~~~math
       2d_N(S)=J\!\left(\frac{\alpha}{N}\left(w-\frac{k}{\ell-1}\right)\right)
                            (1+O_\ell(N^{-2})).                            \tag{3a}
~~~
To verify the endpoint correction, put $v=\alpha/N$, $t=vw$. The trapezoid estimate for the full sum starting at $w$ gives $v^{-1}\int_t^\infty h+h(t)/2+O(vh(t))$. Its error follows from $\int_t^\infty|h''|\ll h(t)$, by Taylor expansion at zero and differentiating $h(u)=ue^{-u}/(1-e^{-u})$ for $u\ge1$. The omitted multiples start at $t+kv$ and have spacing $\ell v$. Subtracting their trapezoid estimate leaves $(1-1/\ell)v^{-1}\int_t^\infty h+(k/\ell)h(t)+O_\ell(vh(t))$. This is the same integral with lower endpoint $v(w-k/(\ell-1))$, up to $O_\ell(vh(t))$. The full denominator is exactly $N^2 E_\ell(iy_+)=N^2(C_\ell+O_\ell(e^{-\alpha N}))$. The high-point tail is negligible as above, proving (3a).

Inversion now determines the effective width $w-k/(\ell-1)$ to $O_\ell(1/N)$. Those widths lie on the grid $(\ell/(\ell-1))\mathbb Z_{\ge0}$, so for all sufficiently large $N$ rounding recovers the grid point. The only ambiguity is between $w$ and $w+1$ when $\ell\mid w$, which give exactly the same selector. In fact strict separation of different selectors already holds at any $N>1$. In (2) each omitted eligible $m$ contributes the positive quantity $[h(\alpha m/N)-h(\alpha mN)]/[2\alpha N E_\ell(iy_+)]$ to the distance.

For the level-31 score selector after a first omission, the missing terms at $y_-$ lie between the tails starting at $\lceil bM\rceil$ and $M$. At $y_+$ their contribution is at most the tail starting at $M$. Hence for $N/M$ in any fixed compact subinterval of $(0,\infty)$,

~~~math
 J(\alpha bM/N)-O(1/N)\ \le\ 2d_N\ \le\ J(\alpha M/N)+O(1/N).          \tag{4}
~~~

The errors may depend on the compact interval. In particular every late drop forces order-one relative error against **every** weight-two level-31 form at a pair of heights with $M\le N<2M$, even allowing a new form at each scale.

For the ordinary problem let $Y_m$ be the number of binary sums of the first $m$ powers of $x\in\mathbb F_p^\times$, $w$ the first width with $Y_w\ge p^\delta$, and $n=\lceil\log_2p\rceil$. Use the level-three series with $S=\{3\nmid m:Y_m<p^\delta\}$. This is an initial segment on its eligible indices because $Y_m$ is nondecreasing. Formula (3) applies at $N=n$ for **every** prime and multiplier. A uniform positive lower bound on $d_n$ forces $w=O(n)$ and therefore $\log Y_n\gg_\delta n$, since $\log Y_w\le\lceil w/n\rceil\log Y_n$. Conversely, at sufficiently large primes uniform exponential growth gives such a lower bound upon choosing $\delta>0$ sufficiently small. This is the positive-gap version using actual finite-group counts. Bounding this two-point discrepancy below by a constant on the required high-order marks remains open.

The size of the discrepancy on a hypothetical slow sequence can also be bounded in terms of its measured growth rate $g=\log(Y_n)/n$. Write $A=2\pi\delta\log2/\sqrt3$, with $0<\delta<1$ fixed. At every multiplier of order at least $n$, as $g\to0$,

~~~math
             2d_n\ll_\delta (1+A/g)e^{-A/g}.                             \tag{5}
~~~

Indeed the block bound gives $w/n\ge\delta\log p/(ng)-1$. Replacing $(\log p)/n$ by $\log2$ in this lower bound costs $O(1/(ng))$, with $ng\ge\log n$ from the distinct powers. Formula (3) and $J(t)\sim(6/\pi^2)(1+t)e^{-t}$ prove (5). This uniform estimate uses only finite-group counts.

There is a matching asymptotic if a binary collision occurs within $B\le\lfloor\log_2 n\rfloor$ sites and the log Mahler measure of its marked factor tends to zero. In that case $w=(\delta\log p/g)(1+O_\delta(e^{-c'/g}))$ for some absolute $c'>0$ by the short-collision transfer. Thus $\alpha w/n=A/g+o(1)$ and

~~~math
              2d_n\sim\frac6{\pi^2}(1+A/g)e^{-A/g}.
~~~

A genuine slow sequence of this type would therefore give an exponentially accurate modular fit at these two points. [Short-collision transfer and width estimate](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md)

## An actual pair of reciprocal polynomials with an arbitrarily late drop

The following family shows what a modular proof has to extract from the specific degree-ten benchmark. Each individual candidate has a modular parity product. The minimum of the scores of just two power-stable reciprocal candidates can nevertheless agree with the level-31 series arbitrarily far into its expansion and then have relative distance exactly $1/2$ in (1).

Let $P_0$ be the degree-ten Lehmer polynomial and $\tau>1$ its unique expanding root. Fix a power of two $s$ with $\mu=\tau^s>3$ and use $B=P_0^{[s]}$ as the first candidate. Its degree is ten and it is irreducible. Indeed every embedding over $\mathbb Q(\tau^s)$ sends $\tau$ to a conjugate of the same modulus, so fixes it. Modulo two, Frobenius permutes the roots, so the roots of $B$ still have order 31.

For $j\ge2$ take the real root $\beta_j\in(2,3)$ of
~~~math
                  X^j(X-2)+(1-2X)=0
~~~
and let $Q_j$ be its monic minimal polynomial of degree $d$. To count roots outside the unit circle, replace $1-2X$ by $u(1-2X)$ for $0<u<1$. On the unit circle $|X^j(X-2)|=|1-2X|$, so Rouché's theorem puts exactly $j$ roots strictly inside, with one outside. As $u\uparrow1$ at most one root, counting multiplicity, is strictly outside. The signs at 2 and 3 give the desired root, and reciprocity gives exactly one root strictly inside, its inverse. The monic polynomial has constant term one. Its factor $Q_j$ therefore defines a unit, and the norm forces the inverse to be a conjugate of $\beta_j$. Thus $Q_j$ is reciprocal with $M(Q_j)=\beta_j$. The same unique-expanding-root argument used for $B$ shows its degree stays unchanged under every positive power. In particular no two distinct conjugates of either candidate have a root-of-unity quotient. The $\beta_j$ are all distinct by the displayed equation. Since their measures are below three, the elementary symmetric coefficient bounds give only finitely many of bounded degree. Hence $d\to\infty$.

At an ordinary width $v$, take the minimum of the two scores $2^{10}\|B^{[v]}\|_1$ and $2^d\|Q_j^{[v]}\|_1$. For $d>20$, $B$ strictly wins if $v<(d-20)\log 2/\log(\mu/2)$, since its upper score bound is $2^{20}\mu^v$ and its competitor's lower bound is $2^d\beta_j^v$. The second polynomial strictly wins when $v>(2d-10)\log2/\log(\mu/3)$ by the opposite bounds. On sampling $v=64m^6$ and dividing by $1024$ before taking parity, the initial bits are $\mathbf1_{31\nmid m}$ and every sufficiently late bit is zero. The first omission is of order $d^{1/6}$, with constants independent of $j$.

For an individual unit polynomial the parity of $\|P^{[64m^6]}\|_1$ is determined by which orders of roots of $P\bmod 2$ divide $64m^6$. Each order condition selects the multiples of one integer in $m$. Inclusion-exclusion and the discriminant product therefore give a modular unit for the individual Euler product with exponent 24, after its leading monomial is supplied. The example uses exactly the same minimum and parity operations as the original question, with a different pair of competing polynomials. It proves that modularity at individual candidates and agreement on a growing coefficient prefix alone permit either outcome for the selector. [Modular units of individual candidates](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#the-modular-unit-of-one-polynomial)
