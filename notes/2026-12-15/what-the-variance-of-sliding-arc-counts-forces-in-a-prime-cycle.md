# What the variance of sliding arc counts forces in a prime cycle

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $x$. Let $d$ be its degree and write its conjugates as $g_i=\exp(h_i+i\theta_i)$. Form the positive real algebraic number
~~~math
 R(P)=\frac{d^d}{|\mathrm{disc}(P)|}
       \prod_{i\lt j}\frac{\max(|g_i|,|g_j|)}{\min(|g_i|,|g_j|)}.
~~~
If $R(P)\le2^d$, the number $Y_n(x)$ of distinct binary sums on $1,x,\ldots,x^{n-1}$ satisfies
~~~math
                        Y_n(x)\ge (21/20)^n\qquad(n\ge1).            \tag{1}
~~~
This test also gives (1) on the original prime cycle if $P$ divides the polynomial gcd of the differences of equal binary words at the tested width. The implication holds at every shorter width. An equality at the prime is then an equality at $x$, so the prime support surjects onto the algebraic support. The test $R(P)\le2^d$ itself is an exact comparison of real algebraic numbers.

The statistic $\mathcal B(P)=d^{-1}\log R(P)$ has an interpretation in terms of ordinary integer counts in intervals. Its integral formula below includes all conjugates and all reciprocal signatures. Boundedness of this statistic supplies a positive exponential rate even when the angles are equidistributed on macroscopic arcs. [Degree cutoffs from macroscopic discrepancy](a-finite-degree-cutoff-from-the-angular-discrepancy-of-a-cyclic-word-relation.md)

## The exact variance identity on one circle

Take any $m\ge2$ distinct points on a circle of circumference $m$. For $0<t\le m/2$, place an interval of length $t$ at a uniformly distributed starting point. Write $N(t)$ for the number of points inside and $V(t)$ for its variance. The mean is $t$. Set $`K(t)=V(t)-\{t\}(1-\{t\})`$, where $`\{t\}`$ is the fractional part. Then $K(t)\ge0$, since $(N-\lfloor t\rfloor)(N-\lfloor t\rfloor-1)\ge0$ for every integer $N$. The equally spaced configuration attains equality at every $t$.

Represent the points by their images $u_i$ on the complex unit circle and write $D_U=\prod_{i<j}|u_i-u_j|^2$. One has
~~~math
 \frac1m\log\frac{m^m}{D_U}
   =\int_0^{m/2} K(t)\left(\frac{\pi}{m\sin(\pi t/m)}\right)^2dt .       \tag{2}
~~~
For the proof let $s_{ij}\in(0,m/2]$ be circular distances in mean-spacing units. The probability that the random interval contains both points is $(t-s_{ij})_+/m$. Thus $K(t)$ is $1/m$ times the difference between the sums of these positive-part functions over ordered distinct pairs in the given and the equally spaced configurations. For $F(s)=\log(2\sin(\pi s/m))$, one has $F'(m/2)=0$ and $-F''(s)=(\pi/(m\sin(\pi s/m)))^2$. Integrating twice from $m/2$ gives (2), since the equally spaced squared Vandermonde is $m^m$. Distinctness ensures that $K(t)$ vanishes for sufficiently small $t$. This is a circle count version of the connection between discrepancy and pair energies. [Bilyk, Matzke and Vlasiuk on the Stolarsky invariance principle](https://arxiv.org/abs/2110.04138)

## Including the radial coordinates exactly

Draw one real number $a$ from the standard Cauchy density $1/(\pi(1+a^2))$. Use the same $a$ for every root, replacing $g_i$ by the phase $u_i(a)=\exp(i(\theta_i+a h_i))$. The points are distinct for almost every $a$. If $V_a(t)$ is their sliding count variance in circumference $d$, then
~~~math
 \mathcal B(P)=\mathbb E_a\int_0^{d/2}
 [V_a(t)-\{t\}(1-\{t\})]
 \left(\frac{\pi}{d\sin(\pi t/d)}\right)^2dt .                          \tag{3}
~~~
For each pair the Cauchy characteristic function $e^{-|v|}$ gives
~~~math
 \mathbb E_a\log |u_i(a)-u_j(a)|
     =\log|1-e^{-|h_i-h_j|+i(\theta_i-\theta_j)}|
     =\log|g_i-g_j|-\max(h_i,h_j).
~~~
Indeed if the log radii differ, the wrapped difference in angles has the Poisson distribution of radius $e^{-|h_i-h_j|}$. The boundary function $\log|1-e^{it}|$ is integrable, and its Poisson extension is $\log|1-r e^{it}|$. Equal log radii give the same formula directly. Since the unit has $\sum_i h_i=0$, twice the sum of $\max(h_i,h_j)$ over unordered pairs equals $\sum_{i<j}|h_i-h_j|$. Summation proves (3) from (2). Its integrand is nonnegative at every angle scale. In particular
~~~math
 0\le\mathcal B(P)-\log\frac d{|\mathrm{disc}(P)|^{1/d}}
            =\frac1d\sum_{i\lt j}|h_i-h_j|
            \le2(1-1/d)\log M(P).                                      \tag{4}
~~~

## A short list of interval lengths and one close-pair count

For one configuration on the circle of circumference $m$ define
~~~math
 L=\frac1m\sum_{i\ne j,\ s_{ij}<1}
       \left(\log\frac1{s_{ij}}-1+s_{ij}\right),\qquad
 T=\sum_{0\le j\le\lfloor\log_2(m/2)\rfloor}\frac{V(2^j)}{2^j}.
~~~
For $B=m^{-1}\log(m^m/D_U)$ we have the two-sided estimates
~~~math
             L+T\le 10B+9,\qquad
             B\le (\pi^2/4)(L+4+28T).                                  \tag{5}
~~~
In particular the boundedness condition in (3) is equivalent, uniformly in degree, to bounded Cauchy averages of $L+T$. The number of different sliding interval lengths needed in $T$ grows only logarithmically. Its variance at a fixed length is computed from overlaps of pairs, so no sampling of interval positions is required.

For $0<t\le1$ one has $K(t)=\mathbb E[N(t)(N(t)-1)]$. Integrating the positive-part pair formula gives $L=\int_0^1 K(t)dt/t^2$. The kernel in (2) lies between $1/t^2$ and $\pi^2/(4t^2)$. To bound $T$ from above, split an interval of length $u=2^j$ at $s\in[u/4,3u/4]$. The two counts have standard deviations $\sqrt{V(s)}$ and $\sqrt{V(u-s)}$ under uniform translation. By the triangle inequality and averaging,
~~~math
 V(u)/u\le (8/u^2)\int_{u/4}^{3u/4}V(s)ds
          \le (9/2)\int_{u/4}^{3u/4}V(s)ds/s^2 .
~~~
The intervals of integration overlap at most twice. The equally spaced variance contributes at most $\int_{1/4}^\infty (1/4)ds/s^2=1$. Together with $L\le B$ this gives the first inequality of (5).

Conversely, decompose $t\in[2^j,2^{j+1})$ into its integer binary lengths and one remainder below one. The remainder count has second moment at most $V(1)+1$. Thus $\sqrt{V(t)}\le\sqrt{V(1)+1}+\sum_{i=0}^j\sqrt{V(2^i)}$. Squaring and integrating with weight $1/t^2$ for $1\le t\le m/2$ costs at most $4(1+V(1))+24T$. Indeed the weighted partial sums are the convolution of $2^{-i/2}\sqrt{V(2^i)}$ with $2^{-j/2}$ on the nonnegative integers, and the latter sequence has one-norm below $\sqrt{12}$. Adding the part below one proves the upper bound in (5).

For instance (5) gives a uniform bound on $\mathcal B$ if the averaged close-pair count $\mathbb E_a L$ is bounded and the averaged number variances obey $\mathbb E_a V_a(2^j)\le C2^j/(1+j)^{1+\epsilon}$ for fixed $C,\epsilon>0$. Arbitrarily small individual gaps are allowed. For fixed constants these inequalities give a common positive exponential rate on the whole class. [Related criterion using sums of consecutive gaps](how-microscopic-spacing-of-the-conjugates-forces-exponential-binary-growth.md)

## From the integral to binary growth

Put $H=\log M(P)$. For each integer $k\ge2$ the dyadic resultant bound for the original unit gives
~~~math
 \log\frac d{|\mathrm{disc}(P)|^{1/d}}
 \ge \frac{k^2-1}{3}\log2-\log k-2(2^k-1)H.
~~~
The bound allows all degree losses under powering. Thus $\mathcal B(P)\le B_0$ implies the explicit lower bound $H\ge ((k^2-1)\log(2)/3-\log k-B_0)/(2(2^k-1))$. For each fixed $B_0$ a sufficiently large fixed $k$ gives a positive numerator. For $B_0=\log2$ take $k=5$, obtaining $H\ge\log(128/5)/62$. For the numerical base in (1), set $s=\log(128/5)/62$ and $\Theta(t)=\sum_{l\in\mathbb Z}e^{-tl^2}$. The two-group binary inequality and the Jacobi transformation give
~~~math
 Y_n(x)^{1/n}\ge\sqrt{\Theta(1/2)/\Theta(e^{4s}/2)}
   =e^s\sqrt{\Theta(2\pi^2)/\Theta(2\pi^2e^{-4s})}>21/20.
~~~
Indeed $(1051/1000)^{62}<128/5$ and $(128/5)^2<(5/4)^{31}$ give $e^s>1051/1000$ and $2\pi^2e^{-4s}>14$. For $t>14$ one has $\Theta(t)\le1+2/(e^{14}-1)<1+1/8000$, which proves the last comparison. [Two-group theta inequality at every width](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder)

Conversely, as $H\to0$, the same resultant bound implies $\mathcal B(P)\ge(1/(3\log2)-o(1))\log^2(1/H)$. Hence any sequence defeating the uniform growth conjecture must have unbounded close-pair counts, unbounded dyadic variance sums, or both, after the averaging in (3). [Dyadic resultant estimate](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md) · [Binary inequality](a-positive-binary-rate-from-angles-at-any-stride-up-to-the-degree.md)

The threshold $R(P)\le2^d$ holds in unbounded degrees. For the degree-ten Lehmer polynomial $P_0$ with outer root $\lambda<6/5$, its discriminant is $1332031009$ and $R(P_0)=10^{10}\lambda^{18}/1332031009<2^{10}$. For a positive integer $b$ with $P_0(X^b)$ irreducible, the paired-radii sum $\sum_{i<j}|h_i-h_j|$ and the degree both multiply by $b$. The discriminant identity $|\mathrm{disc}(P_0(X^b))|=b^{10b}|\mathrm{disc}(P_0)|^b$ shows that $\mathcal B$ is unchanged. There are arbitrarily large such $b$. In the finitely generated unit group of $\mathbb Q(\lambda)$, the nontorsion element $\lambda$ is a $`b`$th power for only finitely many prime $b$. For other primes, a root of $X^b-\lambda$ of degree $e<b$ over this field would have norm $z$ satisfying $z^b=\lambda^e$. Bézout's identity would make $\lambda$ a $`b`$th power there. The absence of a degree-$`e`$ root forces irreducibility, and the tower formula gives degree $10b$ over the rationals.

The same interval calculation can be used at a power $x^q$. Put $e=[\mathbb Q(x):\mathbb Q(x^q)]$ and $m=d/e$. Pull an interval of circumference fraction $t/m$ back under multiplication of angles by $q$. This gives $q$ equally spaced arcs of the same total length. At every slope $a$, the count in their union on the original $d$ points, divided by $e$, is exactly the single-interval count on the $m$ phases from $x^q$. Indeed each conjugate of $x^q$ has $e$ preimages, and the phase construction commutes with powering. Thus (3) measures the joint fluctuations of the counts in these arcs, including their covariances. If $R(P_{x^q})\le2^m$, then $h(x)\ge (e/q)\log(21/20)$ for the limiting per-position logarithmic support $h(x)$. To see this, $e\le q$ and the first $e$ powers of $x$ are independent over $\mathbb Q(x^q)$. Taking those residue classes of positions gives $Y_{qn}(x)\ge Y_n(x^q)^e$, and submultiplicativity gives $Y_n(x)\ge\exp(nh(x))$ at all widths. This extends the uniform test to any $q/e$ bounded by a fixed constant.

## Which degrees can contribute to the determinant generating function?

The single dyadic estimate below gives a first discriminant filter. A weighted calculation sharpens it to $4^d|\mathrm{disc}(P)|<d^d$ at the same margins. [Weighted dyadic bound](a-weighted-dyadic-discriminant-bound-from-the-path-laplacian.md)

Fix a rational margin $0<\epsilon\le1/10$. In the determinant reduction let $Q_d(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$. Every admissible polynomial for which $Q_d(P)\le1+\epsilon$ passes both of the following filters:

~~~math
                 d\ge56,\qquad
                 |\mathrm{disc}(P)|^{1/d}<3d/8 .
~~~

Indeed $Q_d(P)\ge M(P)^2$. For degrees through 55 the stable-degree theorem and the lattice upper bound $\limsup_n Y_n(x)^{1/n}\le M(P)$ give $M(P)\ge\tau>1.17$. At any degree, insert $2H\le\log(1+\epsilon)$ into the dyadic resultant bound above with $k=5$. This gives

~~~math
       \frac{|\mathrm{disc}(P)|^{1/d}}{d}
          \le\frac5{256}(1+\epsilon)^{31}
          \le\frac5{256}(11/10)^{31}<\frac38 .
~~~

The last comparison is the integer inequality $5\cdot11^{31}<96\cdot10^{31}$. In particular the integral in (3) exceeds $\log(8/3)$ for every possible failure. The discriminant filter only requires integer arithmetic, using $8^d|\mathrm{disc}(P)|< (3d)^d$. [Stable degree through 55](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md) · [Determinant ratio lower bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Let $b_d$ sum $\Delta_{d^2-1}(P)$ over the filtered admissible polynomials with $Q_d(P)\le1+\epsilon$. The filters remove no terms from the original series $B_\epsilon(z)=\sum_d b_d z^d$. Each nonzero coefficient satisfies $b_d\ge d(d+1)^{d-1}\ge d^d$. Consequently an effective bound $B_\epsilon(1/2)\le L$, with $L\ge1$, would exclude every failure in degree $d>\lfloor\log_2 L\rfloor$, since one failure contributes at least $(d/2)^d\ge2^d$. This would give an actual finite enumeration, with the coefficient bounds of the determinant reduction. The missing estimate is an upper bound for the full filtered series for some fixed positive margin. The exact discriminant filter and any finite number of coefficients alone do not supply that estimate. [Coefficient bound and a recurrence certificate that would suffice](a-degree-recurrence-test-weighted-by-the-actual-gram-determinant.md)

## The logarithmic-width problem at primes

For every $\epsilon>0$, choose a sufficiently small fixed $\gamma>0$ with $\gamma\log9<\epsilon$. Here and in the estimates below, $\log$ without a subscript denotes the natural logarithm. Set $w=\lfloor\gamma\log X\rfloor$. Outside $O_\epsilon(X^\epsilon)$ exceptional primes $p\in(X/2,X]$, the following holds simultaneously for all multipliers of order at least $(\log_2 p)(\log_2\log_2\log_2 p)$. If $Y_w(y)\le p^\delta$ with $0<\delta/\gamma<1/96$, the word collisions at $y$ have a common marked nontorsion irreducible factor $P$, and
~~~math
 \mathcal B(P)\ge\frac{k^2-1}{3}\log 2-\log k-24(2^k-1)\delta/\gamma
 \qquad(k\ge2).
~~~
The statement holds for sufficiently large $X$ at the chosen parameters. In particular every multiplier witnessing a $\delta$-bad prime outside this exceptional set obeys the test in the published finite-field formulation. Choosing $k=\lfloor\log_2(\gamma/\delta)\rfloor$ gives a required variance integral of at least $(1/(3\log2)-o(1))\log^2(\gamma/\delta)$ as $\delta/\gamma\to0$. [Breuillard and Varjú, definition of bad primes and Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

To see the exceptional-set bound, collect the distinct monic irreducible factors of all signed words of degree below $w$, omitting the zero word and powers of the variable. There are at most $w3^w$ factors and each has measure at most $\sqrt w$ by the coefficient two-norm bound. For each pair of distinct factors remove the prime divisors of its nonzero resultant. The resultant has log absolute value at most $w^2\log 2+w\log w$ by bounding each root difference with $2\max(1,|z|)\max(1,|z'|)$. The number of removed primes is therefore $O(w^4 9^w)=O_\epsilon(X^\epsilon)$. Outside them at most one factor can reduce to zero at $y$. A collision exists since $p^\delta<2^w$. Every collision difference has this same marked factor, and every binary equality at its root reduces to an equality at $y$. Thus the counts at width $w$ agree exactly. A cyclotomic factor of degree below $w$ has conductor $O(w\log\log(3w))$, below the prescribed order when $\gamma$ is sufficiently small. This is the ordinary resultant reduction at the chosen shorter logarithmic window. [Totient estimate and exceptional-prime argument](https://arxiv.org/pdf/1810.13363#page=6)

Finally $w\ge\gamma\log X/2$ for large $X$. The all-width estimate $n^{-1}\log Y_n\ge\min(1/8,H)/6$ gives $\min(1/8,H)\le6\delta\log p/w\le12\delta/\gamma<1/8$. Insert $H\le12\delta/\gamma$ in the discriminant bound and use (4). The unrestricted problem is to exclude witnesses with this growing variance integral. Macroscopic angular equidistribution alone still permits them.

A verifier computes the sliding counts from interval endpoints using rational arithmetic, integrates their variance between its breakpoints, and compares the result with the Vandermonde product. It also checks the labeled prime-word example. [Verification script](verify_sliding_arc_variance.py)
