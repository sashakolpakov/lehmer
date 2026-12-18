# Ordinary binary collision counts at two widths without a prefix filter

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, $R=n^2$ and $m=\lfloor\sqrt{\ln n}\rfloor$. Use every $x\in\mathbb F_p^\times$ of order at least $n$. At width $j$, take $2R$ independently and uniformly sampled subsets of $`\{0,\ldots,j-1\}`$. For each subset sum the corresponding powers of $x$. Let $c_j$ be the probability that the sum of the first $R$ outputs equals the sum of the last $R$ outputs in $\mathbb F_p$. Set $q_j=c_j/c_{j-1}$, with $c_0=1$. Separately let $Y_n$ count the distinct outputs of **one** subset at width $n$.

**Theorem.** Fix $0<\eta<1/2$. Whenever $q_m>1/2+\eta$, at every sufficiently large prime,

```math
 \frac{1-q_n^2}{2}-O_\eta(E_n)
       \ \le\ \frac{\ln Y_n}{n}\ \le\ -\ln q_n+O_\eta(E_n),
 \qquad E_n=\frac{m\ln(2n)}{n}.                                         \tag{1}
```

For example, $q_m>3/5$ and $q_n\le9/10$ force $Y_n\ge \exp[(19/200-O(E_n))n]$. On the same short-count condition the original binary partitions through width $n$ coincide exactly with those of an algebraic unit $\alpha$ of degree $d<m$ reducing to $x$. Its logarithmic Mahler measure satisfies

```math
                      |\ln M(\alpha)+\ln q_n|=O_\eta(E_n).               \tag{2}
```

No ordinary binary collision in the first $m$ positions is assumed. The lower bound in (1) can be replaced by $I(-\ln q_n)-O_\eta(E_n)$ with the function $I$ below.

The support bounds (1) and (2), including the displayed exponential example, in fact hold for **all** $x\ne0$ without an order assumption. The factor in their proof can then be cyclotomic. At a root of unity take $H=I(H)=0$; the norm, Gaussian estimates and support upper bound below still apply. For the maximum (3) and the strict benchmark comparison one may weaken the order condition to $\varphi(\mathrm{ord}_p(x))\ge m$. Indeed if a cyclotomic $\Phi_k$ of degree below $m$ were marked, the order would divide $k$, giving $\varphi(\mathrm{ord}_p(x))\le\varphi(k)<m$. The fixed counterexamples used below still have order at least $n$ and hence totient at least $\sqrt{n/2}>m$.

There is also a single exact comparison at the short width. Write $\tau=1.1762808\ldots$ for the Salem benchmark. The unrestricted minimum never drops below its degree-ten branch if and only if every multiplier in the stated order range satisfies $q_m<1/\tau$ at every sufficiently large prime. It suffices to prove this inequality on a density-one set of primes. If $`\mu_*`$ is the infimum of measures of nontorsion algebraic units, then on **every** density-one prime set $\mathcal P$,

```math
    \limsup_{\substack{p\to\infty\\p\in\mathcal P}}
               \ \max_{\mathrm{ord}_p(x)\ge n} q_m(p,x)=1/\mu_* .         \tag{3}
```

A uniform upper bound below one for the short ratio remains open. For a single pair of words an earlier ratio gives two bounds for its limiting maximum in terms of $`\mu_*`$. Using $R$ pairs gives (3) with equality. [One-pair comparison](../2026-12-09/a-single-terminal-collision-ratio-at-each-prime.md) · [Dyadic score and first-drop equivalence](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Published equivalence with exponential growth of ordinary subset sums](https://arxiv.org/pdf/1810.13363#page=3)

## A binomial estimate uniform in the relation lattice

For any lattice $L\subseteq\mathbb Z^j$, including any rank, define

```math
 b_R(z)=4^{-R}\binom{2R}{R+z},\qquad
 \rho_R(L)=\sum_{a\in L}e^{-\|a\|_2^2/R},
```

with the binomial probability set to zero for $|z|>R$. For $j\le n$ and $R=n^2$,

```math
 \sum_{a\in L}\prod_{i=1}^j b_R(a_i)
     =(\pi R)^{-j/2}\rho_R(L)\bigl(1+O(j/R)\bigr).                      \tag{4}
```

All constants in (4) are absolute. For $u=|z|\le R$, the log of $b_R(0)/b_R(z)$ is the sum over $1\le h\le u$ of $`2\,\mathrm{arctanh}((h-1/2)/(R+1/2))`$. Hence $b_R(z)/b_R(0)\le e^{-z^2/(R+1/2)}$. For $u\le R/2$ the same sum is at most $z^2/R+C z^4/R^3$ by the Taylor bound for $\mathrm{arctanh}$ on $[0,1/2]$. Therefore for all integers $z$ and large $R$,

```math
 \frac{b_R(z)}{b_R(0)}\ge e^{-z^2/R}\bigl(1-Cz^4/R^3\bigr)_+ .
```

Poisson summation in the span of $L$ gives $\rho_{R+1/2}(L)/\rho_R(L)\le(1+1/(2R))^{j/2}$ since the dual Gaussian weights decrease as $R$ increases. For the lower bound sample $a$ from the centered discrete Gaussian on $L$. Completing the square gives $\mathbb E e^{t a_i}\le e^{Rt^2/4}$, since a translate of the Gaussian sum is bounded by its centered sum. The component of the translate orthogonal to the span can only decrease it, and the dual Fourier coefficients are positive inside the span. The resulting two-sided Gaussian tail gives $\mathbb E a_i^4\ll R^2$. The product of the lower factors costs at most $C\sum_i\mathbb E a_i^4/R^3=O(j/R)$, using $1-\prod_i(1-u_i)\le\sum_i u_i$ for $0\le u_i\le1$. Using $b_R(0)=(\pi R)^{-1/2}(1+O(1/R))$ proves (4). [Lattice Poisson summation](https://metaphor.ethz.ch/x/2022/fs/401-4118-22L/notes/Theta_series_and_modular_forms.pdf#page=1)

## When the short count forces a unit

If no nonzero polynomial of degree below $m$ with coefficients in $[-R,R]$ vanishes at $x$, then $c_j=b_R(0)^j$ through width $m$, so $q_m=b_R(0)$. Otherwise take a primitive irreducible factor $P$ vanishing at $x$ from one such relation, choosing its sign so the leading coefficient is positive. The content of the relation has absolute value below $p$, and an initial power of $T$ can be removed since $x\ne0$. Every other such nonzero relation has the same marked factor. Indeed any two candidate factors $P,Q$ have degrees below $m$ and measures at most $R\sqrt m$, by multiplicativity and the coefficient two-norm bound. Their resultant is divisible by $p$ and has absolute value at most $2^{m^2}(R\sqrt m)^{2m}<p$. Thus they coincide. A cyclotomic factor would force the order to be at most $2m^2<n$, using $k\le2\varphi(k)^2$. This excludes torsion.

For $j\ge d=\deg P$ let $L_j$ be the lattice of multiples of $P$ of degree below $j$, with covolume $D_j$ in its span and $D_d=1$. By Gauss's lemma the $j-d$ shifts of the primitive $P$ form an integral basis, also when its leading coefficient exceeds one. At $j=m-1,m$ the binomial sums for the congruence lattice and $L_j$ agree exactly, because their terms vanish outside the coefficient cube just examined. Thus (4) applies to $L_j$ directly.

Write $\delta_j=D_j/D_{j-1}$ for $j>d$. Slice $L_j$ by the integer coefficient $t$ of its last basis column. The slice has orthogonal distance $|t|\delta_j$ to the span of the preceding shifts. In that span the translated Gaussian sum is at most the centered sum. Hence

```math
 \frac{\rho_R(L_j)}{\rho_R(L_{j-1})}
           \le\sum_{t\in\mathbb Z}e^{-t^2\delta_j^2/R}
           \le 1+\sqrt{\pi R}/\delta_j.
```

Each $\delta_j$ is the minimum of $`\|PV\|_2`$ over real monic $V$ of degree $j-d-1$, so $\delta_j\ge M(P)$ by Jensen and Parseval. Since $M(P)\ge1$, (4) gives $q_m\le 1/M(P)+O(R^{-1/2}+m/R)$. If $q_m>1/2+\eta$, this implies $M(P)\le(1/2+\eta/2)^{-1}<2$ eventually. The leading and constant coefficients are nonzero integers bounded in absolute value by $M(P)$, so $P$ is monic with constant term $\pm1$.

Every polynomial of width $n$ and coefficient bound $R$ reducing to zero at $x$ is now divisible by $P$. Otherwise its nonzero value at a root $\alpha$ has absolute norm divisible by $p$ and bounded by $(nR)^d M(P)^{n-1}<p$. Here $d<m$, the fixed margin below two pays for $d\ln(nR)=o(n)$, and $\ln p>(n-1)\ln2$. In particular, all the original binary partitions agree exactly, and we can evaluate $c_{n-1},c_n$ on $L_{n-1},L_n$ as well.

## From the full-width ratio to the support of a single word

For the recovered unit polynomial, $`\|P\|_1\le 2^d M(P)<2^{m+1}`$. For its shift matrix $B$ the convolution inequality gives $`\|B\|_{\mathrm{op}}\le\|P\|_1`$. On the intrinsic dual of $L_j$ the map $y\mapsto B^{\mathsf T}y$ is a bijection onto $\mathbb Z^{j-d}$. Thus Poisson summation gives, uniformly for $d\le j\le n$,

```math
 \rho_R(L_j)=\frac{(\pi R)^{(j-d)/2}}{D_j}(1+O(n^{-10})).
```

Indeed the relative dual error is bounded by $`(\sum_{v\in\mathbb Z}e^{-\pi^2 R v^2/\|P\|_1^2})^{j-d}-1`$. Applying (4) gives $q_j=\delta_j^{-1}(1+O(j/R+n^{-10}))$ for $j=m,n$. The native determinant estimates give

```math
 \ln M(P)\le\ln\delta_j\le\ln M(P)+
        \frac{(d-1)\ln M(P)+(d/2)\ln j}{j-d}.                           \tag{5}
```

The Gram–Schmidt lengths decrease because multiplying a minimizing monic cofactor by $T$ preserves its norm. Their product is $D_j$, and complementary minors followed by the Vandermonde and Hadamard inequalities give $D_j\le j^{d/2}M(P)^{j-1}$, since the integral discriminant has magnitude at least one. This proves (5). At $j=n$ it gives (2). [Complementary-minor and finite-width proof](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Put $H=\ln M(P)$. For every width the native binary support has log cardinality per site at least

```math
 I(H)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)],\qquad v=\sqrt{1-e^{-2H}}.
```

This follows from the largest binary fiber bound at an integral unit polynomial. Since the derivative in $v$ is $\mathrm{arctanh}(v)\ge v$, the lower bound is at least $(1-e^{-2H})/2$. As a function of $H$ it has derivative $(1-v^2)\mathrm{arctanh}(v)/v\le1$. The latter inequality follows by integrating $1/(1-t^2)$ on $[0,v]$. [All-width native binary fiber bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For the upper bound put $T_i=\sum_{a<n}|\alpha_i|^a$ for each embedding. The native endpoints lie in real or complex boxes of these radii. Divide coordinate $i$ by $T_i$. The normalized sup-distance of different endpoints is at least $(\prod_i T_i)^{-1/d}$ since their nonzero integral difference norm is at least one. A grid of mesh $(\prod_i T_i)^{-1/d}/3$ in real and imaginary coordinates therefore gives at most $C^d\prod_i T_i$ points, counting complex pairs twice in the product. Hence $\ln Y_n\le(n-1)H+d\ln(Cn)$. The exact partition transfer and (2) prove (1). The arguments of $I$ are nonnegative since adding an independent batch of digits contracts the squared two-norm of the endpoint distribution, giving $q_j\le1$.

## The sharp short-width threshold

The estimate $q_m\le M(P)^{-1}+O(R^{-1/2}+m/R)$ already proves the upper bound in (3) whenever $q_m>3/5$, because then $P$ is the polynomial of a nontorsion unit. Values at most $3/5$ are below $`1/\mu_*`$ since $`\mu_*\le\tau`$. Conversely fix any nontorsion unit of measure $u<2$. Its polynomial itself fits the short coefficient cube for all sufficiently large $p$. At primes splitting completely in its splitting field it has a root $x$ of order at least $n$ eventually. An order $i<n$ would imply $p\le|N(\alpha^i-1)|\le2^d u^i<p$. All relations in the short cube share this polynomial at $x$ by the resultant argument. Its fixed degree and fixed measure give $q_m\to 1/u$ by (4), dual Poisson summation and (5). The split primes have positive density and still occur on every density-one set. Taking $u$ down to $`\mu_*`$ gives (3). [Chebotarev's theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

For the exact strict test only $q_m>3/5$ needs consideration. The square of $\delta_m$ is a ratio of positive integers, the adjacent Gram determinants. The bounds on $D_m,D_{m-1}$ bound its numerator and denominator by $\exp(O(m\ln(2m)))$. The fixed number $\tau^2$ is algebraic irrational since it has a conjugate on the unit circle. Clearing the denominators in its minimal polynomial gives

```math
               |\delta_m^{-1}-\tau^{-1}|
                      \ge \exp(-O_\tau(m\ln(2m))).
```

This exceeds the uniform error $O(m/R+n^{-10})$ in the short ratio. Consequently $q_m<\tau^{-1}$ whenever $\delta_m>\tau$ and $q_m>\tau^{-1}$ whenever $\delta_m<\tau$. If the benchmark holds, $\delta_m\ge M(P)\ge\tau$ and irrationality makes the comparison strict. A fixed unit of smaller measure violates the test by a fixed margin on its split primes. This establishes the stated sharp equivalence.

For (3) alone the number of copies can grow arbitrarily slowly. For example take any integer $R=R(p)\to\infty$ with $R\le n^2$, and use $m=\lfloor\sqrt R\rfloor$ capped above by $\lfloor\sqrt{\ln n}\rfloor$. Then $m\to\infty$ and $m/R\to0$. The short-width proof of (4) with this relative error still applies. The resultant bound and the one-sided slice estimate again give the upper half of (3). For the converse only fixed polynomials need smoothing, for which $m e^{-c_P R}\to0$. The same formula for the limiting maximum follows. Exact finite comparisons with $\tau^{-1}$ and the full-width estimate (1) use the stated choices of parameters or the smaller choice in the companion note. [Full-width result with fewer copies](how-many-binary-words-suffice-for-the-full-width-collision-ratio.md)

## A shorter reading for every multiplier with a bounded-digit relation

Keep $R=n^2$ and $m=\lfloor\sqrt{\ln n}\rfloor$, put $w=m^2+2$ and $\beta_R=4^{-R}\binom{2R}{R}$. On a single density-one set of primes, at every multiplier of order at least $n$ with $q_m>\beta_R$, the two short readings alone give

```math
 I(-\ln q_w)-O\!\left(\frac{\ln(2m)}m\right)
 \ \le\ \frac{\ln Y_n}{n}
 \ \le\ \min\{\ln2,-\ln q_w\}
                       +O\!\left(\frac{\ln(2m)}m\right).                 \tag{6}
```

Here $q_m>\beta_R$ is exactly the presence of a nonzero bounded-digit difference of width $m$ with coefficient bound $R$. Group the exact binomial sum by its last coefficient. Its zero slice gives $\beta_R c_{m-1}$. Any shorter relation can be shifted to make its last coefficient nonzero, and contributes strictly positive probability. Thus the count detects even one such relation. In particular on these primes $q_w\to0$ forces $Y_n=p^{1-o(1)}$, and any fixed upper bound $q_w\le\gamma<1$ gives a positive exponent $I(-\ln\gamma)-o(1)$.

To prove (6), the previously selected factor $P$ remains the only marked irreducible factor among all nonzero bounded-digit relations of width $w$. The resultant bound for factors of the two widths has log at most $mw\ln2+w\ln(R\sqrt m)+m\ln(R\sqrt w)=o(\ln p)$. Therefore the one-sided slice bound at $w$ gives $q_w\le1/M(P)+O(1/\sqrt R+w/R)$, without restrictions on the leading coefficient or the measure.

Let $V$ be the number of distinct native binary endpoints of this $P$ at width $n$. Uniformly at the stated marks on a density-one set of primes,

```math
                  0\le\ln V-\ln Y_n\ll(\ln n)^{3/2}.                     \tag{7}
```

In a dyad $X<p\le2X$ there are at most two choices of $n$. The number of candidate primitive factors of the coefficient cube is at most $m(2R+1)^m$ for each choice. Select one ordinary binary representative for each distinct native endpoint of a fixed factor at that width. Any two different representatives produce a difference $F$ with nonzero integral resultant of log absolute value at most $d\ln n+(n-1)\ln M(P)$. This remains valid for nonmonic $P$ by the leading-coefficient factor in the resultant. It has $O(\ln(2n))$ possible prime divisors in the dyad because $M(P)\le R\sqrt m$. There are at most $d$ marked roots at each prime. Consequently, summing over the lists, primes and marked roots, the sum of the probabilities that two independent uniform representatives are different and coalesce is at most $\exp((2+o(1))(\ln n)^{3/2})$. For threshold $A/X$, $A=\exp(8(\ln\lceil\log_2(2X)\rceil)^{3/2})$, Markov's inequality discards at most $X\exp((2+o(1))(\ln n)^{3/2})/A$ primes. This is a vanishing fraction by the prime number theorem, even after multiplying the fraction by any fixed power of $\ln X$. At all other marks Cauchy–Schwarz gives $Y_n\ge(1/V+A/X)^{-1}$. Now $Y_n\le V\le2^n\le4X$, which proves (7). [Binary representative sieve for a signed prefix](transferring-the-gaussian-next-phase-to-ordinary-binary-growth.md#a-simultaneous-sieve-on-distinct-native-endpoints)

If $P$ is nonmonic or its constant term is not a unit, no nonzero signed binary difference can be divisible by $P$, as is seen at the first and last nonzero coefficient of the difference. In this case $V=2^n$ and $M(P)\ge2$, so $-\ln q_w\ge\ln2-O(1/\sqrt R+w/R)$. This proves (6) for those factors. For a unit with $H=\ln M(P)>\ln m$, the slice bound again puts $-\ln q_w$ above $\ln2$. The native lower bound is $I(H)\ge\ln2-O(\ln(2m)/m^2)$, since $1-\sqrt{1-e^{-2H}}\le e^{-2H}$ and the entropy of a bit of probability $u$ is $O(u\ln(1/u))$ for small $u$. This proves (6) here also. In the remaining unit case $H\le\ln m$ and $`\|P\|_1\le2^m m`$. Dual Poisson summation and (4) apply throughout the short widths. At $j=w$, (5) gives $|H+\ln q_w|\ll\ln(2m)/m$. The native upper and lower support bounds and (7) now give (6), using the Lipschitz bound for $I$.

**A gcd criterion for the full binary exponent.** Still assume $q_m>\beta_R$. Let $L=\lceil 2^m R\sqrt m\rceil$. Over all integer vectors $(a_0,\ldots,a_{m-1})\in[-L,L]^m$ with $\sum_i a_i x^i=0$ in $\mathbb F_p$, take the two nonnegative gcds of the first coordinates and of the last coordinates. If either gcd exceeds one, then on the same density-one set of primes,

```math
                        Y_n\ge p\,\exp(-O((\ln n)^{3/2})).
```

Indeed enlarging the coefficient cap from $R$ to $L$ preserves the unique marked factor by the same resultant bound. The polynomial $P$ fits in this larger cube because $`\|P\|_\infty\le2^d M(P)\le L`$. Every relation is an integral multiple of $P$, and the polynomials $P,T^{m-1-d}P$ attain its constant and leading coefficients at the two ends. The gcds therefore equal $|P(0)|$ and the positive leading coefficient, respectively. If either exceeds one the native endpoints are all distinct, giving $V=2^n\ge p$ in (7). This counts ordinary binary sums using only divisibility of the end coordinates of short prime-field relations.

Within the same finite cube, reversal gives a second class with a positive exponent. If the relation set is not closed under $(a_0,\ldots,a_{m-1})\mapsto(a_{m-1},\ldots,a_0)$ and both end gcds are one, then

```math
                \ln Y_n/n \ \ge\ I(\ln\theta_0)-O((\ln n)^{3/2}/n),
```

where $\theta_0=1.324717\ldots$ is the real root of $T^3-T-1$. Indeed the unit polynomial $P$ is reciprocal up to sign exactly when the finite set is closed under reversal. One direction follows by reversing arbitrary multiples. For the other, reverse the padded coefficient vector of $P$ itself. Closure would force $P$ to divide its reciprocal because $P(0)\ne0$. Failure of closure therefore gives a nonreciprocal unit, to which Smyth's bound $M(P)\ge\theta_0$ applies. Use the native binary lower bound and (7). Thus, among marks with $q_m>\beta_R$ on the density-one set, a sequence with vanishing ordinary growth must eventually have both end gcds one and reversal preserving every relation in this cube. [Smyth's bound as stated in Voutier](https://arxiv.org/pdf/1211.3110#page=2)
