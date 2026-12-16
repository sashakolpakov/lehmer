# Simultaneous returns of the unrestricted score coefficients

For a nontorsion algebraic unit with monic minimal polynomial $P$, put $H_P=\log M(P)$, $d=\deg P$ and let $P^{[m]}$ raise each root to the $m$th power with multiplicities. Set $G_m=\min_P 2^d\|P^{[m]}\|_1$, $A(m)=m^{-1}\log G_m$, $a_j=A(2^j)$ and $h=\inf_P H_P$. Logarithms without a subscript are natural.

**There are infinitely many dyadic scales $T=2^j$ at which the following inequalities hold simultaneously for every positive integer $m$:**
~~~math
 A(m)\ge a_j\left(\frac{j}{k}\right)^3,\qquad
 k=\max\{j,\lceil\log_2(2m)\rceil\}.                                  \tag{1}
~~~
In particular all the odd Lambert coefficients through $2T$, including both [prescribed Fourier coefficients](two-fourier-coefficients-of-the-score-at-each-dyadic-scale.md), equal the Eisenstein coefficients at the positive threshold $a_j(j/(j+2))^3$. This conclusion concerns the actual unrestricted minimum. At these same scales and for every real $c\ge1$, all coefficients through $T^c$ agree at threshold $a_j(j/\lceil cj+1\rceil)^3$. The threshold can be replaced by its minimum with any fixed positive cap. The loss for the prescribed pair is at most $6/j$ relative to the exponent. A fixed positive lower bound on $a_j$ remains open.

## The record indices

The elementary score bounds are
~~~math
       H_P+d\log2/m\le m^{-1}\log(2^d\|P^{[m]}\|_1)
                           \le H_P+2d\log2/m .
~~~
In particular $A(M)\le A(m)$ whenever $M\ge2m$, by testing the winner at $m$. Thus $a_j$ decreases to $h$. Winning degrees satisfy $d=O(2^j)$ and winning measures remain bounded, by testing any fixed source. Voutier's estimate and bounded-degree finiteness give
~~~math
                  a_j\gg (\log j/j)^3 \qquad (j\ge3).
~~~
Indeed for degrees above $e^e$, $(\log\log d)/\log d$ decreases, and one may insert the upper bound on $d$. [Voutier, effective height bound](https://arxiv.org/abs/1211.3110)

Consequently $j^3a_j\to\infty$. The minimum of that sequence on every infinite tail is attained. Infinitely many indices $j$ therefore satisfy $k^3a_k\ge j^3a_j$ simultaneously for every $k\ge j$. As $2^k\ge2m$ in (1), $A(m)\ge a_k$ and (1) follows. For the level-two Lambert selector all eligible divisors of a coefficient index also lie within the tested prefix, so the claimed equality is exact. If desired one can strengthen $j^3$ throughout this tail-minimum proof to $j^3\log\log j/(\log j)^3$ for large $j$.

There is also a count on all dyadics. For $J\ge4$ and $0<\eta\le1$, the number of $j\le J$ with even one failed coefficient through $2^{j+1}$ at threshold $e^{-\eta}a_j$ is
~~~math
             \le \frac{6\log J-6\log\log J+O(1)}{\eta}.               \tag{2}
~~~
Any such $j$ has $\log(a_j/a_{j+2})>\eta$. Summing over all $j$ telescopes with overlap two and the height lower bound gives (2). Thus the relaxed threshold yields actual full-prefix agreement on a proportion tending to one at every fixed relative allowance.

## The cumulative loss in the two specified scores

Let $r_j$ be the first integer $\ge15\cdot2^j/8$ congruent to five modulo six and define from just the three raw scores
~~~math
 B_j=\max\left(0,\log\frac{a_j}{\min(A(r_j),A(r_j+2))}\right).
~~~
Then
~~~math
                    h>0\quad\Longleftrightarrow\quad
                       \sum_{j\ge1}B_j<\infty .                        \tag{3}
~~~
The upper comparison $B_j\le\log(a_j/a_{j+2})$ holds for all sufficiently large $j$ since $r_j+2\le2^{j+1}$. It proves convergence if $h>0$. To prove divergence if $h=0$, let $d_j$ be the degree of a winner at $T=2^j$. The two-power angular estimate gives an absolute $c>0$ and $r\in\{r_j,r_j+2\}$ with $\log G_r\le r a_j-cd_j$ for every sufficiently large $j$. Therefore $B_j\gg d_j/(T a_j)$ by $-\log(1-v)\ge v$. Testing that same winner at $T/2$ gives
~~~math
            a_{j-1}\le H_P+4d_j\log2/T,\qquad
            a_j\ge H_P+d_j\log2/T .
~~~
Hence $\log(a_{j-1}/a_j)\le3d_j\log2/(T a_j)\ll B_j$. Summing proves divergence. More precisely, in the gapless case the partial sum of $B_j$ through $J$ is bounded below by $c'\log(1/a_J)-O(1)$ and above by $\log(1/(a_{J+1}a_{J+2}))+O(1)$. In all cases the upper bound is $6\log J-6\log\log J+O(1)$. [The angular score loss for the actual winner](two-fourier-coefficients-of-the-score-at-each-dyadic-scale.md#the-angular-loss-between-two-powers)

## Ordinary binary sums at every winning source in an interval

At each record index of (1), take any integer $2T\le m\le4T$ and any minimizing $P$ at $m$, with root $\alpha$. Then, uniformly in both choices,
~~~math
        a_j(1-60/j)\le H_P\le a_j,\qquad
                    \frac{d\log2}{m}\le\frac{24 a_j}{j}.               \tag{4}
~~~
Indeed $A(m)\le a_j$. Testing $P$ at $16T$ gives $a_{j+4}\le H_P+d\log2/(2m)$, whereas $A(m)\ge H_P+d\log2/m$. Their difference is at most $a_j-a_{j+4}\le12a_j/j$ by (1) or the defining record inequality. The other elementary side $H_P\ge A(m)-2d\log2/m$ and $A(m)\ge a_{j+4}$ give the first bound of (4).

Write $S_n(y)=\{\sum_{i<n}\epsilon_i y^i:\epsilon_i\in\{0,1\}\}$. For every prime $p$ at which $P$ has a scalar root $x$, put $n=\lceil\log_2p\rceil$. In the gapless case, uniformly over the winning sources and these primes, one has at the winning width itself, when $n=m$,
~~~math
 (1-o(1))a_j\le \frac{\log|S_n(x)|}{n}\le(25+o(1))a_j.                \tag{5}
~~~
More generally, for **any** prescribed function $L_j\to\infty$, at every such reduction with $n\ge L_jm$ the two bounds coincide to first order in the gapless case,
~~~math
                       \frac{\log |S_n(x)|}{n}=(1+o(1))a_j.           \tag{6}
~~~
The estimates also hold for the native sums at $\alpha$ at the same widths. The prime statement in (6) has infinitely many realizations for each source, since its splitting field has infinitely many completely split primes. The range $n=m$ in (5) requires the indicated root at a prime of that width.

For the proof, the finite-width native collision inequality gives $\log|S_n(\alpha)|/n\ge(1-e^{-2H_P})/2$. This is $(1-o(1))a_j$ by (4) when $a_j\to0$. The usual embedding box gives $\log|S_n(\alpha)|\le nH_P+d\log(Cn)$ with absolute $C$: boxes of side $1/4$ in real and complex Minkowski coordinates contain at most one algebraic integer by the norm, and each conjugate sum is bounded by $n\max(1,|\alpha_i|)^{n-1}$. At $n=m$ the second term divided by $n$ is at most $(24+o(1))a_j$ by (4). At $n\ge L_jm$ it is $o(a_j)$, since $\log(Cn)/n$ decreases and $\log(CL_jm)/(jL_j)\to0$. [Finite-width native collision inequality](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

A nonzero difference of native words has norm at most $n^d e^{(n-1)H_P}$ in absolute value. In both ranges this is strictly below $p$ for all large record indices in the gapless case, by the preceding bounds and $\log p/n\to\log2$. Every distinction survives at the actual scalar reduction and (5)–(6) follow. These prime-cyclic estimates track the observed exponent $a_j$; positivity of its limit would require a bound independent of $j$.

## One common stride with positive growth at the original binary width

There is an infinite subsequence of the records in (1) with the following unconditional conclusion. Read one stride from the dyadic score,
~~~math
                    r_j=\left\lceil\frac{\log(5/3)}{a_j}\right\rceil .
~~~
For **every** winner $P$ at every $2T\le m\le4T$, every scalar reduction $x$ at a prime $p$ of original binary width $n=\lceil\log_2p\rceil\ge m$ satisfies, for all sufficiently large selected $j$,
~~~math
             \operatorname{ord}_p(x^{r_j})>n,\qquad
                     |S_n(x^{r_j})|>p^{3/5}.                           \tag{7}
~~~
Here $r_j=O((j/\log j)^3)$ and the same stride works across the entire winning interval and all the field primes. For each fixed such winner there are infinitely many of these primes, even with $\sqrt p<\operatorname{ord}_p(x^{r_j})\le(p-1)/2$. This supplies an exponential estimate at an explicit powered multiplier. The index $r_j$ can grow, so (7) alone does not give the same exponent at $x$.

We first obtain records with $j(a_j-a_{j+4})\to0$. If $h=0$, (1) supplies this at every record. Suppose $h>0$. Every maximal run $[l,s)$ of nonrecords ends at a record $s$ with $s^3a_s<l^3a_l$ (take the last index of the run and use a tail minimum). Thus $3\log(s/l)\le\log(a_l/a_s)$. The runs are disjoint and $\sum\log(a_l/a_s)\le\log(a_1/h)$. The harmonic sum of the nonrecord indices is finite, since $1/k\le2\log((k+1)/k)$ for $k\ge1$. Also $\sum_j(a_j-a_{j+4})<\infty$ by telescoping. For each fixed $\epsilon>0$ the set $j(a_j-a_{j+4})\ge\epsilon$ therefore has finite harmonic sum. The records outside that set have divergent harmonic sum, so one can select the required subsequence by diagonalization.

At these records the proof of (4) gives $d\log2/(2m)\le a_j-a_{j+4}$, whence $d\log m/m=o(1)$ uniformly over all the winners in the interval. Every winning root $\alpha$ has the same degree after any positive power. Indeed if $\mathbb Q(\alpha^r)$ has index $e\ge2$ inside $\mathbb Q(\alpha)$, the relative norm $\gamma$ of $\alpha$ is nontorsion, has degree at most $d/2$, and has Mahler measure at most that of $\alpha$. The last two assertions follow from $\gamma^r=(\alpha^r)^e$ and the absolute height formula. The score of its minimal polynomial at $m$ would be strictly less than $4^{d/2}e^{mH_P}$: the product bound on coefficient length is strict relative to $2^{\deg\gamma}M(\gamma)^m$ since some conjugate lies off the circle. This contradicts winning. [Power stability of every score winner](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Consequently $\gamma=\alpha^{r_j}$ has logarithmic Mahler measure $r_j H_P$. By (4), uniformly over the winners,
~~~math
 \log(5/3)-o(1)\le r_jH_P
 \le \log(5/3)+a_j \le \log(5/3)+\log(1.1763)+o(1)<\log2.
~~~
The last inequality tests the unrestricted minimum against the degree-ten benchmark. As $\log n/n$ decreases, $d\log n/n=o(1)$ uniformly in $n\ge m$. A nonzero signed difference at $\gamma$ has absolute norm at most $n^d e^{(n-1)r_jH_P}<p$, so all binary equalities at $x^{r_j}$ and at $\gamma$ agree. Similarly $\gamma^k-1$ has absolute norm at most $2^d e^{k r_jH_P}<p$ for $1\le k\le n$, proving the order claim.

For independent fair words the native collision bound is $2^{-n}\vartheta((\log2)M(\gamma)^2)^n$, with $\vartheta(v)=\sum_{t\in\mathbb Z}e^{-v t^2}$. Here $M(\gamma)^2>11/4$ eventually since $(5/3)^2=25/9>11/4$. For $z=2^{-11/4}<3/20$ the theta factor is at most $1+2z/(1-z^3)<21/16<2^{2/5}$ by the gaps between positive squares. Thus the exact reduction has collision probability strictly below $2^{-3n/5}$. Cauchy–Schwarz proves (7). For nonvacuity, at a fixed winner split in a normal field containing its conjugates and the square roots of those of $\gamma$. Its reductions are available throughout a positive-density set of these primes, and the fixed-unit order sieve gives the stated stronger order interval. [Native Gaussian collision inequality](how-prime-stride-failures-determine-the-exponents-of-one-polynomial.md#transfer-at-the-first-two-possible-widths) · [Order at fixed-unit split primes](../2026-12-15/isolation-of-a-slow-full-width-word-under-torsion-twists.md#near-full-neighbours-generating-the-same-subgroup)
