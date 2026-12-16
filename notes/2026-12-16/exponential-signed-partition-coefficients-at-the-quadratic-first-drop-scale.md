# Exponential signed partition coefficients at the quadratic first-drop scale

Let $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$, where $P$ runs over minimal polynomials of nontorsion algebraic units and $P^{[m]}$ raises its roots to the $m$th power with multiplicity. For the actual benchmark parity selector put

~~~math
 S=\{m\ge1:(G_{64m^6}/1024)\bmod 2=1\},\qquad
 F(q)=\prod_{j\ge0}\prod_{m\in S}(1-q^{31^jm})=\sum_{n\ge0}u_n q^n .
~~~

In the benchmark case $S$ consists of all positive nonmultiples of $31$. The product is Euler's product and $u_n\in\{0,1,-1\}$ by the pentagonal theorem. After a first omission $M$ among the eligible indices, $S$ contains all eligible $m<M$ and lies below $(17/6)^{1/6}M<6M/5$. The parts $31^jm$ are distinct in both cases. [Score selector and transition bound](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Euler's pentagonal theorem](https://dlmf.nist.gov/27.14.E4)

**Theorem.** There is an absolute $M_0$ such that after any first omission $M\ge M_0$ there are indices $n_+,n_-$ satisfying

~~~math
 \frac{M^2}{40000}\le n_+,n_-\le256M^2,\qquad
             u_{n_+}\ge e^{M/25},\qquad u_{n_-}\le-e^{M/25}.           \tag{1}
~~~

The proof is uniform over every choice of the bits between $M$ and $6M/5$ consistent with this cutoff. In particular the index is bounded in terms of the first omission alone. Earlier root-of-unity estimates give growth along subsequences for each fixed finite selector. Here a complex ray approaching the real cusp forces exponential size in $M$ already at quadratic indices, for both signs. The related finite unrestricted product $\prod_{m\le M}(1-q^m)$ has classical coefficient-growth asymptotics. The present product omits multiples of $31$ from its first layer, permits holes in the transition interval, and includes infinitely many higher layers. [Earlier signed counts and cusp estimates](signed-partition-cancellation-at-odd-primes-for-the-first-drop.md#growth-forced-by-a-finite-set-of-parts) · [Sudler, *An estimate for a restricted partition function*](https://doi.org/10.1093/qmath/15.1.1) · [Wright, *A closer estimate for a restricted partition function*](https://doi.org/10.1093/qmath/15.1.283)

## A lower bound on one complex ray

Take $u=1/4$, $v=4\pi/3$ and $q_M=\exp((-u+iv)/M)$. Write $\delta=30/31$. At the mandatory parts $m<M$ the contribution to $M^{-1}\log|F(q_M)|$ at each fixed layer $j$ tends to

~~~math
 \delta I_j,\qquad
 I_j=\frac1{31^j}\int_0^{31^j}\log|1-e^{(-u+iv)s}|\,ds .
~~~

These are Riemann sums with all multiples of $31$ omitted. The integrable logarithmic singularity at zero is controlled by the decreasing majorant $-\log(1-e^{-u s})$; on any fixed small initial interval its Riemann sum at right endpoints is bounded by its integral. The same majorant justifies passing to the sum over all layers: the normalized absolute sum at layer $j$, even with every positive $m$ included, is at most

~~~math
 \frac1M\sum_{k\ge1}\frac1{k(e^{u31^jk/M}-1)}
                     \le\frac{\zeta(2)}{u31^j}.
~~~

For the initial layer, $|1-re^{i\theta}|^2=(1-r)^2+r|1-e^{i\theta}|^2$ gives

~~~math
 I_0\ge \frac32\int_0^{2/3}\log(2\sin\pi s)\,ds-\frac1{16}
       \ge \frac{\log3}{8}-\frac1{16}.
~~~

Indeed the integral from zero to $1/2$ is zero by the classical log-sine integral, and $2\sin\pi s\ge\sqrt3$ from $1/2$ to $2/3$. For completeness, if $J=\int_0^{\pi/2}\log\sin t\,dt$, the substitutions $t\mapsto\pi/2-t$ and then $2t\mapsto t$ in $2J=\int_0^{\pi/2}\log(\sin t\cos t)\,dt$ give $J=-(\pi/2)\log2$.

For $j\ge1$ the integral through infinity equals $-\zeta(2)u/(u^2+v^2)>-1/32$, by integrating the absolutely integrable series for the logarithm term by term. Beyond $31^j$ its absolute tail is at most $8e^{-31^j/4}<1/16$, using $e^{31/4}>128$. Thus $\sum_{j\ge1}I_j\ge-1/320$ since $\sum_{j\ge1}31^{-j}=1/30$.

It remains to bound the optional bits. For $1\le s=m/M\le6/5$, the cosine of $vs$ is at most $\cos(2\pi/5)=(\sqrt5-1)/4<1/3$. Also $e^{-us}\ge e^{-3/10}>2/3$. Therefore $|1-e^{(-u+iv)s}|\ge1$ and the initial layer costs nothing at these indices. At all subsequent layers their total decrease per optional index is at most $2\sum_{j\ge1}e^{-31^j/4}<2/127$, by $31^j\ge31j$ and $e^{31/4}>128$. There are at most $M/5+1$ such indices. Altogether, uniformly in the optional set,

~~~math
 \liminf_{M\to\infty}\frac1M\log|F(q_M)|
  \ge \frac{30}{31}\left(\frac{\log3}{8}-\frac1{16}-\frac1{320}\right)
                      -\frac{2}{635}>\frac1{20}.                       \tag{2}
~~~

The limit inferior ranges over all selectors satisfying the prefix and cutoff conditions, so (2) gives an absolute $M_0$.

## Extracting both signs at finite indices

For every product over distinct positive integer parts, $|u_n|\le e^{2\sqrt n}$ for $n\ge1$. Indeed the absolute coefficients are bounded by the distinct-part partition counts and $\prod_{a\ge1}(1+e^{-ta})\le\exp((e^t-1)^{-1})\le e^{1/t}$. Take $t=n^{-1/2}$. At $\rho=e^{-1/(4M)}$, each factor of $F(\rho)$ lies in $(0,1)$ and $0<F(\rho)\le1$. The two weighted masses $\sum_n(\pm u_n)_+\rho^n$ thus differ by at most one, while their sum is at least $|F(q_M)|$. Both are at least $(e^{M/20}-1)/2$ for large $M$.

The indices below $M^2/40000$ contribute at most $(1+M^2)e^{M/100}$. At $n\ge256M^2$ one has $2\sqrt n\le n/(8M)$, so that tail contributes at most $(1+8M)e^{-32M}$ by the geometric sum. Fewer than $1+256M^2$ indices remain. Applying these estimates to each of the two masses gives (1) for sufficiently large $M$.

## One regularized integral at the ordinary threshold

Let $E$ be any set of positive integers containing every $a<M$ and omitting every odd $a\ge2M$. Set $F_E(q)=\prod_{a\in E}(1-q^a)=\sum c_nq^n$. We give a single angular average, at one fixed radius for each $M$, which distinguishes every such product from Euler's full product. The lower bound also gives a coefficient criterion for a positive gap at the original, unsampled scores.

Put $u=1/60$, $s=3/4$, $w=1/4$, and $\phi(y)=(w-|y|)_+/w^2$. Its Fourier transform is $\widehat\phi(v)=(\sin(wv/2)/(wv/2))^2$, with value one at zero. Define

~~~math
 V(v)=9(1-\cos(sv))-(1-\cos(3sv)),\qquad
 D_M(E)=\frac1{2\pi M}\int_{\mathbb R}\widehat\phi(v)V(v)
                \log|F_E(e^{(-u+iv)/M})|\,dv .
~~~

Since $|\sin(3t)|\le3|\sin t|$, the weight is nonnegative. It has integral $32$ in the normalization $dv/(2\pi)$, by Fourier inversion and the identities $\phi(0)=4$, $\phi(s)=\phi(3s)=0$.

**Theorem.** Uniformly in all such sets $E$, $\liminf_{M\to\infty}D_M(E)>1/8$. For Euler's full product, $D_M(\mathbb N)$ tends to a strictly negative constant. For each $M\ge10^8$ in the first case, indices $j_+,j_-$ satisfy

~~~math
 (M/1000)^2\le j_+,j_-\le (240M)^2,\qquad
               c_{j_+}\ge e^{M/260},\qquad c_{j_-}\le -e^{M/260}.       \tag{3}
~~~

To prove this, expand the logarithm using the positive measure on $[0,\infty)$

~~~math
 \mu_{E,M}=\frac1M\sum_{a\in E}\sum_{k\ge1}\frac1k\delta_{ka/M}.
~~~

The normalized log modulus in the integral is $-\int e^{-uy}\cos(vy)\,d\mu_{E,M}(y)$. The absolute sum is uniformly bounded by $\zeta(2)/u$ using the geometric series. For $t\ge0$ define

~~~math
 B_{E,M}(t)=\int_0^\infty e^{-uy}\big(\phi(y-t)+\phi(y+t)\big)\,d\mu_{E,M}(y).
~~~

Fourier inversion term by term gives

~~~math
 D_M(E)=-\tfrac12\big(8B_{E,M}(0)-9B_{E,M}(s)+B_{E,M}(3s)\big).
~~~

For each compactly supported continuous $f$ on $[0,\infty)$, integration against $\mu_{\mathbb N,M}$ tends to $\zeta(2)\int_0^\infty f(y)\,dy$. Indeed at fixed $k$ this follows by a Riemann sum. If $f$ is supported in $[0,R]$, the $k$th term is bounded by $R\|f\|_\infty/k^2$, so the limit passes through the sum. Write $Z=\zeta(2)$. Three estimates now hold uniformly:

- At zero, $B_{E,M}(0)\le Z+o(1)$ by domination by the full measure and $\int_0^\infty 2\phi(y)\,dy=1$.
- At $s$, $B_{E,M}(s)\ge Ze^{-u}+o(1)$. The kernel has support $[1/2,1]$ on the positive axis and vanishes at its endpoints. Every term $ka/M<1$ comes from a mandatory part $a<M$, so the full measure applies there.
- At $3s$, $B_{E,M}(3s)\le (Z-1/2)+o(1)$. On $[2,5/2]$ every odd $a\ge2M$ is missing from the $k=1$ layer. Those removed atoms alone have limiting density $1/2$ by a Riemann sum on the odd integers. Domination by the full measure less these atoms and $e^{-uy}\le1$ give the bound.

Thus $\liminf D_M(E)\ge(1/2-9Z(1-e^{-u}))/2>1/8$, since $Z=\pi^2/6<5/3$ and $1-e^{-u}<1/60$. At the full product the normalized log modulus tends for each $v$ to $-Zu/(u^2+v^2)$, by the full-measure limit after exponentially small tail truncation. Indeed the tail beyond $R$ is bounded by $2Ze^{-uR/2}/u$. Dominated convergence in $v$ and positivity of the weight away from its isolated zeros give the strictly negative limit.

The positive moment forces some $v$ with $\log|F_E(e^{(-u+iv)/M})|>M/256$, since the weight has total mass $32$. At $\rho=e^{-u/M}$ the two signed masses again differ by at most one, and hence each exceeds $(e^{M/256}-1)/2$. Coefficients below $(M/1000)^2$ contribute at most $(1+M^2)e^{M/500}$. Above $(240M)^2$, use $2\sqrt n\le un/(2M)$ to bound the tail by $(1+120M)e^{-480M}$. Dividing the remaining mass by $1+(240M)^2$ proves (3).

The cutoff $10^8$ follows from a direct error estimate. For each kernel $f(y)=\phi(y-t)+\phi(y+t)$ on $y\ge0$, with or without the factor $e^{-uy}$, the integral is at most one and its total variation is at most eight. At $t=0$ it decreases from eight to zero. At the two other centers each rising side stays increasing after the exponential multiplier, and the peak is at most four. For $k\le3M$ the rectangle rule with mesh $k/M$ has error at most $8k/M$. Multiplying by $1/k^2$ and summing gives the discrepancy from $Z\int f$ at most

~~~math
 R_M=\frac{8(1+\log(3M))+1}{M}.
~~~

Here the terms $k>3M$ have empty support in the discrete sum and contribute at most $1/(3M)$ to the integral comparison. In the omitted odd layer, the midpoint rule with mesh $2/M$ gives error at most $8/M$ after dividing by two. Thus the angular average exceeds $(1/2-9Zu)/2-9R_M-4/M$. Use $Z<33/20$ to bound the first term below by $101/800$. For $M\ge10^8$, monotonicity of $(1+\log(3M))/M$ and $\log(3\cdot10^8)<20$ give $9R_M+4/M<1/800$. This proves $D_M(E)>1/8$ throughout the stated range. For coefficient extraction, each of $1+M^2$, $1+120M$, and $1+(240M)^2$ is at most $e^{M/100000}$ on this range, by checking the left endpoint and logarithmic derivatives. Since $1/256-1/260>1/20000$, the previous division yields (3) throughout the same range.

## Consequence for a positive measure gap

Write $h=\inf_P\log M(P)$, where $M(P)$ is Mahler measure and the sources $P$ are as above. For $\lambda>0$ let $S_\lambda$ consist of the positive odd integers $m$ with $G_m\ge e^{\lambda m}$, and take $E_\lambda=\{2^jm:j\ge0,\ m\in S_\lambda\}$. Put $c_n(\lambda)=[q^n]F_{E_\lambda}$. If $h\ge\lambda$, then $E_\lambda=\mathbb N$ and all coefficients lie in $\{0,1,-1\}$. If $h<\lambda$, at sufficiently large indices a fixed source has score below $e^{\lambda m}$. Let $M$ be the first odd omission. The witnessing source of degree $d$ satisfies $2^d M(P)^M<e^{\lambda M}$. At $a\ge2M$ its score is at most $4^d M(P)^a<e^{\lambda a}$. This proves both hypotheses of the integral theorem. [Ordinary score comparisons](a-cubic-modular-equation-at-any-fixed-growth-threshold.md)

For either fixed sign define $U_\lambda^\pm=\sup_{n\ge1}n^{-1/2}\log\max(1,\pm c_n(\lambda))$. Then

~~~math
 h>0\quad\Longleftrightarrow\quad
       \liminf_{\lambda\downarrow0}U_\lambda^\pm<\frac1{62400}.         \tag{4}
~~~

For $h>0$ the statistic is eventually zero. For $h=0$ the first omission exists for each $\lambda>0$ and tends to infinity as $\lambda\downarrow0$ since $G_m\ge2$ at every index. Inequality (3) gives $U_\lambda^\pm\ge1/(260\cdot240)$ for all sufficiently small $\lambda$. Obtaining the upper bound in (4) from the minimizing polynomials is the open arithmetic step.

There is also a pointwise version of (4) over an explicit interval. For $0<\lambda\le\log(1001/1000)$ the ordinary scores satisfy $G_m\ge e^{\lambda m}$ for every $m\le10^{12}$. Any first omission is therefore beyond the effective $10^8$ cutoff. For each such $\lambda$ and either sign, $h\ge\lambda$ is equivalent to $U_\lambda^\pm<1/62400$. This applies in particular at the single rational threshold $e^\lambda=1001/1000$. [Unconditional ordinary threshold prefix](an-explicit-trillion-coefficient-prefix-at-an-ordinary-score-threshold.md)
