# The Abel sum of spacings at dyadic ranks

Sort the root directions and measure distances by the number of steps in this order. Each term is nonnegative. Small positive log measure forces a large sum even after taking an arbitrary representative of each block of ranks. We prove estimates in both directions and apply them to the series of Gram minima.

## A test with square roots

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit, $d=\deg Q$, $H=\ln M(Q)>0$, $U=H^{-1/3}$. Assume $H$ sufficiently small. Sort the angles in turns with multiplicity as $0\le\theta_0\le\cdots\le\theta_{d-1}<1$. For any integer $Cd/U\le N\le d$ with $C$ a sufficiently large absolute constant, take **any**
~~~math
      t_i=\theta_{\lfloor s_i\rfloor},\qquad
      id/N\le s_i<(i+1)d/N,\qquad 0\le i\lt N.
~~~
Extend by $t_{i+N}=t_i+1$. Put
~~~math
    u_{i,k}=\frac Nk(t_{i+k}-t_i),\qquad
    h_k=1-\frac1N\sum_{i=0}^{N-1}\sqrt{u_{i,k}},\qquad
    F(z)=\sum_{k\ge1}h_k z^k.
~~~
The mean of the $u_{i,k}$ is one, so $h_k$ is half the mean of $(\sqrt{u_{i,k}}-1)^2$ and lies in $[0,1]$.

**Theorem.** With absolute constants,
~~~math
 \boxed{\displaystyle
 F(e^{-1/N})\ \asymp\ \sum_{1\le k\lt N}h_k
     \ \asymp\ \sum_{\substack{k\lt N\\ k=2^j,\ j\ge0}} k h_k
     \ \gg\ \frac{NU}{d}.}                                            \tag{1}
~~~
The lower bound survives omission of every dyadic rank below $c NU/d$ for sufficiently small absolute $c>0$. In the full list one can therefore discard all ranks below $cH^{-1/3}$. Taking just $N=\lceil d H^{1/6}\rceil$ representatives still forces growth of order at least $H^{-1/6}$.

It would suffice to find one admissible thinning with dyadic sum $o(NU/d)$ along any putative sequence with $H\to0$. We do not have this upper bound. The [finite cyclic growth problem](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums) remains open.

## Abel averaging and recovery from dyadic ranks

Here the $t_i$ can be any ordered cyclic list. For $0<\epsilon\le1/2$ set
~~~math
 \Phi(x)=x-1-\ln x,\qquad
 g_k=\frac1N\sum_i\Phi(\epsilon+(1-\epsilon)u_{i,k}).
~~~
Equivalently $g_k$ is minus the log geometric mean of the regularized spacings. For every integer $1\le R<N$,
~~~math
 \sum_{k\ge1}e^{-k/R}g_k
   \asymp\sum_{k=1}^R g_k
   \asymp\sum_{\substack{1\le k\le R\\k=2^j}} k g_k.                  \tag{2}
~~~
The constants are absolute, including as $\epsilon\downarrow0$. In the exponential we can replace $R$ by any value in $[R,2R]$, covering $R=N-1$ with exponential scale $N$.

Write $A_{i,k}$ for the average of the periodic sequence $x_i=\epsilon+(1-\epsilon)N(t_{i+1}-t_i)$ on $[i,i+k)$. Then $g_k$ averages $\Phi(A_{i,k})$. Convexity gives
~~~math
               (a+b)g_{a+b}\le a g_a+b g_b.                           \tag{3}
~~~
In particular $g_{2k}\le g_k$. Averaging over splits with $k/3\le a\le2k/3$ gives $k g_k\ll\sum_{k/3\le a\le2k/3}g_a$ for $k\ge2$. These ranges have bounded overlap at dyadic $k$, proving one inequality and also $R g_R\ll\sum_{k\le R}g_k$. For $k=lR+r$ with $0\le r<R$ and $l\ge1$, we have $g_k\le g_R+g_r$, using $g_0=0$. Summing complete blocks with geometric weights proves the Abel comparison. Its reverse follows by retaining the initial block.

### The Tauberian step for sparse ranks

For the converse dyadic estimate take $M\le n<2M$ with $M$ a power of two. Choose an endpoint $e$ uniformly modulo $N$ and put $t=A_{e-n,n}$. We claim
~~~math
        g_n\ll\sum_{\substack{l\le M\\l=2^j}}
                            (l/M)^{3/2}g_l .                            \tag{4}
~~~
If $t<1/4$, the first $M$ entries have average at most $2t$, and $\Phi(t)\ll\Phi(2t)$. If $t>4$, the first or last $M$ entries have average at least $t/2$ since they cover the block, and $\Phi(t)\ll\Phi(t/2)$. Each case costs $O(g_M)$ in expectation.

On $1/4\le t\le4$ we have $\Phi(t)\ll(t-1)^2$. Let $D_e$ be the largest dyadic $r\le M$ for which the last $r$ entries have average above two, taking zero if there is none. Then
~~~math
         \mathbb E (D_e/M)^2\le
           \Phi(2)^{-1}\sum_{r\le M,\ r=2^j}(r/M)^2g_r .
~~~
When $D_e=M$ this already pays the bounded cost. Otherwise split the $n$ entries from the left into descending binary lengths $l$. The first block has average at most eight. Each smaller block lies within the last $2l$ positions. When $2l>D_e$ its average is at most four. All remaining blocks with $2l\le D_e$ form a suffix of length at most $D_e$, with total mass at most $4D_e$ by testing the last $2D_e$ entries if $D_e>0$.

Thus the suffix contributes $O(D_e/M)$ to $|t-1|$. For the other blocks, with averages $A_l$, use
~~~math
    \left(\sum_l(l/M)|A_l-1|\right)^2
         \le\left(\sum_l(l/M)^{1/2}\right)\sum_l(l/M)^{3/2}|A_l-1|^2
         \ll\sum_l(l/M)^{3/2}\Phi(A_l).
~~~
The last step uses $0<A_l\le8$. The blocks for each length in the binary expansion are fixed shifts of $e$. Dropping restrictions after taking the nonnegative costs proves (4). Summing first over $n$ in each block, then over dyadic $M$, costs $O(l)$ per $g_l$ since $\sum_{M\ge l} M(l/M)^{3/2}\ll l$ over these powers. This proves (2).

For fixed $\epsilon\in(0,1/2]$, $\Phi(\epsilon+(1-\epsilon)u)\asymp_\epsilon(\sqrt u-1)^2$ for $u\ge0$. This follows at one by Taylor expansion, at infinity by linear growth, and elsewhere by continuity. Thus (2) gives the two comparisons in (1).

## Regularizing gaps in rank order

On the circle of length one put $V(t)=-\ln|2\sin\pi t|$ and let
~~~math
 B(\mu,v)=\int (V*v)\,d\mu,\qquad
 \mathcal E(v)=B(v,v)=\sum_{l\ge1}\frac{|\widehat v_l|^2}{l},
 \qquad L_b(\mu)=\sup_{0\le v\le b,\ \int v=d}
                  \left(B(\mu,v)-\tfrac12\mathcal E(v)\right)
~~~
for a positive measure $\mu$ of mass $d$. Take $b/d$ above a sufficiently large absolute constant, $\epsilon=d/b$, and $L=\ln(b/d)$. For $N\ge2$ equal atoms $\mu_N=(d/N)\sum_i\delta_{t_i}$ we claim
~~~math
 \boxed{\displaystyle
 L_b(\mu_N)\asymp
      \frac{d^2}{N}\left(L+\sum_{k=1}^{N-1}g_k\right).}                \tag{5}
~~~
In particular (2) can replace the whole sum in (5) by the dyadic ranks.

For a measure $\sigma$ of mass $d$, let $T_\sigma$ be its nondecreasing quantile on the unit interval for the probability measure $\sigma/d$, extended by $T_\sigma(s+1)=T_\sigma(s)+1$. Define $\lambda_\sigma$ by mapping $`d\,ds`$ under
~~~math
                 s\longmapsto (1-\epsilon)T_\sigma(s)+\epsilon s .
~~~
It has density at most $b$. We first show
~~~math
                       \mathcal E(\lambda_{\mu_N})\asymp L_b(\mu_N).    \tag{6}
~~~
Use the [stopping rule and estimates (5)–(6)](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#smearing-each-leaf) with cut at zero. Spread the atoms uniformly within each stopped interval $I$ of length $|I|$ and mass $m_I$, obtaining $\nu\le b$. Then $b|I|/2<m_I\le b|I|$ and
~~~math
        \mathcal E(\nu)\asymp L_b(\mu_N),\qquad
        S=\sum_I m_I^2\ll\mathcal E(\nu)/L .
~~~
The estimates hold for arbitrary positive masses by the cited proof.

To compare $\nu$ with $\lambda_\nu$, for $0<r<1$ let $v=T_\nu(s+r)-T_\nu(s)$, of mean $r$ in $s$. We have $v\ge\epsilon r$ and $1-v\ge\epsilon(1-r)$. For $0<v,r<1$,
~~~math
 D_r(v)=V(v)-V(r)-V'(r)(v-r)
      \asymp\Phi(v/r)+\Phi((1-v)/(1-r)).
~~~
This follows by integrating the second derivative comparison
$V''(v)=\pi^2/\sin^2(\pi v)\asymp v^{-2}+(1-v)^{-2}$ twice from $r$. For $u\ge\epsilon$ one has
~~~math
               \Phi((1-\epsilon)u+\epsilon)\asymp\Phi(u)
~~~
uniformly. For $u\ge1/2$ use the quadratic estimate near one and linear growth at infinity. For $u<1/2$ the new argument is at most $2u$ and at most $3/4$, so the comparison holds near zero by logarithmic growth. Integrating $D_r(v)$ against $`d^2\,ds\,dr`$ gives $\mathcal E(\nu)$, since the linear term has zero mean at each $r$ and $`\int_0^1 V(r)\,dr=0`$. The linear term is absolutely integrable because $`\int_0^1|v-r|\,ds\le 2\min(r,1-r)`$ and $|V'(r)|\ll1/\min(r,1-r)$. For $\lambda_\nu$ the gap becomes $(1-\epsilon)v+\epsilon r$. Thus $\mathcal E(\lambda_\nu)\asymp\mathcal E(\nu)$.

The difference $\delta=\lambda_{\mu_N}-\lambda_\nu$ has mean zero separately on disjoint intervals $J_I$ of lengths $(1-\epsilon)|I|+m_I/b\asymp m_I/b$. Indeed the quantile block corresponding to $I$ has length $m_I/d$, and both images lie inside the indicated interval. Also $|\delta|\le b$ as a density. Put $`f=V*\delta`$. Subtract the mean of $f$ on each $J_I$ and apply Cauchy–Schwarz there. With the fractional seminorm of the cited estimate (6),
~~~math
 \mathcal E(\delta)
   \le\sum_I b|J_I|[f]_{J_I}
   \ll\sqrt S\left(\sum_I[f]_{J_I}^2\right)^{1/2}
   \ll\sqrt{S\mathcal E(\delta)} .
~~~
Here the squared local seminorm integrates $|f(x)-f(y)|^2/|x-y|^2$ on $J_I^2$. These domains are disjoint. It follows that $\mathcal E(\delta)\ll S$. The triangle inequality for the square root of the energy proves (6), increasing the absolute lower bound on $b/d$ so the error is absorbed.

### Evaluating the regularized energy

The atoms spread into intervals of length $\epsilon/N$ with left endpoints $z_i=(1-\epsilon)t_i+\epsilon i/N$. Extend $z_{i+N}=z_i+1$. The [interlacing formula (8)](interlaced-quantile-grids-and-the-cauchy-determinant.md#spreading-a-list-of-directions) applied to $N$ directions and scaled by mass gives
~~~math
 \frac{\mathcal E(\lambda_{\mu_N})}{d^2}
     =\frac1{N^2}\sum_{i=0}^{N-1}\sum_{k=1}^{N-1}
             [V(z_{i+k}-z_i)-V(k/N)]
          +\frac{L-\xi}N,\qquad 0\le\xi\le\ln(2\pi)-3/2.              \tag{7}
~~~
For each $k$ the gaps in (7) average to $k/N$, so we may use $D_{k/N}$ in the sum. The first ratio in the comparison for $D$ gives $g_k$ after averaging, and the second gives $g_{N-k}$. Equations (6) and (7) give (5).

## Keeping one arbitrary representative per block

For any positive measure $\mu$ of mass $d$, take $t_i=T_\mu(v_i)$ with $i/N\le v_i<(i+1)/N$, using a consistent right-continuous quantile. We claim
~~~math
                |L_b(\mu_N)-L_b(\mu)|\ll\frac{d^2}{N}(1+L).            \tag{8}
~~~
Indeed the discrepancy on every initial arc is at most $d/N$ since only one block can be split. It therefore suffices by integration by parts to prove
~~~math
                    \|(V*v)'\|_1\ll d(1+L)
~~~
for every feasible $v$. The derivative is a constant times the circular Hilbert transform $w$ of $v$ by its Fourier multipliers. Smooth $v$ first by the Poisson kernel of radius below one. Then $f=v+iw$ is a boundary value of an analytic function with positive real part and central value $d$. The real part of the mean value identity for $f\log(f/d)$ gives
~~~math
       \int w\arctan(w/v)=\int v\ln(|f|/d)
           \le d\ln\left(\frac{\int v|f|}{d^2}\right)
           \le d\ln(\sqrt2 b/d).
~~~
Here $`\|f\|_2\le\sqrt2\|v\|_2`$ and $\int v^2\le bd$. On $|w|\ge v$ the left integrand dominates $\pi|w|/4$, while the remaining part of $`\|w\|_1`$ is at most $d$. Passage to the limit follows by $L^2$ convergence. This proves (8).

## What a small log measure forces

For a monic polynomial with unit constant term write $D(n)$ for the log volume of the first $n$ coefficient shifts and $E(n)=D(n)-nH$. The [comparison with root directions (4)](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#a-density-constrained-by-the-width) at $b=k+d$ gives for the unweighted direction measure $\mu$ that $L_b(\mu)\ge E(k)-dH$.

For the unit in (1) choose $n=\lfloor c_1 d H^{-4/3}\ln(1/H)\rfloor$ with a sufficiently small absolute $c_1>0$. The [fourth-root estimate at this width](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree) gives $E(n)\gg dU\ln(1/H)$. For every integer $Ad\le k\le n$ with $A$ a sufficiently large absolute integer, [comparison of widths (8)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives
~~~math
       E(n)\ll \frac{\ln(n/d)}{\ln(k/d)}(E(k)+d).
~~~
Since $\ln(n/d)\asymp\ln(1/H)$, this implies $L_b(\mu)\gg dUL$ with $L=\ln(b/d)$. By (8) and $N\ge Cd/U$ we retain at least half this bound, taking $C$ sufficiently large. Now (5) and (2) yield
~~~math
     \boxed{\displaystyle
       \sum_{\substack{1\le r\lt N\\r=2^j}} r g_r
                    \gg \frac{NU}{d}\ln(b/d) .}                        \tag{9}
~~~
The extra $L$ in (5) is absorbed by increasing $C$ again. The [degree bound (9)](two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-forced-correlations) ensures that $d/U\to\infty$. Since $0\le g_r\le L$, ranks below $c NU/d$ contribute at most $2c NUL/d$, proving the claimed deletion. Take $k=Ad$ with fixed $A$ to obtain (1).

### An equivalent series at the actual dyadic minima

For $n=2^j$ use the [minimizers and rates](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#matrices-and-rates)
~~~math
        Q_j\in\arg\min_Q\{D_Q(n)+(\deg Q)\ln2\},\qquad
        d=d_j=\deg Q_j,\qquad a_j=(D_{Q_j}(n)+d\ln2)/n,
~~~
where $Q$ runs over the monic minimal polynomials of nontorsion units. At each $j$ set
~~~math
          b=n+d,\qquad L=\ln(b/d),\qquad N=\lceil d(1+L)\rceil .
~~~
Here use the **folded measure** $\mu_f$ of $Q_j$. Each root at angle $\theta$ contributes a Poisson probability measure centered at $\theta$ with radius $\exp(-|\ln|\alpha||)$, including a point mass at radius one. Choose any one representative per quantile block as in (8). Define $g_{j,r}$ from these $N$ representatives with $\epsilon=d/b$, and put
~~~math
        B_j=\frac{d^2}{N}\sum_{\substack{1\le r\lt N\\r=2^l}} r g_{j,r}.
~~~
Then the uniform positive exponential rate for ordinary binary subsets is equivalent to
~~~math
               \sup_{0\lt z<1}\sum_{j\ge j_0}
                         \frac{B_j}{2^j a_j}\,z^j<\infty.             \tag{10}
~~~
The inner dyadic sum may equally be replaced by the single Abel value $\sum_{r\ge1} e^{-r/N}g_{j,r}$. Only $O(\ln N)$ rank distances are needed in the finite version.

Indeed [the degree summability estimate](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#discarding-the-bounded-part-of-each-logarithm) gives $\sum_j d/(n a_j)<\infty$, so $n/d\to\infty$ and the estimates apply eventually. The folded measure satisfies $E(n)\le L_b(\mu_f)\le E(n)+d/2$ by the [density comparison](a-stopping-rule-for-binary-arc-counts-of-the-root-directions.md#a-density-constrained-by-the-width). In (8) our choice of $N$ makes the error $O(d)$, and the diagonal term in (5) is $O(d)$ as well. Consequently $E(n)+d\asymp B_j+d$ by (2) and (5). The [Gram comparison (6)](the-two-boundary-conditions-for-a-binary-shift-minimum.md#selecting-a-finite-grid) gives $E(n)+d\asymp 2D(n)-D(2n)+d$. Now [the consecutive minima bounds (5)–(6)](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima) and monotone convergence prove (10).

In (10) positivity suffices for taking the outer Abel limit. The estimate (4) is what recovers the full contribution from sparse ranks inside each coefficient. The use of the folded measure here matters when $nH$ is large compared with the excess. The bound (1) uses ordinary sorted directions throughout.
