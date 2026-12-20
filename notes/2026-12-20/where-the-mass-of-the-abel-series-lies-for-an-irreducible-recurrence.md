# Where the mass of the Abel series lies for an irreducible recurrence

We locate the mass in the [Abelian and Tauberian test](an-abelian-and-tauberian-test-on-a-positive-series-of-gaussian-drops.md#the-inequality-to-prove). Two determinant estimates control opposite ends of the distribution. In particular, for any fixed irreducible recurrence of positive log measure $H$, the normalized generating function converges uniformly on the whole real unit interval to a single power with exponent $(\ln p)/H$ as $p$ increases. We give the error when the degree and recurrence also vary.

## Statement

Let $P$ be monic irreducible in $\mathbb Z[X]$, of degree $d\ge1$, with constant term $\pm1$. Suppose $P(x)=0\bmod p$ at an odd prime. Write

~~~math
       b=\ln p,\qquad H=\ln M(P),\qquad n=\lceil\log_2 p\rceil.
~~~

Use the [sum over real lifts](a-single-real-recurrence-for-the-binary-collision-probability-at-a-prime.md#the-theta-sum-at-the-original-prime) for $P$. Write $\Theta_j$ for the sum of $e^{-\pi^2\sum_{i<j}y_i^2}$ over the recurrence sequences with initial vector in $\mathbb Z^d+\mathbb Z(1,x,\ldots,x^{d-1})/p$, and $h_j=b-\ln\Theta_j$. Put

~~~math
      c_k=\ln\frac{\Theta_{d+k-1}\Theta_{d+k+1}}{\Theta_{d+k}^2},
      \qquad D(z)=\sum_{k\ge1} c_k z^k,\qquad
      \nu(k)=\frac{k c_k}{\ln\Theta_d}.
~~~

These quantities have $c_k\ge0$, $D'(1)=\ln\Theta_d$ and $\nu$ is a probability. Assume for now $H>0$, $d\le n/4$. With absolute constants, set

~~~math
                 t=\frac bH,\qquad E=\frac{d(1+H+\ln(d+t))}{b}.
~~~

**Theorem.** For every $u>0$,

~~~math
           \nu\{k\ge(1+u)(t+d)\}\ll
                               \frac{(1+u)d}{u b}.                    \tag{1}
~~~

For the two-sided estimate we have

~~~math
      \boxed{\displaystyle
        \mathbb E_\nu \frac{|k-t|}{\max(k,t)}\ll E,\qquad
        \sup_{0\le z\le1}\left|\frac{zD'(z)}{D'(1)}-z^t\right|\ll E .}  \tag{2}
~~~

Thus $D'(e^{-1/n})/D'(1)=\exp(-b/(nH))+O(E)$. For fixed $P$ the limit is $2^{-1/H}$ along any sequence of such primes tending to infinity. The estimates require no order hypothesis. The function $D$ is entire for each fixed input with $H>0$.

There is a uniform positive result in (1). For every $H_0>0$ and every $\epsilon>0$, there are $B<\infty$ and $\delta>0$ such that for $H\ge H_0$, $d\le\delta n$, the mass through $Bn$ is at least $1-\epsilon$. Take $u=1$, then $B>2(\ln2/H_0+1)$ and $\delta$ small enough. The estimate does not require $d\ln n=o(n)$.

## Opposite bounds from shifted lattices

Let $v_i$ be the coefficient column of $X^i\bmod P$ in the power basis, $A$ the matrix of multiplication by $X$, and for $j\ge d$ set

~~~math
           G_j=\sum_{i=0}^{j-1}v_iv_i^{\mathsf T},\qquad
           F_j=\tfrac12\ln\det G_j .
~~~

Define $L=\mathbb Z^d+\mathbb Z(1,x,\ldots,x^{d-1})^{\mathsf T}/p$ and let $`L^*`$ denote its ordinary dual. The two covolumes are $p^{-1}$ and $p$. The matrices $A^{\mathsf T},A$ preserve $`L,L^*`$ respectively, by the recurrence and the unit constant coefficient. Since $y_i=v_i^{\mathsf T}y$ for initial vector $y$, Poisson summation gives

~~~math
  \Theta_j=\sum_{y\in L} e^{-\pi^2 y^{\mathsf T}G_j y}
     =p\,\pi^{-d/2}e^{-F_j}
          \sum_{w\in L^*} e^{-w^{\mathsf T}G_j^{-1}w}.                \tag{3}
~~~

Use the metric of $G_j$ on $L$ and of $G_j^{-1}$ on $`L^*`$. For every positive rank $r$ the following bounds hold for the indicated sublattices, with determinants taken in these metrics,

~~~math
 \begin{aligned}
     U\subseteq L,\ j\ge2d-1&\quad\Longrightarrow\quad
       \frac{\ln\det U}{r}\ge\frac{F_{j-d+1}-b}{d},
     \\ U\subseteq L^*,\ j\ge d&\quad\Longrightarrow\quad
       \frac{\ln\det U}{r}\ge\frac{b-F_{j+d-1}}{d}.
 \end{aligned} \tag{4}
~~~

Here is the [shift and quotient argument](../2026-12-18/ordinary-binary-growth-at-moving-roots-of-a-rational-number.md#the-evaluation-lattice) with different source and target metrics. For $L$ use the $d$ maps $(A^{\mathsf T})^a$, $0\le a<d$, from width $j$ to width $j-d+1$. They are contractions, since this retains a subinterval of the original sequence. For $`L^*`$ use $A^a$ from width $j$ to $j+d-1$. These too are contractions by

~~~math
          G_{j+d-1}\succeq A^a G_j(A^a)^{\mathsf T}
~~~

and inversion. In each case the images of any nonzero lattice vector span the target. Such a vector is rational, and either matrix has irreducible characteristic polynomial $P$, so there is no smaller nonzero invariant rational space.

Choose a sublattice of minimal log determinant per rank $\sigma$ in the source. A minimum exists by discreteness of the exterior power lattices at each rank. Every orthogonal quotient of it of rank $l$ by a primitive kernel has determinant at most $e^{l\sigma}$, by the lower bound on the kernel. Adjoin the images of this sublattice one at a time, saturating inside the target lattice after each join. If the rank increases by $l$, project the new image off the old span. This is the image of such a quotient under a contraction, so has determinant at most $e^{l\sigma}$. Saturation can only lower the resulting covolume. Thus the full target has determinant at most $e^{d\sigma}$. Its log determinant is $F_{j-d+1}-b$ or $b-F_{j+d-1}$ respectively. This proves (4), including when successive images overlap.

## Bounds before and after the transition

If every rank-$`r`$ sublattice of a lattice of dimension $d$ has log determinant at least $r\sigma$, rescaling by $e^{-\sigma}$ makes it weakly stable. For the Gaussian sum $Z$ of this lattice with exponent $`-\pi^2\|y\|^2`$ or $`-\|y\|^2`$, the [weakly stable bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives

~~~math
          \ln Z\le
           \begin{cases}
              C d\exp(-c e^{2\sigma}) & \sigma\ge0,
              \\ -d\sigma+C d & \sigma<0 .
           \end{cases}                                               \tag{5}
~~~

For the second line, compare to the Gaussian sum on the rescaled lattice. Poisson summation bounds the ratio by $e^{-d\sigma}$, since the terms in the dual sum can only decrease. The letters $c,C$ are absolute positive constants.

Apply this to (3) using (4). In particular

~~~math
 \begin{aligned}
 0\le\ln\Theta_j&\le C d\exp\!\left(-c e^{2(F_{j-d+1}-b)/d}\right)
                    &&(j\ge2d-1,\ F_{j-d+1}\ge b),
 \\ 0\le F_j+d\ln\sqrt\pi-h_j
          &\le C d\exp\!\left(-c e^{2(b-F_{j+d-1})/d}\right)
                    &&(j\ge d,\ F_{j+d-1}\le b).
 \end{aligned}                                                       \tag{6}
~~~

For all $j\ge2d-1$ we have the simpler comparison

~~~math
              \min(b,F_{j-d+1})-C d
                       \le h_j\le\min(b,F_j+d\ln\sqrt\pi).            \tag{7}
~~~

The lower bound follows from both lines of (5), and the upper bound retains the zero term on each side of (3). Equations (3)–(7) use neither $H>0$ nor a degree restriction.

By the [Gram determinant bounds](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md),

~~~math
         (j-d)H\le F_j\le(j-1)H+\tfrac d2\ln j.                       \tag{8}
~~~

Indeed $F_j$ is the log volume of $j-d$ shifts of $P$. Orthogonalize and use Jensen and Parseval for the lower bound. For the upper bound, pass to the Vandermonde columns of the distinct roots, use Hadamard and the fact that the absolute discriminant is at least one.

For $H>0$, the first line of (6) decays doubly exponentially as $j\to\infty$ at each fixed input. Since $0\le c_k\le\ln\Theta_{d+k-1}$, this proves that $D$ is entire.

## From a bound on the sum to a location for its drops

For real $m\ge0$ put $J(m)=\mathbb E_\nu\min(1,m/k)$. By the [first moment identity (4)](an-abelian-and-tauberian-test-on-a-positive-series-of-gaussian-drops.md#the-first-moment-and-the-two-directions-of-comparison),

~~~math
            1-J(m)=\frac{\ln\Theta_{d+m}}{\ln\Theta_d}
                       \quad\text{at integer }m\ge0 .                 \tag{9}
~~~

Here $\ln\Theta_d=b+O(d)\asymp b$ for $d\le n/4$. At $m=\lfloor t+d\rfloor$, $F_{m+1}\ge (m+1-d)H\ge b$. Thus (6) gives $1-J(m)\ll d/b$. For $k\ge(1+u)(t+d)$ the integrand of $1-J(m)$ is at least $u/(1+u)$, proving (1).

For all integers $0\le m\le t+1$, (7) and (8) give

~~~math
        |h_{d+m}-\min(b,mH)|\ll d(1+H+\ln(d+t)).
~~~

For $m<d-1$ use $h_{d+m}\ge h_d\ge-Cd$ for the lower bound. For larger $m$ beyond $t+1$, use monotonicity up to the cap $b$. Therefore

~~~math
                 \sup_{m\ge0}|J(m)-\min(1,m/t)|\ll E .                \tag{10}
~~~

For real $m$ this follows by linear interpolation, with at most $1/t$ additional error at the corner of the comparison function.

Now the contribution from $k>t$ to the first expectation in (2) is $1-J(t)$. For $k\le t$ use the pointwise inequality

~~~math
       (1-k/t)_+\le 2\min(1,t/(2k))-\min(1,t/k).
~~~

Thus its expectation is at most $2J(t/2)-J(t)$. Both bounds are $O(E)$ by (10). For $0\le z\le1$, $|z^k-z^t|\le |k-t|/\max(k,t)$. Indeed for $0<r\le1$ and $0\le v\le1$, $v^r-v\le 1-r$ by the tangent at one. Use $v=z^{\max(k,t)}$ and $r=\min(k,t)/\max(k,t)$ and take expectations. This proves (2).

## Growth of the entire series

For a fixed input with $H>0$ one also has

~~~math
      \lim_{r\to+\infty}\frac{\ln D(r)}{\ln r\,\ln\ln r}=\frac d{2H}.    \tag{11}
~~~

To prove this put $R_m=\ln\Theta_{d+m}$, $m\ge0$. We first show that

~~~math
                   \lim_{m\to\infty}\frac{\ln(-\ln R_m)}{m}
                          =\frac{2H}{d}=\alpha .
~~~

The lower limit follows from (6) and (8). Conversely the lattice of the first sum in (3) has covolume $\exp(F_{d+m}-b)$ in its metric. By Minkowski on an orthonormal cube it contains a nonzero vector of squared length at most $d\exp(2(F_{d+m}-b)/d)$. Keep this vector and zero and use $\ln(1+v)\ge v/2$ for $0\le v\le1$. The upper bound in (8) then gives the matching upper limit.

By (4) of the [moment calculation](an-abelian-and-tauberian-test-on-a-positive-series-of-gaussian-drops.md#the-first-moment-and-the-two-directions-of-comparison), $R_m=\sum_{k>m}(k-m)c_k$. With $R(z)=\sum_{m\ge0} R_m z^m$, this gives the entire identity

~~~math
         zD(z)=zD(1)+(z-1)R_0+(z-1)^2 R(z).
~~~

Set $v=\ln r$ and fix $0<\epsilon<\alpha$. Eventually $R_m$ lies between $\exp(-e^{(\alpha+\epsilon)m})$ and $\exp(-e^{(\alpha-\epsilon)m})$. To bound $R(r)$ below, keep $m=\lfloor\ln v/(\alpha+\epsilon)\rfloor$. For the upper bound sum through $m=\lceil(1+\epsilon)\ln v/(\alpha-\epsilon)\rceil$ using $R_m\le R_0$. Beyond this point $e^{(\alpha-\epsilon)m}\ge 2mv$ for large $v$, and the remaining sum is bounded by a geometric tail. Dividing the logarithmic bounds by $v\ln v$ and sending $\epsilon$ to zero gives the limit $1/\alpha$. The identity transfers it to $D$. This is a fixed-input asymptotic. The bounds (1)–(2) quantify a different limit in which the prime varies.

## A single irreducible factor for every input with small collision rate

**Correction to (12) in the first version.** A sequence satisfying the recurrence $P$ also satisfies a multiple $Q$. This gives $\Theta_j(P)\le\Theta_j(Q)$ and hence $h_j(P)\ge h_j(Q)$. The original proof reversed this last inequality. One can transfer the actual binary probabilities to a single irreducible factor with high accuracy. Its determinant formula must retain a theta term unless that term is separately bounded.

Let $x$ now have order at least $n$. Put $K_j(x)$ equal to the negative log probability of agreement of two independent fair binary sums on the first $j$ powers, and take $N\le n$ with $a=K_N(x)/N$ sufficiently small. Write $L_a=\ln(1/a)$ and $E_N=K_N(x)\sqrt{a/L_a}$.

Take the [recurrence](a-single-real-recurrence-for-the-binary-collision-probability-at-a-prime.md#choosing-one-recurrence-from-an-early-width) $Q$ chosen at width $N$, using threshold $\lambda=\sqrt{aL_a}$. Take $\beta$ from the [uniform comparison for all masks](ordinary-collision-probabilities-on-both-sides-of-a-prime-reduction.md#a-uniform-comparison-for-all-masks), and let $P$ be its minimal polynomial. Then $P(x)=0\bmod p$, $H>0$, and $P$ divides $Q$. Indeed the minimizing lattice used to obtain $Q$ is identical at $\beta$ and $x$ by the [exact lattice profile theorem (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), and $Q$ itself belongs to that lattice.

Write $T_j(R)$ for the lattice of fitting shifts of $R$, and project $T_j(P)$ orthogonally off the span of $T_j(Q)$, giving a lattice $A_j$ of rank $\deg Q-d$. Use the dual in its span. Simultaneously for $N/2\le j\le N$ we have

~~~math
 \boxed{\begin{aligned}
     0&\le K_j(\beta)-K_j(x)\ll j\exp(-c e^{c L_a/a}),
     \\ K_j(x)&=F_j+d\ln\sqrt\pi
            -\ln\sum_{v\in A_j^*}e^{-\pi^2\|v\|^2}
            +O(E_N).
 \end{aligned}}                                                       \tag{12}
~~~

In particular the correction vanishes when $Q=P$. The first line is the mask comparison with one copy. For the second, the same early shifts $T_m(Q),T_{m+1}(Q)$ also minimize at $\beta$. Thus the [Gaussian comparison (2) and (5)](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md) applies to the native relation lattice $T_j(P)$ with the projection taken off $T_j(Q)$. With the same parameters as in the single recurrence theorem its log error is $O(E_N)$, since it uses the same degree and the same starting width. The first line of (12) has smaller error. Monic division gives primitivity and hence $\det A_j=e^{F_j}/\det T_j(Q)$. Poisson summation now gives

~~~math
       \frac{\sum_{w\in A_j}e^{-\|w\|^2}}
            {\pi^{(\deg Q)/2}\det T_j(Q)}
       =\frac{\sum_{v\in A_j^*}e^{-\pi^2\|v\|^2}}
            {\pi^{d/2}e^{F_j}} .
~~~

This proves (12). Two further bounds follow,

~~~math
       H\le a+O\left(\sqrt a\,e^{-\pi^2/(8a)}\right),\qquad
       d\ll N a^{5/4}/L_a^{3/4}.
~~~

Indeed $H\le\ln M(Q)\le\lambda$ tends to zero. By the [truncated Gaussian estimate](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) at $\beta$,

~~~math
     H-O\left(\sqrt H e^{-\pi^2/(8H)}\right)
             \le K_N(\beta)/N\le a+O(\exp(-c e^{c L_a/a})).
~~~

If $H>a$, this first gives $H\le2a$, then $H-a=o(a^2)$, so the exponential at $H$ is comparable to that at $a$. This proves the first assertion. Also $K_j(\beta)\ge jH-O(E_N)$ throughout the range by the same estimate. By (8) the log theta term in (12) is therefore $O(d\ln(2N)+E_N)$. In particular one may omit it at the stated precision when $d\ln(2N)\le E_N$.

For the degree bound, the negative log largest atom at $\beta$ is at most $K_N(\beta)=O(Na)$. Apply the [power-word bound (8)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#consequences-for-ordinary-powers) to get $d(N/d)^{1/5}(\ln(N/d))^{3/5}\ll Na$ and use $\ln(N/d)\ge L_a$ for small $a$.

The restriction of the early mass question to irreducible polynomials of positive log measure follows independently from (14) below and the [comparison of the two minima](one-fixed-density-and-the-square-of-the-endpoint-distance.md#comparing-two-finite-cyclic-minima). It does not require an estimate for $h_j(P)$ based on $h_j(Q)$.

## A bound at the endpoint and the exact limiting extremum

There is a sharper one-sided estimate that needs no logarithm of the degree. Assume $H>0$, $d\le n/4$. We have

~~~math
 \begin{aligned}
        1+\frac{D''(1)}{D'(1)}
             &=\mathbb E_\nu k\le t+C d(1+1/H),
        \\ \frac{D'(e^{-1/n})}{D'(1)}
             &\ge \exp\left(-\frac{b}{nH}
                            -\frac{Cd}n(1+1/H)\right)
              \ge 2^{-1/H}-C'\frac dn .
 \end{aligned} \tag{13}
~~~

In fact, summing the residual mass $R_m$ over all integer widths yields

~~~math
      \mathbb E_\nu k=1+\frac{2}{R_0}\sum_{m\ge1}R_m,
      \qquad R_m=\sum_{k>m}(k-m)c_k.
~~~

The first $d$ terms cost at most $dR_0$. At $m=d+q$ for $1\le q\le t$, (7) and (8) give $R_m\le (b-qH)_++Cd$. The sum of the positive parts is at most $bt/2$ by integration. For $q>t$, (6) bounds the remaining sum by

~~~math
             Cd\sum_{q>t}\exp(-c e^{2(q-t)H/d})
                    \ll d(1+d/H)
~~~

by another integral comparison. Use $R_0=b+O(d)\asymp b$ to obtain the first line of (13). Jensen applied to $\exp(-(k-1)/n)$ gives the second line, since $(1+1/H)2^{-1/H}$ is bounded and $b/n\le\ln2$.

Now let $f(n)$ be **any** integer cutoff with $f(n)\to\infty$ and $f(n)=o(n)$. At bit length $n$ take all triples $p,x,P$ in the statement with $1\le d\le f(n)$, $H>0$, order of $x$ at least $n$ and coefficients of magnitude at most $2^{d+1}$. Write $`H_*`$ for the infimum of the positive log measures of algebraic units. Then

~~~math
  \boxed{\begin{aligned}
     \lim_{n\to\infty}\min_{p,x,P}
                   \frac{D'(e^{-1/n})}{D'(1)} &=2^{-1/H_*},
     \\ \lim_{n\to\infty}\max_{p,x,P}
                   \frac{D''(1)}{nD'(1)} &=\frac{\ln2}{H_*}.
  \end{aligned}}                                                       \tag{14}
~~~

At $`H_*=0`$ read the right sides as zero and positive infinity. The lower limit in the first line and upper limit in the second follow from (13) when $`H_*>0`$, and are automatic otherwise.

For the reverse inequalities, fix a polynomial of positive log measure $H<\ln2$ arbitrarily close to $`H_*`$. Such choices exist since $X^2-X-1$ already gives $`H_*<\ln2`$. The coefficient condition follows from the elementary symmetric functions. At every sufficiently large bit length it admits a reduction to a root at some $n$-bit prime by the [prime selection argument](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them). At that root the order is at least $n$, since for $1\le j<n$ the nonzero norm of $\beta^j-1$ for a complex root $\beta$ has magnitude at most $2^d e^{jH}<p$. These inputs lie below the chosen cutoff eventually. By (2) the derivative ratio tends to $2^{-1/H}$. By Jensen the negative logarithm of that ratio is at most $D''(1)/(nD'(1))$. Let $H$ tend to $`H_*`$, proving (14).

In particular a uniform bound $D''(1)\le CnD'(1)$ on these irreducible inputs would suffice. The endpoint bound in (13) still contains $1/H$, and neither (13) nor the fixed-input growth law (11) eliminates this dependence.
