# A rational base with a larger first-crossing Abel mean

Choose two nearby primes $a>b$ and use the automorphism $U=a/b$ of the additive prime field in the four-digit experiment. At the actual first crossing for this automorphism, the Abel excess is at least a constant times $d^2/\Omega$ for many such pairs. In particular its normalization by $S/N^2$ tends to infinity. This uses the same binary support at the same prime throughout.

The gain comes from adding two large residue classes after division by their respective moduli. Almost all the points of each compressed class have almost all coordinates positive. This permits a discrete Brunn–Minkowski estimate with a loss of $o(d)$ in the logarithm, even when the binary volume error $\Omega$ is much larger than $d$.

## The test in the prime field

Assume failure of uniform exponential growth. Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at primes $p$ of bit length $n=2^j$. Write $B$ for the binary sums on the first $n$ powers of $y$ starting with one. Use scalar multiplication denoted by a dot and put

~~~math
  S=\ln|B|,\quad Q=2S-\ln|B+y^n\cdot B|,\quad
  \rho=S/n,\quad T=\ln(1/\rho),\quad
  \Omega=d+Q\rho/T+\sqrt{dQ\rho},\quad \lambda=S/d ,
~~~

where $d$ is the degree of the lifting unit $\beta$. For primes $a>b$ define

~~~math
 \begin{aligned}
  f(l)&=\ln|b^l\cdot B+a^l\cdot B|-S,
  \\ m&=\min\{1\le l\le n:f(l)\ge S/2\},\qquad N=2m,\qquad z=1-1/N,
  \\ A_N&=\frac1N\sum_{l=1}^{N-1}z^{l-1}
                              \left(f(l)-\frac lN f(N)\right).
 \end{aligned}
~~~

**Theorem.** For any $Z\asymp\lambda^3$ there are $\gg Z/\ln Z$ disjoint pairs of consecutive primes $a>b$ from $[Z,4Z]$ with $a-b\ll\ln Z$ for which

~~~math
   \boxed{\displaystyle
       N\sim\frac{\lambda}{\ln a},\qquad
       A_N\gg\frac{d^2}{\Omega},\qquad
       \frac{N^2 A_N}{S}\gg\frac{S}{\Omega(\ln\lambda)^2}
                                   \longrightarrow\infty .}           \tag{1}
~~~

In fact for some absolute $c>0$ the following holds at every integer $1\le l\le cNd/\Omega$ for those pairs,

~~~math
                  f(l)-\frac lN f(N)\ge d/3 .                         \tag{2}
~~~

When $Q/d=O(1/\rho)$, the excess in (1) is of order at least $d$. The [calibration using ordinary sums](the-dimension-cost-at-the-four-digit-crossing.md#calibration-and-abel-average) gives $d_0\sim d$ from finite counts, so one can take $Z=(S/d_0)^3$ and use $d_0$ in the scale of (1). The base-two experiment has a [lower bound for the dyadic base](a-strict-lower-bound-at-the-four-digit-crossing.md#the-bound). Its base is fixed, and (1) makes no assertion of divergence for that base.

We use the [selected scales](the-dimension-cost-at-the-four-digit-crossing.md#the-finite-bounds) and the [all-stride volume estimate following (11)](averaging-all-strides-to-bound-the-cyclotomic-correction.md). In particular

~~~math
 \begin{gathered}
    \ln n=o(\lambda),\qquad \lambda\ll j^2(\ln j)^2,\qquad
    d\longrightarrow\infty,\qquad \Omega\ll Q\ll S/j,
    \\ \ln M(\beta)\sim\rho=o(1),\qquad
    \ln\mathrm{vol}\left(\sum_{i=0}^{n-1}[-1/2,1/2]\,\beta^i\right)
                           =S+O(\Omega).
 \end{gathered}                                                       \tag{3}
~~~

Volume is in the real vector space of the order $O=\mathbb Z[\beta]$, normalized by its lattice. The bound on $\lambda$ follows from $d\gg Q/\ln n$ and $Q\gg S/(j(\ln j)^2)$. Thus $\Omega(\ln\lambda)^2=o(S)$. We identify $B$ with its native lift in $O$ for the lattice arguments. For all tested $l$ with $l\ln a\le 2\lambda$, the log absolute norm of a nonzero difference of the mixed inputs is at most $d\ln(2na^l)+n\ln M(\beta)=o(n)$. Hence equalities of these inputs at $\beta$ and at $y$ agree.

## Bounds in all coordinate projections

Give $O$ the [Lewis metric](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at width $w$ and denote its negative log covolume by $H_w$. The powers give columns of a matrix in the integral power basis. The squared norm of an output is the minimum weighted sum of squared coefficients representing it, with positive weights summing to $d$. Differences of two binary words have norm at most $\sqrt d$ at width $n$. The identity and multiplication by $\beta$ contract between successive metrics.

We have

~~~math
       H_{n-d}\ge S-O(d),\qquad H_{n+d}\le S+O(\Omega).
~~~

For the first inequality deleting $d$ bits loses at most $d\ln2$ in log support. The width-$`n-d`$ signed cube contains the binary inputs and fits in the ball of radius $\sqrt d$ in that metric. More explicitly the first $d$ power columns give a unit cell, and its translates by distinct binary sums have disjoint interiors in a translate of the doubled unit cube image. The latter has metric volume at most $\exp(O(d))$ by the ball bound. For the second inequality the centered unit cube image has metric volume at least one by the zonotope inequality in the linked construction. Apply (3) and [concavity (6)](mixed-four-digit-counts-and-the-index-of-a-power-order.md#concavity-in-the-lewis-metric) to increase width by $d$ at cost $O(d)$.

In the metric at $n$, every sublattice $L\subseteq O$ satisfies

~~~math
         -\ln\det L\le\mathop{\mathrm{rank}}(L) H_{n+d}/d .              \tag{4}
~~~

Indeed scale all metrics by $\exp(H_{n+d}/d)$. A positive maximum of minus log covolume at width $n$ would force the greatest-rank maximizer at $n+d$ to be all of $O$ by the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) and irreducibility. Its scaled objective there is zero, contradicting monotonicity.

Choose a nonzero $v\in O$ of norm $\ll\sqrt d\exp(-S/d)$ at width $n-d$. This follows by translating a cube of side $2\exp(-H_{n-d}/d)$ and subtracting two lattice points in the translate. The $d$ vectors $v,\beta v,\ldots,\beta^{d-1}v$ are a rational basis, and at width $n$ each has norm $\ll\sqrt d\exp(-\lambda)$ by contraction. Use these coordinates for every subset of the order below. Simultaneous multiplication of the coordinates by an integer clears their denominators.

For any integer $t\ge1$ with $\ln t\le\lambda/2$, take any nonempty class of $B$ modulo $tO$, subtract one point and divide by $t$. Call the resulting set $X$. We claim that for any projection $\pi$ retaining $d-r$ of these coordinates,

~~~math
             \ln|\pi X|\le (d-r)(\lambda-\ln t)
                                     +O(\Omega+d\ln(2d)).             \tag{5}
~~~

Use the orthogonal quotient by the span of the $r$ omitted vectors, which gives exactly the same equality classes. The lattice of $O$ in this span has log covolume at most $-r\lambda+O(r\ln(2d))$ by the chosen lengths. Lift any rank-$`s`$ sublattice of the projected lattice by taking the full inverse image in $O$. Its rank is $s+r$. By (4) and orthogonal factorization, the negative log covolume downstairs after multiplying lengths by $t$ is at most

~~~math
   (s+r)H_{n+d}/d-r\lambda-s\ln t+O(r\ln(2d))
                    \le s(\lambda-\ln t)+O(\Omega+d\ln(2d)).
~~~

The projected $X$ lies in the scaled ball of radius $\sqrt d$. The [lattice ball estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls) gives (5). With $r=0$ the error improves to $O(\Omega)$ by the same proof, as the omitted lattice then costs nothing.

## Almost full dimension in the sum of two classes

Let $X,Y$ be two such divided classes, possibly with different moduli $t,u$. Suppose that

~~~math
 \ln|X|\ge S-d\ln t-d/50,\qquad
 \ln|Y|\ge S-d\ln u-d/50,\qquad \ln t,\ln u\le\lambda/2 .
~~~

Then

~~~math
       |X+Y|\ge e^{-o(d)}
                       \left(|X|^{1/d}+|Y|^{1/d}\right)^d .            \tag{6}
~~~

Here is a proof with uniform error. Work in the common integer coordinates above. Compress each set in one coordinate by replacing every nonempty fiber of cardinality $s$ by $0,\ldots,s-1$. Doing this simultaneously cannot increase the size of the sumset. Over each point in the other coordinates the new sum fiber is a union of initial intervals, each of length at most the size of the corresponding original fiber sum by the one-dimensional sum inequality. Nor can compression increase any coordinate projection size. For a projection retaining the compressed coordinate, the unions of fibers in its image become intervals with length the maximum contributing fiber size. The other projections are unchanged. Compress successively in all coordinates. An earlier downward closure persists because nested fibers remain nested after compression.

Write $X',Y'$ for the resulting downsets. Choose an integer $r=o(d)$ with

~~~math
                r\lambda\gg \Omega+d\ln(2d)
~~~

with sufficiently large absolute implied constant. Such a choice is possible by (3), increasing to the next integer if necessary. In $X'$ the number of points having at least $r$ zero coordinates is at most

~~~math
        2^d\exp\big((d-r)(\lambda-\ln t)+O(\Omega+d\ln(2d))\big)
                       \le |X'|/2
~~~

by (5). Indeed discard any $r$ of their zero coordinates and count by projection. Thus for some set $I$ of $d-r$ coordinates there is a subset $X''$ of $X'$ positive on $I$ with

~~~math
       |X''|\ge |X'|/(2\binom dr)=e^{-o(d)}|X|.
~~~

Enlarge $X''$ by the translate $[0,1)^d-\mathbf 1_I$ and enlarge $Y'$ by $[0,1)^d$. The sum of the enlarged sets lies in a union of at most $2^r$ translates of $X'+Y'+[0,1)^d$. Indeed on $I$ an integer displacement of minus one can be absorbed by downward closure in $X'$, and on the other coordinates the displacement can be zero or one. Brunn–Minkowski now gives

~~~math
  2^r|X'+Y'|\ge
                  (|X''|^{1/d}+|Y'|^{1/d})^d,
~~~

which proves (6).

## Many coprime moduli at once

Let $V$ be uniform on the distinct native values of $B$. For $t\ge1$ write

~~~math
              E(t)=d\ln t-\mathrm H(V\bmod tO)
~~~

with Shannon entropy in natural units. The $r=0$ estimate in (5) bounds every fiber by $\exp(S-d\ln t+O(\Omega))$. Thus $0\le E(t)\ll\Omega$ whenever $\ln t\le\lambda/2$. For pairwise coprime $t_i$ with $\sum_i\ln t_i\le\lambda/2$ the Chinese remainder theorem and entropy subadditivity give

~~~math
                      \sum_i E(t_i)\le E(\prod_i t_i)\ll\Omega.         \tag{7}
~~~

Also $E(t)\le E(t')$ if $t\mid t'$ since the reduction map has constant fiber size $(t'/t)^d$.

Take

~~~math
 M=\lceil C\Omega/d\rceil,\qquad
 h=\left\lfloor\frac{\lambda}{4 M\ln(4Z)}\right\rfloor ,
~~~

with a sufficiently large absolute $C$. We have $h\to\infty$ by (3). There are $\gg Z/\ln Z$ primes in $[Z,4Z]$ by the [elementary prime counts](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). This number dominates $M$ since $M\ll\lambda$ and $Z\asymp\lambda^3$. Partition the primes in order into batches of $M$ primes with at most one incomplete batch. Apply (7) in each full batch to the $`h`$th powers of its primes. By taking $C$ large, at most a hundredth in each batch have $E(p'^h)>10^{-4}d$, where $p'$ denotes a test prime.

Group neighboring primes into disjoint consecutive pairs. Pairs of gap greater than $C'\ln Z$ number at most $3Z/(C'\ln Z)$ by the sum of gaps. Taking $C'$ large leaves $\gg Z/\ln Z$ pairs $a>b$ with the required gap and

~~~math
               E(a^l),E(b^l)\le 10^{-4}d\qquad(1\le l\le h).           \tag{8}
~~~

For $t$ satisfying (8) at least half the input probability lies in classes of sizes between $\exp(S-d\ln t-d/50)$ and $\exp(S-d\ln t+d/50)$. Indeed if $p_i$ are the residue probabilities, $\ln(t^d p_i)$ has expectation $E(t)$ under those probabilities. Its negative part has expectation at most $1/e$ by $-x\ln x\le1/e$ on $[0,1]$, applied with $x=t^d p_i$ and divided by $t^d$. The upper tail beyond $d/50$ therefore has mass at most $50(10^{-4}d+1/e)/d$, and the lower tail has mass at most $e^{-d/50}$. In particular there are at least $t^d e^{-d/50}/2$ such classes.

## The first crossing for a nearby pair

Fix a pair from (8). For $1\le l\le h$ put $t=a^l$, $u=b^l$. Partition the first copy of $B$ in $u\cdot B+t\cdot B$ modulo $tO$ and the second modulo $uO$. Distinct pairs of classes yield disjoint outputs by coprimality. For each pair of good classes the number of outputs is $|X+Y|$ in (6), since subtraction of the representatives and division by $tu$ is injective. Thus

~~~math
 \begin{aligned}
  |u\cdot B+t\cdot B|
     &\ge \frac{(tu)^d}{4}\,e^{-2d/50}
                \exp(S-d/50-o(d))(1/t+1/u)^d,
  \\ f(l)&\ge d\ln(t+u)-3d/50-o(d)
          \ge dl\ln a+d/2 .
 \end{aligned}                                                        \tag{9}
~~~

The last step uses $l\ln(a/b)\ll h\ln Z/Z=o(1)$, so $\ln(1+(b/a)^l)=\ln2-o(1)$.

For the first crossing use the [two-coefficient estimate (2)](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#statement). Together with the [all-stride bound (1)](averaging-all-strides-to-bound-the-cyclotomic-correction.md#the-bound-at-the-first-crossing) on $\ln H_0$ it gives

~~~math
            f(l)=\min(S,dl\ln a)+O(\Omega)
                   \qquad(1\le l\le 2\lambda/\ln a).
~~~

In particular $m$ exists, $N\sim\lambda/\ln a$ and $Nd\ln a\ge S-O(\Omega)$ by the bound at $m$. As $f(N)\le S$, for $l\le h$,

~~~math
      f(l)-\frac lN f(N)\ge d/2-O(h\Omega/N)\ge d/3 .
~~~

Here $h\asymp Nd/\Omega$ and $h\Omega/N\ll d/C$. Increase $C$ once to ensure this bound and $h+1\le N/16$. This proves (2).

Finally $f$ is subadditive by central symmetry and the Ruzsa triangle inequality with automorphism $a/b$. Apply the [trimmed Abel inequality (9)](a-strict-lower-bound-at-the-four-digit-crossing.md#trimming-both-ends-of-a-subadditive-profile) at $h+1$. The differences of the paired weights $z^{l-1}-z^{N-l-1}$ are bounded below by an absolute positive constant through $h$. Consequently $NA_N\gg hd$, proving (1).

For the upper estimate one must allow for crossing the target in a single step of size $d\ln a$. Applying the two-coefficient formula at $m-1$ gives $(N-2)d\ln a\le S+O(\Omega)$, while the bound at $m$ gives $f(N)=S+O(\Omega)$. Therefore

~~~math
     f(l)-\frac lN f(N)
         \le \frac lN (Nd\ln a-S)+O(\Omega)
         \le 2d\ln a+O(\Omega),\qquad
                   A_N\ll \Omega+d\ln a .
~~~

The lower proof uses only the other side of the crossing estimate. The upper estimate allows the lower bound in (1), leaving uniform exponential growth open.
