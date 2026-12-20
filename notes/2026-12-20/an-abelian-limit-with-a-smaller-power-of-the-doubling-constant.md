# An Abelian limit with a smaller power of the doubling constant

Let $p$ be uniform among $n$-bit primes. For $x$ of order at least $n$ write $S$ for the ordinary subset sums of $1,x,\ldots,x^{n-1}$ at $p$, and let $jS$ denote $j$ copies added together. Put

~~~math
       v=\frac{\ln |S|}{n},\qquad K=\frac{|2S|}{|S|},\qquad \ell=\ln K .
~~~

Use all $x$ with $v\le u$ where $0<u\le(\ln2)/68$. Define

~~~math
 \begin{aligned}
          J&=\min\left(16\ell,\ \max\left(\ell,
                  \ \mathop{\mathrm{round}}\left(\log_2
                           \frac{|(2n)S|}{|nS|}\right)\right)\right),
       \\ g(t)&=\frac{t\ln\ln(16+t)}{\ln(2+t)},\qquad
          W=\exp(-v g(J)).
 \end{aligned}
~~~

The clipping ensures that $J$ stays comparable to $\ln K$. In particular $W=K^{-\theta}$ with $\theta=o(v)$ as $K\to\infty$, uniformly in the remaining data. This addresses the counting restriction at the end of the [previous width average](ordinary-overlaps-averaged-over-width.md#letting-the-original-support-choose-the-power).

For the overlap one only uses the distinct ordinary sums. Put

~~~math
       F_n(z)=\sum_{m=0}^{\lfloor n/4\rfloor} z^m
             \left(e^{-um}+\mathbb E_p\sum_x W
                                  \frac{|S\cap x^m S|}{|S|}\right).
~~~

The geometric term supplies a positive baseline. One may maximize the intersection over translations of $x^m S$.

## The limit and its logarithmic size

For every sufficiently small fixed $u>0$ the following limit holds uniformly on $|z|\le1$ together with each fixed order of differentiation, over arbitrary intervals $I$ of bit lengths $n\ge2$ with $|I|\to\infty$,

~~~math
 \boxed{\displaystyle
    \frac1{|I|}\sum_{n\in I}F_n(z)\longrightarrow F(z)
       =\frac1{1-e^{-u}z}
          +\sum_{P:H_P\lt u}\frac{\exp(-H_Pg(d_P))}{1-e^{-H_P}z}.}    \tag{1}
~~~

Here $P$ runs over monic irreducible nontorsion unit polynomials, $H_P=\ln M(P)$ and $d_P=\deg P$. No subsequence is required. The smallness condition on $u$ is only used to make the clipped degree exact at fixed polynomials.

Put $c_m=[z^m]F(z)$. Then

~~~math
 \boxed{\displaystyle
     -\ln c_m\sim L_m=\min\left(um,
             \ \inf_{P:H_P\lt u} H_P\big(m+g(d_P)\big)\right)
                       \quad(m\to\infty).}                           \tag{2}
~~~

The degree cost in (2) is $o(d_P H_P)$. The factor $\ln\ln(16+t)$ in $g$ can grow arbitrarily slowly instead, as long as its replacement is positive, nondecreasing, tends to infinity and is $o(\ln t)$. For the limit (1) alone it can even be a sufficiently large absolute constant.

## A bound for all derivatives at every prime

The [overlap and degree bounds (1)](iteration-of-one-binary-overlap-at-every-prime.md#a-bound-for-the-original-binary-set) give a polynomial witness for each $x$, with degree $d$ and log measure $H$, such that

~~~math
        H\lt v,\qquad d\le16\ell,\qquad
        \rho_m=\max_y\frac{|S\cap(y+x^m S)|}{|S|}
                  \le\min(1,\exp(5\ell-mH))                         \tag{3}
~~~

through $m\le n/4$. We may fix one choice per multiplier. For each fixed nonnegative integer $j$,

~~~math
      \sum_{0\le m\le n/4}(1+m)^j\rho_m
                          \ll_j ((1+\ell)/H)^{j+1}.
~~~

Split at $10\ell/H$ and use $e^{-mH/2}$ thereafter. By Dobrowolski, $H\gg 1/\ln^3(2d)$. Consequently, for large $d$, multiplying the last bound by $W$ gives at most

~~~math
              \exp\left(-A_d\,\frac{dH}{\ln(2d)}\right),             \tag{4}
~~~

where $A_d\to\infty$. Indeed $J\ge\ell\ge d/16$, and the logarithm of the polynomial factor is $O_j(\ln(2+\ell))$. It is absorbed by half of $H g(J)$ uniformly in $\ell\ge d/16$. Use the increase of $t/\ln(2+t)$ and the diverging numerator factor at $d/16$ on the other half.

Let $N_d(t)$ count eligible polynomials of degree $d$ and $H_P\le t$, weighted by $d$ to allow all their reductions at one prime. The [linear height estimate](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md) gives

~~~math
              N_d(t)\le \exp(Ct d/\ln(2d))\qquad(0\le t\le u).
~~~

For any $B\ge 2C+1$, put $b=d/\ln(2d)$ and $l_d=c/\ln^3(2d)$ for a small absolute $c>0$ so $N_d(t)=0$ below $l_d$. Partial summation gives

~~~math
       \int_{(0,u]} e^{-Bbt}\,dN_d(t)
          \le \left(1+\frac{B}{B-C}\right)e^{-(B-C)b l_d}.            \tag{5}
~~~

Indeed bound the endpoint separately and integrate $Bb e^{-(B-C)bt}$ from $l_d$ to infinity. Equations (4) and (5) give an all-prime bound

~~~math
       \sum_{x:\ d\ge D} W\sum_{0\le m\le n/4}(1+m)^j\rho_m
            \ll_j \exp\!\left(-c'\frac{D}{\ln^4(2D)}\right)           \tag{6}
~~~

for an absolute $c'>0$. To sum over degrees use half the exponent for summability and eventual monotonicity on the other half. Bounded degrees cost a fixed amount by (3), positivity of $H$ on the finite list, and the decay of $W$ as $\ell$ grows. This proof also works for $g(t)=A t/\ln(2+t)$ with $A$ a sufficiently large absolute constant, since then the coefficient in (4) can be taken above $2C+1$.

## Passing to the width limit

Fix a polynomial $P$ with $H_P<u$. At all its scalar reductions for sufficiently large widths we have $v\to H_P$ and the ordinary doubling constants and overlaps agree with their native values, by the [fixed-unit estimates and norm comparison](ordinary-overlaps-averaged-over-width.md#recovering-the-overlaps). Orders exceed $n$ eventually by the norm bounds for powers minus one. Choose $u$ so small that the [fixed-unit doubling estimate (4)](the-degree-cost-of-an-ordinary-binary-overlap.md#the-ordinary-doubling-constant-for-all-signatures) gives

~~~math
           d_P/16<\ell\lt d_P
~~~

eventually for every such fixed $P$. This is possible since the lower limit of $\ell/d_P$ is at least $\ln2$ and the upper limit is at most $\ln2+O(H_P^{1/3})$ with an absolute constant. The starting width can depend on $P$.

In particular $K\le n^{1/32}$ eventually. The [repeated-set comparison (5)–(7)](the-resolvent-of-two-repeated-subset-sums.md#reading-the-degree-by-doubling) then gives the rounded degree $d_P$ exactly. The clipping is inactive, so $W\to e^{-H_Pg(d_P)}$. The mean number of scalar reductions tends to one by the prime ideal theorem. The [ordinary overlap law (2)](ordinary-overlaps-averaged-over-width.md#the-overlap-law) gives convergence in width average with every fixed polynomial weight in $m$, including for the translated overlap. Its exponentially decreasing majorant for a fixed polynomial also allows truncation at $n/4$.

Sum first over a fixed finite list through degree $D-1$. Its distinct polynomials have disjoint reductions eventually by resultants, and all their reductions are retained because $H_P<u$. Any remaining multiplier must have a witness of degree at least $D$ by (3). Equation (6) removes the tail uniformly for each fixed derivative. This proves (1).

## How much the multiplicity costs

Each term of $c_m$ is at most $e^{-L_m}$ and $c_m\ge e^{-L_m}$. We have $L_m\to\infty$, since $H_Pg(d_P)$ tends to infinity with degree by Dobrowolski and every bounded degree gives a finite list with positive measures. For any fixed $0<\epsilon<1$,

~~~math
       c_m\le e^{-(1-\epsilon)L_m}
                 \left(1+\sum_{H_P\lt u} e^{-\epsilon H_Pg(d_P)}\right).
~~~

The last sum converges by (5), as the extra factor in the numerator of $g$ tends to infinity. Letting $\epsilon$ decrease to zero proves (2).

## The remaining analytic question

Let $h_0$ be the minimum of $u$ and the infimum of positive log measures of algebraic units. Smoothness in (1) holds unconditionally. With $D_k=F^{(k)}(1)/k!$,

~~~math
                   \lim_{k\to\infty}\frac{D_{k+1}}{D_k}
                          =\frac1{e^{h_0}-1},                         \tag{7}
~~~

allowing infinity. In fact $D_k$ is the $`k`$th moment of a positive measure with an atom at $1/(e^H-1)$ for every summand of (1), including the baseline. Its mass is the numerator divided by $1-e^{-H}$. The ratios increase by Cauchy–Schwarz, and $D_k^{1/k}$ tends to the supremum of the support by comparison with each atom and with the total mass when the support is bounded. This gives (7) by geometric averaging.

Thus a finite bound for the ratios in (7), or analyticity of the limit at one, would prove the gap. Each finite width limit used here precedes the large derivative order limit. The argument controls every fixed derivative without proving the uniform bound in (7).
