# The growth order of the winning-degree partition coefficients

For each monic irreducible polynomial $P$ of a nontorsion algebraic unit, let $P^{[m]}$ have as roots the $m$th powers of the roots of $P$, with multiplicities. At width $m$ minimize $2^{\deg P}\|P^{[m]}\|_1$, where the norm sums the absolute coefficients. Denote the minimum by $G_m$ and the least degree of a minimizer by $d_m$. Put $h=\inf_P\ln M(P)$ and define the integers

~~~math
 b_N=[q^N]\Pi(q),\qquad
 \Pi(q)=\prod_{m\ge1}(1-q^m)^{-d_m}.
~~~

They count partitions with $d_m$ colors for a part of size $m$. The upper order of their growth is given exactly by

~~~math
 \delta=\limsup_{m\to\infty}\frac{\ln d_m}{\ln m},\qquad
 \limsup_{N\to\infty}\frac{\ln\ln b_N}{\ln N}
       =\frac{1+\delta}{2+\delta},\qquad 0\le\delta\le1.               \tag{1}
~~~

Unconditionally $\ln b_N=o(N^{2/3})$. If $h=0$, then

~~~math
 \limsup_{N\to\infty}
 \frac{(\ln b_N)(\ln N)^{4/3}}{N^{2/3}\ln\ln N}
 \ \ge\ \frac{3^{4/3}\ln2}{5^{2/3}}\left(\frac9{14}\right)^{1/3}.     \tag{2}
~~~

Consequently an upper bound $\ln b_N=O(N^{2/3-\epsilon})$ for any fixed $\epsilon>0$ would prove a positive uniform gap. Even a little-oh bound at the scale in (2) would suffice. The degrees used here at dyadic widths can also be read as the sizes of explicitly defined multiplier classes in a finite cyclic group. [Dyadic finite cyclic construction](../2026-12-15/reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md)

## A block of winning degrees gives a single coefficient

Write $c=\ln2$ and $H_P=\ln M(P)$. The logarithm of the score of a degree-$d$ candidate lies strictly between $mH_P+cd$ and $mH_P+2cd$. In particular $\ln G_m/m\to h$ by testing each fixed candidate. The lower estimate on a minimizer gives $0\le c d_m/m\le(\ln G_m)/m-h$, hence $d_m=o(m)$. The same comparison at two widths shows that every winner of degree $e$ at $n\ge4m$ satisfies $e>2d_m/7$. Indeed if $P$ wins at $m$ and $Q$ at $n$, then $c(d_m-2e)<m(H_Q-H_P)$ and $n(H_Q-H_P)<c(2d_m-e)$. Eliminating the height difference gives $e>(n-2m)d_m/(2n-m)$ for $n>2m$, hence the bound. [Score comparisons](../2026-12-15/how-far-a-winning-graeffe-degree-can-fall-at-later-widths.md#comparison-by-the-exact-coefficient-loss)

Take $k=\lceil2d_m/7\rceil$. At each part size $4m,\ldots,5m-1$ use any subset of the first $k$ colors, taking each chosen colored part once. All $2^{mk}$ choices have total weight at most $N_m=5m^2k$. Fill the unused weight with ones of one fixed color. Removing these ones recovers the chosen parts, giving

~~~math
 \ln b_{N_m}\ge mk\ln2.                                                \tag{3}
~~~

Along a subsequence with $\ln d_m/\ln m\to\delta$, this proves the lower bound in (1), including $\delta=0$.

For the upper bound let $s>\delta$ and bound $d_m\le C_s m^s$. With $K(u)=-\ln(1-e^{-u})$, expansion in harmonics gives

~~~math
 \ln\Pi(e^{-t})\le C_s\sum_{j\ge1}\frac1j
                          \sum_{m\ge1}m^s e^{-mjt}
                   \ll_s t^{-1-s}.
~~~

Indeed $\sum_m m^s e^{-mu}\ll_s u^{-1-s}$ for $u>0$, by integral comparison for $u\le1$ and exponential decay for $u\ge1$. Since $b_N\le e^{Nt}\Pi(e^{-t})$, taking $t=N^{-1/(2+s)}$ proves the claimed upper order on letting $s\downarrow\delta$. With $d_m=o(m)$ the same split into a fixed head and an arbitrarily small multiple of the linear tail gives $\ln\Pi(e^{-t})=o(t^{-2})$. Set $t=\eta N^{-1/3}$ for fixed $\eta>0$, and then let $\eta\downarrow0$, to get $\ln b_N=o(N^{2/3})$.

If $h=0$, the dyadic degree estimate gives infinitely many $m=2^j$ with $d_m/m\ge a(\ln\ln m)^3/(\ln m)^4$ for each fixed $a<9/4$ with $a>0$. In particular $\ln N_m/\ln m\to3$ on this sequence. Dividing (3) by $N_m^{2/3}$ gives at least $5^{-2/3}(k/m)^{1/3}\ln2$. Inserting the degree estimate and letting $a\uparrow9/4$ proves (2). [Dyadic degree floor if the gap vanishes](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

## A local Mellin test for the product itself

The Mellin transform of the free energy of the partition product has the exact abscissa of absolute convergence $1+\delta$. It converges at $s=2$ unconditionally. Meromorphic continuation to a neighborhood of this one point would imply $h>0$.

Indeed for $\Re s>1+\delta$ we have

~~~math
 \mathcal F(s)=\int_0^\infty t^{s-1}\ln\Pi(e^{-t})\,dt
       =\Gamma(s)\zeta(s+1)\sum_{m\ge1}d_m m^{-s}.                    \tag{5}
~~~

The factorization follows by expanding the logarithm and integrating the exponentials. For every real $0<s<1+\delta$, the sum on $[4m,5m)$ is at least $c_s d_m m^{1-s}$. This is unbounded on an appropriate subsequence by the definition of $\delta$, also when $\delta=0$. Positivity gives the same abscissa for the integral.

For $2^j\le m<2^{j+1}$ the all-width comparison gives $d_m\le(7/2)d_{2^{j+3}}$. Also $G_{2r}\le2^{-d_r}G_r^2$ by evaluating the score at a width-$r$ minimizer and using $\|P^{[2r]}\|_1\le\|P^{[r]}\|_1^2$. Thus $(\ln2)d_r/(2r)\le (\ln G_r)/r-(\ln G_{2r})/(2r)$. Telescope at dyadic $r$ to get $\sum_j 2^{-j}d_{2^j}<\infty$. Summing the block bounds now gives $\sum_m d_m/m^2<\infty$, and monotone convergence gives (5) also at $s=2$.

To see why a local continuation suffices, divide by the analytic nonzero prefactor in (5) near two. The series for the resulting function has a finite limit from the right at two, so a meromorphic extension there is holomorphic. Taylor-expand it at $2+u$, with $u>0$ small enough that the Taylor disk reaches $2-u$. The terms evaluated to the left have the same sign. Interchanging the Taylor sum and the positive Dirichlet sum yields
$\sum_m d_m m^{-2-u}\exp(2u\ln m)=\sum_m d_m m^{-(2-u)}<\infty$.
The abscissa is therefore strictly smaller than two. Equation (1) now gives a power saving below $2/3$ for the partition coefficients, and (2) implies $h>0$. This uses local regularity only at the positive real cusp. Establishing that regularity for the actual product remains open.

In fact three finite one-sided derivatives of the Dirichlet factor at two would suffice. Write $T(L)=\sum_{\ln m\ge L}d_m/m^2$. Under $h=0$, the dyadic estimate $\sum_{j>k}d_{2^j}/2^j\ge(\ln G_{2^k})/(3\ln(2)\,2^k)$ and the height estimate $(\ln G_{2^k})/2^k\gg(\ln k/k)^3$ hold at every sufficiently large $k$. Each disjoint block $[4\cdot2^j,5\cdot2^j)$ contributes at least a fixed positive multiple of $d_{2^j}/2^j$ to the tail. Taking $k=\lceil L/\ln2\rceil$ gives $T(L)\gg(\ln L/L)^3$. For $0<u<1$ the positive normalized third difference of the Dirichlet factor at $2,2+u,2+2u,2+3u$ is consequently at least

~~~math
 \sum_m\frac{d_m}{m^2}
    \left(\frac{1-e^{-u\ln m}}u\right)^3
 \ \ge\ 3(1-e^{-1})^3\int_0^{1/u} L^2 T(L)\,dL
 \ \gg\ (\ln(1/u))^4.
~~~

Hence even $o((\ln(1/u))^4)$ for this normalized difference on a sequence $u\downarrow0$ would give the positive gap. A related third-difference estimate for the dyadic *score defects* uses a different Dirichlet series. [Dyadic tail and height estimates](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes) · [Score-defect Mellin comparison](../2026-12-15/a-third-mellin-difference-at-the-level-two-cusp.md)

## The exact square-root constant

If $h$ is attained, the degrees are bounded and have a Cesàro mean $\bar d$. In this case

~~~math
             \lim_{N\to\infty}\frac{\ln b_N}{\sqrt N}
                     =2\pi\sqrt{\bar d/6}.                             \tag{4}
~~~

If $h$ is unattained the left side tends to infinity. Thus the least benchmark degree ten gives $2\pi\sqrt{10/6}$ under persistence. After a first drop the liminf is at least $2\pi\sqrt{56/6}$. [Partition cusp limits, degree mean and first-drop alternatives](the-partition-product-of-the-least-winning-degrees.md#the-leading-term-at-the-positive-real-cusp)

For the coefficient argument, put $A=\zeta(2)\bar d$. The mean gives $\ln\Pi(e^{-t})\sim A/t$ and $\sum_m m d_m/(e^{mt}-1)\sim A/t^2$. The upper bound in (4) follows by taking $t=\sqrt{A/N}$. For the lower bound give each partition probability $e^{-tS}/\Pi(e^{-t})$, with $S$ its weight. Multiplicities of colored parts are independent geometric variables, so the mean of $S$ is the second sum above. Its variance is

~~~math
  \sum_m m^2 d_m\frac{e^{-mt}}{(1-e^{-mt})^2}=O(t^{-3}),
~~~

by boundedness of $d_m$ and by splitting at $m=1/t$. Fix $0<u<1/2$ and put $t=\sqrt{A/((1-u)N)}$. Then the probability that $(1-2u)N\le S\le N$ tends to one by Chebyshev's inequality. Padding with a fixed color of ones makes $b_j$ nondecreasing. Therefore $(N+1)b_N\ge \Pi(e^{-t})e^{(1-2u)Nt}\Pr((1-2u)N\le S\le N)$. Divide the logarithm by $\sqrt N$ and let $u\downarrow0$ to get (4). If $h$ is unattained, then $d_m\to\infty$. For every integer $J\ge1$ the bounded color sequence $\min(d_m,J)$ has mean $J$ and contributes a coefficientwise lower bound. Apply the proved estimate and let $J\to\infty$.

## A coefficient separating the two cases at a finite scale

Let $M$ be the first dyadic width from $64$ onward at which the degree-ten benchmark strictly loses. Put $T=\max(4096,\lceil17M/6\rceil)$. At every part size $m\ge T$ there are at least 56 colors by comparison with the same winner at $M$. For every $N$ with $\sqrt N\ge100T$,

~~~math
                       \ln b_N\ge 9.3\sqrt N .
~~~

Indeed select each of 56 colored parts at each size $m=T,\ldots,L=\lfloor\sqrt N/4\rfloor$ independently with probability $1/2$. The mean weight is at most $14L(L+1)\le0.9N$. Markov's inequality leaves at least a tenth of all the choices with weight at most $N$. Padding them with ones gives $\ln b_N\ge56(\ln2)(L-T+1)-\ln10\ge56(\ln2)(1/4-1/100)\sqrt N-\ln10$, which implies the claim in the stated range. The persistence constant in (4) is less than $8.12$. An independent upper bound below $9.3$ for $\ln b_N/\sqrt N$ on an unbounded sequence would therefore exclude any first drop. Applying (1) or (2) with exponent below $2/3$ addresses the weaker positive-gap question. The requisite upper bound for the actual coefficients remains open. [Onset of the 56-color tail](the-partition-product-of-the-least-winning-degrees.md#a-fixed-discrepancy-at-finite-height-after-the-first-drop)
