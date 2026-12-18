# The height at which modular duplication detects an ordinary score omission

Let $G_m$ be the minimum of $2^{\deg P}\lVert P^{[m]}\rVert_1$ over minimal polynomials of nontorsion algebraic units. The roots in $P^{[m]}$ are the $`m`$th powers of the roots of $P$, retaining multiplicities. At a log threshold $0<s\le\ln2$ retain the odd indices $m$ for which $G_m\ge e^{sm}$ in a set $S$. Put
~~~math
 U(t)=t^{-1}\prod_{m\in S}(1-t^m)^{24},\qquad
 R(t)=\frac{(U(t)+16)^3 U(t^2)^2}{U(t)(U(t^2)+256)^3},\qquad t=e^{-1/W}.
~~~
The full odd selector gives $R(t)=1$ at every height $W>0$ by the level-two modular parametrization. If there is a first missing odd index $M$, every odd index below $M$ survives and every index at least $2M$ is absent. [Arithmetic selector and modular duplication](the-error-in-modular-duplication-at-two-fixed-nomes.md)

**Transition in height.** For each fixed $\epsilon>0$, uniformly over thresholds with finite $M\to\infty$ and heights $W\to\infty$,
~~~math
 \begin{aligned}
 R(e^{-1/W})&=1+o(1) &&\text{if }W\le M/\ln M,

 \\ R(e^{-1/W})&=o(1) &&\text{if }W\ge(1+\epsilon)M/\ln M .
 \end{aligned}                                                       \tag{1}
~~~
In particular the transition to any fixed ratio $0<\eta<1$ takes place at $(1+o(1))M/\ln M$. For the assertion about the *first* crossing as height increases, the estimate below also gives uniform convergence to one for smaller bounded heights. The previous sufficient height was $16M$.

There is a finer profile when some winner at $M$ has degree $d\ge(\ln M)^{2+\rho}$ for a fixed $\rho>0$. For every fixed real $y$, at $W=M/(\ln M-\ln\ln M+y)$ one has
~~~math
                        R(e^{-1/W})\ \longrightarrow\ \exp(-12e^{-y}).
                                                                        \tag{2}
~~~
As $\sigma\downarrow0$, all thresholds in $[\sigma,2\sigma]$ outside a subset of length $O(\exp(-c\sigma^{-1/3}))$ satisfy either the full-selector identity or the degree condition for (2), with any prescribed fixed $\rho$. This estimate uses only one exceptional interval for each degree.

## Omissions forced by the minimizing polynomial

Fix $0<\gamma<1/4$. A fixed positive fraction, depending only on $\gamma$, of the integers in $[(1+\gamma)M,(1+2\gamma)M]$ are missing **odd** indices for every sufficiently large finite $M$. To see this first suppose the winning degree tends to infinity. Take a winner $P$ at $M$, put $H=\ln M(P)$ with $M(P)$ denoting Mahler measure, and write $E_m=\ln\lVert P^{[m]}\rVert_1-mH$. Since $E_M\ge0$ and $M(s-H)>d\ln2$, we have $H<\ln2$, $d\le M$ and
~~~math
        E_m/d\ge (m/M-1)\ln2\qquad(m\ge M,\ m\in S).                \tag{3}
~~~
On every interval of length $V$ the integer-index estimate for the conjugate powers gives, for each $\xi>0$,
~~~math
              \frac1V\sum_{m\in I}(E_m/d)^2
                    \ll_\xi d^\xi(d^{-1}+V^{-1}).                   \tag{4}
~~~
For clarity, the estimate on all integers comes before the prime restriction. In the notation of the cited proof, $b_j=|s_j|^2$ for the normalized power sums of the reflected roots, and $\sum_{j\le 2d^3} b_j/j\ll\ln(2d)/d$. The bound for $E_m/d$ uses $\sum_{k\le d^2}|s_{km}|/k$ and an additive $O(\ln(2d)/d)$. Cauchy–Schwarz costs a logarithm on squaring. For $B=\min(d,V)$ the shifted Fejér bound on the average of $b_{km}$ is $O(B^{-1}(1+\sum_{h\le2B}b_{kh}))$. After weighting by $1/k$, the coefficient of $b_j$ in the double sum including $B^{-1}$ is at most $2\tau(j)/j$. The divisor bound and absorption of the logarithms prove (4). Taking $V\asymp_\gamma M$ proves that all but $o(M)$ sites in this interval fail (3). [Mean-square argument on intervals of integers](the-first-prime-hecke-coefficient-after-a-drop-in-the-ordinary-scores.md#intervals-with-moderately-large-starting-point)

For bounded degrees there are only finitely many possible $P$, by their bounded measure. Fix one. The normalized coefficients of $e^{-mH}P^{[m]}$, up to an overall scalar of modulus one, approach the coefficients of
~~~math
              X^{a}\prod_{|z_i|=1}(X-z_i^m),\qquad
                 a=\#\{i:|z_i|<1\},
~~~
uniformly as $m\to\infty$. Factor out $-z_i^m$ at every expanding root and use the finite product. The limiting polynomial is monic and its coefficient norm is bounded below by one. Its log coefficient norm depends uniformly continuously on the unit phases. There is a fixed neighborhood of the identity in the torus of these phases such that an even $j$ with $(z_i^j)_i$ in this neighborhood satisfies $E_{M+j}<E_M+\tfrac12\gamma d\ln2$ for all large $M$. These even $j$ have bounded gaps. Indeed the orbit of the squared rotation is dense in its compact orbit closure, and finitely many translates of the neighborhood cover that closure. For $\gamma M\le j\le2\gamma M$ one has $j(s-H)>\gamma d\ln2$. The strict omission inequality at $M$ therefore persists at every such return. Combining the fixed-polynomial argument with (3)–(4) for all sufficiently large degrees proves the claimed uniform positive fraction.

## Measuring the missing Euler factors

With $B(t)$ the full odd product and $l(v)=-\ln(1-v)$, set
~~~math
   \delta(t)=\ln (U(t)/B(t))=24\sum_{m\ {\rm odd},\,m\notin S} l(t^m).
~~~
The log derivatives in the positive coordinate of the two rational functions $g(u)=(u+16)^3/u$ and $f(v)=(v+256)^3/v^2$ have absolute values at most two. The benchmark satisfies $g(B(t))=f(B(t^2))$. Consequently $|\ln R(t)|\le 4\delta(t)$ and $\delta(t^2)\le t^M\delta(t)$. For $t^M\le1/2$ summing the geometric tail gives $\delta(t)\ll(1+W)e^{-M/W}$. This proves the first part of (1).

If $t\ge1/2$ and $t^M\le8/13$, the proof of the unique real crossing gives $\ln R(t)\le-c_0\delta(t)$ with absolute $c_0>0$. Indeed $U(t)\le2^{-23}$ from the first index, and $2l(v^2)\le(1-1/442)l(v)$ on $0\le v\le8/13$. The log derivative of $g$ is $-1+3u/(u+16)$ and that of $f$ is at least $-2$. For $W\ge(1+\epsilon)M/\ln M$, choose $2\gamma<\epsilon$ in the preceding section. Its missing indices give $\delta(t)\gg_\gamma M e^{-(1+2\gamma)M/W}\to\infty$. In the other range $t^M>8/13$, the same crossing proof groups the indices through $2M$ and gives
~~~math
 R(t)\ll\left[(7/10)(2205/2197)(32/27)^2\right]^{24\lfloor (M-1)/4\rfloor}.
~~~
The bracket is strictly below one. This proves (1) without requiring monotonicity of the ratio. [Derivative and grouped factor estimates](the-error-in-modular-duplication-at-two-fixed-nomes.md#the-unique-real-solution-after-an-omission)

At the scale in (2), fix $0<a<b<\infty$. On $[M+aW,M+bW]$ equation (3) requires $E_m/d\gg_a1/\ln M$ for each surviving index. With $V\asymp_{a,b} W$, the right hand side of (4) times $(\ln M)^2$ tends to zero if $\xi>0$ is sufficiently small in terms of $\rho$, since $d\le M$. Thus $o_{a,b}(W)$ of these sites survive. Relative to $We^{-M/W}$ the Euler weights of the first $aW$ sites cost $O(a+W^{-1})$ and those past $bW$ cost $O(e^{-b})$. Letting $a\downarrow0$ and $b\to\infty$, the missing weights have the same leading sum as all odd indices at least $M$. Since $We^{-M/W}\to e^{-y}$, the expansion $l(v)=v+O(v^2)$ gives
~~~math
                \delta(t)\to12e^{-y},\qquad \delta(t^2)\to0.
~~~
The factor $1-t$ present in both $U(t)$ and $B(t)$ forces both to tend to zero. The logarithmic derivative of $g$ tends uniformly to $-1$ between these two values. The bounded derivative of $f$ and the benchmark identity now give (2).

## Exceptional thresholds

Let $H_d$ be the minimum log measure of a nontorsion unit of degree exactly $d$ when this degree occurs. Bounded degree and measure imply finiteness in any fixed range. A winner of degree $d$ at an omission has $H_d<s$. At the preceding surviving odd index $M-2$, the candidate giving $H_d$ has score at most $4^d \exp((M-2)H_d)$. Thus
~~~math
             0\lt s-H_d\le\frac{2d\ln2}{M-2}.
~~~
If $M>d^3$, this constrains $s$ to a **single** interval of length $O(d^{-2})$ starting at $H_d$. For $s\le2\sigma$ sufficiently small the explicit Dobrowolski bound requires $\ln d\ge c\sigma^{-1/3}$ whenever $H_d<s$. Summing the exceptional lengths from that degree onwards costs $O(\exp(-c'\sigma^{-1/3}))$. At every remaining threshold giving an omission, $M\le d^3$ and $d$ tends to infinity uniformly as $\sigma\downarrow0$. This implies the hypothesis in (2). [Explicit degree bound at small measure](../2026-12-16/an-explicit-trillion-coefficient-prefix-at-an-ordinary-score-threshold.md)

## Ordinary supports certified by a value at this cusp

Fix $\eta\in(0,1)$ and $\epsilon\in(0,1)$. Uniformly for all sufficiently large $W$, if $R(e^{-1/W})\ge\eta$, then every odd $m\le (1-\epsilon)W\ln W$ survives. Otherwise $M\le (1-\epsilon)W\ln W$. Bounded $M$ forces $R\to0$ uniformly since only finitely many such selectors occur. For $M\to\infty$ the second implication of (1) applies since $(1-\epsilon)W\ln W/\ln((1-\epsilon)W\ln W)\sim(1-\epsilon)W$.

For a prime $p$ set $n=\lceil\log_2p\rceil$ and let $Y_n(x)$ count the ordinary subset sums of the first $n$ powers of $x$, assuming $\mathrm{ord}_p(x)\ge n$. The all-prime transfer from a single retained index, applied to the last odd $m$ below the certified bound, gives absolute $c,C>0$ such that for sufficiently small $s>0$ and sufficiently large $W,p$,
~~~math
       \ln Y_n(x)\ge n(s-Ce^{-c/s})
       \quad\text{if}\quad
       n\le c W\ln W\,\frac{(\ln(1/s))^{3/2}}{\sqrt{\ln\ln(1/s)}}
       \quad\text{and}\quad R(e^{-1/W})\ge\eta .
~~~
Here one may take $\epsilon=1/2$ to make $c$ absolute. At the log measure of the degree-ten benchmark the same certificate yields $Y_n(x)>e^{n/55}$ up to $n\le36(1-\epsilon)W\ln W$ for sufficiently large $W$, by retaining a slightly longer prefix to handle rounding. The earlier cusp estimate certified a prefix proportional to $W$. The growing factor $\ln W$ here uses the arithmetic recurrence of omissions beyond the first one. An independent lower bound for this ratio at a fixed positive threshold and unbounded heights remains open. [All-prime comparison at small thresholds](../2026-12-17/how-far-a-shorter-graeffe-score-controls-an-ordinary-prime-field-subset-sum.md) · [Explicit benchmark rate](../2026-12-17/ordinary-subset-growth-far-beyond-one-certified-score-width.md)

## A lower bound from one prime interval at the natural binary width

There is also a reverse implication using a count of primes at a prescribed width. Fix $0<\eta<1/4$ and $0<\epsilon<1$. For large $W$ take
~~~math
      n=\left\lceil\frac{(1+\epsilon)W(\ln W)^2}{2\ln2}\right\rceil,
        \qquad X=2^{n-1},\qquad b=\epsilon/16 .
~~~
For all sufficiently small thresholds $s>0$ (depending on $\eta,\epsilon$), the following alternative is uniform in $s,W$:

* $|\ln R(e^{-1/W})|\ll_\epsilon W^{-\epsilon/4}$, or
* at least $X^{1-\eta}$ different primes $X<p<2X$ admit $x$ of multiplicative order greater than $p^{1/2-\eta}$ with $\ln Y_n(x)/n\le s+W^{-b}$.

All counts in the second alternative use the first $\lceil\log_2p\rceil$ powers. In particular few primes with slow growth at this one width imply an explicit lower bound tending to one for the actual cusp ratio.

Set $K=(1+\epsilon/4)W\ln W$. If $M>K$, or the full selector persists, the geometric tail bound already gives the first alternative. Otherwise choose a first-omission winner of degree $d$, with $d\le sM/\ln2$, and a conjugate $\alpha$. Its distinct native binary values have the zonotope volume bound
~~~math
 Y_n(\alpha)\le 2^d (en/d)^{d/2} n^{d/2}\exp((n-1)H).
~~~
Here $n\ge d$ for large $W$. The omitted score is at least $2^d e^{MH}$. Writing $z=d/n$ and maximizing $z\ln(c/z)$ gives
~~~math
 \frac{\ln Y_n(\alpha)}n-s
     \le z\ln\!\left(\frac{2\sqrt{ed}\,2^{-n/M}}{z}\right)
     \le 2\sqrt{d/e}\,2^{-n/M}.
~~~
Since $d\le M\le K$, the last expression is $`O(\sqrt{\ln W}\, W^{-(1+\epsilon)/(2(1+\epsilon/4))+1/2})\le W^{-b}`$ eventually. Reduction cannot increase this native support. [Zonotope volume and the optimized power-of-two error](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md#volume-in-the-integral-power-basis)

For the prime count, put $D=(d+1)\ln(2n)$. Our bounds give $D/n\le C_\epsilon s+o(1)$, uniformly in all the other choices. We recall the uniform prime ideal estimate in the field of $\alpha$. If $n\ge C D$ for a sufficiently large absolute $C$ and $H\le1$, the interval $(X,2X)$ contains at least $X\exp(-C_1D)$ rational primes admitting a degree-one reduction of $\alpha$ of order greater than $`\sqrt p\,\exp(-C_1D)`$, with absolute $C_1$. Indeed the field discriminant satisfies $\ln|\mathrm{disc}(\mathbb Q(\alpha))|\le d\ln d+2dH$. In the effective prime ideal theorem, the relative error relative to the main term at each endpoint is bounded by a constant times $\exp(-c n/(d\ln(2d)))+\exp(-c\sqrt{n/d})$. The main term may be reduced by an exceptional real zero, but the difference on doubling the endpoint dominates a fixed fraction of either endpoint main term and the suppression is at worst $\exp(-C_2D)$. Thus a sufficiently large fixed $C$ suffices in the size condition. Removing higher residue degrees costs at most $O(d\sqrt X)$ ideals. The primes with order at most $T$ cost at most $(dT\ln2+HT(T+1)/2)/\ln X$ degree-one ideals by the norm of $\prod_{j\le T}(\alpha^j-1)$. Take $T=\sqrt{2X}\exp(-C_3D)$ and enlarge the constants to allow for at most $d$ ideals over a rational prime. These give the claimed bound with absolute constants. At $s$ sufficiently small it gives the second alternative, with a fixed positive margin in both exponents to absorb constants at the ends of the dyad. [Uniform prime ideal theorem, Thorner and Zaman](https://arxiv.org/abs/1803.02823) · [Exceptional zero and order estimates in the generating field](../2026-12-17/natural-prime-binary-counts-at-the-actual-winning-polynomial.md#counting-prime-ideals-while-allowing-an-exceptional-real-zero)
