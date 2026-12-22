# A balanced cut in the graph of samples

Consider a graph whose vertices are sets of positions. A step exchanges one position. We prove a threshold for the exponential rate of the smallest balanced cut under a weighting by ordinary subset counts.

If uniform exponential growth fails, there is a width where half the weight lies near zero normalized loss and the other half stays a fixed distance from zero. The intermediate losses have exponentially small weight. This gives a test by a graph Laplacian, a variance test and a test by complex zeros.

## The graph and the open inequality

Take an $n$-bit prime $p$, $x$ of order at least $n$, $`m=\lfloor\log_2 n\rfloor`$ and $k=2m$. For fixed integer $D\ge2$ let $Dk\le W\le2Dk$ be any integer. The vertices are the $k$-sets of $[0,W)$. Write

~~~math
 Y_A=\#\left\{\sum_{i\in J}x^i\bmod p:J\subseteq A\right\},\qquad
 Z(T)=\binom km^{-1}\sum_{A\subseteq T,\ |A|=m}Y_A,\qquad
 X(T)=\frac1k\ln\frac{2^m}{Z(T)} .
~~~

Put $L=\ln2$ and $h=L/2$, so $0\le X\le h$. Write $U$ for uniform measure on vertices and $`\nu_q`$ for the law proportional to $e^{qkX}$ against $U$. From $T$ propose a uniformly random neighbor $S$ differing by one swap, then accept with probability

~~~math
                 \min(1,(Z(T)/Z(S))^q).
~~~

Otherwise stay put. This reversible walk has stationary law $`\nu_q`$. Each acceptance probability is at least $2^{-q}$ for $q\ge0$, because a one-site exchange changes each paired inner count by at most a factor of two. Let $`Q_q(A,A^c)`$ denote the stationary probability of crossing from $A$ to its complement in one step. Set

~~~math
 b_q=\min_{1/3\le\nu_q(A)\le2/3}Q_q(A,A^c),\qquad
 \lambda_q=\min_{\mathop{\mathrm{Var}}_{\nu_q} f>0}
             \frac{\mathbb E_{\rm stat}(f(T')-f(T))^2}
                    {2\mathop{\mathrm{Var}}_{\nu_q} f}.
~~~

In the energy $T'$ denotes the actual next state, including a possible rejection. Use $`b_q=1`$ for an empty minimum. Write $`q_*`$ for the positive root of $(2/3)^q=1-qh$.

**Theorem.** Uniform exponential growth means $`Y_{[0,n)}\ge e^{cn}`$ for some absolute $c>0$ at all sufficiently large eligible inputs.

* Under uniform growth, for every fixed $q\ge0$,

~~~math
      \limsup_D\limsup_n\max_{p,x,W}\frac1k\ln(1/\lambda_q)=0 .
                                                                        \tag{1}
~~~

* If growth fails, for every fixed $`q_*<q\le1`$,

~~~math
      \liminf_D\liminf_n\max_{p,x,W}\frac1k\ln(1/b_q)>0.
                                                                        \tag{2}
~~~

* Unconditionally, when the inputs have a binary collision among the first $\lfloor\sqrt m\rfloor$ powers,

~~~math
      \limsup_D\limsup_n\max_{p,x,W}
             \max_{0\le q\le q_*}\frac1k\ln(1/b_q)=0.                \tag{3}
~~~

Use zero for an empty maximum in (3). The examples in (2) satisfy this collision condition. Testing the Rayleigh quotient on an indicator gives $`\lambda_q\le(9/2)b_q`$ for a balanced cut. Thus extending (3) to **one** fixed $q$ in $`(q_*,1]`$, even with both lower limits, would prove uniform growth. A subexponential lower bound on the spectral gap also suffices. The extension is open.

## Balanced cuts below the threshold

For the uniform swap walk,

~~~math
                 Q_0(A,A^c)\ge U(A)U(A^c)/k .                        \tag{4}
~~~

Indeed take independent uniform endpoints, and a uniform shortest swap path between them. Conditional on its length, each directed edge at any specified step is uniform by symmetry. The path has at most $k$ steps, and must cross from $A$ to $A^c$ if the endpoints fall on these respective sides.

Follow a diagonal with $D\to\infty$ and $n$ arbitrarily large at each fixed $D$, so $m\ge D$ and $\ln W=o(k)$. In (3) use the [short collision estimate](the-mean-square-bias-at-one-sample-size.md#the-vanishing-range) at $j=k$ and $\theta=1/2$. For $`B_0`$ as there, $`R=\ln(B_0/Z)`$ satisfies

~~~math
        R\ge-o(k)\quad\text{everywhere},\qquad
             \mathbb E_{\nu_q}R\le o(k)\quad(0\le q\le q_*).
~~~

All the estimates there use $W/k\to\infty$, $\ln W=o(k)$ and $W^2=o(n)$ on the diagonal. They hold for this whole width interval, with $W/k$ in place of $D$. Thus the normalized density $`e^{qR}/\mathbb E_U e^{qR}`$ is at least $e^{-o(k)}$ everywhere by Jensen under $`\nu_q`$ applied to $e^{-qR}$, and at most $e^{o(k)}$ on a set of $`\nu_q`$-mass tending to one. Each side of a balanced cut therefore has uniform mass at least $e^{-o(k)}$. Since each directed edge carries its uniform flow times the smaller endpoint density, (4) proves (3).

## Small sets and the full spectral gap

Suppose uniform growth holds. The [above-critical estimate (6)](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) gives $`\ln\mathbb E_U e^{akX}=o(k)`$ for each fixed $a>0$. The proof applies uniformly on these widths by the same diagonal argument. In particular $`\nu_q/U\ge e^{-o(k)}`$ everywhere for fixed $q$.

Suppose along a subsequence there is a nonempty $A$ with $`\nu_q(A)\le1/2`$ and $`Q_q(A,A^c)/\nu_q(A)\le e^{-\gamma k}`$ for some $\gamma>0$. We first prove

~~~math
                         U(A)\ge e^{-k(qL+o(1))}.                    \tag{5}
~~~

Draw from $`\nu_q`$ conditioned on $A$ and delete a uniform position to leave $S$. Let $b$ be the fraction of the $W-k+1$ completions of $S$ outside $A$. Replacing the deleted position by a uniform available position proposes either the original set or a uniform neighbor. The acceptance lower bound gives $\mathbb E b\le2^q e^{-\gamma k}$. Conditional on $S$, the last-site law restricted to allowed completions has weight ratio at most $2^q$ between any two of them. Its relative entropy against uniform on all completions is at most

~~~math
                         qL-\ln(1-b).
~~~

The expected second term tends to zero. For $b\le1/2$ it is at most $2b$ and otherwise at most $\ln W$, since at least one completion is allowed. By the [last-position entropy inequality](the-mean-square-bias-at-one-sample-size.md#how-the-last-position-controls-the-relative-entropy), applicable to any law ordered uniformly, the full relative entropy is at most $k(qL+o(1))$. It is at least $\ln(1/U(A))$, giving (5).

For any fixed $a>1$, Hölder's inequality gives

~~~math
         \nu_q(A)\le e^{o(k)} U(A)^{1-1/a}.
~~~

Using (5) then taking $a$ arbitrarily large shows $`\nu_q(A)\le e^{o(k)}U(A)`$. The same Hölder bound gives $U(A^c)\ge e^{-o(k)}$. Thus (4) and the pointwise lower bound on the density contradict the assumed exponential decay of the crossing probability divided by $`\nu_q(A)`$.

For completeness, if the minimum of this last ratio is $\phi$, then $`\lambda_q\ge\phi^2/2`$. For nonnegative $f$ supported on mass at most $1/2$, integrate the cut inequality over the level sets of $f^2$. It gives $`\mathbb E_{\rm stat}|f(T)^2-f(T')^2|\ge2\phi\mathbb E_{\nu_q}f^2`$. Apply Cauchy–Schwarz to the difference times the sum. For general $f$ subtract a median and apply the result to the positive and negative parts separately. Their energies sum to at most the original energy and their second moments sum to at least the variance. This proves the spectral gap estimate in (1), and $`\lambda_q\le2`$ gives the other direction.

## Two limiting values at one width

Fix $`q_*<q\le1`$. Suppose uniform growth fails. There is a number $u=u(q)>0$ depending only on $q$ with the following property. For every sequence $D\to\infty$ and bit lengths arbitrarily large at each fixed $D$ as specified below, we can choose inputs and a width $Dk\le W\le2Dk$ such that

~~~math
    \boxed{\displaystyle
        X\ \xrightarrow[\nu_q]{\rm law}\ \tfrac12\delta_0+\tfrac12\delta_u .}       \tag{6}
~~~

For each fixed $`0<\epsilon<u/2`$ the $`\nu_q`$-mass outside the two $\epsilon$-neighborhoods is at most $`\exp(-c_\epsilon k)`$ eventually, for some $`c_\epsilon>0`$.

Here are the parameters for $u$. In the [critical width calculation](the-two-maximizers-at-the-critical-width.md) put $g(t)=t-\ln\cosh t$ and take the maximum

~~~math
       P_\alpha(q)=\max_{v,\mu}
        \left\{\ln\int e^{qg(t)}\,d\mu+qv-q\alpha\int(t+v)\,d\mu\right\}
~~~

over $0\le v\le h$ and probability measures on $[-v,h-v]$. At the transition $`\alpha_c`$ the maximum is zero. Besides $`v=0,\mu=\delta_0`$ there is exactly one maximizing pair, with $\mu$ assigning mass $z$ to $h-v$ and $1-z$ to $-v$. Let $r$ be the mass at $h-v$ after tilting $\mu$ by $e^{qg}$. Then

~~~math
             u=\frac{D(r\Vert z)}q>0,\qquad
             D(r\Vert z)=r\ln(r/z)+(1-r)\ln((1-r)/(1-z)).
~~~

We have $`1<\alpha_c<2`$. For the upper bound, concavity of the $`q`$th power and the unit Lipschitz bound on $1+\tanh t$ give, with $`b=\int(t+v)\,d\mu`$,

~~~math
  \ln\int e^{qg(t)}\,d\mu+qv-q\alpha b
      \le q\left[-\ln\cosh v+
             \left(\frac1{1-\tanh v}-\alpha\right)b\right].
                                                                        \tag{7}
~~~

Indeed $e^{g(t)}=1+\tanh t$ and $\ln(1-\tanh v)+v=-\ln\cosh v$. The coefficient before subtracting $\alpha$ is at most $3/2$.

Choose the [attaining prime reductions](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#attaining-the-bound-if-growth-fails) with lifting units of log measure $H$ satisfying $DH\to h$. Given each $D$ and unit, take $n$ large enough for that construction at $2Dk$, for $d\ln(12Dk)=o(k)$ with $d$ the degree, and for a [short collision](two-harmonic-means-and-the-bias-of-one-extra-position.md#the-positive-obstruction-beyond-the-endpoint). The construction permits all sufficiently large bit lengths for each fixed unit with any prescribed positive error tolerance. All binary equalities are preserved at every width in our range. Write $\alpha(W)=WH/(kh)$. Its increments are $H/(kh)$ and the endpoint ratios tend to $1$ and $2$.

For any sequence of widths with $\alpha(W)\to\alpha>1$, the [tilted sample estimate](the-two-maximizers-at-the-critical-width.md#the-slopes-and-the-tilted-samples) puts exponentially small mass outside any fixed neighborhood of the slopes in $q$ of the maximizing objectives at $\alpha$. At $`\alpha_c`$ these slopes are $0,u$. For $`\alpha>\alpha_c`$ only zero remains. For $\alpha$ just below $`\alpha_c`$ all maximizing slopes exceed $3u/4$. Indeed the maximum is then positive, so (7) forces $v$ bounded away from zero uniformly as $`\alpha\uparrow\alpha_c`$. Compactness and uniqueness of the second maximizer at the transition give the assertion by continuity.

Fix $\eta>0$ small enough that the last assertion holds throughout $`[\alpha_c-\eta,\alpha_c)`$ and $`1<\alpha_c-\eta<\alpha_c+\eta<2`$. At the widths nearest the two ends of this interval the probability

~~~math
                          a_W=\nu_q\{X\ge u/2\}
~~~

tends to one and zero respectively. Increasing $W$ by one changes $`a_W`$ by $o(1)$ uniformly. Indeed the law at $W+1$ conditional on avoiding the new site is exactly the law at $W$. By counting swaps removing the new site, its inclusion probability is at most $2^q k/(W+1-k)$, which tends to zero.

Take the first width in this range where $`a_W\le1/2`$. Then $`a_W\to1/2`$, and $`\alpha(W)\to\alpha_c`$, since every other limit in the interval would force $`a_W\to0`$ or $1$ along a subsequence. The exponential concentration at $`\alpha_c`$ now proves (6) with the stated error outside fixed neighborhoods.

One swap changes $X$ by at most $L/k$. Hence the cut $`\{X\ge u/2\}`$ is balanced and crossing it requires starting in $[u/3,2u/3]$ for large $k$. This proves (2) by taking bit lengths following the inner lower limits. More explicitly, if the double lower limit were zero, we could choose $D\to\infty$ and arbitrarily large such bit lengths with the maximum tending to zero, contradicting the positive exponential rate just proved.

## Variance and complex zeros

Use the finite exponential sum

~~~math
                F_W(s)=\mathbb E_U (2^m/Z(T))^s,\qquad s\in\mathbb C ,
~~~

with powers defined by real logs. For the choices in (6),

~~~math
       \frac{F_W(q+\zeta/k)}{F_W(q)}
          =\mathbb E_{\nu_q}e^{\zeta X}
          \longrightarrow \frac{1+e^{u\zeta}}2 .
                                                                        \tag{8}
~~~

The convergence is uniform on compact subsets of the complex plane by boundedness of $X$ and the exponential series. Thus for each fixed integer $l$ there is a zero

~~~math
                      s_l=q+\frac{(2l+1)\pi i}{ku}+o(1/k).
~~~

Indeed the limiting zeros are simple. Apply Rouché's theorem on small circles around them and use uniform convergence away from the circles. In particular the distance from $q$ to the nearest zero times $k$ tends to $\pi/u$.

On the real line (6) gives

~~~math
            \frac{(\ln F_W)''(q)}{k^2}
                   =\mathop{\mathrm{Var}}_{\nu_q} X\longrightarrow u^2/4.
                                                                        \tag{9}
~~~

Under uniform growth the left side tends to zero uniformly at every fixed $q\ge0$ in the same iterated limits as (1). Indeed the moment bound used in (1) at $q+1$ forces $`\nu_q\{X\ge\epsilon\}\le e^{-\epsilon k+o(k)}`$. Then the ratio in (8) tends to one and the rescaled distance to the nearest zero tends to infinity, with distance infinite if there are no zeros.

For the short collision class both conclusions about variance and distance hold unconditionally through $`q_*`$ by (3)'s proof. In that proof $R/k$ tends to zero in probability under $`\nu_q`$ and is bounded. Center $X$ at $`\ln(2^m/B_0)/k`$ to get $R/k$. This changes neither the variance nor the zeros of the ratio in (8). Consequently, proving either of the following for any fixed $`q_*<q\le1`$ would suffice,

* a uniform upper bound strictly below $u(q)^2/4$ on the iterated lower limits of the maximum in (9),
* a uniform lower bound strictly above $\pi/u(q)$ on the iterated upper limits of the minimum rescaled distance.

Both tests can use just the short collision class. The second is a question about the finite generating function in a disk of radius proportional to $1/k$.
