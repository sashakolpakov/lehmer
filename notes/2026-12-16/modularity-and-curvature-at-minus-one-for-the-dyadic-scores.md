# Modularity and curvature at minus one for the dyadic scores

Let $m_h=64\cdot2^h$. For the minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[m]}$ have the $m$th powers of its roots, counted with multiplicity. Write $M(P)$ for Mahler measure, and set

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad
 a_h=\frac{\ln G_{m_h}}{m_h},\qquad
 H=\inf_P\ln M(P).
~~~

Here $a_h\downarrow H$. For any bounded sequence $s_h$ define its generating function on the unit disk by

~~~math
 w_m=\frac{1}{4^m m}\binom{2m-2}{m-1},\qquad
 \Phi_s(z)=\sum_{m\ge1}s_{\lfloor\log_2m\rfloor}w_m z^m .
~~~

The constant sequence $1$ gives $P(z)=(1-\sqrt{1-z})/2$. The coordinate used below is the argument $z$ of this series. In the modular parametrization it is $4W$.

## The sign of the second derivative detects the first drop

Take $s_h=1$ while the benchmark wins at width $m_h$ and $s_h=0$ after the first strict improvement. Write $J$ for the index of that improvement. The score inequalities give a single initial run of ones, with $J\ge3$ at a finite drop. The same reasoning applies to the bits $\mathbf1_{G_{m_h}\ge t^{m_h}}$ for a fixed $1<t<M(P_0)$, where $P_0$ is the degree-ten benchmark. At that threshold the run is infinite precisely when $H\ge\ln t$. [Dyadic score bits and their modular lift](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-dyadic-coefficients) · [Fixed thresholds and persistence](the-first-failure-of-the-three-isogeny-parity-at-a-dyadic-score-drop.md#the-first-three-changed-coefficients)

If there is no drop, $\Phi_s=P$ and $\Phi_s''(-1)=1/(16\sqrt2)$. At a finite drop put $N=2^J$. Then $\Phi_s(z)=\sum_{1\le m<N}w_mz^m$ and $\Phi_s''(-1)\le-1/16$. Indeed $m(m-1)w_m$ increases strictly for $m\ge2$, with consecutive ratio $(m-\tfrac12)/(m-1)$. At $-1$, pair the even term with the following odd term through $N-1$. The first pair contributes $-1/16$ and every further pair contributes strictly negatively. Thus proving convexity there for the actual series at any one of the fixed thresholds above would prove a positive gap.

The inflection point gives a scale for the drop. At any finite $J$ there is precisely one $0<r_N<1$ with $\Phi_s''(-r_N)=0$. As $N\to\infty$ through powers of two,

~~~math
 N(1-r_N)=\tfrac12\ln N+\ln\!\left(2\sqrt{2/\pi}\right)
                     +O\!\left((\ln N)^2/N\right).
~~~

In particular every fixed radius $r<1$ eventually gives positive curvature even among the finite-drop series. The sign at $-1$ separates them uniformly.

## One series with a modularity criterion for a positive gap

Use the unrestricted scores and set $b_h=1/\lceil1/a_h\rceil$. This rounding uses no chosen measure threshold. It satisfies $a_h/(1+a_h)\le b_h\le a_h$, so its relative error tends to zero if $H=0$. The following conditions are equivalent.

1. $H>0$.
2. The germ $\Phi_b(4W)$ at the Fourier cusp extends to a meromorphic modular function on $X_1(8)$.
3. $\Phi_b(z)$ has analytic continuation across some open arc of $|z|=1$.
4. For some sequence $r\uparrow1$, $\Phi_b''(-r)$ is bounded below.

In the positive-gap case $b_h$ eventually equals a positive constant $b_\infty$. The integers $\lceil1/a_h\rceil$ are then nondecreasing and bounded. Conversely, if $H=0$ these integers tend to infinity. Eventual constancy gives the global formula

~~~math
                \Phi_b(4W)=b_\infty V+Q(W)
~~~

with $Q$ a polynomial over $\mathbb Q$. Here $V=(\theta(\tau)-\theta(2\tau))/(2\theta(\tau))$, $W=V(1-V)$, and $P(4W)=V$ as germs. $V$ is meromorphic on $X_1(8)$ and $W$ on $X_0(8)$. The formula proves conditions 2–4 in this case. In the gapless case the first derivative still has a finite radial limit at $-1$, while $\Phi_b''(-r)\to-\infty$. [Level-eight parametrization](a-level-eight-modular-function-for-the-dyadic-first-drop.md#a-fixed-modular-curve-and-two-cusp-values)

The unrounded scores give a sufficient criterion at exactly the same point. If $\Phi_a''(-r)$ is bounded below along even one sequence $r\uparrow1$, then $H>0$. Bounded curvature of the unrestricted scores remains open.

## Why the curvature has a fixed sign of divergence

Let $s_h$ be any nonnegative decreasing sequence. Put $\delta_h=s_{h-1}-s_h$ for $h\ge1$. Let $T_N(z)=\sum_{m\ge N}w_mz^m$. On the open disk,

~~~math
 \Phi_s(z)=s_0P(z)-\sum_{h\ge1}\delta_h T_{2^h}(z).
~~~

The beta integral gives $w_m=\int_0^1 x^{m-1}\,d\mu(x)$, where $d\mu(x)=(2\pi)^{-1}\sqrt{(1-x)/x}\,dx$. Every boundary index $N=2^h$ in the sum is even. Consequently

~~~math
 T_N(-r)=\int_0^1 \frac{r^N x^{N-1}}{1+rx}\,d\mu(x).
~~~

For the second derivative in $r$ the integrand equals $r^{N-2}x^{N-1}/(1+rx)$ times
$N(N-1)-2Nu+2u^2$, where $u=rx/(1+rx)\in[0,1/2]$. This last factor is bounded above and below by positive absolute multiples of $N^2$ for every $N\ge2$. Since $w_N\sim1/(4\sqrt\pi N^{3/2})$, uniformly for $0<r<1$,

~~~math
       T_N''(-r)\asymp \sqrt N\,r^{N-2},
       \qquad |T_N'(-r)|\le Nw_N r^{N-1}.
~~~

The first derivative has a finite limit by dominated convergence and $\sum_h\delta_h<\infty$. For the second derivative, dominated convergence when the sum converges, and Fatou's lemma when it diverges, give

~~~math
 \begin{aligned}
 \lim_{r\uparrow1}\Phi_s''(-r)\text{ is finite}
    &\quad\Longleftrightarrow\quad \sum_{h\ge1}2^{h/2}\delta_h<\infty,\\
 \sum_{h\ge1}2^{h/2}\delta_h=\infty
    &\quad\Longrightarrow\quad \lim_{r\uparrow1}\Phi_s''(-r)=-\infty .
 \end{aligned}
~~~

In the convergent case $s_h-\lim s_j=o(2^{-h/2})$ by summing the weighted tail. For $s=a$ or $s=b$, the known lower bound $a_h\gg(\ln h/h)^3$ and the rounding inequality exclude this rate when $H=0$. This proves the curvature assertions. [Degree-height bound for the unrestricted scores](the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity)

For the inflection formula, take the single tail $T_N$ and $N\ge4$. Its radial second derivative is strictly increasing on $(0,1)$. After removing the positive factor $r^{N-3}x^{N-1}/(1+rx)$ from the third radial derivative, the remaining polynomial is

~~~math
 N(N-1)(N-2)-3N(N-1)u+6Nu^2-6u^3>0 .
~~~

The full curvature $P''(-r)=1/(8(1+r)^{3/2})$ decreases. The truncated curvature starts positive at $r=0$ and ends negative by the pairing above. For the asymptotic, the probability measure $x^{N-1}d\mu(x)/w_N$ has mean $1-O(1/N)$ by the beta integral. Uniformly on $0<r<1$ this yields

~~~math
 T_N''(-r)=\frac{r^{N-2}\sqrt N}{4\sqrt\pi(1+r)}(1+O(1/N)).
~~~

Equating this to $P''(-r_N)$ first gives $r_N=1-O(\ln N/N)$ and then the stated expansion by taking logarithms.

## The natural boundary in the gapless case

The curvature obstruction occurs at a dense set of points. Fix any root of unity $\xi\ne1$ of power-of-two order. All sufficiently large $N=2^h$ satisfy $\xi^N=1$. The radial second derivative of $T_N(r\xi)$ has the integral above with $u=r\xi x$ and with the factor

~~~math
 \frac{N(N-1)}{1-u}+\frac{2Nu}{(1-u)^2}+\frac{2u^2}{(1-u)^3}
~~~

in place of the rational factor for $-r$, after extracting $r^{N-2}x^{N-1}$. Since $|1-r\xi x|$ is bounded away from zero and $\Re(1/(1-u))\ge1/2$, its real part is at least $cN^2$ for all sufficiently large $N$ depending on $\xi$. Each of the finitely many earlier tails and $P$ is regular at $\xi$. Fatou's lemma now gives $\Re\,\partial_r^2\Phi_s(r\xi)\to-\infty$ if $\sum_h 2^{h/2}\delta_h$ diverges. Thus the gapless case has a natural boundary for both sets of weights.

The equivalence with modularity for the rounded weights also admits a proof using only the integrality lower bound $G_m\ge2$. Put $D_b(z)=\sum_{m\ge1} b_{\lfloor\log_2m\rfloor}z^m$. Its first difference is lacunary.

~~~math
 (1-z)D_b(z)=b_0z-\sum_{h\ge1}(b_{h-1}-b_h)z^{2^h}.
~~~

If $H=0$, infinitely many coefficients on the right are nonzero. At any such jump, writing $k_h=\lceil1/a_h\rceil$, the drop is at least $1/k_h^2$. Integrality gives $k_h=O(2^h)$, so these coefficients have $2^h$th roots tending to one and the lacunary series has radius one. Its nonzero exponents have successive ratios at least two. Hadamard's gap theorem makes the unit circle a natural boundary. The beta integral that inverts the Catalan weights transfers continuation of $\Phi_b$ on any open arc to continuation of $D_b$ on a smaller arc. This disproves condition 3 in the gapless case. If $\Phi_b(4W)$ were meromorphic modular on a finite-index subgroup, it would be algebraically dependent with $W$ on a common finite cover. Composing with the local inverse of $4W$ would make $\Phi_b$ algebraic in $z$, incompatible with this natural boundary. [Inverse beta integral and continuation](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-boundary-slope-before-taking-parities) · [Hadamard's gap theorem](https://encyclopediaofmath.org/wiki/Hadamard_theorem)

## How much negative curvature is necessary

There is a weaker sufficient condition than bounded curvature. Use either the raw scores or their reciprocal rounding, and write $D=\ln(1/(1-r))$. If $H=0$, then

~~~math
 \limsup_{r\uparrow1}
   \sqrt{1-r}\,\frac{D^4}{(\ln D)^3}\bigl(-\Phi_s''(-r)\bigr)
 \ \ge\ \frac{27}{32},\qquad s=a\ \text{or}\ b .
~~~

In particular any upper bound $-\Phi_a''(-r)=O((1-r)^{-1/2}D^{-4})$ near $r=1$ would prove a positive gap. For the rounded series the displayed limsup equals zero when $H>0$. Its two outcomes are therefore separated even at this weaker normalization.

For the proof put $r(v)=\exp(-e^{-v})$, $N_h=2^h$. The coefficient recurrence for $w_m$ gives a positive series

~~~math
 K_s(z)=z^2\bigl(\Phi_s'(z)/2-(1-z)\Phi_s''(z)\bigr)
       =\sum_{h\ge1}A_h z^{N_h},\qquad
 A_h=\frac{\sqrt{N_h}}{4\sqrt\pi}(1+O(1/N_h))\,\delta_h .
~~~

All exponents are even, so integration on the negative real radius has no cancellations. The contribution of a term to $\int_V^\infty e^{-v/2}K_s(-r(v))\,dv$ is exactly

~~~math
 \frac{A_h}{\sqrt{N_h}}\int_0^{N_h e^{-V}}u^{-1/2}e^{-u}\,du .
~~~

The full sum converges since $\sum\delta_h<\infty$. For $h\ge j=\lceil(V+\ln V)/\ln2\rceil$ the integral tends uniformly to $\sqrt\pi$. Under $H=0$ the sum of these $\delta_h$ is $s_{j-1}$. Both score choices satisfy $s_{j-1}\ge(9/4-o(1))(\ln V/V)^3$ by the degree-height estimate and $b_h/a_h\to1$. Also $\Phi_s'(-r)$ stays bounded. Solving for $-\Phi_s''(-r)$ gives

~~~math
 \int_V^\infty e^{-v/2}\bigl(-\Phi_s''(-r(v))\bigr)\,dv
 \ \ge\ (9/32-o(1))(\ln V/V)^3 .
~~~

Here the multiplier of $K_s$ is $1/(r^2(1+r))\ge1/2$ and the integral of the bounded derivative term is $O(e^{-V/2})$. Finally $\int_V^\infty(\ln v)^3 v^{-4}\,dv\sim(\ln V/V)^3/3$, $1-r(v)\sim e^{-v}$, and $D=v+o(1)$. Any limsup smaller than $27/32$ would contradict the last lower bound. [Exact coefficient identity for the score curvature](the-integral-of-the-catalan-score-curvature-at-the-level-eight-cusp.md#cancellation-of-the-slope)

## How close the first derivative already is

For either choice of scores let $E_s(u)=|\Phi_s'(-1+u)-\Phi_s'(-1)|$, using the radial boundary value. We have unconditionally

~~~math
 E_s(u)=o(\sqrt u),\qquad
 \sum_{j\ge1} 2^{j/2} E_s(2^{-j})<\infty .
~~~

A logarithmic gain at the same point would suffice. If on all sufficiently late dyadic scales $E_s(2^{-j})=O(2^{-j/2}j^{-4})$, then $H>0$. For the rounded series this estimate is equivalent to $H>0$, since in that case analyticity at $-1$ gives $E_b(u)=O(u)$. The stronger direction for the actual scores remains unproved.

Indeed the bounds for the first two derivatives of each tail give

~~~math
 \frac{E_s(u)}{\sqrt u}
 \le C_s\sqrt u+C\sum_{h\ge1}\delta_h
       \min\!\bigl((2^hu)^{1/2},(2^hu)^{-1/2}\bigr).
~~~

Dominated convergence gives the first assertion. At $u=2^{-j}$ the kernel is $2^{-|h-j|/2}$, whose sum in $j$ is uniformly bounded. Conversely, on $1-1/N\le r\le1$ for $N=2^j$, the radial second derivative of its tail is at least $c\sqrt N$. All other tail curvatures are nonnegative. Integrating on this interval and allowing $O_s(1/N)$ for the full Catalan term gives $\delta_j\le C\sqrt N\,E_s(1/N)+O_s(N^{-1/2})$. The proposed logarithmic gain therefore implies $\delta_j=O(j^{-4})$. Under $H=0$ summation would give $s_j=O(j^{-3})$, contradicting $s_j\gg(\ln j/j)^3$. This proof only needs the upper estimate along the specified dyadic radii.
