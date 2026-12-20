# An Abel sum and a Tauberian bound for cancellations in windows

We use one prime and one multiplier for an entire power series. There are two ingredients. An elementary identity recovers information on a whole interval of coefficients from a single value of the series. A uniform estimate at algebraic units gives the sharp alternative if uniform growth fails.

## One series of finite counts

Use an $m$-bit prime $p$ and a nonzero $x$ of order at least $m$ modulo $p$. For each $4\le b\le m$ put $j=\lceil m/b\rceil$. Draw $j$ independent uniform windows of $b$ consecutive positions on the cycle of $m$ positions and draw an independent uniform pair $L_i,R_i$ within each. Condition on $\sum_i x^{L_i}=\sum_i x^{R_i}\pmod p$, using representatives in $[0,m)$.

Let $C_b$ be the conditional probability of $L_1=R_1$ and $X_b=1/C_b$. These are ratios of integer counts. If $D_l$ is the unconditioned return probability with $l$ windows of length $b$ and $D_0=1$, deleting the first pair gives

~~~math
         C_b=\frac{D_{j-1}}{bD_j},\qquad X_b=b\frac{D_j}{D_{j-1}},
                         \qquad 1\le X_b\le b .
~~~

The bounds follow from $D_l=\mathbb E W^l$ with $0\le W\le1$ and $D_1=1/b$ by [Fourier inversion](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds). Define

~~~math
       F_{p,x}(z)=\sum_{b=4}^m X_b z^{b-4}
                   +\frac1{1-z}\sum_{b=4}^m C_b z^{b-4}.
~~~

The coefficient of $z^{b-4}$ for $4\le b\le m$ is $X_b+\sum_{i=4}^b C_i$. After that it stays at $\sum_{i=4}^m C_i$. For $0<t<1$ put

~~~math
   A(t)=\liminf_{m\to\infty}\inf_{p,x} t^{3/2} F_{p,x}(1-t).
~~~

**Theorem.** Uniform growth means at least $e^{cm}$ distinct binary subset sums of the first $m$ powers, starting at exponent zero, for some absolute $c>0$ on every sufficiently large eligible input. We have

~~~math
     \boxed{\displaystyle
        \lim_{t\downarrow0} A(t)=
          \begin{cases}
             +\infty &\text{if uniform growth holds},
             \\ 2 &\text{if uniform growth fails}.
          \end{cases}}                                                \tag{1}
~~~

In particular, a lower bound $2+\epsilon$ along **any** sequence $t\downarrow0$, with fixed $\epsilon>0$, would prove uniform growth. The input in the infimum may depend on $t$ and $m$, but is fixed for all $b$ in the series.

## A finite Tauberian estimate

Write $z=1-t$, $`u_b=\sqrt t\,X_b`$. At each input we have the identity

~~~math
 \boxed{\displaystyle
   E=t^{3/2}F_{p,x}(z)-2(1-z^{m-3})
       =t\sum_{b=4}^m z^{b-4}\frac{(u_b-1)^2}{u_b}\ge0 .}             \tag{2}
~~~

Indeed $u+1/u-2=(u-1)^2/u$. The finite geometric term matters if $tm$ is bounded. For $0<t\le1/2$ and any $L>0$ this gives

~~~math
   t\sum_{4\le b\le\min(m,L/t)}
            \left(|u_b-1|+|1/u_b-1|\right)
            \le 2e^{2L}\sqrt{E(E+2)}.                                 \tag{3}
~~~

Apply Cauchy–Schwarz with weights $t z^{b-4}$, splitting $|u_b-1|$ into $|u_b-1|/\sqrt{u_b}$ and $\sqrt{u_b}$, and likewise for the reciprocal. The weights in the displayed range are at least $te^{-2L}$. In particular, as $t\to0$ with $mt\to\infty$, approaching the minimum forces $C_b/\sqrt t\to1$ and $\sqrt t X_b\to1$ in mean absolute error on every interval $a/t\le b\le L/t$ with $0<a<L$. This controls all but a vanishing proportion of the entries on each such interval, without monotonicity.

There is a consequence directly for the coefficients $f_b=[z^{b-4}]F_{p,x}(z)$. Since

~~~math
          \sqrt t\,f_b=u_b+t\sum_{i=4}^b 1/u_i\qquad (4\le b\le m),
~~~

the profile at the minimum is affine. If $E\to0$, $t\to0$ and $mt\to\infty$, then for every fixed $L>0$,

~~~math
         t\sum_{4\le b\le L/t}
               \left|\sqrt t\,f_b-(1+bt)\right|\longrightarrow0.       \tag{4}
~~~

The prefix sums of the reciprocal errors are bounded uniformly by (3), and the missing first three terms cost $3t$. The sharp constant for the series therefore comes with a specific shape for its coefficients.

For (1), the limit inferior is at least two by (2). Under uniform growth, the [bound on consecutive return probabilities (5)](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds) gives $X_b\ll1$ uniformly, since $q/m$ there is bounded below. Thus $C_b\gg1$ and $A(t)\gg1/\sqrt t$. It remains to realize small $E$ if growth fails.

## The cancellation probability at every length

At a nontorsion algebraic unit $\beta$ of degree $d$ and log Mahler measure $H$, use equality at $\beta$ in place of the congruence. Suppose $H\to0$ and $4\le B\le m$ with

~~~math
                   B(d\ln(3m)+BH)=o(m).
~~~

We claim that uniformly for $4\le b\le B$,

~~~math
       \boxed{\displaystyle
          C_b=(1+o(1))\max(1/b,H),\qquad
          X_b=(1+o(1))\min(b,1/H).}                                   \tag{5}
~~~

This covers the transition at $bH=1$ and allows $B$ to grow arbitrarily fast in $1/H$ if $m$ is taken sufficiently large.

Let $z_i=\chi(\beta^i)$ for a Haar character $\chi$, and $W$ the spatial average of the squared moduli of the means of $z_i$ over windows of length $b$. Recall the [pressure bounds (3), (4), (6)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure) with pressure $P(s)$ and $\tau\sim H$. Put $a=j/(mH)$, $v=\min(1,a)$. We first show

~~~math
            \frac1j\ln D_j\ge \ln v-v/a-o(1).                         \tag{6}
~~~

Restrict all windows to lie in a prefix of $n=\lfloor vm\rfloor$ positions. The probability of this restriction is $((n-b+1)/m)^j$. Here $b/n=o(1)$ by the width hypothesis, using $b/(am)=bH/j$ if $a<1$. For fixed starts in the prefix the two lists are independent with identical sum distributions. At each embedding $z$ of $\beta$ a sum has magnitude at most $j\max(1,|z|^n)$. Subdividing the embedding coordinates into boxes of side $1/3$ bounds the number of distinct sums by $\exp(nH+O(d\ln(3m)))$, since two different sums have nonzero integer norm of their difference. Cauchy–Schwarz gives the reciprocal as a lower bound for the collision probability. This proves (6).

If $bH\to0$, (6) and log convexity give $1\ge D_j/D_{j-1}\ge D_j^{1/j}\to1$. For the other cases we will show there exists a positive $\sigma\sim H$ with

~~~math
                     \ln\mathbb E e^{m\sigma W}=o(j).                \tag{7}
~~~

It suffices to argue on subsequences where $bH$ has a positive finite or infinite limit.

### When the length is comparable with the reciprocal measure

Suppose $bH\to c\in(0,\infty)$. In the expansion of $W$ by differences of offsets the diagonal gives $1/b$. Each nonzero difference $h$ up to sign gives the average over $m$ positions of $\Re(z_{i+h}\bar z_i)$, with indices taken cyclically. Their nonnegative weights sum to $1-1/b$. Removing the cyclic convention costs at most $2b/m$ for each average. Without the convention each average has the law of $m^{-1}\sum_{i<m}\Re z_i$, since multiplication by $\beta^h-1$ for $h>0$ is injective and therefore preserves Haar measure under the dual map. Jensen over the weights and $P(H)=o(H)$ give

~~~math
              \ln\mathbb E e^{mH W}
                    \le mH/b+2bH+mP(H)=o(j).
~~~

This proves (7) with $\sigma=H$.

### When the length is much larger

Suppose $bH\to\infty$. Set $K=\lfloor m/b\rfloor$, $\delta=(bH)^{-1/2}$ and $\sigma=(1-\delta)\tau Kb/m\sim H$. As in the [disjoint window estimate](the-sharp-covering-threshold-for-one-pair-per-window.md#an-exponential-estimate-separating-three-sizes-of-window-mean), average over rotations of $K$ disjoint windows, and apply Jensen. In each such window of complex mean $C$ use the Gaussian integral for $\exp((1-\delta)\tau b |C|^2)$. For arbitrary linear couplings the log integral is bounded above by the sum of the pressures at their magnitudes. Hence the expectation in (7) is bounded by the $K$-th power of

~~~math
        J=\frac{\alpha}{\pi}\int_{\mathbb C}
           \exp\left(-\alpha|s|^2+bP(|s|)\right)d^2s,\qquad
                   \alpha=\frac{b}{4(1-\delta)\tau}.
~~~

We have $J=1+o(1)$. Indeed on $|s|\le\eta H$ the ratio $bP(|s|)/(\alpha|s|^2)$ is at most $\epsilon$ if $\eta>0$ is sufficiently small in terms of $\epsilon$ and $H$ sufficiently small, by the [small argument bound (4)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure). The contribution there is at most $1/(1-\epsilon)$. On the rest use $P(|s|)\le |s|^2/(4\tau)$, giving an upper bound $\delta^{-1}\exp(-\delta\alpha\eta^2H^2)=o(1)$ for fixed $\eta$. Since $J\ge1$, letting $\epsilon$ decrease to zero proves (7).

### Passing from the exponential bound to the ratio

Put $`\nu=W^j\,d\Pr/D_j`$ with $\Pr$ the Haar law. For $w=W/v>0$,

~~~math
     \ln W-m\sigma W/j
       =\ln v-v/a+\ln w+1-w+(1-v/a)(w-1)
                              +(1-\sigma/H)(v/a)w .
~~~

The penultimate term is nonpositive since either $v=a$ or $w\le1$. The last term is bounded above by $o(1)w$. Thus outside each fixed neighborhood of $w=1$ there is a fixed loss from $\ln v-v/a$, since $\ln w+1-w$ is strictly negative there and decreases linearly at infinity. Combining (6) and (7) gives exponentially small probability in $j$ for that complement under $\nu$.

The reciprocal also converges in mean. Indeed for $W<cv$ with fixed $0<c<e^{-2}$, the contribution to $v D_{j-1}/D_j$ is at most $v(cv)^{j-1}/D_j=o(1)$ by (6). On $W\ge cv$ use the concentration and boundedness of $v/W$. Hence $D_j/D_{j-1}\sim v$. Since $bv=\min(b,jb/(mH))$ and $jb/m=1+o(1)$, this proves (5). The subsequence argument works for any selection of lengths in the stated range, giving uniformity.

## One input attaining the Abel bound

Suppose uniform growth fails. For each small $t>0$ use the [power and prime construction](the-sharp-covering-threshold-for-one-pair-per-window.md#tuning-the-measure-and-passing-to-primes) to take a unit of log measure $H=\sqrt t+O(t)$ and arbitrarily large eligible primes at which every equation for these lengths lifts. Indeed all pairs of sums have at most $2m$ terms in total, so $d\ln(3m)+mH<\ln p$ suffices simultaneously. Put $B=\lceil t^{-2}\rceil$ and choose $m$ so large that $B(d\ln(3m)+BH)\le tm$. Thus (5) holds on the whole range up to $B$ as $t\downarrow0$.

* For $1/H\le b\le B$ we have $u_b=1+o(1)$ uniformly. The contribution to (2) from this range tends to zero.
* For $4\le b<1/H$ we have $u_b\asymp b\sqrt t$, so the contribution is $O(\sqrt t\ln(1/t))$ by summing $t(u_b+1/u_b)$.
* For $b>B$ use $1\le X_b\le b$. The contribution is bounded by $t\sum_{b>B}(1-t)^{b-4}(b\sqrt t+1/\sqrt t)=o(1)$ since $tB\ge1/t$.

This proves the upper bound in (1) because $m$ can exceed any prescribed threshold at each $t$.

In fact at these same inputs one can read off the Abel sums at every fixed multiple of the distance to one. For fixed $a>0$,

~~~math
      (at)^{3/2} F_{p,x}(1-at)\longrightarrow\sqrt a+1/\sqrt a .      \tag{8}
~~~

Repeat the three estimates with the geometric weights at $at$. On the middle range $`\sqrt{at}\,X_b\to\sqrt a`$ uniformly, and the total mass of those weights tends to one. Thus the minimum at $a=1$ has a prescribed dependence on the scale.

The open step is to exclude the small remainder in (2) uniformly for powers modulo primes. Nonnegativity alone permits it. The estimates show precisely what a fixed improvement in that inequality would imply.
