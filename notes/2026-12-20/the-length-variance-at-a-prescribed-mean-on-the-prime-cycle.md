# The length variance at a prescribed mean on the prime cycle

Consider the exponential generating function for equal sums of powers. We choose its argument by prescribing the mean length. If uniform growth fails, the variance divided by that very mean must tend to infinity. There is no maximization over a neighborhood of the argument. Both the target and the polynomial to be differentiated are given by finite counts at the input prime.

## The finite test

At an odd $n$-bit prime $p$ let $x$ have order at least $n$. For $1\le h\le n/2$ let $D_h$ be the probability that two uniform ordered disjoint $h$-sets of positions in $[0,n)$ give equal sums of the powers $x^i$ modulo $p$. Put

~~~math
             q=\min\{h\ge1:(2h)^{2h}D_h\ge(2h)!\}.
~~~

Use inputs with a finite crossing. Separately let $A_h$ be the number of **pairs of ordered lists**, each of length $h$ with repetitions allowed, with equal sums. Put $A_0=1$ and define

~~~math
       P(t)=\sum_{0\le 2h\le n}\frac{A_h}{(h!)^2}(t/2)^{2h},
       \qquad \mathcal D=t\frac{d}{dt}.
~~~

Weight $L=2h$ by its summand. The mean and variance of $L$ are $\mathcal D\ln P$ and $\mathcal D^2\ln P$. There is a unique $t>0$ with $\mathcal D\ln P(t)=q$ since the derivative in $\ln t$ is strictly positive and $0<q<2\lfloor n/2\rfloor$ for $n\ge3$.

**Theorem.** If uniform exponential growth of ordinary binary sums fails, there are eligible inputs with $q\to\infty$, $q/n\to0$ and

~~~math
     \boxed{\displaystyle
          t\sim 2q/n,\qquad
          \frac{\mathcal D^2\ln P(t)}q\longrightarrow\infty
                 \quad\text{at }\mathcal D\ln P(t)=q .}              \tag{1}
~~~

The same conclusion holds with target $2\theta q+O(1)$ for any fixed $0<\theta<1$. The variance can be divided by the target itself. Any finite list of such choices works on the same inputs. In particular the test at $q$ also works if we round $q$ to an even length.

Thus it suffices to prove, for some absolute $C,\delta>0$ at all sufficiently large eligible inputs with $q\le\delta n$, the **single inequality**

~~~math
                 t^2P''(t)\le (q^2-q+Cq)P(t)
                          \quad\text{where }tP'(t)=qP(t).           \tag{2}
~~~

This is a polynomial test over the rationals using one specified positive root. The uniform upper bound (2) is open. A sharp change in the slope of the pressure alone would give a large variance somewhere. The point of (1) is its prescribed argument.

## The infinite series and positivity

For the proof use a common prime and multiplier on several widths $m$ and write $A_{m,h}$ for the ordered counts on $[0,m)$. On the product of the prime cycle and the circle take independent uniform $\xi,\phi$, with $\phi$ in radians. Set

~~~math
 \begin{aligned}
     c_i&=\cos(2\pi\xi x^i/p+\phi),\qquad C_m=\sum_{i\lt m}c_i,
   \\ Z_m(t)&=\mathbb E e^{tC_m}
             =\sum_{h\ge0}\frac{A_{m,h}}{(h!)^2}(t/2)^{2h}.
 \end{aligned}
~~~

The integral in $\phi$ retains equal numbers of the two signs, and the average over $\xi$ imposes the modular equality. Write $\mathbb E_{m,t}$ for the exponential tilt and set $u_i=\mathbb E_{m,t}c_i$, $S_m(t)=\sum_{i<m}u_i$. In this note $S_m$ denotes this sum of expectations. Put $V_m(t)=\mathrm{Var}_{m,t} C_m$. For the infinite series the length statistics are

~~~math
      \mu_m(t)=t S_m(t),\qquad
      \mathcal D\mu_m(t)=\mu_m(t)+t^2 V_m(t).                       \tag{3}
~~~

All the $u_i$ are nonnegative by the nonnegative character expansion. All covariances of the $c_i$ are nonnegative, even under separate nonnegative weights at the sites. Indeed write two independent uniform group elements as $Y+W,Y-W$ for independent uniform $Y,W$, possible since doubling is onto. The product of the exponential weights is $\exp(2\sum_i t_i c_i(Y)c_i(W))$. Each difference of cosines at a site is minus twice the product of the sines there. Expanding the exponential in the two-copy covariance identity gives a sum of nonnegative multiples of squares of real integrals. Thus increasing any weight increases each mean weakly.

Translation of the sites preserves the uniform joint law. Consequently

~~~math
          S_{m+1}(t)\ge S_m(t)+\max_{i\lt m}u_i .                        \tag{4}
~~~

For an index $j$ attaining the maximum, cover sites before $j$ by the old interval and sites after $j$ by the old interval shifted by one. Each mean dominates its old counterpart. The remaining site $j$ has mean at least $u_j$. This extra site is important when the profile of the means is far from constant.

## Following a specified target through changes of width

Use the [long reductions and widths](recovering-the-end-gaps-at-a-moving-integer-crossing.md#varying-the-width) forced by failure. For each unit $\beta$ of degree $d$ and log measure $H\to0$, choose $N$ sufficiently large after fixing the unit, with $d\ln(6N)=o(NH)$. Take one $N$-bit reduction for the proof on $N/2\le m\le N$. The log norm bound there shows that the counts with at most $N$ terms agree with the unit throughout. At the end we can use an $m$-bit reduction for each width $m$, preserving every finite count in the test.

Write $M=mH$. Uniformly in this width range, for each fixed $v\ge0$,

~~~math
                  \ln Z_m(vH)=(v-1)_+ M+o(M).                       \tag{5}
~~~

At $H$ the upper bound follows from the [critical transform estimate (4)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-for-the-exponential-moment-and-a-matching-count) with the rotation fixed and then integrated. Use monotonicity below and $C_m\le m$ above. The lower bound zero follows from Jensen. For $v>1$ the [matching count (2)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-statement-independent-of-minimization) gives probability $\exp(-bM+o(M))$ for a real part at least $b$ before rotation, for each fixed $b<1$ close to one. Restrict $\phi$ to a small arc at zero, then shrink the arc and let $b$ tend to one.

By convexity, $S_m(vH)/m$ tends to zero below one and to one above one, for fixed $v>0$. Thus the solution of $\mu_m(s_m)=b_m$ has $s_m\sim H$ whenever $b_m\sim\theta M$ for fixed $0<\theta<1$. In particular $S_m(s_m)/m\to\theta$. Uniform assertions here and below follow by taking arbitrary sequences in the indicated ranges.

Write $q_m$ for the disjoint factorial crossing on width $m$. Its [spacing estimates (6)](recovering-the-end-gaps-at-a-moving-integer-crossing.md#the-spacing-of-the-crossings) give $2q_m\sim mH$. Put

~~~math
 \begin{aligned}
    J_m(h)&=\ln D_{m,h}+2h\ln(2h)-\ln((2h)!),
  \\ b_m&=\theta(2q_m-J_m(q_m)).
 \end{aligned}
~~~

Here $D_{m,h}$ is the disjoint probability at width $m$. Since the crossing is the first and the size increment of $J_m$ there is $2+o(1)$, the correction $J_m(q_m)$ lies between zero and $2+o(1)$. At fixed size near this crossing the width increment of $J_m$ is $-H+o(H)$. Each jump of $q_m$ is by one and there are $O(NH)$ jumps. Subtracting the size increment at those jumps shows that

~~~math
       \sum_{N/2\le m\lt N}|b_{m+1}-b_m-\theta H|=o(NH).                \tag{6}
~~~

Let $s_m$ now solve the mean equation for these corrected targets. From (4),

~~~math
        \mu_{m+1}(s_m)\ge b_m+b_m/m=b_m+\theta H+o(H).
~~~

Between $s_m$ and $s_{m+1}$ the derivative $`\mu'_{m+1}(s)=S_{m+1}(s)+sV_{m+1}(s)`$ is at least $c_\theta N$ by monotonicity of $S_{m+1}$ and its values at the two endpoints. Thus (6) bounds the sum of the positive increments of $s_m$ by $o(H)$. The signed sum is $o(H)$ as both extreme arguments are asymptotic to $H$. Consequently, outside $o(N)$ widths we have simultaneously

~~~math
       b_{m+1}-b_m=\theta H+o(H),\qquad
                         m|s_{m+1}-s_m|=o(H).                       \tag{7}
~~~

The exceptional widths can be chosen by Markov's inequality with a slowly decreasing threshold. All sums and width ranges use integer indices.

## A bounded variance would flatten the profile

Suppose along some subsequence of widths satisfying (7) that

~~~math
                             V_m(s_m)=O(m/H).                        \tag{8}
~~~

The same bound holds for $V_{m+1}(s)$ between $s_m$ and $s_{m+1}$. Indeed the two exponents $sC_{m+1}$ and $s_m C_m$ differ pointwise by at most $m|s-s_m|+s=O(H)$. Their normalized densities have bounded ratio, and $|C_{m+1}-C_m|\le1$. Estimate the new variance by the second moment about the old mean. Hence $\mu'_{m+1}(s)=O(m)$ there. Equation (7) gives

~~~math
      \mu_{m+1}(s_m)=b_{m+1}+o(H)=b_m+\theta H+o(H).
~~~

Use (4) with $t=s_m\sim H$. It follows that

~~~math
           \max_{i\lt m}u_i\le\theta+o(1),\qquad
                         m^{-1}\sum_{i\lt m}u_i=\theta+o(1).            \tag{9}
~~~

Thus the means cannot be close to one on a central block and close to zero elsewhere. We need this control because the prime interval has two ends and the tilted law has no cyclic symmetry in the positions.

## Many positive correlations at the same argument

We claim that under (8), after passage to a further subsequence, there is a deterministic set $D$ of positive shifts with $\max D=o(m)$, $H|D|\to\infty$, and uniformly for $h\in D$,

~~~math
         \frac1m\sum_{i\lt m-h}\mathbb E_{m,s_m} c_i c_{i+h}
                                     =\theta+o(1).                  \tag{10}
~~~

Here are the details of applying the [shifted phase argument (3)](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#the-modular-window-and-the-joint-law) to this different probability law. Write $z_i=\exp(2\pi\mathrm i\xi x^i/p)$, $V=m^{-1}\sum_{i<m}z_i$, $\omega=V/|V|$ when defined, and one otherwise. Under (8) the real part of $e^{\mathrm i\phi}V$ converges in probability to $\theta$ since $mH\to\infty$. Restrict to a slowly shrinking window about $\theta$ of probability $1-o(1)$. On the window the conditional density relative to the original product law is at most

~~~math
                      \exp(\theta M+o(M))
~~~

since $s_m\sim H$ and $Z_m(s_m)\ge1$. This is also a bound on the density of its frequency marginal relative to uniform. The [absolute value tail (2)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-statement-independent-of-minimization) at every fixed level strictly between $\theta$ and one implies $|V|\to\theta$ in probability. Hence $e^{\mathrm i\phi}\omega\to1$ in probability. We can restrict once more to a shrinking window for $|V|$, preserving the density estimate.

These are exactly the two inputs to the [construction of the common set (6)](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#a-common-set-of-aligned-sites). The frequency marginal has the required density bound and the rotated mean is $\theta+o(1)$. In particular the proof there gives a deterministic list of $\exp(o(M))$ sets from which one can choose $A$ with $|A|/m\to\theta$ and $\sum_{i\in A}|z_i-\omega|^2=o(m)$ in probability. The cost of missing translates and the filter comparison there use the same density bound. With $d/H\ll L\ll m$ chosen so that $d/H=o(L)$ and $L=o(m)$, the [offset construction](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#producing-many-offsets) gives shifts $h\le L$ with $H|D|\to\infty$ for which $|A\mathbin{\triangle}(A+h)|=o(m)$ in probability uniformly over the choice of $h$.

For clarity, on $A$ the average contribution of $c_i c_{i+h}$ to the sum normalized by $m$ is $\theta+o(1)$ in probability by alignment and the shift discrepancy. On its complement apply the [filter estimate (8)](the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#filters-supported-on-shifts-preserving-the-set) to $1+x^h$ and $1-x^h$. Both are nonzero since $2h<m$ and the order is at least $m$. The cosine product is half the sum of the real parts for those filters, with a phase $e^{2\mathrm i\phi}$ on the first. Omitting $h$ sites at the end costs $o(m)$. Restore the discarded events and take expectations by boundedness. This proves (10).

By (9) the contribution of the products of the means at any one of those offsets is at most $\theta^2+o(1)$ after division by $m$. All the other covariances are nonnegative. Therefore

~~~math
       V_m(s_m)\ge 2m|D|(\theta(1-\theta)-o(1))\gg_\theta m|D|.
~~~

This contradicts (8). We have proved $HV_m(s_m)/m\to\infty$ on the widths retained in (7).

## Returning to the integer and cutting off the series

Changing the target by $O(1)$ moves the argument by $O_\theta(1/m)$ since $\mu'_m$ is at least a positive multiple of $m$ between the two solutions. By (5) both arguments are asymptotic to $H$. The two normalized exponential densities thus have ratios bounded above and below by positive constants. Taking the infimum of the second moments about all possible centers shows that their variances of $C_m$ are comparable. This handles the change from $b_m$ to $2\theta q_m+O(1)$.

Let $P_m$ be $Z_m$ cut off after total length $m$. For $0<t\le2H$ and $j=0,1,2$,

~~~math
      0\le\mathcal D^j(Z_m-P_m)(t)
           \le\sum_{r>m}r^j(2mH)^r/r!\le e^{-2m}
~~~

eventually by the factorial bound and the ratio of successive terms. Both denominators are at least one, and the normalized first two raw moments are $O(m^2)$ by (3) and the cutoff. The mean and variance therefore change by $O(e^{-m})$ at a common argument. The finite mean equation has its solution between $H/2$ and $2H$ by (5) and the derivative conclusion following it. At this solution the infinite mean differs from the target by $O(e^{-m})$, within the bounded change just handled. By (3) the variance divided by $mH$ tends to infinity, also after truncation.

Finally the disjoint counts and the entire finite polynomial at width $m$ are unchanged on passing to the $m$-bit reduction. Taking $\theta=1/2$ gives (1). Each fixed choice excludes only $o(N)$ widths of $[N/2,N]$, so the simultaneous assertion follows by a finite union. Equation (2) is the upper bound on the variance at its stated mean by direct differentiation.
