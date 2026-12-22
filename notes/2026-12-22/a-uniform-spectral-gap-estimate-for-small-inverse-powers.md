# A uniform spectral gap estimate for small inverse powers

In the [graph of samples](a-balanced-cut-in-the-graph-of-samples.md#the-graph-and-the-open-inequality) we obtain a subexponential lower bound on the **full spectral gap**, including cuts of arbitrarily small stationary mass. The range includes the endpoint

~~~math
                       q_1=\frac{\ln(4/3)}{\ln(3/2)}
                            =0.709511\ldots .
~~~

The proof uses a short subsample to select a vector of site weights, then applies the conditional law of the last position to that same vector. An entropy argument alone gives a smaller range through the positive root $`q_0=0.631436\ldots`$ of $(3/2)^q=1+(2/3)q\ln2$.

## Statement

Use an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$, with a collision between two different binary words among the first $\lfloor\sqrt m\rfloor$ positions, where $`m=\lfloor\log_2 n\rfloor`$. Take $k=2m$, an integer $D\ge2$ and any integer $Dk\le W\le2Dk$. For $T$ a $k$-subset of $[0,W)$ put

~~~math
     Y_A=\#\left\{\sum_{i\in J}x^i\bmod p:J\subseteq A\right\},
       \qquad Z(T)=\binom km^{-1}
                     \sum_{A\subseteq T,\ |A|=m}Y_A .
~~~

Write $U$ for the uniform law on the $k$-sets and $`\nu_q`$ for the law proportional to $Z(T)^{-q}$. Propose a uniformly random one-position exchange $T\to T'$ and accept it with probability $\min(1,(Z(T)/Z(T'))^q)$. On rejection stay in $T$. Let $`\lambda_q`$ be the spectral gap, using the Rayleigh quotient of the graph note. Then unconditionally

~~~math
       \boxed{\displaystyle
       \limsup_{D\to\infty}\limsup_{n\to\infty}
             \max_{p,x,W}\max_{0\le q\le q_1}
                      \frac1k\ln(1/\lambda_q)=0.}                   \tag{1}
~~~

Use zero for an empty maximum. The [balanced cut bound](a-balanced-cut-in-the-graph-of-samples.md#balanced-cuts-below-the-threshold) goes up to the larger positive root $`q_*`$ of $(2/3)^q=1-q(\ln2)/2$. Extending (1) to even one fixed $`q\in(q_*,1]`$ would imply uniform exponential growth by the [opposite bound under failure](a-balanced-cut-in-the-graph-of-samples.md#two-limiting-values-at-one-width). That extension is open.

## A putative cut and its conditional law

Write $L=\ln2$ and $h=L/2$. Follow a diagonal of the iterated upper limits with $D\to\infty$ and arbitrarily large bit lengths at each fixed $D$, imposing $m\ge D$. In particular $\ln W=o(k)$, $W^2=o(n)$ and $k=o(W)$. We allow $q$ to vary along the diagonal in $`[0,q_1]`$. Here $`q_1<q_*`$ since $`(2/3)^{q_1}=3/4`$ and $`q_1 h<1/4`$. For example $`q_1<5/7`$ follows by raising powers to the seventh, and $`L<7/10`$.

By the [short collision transfer](two-harmonic-means-and-the-bias-of-one-extra-position.md#upper-bound-including-the-endpoint) the binary equality partition on the whole interval agrees with the one at a nontorsion unit of degree $d\le\sqrt m$ and log Mahler measure $H$. Put

~~~math
           B_0=\min(2^m,e^{WH}),\qquad R(T)=\ln(B_0/Z(T)).
~~~

The [embedding and inverse moment estimates](the-mean-square-bias-at-one-sample-size.md#the-vanishing-range) give

~~~math
         \max_{|A|=m}\ln Y_A\le\ln B_0+o(k),\qquad
         R\ge-o(k),\qquad \ln\mathbb E_U e^{qR}=o(k).              \tag{2}
~~~

Indeed $d\ln(6W)=o(k)$, and the last bound follows by convexity between $0$ and $`q_*`$ and the pointwise lower bound. The estimates use only the stated conditions on this diagonal, with $W/k$ in place of the integer width multiplier. In particular the stationary density against $U$ is everywhere at least $e^{-o(k)}$.

If (1) failed, the [conductance inequality](a-balanced-cut-in-the-graph-of-samples.md#small-sets-and-the-full-spectral-gap) would give on a subsequence a nonempty set of samples $\mathcal A$ with $`\nu_q(\mathcal A)\le1/2`$ and stationary one-step exit probability conditional on $\mathcal A$ at most $e^{-\gamma k}$ for a fixed $\gamma>0$. Write $`\mu=\nu_q(\cdot\mid\mathcal A)`$.

For $T\sim\mu$ choose an inner $m$-set $A$ with probability proportional to $`Y_A`$, and write $`\pi_T`$ for this inner law. Set

~~~math
   p_i=\Pr_{\pi_T}(i\in A),\quad s_i=2p_i-1,\quad
   y_i=(1-s_i)^{-q},\qquad
   d_0(t)=\tfrac12\big((1+t)\ln(1+t)+(1-t)\ln(1-t)\big).
~~~

The site average of $`s_i`$ in $T$ is zero. A swap changes the inner count by a factor between $1/2$ and $2$, by comparing with the common part. Counting the swaps removing $i$ gives $`1/3\le p_i\le2/3`$, so $`|s_i|\le1/3`$. Use $`\langle\cdot\rangle_T`$ for a site average in $T$. We have the entropy bound

~~~math
                  \langle d_0(s_i)\rangle_T\le R(T)/k+o(1).          \tag{3}
~~~

Indeed $`d_0(s_i)`$ is the relative entropy of a Bernoulli variable of mean $`p_i`$ against a fair bit. Subadditivity bounds their sum by the relative entropy of $`\pi_T`$ against independent fair bits. This latter entropy is

~~~math
          \mathbb E_{\pi_T}\ln Y_A-\ln Z(T)+kL-\ln\binom km
                           \le R(T)+o(k)
~~~

by (2).

## The cost of the last position

Order $T$ uniformly and let $S$ be its first $k-1$ sites, with $i$ the last. Call a completion $j\notin S$ allowed if $S+j\in\mathcal A$, and let $`\delta_S`$ be the fraction of completions disallowed. Every acceptance probability is at least $2^{-q}$, and redrawing the last site uniformly proposes either the original set or a uniform neighbor. Consequently

~~~math
           \mathbb E_\mu\delta_S\le 2^q e^{-\gamma k},
               \qquad \mathbb E_\mu[-\ln(1-\delta_S)]=o(1).
~~~

For the second estimate use $`2\delta_S`$ when $`\delta_S\le1/2`$ and $\ln W$ otherwise. There is always at least one allowed completion.

By the [deletion identity](two-harmonic-means-and-the-bias-of-one-extra-position.md#reading-the-comparison-one-position-at-a-time), $`Z(S)/Z(T)=1-s_i`$, using the same inner size $m$ for $S$. The conditional law of the last position is thus proportional to $`1/y_i`$ over allowed completions, where the marginal for each candidate is computed on its own completed set. Its relative entropy against the uniform law on all completions is

~~~math
       \mathbb E[-\ln y_i\mid S]+\ln\mathbb E[y_i\mid S]
                                 -\ln(1-\delta_S).
~~~

The [last-position entropy inequality](the-mean-square-bias-at-one-sample-size.md#how-the-last-position-controls-the-relative-entropy) bounds $D(\mu\Vert U)/k$ by the mean of this expression. In particular,

~~~math
 \begin{aligned}
       D(\mu\Vert U)/k &\le
       -\mathbb E_\mu\langle\ln y_i\rangle_T
                     +\ln\mathbb E_\mu\langle y_i\rangle_T+o(1)
                         =O(1),
       \\ D(\mu\Vert U)/k &\ge q\mathbb E_\mu R/k-o(1).
 \end{aligned}                                                       \tag{4}
~~~

Here the upper bound uses Jensen and uniform ordering. The lower bound uses (2) and the identity $`D(\mu\Vert U)=q\mathbb E_\mu R-\ln\mathbb E_U e^{qR}-\ln\nu_q(\mathcal A)`$.

It suffices to show $D(\mu\Vert U)=o(k)$. Indeed then $U(\mathcal A)\ge e^{-o(k)}$ by the support of $\mu$. The same conclusion holds for $U(\mathcal A^c)$ since $`\nu_q(\mathcal A^c)\ge1/2`$ and the stationary density has log at most $o(k)$ on a set of stationary mass tending to one, by the [balanced cut argument](a-balanced-cut-in-the-graph-of-samples.md#balanced-cuts-below-the-threshold). Alternatively for this last assertion use (2) at the strictly larger exponent $`q_*`$ and Hölder's inequality. The uniform swap flow across the cut is at least $U(\mathcal A)U(\mathcal A^c)/k$ by the [uniform path bound](a-balanced-cut-in-the-graph-of-samples.md#balanced-cuts-below-the-threshold). The stationary directed flow on each edge is the uniform one times the smaller of the two endpoint densities. Thus (2) would contradict the assumed exponentially small exit probability.

## An entropy argument through the first cutoff

For $`0\le q\le q_0`$ and $`|t|\le1/3`$,

~~~math
         F_q(t)=(1-t)^{-q}-1+q\ln(1-t)\le q\,d_0(t).                \tag{5}
~~~

To prove this for $q>0$, write $`F_q(t)=\sum_{n\ge2}a_n t^n`$. Then

~~~math
        a_n=\frac1n\left(\frac{q(q+1)\cdots(q+n-1)}{(n-1)!}-q\right)
               >0,\qquad
        d_0(t)=\sum_{\substack{n\ge2\\ n\ {\rm even}}}
                                  \frac{t^n}{n(n-1)} .
~~~

The coefficient formula shows that $`n(n-1)a_n`$ and $`n(n-1)a_{n+1}`$ increase with $n$. Thus $`F_q(t)/d_0(t)`$ is nondecreasing for $`0<t\le1/3`$. Indeed pair the terms at $n,n+1$ for even $n$. The ratio is an average of $`n(n-1)(a_n+t a_{n+1})`$ with weights proportional to $t^n/(n(n-1))$. The entries increase with $t$ and the weights tilt toward larger $n$. Negative arguments only decrease the numerator at fixed magnitude. At $1/3$ use $`d_0(1/3)+\ln(3/2)=2L/3`$. Inequality (5) there is exactly $(3/2)^q\le1+2qL/3$, valid up to its unique positive crossing by strict convexity. This crossing is below $`q_1`$, since $`(3/2)^{q_1}=4/3`$ and $`q_1L<1/2`$.

Write $`M=\mathbb E_\mu\langle y_i\rangle_T\ge1`$ by convexity. Applying (5) and (3) to the first line of (4) gives

~~~math
       D(\mu\Vert U)/k\le q\mathbb E_\mu R/k
                                   -(M-1-\ln M)+o(1).
~~~

The second line of (4) forces $M\to1$. On a subsequence where $q$ stays bounded away from zero, uniform strict convexity of $(1-t)^{-q}$ on $[-1/3,1/3]$ gives $`\mathbb E_\mu\langle s_i^2\rangle_T\to0`$. Hence (4) gives $D(\mu\Vert U)=o(k)$. If $q\to0$ this follows directly from $`y_i\to1`$ uniformly. This argument includes the endpoint $`q_0`$.

## A list of site weights on the cut

For the larger range up to $`q_1`$, first pass to subsequences with $WH/k$ tending to a limit in $[0,\infty]$. We seek again $D(\mu\Vert U)=o(k)$. In the case $WH/k\to0$ the upper bound $R\le WH$ and (2) give the conclusion of (3) with right side tending to zero. Use $`d_0(s)\ge s^2/2`$ and (4).

When $WH/k\to\infty$, the [above-critical estimate (6)](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#above-the-critical-rate) gives $`\ln\mathbb E_U e^{aR}=o(k)`$ at each fixed $a>0$, with $`B_0=2^m`$. Therefore

~~~math
        a\mathbb E_\mu R\le D(\mu\Vert U)+\ln\mathbb E_U e^{aR}
~~~

by comparison with the exponentially tilted law. The bound $D(\mu\Vert U)=O(k)$ already proved in (4) and arbitrarily large fixed $a$ give $`\mathbb E_\mu R=o(k)`$. Again (3) and (4) finish this case.

Assume now $WH\asymp k$. There is a deterministic list $\mathcal L$ of $\exp(o(k))$ vectors $t$ with entries in $[-h,h]$ for which, writing $g(t)=t-\ln\cosh t$ and $`\bar t=W^{-1}\sum_{i<W}t_i`$,

~~~math
             R(T)/k\le
                 \max_{t\in\mathcal L}
                         \big(\langle g(t_i)\rangle_T-\bar t\big)+o(1)
                                                                        \tag{6}
~~~

except on an event of $U$-probability $\exp(-\omega(k))$, meaning its $`k`$th root tends to zero. Here are the ingredients to check both sides of $WH=mL$. The [simultaneous lower bound (4)](the-sharp-inverse-moment-threshold-over-all-prime-cycles.md#from-a-long-list-to-shorter-blocks) applies with a single block because $d\ln(6W)=o(k)$ already holds and $WH\asymp k$. It gives on all halves $A$ of $T$ a lower bound on $`\ln Y_A`$ by the minimum over its list of

~~~math
         mL+H\sum_i F_i-L\sum_{i\in A}F_i-o(k)
           \ \ge\ \ln B_0+mL\bar F-L\sum_{i\in A}F_i-o(k)
~~~

since $0\le \bar F\le1$. The [inner averaging estimate](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#taking-the-average-inside-the-logarithm) gives (6) with this replacement of the constant. By $D(\mu\Vert U)=O(k)$ the exceptional event has $\mu$-probability tending to zero. Indeed for any event $E$ one has $\mu(E)\ln(1/U(E))\le D(\mu\Vert U)+\ln2$.

Choose $\ell\to\infty$ with $\ell=o(k)$ and $`\ln|\mathcal L|=o(\ell)`$. Use the first $\ell$ sites of the uniformly ordered $T$ as a subsample $P$. As in the [two inclusion probabilities argument](two-inclusion-probabilities-on-the-weighted-sample.md#locating-the-two-classes-before-exchanging-positions), select a vector $t=t(P)$ by maximizing $`\langle g(t_i)\rangle_P-\bar t`$, breaking ties deterministically. Conditional on every $T$, Hoeffding's inequality for sampling without replacement and a union bound give simultaneous errors $o(1)$ on the list in mean. Hence

~~~math
          \mathbb E_\mu R/k
                 \le\mathbb E_\mu[\langle g(t_i)\rangle_T-\bar t]+o(1).
                                                                        \tag{7}
~~~

All expectations in (7) and below include the uniform ordering.

## Recovering the population mean with the last site

For a random variable $`F_i`$ depending on the subsample, the whole set and a marked site, abbreviate
$`\mathbb E_P^* F_i=\mathbb E_\mu[\langle F_i\rangle_T\mid P]`$. The marked site in this notation is uniform on **all** of $T$. Put

~~~math
                        C(P)=\mathbb E_P^* y_i .
~~~

Since the mean of $`s_i`$ on $T$ vanishes, $C(P)\ge1$. We claim

~~~math
                   \mathbb E_P^*(y_i t_i)=C(P)\bar t+o_{L^1}(1).    \tag{8}
~~~

The error has mean absolute value tending to zero over $P$. To see this first use the actual last site in the uniform ordering. Conditional on the first $k-1$ ordered positions, $t$ has already been fixed. Weighting the last-site law by $`y_i`$ makes it exactly uniform over allowed completions, by the formula preceding (4). Thus the conditional mean of $`y_i(t_i-\bar t)`$ is the conditional mean of $`y_i`$ times the difference between the allowed-completion mean of $t$ and $\bar t$. Its absolute value is $`O(k/W+\delta_S)`$ since the entries and weights are bounded. Taking conditional expectations given $P$ and then using the bound on $`\mathbb E_\mu\delta_S`$ gives the claimed error for the last site. Given $P,T$ this site is uniform over $T\setminus P$, so replacing it by a uniform site in $T$ costs $O(\ell/k)=o(1)$. This proves (8).

Use (8) in (7). Since $g(t)=t-\ln\cosh t$, optimizing a single real variable gives $`g(t)-yt\le d_0(y-1)`$ whenever $`0<y<2`$. Indeed the maximizing $t$ has $\tanh t=1-y$. Here $`0<y_i/C(P)\le y_i\le (3/2)^{q_1}=4/3`$. We obtain

~~~math
        \mathbb E_\mu R/k
          \le \mathbb E_\mu\left\langle
                     g(t_i)-\frac{y_i}{C(P)}t_i\right\rangle_T+o(1)
          \le \mathbb E_\mu\left\langle
                          d_0\left(\frac{y_i}{C(P)}-1\right)
                          \right\rangle_T+o(1).                      \tag{9}
~~~

Normalization by $C(P)$ can only decrease the last expected cost. Indeed at fixed $P$ put $`B(\lambda)=\mathbb E_P^*d_0(\lambda y_i-1)`$ for $1/C(P)\le\lambda\le1$. This is convex and its derivative at the left endpoint is

~~~math
      C(P)\,\mathbb E_P^*\big[(1+x_i)\mathop{\mathrm{atanh}}(x_i)\big]
                            \ge C(P)\mathbb E_P^* x_i=0 ,
                 \qquad x_i=y_i/C(P)-1.
~~~

The inequality follows from $`(1+x)\mathop{\mathrm{atanh}}(x)\ge x`$ for $`-1<x<1`$, for instance by convexity of the left side and its tangent at zero.

## The endpoint

For $`0\le q\le q_1`$ and $`|s|\le1/3`$,

~~~math
                   |(1-s)^{-q}-1|\le |s| .                          \tag{10}
~~~

For positive $s$, the function $(1-s)^{-q}$ is convex, equals one at zero and is at most $4/3$ at $1/3$. For negative $s$, the tangent bound $(1-s)^{-q}\ge1+qs$ improves the absolute bound to $`q_1|s|`$. Since $`d_0`$ is even and increases on $[0,1)$, (3), (9) and the normalization inequality give

~~~math
   \mathbb E_\mu\langle d_0(s_i)\rangle_T
       \le \mathbb E_\mu R/k+o(1)
       \le \mathbb E_\mu\langle d_0(y_i-1)\rangle_T+o(1)
       \le \mathbb E_\mu\langle d_0(s_i)\rangle_T+o(1).
~~~

The possible equality at $s=1/3$ in (10) causes no loss. On $`s<0`$ convexity gives $`d_0(y-1)\le q_1 d_0(s)`$, so the last display forces $`\mathbb E_\mu\langle s_i^2\mathbf1_{\{s_i<0\}}\rangle_T\to0`$. As $`\langle s_i\rangle_T=0`$ this implies $`\mathbb E_\mu\langle|s_i|\rangle_T\to0`$. The upper bound in (4) now tends to zero, since $`\ln y_i`$ and $`y_i-1`$ are bounded by a constant times $`|s_i|`$ uniformly in the entire range. This gives $D(\mu\Vert U)=o(k)$ and contradicts the putative cut. Finally $`\lambda_q\le2`$ supplies the reverse bound on the exponential scale, proving (1).
