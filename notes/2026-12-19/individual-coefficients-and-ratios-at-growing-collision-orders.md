# Individual coefficients and ratios at growing collision orders

Suppose uniform growth fails and take the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Write $M$ for the log number of ordinary sums on the first $n$ powers and $h=M/n$. For a set $J$ of positions let $C(J)$ be the probability that two independent fair binary words on it have equal sums. For real $r\ge1$ put

~~~math
      A_k(r)=\sum_{|J|=k} C(J)^r,\qquad
      Z_k(r)=A_k(r)/\binom nk,\qquad r_0=\frac{\ln 2}{h}.
~~~

The [uniform growth criterion](counting-and-covering-masks-with-small-subset-sums.md#a-single-finite-sum-for-the-uniform-question) concerns the sum of the $A_k$ at the rounded critical order. The following result recovers the individual coefficients **and their consecutive ratios** at every interior density. The order is held fixed when increasing $k$ by one.

## The critical order

For $r=r_0$ or $r=\lceil r_0\rceil$ and $k/n\to\theta\in(0,1)$,

~~~math
 \boxed{\begin{aligned}
       \frac{\ln A_k(r)}n &\longrightarrow
            \begin{cases}
                0&0<\theta\le1/2,
                \\ \mathcal H(\theta)-\ln2&1/2\le\theta<1 ,
            \end{cases}
       \\ \frac{A_{k+1}(r)}{A_k(r)}&\longrightarrow
                          \min(1,(1-\theta)/\theta).
 \end{aligned}}                                                       \tag{1}
~~~

Here $\mathcal H$ is binary entropy in nats. At density $1/4$ a typical mask under weights $C(J)^r$ has negative log collision probability $(1/2+o(1))M$. Of its unused positions, a fraction $1/3+o(1)$ can be added at cost $o(h)$ in negative log collision probability. Almost all remaining unused positions cost $\ln2+o(1)$ each. We specify the convergence below.

## All orders proportional to the size divided by M

Suppose $k/M\to\infty$, $k/n\to\theta\in[0,1)$ and $rM/k\to t\in(0,\infty)$. Define for $\theta\le u\le1$

~~~math
 I_\theta(u)=
     \begin{cases}
       (\mathcal H(\theta)-u\mathcal H(\theta/u))/\theta&\theta>0,
       \\ -\ln u&\theta=0 ,
     \end{cases}
 \quad
 v=
     \begin{cases}
       \min(1,\theta/(1-e^{-t\theta}))&\theta>0,
       \\ \min(1,1/t)&\theta=0 .
     \end{cases}
~~~

Use $I_0(0)=+\infty$. Then

~~~math
 \boxed{\begin{aligned}
      -\frac{\ln Z_k(r)}k &\longrightarrow
          \min_{\theta\le u\le1}\{tu+I_\theta(u)\}
                              =tv+I_\theta(v),
       \\ R_k=\frac{Z_{k+1}(r)}{Z_k(r)}&\longrightarrow
                                      P=\frac{v-\theta}{1-\theta}.
 \end{aligned}}                                                       \tag{2}
~~~

In particular for $k=o(n)$ the rate is $t$ up to $t=1$ and $1+\ln t$ thereafter, with ratio $\min(1,1/t)$. For (1) take $t=(\ln2)/\theta$ and hence $v=\min(1,2\theta)$. Multiply by the binomial factor, whose adjacent ratio is $(n-k)/(k+1)$.

### The coefficient on its exponential scale

Take $J$ uniform of size $k$ and put $S=-\ln C(J)/M$. The [sharp count](counting-and-covering-masks-with-small-subset-sums.md#equality-in-the-original-prime-under-failure-of-uniform-growth) gives for each fixed $\theta<u<1$

~~~math
               \frac1k\ln\Pr(S\le u)\longrightarrow -I_\theta(u).
~~~

Indeed Stirling gives the entropy expression at positive density and the falling factorial ratio gives $\ln u$ at zero density. For $u<\theta$ the count is eventually zero, and $S\le1$. Thus $\mathbb E e^{-rMS}$ has the rate in (2). For the lower estimate restrict to $S\le u$ and approach the endpoints by continuity. For the upper estimate split $[0,1]$ into small intervals and use the weight at the left endpoint and the cumulative probability at the right endpoint. At $\theta$ use a slightly larger endpoint before refining the partition. At $\theta=0$ the first interval has arbitrarily large cost as its length tends to zero.

The derivative of $I_\theta$ for $u>\theta$ is $\ln(1-\theta/u)/\theta$ at positive density and $-1/u$ at zero density. This proves uniqueness of the displayed minimizer, which always satisfies $v>\theta$. The same partition argument shows that under the law proportional to $C(J)^r$, each fixed deviation of $S$ from $v$ has probability exponentially small in $k$.


### Turning averages of log ratios into individual log ratios

Suppress $r$ in the notation. If $j/k\to b>0$ near one then the same coefficient estimate gives

~~~math
     -\frac1k\ln Z_j\longrightarrow
          F(b)=\min_{b\theta\le u\le1}
                                  \{tu+b I_{b\theta}(u)\}.
~~~

At $b=1$ the minimizer is unique and strictly above the lower endpoint. Differentiation gives $F'(1)=-\ln P$. Indeed for $\theta>0$ the partial derivative of $b I_{b\theta}(u)$ is $\ln((1-b\theta)/(u-b\theta))$, and at $\theta=0$ it is $-\ln u$. One may bound the difference quotients by evaluating at the two minimizing arguments, which converge to the same $v$ by the explicit formula. Hence the averages of $\ln R_j$ over the preceding and following $\lfloor\eta k\rfloor$ steps both tend to $\ln P$ when the input limit is followed by $\eta\downarrow0$.

For unused sites define $`B_i=C(J\cup\{i\})/C(J)`$, and let $U_J$ be the average of $B_i^r$ over these sites. Write $`\mathbb E_j^*`$ for the tilted law at size $j$. The [finite variance estimate](higher-collision-moments-on-one-random-mask.md#an-adjacent-ratio-from-a-variance) gives

~~~math
       R_j=\mathbb E_j^* U_J,\qquad
       R_j R_{j+1}\ge \mathbb E_j^* U_J^2-\frac1{n-j}
                            \ge R_j^2-\frac1{n-j}.                 \tag{3}
~~~

There is **no dependence on the order** in the error. A lower bound by $2^{-r}$ would be too small to divide through uniformly. Instead, whenever $R_j\ge P/2$ and $|j-k|\le\eta k$, (3) gives $R_{j+1}\ge R_j-O_{P,\theta}(1/n)$. Fix $0<\delta<P/4$ and take $\eta$ so small that the cumulative cost over one interval is below $\delta$ and each limiting average differs from $\ln P$ by less than both $\ln(P+\delta)-\ln P$ and $\ln P-\ln(P-\delta)$.

Some preceding ratio is at least $P-\delta$ for all sufficiently late inputs. Propagating forward with (3) keeps it above $P/2$ throughout and gives $R_k\ge P-2\delta$. If $R_k>P+2\delta$, the following interval starting at $k$ has every ratio greater than $P+\delta$, contradicting its average. This proves the second limit in (2). It holds also with $k+1$ in place of $k$, so (3) gives $`\mathrm{Var}_k^*(U_J)\to0`$.

## How much one more bit costs

For a mask drawn from the tilted law and a uniform unused site put $D_i=-\ln B_i$. Then for each fixed $0<\epsilon<(\ln2)/2$, in probability over the mask,

~~~math
 \boxed{\begin{aligned}
     \text{fraction of unused sites with }rD_i\le\epsilon
                                              &\longrightarrow P,
     \\ \text{fraction of unused sites with }D_i\ge\ln2-\epsilon
                                              &\longrightarrow 1-P .
 \end{aligned}}                                                       \tag{4}
~~~

To see this, let $\mu_J$ weight a uniform prime-cycle frequency by the product of $(1+c_i)/2$ over $i\in J$, where $c_i$ is the cosine at the corresponding power. The normalizer is $C(J)$. Write $m_i=\mathbb E_{\mu_J}c_i\in[0,1]$ by Fourier positivity. Then $B_i=(1+m_i)/2$ on unused sites. Relative entropy against uniform and the [critical exponential estimate](counting-and-covering-masks-with-small-subset-sums.md#equality-in-the-original-prime-under-failure-of-uniform-growth) give

~~~math
    MS\ge h\sum_{i\lt n}m_i+\tfrac12\sum_{i\in J}(1-m_i)-o(M)
       \ge h\left(k+\sum_{i\notin J}m_i\right)-o(M).
~~~

The first inequality uses $-\ln((1+c_i)/2)\ge(1-c_i)/2$ in the entropy identity. With probability tending to one the mean of $m_i$ on unused sites is at most $P+o(1)$. On the other hand

~~~math
     B_i^r\le 2^{-r}+(1-2^{-r})m_i
~~~

by convexity. Its left side has empirical mean tending to $P$ by (3). Therefore the mean gap vanishes in probability. On any closed subinterval of $(0,1)$ for $m_i$, the gap is bounded below away from zero since $r\to\infty$. Thus $m_i$ concentrates at zero and one in proportions $1-P$ and $P$. In the group approaching one, $B_i^r$ must itself approach one apart from a vanishing fraction, again by the gap bound. Since $B_i^r=e^{-rD_i}$ this proves (4). A diagonal choice gives the vanishing tolerances used in the example after (1).

These limits describe necessary behavior on a hypothetical slow sequence. They do not exclude such a sequence or provide the required positive exponential lower bound.
