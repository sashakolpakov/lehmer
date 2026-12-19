# The individual and averaged drops on the same ordinary cuts

There is a finite comparison that would suffice for uniform exponential growth. On a list of ordinary binary counts, compare the loss from averaging over subset sums with the largest loss from translating by one power. Even allowing a logarithmically longer list of powers, a failure of uniform growth forces the ratio of the two losses to be unbounded.

## A test using only the binary counts

Take an $n$-bit odd prime $p$, and $y$ of order at least $n$. Write $P_l(x)$ for the probability that two independent uniformly chosen subsets of the first $l$ powers of $y$ differ in sum by $x$. This includes $P_0$ concentrated at zero. Use $0\le s\le n$ and the probabilities

~~~math
      m_s(x)=\frac{P_s(y^{-1}x)P_{n-s}(-y^{n-s}x)}
                     {\sum_z P_s(y^{-1}z)P_{n-s}(-y^{n-s}z)}.
~~~

These give the partial difference just after a missing digit in a signed return. Define, with $\mathbb E_s$ the uniform average over all $n+1$ cuts,

~~~math
 \begin{aligned}
      C_s(a)&=\sum_x \sqrt{m_s(x)m_s(x+a)},
      \\ J_{s,m}&=\sum_a P_m(a) C_s(a),
      \\ D_l&=\mathbb E_s\max_{0\le i\lt l}\big(1-C_s(y^i)\big),\qquad
      J_m=\mathbb E_s J_{s,m}.
 \end{aligned}
~~~

A loss is half the squared Euclidean distance of a unit vector from its translate. Each $J_{s,m}$ decreases weakly in $m$ by the [elementary Fourier formula (1)](an-abel-variance-bounded-below-for-ordinary-subset-sums.md#the-list-in-the-finite-group).

**Theorem 1.** Uniform exponential growth is equivalent to each of the following assertions, for all sufficiently large $n$, all eligible $p,y$ and all integers $1\le m\le n$.

* There is an absolute $K$ with

~~~math
        \boxed{\displaystyle
            1-J_m\ \le\ K D_{\lceil m\ln(2m)\rceil}.}                 \tag{1}
~~~

* There is an absolute $\delta>0$ with

~~~math
         \boxed{\displaystyle
                    J_m+D_m\ \ge\ \delta .}                           \tag{2}
~~~

In particular (2) would follow if a positive fraction of the cuts always satisfied either of two alternatives with fixed margins. Some one of the first $m$ powers changes the square root vector appreciably, or averaging that vector over all the subset sums retains appreciable squared norm. The test does not involve optimizing any algebraic polynomial or Perron vector.

The bound obtained here unconditionally in the direction of (1) is $1-J_m\le mD_m/2$. Indeed in the Fourier formula bound one minus the product by the sum of the losses of its factors and use $\sin^2(t/2)=(1-\cos t)/2$. Proving either (1) or (2) with the constants stated remains open.

## A sequence that would have to occur

Suppose uniform growth fails and use the [selected primes and multipliers](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#binary-counts-and-the-theorem). Put $\rho=n^{-1}\ln|B_n|$ for the ordinary log support per bit. Then $\rho\to0$. Write $H$ for the log measure of the lifting unit, $H/\rho=1+O(1/j)$ at $n=2^j$ and $T=\ln(1/H)$.

**Theorem 2.** Along this sequence, for any fixed $0<c<1/2$ and $R>0$,

~~~math
 \boxed{\begin{gathered}
       D_{\lfloor cT/H\rfloor}=o(1),\qquad
             \mathbb E_s\big|1-C_s(1)-H\big|=o(H),
             \\ e^{-mH}-o(1)\le J_m\le e^{-mH/\sqrt5}+o(1)
                                 \qquad(0\le m\le R/H).
 \end{gathered}}                                                       \tag{3}
~~~

The block bounds hold simultaneously at all these lengths for all but a vanishing fraction of the cuts with a common $o(1)$ error. Thus the two modes of behavior can be seen at the same cuts.

This proves Theorem 1 given Theorem 2. In fact if growth holds then $D_1$ is bounded below absolutely by the [one-bit comparison (1)](the-exact-price-of-one-more-bit-at-every-cut-of-an-ordinary-return.md#the-finite-inequality), so both assertions follow. If growth fails, choose $m=\lfloor1/(4H)\rfloor$ in (1). Its left side stays bounded below and $\lceil m\ln(2m)\rceil\sim T/(4H)$, so its right side tends to zero. For (2) take $m=\lfloor T/(3H)\rfloor$. Then $D_m\to0$, and monotonicity gives $\limsup J_m\le e^{-R/\sqrt5}$ for every fixed $R$. These choices are below $n$ since $H\gg(\ln j/j)^3$.

## Resolving the unit displacement

Use the [stationary process made of finite returns](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) of length $\ell=n+1$. Denote its state marginal at phase $s$ by $\mu_s$. Conditioning the incoming digit to be zero at this phase gives $m_s$. At the destination $x$ of such an edge let $u,r$ be the signed bias and nonzero probability at the forward departure $y^{-1}x$, and $v,r'$ the reverse versions at $x$. We work in the law of a uniform phase followed by $m_s$. Under this law

~~~math
       \mathbb E\left(u^4+v^4+(r-1/2)^2+(r'-1/2)^2\right)
             =O(\varepsilon),\qquad
       \varepsilon=H^2+H/j=o(H).
~~~

Indeed [estimate (2)](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) holds before the conditioning. Each conditioned endpoint density is at most twice its unconditioned one since the phase probability of zero is at least $1/2$.

On $m_s(x)>0$ the transition ratios give

~~~math
    \frac{m_s(x+1)}{m_s(x)}
              =\frac{r+u}{1-r}\frac{r'-v}{1-r'} .
~~~

This also follows directly by taking the ratios of the two factors in $m_s$. Call a site good if it has positive mass and $|u|,|v|,|r-1/2|,|r'-1/2|\le1/10$. The bad probability is $O(\varepsilon)$. The mass translated by one into the bad set is also $O(\varepsilon)$ on average. Indeed the neighbors of a good site have mass at least a fixed multiple of its mass by the two signs of the same formula. For good sites Taylor expansion of the square root gives $1+u-v$ with error bounded by a constant times $|r-1/2|+|r'-1/2|+u^2+v^2$. It follows by taking the squared norm of the translated square root difference that

~~~math
    2(1-C_s(1))=\mathbb E_{m_s}(u-v)^2+o_{L^1(s)}(H).                \tag{4}
~~~

Here the square root error has mean square $O(\varepsilon)$ including the boundary, and the main term has mean square $O(H)$ by (2) of the cited note.

Write $X=(Z,W)$ for the [two embedding coordinates](transport-of-the-perron-law-through-an-inverse-decay-time.md#coordinates-for-the-two-directions-of-time) at the destination. Then $`u-v=-\gamma^2 c^*Z+b^*W+O_{L^2}(\sqrt\varepsilon)`$ since $Z(y^{-1}x)=A Z(x)$ on the zero edge and $`A^*b=\gamma^2c`$. Replace $\gamma^2$ by one at second norm cost $O(H^{3/2})$. Thus the main term in (4) uses the square of $`d_0^*X`$ up to $o_{L^1(s)}(H)$.

For clarity, the second moment at this scale follows directly from the [innovation comparison (7) and its individual row estimate](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#normal-approximation-conditional-on-the-cut). Under the stationary law $`d_0^*X`$ is within $O(\sqrt\varepsilon)$ in second norm of a martingale sum with squared coefficient sum

~~~math
                  \gamma^{-2}\|d_0\|^2=(4+o(1))H.
~~~

Its fourth moment is $O(H^2)$ by the bounded innovation exponential estimate. Given the phase, the innovations remain orthogonal. On averaging over phases, the absolute error of replacing their conditional variances by $1/2$ in the second moment is $o(H)$, since the sum of squared coefficients is $O(H)$ and the mean variance deviation is $o(1)$. Conditioning on the incoming zero changes this conclusion by $o(H)$ in mean absolute error. Indeed the joint density given the clock changes by a bounded factor tending to one in second norm, namely the reverse zero probability divided by its phase mean. Apply Cauchy–Schwarz to the fourth moment of the martingale sum and use the bounded density on the approximation error. This gives $`\mathbb E_{m_s}(d_0^*X)^2=2H+o_{L^1(s)}(H)`$, proving the unit assertion.

## A common interval for all the individual translations

We first work with $\mu_s$ in the overlap, denoting the result by $\widetilde C_s$. Let

~~~math
                 L=\lfloor cT/H\rfloor,\qquad 0\lt c<1/2.
~~~

A uniform cut $s$ has the following property in probability,

~~~math
       \max_{0\le i\le L}\big(1-\widetilde C_{s-i}(1)\big)=o_{\Pr}(1). \tag{5}
~~~

Phase indices are taken cyclically. To verify (5) we need a tail bound better than the first moment $O(H)$ in (4). On a fixed phase define $e_s$ by adding the conditional expectations of $u^4+(r-1/2)^2$ at the forward source and $v^4+(r'-1/2)^2$ at the reverse source, each before conditioning the edge to be zero. Then $\mathbb E_s e_s=O(\varepsilon)$. The good-site proof above bounds $1-C_s(1)$ by $O(\sqrt{e_s}+e_s)$ separately at that phase. Also the squared distance of the square roots of $\mu_s$ and $m_s$ is $O(e_s)$ by the density formula for the reverse zero. Thus $1-\widetilde C_s(1)\ll\sqrt{e_s}+e_s$. Since $(L+1)\varepsilon=o(1)$, Markov's inequality applied to the sum over these phases gives (5).

For each $k\le L$ use the [auxiliary forward transition probabilities](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#independent-digit-paths-and-the-conditional-path) on the whole order. They have mean divergence from the true transitions in the direction true to auxiliary of order $O(\varepsilon)$. Write $`e'_s`$ for this mean at phase $s$ before a step. The sum of $`e'_i`$ over the last $L$ phases before $s$ tends to zero in probability by the same argument. For every $k\le L$, starting with $\mu_{s-k}$, the auxiliary endpoint after $k$ steps is therefore within $o_{\Pr}(1)$ in total variation of $\mu_s$, uniformly in $k$ at the same cut. This follows from the chain rule on true paths and Pinsker's inequality. All these comparisons use the lifts. The clocks at the ends of the word cause no change in the recursion, since the true state there is zero.

Compare two auxiliary paths with the same input of law $\mu_{s-k}$, the second starting one unit further. By (5) and contraction in total variation, the second endpoint law is also within $o_{\Pr}(1)$ of $\mu_s$ uniformly in $k$. For a common digit history the displacement after $l$ steps is $\beta^l$, whose expanding coordinate is $A^{-l}c_{\rm vec}$, where $c_{\rm vec}=A^{-1}b$ is the earlier column called $c$. The two clipped scalar transition parameters differ by at most $`|b^*A^{-l}c_{\rm vec}|`$. The square root vector of the auxiliary probabilities has bounded derivative on the clipping interval. Hence the one-step affinity at such a pair of states is at least $`1-O(|b^* A^{-l}c_{\rm vec}|^2)`$. The total loss over all steps is bounded by

~~~math
     C\sum_{l\lt L}|b^* A^{-l}c_{\rm vec}|^2
            \ll H^2\sum_{l\lt L}e^{2lH}
            \ll H e^{2LH}=o(1).                                     \tag{6}
~~~

Summing over digit histories from the last step backwards proves affinity $1-o(1)$ for the two history laws on the common input and labels. Mapping each history to the second endpoint can only increase affinity. Under the first law this map gives the first endpoint translated by $\beta^k$. Under the second it gives the actual second endpoint. Using the total variation approximations and reducing to the field proves $\widetilde C_s(y^k)\ge1-o_{\Pr}(1)$ simultaneously for $0\le k\le L$. The square root distance between $\mu_s$ and $m_s$ tends to zero in probability, so the same holds for $C_s$. Boundedness gives the claimed bound on $D_L$.

## All subsets in the block

By the [ordinary continuation theorem (1)](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#binary-counts-and-the-theorem), $J_{s,m}$ differs in mean absolute error over cuts by $o(1)$ from the Gaussian overlap averaged over the signed words. The [replacement of the independent digits](the-overlap-with-a-random-ordinary-subset-sum.md#replacing-the-digits-in-the-coordinate-sum) and [two determinant bounds](an-abel-variance-bounded-below-for-ordinary-subset-sums.md#the-determinant-and-two-complementary-matrices) give the stated two exponentials. To obtain one exceptional set, use a finite mesh for $mH$ on $[0,R]$, monotonicity of $J_{s,m}$ and continuity of the bounds. Let the mesh width tend to zero after taking the limit. This proves (3).
