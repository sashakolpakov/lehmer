# A rational inequality for one uniform split of binary weights

The test chooses a sample size and a split uniformly, then counts subset sums in the prime cycle. We give a finite inequality by telescoping in both integers. A uniform positive lower bound in (1) would prove exponential growth of ordinary subset sums. We obtain a lower bound depending on the degree in (2).

## One number to bound

Take an $n$-bit prime $p$, an element $x$ of order greater than $p^{1/3}$ modulo $p$, and an integer $1\le M\le n/4$. All weights are in the additive group modulo $p$. Put $L=\lfloor\sqrt M\rfloor$. Draw $k$ uniformly from $M,\ldots,M+L$, then $r$ uniformly from $0,\ldots,k$.

Use the following list of $k$ weights.

* $k-r$ ordinary weights $x^i$,
* $r$ weights $x^i+\sigma x^j$ with $\sigma=\pm1$.

Draw every index independently and uniformly from $0,\ldots,n-1$ and every sign independently and fairly. Use one fair bit per weight, including just one bit on each signed pair. For this list let $N(z)$ count subsets giving sum $z$. Draw one uniform subset, let $Z$ be its sum and set

~~~math
           A_{k,r}=\frac1n\sum_{i=0}^{n-1}
                         \min\left(1,\frac{N(Z+x^i)}{N(Z)}\right).
~~~

The denominator is positive. Compare the experiment with ordinary weights alone to that with a uniform split. Define

~~~math
          F=\mathbb E A_{k,0},\qquad
          V=\mathbb E[A_{k,r}(1-A_{k,r})].
~~~

Thus $F$ uses the same distribution of $k$ but sets $r=0$. The **open inequality** asks whether there is an absolute $\delta>0$ such that at all sufficiently large $n$, for all these inputs,

~~~math
          \boxed{\displaystyle
                \frac{M}{n}+|F-1/2|+V\ \ge\ \delta .}                \tag{1}
~~~

Every term is rational. The term $V$ tests two powers on the **same** word. Equivalently draw two powers independently and perform two acceptance tests with the displayed capped ratios as probabilities, using independent coins given the list and word. The probability of accepting the first and rejecting the second, including the random split, is $V$.

**Bound on long inputs.** Suppose $x$ is the reduction of a nontorsion unit of degree $d$ and log Mahler measure $H\le1/1000$ with $`d\ln(20n)+nH<(n-1)\ln2`$. Write $D=d\ln(2d)$. There are absolute $c,C>0$ such that

~~~math
      \boxed{\displaystyle
             M\ge C D^2
             \quad\Longrightarrow\quad |F-1/2|+V\ge c/D .}          \tag{2}
~~~

It would suffice to prove (1) **only on these long inputs**, even requiring $M\ge D^{10}$ in addition. The loss in (2) is unbounded as $d$ grows. The finite calculation for each input leaves the issue of a uniform lower bound over all inputs.

## Two finite telescoping sums

For $a,b\ge0$ let $G(a,b)$ be the mean entropy in bits of the reading at fixed list with $a$ ordinary and $b$ signed-pair weights. Put $J(a,b)=G(a+1,b)-G(a,b)$. This is the information from inserting one ordinary bit. It is between zero and one and decreases weakly in $a$ by data processing.

The following finite estimate holds for **any** list of elements of a finite abelian group in place of the powers, with absolute constants,

~~~math
     \boxed{\displaystyle
       c_1 V^2\le
       \frac1{L+1}\sum_{k=M}^{M+L}
          \frac{G(0,k+1)-G(k+1,0)}{k+1}
                 +\frac{C_1}{\sqrt M}.}                              \tag{3}
~~~

For fixed $a=k-r,b=r$ add two independent bits at fresh ordinary positions to the reading. The expected conditional mutual information of those bits given the noisy sum, with the lists and positions known, is $J(a,b)-J(a+1,b)$. This follows by revealing one bit and subtracting its contribution. Use the [parity identity and posterior estimate (3)–(5)](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#a-derivative-with-a-nonnegative-correction) at this fixed count. With $`v_{k,r}=\mathbb E[A_{k,r}(1-A_{k,r})\mid k,r]`$ they give

~~~math
    c_1 v_{k,r}^2
        \le G(a,b+1)-G(a+1,b)
                       +2\big(J(a,b)-J(a+1,b)\big).                  \tag{4}
~~~

Indeed the first difference on the right is the information of a fresh signed pair minus that of a fresh ordinary bit. Its expression as $K-D$ by conditioning on parity, and $`c_1 v_{k,r}^2\le K+D`$, use only the fixed background law. No differentiation is needed.

Sum over $r$ first at fixed $k$. The entropy differences telescope to $G(0,k+1)-G(k+1,0)$. For the nonnegative correction instead fix $r$ and sum over $k$ from $\max(M,r)$ through $M+L$. Then $a=k-r$ runs consecutively and $b$ is fixed, so the inner sum of the $J$ differences is at most one. Including the averaging weights, the correction costs at most

~~~math
                    \frac{2(M+L+1)}{(M+1)(L+1)}.
~~~

Jensen gives (3). In fact for any nonnegative integer window length $L$ this same estimate holds with the displayed error. A growing window of length $o(M)$ is enough to make the correction vanish while preserving the leading sample size.

## The positive estimate on long inputs

Use the [Poisson experiment](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#one-experiment-in-the-prime-cycle) at mean $M$ without imposing any crossing condition. Write $`A_t`$ for its score at pair fraction $t$. The total count $k$ is Poisson of mean $M$. Conditional on $k$, the number of pairs has the binomial law with parameters $k,t$.

For $M\le k\le M+L$ the Poisson mass is at least $`c_2/(L+1)`$ for some absolute $`c_2>0`$. Indeed the mass at $M$ is $\gg M^{-1/2}$ by Stirling, and the ratio at $M+j$ to that at $M$ is at least $\exp(-j(j+1)/(2M))$ by the product formula. Thus changing the total count to the uniform window increases the expectation of any nonnegative statistic by a factor at most $`1/c_2`$. Write $`\mathbb E_{\rm win}`$ for this change of law.

Under the hypotheses in (2), for any fixed $\epsilon>0$, by taking $C$ large and $`c_3`$ small in terms of $\epsilon$ we have

~~~math
          \mathbb E(A_t-\mathbb E A_0)^2\le\epsilon
                       \qquad (0\le t\le c_3/D).
~~~

Indeed the [initial interval proof (7)](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#keeping-the-initial-gain) bounds the variance at zero and the mean square changes in the coupling by arbitrarily small constants, independently of the value of the ordinary overlap. The window comparison now gives $`|F-\mathbb E A_0|\le\sqrt{\epsilon/c_2}`$. If $`|F-1/2|\le1/16`$, choosing $\epsilon$ sufficiently small gives

~~~math
            \mathbb E_{\rm win}(A_t-1/2)^2\le1/8
                         \qquad (0\le t\le c_3/D).
~~~

Integrating over $t$ uniform on $[0,1]$ gives the specified uniform split, since

~~~math
               \int_0^1\binom kr t^r(1-t)^{k-r}\,dt=\frac1{k+1}.
~~~

It follows that $`V\ge c_3/(8D)`$ by integrating just on the initial interval. This proves (2).

## Why the uniform inequality would suffice

Suppose there is no exponential lower bound with a fixed positive exponent for the binary subset sums of the first $n$ powers at order at least $n$. Take the [sequence of ordinary Poisson half crossings](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth), choosing the prime length arbitrarily large after fixing each unit, so the real mean $`M_*`$ at the crossing satisfies $`M_*\sim nH/\ln2`$ and $`M_*/D^{10}\to\infty`$. The order exceeds $p^{1/3}$. Take $M$ to be the nearest integer. It is in the required range eventually and $M/n\to0$.

The ordinary score at $`M_*`$ has mean $1/2$ and variance tending to zero. Rounding the mean changes the expectation of any $[0,1]$-valued count statistic by $O(M^{-1/2})$. Indeed differentiate the Poisson probabilities in the mean $u$ and sum their absolute derivatives, bounded by $`\mathbb E|k-u|/u\le1/\sqrt u`$. The conditional list law at fixed count is unchanged. Apply this to the squared deviation from $1/2$ and use the window comparison. Hence $F\to1/2$.

Uniformly for $M\le k\le M+L$, the [entropy estimate for independent positions](the-entropy-of-samples-with-several-independent-positions.md#the-sampling-law) gives $G(k+1,0)=M+o(M)$ in bits, since $(k+1)/(nH)\to1/\ln2$. Uniformity follows by applying the estimate along any sequence of such counts. Also $G(0,k+1)\le M+o(M)$ by the [embedding bound](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit) at total coefficient sum at most $2(k+1)$ and width $n$. Thus (3) forces $V\to0$. This violates (1) even on the restricted inputs.

Conversely if the original exponential bound holds, then the powers contain $m\gg n$ sites with distinct subset sums by the [shattering estimate](a-common-erasure-experiment-at-the-critical-sample-size.md#what-uniform-exponential-growth-would-imply). The [rotation bound](one-decision-for-almost-all-powers-on-a-single-word.md#the-remaining-finite-inequality) gives $F\le 2(M+L)/m\le4M/m$. Thus either $`|F-1/2|\ge1/4`$ or $M/n\gg1$. This proves the equivalence.

## A gain at exactly one sample size

The positive bound also holds for an entropy comparison with **no random sample size and no intermediate split**. Take $M$ as in (2), increasing the absolute constant $C$ if needed. Put $`f_M=\mathbb E A_{M,0}`$. Then

~~~math
  \boxed{\displaystyle
     |f_M-1/2|\le 1/16
          \quad\Longrightarrow\quad
      G(0,M)-G(M,0)\ \ge\ c_4 M/D .}                                \tag{5}
~~~

In particular pairing every bit with a second signed power beats using just ordinary powers at this same sample size. The lower bound concerns the mean entropy with the lists known. It does not compare every pair of realized lists.

First, $`f_k=\mathbb E A_{k,0}`$ is nondecreasing in $k$ by convolution. For a Poisson count $K$ of mean $M$, both $\Pr(K\ge M)$ and $\Pr(K\le M)$ are bounded below by an absolute constant for $M\ge1$. The same product comparison used above works on the left of $M$ as well, using the factors $1-j/M$ for $`0\le j<\sqrt M`$ and treating bounded $M$ separately. For $`\lambda=\mathbb E A_0`$ in the Poisson law, it follows that

~~~math
          |f_M-\lambda|^2
               \ll \mathbb E(f_K-\lambda)^2
               \le \mathop{\mathrm{Var}}(A_0).
~~~

Use the right tail if $`f_M\ge\lambda`$ and the left tail otherwise. By the ordinary variance estimate this can be made arbitrarily small under the hypotheses in (2) by increasing $C$. Hence the same proof of the positive estimate gives $`\mathbb E_{\rm win}[A_t(1-A_t)]\ge1/8`$ throughout $`0\le t\le c_3/D`$ under the hypothesis in (5), adjusting constants as necessary.

Now retain the mean of the **squares** in (4) before the Jensen step in (3). For each $t$, draw $k$ in the uniform window, then $r$ binomial with parameters $k,t$. Jensen applied at this fixed $t$ gives $`\mathbb E_{\rm win} v_{k,r}^2\ge1/64`$ on the initial interval. Integrating over $[0,1]$ gives $`\mathbb E v_{k,r}^2\ge c_3/(64D)`$ for the uniform split. Thus the mean normalized entropy difference in (3) is at least a positive constant times $1/D$ less $O(M^{-1/2})$.

Each of the two pure entropies changes by at most one bit per added weight. Hence replacing the normalized difference at $k+1$ by the one at $M$ costs $O((L+1)/M)=O(M^{-1/2})$ uniformly over the window. Taking $C$ sufficiently large absorbs both errors, proving (5).

Along the sequence under failure just constructed, the same variance comparison gives $`f_M\to1/2`$ and both pure entropies at $M$ are $M+o(M)$ by the independent-positions estimate. Thus an absolute positive gain per bit in (5), even just for $M\ge D^{10}$, would suffice for the original uniform growth assertion.
