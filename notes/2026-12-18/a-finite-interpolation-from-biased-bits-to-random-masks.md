# A finite interpolation from biased bits to random masks

Let $g_1,\ldots,g_N$ belong to any finite abelian group. All logarithms are natural, and $L=\ln2$. At each site take a bit of bias $b_i$, independently between sites. For random biases, first choose the vector of biases and then sample the bits conditionally independently. Put

~~~math
   t_i=-\ln(b_i^2+(1-b_i)^2)\in[0,L],\qquad
   C(\mathbf t)=-\ln\Pr\left\{\sum_i B_i g_i=\sum_i B_i' g_i
                                     \ \middle|\ \mathbf b\right\},
~~~

using conditionally independent copies. Define the loss $D(\mathbf t)=\sum_i t_i-C(\mathbf t)$. For a common mean input entropy $a$ let

~~~math
             M=Na,\quad 0\lt a\lt L,\quad
             \mathcal D(a)=\mathbb E D(L\mathbf1_I),
                    \qquad \Pr(i\in I)=a/L
~~~

with independent choices of the mask $I$. Thus $\mathcal D(a)$ is the loss at the single [binomial average of collision entropy](the-binary-information-threshold-on-a-random-mask.md#one-generating-function-value-and-a-test-by-translates). In particular $\mathcal D(a)=M-\mathcal A(a/(L-a))$ in that notation.

## The extremal inputs

For independent random input entropies $T_i$ with $\mu_i=\mathbb E T_i$, let $I_{\boldsymbol\mu}$ retain site $i$ independently with probability $\mu_i/L$. Then

~~~math
   \boxed{\displaystyle
        D(\boldsymbol\mu)\le \mathbb E D(\mathbf T)
                   \le \mathbb E D(L\mathbf1_{I_{\boldsymbol\mu}}).}    \tag{1}
~~~

Both extremes are attained. In particular,

~~~math
    \boxed{\displaystyle
       \mathbb E C(\mathbf T)\ \ge
                 \ \sum_i\min(\mu_i,a)-\mathcal D(a).}                  \tag{2}
~~~

The expectation is taken **after** taking the negative logarithm of the conditional collision probability.

Indeed the signed difference law gives exactly

~~~math
   e^{D(\mathbf t)}
     =\sum_{\substack{v\in\{0,1,-1\}^N\\ \sum_i v_i g_i=0}}
                          \prod_{i:v_i\ne0}\frac{e^{t_i}-1}{2}.        \tag{3}
~~~

For a fixed site $i$ let $\pi$ be the sum distribution using all other sites. Put

~~~math
 r_i=\frac{\langle\pi,\tau_{g_i}\pi\rangle}{\|\pi\|_2^2}\in[0,1],
                \qquad f_r(t)=\ln(1-r+r e^t),
~~~

where $\tau$ denotes translation. The loss increases from its value with $t_i=0$ by $f_{r_i}(t_i)$, by squaring the sum distribution after adding the bit. In particular $r_i$ only depends on the other input entropies, since the autocorrelation of their sum depends only on their difference laws. Now

~~~math
     0\le f_r'(t)\le1,\qquad
     f_r''(t)=\frac{r(1-r)e^t}{(1-r+r e^t)^2}\ge0 .                   \tag{4}
~~~

Both $C$ and $D$ are therefore nondecreasing in each variable. Conditional Jensen and the secant bound in one variable at a time give (1). For (2) reduce each $T_i$ by a deterministic factor in $[0,1]$ so its mean is $\min(\mu_i,a)$. This only decreases $C$. The loss on the reduced inputs is bounded in expectation by $\mathcal D(a)$ by (1) and monotone coupling of the masks.

For example, condition fair bits on separate independent hints about each bit. The posterior probabilities give such random biases. The relevant scalar is the mean of the conditional collision **entropy** of each bit. No symmetry of the channels is required.

## An exact cost for every order of replacement

Start with all $t_i=a$. At each step choose one unprocessed site $i$ and replace its input entropy with $L$ with probability $a/L$ or zero otherwise, using a fresh independent coin. The choice of site can use **all earlier coin outcomes**, with every site processed once. Immediately before replacing the site, measure $r=r_i$ as above. Write $r^{(j)}$ for the result at step $j$.

Then for every such rule,

~~~math
 \boxed{\displaystyle
   \mathcal D(a)=D(a\mathbf1)+\sum_{j=1}^N\mathbb E J_a(r^{(j)}),
 \qquad J_a(r)=\frac aL\ln(1+r)-\ln(1+(e^a-1)r).}                     \tag{5}
~~~

Indeed the terminal law is the independent mask law by deferred decisions, and the displayed term is the conditional expected increment of $D$. Each term is nonnegative. More precisely,

~~~math
 \frac{a(L-a)}4 r(1-r)\ \le\ J_a(r)
                          \ \le a(L-a)r(1-r).                         \tag{6}
~~~

On $[0,L]$ the second derivative in (4) is between $r(1-r)/2$ and $2r(1-r)$. Compare the secant gap at $a$ with that of quadratics of these constant curvatures.

Everything in (5) can be computed from signed counts. For example, omit site $i$ from the sum in (3), and instead of requiring reading zero require reading $g_i$. The ratio of this sum to the one with reading zero is $r_i$. In a prime cycle with steps $x^i$ these are ordinary cyclic convolution coefficients. Equations (5) and (6) work even with repeated or zero steps.


## What has to be proved between the two endpoints

Take $a\to0$ with $M\to\infty$. Let $Z(a/2)$ sum $(a/2)^{|v|}$ on the signed returns in (3). The loss with constant input satisfies the finite estimate

~~~math
     0\le D(a\mathbf1)-\ln Z(a/2)\le N(a-\ln(1+a))\le Na^2/2.
~~~

Indeed $\ln Z(a/2)=D(\ln(1+a)\mathbf1)$ and (4) bounds each derivative by one. Consequently $\mathcal D(a)=o(M)$ is equivalent to the pair of conditions

~~~math
 \boxed{\displaystyle
    \ln Z(a/2)=o(M),\qquad
    \frac1N\sum_{j=1}^N\mathbb E\big[r^{(j)}(1-r^{(j)})\big]=o(1).}     \tag{7}
~~~

It is enough to prove the second for **one** order. It then holds uniformly over all adaptive rules. Equivalently, for every fixed $0<\delta<1/2$, the expected number of steps with overlap between $\delta$ and $1-\delta$ must be $o(N)$. In a uniform random order this tests a uniform unprocessed site at a uniform cut, with independent mask choices on the processed side and all remaining inputs of entropy $a$ on the other side.

Assume also that every set of at most $BM$ sites, for some $B>1/L$, has at most $\exp(M+o(M))$ binary sums. By the [one-value equivalence](the-binary-information-threshold-on-a-random-mask.md#one-generating-function-value-and-a-test-by-translates), (7) is necessary and sufficient for the typical random mask to have collision entropy $\min(sL,M)+o(M)$ at every size $s\le BM$. Thus a small critical moment alone leaves a definite term to estimate. For example, if the first condition holds but $\mathcal D(a)\ge\epsilon M$, every order must satisfy

~~~math
        \frac1N\sum_{j=1}^N\mathbb E[r^{(j)}(1-r^{(j)})]
                                  \ge \epsilon/L-o(1).
~~~

Conversely, when (7) holds, (2) applies to every independent choice of posterior biases. For a common mean input entropy $\mu_i=u$ and the full bound of $\exp(M+o(M))$ possible binary sums on all $N$ sites, it gives

~~~math
                  \mathbb E C(\mathbf T)=\min(Nu,M)+o(M).
~~~

The upper bound uses $C\le\sum_i T_i$ and the log size of the full support.

For the power sequence, the [growing-list theorem for random masks](the-binary-information-threshold-on-a-random-mask.md#the-threshold) proves $\mathcal D(a)=o(M)$ when its lifting and growth hypotheses hold with $\theta=1$. In fact its lower bound (1) at $s=\lfloor M/L\rfloor$ and the binomial smoothing error suffice, without any support cap. More generally, with fixed $0<\theta\le1$, the same argument at $s=\lfloor\theta M/L\rfloor$ proves $\mathcal D(\theta a)=o(M)$. Thus (2) gives the estimate $\mathbb E C(\mathbf T)\ge\sum_i\min(\mu_i,\theta a)-o(M)$ under those lifting and list hypotheses.

The finite identities give no general reason for the overlap condition in (7) to hold for every slow power sequence. Even the full random mask threshold by itself would not give a positive lower bound on $a$.
