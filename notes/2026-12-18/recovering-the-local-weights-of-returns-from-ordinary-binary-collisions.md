# Recovering the local weights of returns from ordinary binary collisions

At a single mask size the [positive transform for collisions](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md#a-test-at-one-mask-size-and-one-coefficient) detects a critical coefficient. Varying the number of sites sampled in each block detects an entire prescribed vector of coefficients. This gives a Tauberian converse to the [estimate for local Fourier averages](primitive-returns-or-complementary-fourier-averages.md#from-a-coefficient-to-a-positive-angular-average) and a test for large primitive parts using just ordinary binary words.

## The test

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, and $g_i=x^i$ for $0\le i<N$. Let $a\to0$ and $M=aN\to\infty$. A signed return is a vector of digits $0,1,-1$ with $\sum_i v_i g_i=0$. Its weight $|v|$ counts the nonzero digits. Include the zero vector. The only moment hypothesis is

~~~math
                \ln Z=o(M),\qquad Z=\sum_{v\ {\rm returning}}(a/2)^{|v|}.
                                                                    \tag{1}
~~~

Partition the sites arbitrarily into $m=o(M)$ nonempty blocks $J_j$. Set $n_j=|J_j|$, $t_j=an_j$. Choose **any** targets $u_j\in[0,1]$. Independently within each block choose a uniform subset of size

~~~math
                     s_j=\lfloor(1+u_j)t_j\rfloor.
~~~

Write $I$ for their union. Let $q(I)$ be the probability that two independent fair binary subset sums on $I$ agree, and put $Q=\mathbb E_I q(I)$. Put

~~~math
     f(u)=u+(1+u)\ln\frac{2}{1+u},\qquad
     L=\sum_j t_j f(u_j).
~~~

**Theorem.** Always $Q\le e^{-L+o(M)}$. The following are equivalent along any sequence of these data.

1. The bound is sharp to first order, $\ln Q=-L+o(M)$.
2. There is a single vector of counts $k_j$ with $\sum_j|k_j-u_jt_j|=o(M)$ such that the signed returns with exactly these counts have total weight at activity $a/2$ at least $e^{-o(M)}$.
3. For uniform $\xi\in\mathbb F_p$ and some $\epsilon_M\to0$,

~~~math
 \Pr\left\{
   \sum_j\left|\frac1N\sum_{i\in J_j}e^{2\pi i\xi g_i/p}
                  -\frac{u_j n_j}{N}\right|\le\epsilon_M
     \right\}
                         \ge e^{-\sum_j u_j t_j-o(M)}.                 \tag{2}
~~~

The probability in 3 can equivalently use just real parts. No lower bound on the smallest block size is needed.

For example, choose two blocks of asymptotically equal length. Sampling $\lfloor3t_j/2\rfloor$ sites from each gives

~~~math
             Q\le \exp\left(-\left(\tfrac12+
                          \tfrac32\ln(4/3)\right)M+o(M)\right).
~~~

Sharpness requires actual signed returns using $M/4+o(M)$ positions **in each half**, with total critical weight at least $e^{-o(M)}$. Padding a return from the first half with zeros in the second cannot supply this contribution. With one block and $u=1/2$ the same bound would allow precisely that padding.

## The positive transform and the cost of a wrong profile

Write $A_{\mathbf k}$ for the number of returns with counts $\mathbf k$ and $W_{\mathbf k}=A_{\mathbf k}(a/2)^{\sum_j k_j}$. Denote falling factorials by $(n)_k$. The exact identity is

~~~math
   Q=\sum_{0\le k_j\le s_j} W_{\mathbf k}\prod_j w_j(k_j),
   \qquad
   w_j(k)=2^{-s_j}\frac{(s_j)_k}{a^k(n_j)_k}.                          \tag{3}
~~~

Indeed the chance to include all the required sites in block $j$ is $(s_j)_k/(n_j)_k$. The chance for their specified differences and zeros elsewhere on that sampled block is $2^{-s_j-k}$.

Suppress $j$ momentarily. The identity

~~~math
    w(k)=2^{-s}s!t^{-s} e^t
               \Pr\{\mathop{\mathrm{Pois}}(t)=s-k\}\frac{n^k}{(n)_k}
~~~

isolates a Poisson probability. The last log ratio is $O(s^2/n)$ since $s\le2an$. The log of the prefactor is

~~~math
           -s\ln2+s\ln(s/t)-s+t+O(\ln(2+s))
                 =-t f(u)+O(\ln(2+s)).
~~~

Use Stirling with $0\ln0=0$. Replacing $s$ by $(1+u)t$ costs $O(1)$ by the bounded derivative when $t\ge2$, and both expressions are bounded for $t<2$ since $s=0$ for $t<1/2$. The total error is $O(aM+m\ln(2+2M/m))=o(M)$.

Put $D_{\mathbf k}=\sum_j|k_j-u_j t_j|$. Bounding a Poisson mass at $h$ by $\exp(-(h-t)^2/(2(h+t)))$ and using Cauchy–Schwarz gives

~~~math
        \prod_j w_j(k_j)
             \le \exp\left(-L+o(M)-
                           \frac{(D_{\mathbf k}-m)_+^2}{6M}\right).
                                                                    \tag{4}
~~~

Here $\sum_j(s_j-k_j+t_j)\le3M$, and rounding the block sizes loses at most $m$ in the numerator before squaring. The Poisson bound follows by exponential Markov with the optimizing parameter, then integrating the second derivative $1/h$ of $h\ln(h/t)-h+t$ between $t$ and $h$.

Summing (4) with (1) proves the upper bound. If it is sharp, one summand in (3) has size at least $e^{-L-o(M)}$ since $\prod_j(s_j+1)\le(1+2M/m)^m=e^{o(M)}$. As every $W_{\mathbf k}\le Z$, (4) forces $D_{\mathbf k}=o(M)$ and $W_{\mathbf k}\ge e^{-o(M)}$. This proves 1 implies 2.

## Recovering the mean collision from the angular event

Condition 2 implies 3 by the [local angular estimate (4)](primitive-returns-or-complementary-fourier-averages.md#from-a-coefficient-to-a-positive-angular-average), since $\sum_j k_j\le 2M$ eventually. It remains to obtain 1 using only the real part of (2).

For each block take the mean $\mu_j$ of the numbers

~~~math
               y_i=\frac{1+\cos(2\pi\xi g_i/p)}2,\qquad 0\le y_i\le1 .
~~~

On the event in question $\sum_j t_j|\mu_j-(1+u_j)/2|=o(M)$. Call a block bad if $\mu_j<1/4$. The bad blocks together have $\sum_{\rm bad}t_j=o(M)$ and hence use $o(M)$ samples. There are at most $2^m=e^{o(M)}$ choices of the set of bad blocks. Restrict to one such choice retaining probability at least $e^{-\sum_j u_j t_j-o(M)}$.

First sample only the good blocks. The mean collision there is the integral over uniform frequencies of the product of the block averages of $\prod_{i\in I\cap J_j}y_i$, by Fourier inversion. These averages are nonnegative. Within a good block the expected product is at least

~~~math
         \mu_j^{s_j}\exp(-O(s_j^2/n_j)).
~~~

In fact, expose distinct sites sequentially. After any $h<s_j$ draws the conditional mean at the next draw is at least $\mu_j-h/n_j\ge\mu_j(1-4h/n_j)$. Iterate this inequality, using $s_j/n_j\le 2a$.

On the retained event the product over good blocks is therefore at least

~~~math
         \exp\left(\sum_j (1+u_j)t_j\ln((1+u_j)/2)-o(M)\right).
~~~

This uses the Lipschitz bound for the logarithm on $[1/4,1]$, the total loss $O(aM)$ from sampling without replacement and $O(m)$ from rounding. Integrating on the event gives at least $e^{-L-o(M)}$. Restoring the sampled bad sites costs at worst $2^{-o(M)}$, by asking both binary words to agree on them. This proves 1. The argument discards bad sites in the collision probability before restricting the integral, so no pointwise lower bound for their cosine factors is needed.


## A finite lower bound from any single coefficient

For any feasible vector of counts on the full interval, including $k_j>s_j$ in some blocks, we have for $a\le1/2$

~~~math
       Q\ge W_{\mathbf k}
          \exp\left(-L-2(\ln2)(D_{\mathbf k}+m)\right).                \tag{5}
~~~

To see this, change each sample size to $s'=\min(n,\lfloor t\rfloor+k)$. Couple the two samples by using initial segments of the same uniform permutation in each block. Adding a site to a fixed mask multiplies its collision probability by a factor between $1/2$ and one. For the upper bound use the squared Euclidean norm of the output law and convexity under averaging with its translate. For the lower bound require the two new digits to agree. We can therefore use the $\mathbf k$ summand of (3) for the changed sizes, paying a factor $2^{-(s-s')_+}$ in each block.

The combined power of two is $2^{-\max(s,s')}$, with $\max(s,s')\le(1+u)t+|k-ut|$. If $s'=\lfloor t\rfloor+k$, then

~~~math
 \begin{aligned}
    \ln\frac{(s')_k}{a^k(n)_k}
      &\ge \sum_{r=1}^k\ln(1+(r-1)/t)
       \ge \int_0^{(k-1)_+}\ln(1+y/t)\,dy
      \\ &\ge t\big((1+u)\ln(1+u)-u\big)-(\ln2)(|k-ut|+1).
 \end{aligned}
~~~

In the last line compare to the integral up to $ut$. If the cap at $n$ intervenes then the left side is $k\ln(1/a)\ge k\ln2$, which implies the same bound since the integral up to $ut$ is at most $ut\ln2$. Summation gives (5).

## What a strict improvement forces inside each decomposition

Use the same fixed $0<u<1$ in every block. Suppose for some $\rho>0$ we prove

~~~math
                           Q\le e^{-L-\rho M}.                         \tag{6}
~~~

Consider any family of signed returns all of one weight $k\sim M$, of total critical weight at least $e^{-o(M)}$. Call a nonempty signed return primitive if no proper nonempty signed subsum vanishes. Fix $0<\delta<\rho/(2\ln2)$. Apart from an exponentially small fraction of the family, **every decomposition** of a word into disjoint primitive parts $P$ satisfies

~~~math
        \sum_j\max_P |P\cap J_j|
                   \ \ge\ \frac{\delta^2}{u(1-u)} M.                  \tag{7}
~~~

The notation counts occupied sites. In particular one part has at least $\delta^2 M/(m u(1-u))$ sites. The local assertion (7) allows a different part in each block and still gives information for a growing number of blocks.

To prove it choose $\delta<\delta'<\rho/(2\ln2)$. By (5) and (6) each profile within $\delta'M$ of the target has critical mass at most $e^{-cM}$ for some fixed $c>0$. There are at most $\binom{k+m}{m}=e^{o(M)}$ profiles of total weight at most $k$. A vanishing subsum and its disjoint complementary return determine the original word. Allowing **all** complements costs at most $Z=e^{o(M)}$ in critical mass. Thus outside an exponentially small fraction every vanishing subsum has discrepancy greater than $\delta'M$.

Write $l_j$ for the counts of the full word. Except on another exponentially small fraction, $\sum_j|l_j-t_j|\le \eta M$ for any fixed $\eta>0$. Indeed under the law with normalizing constant $Z$ the probability of occupying any given $h$ sites is at most $a^h$. For each choice of signs, the remaining target partition is bounded by its zero partition by the nonnegative Fourier factors $1+a\cos\theta$, and the zero partition only increases on restoring the sites. Thus for a union $A$ of blocks the count $X_A$ satisfies $\mathbb E e^{bX_A}\le \exp(a|A|(e^b-1))$ for $b>0$. Exponential Markov at small fixed $b$ controls a positive discrepancy of $\eta M/3$. Take the union over all $2^m$ choices of $A$ and use $k\sim M$ and the lower bound on the family's critical mass.

Fix a remaining word and **any** decomposition. Independently retain each part with probability $u$. The retained counts $h_j$ have means $ul_j$ and variances $u(1-u)\sum_P|P\cap J_j|^2$. Every outcome is a vanishing subsum, possibly empty or full. Hence

~~~math
 \begin{aligned}
   \delta'M
       &\le \mathbb E\sum_j|h_j-ut_j|
       \\ &\le u\eta M+
         \sqrt{u(1-u)}\sum_j\sqrt{l_j\max_P |P\cap J_j|}
       \\ &\le u\eta M+
          \sqrt{u(1-u)k\sum_j\max_P|P\cap J_j|}.
 \end{aligned}
~~~

Choose $\eta$ sufficiently small to deduce (7). No union bound over decompositions is needed.

## Where a primitive test can give a strict saving

There is a stronger padding issue even when the samples are prescribed separately on the two halves. Suppose some consecutive width $w$ has $aw\to\infty$ and a family of signed returns at **one** weight $k_w\sim aw$ of total critical weight $e^{-o(aw)}$ or larger. If $mw/N\to0$, then for **every** partition into $m$ blocks and every fixed common target $u\in(0,1)$,

~~~math
                            \ln Q=-M f(u)+o(M).                        \tag{8}
~~~

In fact, tile the interval by $\lfloor N/w\rfloor$ disjoint copies of width $w$, leaving the remainder empty. Translation preserves the return condition by multiplication by a power of $x$. Independent choices of one word on each tile give distinct words of one total weight asymptotic to $M$ and total critical mass at least $e^{-o(M)}$. Every such word has a decomposition into primitive parts of size at most $k_w$, obtained within the tiles separately. Thus the left side of (7) for that decomposition is at most $mk_w=o(M)$. A strict saving on any subsequence contradicts (7), proving (8).

For example, for the long native widths of the [padding argument](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md#why-the-intermediate-levels-alone-need-care) with degree $d$, the same construction works whenever $m d\ln(2N)=o(M)$. Choose an integer $w$ with

~~~math
                    d\ln(2N)\ll aw\ll M/m
~~~

where both ratios of the smaller to the larger quantity tend to zero. The embedding estimate there holds at $w$. Also $\ln Z_{[0,w)}(a/2)=o(aw)$ since repeating its return partition on the disjoint tiles gives $Z\ge Z_{[0,w)}(a/2)^{\lfloor N/w\rfloor}$. The coefficient argument there gives the required $k_w$. In particular even two separately sampled halves can be saturated by repeating shorter returns. A test for (6) must address the width where the returns first occur, or use enough blocks to resolve that width.

## Detecting the shorter width by an ordinary collision count

There is a separate way to check the hypothesis about $w$. On any interval of length $w$ with $aw\to\infty$, test just one block with $u=1$, using the same $a$. Denote its mean collision by $Q_w$. Then

~~~math
 \ln Q_w=-aw+o(aw)
   \quad\Longleftrightarrow\quad
 \exists\, k_w\sim aw:\quad
           A_{k_w}(w)(a/2)^{k_w}\ge e^{-o(aw)},                       \tag{9}
~~~

where $A_{k_w}(w)$ counts signed returns **entirely inside** this shorter interval. Indeed the tile inequality just used gives $\ln Z_{[0,w)}(a/2)=o(aw)$ even for $w$ comparable to $N$ since $w\lfloor N/w\rfloor\ge N/2$. Apply the theorem at width $w$.

Consequently a strict loss at a common intermediate target on $m$ blocks forces a strict loss at the endpoint test (9) on every scale with $mw=o(N)$ and $aw\to\infty$. Otherwise pass to a subsequence attaining equality there and use (8). This locates the obstruction using only ordinary collision counts at two scales.

## Scope

In the [small critical value construction](a-single-weight-at-the-critical-value-or-more-primitive-returns.md) the required full-weight family is available. At long native widths, [padding](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md#why-the-intermediate-levels-alone-need-care) already gives equality in the exponent for the one-block test at each fixed $u$. With more blocks, equality requires the local counts as well. A uniform strict saving in (6) for a suitable partition is still open. Even for a bounded number of blocks, (7) by itself forces a part of positive relative size and leaves open whether one part carries almost the entire word.
