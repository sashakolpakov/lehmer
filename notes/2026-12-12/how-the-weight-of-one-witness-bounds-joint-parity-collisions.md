# How the weight of one witness bounds joint parity collisions

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$, and $n,k\ge1$. For two independent fair binary words of length $n$, let $G$ be their generating-polynomial difference. Write $x_j=x^{2^j}$ for $0\le j<k$. Let $Q$ be the probability that $G(x_j)=0$ at all $k$ positive readings, and $r$ the probability that this holds and $G(-x_j)\ne0$ at all $k$ negative readings. Let $h_n(x)$ denote the Shannon entropy in natural logarithms of the ordinary fair sum at $x$. If even one signed witness $B$ inside these $n$ positions passes all the tests and has $w$ nonzero coefficients, then

```math
  r\ \ge\ 4^{-w}\left(\frac{p-1}{2p}\right)^k Q
     \ \ge\ 4^{-w}\left(\frac{p-1}{2p}\right)^k
                     \exp(-(2^k-1)h_n(x)).                              \tag{1}
```

The witness may occupy both end positions, and all the other sites remain available to the two words. No multiplicative order condition enters (1). In particular, under the hypotheses of the dyadic prime estimate giving $r\le p^{-1/4}$, it follows that

```math
 h_n(x)\ge\frac{(\ln p)/4-w\ln4-k\ln(2p/(p-1))}{2^k-1}.
```

For example, $w\le(\log_2p)/16$ and $k=o(\log p)$ give $h_n(x)\ge(1/8-o(1))\log p/(2^k-1)$ even when the witness needs the entire available width. [The dyadic prime estimate and its hypotheses](counting-one-binary-collision-through-successive-squarings.md#the-two-upper-bounds)

## Avoiding all the forbidden differences

Fix the two bits on each of the $w$ occupied sites so their differences give $B$. This costs $4^{-w}$ and gives zero primary difference and nonzero secondary differences $b_j=B(-x_j)$. Let $Q'$ be the joint positive collision probability of the words on the remaining positions. Adding the independent sum of the removed bits contracts the squared $\ell^2$ norm of the word law, so $Q'\ge Q$.

Conditional on positive equality on the remaining sites, first condition on the common positive endpoint. The two negative endpoint vectors are then independent with the same distribution $\mu$ on $\mathbb F_p^k$. We need their difference to avoid $-b_j$ at coordinate $j$.

For each $j$ the set $`A_j=\{2t b_j:0\le t<(p-1)/2\}`$ contains no pair differing by $\pm b_j$. Let $A=\prod_j A_j$ and $\lambda=|A|/p^k$. For a uniformly random translate $A+v$, one has $\mathbb E_v\mu(A+v)=\lambda$ and $\mathbb E_v\mu(A+v)^2\ge\lambda^2$. The latter expectation is the average probability that both endpoints belong to the translate. Such pairs avoid all forbidden differences. For any fixed pair the fraction of translates containing both is at most $\lambda$, by considering just the first endpoint. The probability of avoiding all forbidden differences is therefore at least $\lambda$. Averaging over the common positive endpoint gives the first inequality of (1).

For any integer stride $s\ge1$, the fair binary word at $x^s$ is the sum on a mask of $sn$ sites at $x$. Adding the omitted independent bits cannot lower Shannon entropy. The sum on $sn$ sites splits into $s$ consecutive ordinary words, so $h_n(x^s)\le s h_n(x)$. The entropy of the joint positive reading with the same bits at all strides is at most the sum of its marginal entropies, hence at most $(2^k-1)h_n(x)$. The collision entropy of a law is at most its Shannon entropy. This proves the second inequality.

## Many disjoint translates of short witnesses

There is a stronger relative bound when many translates fit. For each $j$, take a signed witness that vanishes at every positive reading and survives at $-x_j$. These witnesses may be different. Suppose each occupies at most $w$ sites in an interval of length at most $b$. Put $N=n-b+1>0$. Then, for an absolute constant $C$,

```math
  \frac rQ\ge 1-\frac{k}{p}
            -C k 2^w\sqrt{\frac{w(w-1)+1}{N}}.                          \tag{2}
```

For a fixed negative coordinate, the overlap graph of the $N$ shifts of its witness has maximum degree at most $w(w-1)$. Take at least $t=N/(w(w-1)+1)$ disjoint translates, rounding their number up. Their nonzero secondary differences are $d_i$. The independent-block Fourier comparison bounds the conditional collision probability for this one secondary coordinate by

```math
   \frac1p\sum_{h\bmod p}\prod_i
       \left(1-4^{1-w}\sin^2(\pi h d_i/p)\right).
```

The real parts of all the other block contributions can only improve this bound. Hölder's inequality, with all exponents equal to the number of translates, bounds the displayed expression by the average of $(1-4^{1-w}\sin^2(\pi h/p))^t$. Indeed multiplication by each $d_i$ permutes the field. For $0\le h\le p/2$ use $\sin(\pi h/p)\ge2h/p$. Comparing the resulting decreasing Gaussian sum with its integral gives at most $1/p+C2^w/\sqrt t$. The union bound over the negative coordinates proves (2). In particular for $w\le(1/2-\epsilon)\log_2 N$ and $kw=o(N^\epsilon)$, almost every positive collision passes all the negative tests as $N,p\to\infty$, provided $k=o(p)$. [Independent-block Fourier comparison](how-one-signed-relation-changes-the-joint-collision-rate.md#disjoint-translated-witnesses)

## Sharpness of the exponents

For arbitrary additive readings the weight and the number of negative tests incur separate exponential losses.

- Take $w=m+1$, positive weights $1,2,\ldots,m,A$ with $A=m(m+1)/2$, and $p>2A$, $m\ge3$. Let the secondary reading return the last bit. The positive sums with last bit zero or one can agree only at $A$, where each side has a unique word. The two orientations give $r=2\cdot4^{-w}$ and $Q\ge1/(2A+1)$. Thus $r/Q\le O(w^2)4^{-w}$ even for distinct nonzero positive weights.
- For the step involving an arbitrary secondary law, let its endpoints be uniform on binary vectors of weight $\lfloor k/2\rfloor$ in $\mathbb F_p^k$ and take all forbidden differences equal to $-1$. Every pair of distinct vectors differs by $-1$ in at least one coordinate. The probability of avoiding them is $1/\binom{k}{\lfloor k/2\rfloor}$. This establishes the exponential scale of the factor $2^{-k}$ as $p$ grows.

For the actual power readings, a fixed fractional improvement in the coefficient $2^k-1$ in the entropy bound would imply Lehmer's conjecture. Indeed, under failure choose a fixed power-stable nontorsion unit with logarithmic measure $H$ arbitrarily close to zero. Put $T=2^k-1$. The $k$ positive minimal polynomials are distinct and their product has log measure $TH$. On the split prime reductions of the small-unit construction, all positive collisions lift simultaneously. Their probability is at most $\exp(-n I(TH))$, where $I(t)/t\to1$ as $t\downarrow0$. The ordinary fair entropy is at most the log of the native support, bounded by $nH+O_{\alpha}(\log n)$. The same construction gives a fixed common witness of some finite weight for this source. Thus (1) bounds $-\ln r$ from above by $T h_n(x)+O_{\alpha,k}(1)$ while the positive atom estimate bounds it from below by $n I(TH)$. Let the split primes grow for each fixed unit, then send $H$ to zero. The ratio $(-\ln r)/h_n(x)$ tends to $T$ in this iterated limiting sense. [Power-stable construction and native transfer](counting-one-binary-collision-through-successive-squarings.md#split-reductions-in-the-absence-of-a-gap)
