# An exact radius test using random parities on unrevealed sites

A power series of **prediction biases alone** distinguishes uniform exponential growth from failure at any rate. At width $2n=2^{j+1}$ predict the parity of about $j$ different bits in the first half. The predictor receives the total and a random set of other bit values. The tested parity need not be determined by the first half sum. This change permits a lower bound by looking at two independent words sampled from the same observed class.

## A finite experiment

Take any prime $p$, nonzero multiplier $x$, and independent fair bits $B_i$ on $[0,2n)$. Write

~~~math
       Z=\sum_{i=0}^{2n-1} B_i x^i\bmod p,\qquad
       b=\mathsf H(Z)/(2n),\qquad X_i=(-1)^{B_i}.
~~~

Entropies are in nats. For fixed $u\in[0,1]$ retain each position independently with probability $u$. Reveal the mask $M$ of retained positions and the values of **all unretained bits**. Let $\mathcal O$ consist of this information and $Z$. Take $S$ to be an independent uniform $t$-element subset of $[0,n)$, where $2\le t\le n$ is even. Put

~~~math
  D_t(u)=\mathbb E\left[1_{\{S\subseteq M\}}
        \left(\mathbb E\left[\prod_{i\in S} X_i\ \middle|\ \mathcal O,S\right]\right)^2
                     \right],\qquad
                D_t=\int_0^1 D_t(u)\,du .
~~~

Giving zero score if any tested bit was revealed is important. The inner conditional mean is the difference of the two parity counts divided by their sum. Its absolute value is twice the advantage over guessing. The integration also has a finite implementation. Sample the number of retained sites uniformly from $0,\ldots,2n$, then a uniform subset of that size. Indeed a particular mask of size $k$ has integrated probability $1/((2n+1)\binom{2n}{k})$ by the beta integral. Thus $D_t$ is rational.

Write $\rho=d/n$, where $d$ is the maximum number of positions in $[0,n)$ whose binary sums are all distinct.

**Theorem.** For absolute constants $c,C>0$,

~~~math
 \boxed{\displaystyle
   c\,\rho^{1+1/t}-C\sqrt{t/n}
        \ \le\ D_t^{1/t}
        \ \le\ \sup_{0\le u\le1}D_t(u)^{1/t}
        \ \le\ C(b+t/n).}                                            \tag{1}
~~~

In fact for every $u\in[c_0\rho,2c_0\rho]$ with a suitable absolute $c_0>0$,

~~~math
                    D_t(u)^{1/t}\ge c\rho-C\sqrt{t/n}.                \tag{2}
~~~

## The radius criterion

At $n=2^j$ take the [entropy minimizing pair](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient) at prime bit length $4n^2$. Set $t_j=2\lceil j/2\rceil$, use the preceding experiment with $t=t_j$, and form

~~~math
                      \mathcal G(z)=\sum_{j\ge16}D_{t_j}z^j .
~~~

**Corollary.** Uniform exponential growth is equivalent to $\mathcal G$ having finite radius of convergence. Here uniform growth means at least $\exp(c m)$ ordinary binary sums on the first $m$ powers for every sufficiently large prime of bit length $m$ and every multiplier of order at least $m$, for some absolute $c>0$.

Indeed the [minimum criterion](an-abel-test-counting-runs-of-missing-short-fibers.md#what-one-success-controls) gives $b\to0$ under failure, so (1) makes the series entire, since $t_j/j\to1$. Under growth, $b$ stays bounded below. The [binary Sauer bound](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) gives

~~~math
       b\le n^{-1}\ln\sum_{k\le d}\binom nk
               \le \rho\big(1+\ln(1/\rho)\big).
~~~

Here the support of the total is at most the product of the two equal half support sizes. For the last inequality bound the sum by $\rho^{-d}(1+\rho)^n$. Hence $\rho$ stays bounded below and (1) gives $D_{t_j}\ge\exp(-C'j)$ eventually. This proves the assertion.

In fact at the minimizing pairs (1) implies

~~~math
          \frac{b}{1+\ln(1/b)}
               \ll D_{t_j}^{1/t_j}\ll b
~~~

for all sufficiently large $j$. Indeed $\rho\gg b/(1+\ln(1/b))$ by the preceding bound. Also $\rho^{1/t_j}\ge n^{-1/t_j}\ge1/2$ and $b\gg (\ln j/j)^3$ by the minimum criterion. The error terms are therefore negligible.

Unlike the [criterion combining two series](abel-means-of-failed-tests-and-the-radius-of-the-parity-series.md), this equivalence needs no estimate for runs of failed tests. The coefficients are different. The remaining task is to prove any inverse polynomial lower bound in $n$ for these coefficients along an unbounded subsequence.

## Upper bound by the cube noise inequality

Fix the mask and disclosed bits. The remaining bits form a uniform cube. A particular total $z$ with probability $p_z>0$ defines a fiber of that density in the cube. Write $f$ for its indicator divided by $p_z$. Its Walsh coefficient on a retained subset $S$ is exactly the conditional mean of the corresponding parity sign. For $0<v<1$ the usual cube noise estimate gives

~~~math
    \sum_S v^{|S|}\widehat f(S)^2
       \le \|f\|_{1+v}^2=p_z^{-2v/(1+v)} .                            \tag{3}
~~~

Here the sum is over all subsets of the retained bits on both sides. For completeness the operator multiplying each Walsh coefficient by $v^{|S|/2}$ averages by independent random sign flips with mean sign $\sqrt v$. On one bit with nonnegative values $a\pm c$ the required norm bound is

~~~math
    (a^2+vc^2)^{(1+v)/2}
             \le ((a+c)^{1+v}+(a-c)^{1+v})/2 .
~~~

Divide by $a^{1+v}$ for $a>0$. The left side is at most $1+v(1+v)(c/a)^2/2$ by concavity, and the right side is at least this by the binomial series with nonnegative even coefficients and continuity at the endpoints. The case $a=0$ is trivial. Tensorize by applying the one-bit estimate in the last coordinate after averaging in the others. Minkowski moves the resulting inner $L^{1+v}$ norm outside the $L^2$ norm since $1+v\le2$, and induction bounds the inner $L^2$ norm in the other variables. Parseval gives (3).

Average over the total. By the [Rényi bound for binary sums](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md) with order $(1-v)/(1+v)$,

~~~math
      \sum_z p_z^{(1-v)/(1+v)}
            \le \exp\left(\frac{2v}{1-v}\,2nb\right).
~~~

Indeed the entropy for any fixed mask and disclosed bits is at most $2nb$ by adding back independent bits. Retaining only the terms with $S$ in the left half and of size $t$, then averaging over masks, gives

~~~math
           \binom nt v^t D_t(u)
                    \le \exp\left(\frac{4vnb}{1-v}\right).
~~~

Take $v=t/(2(t+nb))$ and use $\binom nt\ge(n/t)^t$ to prove the upper bound in (1).

## Two words from one observed class

At fixed $u$, given $\mathcal O$ draw two independent words from the posterior law and denote their signs by $X_i$ and $X'_i$. Define

~~~math
           Y_i=1_{\{i\in M\}} X_iX'_i\quad(0\le i\lt n),\qquad
             Q=\frac1n\sum_{i=0}^{n-1}Y_i .
~~~

For any fixed subset $S$ the expectation of $\prod_{i\in S}Y_i$ is nonnegative and is exactly the score for that subset by conditional independence. For a realization of the two words write $J=\sum_iY_i$ and $m=\sum_i|Y_i|$. Define $P_k$ by

~~~math
       \prod_i(1+zY_i)=\sum_{k=0}^n P_k z^k/k! .
~~~

Thus $\mathbb E P_t=(n)_t D_t(u)$ where $(n)_t=n(n-1)\cdots(n-t+1)$. The logarithmic derivative gives

~~~math
       P_0=1,\quad P_1=J,\qquad
       P_{k+1}=J P_k-k(m-k+1)P_{k-1}.
~~~

When $|J|\ge2\sqrt{tn}$, the successive ratios after replacing $J$ by $|J|$ are at least $|J|/2$ through step $t$. This follows by induction since $k(m-k+1)\le tn$ and $m\ge |J|\ge t$. Since $t$ is even, $P_t\ge(|J|/2)^t$. When $|J|<2\sqrt{tn}$ the same recursion gives $|P_t|\le(3\sqrt{tn})^t$ by induction through $\min(t,m)$ and vanishing above $m$. We conclude

~~~math
   D_t(u)\ge\mathbb E P_t/n^t
      \ge (\mathbb E Q/2)^t-2(3\sqrt{t/n})^t,
       \qquad D_t(u)^{1/t}\ge\mathbb E Q/2-6\sqrt{t/n}.               \tag{4}
~~~

Here $\mathbb E P_t\ge0$ and we used Jensen's inequality. This avoids a loss from the probability of repeated positions, which could otherwise dominate a small exponential lower bound.

## Positive overlap on an interval of mask densities

Let $h(u)$ be the entropy of the total given the mask and disclosed bits. Equivalently this is the expected entropy of the sum on retained positions alone. With $L=\ln2$, the [translated dissociated estimate (4)](../2026-12-18/a-tauberian-test-at-the-information-threshold-of-an-ordinary-random-mask.md#what-fixes-the-scale) at length $2n$ gives

~~~math
             2n(Lu-2u^2/\rho)\le h(u)\le2n Lu .
~~~

The function is concave. Its derivative is the sum over all sites of the information obtained about the site's bit when forcibly retained with the other sites masked at density $u$. Indeed differentiate the independent mask probabilities one at a time. The entropy increment on including a bit is its mutual information with the sum, and adding independent noise from more retained sites only decreases this information. Hence for $0<u\le1/2$,

~~~math
               h'(u)\ge\frac{h(2u)-h(u)}{u}
                                   \ge 2n(L-8u/\rho).
~~~

Each of the $n$ right sites contributes at most $L$. Thus on $[c_0\rho,2c_0\rho]$ with $c_0=L/64$, the left sites contribute at least $nL/2$.

For a forcibly retained bit with posterior sign mean $z$, the information contribution is the expectation of its binary relative entropy from the fair law. That relative entropy is at most $z^2$ by $\ln(1+x)\le x$. Returning to random retention costs a factor $u$. By conditional independence of the posterior words,

~~~math
    \mathbb E Q
       =n^{-1}\sum_{i\lt n}\mathbb E\left[1_{\{i\in M\}}
                                \mathbb E[X_i\mid\mathcal O]^2\right]
       \ge uL/2 .
~~~

This proves (2) by (4). Integrating over the interval of length $c_0\rho$ and taking $`t`$th roots gives (1).

## A linear lower bound outside a set with finite reciprocal sum

Here is a stronger comparison at the minimizing pairs. Keep $n=2^j$, $t=t_j$, and let $b_j$ denote the selected Shannon rate at length $2^{j+1}$. In particular $b_j$ now denotes the entropy rate, without any run statistic. Write $\rho_j$ for the fractional size of the largest dissociated subset of the left half, and

~~~math
                   q_{*,j}=\max_{0\le u\le1}\mathbb E Q
~~~

for the best one-bit score. The [finite minimum theorem](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) implies that $b_j$ is eventually nonincreasing. Put $b_\infty=\lim_j b_j$.

**Theorem.** There is an absolute $c>0$ such that the exceptional set

~~~math
                E=\{j\ge16:\rho_j\lt c b_j\}
~~~

satisfies $\sum_{j\in E}1/j<\infty$. More precisely, for all sufficiently large $J$,

~~~math
 \boxed{\displaystyle
         \sum_{\substack{j\in E\\j\ge J}}\frac1j
          \ll \frac{b_J^{1/3}-b_\infty^{1/3}}{1+\ln(1/b_J)} .}          \tag{5}
~~~

Outside $E$, for all sufficiently large indices,

~~~math
               q_{*,j}\asymp D_{t_j}^{1/t_j}\asymp\rho_j\asymp b_j .
                                                                        \tag{6}
~~~

All constants are absolute and the choice at ties is arbitrary. Neither assertion assumes a rate of decay or failure of growth.

### Lower bound from the native masks

At an individual sufficiently large $j$ write $b=b_j$. The selected partition at length $2n$, with all word labels, coincides with that of a minimizing nontorsion unit $\alpha$ by the finite minimum theorem. Write $k$ for its algebraic degree and $H=\ln M(\alpha)$. There is an absolute constant such that

~~~math
                         \rho_j\gg\min(H,1).                           \tag{7}
~~~

Indeed use the [native erasure estimate (7)](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure) on $n$ sites with $h=\min(H,1/K)$, $K$ a sufficiently large absolute constant, and retention $v=Kh$. The estimate and Jensen's inequality give expected negative log peak at least $nh/2$. The labeled partition transfers to every left mask by fixing all unused bits to zero. By the [masked Sauer bound](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations), the expected log support of this same mask is at most $C n\rho_j\ln(1+Kh/\rho_j)$. Log support dominates negative log peak, so $h/\rho_j$ is bounded. This proves (7).

### Summing the cost of a large degree

By the [embedding count](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md), the support at this unit has size at most $(1+4n)^k\exp((2n-1)H)$. Thus

~~~math
                           b\le H+Ckj/n .                              \tag{8}
~~~

Suppose $b$ is below a sufficiently small absolute constant. Write $I$ for the last Shannon entropy increment at length $2n$ at this unit. By the [first-bit loss estimate after (11)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#consequences-at-small-rates),

~~~math
                 k b^{-1/3}\ln(1/b)\ll 2n(b-I).
~~~

At this same unit the next $2n$ increments are at most $I$ by concavity, so $4n b_{j+1}\le2nb+2n I$ by minimization at length $4n$. In particular $b-I\le2(b_j-b_{j+1})$. No identification of the minimizers at successive widths is required. Combining with (8) gives

~~~math
       \frac1j\left(1-\frac H b\right)_+
          \ll \frac{b_j-b_{j+1}}{b_j^{2/3}(1+\ln(1/b_j))}.              \tag{9}
~~~

Choose $c$ in the exceptional set definition small enough that (7) implies $H<b/2$ on $E$. Decrease $c$ further so the ordinary Sauer bound $b\le\rho_j(1+\ln(1/\rho_j))$ excludes all exceptions above the small-rate threshold. Thus (9) holds on every sufficiently late exception, with left side at least $1/(2j)$. Sum using

~~~math
    (b_j-b_{j+1})b_j^{-2/3}
               \le 3\big(b_j^{1/3}-b_{j+1}^{1/3}\big)
~~~

and monotonicity of $1+\ln(1/b_j)$ to obtain (5).

Finally $n\rho_j\ln2\le 2nb$ by conditioning on the bits off a dissociated subset. The overlap lower bound gives $`q_{*,j}\gg\rho_j`$, and $`q_{*,j}\le4b`$ since the sum of squared posterior sign means over retained sites is at most twice the information about the retained word, in expectation. Indeed at a fixed mask use the binary relative entropy lower bound $z^2/2$ for sign mean $z$, conditional entropy subadditivity and independence before the total is revealed. The information is at most $2nb$. Now (1) gives the remaining comparisons, using $\rho_j^{1/t_j}\ge1/2$ and $b\gg(\ln j/j)^3$. This proves (6).
