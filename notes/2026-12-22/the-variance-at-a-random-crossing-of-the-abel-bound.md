# The variance at a random crossing of the Abel bound

## A finite test with a non-strict bound at every input

Take an odd $n$-bit prime $p$ and $x$ of order at least $n$. Positions are $0,\ldots,n-1$. For $`r\in\mathbb F_p`$ put

~~~math
 F_i(r)=\frac{4}{5-3\cos(2\pi r x^i/p)},\qquad
 G(r)=\frac1n\sum_i F_i(r).
~~~

Draw positions independently and uniformly, **with** replacement. Start with the uniform probability measure on the frequencies $r$. After each draw $i$, multiply the current measure by $`F_i`$ and normalize to mass one. Write $`\nu_k`$ for the law after the first $k$ positions, conditional on the list. Use

~~~math
 b_k=\mathbb E_{\nu_k}G-1,\qquad
 V_k=\mathop{\mathrm{Var}}_{\nu_k}G,\qquad u_k=\mathbb E b_k ,
~~~

where the outer expectation is over lists. The numbers $`b_k`$ increase weakly on every path and lie in $[0,1]$. We prove the two-sided estimate

~~~math
                 \tfrac12\mathbb E V_k
              \ \le\ u_{k+1}-u_k\ \le\ \mathbb E V_k .               \tag{1}
~~~

The following is a sufficient inequality for uniform exponential growth of ordinary binary sums.

> There are absolute $C,c>0$ such that $`\mathbb E V_k\le C/k`$ for all eligible inputs and $1\le k\le cn$.

In fact far less uniformity is needed. For $`0<z<1`$ form the finite Abel average

~~~math
 P(z)=(1-z)\sum_{k=0}^{n-1}u_k z^k+z^n .
~~~

For every input, uniformly in $z$,

~~~math
 \boxed{\displaystyle
          2\ln2\, (P(z)-P(z^2))\ \le\ \tfrac12\ln2.}               \tag{2}
~~~

The strict inequality with a fixed positive margin for $z=e^{-1/h}$, $1\le h\le cn$ for some $c>0$ and all sufficiently large inputs, is **equivalent** to uniform growth. This gets the exact non-strict bound for a different statistic at the same scale as the [weighted difference count](abel-averaging-and-recovery-for-differences-in-one-class.md#a-finite-inequality). At fixed multiples of the critical scale the two statistics have the same limit on the sequence forced by failure.

## What a counterexample would require

On any sequence with vanishing [last block defect](a-finite-abel-test-at-the-last-whole-block.md#the-finite-average), write $S$ for the log number of ordinary sums, $L=S/\ln2$. Thus $L\to\infty$ and $L=o(n)$. The hypothesis is that the increase of the log count on extending the word from $n$ to $n\lfloor\ln(p)/S\rfloor$ sites is asymptotic to $\ln p$. Failure of uniform growth supplies such a sequence. For every fixed $\delta\in(0,1)$,

~~~math
 \boxed{\displaystyle
 u_{\lfloor(1-\delta)L\rfloor}\to0,\qquad
 u_{\lceil(1+\delta)L\rceil}\to1.}                                  \tag{3}
~~~

Consequently almost the whole increase in (1) occurs on $o(L)$ consecutive sample sizes. In particular $`\max_{k\sim L} k\mathbb E V_k`$ is unbounded, in the sense that one can choose $k/L\to1$ with $`k\mathbb E V_k\to\infty`$.

There is also a result about **one list**. Independently pick a uniform number $U$ in any fixed interval $[a,b]\subset(0,1)$ of positive length. Let $\tau$ be the first $k$ with $`b_k\ge U`$, using $\tau=\infty$ if the crossing has not occurred by $n$. Then in probability,

~~~math
       \boxed{\displaystyle
       \tau/L\to1,\qquad
       \tau\min(V_{\tau-1},V_\tau)\longrightarrow\infty .}            \tag{4}
~~~

Use zero for the second statistic if the crossing is missing or at zero. In particular a mean variance dominated by rare lists would not suffice. The same divergence holds for the variance at the exact level $U$ by interpolating the last step, as shown below.

## Positivity, normalization and the sharp bound

Write $`\theta_i=2\pi r x^i/p`$. The Poisson kernel gives

~~~math
 F_i=\sum_{l\in\mathbb Z}3^{-|l|} e^{\mathrm i l\theta_i},
 \qquad
 \ln F_i=\ln(8/9)+2\sum_{l\ge1}\frac{3^{-l}}l\cos(l\theta_i).
~~~

In particular $`1/2\le F_i\le2`$. Every cosine character has nonnegative mean and any two have nonnegative covariance under $`\nu_k`$. The first assertion follows from the nonnegative Fourier coefficients of the density. Here is the two-copy argument for the second. Use independent uniform $v,w$ and write the two frequencies as $v+w,v-w$. This preserves uniform product measure since $p$ is odd. In the product of the two densities each pair of log terms becomes a positive multiple of $\cos(\theta(v))\cos(\theta(w))$ for a character angle $\theta$. Expanding the exponential expresses the product as a nonnegative combination of $H(v)H(w)$. The difference between the values of one tested cosine at the two frequencies is $-2\sin(\theta(v))\sin(\theta(w))$. Twice the covariance is the expectation of the product of two such differences, giving a sum of squares. Absolute convergence justifies the expansion. Thus all the $`F_i`$ also have nonnegative pairwise covariance, and $`1\le\nu_k(F_i)\le2`$, where $\nu(f)$ denotes expectation.

After appending $i$ the increase in $`b_k`$ is exactly

~~~math
                \frac{\mathop{\mathrm{Cov}}_{\nu_k}(G,F_i)}
                                  {\nu_k(F_i)} .
~~~

The numerator is nonnegative. Averaging it over $i$ gives precisely $`V_k`$. This proves monotonicity and (1), even conditional on the entire list so far. All of $`b_k,V_k`$ are rational. Indeed the sums over frequencies of products of $`F_i`$ are rational by grouping the series into residue classes modulo $p$ and summing geometric series before using character orthogonality.

Define a random integer $R$ in $[0,n]$ with cumulative probabilities $`u_k`$ up to $n-1$ and one at $n$. Then $P(z)=\mathbb E z^R$, so

~~~math
       \frac14-P(z)+P(z^2)=\mathbb E(z^R-1/2)^2.                     \tag{5}
~~~

This proves (2) with its exact remainder. At $z=e^{-1/h}$, tending to equality means exactly $R/h\to\ln2$ in probability, by boundedness and strict monotonicity of the exponential. Thus (3) gives $P(e^{-t/L})\to e^{-t}$ at every $t>0$ and attains the bound in the limit for $h$ nearest to $L/\ln2$.

## The jump from bounded integer digits

Write $`Z_k`$ for the uniform frequency mean of $`\prod_{j=1}^k F_{i_j}`$ on a fixed list, and $`q_k=\mathbb E\ln Z_k`$. We claim that on the sequence in (3), for $k/L\to w\in(0,\infty)$,

~~~math
            q_k=(k\ln2-S)_++o(L).                                   \tag{6}
~~~

One may first work with a uniform set of size $k$. Indeed the expected number of repeats on the list is at most $k(k-1)/(2n)=o(L)$. Fill the missing slots by a uniform sample from the unused positions. The resulting set is uniform by symmetry, and changing one factor changes the log integral by at most $\ln4$.

For the lower bound let $D$ be a nonnegative integer with probabilities $(2/3)3^{-j}$ at $j\ge0$. Then $`F_i/2`$ is the squared modulus of the characteristic function for $D x^i$. Hence $`Z_k/2^k`$ is the agreement probability for two sums of these independent digits. Requiring all digits in both words to be at most $B$ costs the factor $(1-3^{-B-1})^{2k}$. The [bounded-digit support estimate following (4)](the-critical-sample-size-after-the-last-whole-block.md#how-many-integral-readings-can-meet-one-residue) bounds the log number of possible sums by $S+o(S)$ for every fixed $B$. Apply Cauchy–Schwarz and use also $`Z_k\ge1`$ by retaining the constant term in each Fourier expansion. Letting $B$ increase proves the lower bound.

For the upper bound truncate the series for $`F_i`$ to $`|l|\le B`$, writing $`F_i^{(B)}`$ for the result. Its error is at most $3^{-B}$, so $`F_i^{(B)}\ge(1-2\cdot3^{-B})F_i>0`$ for $B\ge1$. The mean of the product of the truncated factors is the weighted count at value zero for digits $-B,\ldots,B$ with weights $`3^{-|l|}`$. By the [weighted alphabet bound (8)](every-local-classifier-in-a-nearly-largest-binary-fiber.md#a-flat-bound-for-vector-alphabets), its log is at most

~~~math
          \max\{0,\ k\ln(2-3^{-B})-S\}+o(L)
~~~

in probability. In one dimension the only choices for the affine span are a point and the entire line. Since the log integral is between zero and $k\ln2$, the same upper bound holds in expectation. Divide by the truncation factor in every coordinate and send $B$ to infinity. This proves (6).

The next draw gives

~~~math
 q_{k+1}-q_k=\mathbb E\frac1n\sum_i\ln\nu_k(F_i).
~~~

The increments are nondecreasing because every $`\nu_k(F_i)`$ is nondecreasing along the path by the same covariance calculation. For $1\le y\le2$,

~~~math
         (\ln2)(y-1)\le\ln y,\qquad
         (2-y)/2\le\ln2-\ln y .
~~~

Taking secants in (6) strictly below or above $L$ shows that the increments tend to zero or to $\ln2$, respectively. These inequalities then prove (3). In particular choosing a slowly decreasing relative window about $L$, the total increase in that window tends to one. This proves the assertion after (3) by (1).

## A stopping argument at any intermediate band

Choose integers $`l<r`$ both asymptotic to $L$ with $`u_l\to0`$ and $`u_r\to1`$. By monotonicity, $`\Pr(l<\tau\le r)\to1`$. For every $C>0$ the definition of the random level, followed by the conditional upper bound in (1), gives

~~~math
 \begin{aligned}
 \Pr(l<\tau\le r,\ L V_{\tau-1}\le C)
 &\le\frac1{b-a}\sum_{j=l}^{r-1}
         \mathbb E\left[1_{\{LV_j\le C\}}(b_{j+1}-b_j)\right]
 \\ &\le\frac{C(r-l)}{(b-a)L}\longrightarrow0 .
 \end{aligned}
~~~

At a step $i$ the new density relative to the previous one is between $1/4$ and $4$. Variance is the minimum over constants of the mean squared difference from that constant, so it also changes by at most this factor. This proves (4).

More precisely one may multiply the old density by $`1+t(F_i-1)`$ and normalize, with $0\le t\le1$. The resulting mean of $G$ minus one is continuous, and increases strictly on any step with positive increment by the same covariance identity. Thus the exact crossing measure exists and has variance within the same factor of the old variance. Equivalently it is a convex combination of the two endpoint measures.

This gives a weaker sufficient bound than a uniform mean estimate. It suffices that for one fixed band and some $c,C,\epsilon>0$ the probability of

~~~math
                  1\le\tau\le cn,\qquad \tau V_{\tau-1}>C
~~~

is at most $1-\epsilon$ at all sufficiently large inputs. This condition involves no knowledge of $S$.

## Removing nearby pairs and passing to a single trigonometric sum

The variance in the test has expansion

~~~math
 V_k=\frac1{n^2}\sum_{i,j}\mathop{\mathrm{Cov}}_{\nu_k}(F_i,F_j).
~~~

Terms at $`|i-j|\le A n/k`$ for any fixed $A$ contribute $`O_A(1/k)`$ since each factor is bounded. They can be omitted in (4). The estimate also survives removal of any prescribed $O(n^2/k)$ pairs, even chosen after seeing the list.

One can also use just $`C(r)=n^{-1}\sum_i\cos(2\pi r x^i/p)`$ if the variance bound is uniform in nonzero frequency dilations. In fact

~~~math
         G(r)-1=\sum_{l\ge1}2\cdot3^{-l} C(lr).
~~~

The weights sum to one, so convexity of squared norm after centering bounds $`V_k`$ by the same weighted mean of the variances of $C(lr)$. In particular it suffices to bound these by $O(1/k)$ uniformly through $`\lceil\log_3 k\rceil`$, the remaining terms contributing at most $1/k$.

## A direct bound from distinct subset sums

Let $d$ be the largest number of positions on which all binary sums are distinct. The estimate

~~~math
                b_k\ll\sqrt{k/d}+3^{1-p}\qquad(k\ge1)               \tag{7}
~~~

holds for every list, with an absolute constant. To prove it take a witnessing set $I$ of size $d$. The sets $(I+j)\cap[0,n)$ for $`|j|<n`$ retain distinctness and cover each index exactly $d$ times. For uniform $r$, $l$ nonzero modulo $p$ and $`0<t\le d/4`$, Jensen over the translates gives

~~~math
 \ln\mathbb E_r e^{tC(lr)}\le4t^2/d.
~~~

Indeed on one translate use the parameter $a=t(2n-1)/(nd)\le1/2$ in $e^{a\cos\theta}\le(1+a\cos\theta)e^{a^2}$. The product of the linear factors has uniform mean one, by distinctness. First separate the constant contribution from multiples of $p$, then apply Jensen to the remaining harmonics with the missing weight on zero. This gives
$`\ln\mathbb E_r e^{t(G-1)}\le4t^2/d+t3^{1-p}`$, since the weights on multiples of $p$ sum to at most $3^{1-p}$. The density of $`\nu_k`$ relative to the uniform law is at most $2^k$ by $`Z_k\ge1`$. Hence $`tb_k\le k\ln2+4t^2/d+t3^{1-p}`$. Use $t=\sqrt{kd}/4$ when $k\le d$ and the trivial bound otherwise.

Under uniform growth one has $d\gg n$ by the [shattered set argument](counting-distinct-disagreement-sets-inside-one-random-sample.md#from-a-sparse-sample-to-a-fixed-fraction). Thus for a sufficiently small fixed $c>0$, $P(e^{-1/h})$ is bounded strictly below $1/4$ for $1\le h\le cn$ and all sufficiently large inputs. Indeed the contribution of positive $`k<n`$ is $O(\sqrt{h/n}+3^{1-p})$ by Jensen for a geometric random variable, $`u_0\le3^{1-p}`$ by uniform orthogonality, and the last term is at most $e^{-1/c}$. This proves the other direction of the equivalence in (2). Equation (7) also precludes an early crossing of a fixed band when $c$ is sufficiently small in terms of its lower endpoint and the growth constant.

The variance estimate at a sparse crossing remains open. The elementary bound from the range of $G$ only gives $`V_k\le9/16`$. Estimate (1) gives $`\sum_{k\ge0}\mathbb E V_k\le2`$ for the infinite sampling experiment, but does not by itself prevent concentration on a short interval of indices.
