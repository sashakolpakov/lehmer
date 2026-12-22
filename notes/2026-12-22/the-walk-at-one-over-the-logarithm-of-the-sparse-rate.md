# The walk at one over the logarithm of the sparse rate

For a small unit we consider the sum of $k$ uniformly sampled powers with **no positions disclosed**. We give a sufficient condition for recovering the full entropy of the sparse positions, and two tests for a positive fraction. One uses only positive entries of a projection column, the other an angular grid. Together they constrain a failure at this sample size to an intermediate range of fourth moments.

## The sample size

Let $\alpha$ run through nontorsion algebraic units of degree $d$ and log Mahler measure $H\to0$. Put

~~~math
       L=\ln(1/H),\qquad M=nH,\qquad d\ln(6n)=o(M),\qquad
       k\sim\lambda M/L
~~~

for a fixed $\lambda>0$. Write $`V_k`$ for the entropy in nats of $`\sum_{j=1}^k\alpha^{I_j}`$ with the $`I_j`$ independent uniform integers from $[0,n)$. Write $`U_k`$ for the same quantity with sampling without replacement. These are the two walks in [the hidden-position experiment](hiding-the-positions-of-an-ordinary-subset-sum-at-the-abel-transition.md). All conclusions hold also on reducing $\alpha$ at **any** $n$-bit prime. Indeed the absolute norm of a nonzero difference is at most $e^M(2k)^d\lt p$.

Both entropies are at most $(\min(1,\lambda)+o(1))M$. The embedding count gives $M+O(d\ln(6n))$ and counting multiplicities gives $\ln\binom{n+k-1}{k}=(\lambda+o(1))M$.

In the tests below one can take any conjugation-invariant sublist of the contracting roots, with total log mass $`h=\sum_z -\ln|z|\sim\gamma H`$ for a fixed $\gamma>0$. One can also use inverses of expanding roots, reversing the word and multiplying the result by the same nonzero scalar.

* Project $`e_0`$ orthogonally in real $`\ell^2(\mathbb N_0)`$ onto the span of the real and imaginary parts of $`(z^j)_{j\ge0}`$ for the selected roots. Normalize the projection to have initial entry one and write $`v_j`$ for its entries. If for some fixed $`0<c\le1`$
  ~~~math
             \#\{j\ge1:v_j>L^{-2}\}
                      \le H^{-1+c-o(1)},
  ~~~
  then
  ~~~math
     \boxed{\displaystyle
           \min(U_k,V_k)\ge(\min(\gamma,\lambda c)-o(1))M.}           \tag{1}
  ~~~
  In particular, for $h\sim H$ and only $H^{-o(1)}$ such entries this attains the upper bound. A weaker sufficient condition for a positive fraction is $`h\sum_{j\ge1}(v_j)_+^4\le H^c`$, by counting the indicated entries.
* For an integer $m\ge1$ put each selected root in the cell of its nearest grid angle $2\pi b/m$. Let $`h_b`$ be the total log mass in that cell. With distances in radians put
  ~~~math
       \beta=m\left(\max_z\mathop{\mathrm{dist}}(\arg z,2\pi b(z)/m)
                                      +3\max_b h_b\right).
  ~~~
  If $\beta\le H^c$ for some fixed $c>0$, then with an absolute implied constant
  ~~~math
             \boxed{\displaystyle
             \min(U_k,V_k)\gg \min(\gamma,c\lambda)M.}               \tag{2}
  ~~~
  In particular this covers any fixed positive fraction of log mass carried by one real contracting root, by taking $m=2$ and selecting that root alone.

Consequently if either entropy is $o(M)$, **every** conjugation-invariant selection of mass $\gg H$ satisfies

~~~math
 h\sum_{j\ge1}v_j^4=o(1),\qquad
 h\sum_{j\ge1}(v_j)_+^4=H^{o(1)}.                                  \tag{3}
~~~

Indeed if the first bound fails, the [grid extraction theorem (1)](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#statement) supplies a further selection of mass $\gg H$ and $\beta\le H^{c'}$ for some fixed $c'>0$ on a subsequence, contradicting (2). If the second fails, use (1) on a subsequence. In both arguments we may pass to a limiting positive mass fraction. The upper bound $`h\sum_{j\ge1}v_j^4=O(1)`$ follows from the projection identities below. Thus (3) requires a vanishing fourth moment with **no fixed power saving**, even on the positive entries alone.

## Passing to Poisson digits

For $t=k/n$ let $`P_n`$ denote the reading of independent Poisson digits $`B_i`$ of mean $t$ on the $n$ positions. Then

~~~math
             U_k=\mathsf H(P_n)+o(M),\qquad
             V_k=\mathsf H(P_n)+o(M).                              \tag{4}
~~~

In fact, conditional on their total, Poisson digits distribute that many independent uniform draws. The total has entropy $O(\ln(2n))$ by comparison with the geometric distribution. It differs from $k$ by $O(\sqrt k)$ in mean absolute deviation. Coupling the lists by initial segments costs at most $\ln n$ per extra draw in either direction, by adding or subtracting that summand. Thus the error for $`V_k`$ is $O((1+\sqrt k)\ln(2n))=o(M)$. Here $L\le\ln n$ eventually and the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $H\gg 1/\ln^3(2d)$, so $M\gg n/\ln^3(2n)$.

For $`U_k`$, first retain just the indicator at each occupied site. The entropy of the vector of discarded counts is $O(nt^2\ln(2/t))=o(M)$ by comparison coordinatewise with geometric variables of the same mean $t-1+e^{-t}=O(t^2)$. Add independent Bernoulli corrections on the zero sites to raise the marginal occupation probability from $1-e^{-t}$ to $t$. The vector of corrections has entropy of the same order. We now have independent Bernoulli digits of mean $t$. Condition on their total and use the same argument with a uniform random ordering without replacement. This proves (4).

## A statistic for one new digit

The [projection identities](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#from-the-projection-to-additive-energy) give

~~~math
    v_0=1,\qquad \sum_{j\ge0}v_j^2=(1-e^{-2h})^{-1},\qquad
    |v_j|\le1 .
~~~

For the last assertion, the column norms of the projection are nonincreasing. Indeed the span is invariant under the left shift, a contraction, and the $`j`$th evaluation functional is the initial one after $j$ shifts.

Given the reading and the digits before $i$, subtract their contribution and divide by $\alpha^i$. Evaluation at the selected roots determines the linear statistic

~~~math
        T_i=B_i+\sum_{j=1}^{n-1-i}v_j(B_{i+j}-t).
~~~

This holds since $v$ belongs to the real span of the specified sequences. With $`B_i\ge1`$ the event $`E_i=\{T_i\ge1-L^{-1/4}\}`$ has probability $1-o(1)$ uniformly in $i$, since the variance of the centered tail is at most $t/(1-e^{-2h})=O(1/L)$.

For the null case $`B_i=0`$ take an exceptional set $D$ of positive entries at indices $j\ge1$, with $`|D|\le H^{-1+c-o(1)}`$. The probability of any nonzero digit in those future positions is at most $`t|D|\le e^{-(c-o(1))L}`$. In the absence of such digits their centered contributions are nonpositive. Fix $\tau>0$. On the remaining indices the centered sum has log moment at $\tau L$ bounded by

~~~math
 t\sum_{j\ge1,\ j\notin D}
       \big(e^{\tau L v_j}-1-\tau L v_j\big).
~~~

For (1) take $`D=\{j\ge1:v_j>L^{-2}\}`$. On each other index the summand is at most $`(1+O_\tau(1/L))(\tau L v_j)^2/2`$, including **all** negative entries by the one-sided Taylor bound. Hence the log moment is at most

~~~math
       (1+o(1))\frac{t\tau^2L^2}{2(1-e^{-2h})}
                    =\left(\frac{\lambda\tau^2}{4\gamma}+o(1)\right)L.
~~~

Exponential Markov at $\tau=2\gamma/\lambda$ then bounds the unconditional probability of $`E_i`$ by

~~~math
     \Pr(B_i\ge1)+t|D|+\exp(-(\gamma/\lambda-o(1))L)
                   \le \exp(-(\min(c,\gamma/\lambda)-o(1))L).
~~~

By data processing, the conditional information about $`B_i`$ in the reading given its past is at least the information between $`\mathbf1_{\{B_i\ge1\}}`$ and $`\mathbf1_{E_i}`$. In the expression for this last information as mean relative entropy keep only the case $`B_i\ge1`$. For an event of conditional probability $u$ and unconditional probability $v$, the binary divergence is at least $u\ln(1/v)-\ln2$. Thus the contribution is at least

~~~math
                  t L\big(\min(c,\gamma/\lambda)-o(1)\big).
~~~

Sum by the chain rule and apply (4) to obtain (1).

There is a more flexible test when many entries are moderately large. For the same bound on $`|D|`$ suppose there are fixed $`\tau_0,C>0`$ such that

~~~math
           H\sum_{j\ge1,\ j\notin D} v_j^2
                       \exp\big(\tau_0 L(v_j)_+\big)\le C.           \tag{5}
~~~

Then $`\min(U_k,V_k)\gg_{c,\tau_0,C,\lambda} M`$. Indeed at $`0<\tau\le\tau_0`$ the log moment is at most $(C\lambda\tau^2/2+o(1))L$ by Taylor's integral formula. Choosing $\tau$ sufficiently small gives an exponent at least $\tau/2$ in the Markov bound. Failure of a positive fraction requires the left side of (5) to diverge for every fixed $`\tau_0>0`$ even after removal of any allowed exceptional set.

## Transferring a walk on a grid

Fix the unit and $t>0$ temporarily. Let $`P_N(t)`$ denote the Poisson reading at width $N$, $`f_N(t)`$ its entropy, and $`D_j`$ the relative entropy of its law translated by $\alpha^j$ against the original law. For $`0\le j<N`$,

~~~math
                      \sum_{j=0}^{N-1}D_j\le f_N(t)/t .              \tag{6}
~~~

Indeed the entropy increment on adding independent Poisson digits of mean $a$ equals the information about that fresh reading in the sum. It decreases with the initial time by data processing, so at time $t$ it is at most $`f_N(t)/\lfloor t/a\rfloor`$ for $`0<a<t`$. In its expression as a mean divergence against the law at $t+a$, retain only single jumps. Their probabilities are $ae^{-Na}$ for each given position. Divide by $a$ and let $a\downarrow0$ with $N$ fixed, using lower semicontinuity of relative entropy as in the [translation estimate (5)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-cost-of-translating-poisson-noise). This version needs only positive jumps.

Let $w$ be arbitrarily large at the fixed unit and grid. By the [moving Gaussian covariance theorem (1)](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test) there is a sum $Y$ of $l$ **independent** random powers from $[0,w)$ such that, with $B=\ln(1/\beta)$,

~~~math
           l\le Cwh/B,\qquad \mathsf H(Y)\ge wh(1-C/B).
~~~

Independence follows from the [deterministic schedule](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#moving-the-covariance), which uses a fresh independent rounding at each selected time. All signs are positive. Take $N=2w$ and add $\alpha^a Y$ to the independent Poisson sum, where $a$ is any integer in $[0,w)$. The resulting entropy is at least $\mathsf H(Y)$ by conditioning on the Poisson sum. It is at most $`f_{2w}(t)`$ plus the individual information gains of the $l$ independent steps against just the Poisson sum, by data processing. If a step has random exponent $J$ before shifting, its gain is at most $`\mathbb E D_{a+J}`$ by using the original Poisson law as reference in the mean relative entropy. Average over $a$ and use (6) to conclude

~~~math
       wh(1-C/B)\le f_{2w}(t)\left(1+\frac{l}{wt}\right)
                 \le f_{2w}(t)\left(1+\frac{Ch}{Bt}\right).
~~~

At each fixed unit and $t$ the sequence $`f_N(t)`$ is subadditive in $N$ by splitting the positions. Hence its rate converges to its infimum. Letting $w\to\infty$ proves $`f_n(t)\gg n\min(h,Bt)`$ at **every** width for sufficiently large $B$. We may now take $t=k/n$ and $B\ge cL$. Equation (4) proves (2).

These bounds do not exclude the regime in (3). The remaining issue is whether a positive fraction of the sparse entropy can be recovered there without an angular grid of power accuracy.
