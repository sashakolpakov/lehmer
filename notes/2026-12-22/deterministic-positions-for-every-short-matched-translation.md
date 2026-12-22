# Deterministic positions for every short matched translation

The [large jump test](the-likelihood-ratio-of-a-shift-and-rare-positions-in-a-matched-list.md#large-jumps-at-single-positions) finds special positions after a random prefix. At short lengths we find **deterministic sets of positions, fixed before the first draw**, on both sides of the matching. They give a uniform improvement for every nonzero displacement, including displacements that have no known expression as a difference of two powers.

## The results

Use $1,x,\ldots,x^{n-1}$ at an $n$-bit prime with $x$ of order at least $n$, or at a nontorsion algebraic unit. Take $\sigma$ as in the [local cutoff and sampling theorem](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem), so $`0<\sigma\le\gamma`$, $\sigma\to0$. Put

~~~math
       M=n\sigma,\qquad L=\ln(1/\sigma),\qquad
       T=M/L,\qquad g=n/T=L/\sigma,\qquad T\to\infty .
~~~

Let $`\mu_m`$ be the sum law of $m$ independent uniform draws from these powers with repetitions. Use the matching fractions

~~~math
 B_m(y)=\sum_z\min(\mu_m(z),\mu_m(z-y)),\qquad
                       b_m=\max_{y\ne0}B_m(y).
~~~

Write $`b_0=0`$. The [amplification bound (2)](amplifying-matching-and-guessing-a-hidden-position.md#bounds) gives $`b_m\le(1+o(1))m/T`$. We prove for every fixed $`0<c<1-2/e`$ that

~~~math
     \boxed{\displaystyle
          \sup_{1\le m\le cT^2/n}\frac{T b_m}m\longrightarrow0 .}     \tag{1}
~~~

An empty supremum is taken as zero. On long reductions of small units with $\sigma$ equal to the log measure, this range goes up to order $n\sigma^2/L^2$. The [bound for separated powers](a-square-bound-for-matching-two-separated-powers.md#statement) goes further in length for its specific displacements.

Here is the structure behind (1). Suppose $1\le m=o(T)$ and along a sequence of nonzero targets $y$ we have

~~~math
                   p=m/T,\qquad B_m(y)/p\to a>0 .
~~~

Match with maximum mass and treat words of the same sum uniformly. Thus on the left a word of sum $z$ is matched with conditional probability

~~~math
             f=\min(1,\mu_m(z-y)/\mu_m(z)).
~~~

On the right use $-y$ in the same formula. Equivalently assign the common mass to each pair of fibers and sample uniformly in each fiber there. On each side order the indices by decreasing conditional matching probability given the first index. Take the first $\lfloor Cg\rfloor$ in this order for any fixed $C>0$. Then

~~~math
   \boxed{\displaystyle
      \Pr(\text{word hits this set}\mid\text{matched})
                          \ge 1-e^{-C}-o(1).}                       \tag{2}
~~~

In particular with $C=1$, at least a fraction $1-2/e-o(1)$ of the matched mass hits both prescribed sets, one on each side.

If $a=1$ then on each side there is a deterministic set $G$ of $(1+o(1))g$ indices for which

~~~math
                   \mathbb E|f-\mathbf1_{\{\text{hit }G\}}|=o(p).   \tag{3}
~~~

This expectation uses an ordinary uniform word. In this case $\liminf mn/T^2\ge1$. We also obtain a [restriction on the entropy of a single draw from a large subset](#a-draw-from-the-selected-indices) at lengths including the two-list matching length.

## Testing a submatching by many independent blocks

Let $0\le W\le f$ be **any symmetric function** of the $m$ draws, not necessarily a function of the sum. Set $\beta=\mathbb EW$. Denote the draws by $`I_i`$ and put

~~~math
   v_i=\mathbb E[W\mid I_1=i],\qquad
   w_1=m\,\mathop{\mathrm{Var}}(v_{I_1}).
~~~

We claim, uniformly over these choices,

~~~math
                 \boxed{\displaystyle w_1\ge \beta^2/p-o(p).}       \tag{4}
~~~

Fix $`0<u<1`$, set $r=\lfloor u/p\rfloor$ and concatenate $r$ independent blocks of length $m$. Let $Z$ be the total sum. Let $X$ be the sum of the $r$ values of $W$, and let $Y$ be its conditional mean given the unordered list of all $rm$ indices. Thus $Y$ is $r$ times the average of $W$ over the $m$-subsets of the slots.

For fixed $\epsilon>0$ let $E$ be the set of possible sums $z$ with $`\mu_{rm}(z-y)<\epsilon\mu_{rm}(z)`$. We have

~~~math
         \mathbb E[Y\mathbf1_{\{Z\in E\}}]
                 \le \sqrt{\epsilon\big(rB_m(y)+(rB_m(y))^2\big)} .
~~~

Indeed replace $Y$ by $X$, then $W$ by $f$ in each block. Subtract $y$ from the sum of the block used in each term. Its mass weighted by $f$ is now exactly the law of that block weighted by the reverse matching probability, by the definition of the minimum. This gives the expectation of the sum of $r$ reverse weights restricted to $Z\in E-y$. The event has probability at most $\epsilon$. Apply Cauchy–Schwarz and independence of the blocks.

The [likelihood ratio bound (1)](the-likelihood-ratio-of-a-shift-and-rare-positions-in-a-matched-list.md#the-likelihood-ratio-bound) gives

~~~math
    \Pr(Z\notin E)\le\frac{\mathsf H(Z)}M+o(1)
           \le\frac{rm\ln(e(n+rm)/(rm))}M+o(1)=u+o(1)
~~~

by counting multisets. We use nats. Since $\mathbb EY=r\beta$, Cauchy–Schwarz on the complement gives $\mathbb E Y^2\ge u(\beta/p)^2-o(1)$ in the sense of lower limits, taking $\epsilon$ to zero after the sequence limit. Here $`rB_m(y)`$ stays bounded.

Write $`w_k`$ for the total squared norm at degree $k$ in the [orthogonal decomposition on independent slots](the-likelihood-ratio-of-a-shift-and-rare-positions-in-a-matched-list.md#keeping-the-jumps-away-from-the-final-draw) of $W$. Thus $`w_1`$ is as above and $`\sum_{k\ge1}w_k\le\beta`$. Averaging the coordinate kernels over all sublists gives

~~~math
        \mathop{\mathrm{Var}}Y
           =r^2\sum_{k=1}^m w_k\frac{\binom mk}{\binom{rm}k}
           \le r w_1+\beta.
~~~

Indeed the fraction is at most $r^{-k}$. Subtracting the squared mean in the lower estimate now gives $`w_1/p\ge(1-u)(\beta/p)^2-o(1)`$ for every fixed $u$. Let $u$ decrease to zero. This proves (4) by passage to subsequences.

## The positions carrying the matched mass

Let $`v_{\max}=\max_i v_i`$. We use

~~~math
                      w_1\le (v_{\max}+o(1))\beta .                  \tag{5}
~~~

If $\beta>0$, tilt the product law by $W/\beta$. Its divergence from the original law is at most $\ln(1/\beta)$ since $W\le1$. Summing the divergences of the $m$ marginals therefore gives

~~~math
     m\,\mathbb E \phi(v_{I_1})\le \beta\ln(1/\beta),\qquad
                \phi(t)=t\ln(t/\beta)-t+\beta .
~~~

Set $D=\ln(1/\beta)$, which tends to infinity. For $t\ge D^{-2}$ one has $\phi(t)\ge t(D-2\ln D-1)$. Below this threshold $(t-\beta)^2\le 2D^{-2}\phi(t)$ by integrating $\phi''(t)=1/t$. These bounds give (5), and also

~~~math
    \frac mn\sum_{v_i\ge D^{-2}}v_i\le(1+o(1))\beta,\qquad
    w_1\le\frac mn\sum_{v_i\ge D^{-2}}v_i^2+o(\beta).                \tag{6}
~~~

Zero mass is trivial.

Order the indices using $W=f$, and let $`\beta_h`$ be the mass of $f$ on words missing the first $h$ indices in this order. Apply (4)–(5) to $W=f$ restricted to these words. The maximum conditional mean of $W$ is at most the next value $`v_{(h+1)}`$ in the **original** order. Thus

~~~math
                       \beta_h/p\le v_{(h+1)}+o(1).
~~~

The estimate holds uniformly by testing arbitrary sequences of $h$, and is automatic if $`\beta_h/p\to0`$. For $h\le Cg$, the expected number of occurrences among the first $h$ indices weighted by $f$ differs from the weighted probability of at least one by $`O_C(p^2)`$, by the ordinary binomial second factorial moment. Consequently

~~~math
     v_{(h+1)}\ge B_m(y)/p-\frac1g\sum_{l=1}^h v_{(l)}-o(1) .
~~~

The expression before the error on the right decreases by $`v_{(h+1)}/g`$ on increasing $h$ by one. Iterating this inequality bounds $`\beta_h/p`$ by $`(1-1/g)^h B_m(y)/p+o(1)`$, proving (2).

At $a=1$, (4) and (6) for $f$ imply $`\sum_{v_i\ge D^{-2}}v_i(1-v_i)=o(g)`$ and $`\sum_{v_i\ge D^{-2}}v_i\sim g`$. Taking $`G=\{i:v_i\ge1/2\}`$ gives $`|G|\sim g`$ and $`\sum_{i\in G} v_i\sim g`$. The same second factorial moment estimate gives $`\mathbb E[f\mathbf1_{\{\text{hit }G\}}]\sim p`$. Both terms compared in (3) have mean asymptotic to $p$, proving (3).

## Counting both ends

For two deterministic sets $A,B$ of indices, the matched mass hitting $A$ on the left and $B$ on the right is at most

~~~math
             \frac mn\sum_{i\in A,k\in B} B_{m-1}(y-x^i+x^k)
                \le\frac mn(1+|A|\,|B| b_{m-1}).                   \tag{7}
~~~

Indeed on one side the measure of readings using $i$ is bounded by $m/n$ times the single-draw translate of $`\mu_{m-1}`$. Apply this to both sides and sum the common masses. For the last inequality there is at most one ordered pair representing $y$ as a difference. The uniqueness assertion here is for sequences with $a>0$. We verify it below.

If there is at most one representation, apply (2) at $C=1$ and (7). To prove (1), choose the length maximizing $`T b_m/m`$ in the specified range, and suppose on a subsequence this maximum tends to $a>0$. Then $`b_{m-1}\le(a+o(1))p`$. Dividing the two estimates for the mass by $p$ gives

~~~math
         (1-2/e-o(1))a\le 1/g+(a+o(1))mn/T^2 .
~~~

This contradicts $`c<1-2/e`$. Under (3) instead use $`b_{m-1}\le(1+o(1))p`$ and the matched mass $(1-o(1))p$ on the two sets of size $(1+o(1))g$. This gives $\liminf mn/T^2\ge1$.

To justify the difference restriction, two distinct representations of a nonzero $y$ yield a nontrivial equality of two pair sums since the indices have distinct powers. The [short relation bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) then gives at least $\exp(n/55)$ binary sums at a prime. At a unit with the same relation, one can reduce at arbitrarily large primes with order at least their bit length, by the [long reduction selection](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start). The relation persists there. The unreduced binary count dominates the reduced count at the new lengths, so at the original width $n$ the log count is at least $n/55$ by splitting longer intervals into blocks of length $n$ and taking a limit.

In either case the maximum number of positions with distinct binary sums is $\gg n$ by the [binary shattering bound](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates). By the [finite matching bound (1)](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#the-uniform-bound) and counting multisets this gives $`b_{\lfloor T\rfloor}=o(1)`$. The [consequence after (3)](amplifying-matching-and-guessing-a-hidden-position.md#amplifying-a-small-overlap) therefore gives $`b_m=o(p)`$ already, excluding repeated differences on every subsequence with $a>0$.

## A draw from the selected indices

Suppose again $`B_m(y)/p\to a>0`$. There is a set $D$ of $`\asymp_a g`$ indices with the following property. For a uniform index $U$ on $D$ independent of a walk $`Z_k`$ of law $`\mu_k`$, uniformly for $m\le k\le T$,

~~~math
  \boxed{\begin{aligned}
        \ln(T/k)-O_a(1)
           &\le \mathsf I(U;x^U+Z_k)
           \\ &\le \ln(T/k)+O_a\left(
             \ln(2+g p)+\sqrt{m/k}\ln g\right).
        \end{aligned}}                                               \tag{8}
~~~

The same holds on any subset of $D$ with size comparable to $g$, allowing constants to depend on that comparison too. Thus at $m\asymp n\sigma^2$ and $k\sim uT$ with fixed $`0<u\le1`$, a uniform draw with entropy $`\ln g+O_a(1)`$ would reveal only $`O_{a,u}(\ln L)`$ nats. More generally throughout $m\le k\le T$ at these $m$, the information is $\ln(T/k)+o(L)$. To see the last statement use the trivial upper bound $`\ln|D|`$ for $k/m\le L^2$, and (8) otherwise.

Here is the argument. From (2) at $C=1$, restrict the matching to words meeting both specified sets and record one selected index on each side, for example the first such occurrence. Call the left index $U$ and the right index $W$. Upon removing them the remaining sums $X,Y$ satisfy

~~~math
                           x^U+X=y+x^W+Y .
~~~

For each left index the subprobability law of the remaining sum, including the requirement of that index, is at most $`(m/n)\mu_{m-1}`$, by summing over slots. The same holds on the right. The total retained mass is $`\gg_a p`$. Indices on the left of retained mass at least $`c_a m/n`$ for a sufficiently small constant $`c_a>0`$ form a set $D$ of size $`\asymp_a g`$. Thin to equal mass $`c_a m/n`$ for each of them, discard the others, and normalize. The same argument allows restricting to a comparable subset first. We obtain $U$ uniform on $D$ and, for each $i,h$,

~~~math
 \Pr(U=i,X=z),\ \Pr(W=h,Y=z)
                              \le (C_a/g)\mu_{m-1}(z).
~~~

In particular the joint masses $`p_{ih}=\Pr(U=i,W=h)`$ are at most $`C_a b_{m-1}/g`$ except for at most one pair with zero displacement after the deletion. That pair has mass $`O_a(1/g)`$. Using the entropy of $(U,W)$, this gives

~~~math
                   \mathsf I(U;W)\le\ln(1+C_a gp)+O_a(1) .
~~~

Indeed both variables have at most $g$ possible values, and $`p_{ih}\le C_a(1+gp)/g^2`$ off the exceptional pair.

We have $m\ge2$ eventually since uniqueness of nonzero differences gives $`b_1\le1/n=o(1/T)`$. Take $r=\lfloor k/(m-1)\rfloor$, and append the **same** $k-m+1$ ordinary draws to both sides, retaining the equality of the resulting sums with their stated shift. Let $S$ be the new left reading including $x^U$. Given $U=i,W=h$ the density of $Y$ against $`\mu_{m-1}`$ is at most $`C_a/(g p_{ih})`$ for every positive joint mass. Distribute this exceptional block uniformly among $r$ independent blocks of length $m-1$ with the rest ordinary. The density of the list of readings against the product law is the average of the $r$ densities, one exceptional location at a time. Its second moment is at most $`1+C_a/(rg p_{ih})`$ by independence. Appending the unused slots and summing cannot increase the divergence. Hence

~~~math
 \begin{aligned}
  \mathsf I(U;S\mid W)
   &\le\sum_{i,h:p_{ih}>0} p_{ih}\ln(1+C_a/(rg p_{ih}))
   \\ &\le\ln(1+C_a g/r).
 \end{aligned}
~~~

For the first step use the reference law $`y+x^h+Z_k`$ at fixed $W=h$ and Jensen's bound on the divergence by the log second moment. For the second use concavity of the logarithm with at most $g^2$ positive masses.

On the left given $U=i$ alone, the density bound for $X$ is $`O_a(1)`$. The same averaging therefore gives total variation $`O_a(1/\sqrt r)`$ between $(U,S)$ and $`(U,x^U+Z_k)`$. Conditional entropy of a variable on at most $g$ letters changes by $O(1+\epsilon\ln g)$ at total variation $\epsilon$, by exposing the flag for the two laws' common part. Use $\mathsf I(U;S)\le\mathsf I(U;W)+\mathsf I(U;S\mid W)$ and $g/r\ll (T/k)gp$ to prove the upper bound in (8). For the lower bound rank the candidates for $U$ by posterior probability. Their mean rank is at most $`1+|D|b_k/2`$ by the [rank identity (6)](amplifying-matching-and-guessing-a-hidden-position.md#guessing-the-first-draw) applied to this uniform prior. Its remaining entropy is thus at most $`\ln(e(1+|D|b_k/2))`$. Use $`b_k\ll k/T`$ and $`gp\gg_a1`$, the latter following from (2) and (7) using $`b_{m-1}\le(1+o(1))p`$.

Thus a matching of order $m/T$ at the two-list length would require a set of order $L/\sigma$ powers which lose almost all their log count in a single noisy draw at $k\asymp T$. This does not rule out the existence of such sets, and the positive matching bound remains open.
