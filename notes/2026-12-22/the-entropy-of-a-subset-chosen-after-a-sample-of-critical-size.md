# The entropy of a subset chosen after a sample of critical size

Let $V$ be a uniform sample of $k$ positions without replacement. Allow the choice of a subset $A$ of these positions to depend on the entire sample. We compute the exponential rate for such a subset to have low entropy when its digits are biased bits. The same argument treats the ordinary log number of sums.

## The rate at every fixed sampling ratio

Use [the prime and unit settings](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass). In short, start with $m$ positions with weights $`y_i`$ and a scale $\sigma\to0$ as follows.

* At an odd $n$-bit prime $P$, use any $m$ of the first $n$ powers of $x$ of order at least $n$. Take $`0<\sigma\le1/100`$ at most the log Mahler measure of any nontorsion algebraic unit of degree at most $n/20$ reducing to $x$.
* At a nontorsion unit $\alpha$, use any $m$ distinct integer exponents and $\sigma=\ln M(\alpha)$. A reduction preserving the binary equality partition also works.

Write $M=m\sigma\to\infty$ and take $k/M\to\lambda\in(0,\infty)$. For fixed $`0<p<1`$, write $h=-p\ln p-(1-p)\ln(1-p)$ and let $`H_p(A)`$ be the Shannon entropy of the sum of powers in $A$ with independent Bernoulli digits of mean $p$. Put $c=\lambda h$. For $`0<a\le1`$ and $`0<b<a\min(1,c)`$ set

~~~math
 \begin{aligned}
 \omega(z)&=a-\frac{b-z}{c},&
 I(a,b;c)&=\min_{0\lt z\le b} D(\omega(z)\Vert z),
 \\ D(w\Vert z)&=w\ln(w/z)+(1-w)\ln((1-w)/(1-z)).
 \end{aligned}
~~~

Use $0\ln0=0$. Then

~~~math
 \boxed{\displaystyle
 \limsup\frac1k\ln\Pr\{\exists A\subseteq V:\ |A|\ge ak,
                  \ H_p(A)\le bM\}\le-I(a,b;c).}                       \tag{1}
~~~

For the log number of ordinary subset sums in place of $`H_p`$ use $h=\ln2$. In both forms **the limit exists with equality** on intervals at units of degree $d$ with $d\ln(6m)=o(M)$, also at the indicated reductions. The two forms can differ because a site used outside the short interval in the lower bound costs $h$ in entropy and $\ln 2$ in log count.

The exponent $I$ is positive, since $\omega(z)>z$ throughout $[0,b]$ and the divergence tends to infinity as $z\downarrow0$. The complement of the regime has a simple interpretation on long intervals. For $b>a\min(1,c)$ there is a suitable subset with probability tending to one. Either take any $\lceil ak\rceil$ sampled sites if $b>ac$, or take them from a prefix of relative length strictly between $a$ and $\min(b,1)$ if $`a<\min(b,1)`$. When $a=1$ and $b>1$ take the whole sample. We do not claim a formula at the boundary.

As $c\to\infty$ with $`0<b<a`$ fixed, $I(a,b;c)\to D(a\Vert b)$ by uniform convergence of $\omega$ to $a$ and divergence at zero. For $p$ decreasing with the sample ratio, $c$ can still become large even when the expected number of ones is a small fixed multiple of $M$. The [result with a growing sampling ratio](a-sharp-entropy-bound-for-all-subsets-of-a-sparse-random-sample.md#the-sampling-theorem) treats that simultaneous limit.

## Several words sharing a random sum

Pass to a subsequence on which minus the normalized log probability on the left of (1) converges to a finite number $R$. Otherwise there is nothing to prove for the upper bound. Choose $V$ uniformly conditional on the event and deterministically choose a witnessing $A=A(V)$ of size $l=\lceil ak\rceil$. Dropping sites can only decrease the entropy by independence of the added digits.

Given $V$, generate a random sum $Y$ by the product law on $A$. Given both $V,Y$, take $Q\ge2$ independent draws from the conditional law of the digits on $A$ yielding $Y$. Here $Q$ is a fixed integer. Use zero digits off $A$. Order the positions of $V$ uniformly and independently. Let $`W_0`$ be this ordered list of positions. Let $W$ record also the activation flag $`\mathbf1_{i\in A}`$ and all $Q$ digits at every site. The letter with digits $`v=(v_1,\ldots,v_Q)`$ at position $i$ has group value

~~~math
                      (v_2-v_1,\ldots,v_Q-v_1)y_i .
~~~

The sum of these values is zero, and the ordered letters are exchangeable. Since $k=o(m)$,

~~~math
 \begin{aligned}
 \mathsf H(W_0)&=k(\ln m-R)+o(k),
 \\ \mathsf H(W)&=\mathsf H(W_0)+Qlh-(Q-1)\mathbb E H_p(A)
              \\ &\ge\mathsf H(W_0)+Q(lh-bM).
 \end{aligned}                                                       \tag{2}
~~~

Indeed each of the $Q$ words determines the common sum given $`W_0`$, and conditioning on that sum leaves the words independent. Each word separately has the product law when only $`W_0`$ is given. This distinction allows the use of $h$ for the full digit entropy.

## A short prefix and a rank estimate

Use [the exchangeable prefix and block bounds (6) and (7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber). We specify their application. Fix $Q$ and a small cutoff $\delta>0$. Condition on a prefix $B$ of $u$ full letters, where $u/k$ can be made arbitrarily small. Write $\pi$ for the conditional next-letter law and $\rho$ for its position marginal. Mark letters with mass at least $\delta/m$ under $\pi$. At each $i$ write $`d_i`$ for the rational rank of the vectors of digit differences of all marked letters there, so $`0\le d_i<Q`$. For arbitrarily small $\epsilon>0$ the estimates give

~~~math
 \begin{aligned}
 \mathsf H(W_0)&\le k\mathbb E\mathsf H(\rho)+\epsilon k+o(k),
 \\ \mathsf H(W)&\le k\mathbb E\mathsf H(\pi)
             -\sigma\mathbb E\sum_i d_i+\epsilon k+o(k).
 \end{aligned}                                                       \tag{3}
~~~

In detail, (2) gives the required lower bound $k\ln m-O(k)$ on position entropy. The additional activation flag only doubles the size of the finite digit alphabet. One chooses the prefix with $u$ at most a small fraction of the length of the following block, across which the drop of next-letter entropy is small. The block sum is determined by the suffix and the prefix because the total is zero. Its conditional entropy is paid in the second line of (3) and is bounded below by the marked direction estimate in the linked proof. The assumptions used there are exchangeability, the zero total, the bound on position entropy, and the fixed finite direction lists. The choice of the original law of $V$ and the use of a random common sum preserve all four. For a fixed cutoff the prefix fraction and both errors can be made as small as desired on a further subsequence.

## How much the prefix can reveal about the digit bias

Let $`t_i`$ be the conditional probability of activation given $B$ and next position $i$. When active, let $`p_{ij}`$ denote the conditional probability of digit one in word $j$, given the same information and the flag. Indices with zero conditioning probability can be assigned arbitrary values. Then for every $j$,

~~~math
      \mathbb E\sum_i\rho_i t_i D(p_{ij}\Vert p)
                   \le \frac{Qu\ln2}{k-u}.                         \tag{4}
~~~

To see this, first condition on all of $`W_0`$. The future bits of word $j$ are then independent. Thus the sum of their individual mutual informations with $B$ given $`W_0`$ is at most their joint mutual information, hence at most $Qu\ln2$ since the flags are known. The unconditional averages of these individual conditional informations are identical over future slots by exchangeability there. For the first future slot the prior at an active site is Bernoulli of mean $p$. Averaging the posterior over the rest of $`W_0`$ given $B$, its next position and activity flag can only reduce the expected divergence by convexity. This proves (4).

For fixed $Q$ the average conditional entropies of the active digits therefore differ from $h$ by arbitrarily little in mean absolute value as the allowed prefix fraction goes to zero. This follows from (4), Pinsker's inequality and continuity of binary entropy. The same assertion holds for any subset of digit coordinates chosen using $B$ and $i$, since we can sum the absolute errors over all $Q$ coordinates.

At each $i$ the marked digit tuples lie in a space of dimension at most $`d_i+1`$, by lifting the space of differences back to the original coordinates. Some choice of at most $`d_i+1`$ digit coordinates therefore determines an entire marked tuple. Encode the position and activation flag first. At active sites encode those selected coordinates using their conditional laws **before** revealing whether the letter was marked. Then encode the marking flag and, on an unmarked letter, the remaining digits. The conditional probability of any unmarked letter in total is at most $2^{Q+1}\delta$ given the prefix. With $`\tau=2^{Q+1}\delta<1/2`$ we obtain

~~~math
 \mathbb E\mathsf H(\pi)\le \mathbb E\mathsf H(\rho)+2\ln2
  +h\mathbb E\sum_i\rho_i t_i(d_i+1)+Q\tau\ln2+o_Q(1).               \tag{5}
~~~

Here the two flag entropies cost at most $2\ln2$ and $`o_Q(1)`$ denotes a quantity made arbitrarily small at fixed $Q$ by shrinking the allowed prefix fraction after fixing $\delta$. No marginal bias estimate conditional on the marking flag is needed.

## Two fractions and their divergence

Set

~~~math
   x=\mathbb E\sum_i \rho_i t_i d_i/Q,\qquad
   z'=\mathbb E\sum_i t_i d_i/(mQ),\qquad
   z=\mathbb E\sum_i d_i/(mQ).
~~~

We have $x\le l/k$ by exchangeability and $z'\le z$. The first line of (3) and (2) give

~~~math
   R+\epsilon+o(1)\ge\ln m-\mathbb E\mathsf H(\rho)\ge D(x\Vert z').
                                                                        \tag{6}
~~~

For the second inequality keep the actual prefix law on both sides. Draw a position with law $\rho$ on one side and uniform law on the other. Then return one bit with probability $`t_i d_i/Q`$ of one. The inequality is data processing for relative entropy.

Now use the second line of (3), (5) and $\mathsf H(\rho)\le\ln m$ in (2). Subtract $k\ln m$ and divide by $QM$. The resulting inequality is

~~~math
          b\ \ge\ z+\lambda h(a-x)
                     -O_{\lambda,R}(1/Q)-O_\lambda(\tau+\epsilon)
                     -o_Q(1)-o(1).
~~~

For each $Q$ take $\tau,\epsilon$ and the prefix fraction sufficiently small, then take large sample sizes, then $Q$ large. By compactness and lower semicontinuity, limit points satisfy

~~~math
           0\le z'\le z\le b,\qquad
           a\ge x\ge \omega(z)>z,\qquad R\ge D(x\Vert z').
~~~

In particular $z>0$ since $R$ is finite. The divergence is increasing in its first argument and decreasing in its second when the first exceeds the second. Hence $R\ge I(a,b;c)$. This proves the entropy upper bound. The log count dominates the fair bit entropy, giving that upper bound too.

## Matching configurations on intervals

Fix $`0<z<b`$ and $`\omega(z)<w<a`$. Take the first $\lfloor zm\rfloor$ sites of the interval. The probability that exactly $\lceil wk\rceil$ sampled sites are in this prefix equals $\exp(-kD(w\Vert z)+o(k))$. Indeed the cost of sampling without replacement compared to binomial sampling is $`O_z(k^2/m)=o(k)`$ on the log scale by expanding the falling factorials. The binomial estimate follows from Stirling's formula.

Take all these prefix sites and extend arbitrarily in the sample to $\lceil ak\rceil$ sites. By the [embedding estimate](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget), the first part has log count at most $zM+d\ln(6m)$, and the other sites together add at most $((a-w)k+1)h$ in entropy. For log count they add at most the same with $h=\ln2$. In units of $M$ the result is at most $`z+c(a-w)+o(1)<b`$ eventually. Take $w$ down to $\omega(z)$ and optimize over $z$, allowing $z=b$ by continuity. This proves equality in (1).

## Adaptive digit laws with the same entropy

The entropy formulation remains true if one may choose at each active site one of finitely many fixed integer digit laws of equal positive entropy $h$. All such choices can be made after seeing $V$, seeking the least entropy. For example, the signs of biased bits may be chosen independently at every site as a function of the entire sample.

In fact, choose a witnessing assignment deterministically given $V$ and record the law as part of the activation flag. Each replica uses these laws independently across sites before conditioning. The difference directions form a fixed finite set of integer vectors, so the same probe bound applies. In (4) refine the active flag by the law, use divergence from the specified prior there and average also over laws. The proof uses only that the laws come from a fixed finite set, so continuity of entropy is uniform and the prefix digit entropy costs at most $Qu$ times the log of the largest alphabet size. The marked tuples are still determined by at most $`d_i+1`$ coordinates. In (5) the flag cost increases by a fixed additive constant and the unmarked mass is bounded by a constant at fixed $Q$ times $\delta$. After division by $Q$ the flag cost disappears. The matching argument on an interval uses any one law throughout and changes the embedding error to $d\ln(Cm)$ for a fixed $C$. Thus even this freedom leaves the rate unchanged.

## Unequal entropies assigned after seeing the sample

There is a more general form in which a profile of entropies replaces the single number $h$. For each $k$ prescribe $k$ probability laws on one fixed finite set of integers. They can vary with $k$. Allow **any permutation** assigning those laws to the sites of the sample. One can also replace each assigned law by any other law on the given set having the same entropy. Write $U(V)$ for the minimum entropy of the output using independent digits at the assigned sites. Permitting the replacements or only permitting permutations gives the same asymptotic rate below.

Put the $k$ prescribed entropies in decreasing order and read them as a step function $`g_k`$ on $[0,1]$ with equal steps. Suppose $`g_k`$ converges in $L^1$ to $g$. Write

~~~math
 J(w)=\lambda\int_w^1 g(t)\,dt,\qquad
 B=\int_0^1\min(1,\lambda g(t))\,dt=\min_{0\le w\le1}\{w+J(w)\}.
~~~

The identity follows by putting all digits of entropy above $1/\lambda$ first. For $`0<b<B`$ put

~~~math
 \omega_b(z)=\min\{w\in[0,1]:z+J(w)\le b\}\qquad(0\le z\le b).
~~~

Then

~~~math
    \boxed{\displaystyle
     \limsup\frac1k\ln\Pr\{U(V)\le bM\}
              \le -\min_{0\lt z\le b} D(\omega_b(z)\Vert z).}           \tag{7}
~~~

Again there is equality in the limit on long intervals as in (1). The function $J$ is strictly decreasing until it first reaches zero. Hence $`\omega_b`$ is continuous and $`\omega_b(z)>z`$ by the formula for $B$, giving a strictly positive rate. Choosing fraction $a$ of the laws with entropy $h$ and the rest deterministic recovers (1).

First suppose that all assignment choices come from a fixed finite set of laws. For each successful sample take one witnessing assignment, and use the preceding construction for the resulting sum, recording the law label at each letter. In (2) replace $lh$ by $`k\int_0^1 g_k`$. The proof of (4) again works with the prior given by the law label. In (5) the factor $`h t_i`$ is replaced by the conditional mean entropy $`\bar h_i`$ of that label's digit law given the prefix and next position. The additive constant changes only by a bounded amount for the label and the digit alphabet, as in the equal entropy argument.

Here let $`x=\mathbb E\sum_i\rho_i d_i/Q`$ and keep $z$ as before, so that $R\ge D(x\Vert z)$ in the limit by (6). The next letter's digit law has, after removing the conditioning, exactly the prescribed distribution of entropies by exchangeability. Hence

~~~math
      \mathbb E\sum_i\rho_i \bar h_i d_i/Q
                        \le\int_0^x g_k(t)\,dt .
~~~

Indeed a weight in $[0,1]$ of mean $x$ gives the largest weighted mean entropy by using the highest entropies first. Thus the second inequality in (3) combined with (2) and the new (5) gives $b\ge z+J(x)$ in the limit. This proves (7). The proof only needs the assigned sorted profile to have vanishing $L^1$ error uniformly over witnesses. If instead the error is at most $\eta$, the unconditional distribution of the next entropy is coupled to the prescribed one with mean absolute error at most $\eta$ by matching sorted slots. The upper integral bound increases by at most $\eta$ and the total mean in (2) decreases by at most $\eta$. Consequently $b+2\lambda\eta\ge z+J(x)$.

To allow arbitrary laws on the fixed finite alphabet, round each to a finite net at total variation distance $\delta$. The change of any one digit entropy and the change of output entropy from replacing this digit are bounded by some $e(\delta)\to0$, independently of the other digits. Indeed couple the two digits to agree except with probability at most $\delta$, independently of the other digits. Their difference has entropy at most the binary entropy of $\delta$ plus $\delta$ times the log number of possible differences for small $\delta$. This difference suffices to pass between the two outputs. Rounding all digits changes output entropy by at most $k e(\delta)$ and changes the sorted profile by at most $e(\delta)$ in $L^1$. Apply the finite argument with these errors, then send $\delta$ to zero and take limit points as in (6).

For sharpness take $`0<z<b`$ and $w$ slightly above $`\omega_b(z)`$ so $`z+J(w)<b`$. Demand $\lceil wk\rceil$ hits in the prefix of relative length $z$ and assign the largest entropies there. The same embedding count bounds the output entropy by $(z+J(w)+o(1))M$, giving the matching exponent as before. This argument uses only permutations. It also gives $U(V)/M\to B$ in probability on these intervals. For the upper bound choose a minimizing $w$ of $w+J(w)$ and take the actual number of hits in a prefix of relative length $w$, which is $(w+o(1))k$ in probability. For $w=0$ use the total entropy bound alone.

## A deterministic upper bound and all exponential moments

In the same long interval setting the upper bound holds **on every sample**. For any $0\le w\le1$ consider all cyclic arcs of $\lceil wm\rceil$ consecutive positions in the interval. Some arc contains at least $\lceil wk\rceil$ sampled positions by averaging the number of hits. Assign the $\lceil wk\rceil$ highest entropy laws to such positions. A wrapping arc is a union of two intervals. The log number of sums on those positions is at most

~~~math
            \lceil wm\rceil\sigma+2d\ln(Cm)
~~~

by the embedding bound separately on each interval after shifting it to start at zero. The fixed constant $C$ accounts for the bounded integer digits. There is no assumption that the powers themselves are periodic. Add at most the sum of the remaining digit entropies for positions outside the chosen group. Taking a minimizing $w$ of $w+J(w)$ gives

~~~math
             \sup_{|V|=k} U(V)/M\le B+o(1).                         \tag{8}
~~~

By (7), for every fixed $s\ge0$ we therefore have

~~~math
        \boxed{\displaystyle
         \lim\frac1M\ln\mathbb E\exp(s U(V))
                =s B=s\int_0^1\min(1,\lambda g(t))\,dt.}            \tag{9}
~~~

Equations (8) and (9) require only permutations for the upper bounds and persist even if replacement by equal entropy laws is allowed. For the minimum ordinary log count over $A\subseteq V$ of size $\lceil ak\rceil$, the identical arc argument gives (8) and (9) with $B=a\min(1,\lambda\ln2)$. Use either the trivial count or an arc of relative length $a$ containing enough sites.

The negative exponential moments also follow from the rate. For fixed $s>0$ one has

~~~math
   \lim\frac1M\ln\mathbb E\exp(-sU(V))
    =-\min_{0\le z\le w\le1}
          \big\{s(z+J(w))+\lambda D(w\Vert z)\big\}.                 \tag{10}
~~~

At endpoints the divergence is zero for equal arguments and infinite when $`z=0<w`$. For a lower bound fix $`0<z<1`$ and $w\ge z$. Demand $\lceil wk\rceil$ sampled sites in the prefix of relative length $z$ and use the largest entropies there. This gives $U(V)/M\le z+J(w)+o(1)$ at the stated divergence cost. The two equal endpoints follow by continuity along $w=z$. Conversely partition $[0,B]$ by a mesh of spacing at most $\eta$. For each interval ending at $`b<B`$ use (7) at $b$ and use $s(b-\eta)$ as a lower bound for $sU(V)/M$ there. Every candidate $z$ in (7) with $`w=\omega_b(z)`$ satisfies $z+J(w)=b$. On $U(V)/M\ge B-\eta$ use probability at most one, corresponding to the candidate $z=w$ minimizing $w+J(w)$. Summing over this fixed partition and then sending $\eta$ to zero proves (10). When $B=0$ both sides are zero by (8).
