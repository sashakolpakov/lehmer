# Matching two lists of ordinary walks after changing one power

## A finite counting question

Take an $n$-bit prime $p$ and $x$ of multiplicative order at least $n$. Use the $n$ indices in $[0,n)$ and write

~~~math
   \Sigma=\left\{\sum_{i\in B}x^i:B\subseteq[0,n)\right\},
   \qquad S=\log_2|\Sigma|,\qquad m=\left\lceil S^2/n\right\rceil .
~~~

For two indices $i,j$ make two lists, each containing all $n^m$ ordered words of length $m$ on the indices. Repetitions are allowed. Match words $u$ on the left to words $v$ on the right subject to

~~~math
                  x^i+\sum_{a=1}^m x^{u_a}
                  =x^j+\sum_{a=1}^m x^{v_a}
                       \quad\text{in }\mathbb F_p .
~~~

Each word can be used at most once on its side. Let $`B_m(i,j)`$ be the largest number of matches divided by $n^m$.

**Open question.** Is there an absolute $c>0$ such that at every sufficiently large input

~~~math
             \boxed{\displaystyle
              \frac1{n^2}\sum_{i,j} B_m(i,j)\ge c\,?}               \tag{1}
~~~

We prove that (1) is equivalent to uniform exponential growth of $`|\Sigma|`$. One can also restrict (1) to orders above $p^{1/3}$. The proof of necessity uses a single swap. The proof of sufficiency uses independent rows of walks with randomly shifted block boundaries.

For distinct $i,j$ look at the first occurrence of either index on the left. If it is $j$, replace it by $i$. This is injective since the first occurrence can be found again. Thus

~~~math
                B_m(i,j)\ge\frac{1-(1-2/n)^m}2 .                   \tag{2}
~~~

For $i=j$ everything matches. Uniform exponential growth gives $S\gg n$ and hence $m\gg n$, proving necessity. This is the elementary bound. The issue is what happens for $m=o(n)$.

## The overlap estimate

Use nats from here on. For the sum of $a$ independent uniform draws from the $n$ powers write $`\mu_a`$ for the law and $`V_a`$ for its entropy. For probability laws on a countable additive group put

~~~math
  \mathcal O(P,Q)=\sum_y\min(P(y),Q(y)),\qquad
  \tau_b P(y)=P(y-b).
~~~

Each fiber of the shifted sum is a complete bipartite graph, so

~~~math
   B_m(i,j)=\mathcal O(\tau_{x^i}\mu_m,\tau_{x^j}\mu_m).
~~~

The average in (1) is therefore at most

~~~math
       \omega_m=\frac1n\sum_i
                     \mathcal O(\tau_{x^i}\mu_m,\mu_{m+1})           \tag{3}
~~~

by concavity of the minimum in its second argument. Equivalently $`\omega_m`$ is the mean overlap of the posterior distribution of the first index, after observing the sum of $m+1$ draws, with the uniform law. This follows by multiplying the posterior probabilities by the mass of the observed sum.

Consider nontorsion algebraic units $\alpha$ of degree $d$ with $H=\ln M(\alpha)\to0$, and widths $n$ with $d\ln(6n)=o(nH)$. Write $M=nH$ and use the powers of $\alpha$ in (3). We prove for **any** sequence of integers $1\le m=o(M)$ that

~~~math
                   \boxed{\displaystyle
                     \omega_m\le V_m/M+o(1).}                       \tag{4}
~~~

This also holds for their reductions $x$ at any $n$-bit primes. Indeed all the equalities used at width $n$ for $m$ or $m+1$ draws are preserved and reflected. A nonzero difference at the unit has absolute norm at most $e^M(2m+2)^d\lt p$ eventually.

For the implication from (1), suppose uniform growth fails. Take the [long reductions of small units](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth) of order above $p^{1/3}$ with these hypotheses and $nH^2\to\infty$. The widths can be taken arbitrarily large at each unit. The [binary embedding count and sparse sum law](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#statement) give $S\sim M/\ln2$. Indeed all binary equalities are reflected by the same norm test, and uniform subsets of size $\lfloor M\rfloor$ already give $M-o(M)$ nats. Thus $m\sim nH^2/(\ln2)^2=o(M)$, and counting multisets gives

~~~math
              V_m\le\ln\binom{n+m-1}{m}
                    \le m\ln(e(n+m)/m)=o(M).
~~~

Now (4) makes the average in (1) tend to zero, proving sufficiency. More generally this argument works at every length $m=o(M/\ln(1/H))$. For $m\sim\lambda M/\ln(1/H)$ the upper bound on $`\omega_m`$ is $\min(1,\lambda)+o(1)$.

## How independent rows limit the information in a new summand

Work at the unit. Abbreviate $`\omega=\omega_m>0`$ and fix integers $q\ge3$, $s\ge1$. In row $a$ choose an independent uniform shift $`R_a`$ in $[0,n)$. This row has $q$ blocks, of exponents

~~~math
          [bn+R_a,(b+1)n+R_a),\qquad b=0,\ldots,q-1 .
~~~

Within each block add $m$ independent uniform powers, independently across all blocks and rows. Let $`Y_s`$ be the sum over the $s$ rows and $R$ the list of shifts. We claim

~~~math
   \frac1q\mathsf H(Y_s\mid R)
       \le \frac{V_m}{\omega}
             +s m\ln(3e/\omega)+\frac{2s}{q}V_m .                  \tag{5}
~~~

Expose the addition of each row, block by block and draw by draw. Each new draw increases the entropy by its mutual information in the enlarged sum given the shifts, since the previous sum is independent of it at fixed shifts. The two end blocks in each row cost at most $`2V_m`$ by subadditivity. For an interior block $b$ of row $a$, its $`l`$th draw costs at most

~~~math
            \ln(3e/\omega)+(1-\omega)^{a-1}(V_l-V_{l-1}).            \tag{6}
~~~

To see this, fix the new row's shift and let $I$ be the new uniform index in the block. Its actual exponent is $`w=bn+R_a+I`$. We can drop all other blocks of the new row, retaining just its preceding $l-1$ draws in the same block, since independent noise decreases information. Keep every earlier row. Their shifts are independent of $I$, so the desired conditional information averaged over these shifts equals the information in the sum **and** those shifts.

For each earlier row separately, write $U$ for its uniform shift and $W$ for its sum. Given $I$, the exponent $w$ falls in exactly one block of that row. Its block number $b'$ belongs to $`\{b-1,b,b+1\}`$ and its local index $j=(w-U)\bmod n$ is uniform over the possible shifts. In that block the distribution of the reading with the new power added, after undoing the block scaling, is $`\tau_{\alpha^j}\mu_m`$. Retain its common mass with $`\mu_{m+1}`$ by an independent randomized acceptance test. Explicitly, at a reading $y$ of positive probability under the shifted law $P$, accept with probability $`\min(1,\mu_{m+1}(y)/P(y))`$.

Averaged over $U$ the success probability is exactly $\omega$ for **every** $I$. The trials are independent given $I$, each using the same proposed power on a separate row. The following bounds hold for their conditional output laws.

* On failure the pair $(U,W)$ has density at most $1/(1-\omega)$ relative to its original law. This case can be omitted if $\omega=1$.
* On success the pair $(U,W+\alpha^w)$ has density at most $3/\omega$ relative to a reference independent of $I$. For the reference take a fresh row with uniform shift, choose one of the three neighboring block numbers including $b$ uniformly, and put one extra independent uniform draw in that block. At any fixed shift the accepted subprobability in the actual block is dominated by the law with an extra draw there. The mixture over the three possible block numbers costs the factor three.

Reveal the first successful row number, or the fact that all trials failed. This index is independent of $I$. Up to that success reveal each failed row with its shift and original sum, then reveal the successful row with its shift and the proposed power added. Reveal later rows unchanged and the preceding $l-1$ draws of the new block. These observations determine the desired sum with the proposed power included once. On total failure reveal all failed rows as above, but now give only the sum of the new block through draw $l$.

Given $I$ and the first success index the separate row observations are independent. A family of conditional laws dominated by $A$ times a common probability law has mutual information at most $\ln A$, by comparison to that law in relative entropy. We can thus charge $\ln(3/\omega)$ for success and $\ln(1/(1-\omega))$ per failure. The mean number of failures is at most $(1-\omega)/\omega$, giving total failure cost at most one nat. On total failure $I$ is still uniform before revealing the rows. The new block observation in that case costs at most $`V_l-V_{l-1}`$ by independence given $I$ and the information identity for one draw. This proves (6). Summing over $l$ telescopes, and summing the geometric factor over rows proves (5).

## A lower bound at the unit

Fix $t>0$ and set $s=\lceil tM/m\rceil$. We will use (5) when $m$ is large. Replace the number of draws in each block by an independent Poisson variable of mean $m$. This costs at most

~~~math
                 q s\,O(\sqrt m\ln(2n))
~~~

in conditional entropy difference. Indeed, given all counts and shifts, couple each block by a common infinite list. Adding or deleting a draw costs at most $\ln n$ in entropy. The mean absolute count difference is at most $\sqrt m$, and disclosing each count costs $O(\ln(2n))$ by comparison with a geometric variable.

Given the shifts, the Poisson experiment uses independent counts at all exponents. Every row covers $[n,qn)$, so on this common interval each count has mean $sm/n\ge tH$. Discarding the rest and thinning to mean $tH$ can only decrease entropy, by independent addition. The [sparse Poisson entropy theorem (1)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#statement) therefore gives

~~~math
     \frac1q\mathsf H(Y_s\mid R)
         \ge (1-1/q)(1-o(1))M-O(s\sqrt m\ln(2n)).                   \tag{7}
~~~

We may assume $m\ge\sqrt n$ in proving (4). For smaller $m$ increase it to $\lceil\sqrt n\rceil$. The overlap (3) increases weakly by contraction of total variation under common convolution. The new entropy is at most $O(\sqrt n\ln(2n))=o(M)$ by the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) giving $H\gg1/\ln^3(2d)$ and $d\le n$ eventually. This enlargement still satisfies $m=o(M)$.

Now the last error in (7) is $o(M)$ for each fixed $t$, since $s\le tM/m+1$. Pass to any subsequence on which $\omega$ stays bounded below. Combine (5) and (7), letting $q$ increase at each input. The lower estimate at mean $tH$ is uniform over widths by the entropy rate theorem. Multiplying by $\omega/M$ gives

~~~math
         \omega\le V_m/M+(t+o(1))\,\omega\ln(3e/\omega)+o(1).
~~~

Let $t$ decrease to zero. Subsequences with $\omega\to0$ satisfy (4) directly. This finishes the overlap estimate.

The argument rules out any fixed positive average matching fraction on the selected reductions under failure. The missing inequality is a proof of (1) for all sufficiently large inputs.
