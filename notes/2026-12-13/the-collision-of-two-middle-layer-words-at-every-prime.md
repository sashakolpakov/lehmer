# The collision of two middle-layer words at every prime

For any list $g_1,\ldots,g_n$ in an odd prime cycle, let $C$ be the probability that two independent fair binary words have the same sum. Let $B$ be the collision probability when both words independently and uniformly choose exactly $m=\lfloor n/2\rfloor$ sites. Recording the two complementary color sums of a word gives the same collision as recording its chosen sum, since the sum of all sites is fixed. For every such list,

```math
                         \frac{3}{20}C\le B\ll\sqrt n\,C.              \tag{1}
```

The upper order is achieved by genuine consecutive powers at the original width $n=\lceil\log_2p\rceil$, with multiplicative order greater than $2n^2$. In particular the two negative log probabilities differ by at most $\tfrac12\ln n+O(1)$. The lower bound applies in every abelian group. Here the two chosen subsets may intersect. The probability of an equal sum for two *disjoint* prescribed subsets is a different experiment. [Disjoint balanced relations](../../solved-conjectures/research/lehmer-mahler-measure/one-balanced-subset-sum-count-for-the-cube-collision.md)

Let $D$ be the weight of the first fair word minus the weight of the second, and write $P_0=\Pr(D=0\mid\text{equal sums})$. In fact $`B/C\asymp\sqrt n\,P_0`$ with absolute constants. For arbitrary abelian groups along any sequence with $-\ln C=o(n)$ there is a relative formula

```math
                    \frac{B}{C}=(1+o(1))\sqrt{\pi n}\,P_0 .            \tag{2}
```

Thus a fair collision exponent tending to zero per site is preserved in the middle layer, to an additive $O(\ln n)$ error in the negative logarithm. A uniform positive exponent for the power list remains open.

## Counting the neutral sites

Put $b_j=2^{-j}\binom{j}{\lfloor j/2\rfloor}$, including $b_0=1$. Let $J$ be the number of sites where the two fair words agree. Given their signed difference vector, the shared bits at these $J$ sites are still independent fair bits. If $D=0$, both words have $(n-J)/2$ sites where only that word has a one. They both have weight $m$ exactly when $\lfloor J/2\rfloor$ neutral bits have a one. Therefore

```math
           \frac{B}{C}= b_n^{-2}\,
                    \mathbb E[\mathbf1_{D=0}b_J\mid\text{equal sums}].
                                                                         \tag{3}
```

For completeness the conditional weight difference has variance at most $n$ and its largest atom is at zero. Given a particular common sum it is the difference of two independent identically distributed integer weights, so Cauchy–Schwarz gives the assertion about the largest atom, and averaging preserves it. For its variance tilt the first and second bit laws by $e^{s}$ and $e^{-s}$ on a one, respectively. Their new biases are $q=e^s/(1+e^s)$ and $1-q$. The product of their normalizing factors is $\cosh^{2n}(s/2)$. The two tilted endpoint distributions are reflections of each other and hence have inner product at most the squared norm of the first. For two words of the same bias $q$, the sitewise likelihood ratio of the zero difference to its fair probability is $1+\tanh^2(s/2)$ and the likelihood ratios of either sign are at most one. Thus

```math
     \mathbb E[e^{sD}\mid\text{equal sums}]
        \le [\cosh^2(s/2)(1+\tanh^2(s/2))]^n=(\cosh s)^n .
```

Both sides equal one at zero and have zero derivative there by symmetry. Their second derivatives give the variance bound. Chebyshev now gives $P_0\ge 3/[4(4\sqrt n+1)]$. This joint sum-and-weight argument also occurs in the fixed-distance comparison. [Conditional weight variance and maximum atom](../2026-12-12/a-fixed-distance-cube-bound-for-balanced-subset-sums-at-each-prime.md#the-cost-of-requiring-equal-sizes)

The central binomial probabilities are nonincreasing, and $1/(2\sqrt{n+1})\le b_n\le1/\sqrt{n+1}$ by the central binomial bounds or the ratio recurrence. Hence (3) gives $B/C\ge P_0/b_n\ge3/20$ and in fact $B/C\ge\sqrt{n+1}P_0$.

## Ruling out a conditional surplus of nearly complementary words

Fix the set of $j$ neutral sites. On its complement $R$ the words are opposite. Equality of the group sums requires the first subset sum on $R$ to be the unique midpoint of $\sum_{i\in R}g_i$. Write $C_R$ for the ordinary fair collision on $R$. The midpoint has probability at most $\sqrt{C_R}$. Also $C\ge2^{-j}C_R$ by requiring the two words to agree on all deleted sites, and $C\ge2^{-n}$ by the diagonal. Since the probability of the specified neutral pattern is $2^{-n}$, we obtain

```math
           \Pr(J=j\mid\text{equal sums})
             \le 2^{-n/2}\binom{n}{j}2^{j/2}.
```

For $j\le n/32$ the sum is at most $e^{-n/6}$. Indeed $\sum_{j\le n/32}\binom nj\le\exp(n h(1/32))$ for binary entropy in nats and $h(1/32)+(\ln2)/64-(\ln2)/2<-1/6$. For the remaining $j$ we have $b_j\le\sqrt{32/n}$. Formula (3) gives

```math
        B/C\le b_n^{-2}\big(\sqrt{32/n}\,P_0+e^{-n/6}\big)
              \ll\sqrt n\,P_0 .
```

The final inequality uses the lower bound on $P_0$ to absorb the exponentially small term. The proof works whenever doubling in the group is injective.

For (2), unconditionally $J$ is binomial with parameters $n,1/2$. Write $v=-\ln C$ and $\delta=\sqrt{(v+4\ln(2n))/n}$. By the binomial tail bound and the lower bound on $P_0$, the conditional probability of $|J/n-1/2|>\delta$ given equal sums and $D=0$ is $O(n^{-7})$. If $v=o(n)$ then $\delta=o(1)$. On the complementary event Stirling's formula gives $b_J=(2+o(1))/\sqrt{\pi n}$, uniformly including both parities. As $b_n^2\sim2/(\pi n)$, substitution into (3) proves (2).

## Sharpness and a fixed density away from one half

Take $g_i=2^{i-1}$ modulo $p$ at the stated width. The unreduced words enumerate exactly $[0,2^n)$, and each residue has at most two representations. Thus $2^{-n}\le C\le2^{1-n}$, while $B\ge1/\binom nm$ by diagonal pairs. This gives $B/C\gg\sqrt n$. In each sufficiently large dyad almost every prime also has $`\mathop{\mathrm{ord}}_p(2)>2n^2`$. The excluded primes divide a product of the nonzero integers $2^j-1$ through $j=O((\ln p)^2)$, whose logarithm is $O((\ln p)^4)$ on that dyad.

At any fixed $0<q<1$ distinct from one half, this same multiplier has iid bias-$`q`$ collision between $(q^2+(1-q)^2)^n$ and twice that value, by the at-most-two-element fibers and Cauchy–Schwarz. The uniform weight-$`\lfloor qn\rfloor`$ collision lies between $1/\binom n{\lfloor qn\rfloor}$ and twice that value. Its limiting negative log probability per site is the binary Shannon entropy $h(q)$, strictly larger than $-\ln(q^2+(1-q)^2)$. Thus the same-bias comparison at those densities can have an exponential loss even at high order.

## Two words drawn from the same random matching

At even width $n=2m$, choose a uniform perfect matching of the sites. Given the matching, independently form two words, each choosing one endpoint of each edge by a fair coin. Write $G$ for the probability that their sums agree, averaged over the shared matching. For any list in any abelian group,

```math
                              B\le G\le\sqrt B.                         \tag{4}
```

Indeed the unconditional law of either word is uniform on the $m$-subsets by permutation symmetry. Averaging the squared norms of the conditional endpoint laws gives at least the squared norm of their average, proving the first inequality. [Fourier law for the shared matching](../2026-12-12/the-eigenvalue-distribution-for-one-choice-from-each-random-pair.md)

For the upper bound let $D_j$ be the probability that two uniformly chosen disjoint $j$-subsets have equal sums, with $D_0=1$. In either experiment, conditional on having $j$ sites in the first word only, the two directed differences are uniform disjoint $j$-sets by permutation symmetry. The number $j$ for a shared matching is binomial with parameters $m,1/2$. For two independent $m$-subsets its probability is $\binom mj^2/\binom{2m}m$. Thus with $a_j=2^{-m}\binom mj$ and $S=\sum_j a_j^2$,

```math
                       G=\sum_j a_jD_j,\qquad B=S^{-1}\sum_j a_j^2D_j.
```

The resulting inequality $G^2\le B$ holds for *every* choice $0\le D_j\le1$. The difference $G^2-B$ is convex in each $D_j$, so it suffices to take indicator functions of sets $J$. For nonempty $J$ we need $(\sum_J a_j)^2/\sum_J a_j^2\le1/S$. Completing the square gives

```math
     \max_{J\ne\varnothing}\frac{(\sum_J a_j)^2}{\sum_J a_j^2}
        =\max_{u\ge0}\sum_j [2u a_j-u^2 a_j^2]_+ .
```

For fixed $u>0$, the positive contributions come from $a_j<2/u$. Thus it suffices to prove that the normalized restriction of $a$ to any nonempty pair of symmetric tails has squared norm at least $S$.

Once all retained bins come in equal opposite pairs, fold the two tails onto one and list the one-sided probabilities in decreasing order from the inner edge. Moving that edge outward makes the normalized one-sided distribution more concentrated. Indeed the ratios of successive binomial coefficients along the tail are nonincreasing. The new probability at each rank divided by the old one is therefore nonincreasing in the rank, padding the shorter list with zeros. Since the lists each sum to one, every initial partial sum of the new list is at least that of the old one. Summation by parts against the decreasing sequence of sums of the two probabilities at each rank proves that the sum of their squares increases. Unfolding divides the squared norm by two in each case.

For odd $m$ this applies starting at the full list. For even $m=2k\ge2$, first remove the single central bin of mass $w=2^{-2k}\binom{2k}k$. Its removal increases the normalized squared norm exactly when $w/S+w\le2$. We have $w\le1/2$ and

```math
            w/S=\prod_{j=k+1}^{2k}\frac{2j}{2j-1}
             \le\prod_{j=k+1}^{2k}\sqrt{\frac{j}{j-1}}=\sqrt2.
```

This proves the required first step. The empty-word case is immediate. Thus (4) holds. Its exponent is sharp on the high-order prime lists for $x=2$ above. We have $B\le2/\binom{2m}{m}$ and $G\ge2^{-m}$ by identical matching choices, hence $B/G^a\to0$ for every fixed $0<a<2$ as the even width grows.

At odd width $n=2m+1$, delete one site $i$ uniformly, then use a shared perfect matching on the remaining sites. The lower bound $B\le G$ follows from the same averaging argument for uniform $m$-subsets. If $\mu_i$ is the endpoint law of an ordinary $m$-subset avoiding $i$ and $\mu$ is the full middle-layer law, then $\mathbb E_i\mu_i=\mu$ and $\mu_i(y)\le n\mu(y)/(n-m)$ at every endpoint. Consequently $`\mathbb E_i\|\mu_i\|_2^2\le nB/(n-m)`$. Apply (4) after deletion and use concavity of the square root to get

```math
                       B\le G\le\sqrt{\frac{2m+1}{m+1}B}\le\sqrt{2B}.
```
