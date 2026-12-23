# Strictness of the permutation bound for targets at distinct powers

## A closed endpoint for disjoint requests

Let $\alpha$ be a nontorsion algebraic unit and let $V$ be a finite set of $n$ distinct integer indices. Give the powers arbitrary signs, writing $`v_j=\sigma_j\alpha^j`$. A request for $t=\pm\alpha^i$ asks for a subset of the signed list with sum $t$ that omits its own site $i$. The target index may be outside $V$. Let $`\mathcal F_t`$ be the upward family of sets of available sites containing such a subset. For an upward family $\mathcal F$ of nonempty sets use the [permutation cost](matching-by-moving-the-initial-blocks-of-a-permutation.md#one-cost-for-a-family-of-subsets)

~~~math
          d(\mathcal F)=\int_0^1\Pr(R_q\notin\mathcal F)\,dq
~~~

with $`R_q`$ retaining each site independently with probability $q$.

**Theorem.** For any $s\ge2$ requests, allowing repetitions and both signs, pairwise disjoint representatives exist if

~~~math
       \sum_{a=1}^s d(\mathcal F_{t_a})
          \lt 1+(s-1)\eta_n,\qquad
            \eta_n=\frac{1}{(n+1)\binom n{\lfloor n/2\rfloor}}.        \tag{1}
~~~

In particular a total cost of **one** suffices. Also, for $s\ge1$ and $s+b\ge2$, after any deletion of $b$ sites disjoint representatives still exist if

~~~math
                \boxed{\displaystyle
                   (s+b)\max_{1\le a\le s}d(\mathcal F_{t_a})
                                  \le1 .}                            \tag{2}
~~~

For one nonempty family with matching number $r$ we have the strict inequality $`d(\mathcal F_t)>1/(r+1)`$, hence at least $`\lfloor 1/d(\mathcal F_t)\rfloor`$ disjoint representatives.

The results also apply at prime reductions preserving the partition into equal ordinary binary sums on the union of the ground and target indices. Indeed every requested signed equality is a comparison of two ordinary subsets, by moving negative terms to the opposite side and using omission of the target site. All families and costs are then identical. For a fixed unit of log measure less than $\ln 2$ this covers all sufficiently long $N$-site intervals at $N$-bit reducing primes provided the target sites lie in the same interval, by the [norm bound](comparing-the-multiplicities-of-two-uniformly-chosen-subsets.md#preserving-the-whole-experiment-at-a-prime).

The improvement in (1) can be exponentially small in $n$. The theorem addresses the endpoint of the [disjoint representation argument](disjoint-representations-at-the-reciprocal-entropy-scale.md#the-cost-of-a-target) on these inputs. It supplies no absolute gap in the cost of a single request as $n$ grows.

## The exact difference in subadditivity

Write $\mathcal H=\mathcal F\square\mathcal G$ for the family of sets containing disjoint representatives of the two families. In a uniform random permutation $\pi$ of $V$, let $`\tau_{\mathcal A}`$ be the first length whose prefix belongs to $\mathcal A$, or $n+1$ if absent. Each prefix of given length is a uniform set of that size, so $`\mathbb E\tau_{\mathcal A}=(n+1)d(\mathcal A)`$.

Stop just **before** the first hit of $\mathcal H$. Let $S$ be the unordered prefix of size $`\tau_{\mathcal H}-1`$. Its order conditional on $S$ is uniform. In fact $S$ must be free of $\mathcal H$ and either be all of $V$ or become a hit upon adding the next element. By monotonicity these conditions impose no restriction on its internal order. We have

~~~math
 \boxed{\displaystyle
 (n+1)\big(d(\mathcal F)+d(\mathcal G)-d(\mathcal H)\big)
       =\mathbb E\!\sum_{\substack{U\subseteq S,\ U\notin\mathcal F
                                  \\ S\setminus U\notin\mathcal G}}
                                  \binom{|S|}{|U|}^{-1}.}            \tag{3}
~~~

To see this, read $S$ forward looking for $\mathcal F$ and backward looking for $\mathcal G$, using $`|S|+1`$ for absence in both readings. A forward hit time on $S$ equals the hit time in the full permutation, since $\mathcal H$ is contained in both families. Conditional uniformity lets us replace a forward time for $\mathcal G$ by the backward time in expectation. At each cut of $S$ at least one of the two pieces is free for its corresponding family. The total number of free prefixes plus free suffixes counts all $`|S|+1`$ cuts at least once and counts precisely the doubly free cuts twice. Taking conditional expectations gives (3).

Equivalently, reversing the order on $S$ defines a measure-preserving involution on permutations. The two readings give a coupling with

~~~math
             \tau_{\mathcal H}(\pi)\le
                  \tau_{\mathcal F}(\pi)+\tau_{\mathcal G}(\pi'),
~~~

where $\pi'$ is the reversed-prefix permutation. Iterating couples the hit times of any list of families, each with its original marginal distribution, so that their sum is at least $n+1$ whenever the full list has no disjoint representatives.

## Separating requests by a linear functional

Take any two nonempty lists of requests, and let $\mathcal F,\mathcal G$ ask respectively for disjoint representatives within those lists. Pick just one target $t$ from the first list and one target $u$ from the second. We show that **every** subset $S$ has a doubly free cut in the sense of (3).

Use the rational vector space $\mathbb Q(\alpha)$. If $t,u$ are at different powers then they are linearly independent over $\mathbb Q$. Indeed a rational power $\alpha^m$ with nonzero integer exponent would be a rational algebraic unit, hence $\pm1$, impossible. Choose a real-valued rational-linear functional $L$ with $`L(t)<0<L(u)`$. The same choice is possible if $u=-t$. When $u=t$, choose $L$ vanishing on $t$ and nonzero on every ground power other than the target site. This is possible since each of the excluded kernels is a proper subspace in the space of functionals vanishing on $t$, by the same independence argument.

Put the sites with $`L(v_j)>0`$ in the first part and those with $`L(v_j)<0`$ in the second, assigning zeros arbitrarily. In the strict-sign case the first part cannot give $t$ and the second cannot give $u$. In the equal-target case the only possible zero is the site forbidden to both representatives, so the two parts again miss their respective targets. Thus (3) saves at least $`\eta_n`$ at every combination of two nonempty lists, since $`\binom{|S|}{|U|}\le\binom n{\lfloor n/2\rfloor}`$. Iterating proves (1), as cost strictly below one implies a nonempty family.

For a repeated target an additional factor in the summand of (3) is available. Let $h(S)$ be the dimension of the span of the images of the $`v_j`$ for $j\in S$ in $\mathbb Q(\alpha)/\mathbb Q t$. Prescribe any of the $2^{h(S)}$ sign patterns of $L$ on a basis chosen from these images, and perturb off the other nonzero kernels while preserving those signs. This gives that many **distinct** doubly free cuts, so the right side of (3) is at least

~~~math
                 \mathbb E\frac{2^{h(S)}}{\binom{|S|}{\lfloor |S|/2\rfloor}}.
~~~

For (2), first let $s\ge2$. The [deletion bound (7)](matching-by-moving-the-initial-blocks-of-a-permutation.md#arbitrary-deletions) implies that each remaining cost is at most $1/s$, so (1) applies on the remaining sites. When $s=1$ we have $b\ge1$. If all witnesses met the $b$ deleted sites, our family would be contained in the family of sets meeting those sites. The inclusion would be strict because a singleton cannot realize this target. Its cost would be strictly greater than $1/(b+1)$, contradicting (2).

## What equality would require of any representation family

There is also a rigidity statement involving only the combinatorics of the witnesses. Suppose an arbitrary upward family $\mathcal F$ has matching number $r\ge1$ and cost $1/(r+1)$. Write $\nu(A)$ for its matching number restricted to $A$. Then

~~~math
                     \nu(A)+\nu(V\setminus A)=r
                                     \qquad(A\subseteq V).           \tag{4}
~~~

Indeed let $\mathcal F^{\square j}$ ask for $j$ disjoint members. Subadditivity gives cost at most $j/(r+1)$ for $1\le j\le r+1$, with equality at $r+1$ because this last family is empty. Equality must hold at every earlier step by combining the $j$ and $r+1-j$ requests. In (3) the stopped set for this combination is always $V$. Thus every partition into $A$ and its complement places $j$ witnesses on the first side or $r+1-j$ on the other. Taking $j=\nu(A)+1$ if $`\nu(A)<r`$ gives (4), since the sum cannot exceed $r$. The case $\nu(A)=r$ is immediate.

Moreover on **every** inclusion-maximal set $S$ with $\nu(S)=1$, the restricted family is self-dual. Indeed such a set occurs with positive probability as the stopped prefix for the first two copies. The right side of (3) vanishes, so for each $U\subseteq S$ exactly one of $U,S\setminus U$ belongs to the family.

For a monotone self-dual family the incidence matrix of its minimal members, with columns restricted to sites used by some minimal member, has full column rank over the reals. To prove this let $c$ be a vector summing to zero on every minimal member, extending it by zero on unused sites. Suppose $`c_i\ne0`$ and choose a minimal member $W$ containing $i$. Color the zero entries inside $W$ red and the other zero entries blue. Both classes are free, since $`W\setminus\{i\}`$ and $S\setminus W$ are free. Add the positive entries to red and the negative entries to blue. A minimal member of either color would have to be all zeros by its sum, impossible. This gives two complementary free sets, contradicting self-duality.

In particular, if all minimal members have equal nonzero total $t$ for weights in a rational vector space, every used weight is a rational multiple of $t$. Apply the matrix statement to each coordinate transverse to $t$ in a rational basis of the span. This gives a second proof that matching equality is impossible for a nonempty single request at the distinct powers above.
