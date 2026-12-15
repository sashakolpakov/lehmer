# When a sparse subset sum first has a second representation of the same size

Sample a uniform $`k`$-subset $`I`$ of the exponent positions $`0,\ldots,m-1`$. Let $`C`$ be the event that some **different $`k`$-subset of the entire window** has the same sum of powers as $`I`$. For a Salem number and $`1\le k\le m^{2/3}`$,

~~~math
                         \Pr(C)\ \ll\ k^3/m^2 .                            \tag{1}
~~~

The constant is absolute as the Salem number and its degree vary. The same bound holds for roots of irreducible power substitutions of Salem minimal polynomials. For Lehmer's degree-ten example, the probability of a second representation tends to $`1-e^{-24\lambda^3}`$ at $`k\sim\lambda m^{2/3}`$ for every fixed $`\lambda>0`$. The limit and the transfer to prime fields are given below. For general fixed nontorsion units the corresponding unconditional upper bound is $`O(k^2/m)`$ at $`k\le\sqrt m`$ once $`m`$ is sufficiently large for the unit.

## A bound from the two sides of a primitive relation

Let $`P(X)=Q(X^s)`$ be monic and irreducible over the rationals and let $`\alpha`$ be a nontorsion algebraic unit with minimal polynomial $`P`$. One may always use $`s=1`$. Write $`\beta=\alpha^s`$, let $`R>1`$ be the maximum modulus of a conjugate of $`\beta`$, and put $`U=\max(1,1/\ln R)`$. A primitive relation is an equality between the sums on disjoint sets $`A,B`$ of distinct positions, with nonempty union, for which the signed difference has no proper nonempty vanishing subsum. Either side may be empty. Fix $`a\ge2`$ and assume that every primitive relation in the window satisfies $`\max(|A|,|B|)\ge a`$.

Write $`t=k/m`$. Given $`0<\delta<1/2`$, assume $`t`$ is sufficiently small in terms of $`a,\delta`$ and $`U\le t^{-1/2+\delta}`$. Then

~~~math
                        \Pr(C)\le C_{a,\delta}\,m t^a .                    \tag{2}
~~~

Indeed $`[\mathbb Q(\alpha):\mathbb Q(\beta)]=s`$, so primitive relations lie in a single exponent class modulo $`s`$. On dividing the indices in that class by the stride, they become translated patterns at $`\beta`$. The number of oriented primitive relations on $`j`$ sites in the whole window is bounded both by $`C_jm`$ and by $`m(C_0 U)^{j-1}`$ with absolute $`C_0`$. For the first bound, anchor the lowest exponent and fix the signs. The remaining ratios give a nondegenerate unit equation in $`j-1`$ variables in a group of rank at most $`j-1`$, so the number of normalized shapes depends only on $`j`$. This also bounds the number incident to any specified site. For the second bound, at a conjugate of modulus $`R`$ merge two comparable terms in the partial sum, counting products of at most $`1+2\ln2/\ln R`$ possible relative shifts at the internal nodes of an ordered binary tree. A comparable pair always exists because otherwise the largest modulus exceeds the sum of the others. Primitivity keeps the child values nonzero. In either bound each normalized pattern has at most $`m`$ translations over all exponent classes combined. [Unit equation theorem](https://annals.math.princeton.edu/2002/155-3/p04) · [Tree count with constants](../2026-12-11/counting-primitive-signed-power-relations-by-arity-at-an-expanding-conjugate.md)

Cancel the common positions of two equal-sized representations, then partition the difference into primitive relations. Some component has at least as many sites removed from $`I`$ as added. If it has $`j`$ sites, the number removed is at least $`\max(a,\lceil j/2\rceil)`$. Sampling without replacement includes any specified $`h`$ sites with probability at most $`t^h`$. The bounded arities $`j<J`$ therefore cost $`O_J(mt^a)`$. For larger $`j`$ the total cost is at most $`m\sum_{j\ge J}(C_1U\sqrt t)^j`$. For sufficiently small $`t`$ the base is at most $`t^{\delta/2}`$, so choosing $`J>2(a+1)/\delta`$ suffices. The same argument bounds by $`O_{a,\delta}(mt^{a+1})`$ the probability of containing the removed side of any component with at least $`a+1`$ removed sites and at least as many removed as added.

Every nontorsion unit permits $`a=2`$, since no term vanishes and distinct powers differ. Every reciprocal nontorsion unit permits $`a=3`$. In a signed relation of size at most four, write the terms as $`u_i=\pm\alpha^{e_i}`$. Conjugating by the embedding $`\alpha\mapsto\alpha^{-1}`$ gives both $`\sum u_i=0`$ and $`\sum u_i^{-1}=0`$. For three terms $`\prod_i(T-u_i)`$ has only cubic and constant terms. For four terms it is even. Either case forces a quotient of powers on distinct sites to be a root of unity, as also happens for two terms. For Salem $`\beta`$, $`\ln R=\ln M(\beta)`$. Voutier's bound gives $`U\ll(\ln m/\ln\ln m)^3`$ uniformly at degree at most $`m`$ after including bounded degrees. Hence for $`t\le m^{-1/3}`$ one may take $`\delta=1/4`$ eventually. If the degree of $`\alpha`$ is at least $`m`$, the first $`m`$ powers are linearly independent and the collision probability is zero. This proves (1) at arbitrary degree. For each fixed unit the same choice works once $`t`$ is sufficiently small for its house. [Voutier's height theorem](https://doi.org/10.4064/aa-74-1-81-95)

## The probability at the critical cardinality

Keep $`a,\delta`$ fixed and take $`k\sim\lambda m^{1-1/a}`$, $`\lambda>0`$, under the assumptions of (2). Let $`\mathcal A_m`$ be the family of distinct $`a`$-sets $`A`$ for which a primitive relation in the window sends $`A`$ to some $`B`$ with $`|B|\le a`$. Count $`A`$ only once even if it has several alternative sides. Put $`D_m=|\mathcal A_m|`$. Uniformly along such sequences,

~~~math
                       \Pr(C)=1-\exp(-D_m t^a)+o(1).                       \tag{3}
~~~

The number $`Z`$ of members of $`\mathcal A_m`$ contained in $`I`$ has an asymptotic Poisson law along each subsequence on which $`D_m t^a\to\mu`$, with mean $`\mu`$. Indeed $`D_m=O_a(m)`$ and each site belongs to $`O_a(1)`$ members. In its $`r`$th factorial moment the tuples of disjoint sets number $`D_m^r+O_{a,r}(m^{r-1})`$, with inclusion probability $`(k)_{ar}/(m)_{ar}\sim t^{ar}`$. Here $`(v)_u`$ denotes the falling factorial. A tuple of distinct sets with $`b<r`$ connected components under intersection has $`O_{a,r}(m^b)`$ choices and union size at least $`ab+1`$. Its contribution tends to zero. The factorial moment criterion gives the law, including $`\mu=0`$. Since $`D_m t^a`$ is bounded, this subsequence assertion also evaluates $`\Pr(Z=0)`$ without assuming the means converge.

The last estimate in the proof of (2) gives $`\Pr(C,\ Z=0)=o(1)`$. For the reverse implication, every relation witnessing membership in $`\mathcal A_m`$ has at most $`2a`$ sites. There are $`O_a(1)`$ normalized oriented shapes, with possibly varying offsets. The expected number of witnesses whose entire removed side and even one site of the added side belong to $`I`$ is $`O_a(mt^{a+1})=o(1)`$. A clean witness with $`|B|=a`$ therefore gives a second representation immediately.

For $`b=|B|<a`$ one must restore the cardinality. Discard shapes with fewer than $`m^{1-1/(2a)}`$ allowed translates. The probability that $`I`$ contains an $`a`$-side of any discarded shape is $`O_a(m^{1-1/(2a)}t^a)=o(1)`$. For each remaining shape greedily choose $`L\gg_a m^{1-1/(2a)}`$ translates with pairwise disjoint supports. A translate conflicts with at most $`(2a)^2`$ others, each conflict being determined by aligning two sites. The expected number with their entire $`b`$-side selected is $`L(k)_b/(m)_b\sim Lt^b\to\infty`$. Their indicators have nonpositive pairwise covariances, so with probability tending to one at least half that mean occur. For $`b=0`$ all $`L`$ occur. The expected number additionally hitting any of the $`a`$ other sites is at most $`aLt^{b+1}=o(Lt^b)`$. Thus there are arbitrarily many clean reverse switches with probability tending to one, simultaneously for the bounded number of shapes. Some such switch is disjoint from the chosen forward witness. Applying both changes the subset, preserves its sum and restores its cardinality. This proves (3).

At a fixed unit admitting a signed relation, let $`a`$ be the least possible maximum side size of a primitive relation over all exponents. The number $`v_a`$ of distinct normalized $`a`$-side shapes in (3) is finite and positive by the unit equation bound. Each has a fixed completion and hence $`m-O_\alpha(1)`$ eligible translations. Thus $`D_m=v_am+O_\alpha(1)`$, and at critical cardinality (3) tends to $`1-e^{-v_a\lambda^a}`$. If no signed relation exists, all subsets are distinct at every width.

## Prime fields and sharpness for a Salem number

There is a single relative-density-one set of primes on which the following transfer holds at $`m=\lceil\log_2p\rceil`$ for every multiplier of order greater than $`2m^2`$. For some absolute $`\gamma>0`$, either there is no signed return of size at most $`\gamma m`$, or a single nontorsion unit polynomial $`P`$ accounts for exactly all such returns in this window. To see this, list the signed polynomials of degree below $`m`$ and weight at most $`\gamma m`$, normalized to be monic with unit constant. There are at most $`\exp[(h(\gamma)+\gamma\ln2+o(1))m]`$ with $`h`$ the binary entropy in nats. Each has at most $`m`$ irreducible factors, each of measure at most $`\sqrt m`$. Two different factors have a nonzero resultant of log magnitude $`O(m^2)`$ by the root product. For $`\gamma`$ sufficiently small, excluding the prime divisors of these pairwise resultants costs $`o(2^m/m)`$ primes from the bit dyad. At a remaining prime, any factor reducing to the chosen root is therefore the same for every such return. A cyclotomic factor of degree below $`m`$ has conductor at most $`2(m-1)^2`$ since $`v\le2\varphi(v)^2`$, excluding it by the order condition. This argument works equally with either endpoint convention for the bit width. [Sparse transfer on a positive fraction of the full width](../2026-12-11/when-the-shortest-relations-account-for-all-collisions-in-a-sparse-prime-mask.md#a-single-algebraic-factor-for-small-supports-throughout-the-original-interval)

When $`2k\le\gamma m`$, every difference and every subsum used to test primitivity transfers exactly. In the collision-free case $`\Pr(C)=0`$. In the marked case (2) and (3) apply with the stated hypotheses on $`P`$ and its window. Formula (1) is consequently uniform over **all** marked factors of the form $`Q(X^s)`$ with $`Q`$ a Salem minimal polynomial on this prime set, including varying $`s`$ and varying degrees. For a fixed source and its reducing root one may also discard directly the prime divisors of the nonzero norms of all signed words of weight at most $`2k=o(m)`$. There are $`\exp(o(m))`$ words, each of log norm $`O_\alpha(m+\ln(2k))`$, so this direct exclusion costs only $`\exp(o(m))`$ primes per dyad.

For Lehmer's degree-ten Salem root, with minimal polynomial $`L=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1`$, one has the identity

~~~math
 1+X^8+X^{12}-X-X^5-X^{13}=(1-2X+2X^2-X^3)L(X).
~~~

This relation is primitive since no return on at most four terms is possible and a single term cannot vanish. It gives $`a=3`$. In fact $`v_3=24`$, so the probability of a second representation at $`k\sim\lambda m^{2/3}`$ tends to **$`1-e^{-24\lambda^3}`$**. To reproduce the integer count, normalize the smaller of the two lowest exponents to zero. All critical relations have two or three terms on either side. The established complete five-term enumeration gives span at most 19. For six terms the norm bound at each gap and its reciprocal bounds the successive gaps by 10, 49, 71, 49, 10, for total span at most 189. Reduction modulo $`L`$ followed by an integer radix encoding distinguishes zero exactly on every signed sum of at most six terms in that range. The following calculation run from the repository root finds 17 relations and 24 different triples after translation. [Five-term patterns and exact encoding](../2026-12-13/verify_minimal_five_term_patterns_at_lehmers_unit.py) · [Proof of the six-term span bound](../2026-12-13/transferring-rich-signed-representations-of-an-arbitrary-prime-field-target.md)

~~~python
import sys
from collections import defaultdict
from itertools import combinations

sys.path.insert(0, "notes/2026-12-13")
from verify_minimal_five_term_patterns_at_lehmers_unit import encoded_powers

powers = encoded_powers(189, 6)
sites = range(1, len(powers))
anchored = defaultdict(list)
for size in (1, 2):
    for rest in combinations(sites, size):
        anchored[powers[0] + sum(powers[i] for i in rest)].append((0,) + rest)

critical = set()
relations = 0
for size in (2, 3):
    for other in combinations(sites, size):
        for first in anchored.get(sum(powers[i] for i in other), ()):
            if set(first).isdisjoint(other):
                relations += 1
                for side in (first, other):
                    if len(side) == 3:
                        critical.add(tuple(i - side[0] for i in side))
assert (relations, len(critical)) == (17, 24)
~~~

The same limit as at the fixed source holds at a positive lower relative density of eligible reducing primes. Completely split primes in the fixed splitting field have positive density. On each dyad, primes giving order at most $`2m^2`$ divide a product of nonzero norms of $`\alpha^j-1`$ whose logarithm is $`O_\alpha(m^4)`$, and the further sparse norm exclusions have density zero. [Lehmer's Salem polynomial](https://arxiv.org/abs/1408.0195) · [Eligible reductions of fixed units](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

These estimates concern a uniformly sampled subset and the existence of a competitor anywhere in its cardinality layer. They leave open the uniform positive exponential rate for the full binary word.
