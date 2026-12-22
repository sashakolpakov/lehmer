# How two primitive returns force cheaper changes on half the sites

Let $F=[0,n)$, let $`v_j=x^j`$ for a nonzero multiplier in a prime field or in $\mathbb C$, and write $r$ for the largest size of a set of positions with all its binary subset sums distinct. We prove a local sufficient condition for $r\gg n$. It tests the **overlap** of primitive signed relations at just one chosen root. The test counts only the new sites of a relation, and permits fractional covers of these new sites. A relation has to allow a strictly cheaper substitution in the original one.

A signed set has one sign at each of its sites. We use its support for intersections and cardinalities. A return has signed sum zero. It is primitive if no nonempty proper subset returns in the inherited signs, and we always require it to be nonempty. Fix $i\in F$. A rooted return $A$ is primitive and contains $(i,+)$. Write $`A'=A\setminus\{i\}`$, which is nonempty.

Order the positions arbitrarily. Compare supports first by cardinality, then lexicographically by their incidence vectors in this order, with zero before one. Write $\prec$ for this strict order. A primitive return $C$ is eligible for $A$ when

* $C$ avoids $i$ and meets both $A'$ and $F\setminus A$,
* the signs of $C$ agree with $A$ on $C\cap A'$,
* $C\setminus A\prec C\cap A'$.

Thus at least half of $C$ is shared. Subtracting $C$ from $A$ gives a strictly earlier return containing $(i,+)$. If needed keep just its primitive part through $i$. That part must use at least one new site by primitivity of $A$. The same argument works for the simultaneous subtraction of any nonempty disjoint collection of eligible returns. Indeed the order is preserved by adjoining disjoint common sites, so one may do the substitutions successively.

## A finite test at one root

Fix any real $K\ge1$. For each rooted $A$ and each $a\in A'$ form a family of signed patterns on $F\setminus A$,

~~~math
 \mathcal R_a(A)=\{C\setminus A:\ C\text{ eligible for }A,\ a\in C\}.
~~~

Count a pattern only once. Suppose one root $i$ and one ordering have the following property. For every rooted $A$ with $`|A'|\le n/(32K)`$, at all but at most $`|A'|/16`$ of its sites $a\in A'$ one can do both of the following.

1. Choose and delete a set of at most $3K$ sites outside $A$, dropping the patterns that touch those sites. The choice may depend on $A$ and $a$.
2. Cover every remaining pattern by a collection of nonempty signed subpatterns with at most $K^j$ different subpatterns of size $j$ for each $j\ge1$. A pattern is covered if it contains one of them with matching signs.

Then

~~~math
 \boxed{\displaystyle
                r>\frac{n}{2^{18}K}.}                                \tag{1}
~~~

In particular it suffices to bound the numbers of distinct remaining patterns themselves by $K^j$ at size $j$. The theorem also permits charging many patterns to a common part. Here the [cover method for primitive returns](../2026-12-18/a-cover-bound-for-primitive-returns-after-prescriptions-and-erasures.md) applies just to the local extensions of a given return. We do not have the required uniform cover for powers of large order.

## An estimate for arbitrary signed relations

A signed mask of density $u$ retains sites independently with probability $u$ and gives each retained site an independent fair sign. Use

~~~math
    0\lt u\le1/2,\qquad b=\frac{u}{1-u},\qquad t=\lfloor 1/u\rfloor .
~~~

For fixed $A$ let $\Lambda(A)$ be the probability that a fresh signed mask of density $b$ on $F\setminus A$ contains the outside parts of pairwise disjoint eligible returns covering at least $`|A'|/2`$ sites of $A'$. Here and below containment includes the signs. For a signed mask $M$ of density $u$ off $i$ we claim

~~~math
 \boxed{\displaystyle
 \Pr\{\exists\, A\text{ rooted at }i:\ A'\subseteq M,
                              \ \Lambda(A)\le\eta\}
                   \le \frac1t+2\eta\qquad(0\le\eta\le1).}          \tag{2}
~~~

This estimate holds for any list of nonzero elements in an abelian group. It bounds the event of **any** such return, irrespective of how many returns might be present in the mask.

First take two rooted returns $A,B$ with $A',B'$ disjoint. Decompose the signed difference $A-B$ into primitive returns by removing minimal nonempty zero subsums. Every piece meets both sides by primitivity of $A,B$. For each piece mark its later side in the order $\prec$. If the marked side is in $A'$ the piece is eligible for $A$, and otherwise its negative is eligible for $B$. The marked sites total at least $`(|A'|+|B'|)/2`$. Consequently on one side they cover at least half that side. For $A$ the outside signs are the negatives of the signs in $B'$, and conversely.

Give each site off $i$ one of $t$ colors with probability $u$ each, leaving it uncolored with probability $1-tu$. Give the sites independent fair signs. In each color witnessing the event on the left of (2), select a witnessing rooted return by a fixed rule using just that signed color. Let $X$ be the number of witnessing colors and $q$ their common marginal probability.

Given the entire first signed color and its selected $A$, the **negative** of a second color is a signed mask of density $b$ on the positions outside the first color. It is empty on all the other sites of the first color. Extending it independently on the unused sites of that color off $A$ gives a full density-$`b`$ signed mask outside $A$. Thus the conditional probability that the second color supplies the outside parts for half coverage of $A'$ is at most $\Lambda(A)\le\eta$. This upper bound needs no conditioning on the second color witnessing anything.

For each pair of witnessing colors, the difference argument supplies half coverage in at least one direction. Summing over ordered color pairs therefore gives

~~~math
      \frac{tq(tq-1)}2\le\mathbb E\binom X2
                     \le t(t-1)q\eta .
~~~

This proves (2), including $q=0$.

## Applying the estimate to powers

Suppose $u\le1/256$ and $r\le un/1024$. For **each** specified root $i$, with probability at least $1/8$ a signed mask $M$ of density $u$ off $i$ satisfies all three assertions.

* There is a rooted $A$ with $A'\subseteq M$.
* Every such $A$ has $\Lambda(A)>1/4$.
* $`|M|\le8un`$.

For the first assertion let $D$ be the unsigned mask. Let $`\mu_D`$ be the law of the sum of independent fair bits on $D$ and $`d_i(D)`$ its total variation distance from its translate by $`v_i`$. By the [endpoint entropy estimate and the matching inequality](a-common-set-of-positions-for-matching-every-power.md#covering-all-the-selected-sites-at-once),

~~~math
 \mathbb E d_i(D)\le
 \sqrt{\frac{4r}{un}\big(1+\ln(1+un/r)\big)}<\frac15 .               \tag{3}
~~~

Indeed the expected entropy in nats on $l$ consecutive sites has decreasing increments by adding independent noise and translating the interval. The mean information of the extra bit at $i$ times $u$ is at most the last increment on the longer adjacent interval ending or starting at $i$. Its length is at least $n/2$. Binary shattering bounds the expected entropy of the full interval by $r(1+\ln(1+un/r))$, and the information at fixed mask is at least $`d_i(D)^2/2`$. This gives (3).

Conditional on $D$, mark its bit-one sites positive and its bit-zero sites negative. For a uniform word of sum $z$, the probability that $`z+v_i`$ occurs as another binary sum is at least $`1-d_i(D)`$ by the overlap of the two laws. Subtract a word of sum $`z+v_i`$ from the original and add $(i,+)$. The primitive part through $i$ gives the required $A$. The second assertion costs at most $1/t+1/2$ in failure probability by (2), and the third at most $1/8$ by Markov's inequality. Their total failure probability together with (3) is less than $7/8$.

## What has to survive outside a single return

Fix any $A$ with $\Lambda(A)>1/4$. For $a\in A'$ let $`q_a`$ be the probability that a signed mask of density $b$ outside $A$ contains some member of $`\mathcal R_a(A)`$. Half coverage gives

~~~math
       \sum_{a\in A'}q_a>|A'|/8.
~~~

Thus more than $`|A'|/15`$ sites have $`q_a>1/16`$. At **each** such site, after any deletion of at most $1/(32b)$ outside sites, the probability of containing some surviving pattern is greater than $1/32$, since hitting the deleted set costs at most $1/32$.

Give nonempty signed subpatterns $P$ arbitrary weights $`w_P\ge0`$ such that each surviving pattern contains total weight at least one. Taking expectations of the weight contained in the mask yields

~~~math
 \boxed{\displaystyle
               \sum_P w_P (b/2)^{|P|}>1/32.}                       \tag{4}
~~~

In particular the surviving patterns have more than $(1/(17b))^j$ distinct members at some size $j\ge1$. Otherwise the sum in (4) for the cover by whole patterns is at most $`\sum_{j\ge1}34^{-j}=1/33`$.

To prove (1), take $u=1/(256K)$. If $r\le n/(2^{18}K)$ the three assertions furnish $A$ with $`|A'|\le n/(32K)`$ and $\Lambda(A)>1/4$. There is a site with $`q_a>1/16`$ at which the proposed cover exists. We have $b\le 1/(255K)$, so the permitted deletion of $3K$ positions is within the budget in (4). The proposed cover costs at most $`\sum_{j\ge1}(Kb/2)^j\le1/509`$, a contradiction.

## Excluding all short primitive relations from the overlap

If $r=o(n)$ take $u=1024r/n$ for all sufficiently large $n$. At each root there is then a rooted $A$ with $`|A'|\le8192r`$ such that (4) holds on more than $`|A'|/15`$ sites for all the indicated deletions. One may also require $A'$ to avoid any prescribed set of $o(n/r)$ positions by the positive probability bound above.

For powers of a nontorsion algebraic unit, the [bound on exponent differences in primitive relations](../2026-12-13/why-small-net-sign-counts-require-many-changes-in-the-representing-rows.md#short-primitive-relations-and-a-localized-linear-functional) gives a set of at most $D(m)$ nonzero offsets covering all pairwise differences of sites in primitive returns of size at most $m$. The set may depend on the unit, and $D(m)$ depends only on $m$. This also applies to prime reductions preserving binary equalities in both directions. Choose $m\to\infty$ sufficiently slowly that $uD(m)\to0$. Exclude those offsets from $i$ in choosing $A$, so $`|A|>m`$. For each of the specified sites $a$ delete those offsets from $a$ outside $A$. Every eligible $C$ through $a$ with surviving outside pattern has $`|C|>m`$, since it must use at least one outside site.

Consequently (4) still holds when both primitive returns have growing size and share at least half of the second return. The size $j$ in the count of new patterns measures only the outside part. It need not be comparable to the whole size of either return.
