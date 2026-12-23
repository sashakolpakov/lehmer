# Matching by moving the initial blocks of a permutation

## One cost for a family of subsets

On a finite ground set $V$ of size $n$, let $\mathcal F$ be an upward closed family not containing the empty set. Call a set free for $\mathcal F$ when it does not belong to $\mathcal F$, equivalently when it contains no member. Write $`R_q`$ for the set retaining each element independently with probability $q$. Define

~~~math
 g_{\mathcal F}(q)=\Pr(R_q\notin\mathcal F),\qquad
 d(\mathcal F)=\int_0^1 g_{\mathcal F}(q)\,dq
    =\frac1{n+1}\sum_{j=0}^n
          \frac{\#\{A\notin\mathcal F:|A|=j\}}{\binom nj}.
~~~

The last expression is the normalized Lubell mass of the free sets. It follows either by integrating the binomial weights or by placing a marker at a uniform position of a random permutation. Thus $1/(n+1)\le d(\mathcal F)\le1$, including the empty family. For general families of nonempty sets apply the definition to their upward closures. This does not change the existence of disjoint representatives.

For context, [Frankl and Kupavskii](https://arxiv.org/abs/1804.03581) discuss the classical inequalities for disjointness and partitions at prescribed sizes. We use a permutation argument for the average over all sizes.

**Theorem.** If $`\mathcal F_1,\ldots,\mathcal F_s`$ have no pairwise disjoint representatives $`A_i\in\mathcal F_i`$, then

~~~math
                 \boxed{\displaystyle
                        \sum_{i=1}^s d(\mathcal F_i)\ge1 .}             \tag{1}
~~~

The families need not be distinct. In particular, for one family with matching number $r$,

~~~math
                   \boxed{\displaystyle d(\mathcal F)\ge\frac1{r+1}.} \tag{2}
~~~

For the whole list in (1) there is an index $i$ such that **simultaneously for every real $\ell\ge1$**

~~~math
      \boxed{\displaystyle
        \int_0^1(1-q)^{\ell-1}g_{\mathcal F_i}(q)\,dq
                            \ge\frac1{s+\ell-1}.}                      \tag{3}
~~~

Taking $s=r+1$ copies gives $1/(r+\ell)$. The family of sets hitting a fixed $r$-set gives equality for every $\ell$.

## Moving the greedy blocks

Permute $V$ and one distinguished marker uniformly. Let $P$ be the list before the marker and $Q$ the list after it. We identify lists with their underlying sets when testing membership in families. A random order arises by sorting independent uniform labels on $[0,1]$. Conditional on the marker label $q$, the set $P$ has law $`R_q`$.

Given $P$, take the shortest initial block belonging to $`\mathcal F_1`$, then the shortest initial block of what remains belonging to $`\mathcal F_2`$, and continue until no such block exists. Under the hypothesis of (1), the number $m$ of successes is at most $s-1$. The remaining tail $T$ is free for $`\mathcal F_{m+1}`$. With the extracted blocks denoted by $`B_1,\ldots,B_m`$, move

~~~math
            B_1\cdots B_m T\mid Q
                       \quad\longmapsto\quad
            T\mid B_1\cdots B_m Q .
~~~

Here the bar denotes the marker. For a specified $m$, the map is injective. Read the first $m$ greedy blocks from the list immediately after the marker in the output, in the original family order. They are uniquely determined because each is a shortest successful prefix. Move them back before $T$. The case $m=0$ is the identity. The image for $m$ therefore has probability at most $`d(\mathcal F_{m+1})`$. Sum over $m$ to prove (1). Taking $s=r+1$ copies gives (2).

For a single family, let $L(Q)$ be the number of its consecutive greedy blocks in $Q$ until the first failure. Every output with free prefix has exactly $1+L(Q)$ preimages, including itself. Thus

~~~math
       \mathbb E[\mathbf1_{\{P\notin\mathcal F\}}(1+L(Q))]=1,\qquad
       (r+1)d(\mathcal F)-1=
             \mathbb E[\mathbf1_{\{P\notin\mathcal F\}}(r-L(Q))].      \tag{4}
~~~

### Equality and deletion for a single family

For $r\ge1$, equality in (2) holds exactly when **no** deletion of at most $r-1$ elements allows the remaining set to be partitioned into $r+1$ free classes, allowing empty classes. Indeed, if a free prefix is followed by $m\le r-1$ greedy blocks and a free tail, delete the last element of each block. Each shortened block is free by minimality. Together with the prefix and tail these give $m+2\le r+1$ free classes.

Conversely, if such a partition exists, first delete additional elements, if needed, to make the number deleted exactly $r-1$. This is possible since $n\ge r$ and the free sets are downward closed. Place one free class before the marker. Put the other $r$ classes after the marker with one deleted element between successive classes. Every successful consecutive block in this suffix must use a deleted element, so $L(Q)\le r-1$. By (4) the inequality is strict.

For example, requiring at least $a$ elements of a fixed set of size $(r+1)a-1$ gives equality in (2) for every positive integer $a$. After deleting $r-1$ elements, there are still at least $(r+1)(a-1)+1$ marked elements, too many for $r+1$ free classes.

## Subadditivity for combining demands

Write $\mathcal F\square\mathcal G$ for the sets containing disjoint representatives of these two families. The same argument gives

~~~math
          \boxed{d(\mathcal F\square\mathcal G)
                                \le d(\mathcal F)+d(\mathcal G).}       \tag{5}
~~~

In fact, when $P$ has no such disjoint representatives, either it is free for $\mathcal F$ or its first greedy $\mathcal F$-block leaves a tail free for $\mathcal G$. Move just that block after the marker. The output has prefix free for $\mathcal G$ and suffix belonging to $\mathcal F$. Thus (5) holds with $\Pr(P\notin\mathcal G,\ Q\notin\mathcal F)$ subtracted on the right.

This refinement also works for any integer $\ell\ge1$ with $\ell$ labeled markers. Take $P$ before the first marker and $Q$ between the first and second markers, or to the end if $\ell=1$. The probability of a free prefix for $\mathcal F$ is now $`\ell\int_0^1(1-q)^{\ell-1}g_{\mathcal F}(q)\,dq`$ by the minimum label distribution. Replace each $d$ in (5) by its corresponding probability and use the same subtraction. The proof moves the block immediately after the first marker and recovers it from the next region.

For $r+1$ identical families there is also a direct counting proof of (3) with integer $\ell$. For every permutation whose initial prefix contains a member, move all its successful greedy blocks, in order, immediately after any one chosen marker. There are $\ell$ choices, and the resulting initial prefix is free. In a permutation with free prefix, the possible inverse moves at each marker correspond to taking any positive number of initial greedy blocks in the region after that marker up to the next marker or the end. Summed over the markers the number of choices is at most $r$, by disjointness. This gives $\ell\Pr(P\in\mathcal F)\le r\Pr(P\notin\mathcal F)$.

## A single crossing and all decreasing weights

Let $`g=g_{\mathcal F}`$ and $d=d(\mathcal F)$. For every nonnegative integrable nonincreasing weight $w$,

~~~math
             \boxed{\displaystyle
           \int_0^1 w(q)g(q)\,dq
                      \ge\int_0^1 w(q)(1-q)^{1/d-1}\,dq .}             \tag{6}
~~~

To prove this, use entropy tensorization on the independent inclusion indicators. For the indicator $Z$ of a free set, $`\mathop{\mathrm{Ent}}(Z)=-g\ln g`$ where $`\mathop{\mathrm{Ent}}(W)=\mathbb E[W\ln W]-(\mathbb EW)\ln(\mathbb EW)`$ with $0\ln0=0$. Tensorization bounds this by the sum of the expected single-coordinate entropies. For completeness the estimate follows by iterating the identity expressing entropy as mean conditional entropy plus entropy of the conditional mean. The latter is at most the mean of the entropies in the remaining variables by convexity of the entropy functional, which follows from the log-sum inequality.

A coordinate contributes only when its insertion turns a free set into a nonfree set. Then the local entropy is $-(1-q)\ln(1-q)$. The sum of the probabilities of these changes is $-g'(q)$ by differentiating the multilinear average along the diagonal. Thus

~~~math
             -g(q)\ln g(q)
                     \le -(1-q)\ln(1-q)\,(-g'(q)) .
~~~

This says exactly that $\ln g(q)/\ln(1-q)$ is nondecreasing on $(0,1)$. Consequently $g(q)-(1-q)^{1/d-1}$ changes sign at most once, from positive to negative, and its integral is zero. Each initial interval therefore has nonnegative integral of the difference, proving (6) by superposition of initial intervals. For nonnegative nondecreasing weights the inequality reverses.

Under the hypothesis of (1) choose any index with $`d(\mathcal F_i)\ge1/s`$. Apply (6) with $w(q)=(1-q)^{\ell-1}$. The result is at least $`1/(1/d(\mathcal F_i)+\ell-1)\ge1/(s+\ell-1)`$, proving (3) for the same index throughout.

## Arbitrary deletions

Restrict $\mathcal F$ to the ground set outside any prescribed $b$ positions and denote the new cost by $d'$. A sample missing the deleted positions and free for the restriction is free for the full family. Using (6) on the restriction with $w(q)=(1-q)^b$ gives

~~~math
             d\ge\int_0^1(1-q)^b g_{\mathrm{restricted}}(q)\,dq
                  \ge\frac1{b+1/d'}.
~~~

Equivalently,

~~~math
       \boxed{\displaystyle
          \frac1{d'}\ge\frac1d-b,\qquad
          d'\le\frac{d}{1-bd}\quad\text{if }bd<1 .}                  \tag{7}
~~~

The first bound always applies. Equality occurs if the family consists of sets hitting a fixed marked set and all deleted elements are marked.

Thus if $`d_i=d(\mathcal F_i)`$, $`bd_i<1`$ for every $i$, and

~~~math
                      \sum_{i=1}^s\frac{d_i}{1-bd_i}<1,
~~~

pairwise disjoint representatives still exist after **any** deletion of $b$ positions. Apply (7) separately and then (1). Combining (5) and (7) also bounds the cost of realizing all demands on one restricted sample.
