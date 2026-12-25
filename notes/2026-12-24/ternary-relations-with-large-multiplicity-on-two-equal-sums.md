# Ternary relations with large multiplicity on two equal sums

## A count on a second list given the first

Suppose uniform exponential growth fails. At a minimizing pair $(p,x)$ on the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length), let $n$ be the bit length of $p$ and put

~~~math
            S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|.
~~~

Take $m=2r$ with $m/S\to t\in(0,1]$. Under $P$ draw two independent length-$`r`$ lists of uniform positions in $`[0,n)`$, with replacement, conditional on equal sums of the powers. Write $J$ for the concatenation, $z$ for the common sum and $`\sigma_j`$ for the sign of the half, positive first. For slots $G$ put $`Z_G=\sum_{j\in G}\sigma_j x^{i_j}`$ in the prime field.

On each half prescribe $\lfloor r/3\rfloor$ labels of each of $-1,1$, with the remaining labels zero. Count assignments to the slots satisfying

~~~math
            \sum_j \sigma_j c_j x^{i_j}=0,\qquad c_j\in\{-1,0,1\}.
~~~

Write $N(J)$ for this count. Equivalently take disjoint slot sets $`G_+,G_-`$ of the prescribed sizes on each half with $`Z_{G_+}=Z_{G_-}`$. Write $V(J)$ for the set of distinct common values. These are ordinary collisions of two disjoint sums with the original signs retained on both sides. They also give ordinary unsigned binary collisions after moving negative terms across the equality.

**Theorem.** For a set of first lists of $P$-probability tending to one, the conditional probability over the second list of the following simultaneous estimates is at least $\exp(-o(S))$,

~~~math
       \boxed{\displaystyle
          \ln N(J)=m(\ln3-1)+o(S),\qquad
          \ln|V(J)|=m(\ln3-1)+o(S).}                                 \tag{1}
~~~

All errors can be taken deterministic. The upper bounds also hold with $P$-probability tending to one. There is a coupling $Q$ preserving the original law of **each half** and satisfying $`D(Q_J\Vert P)=o(S)`$ under which (1) holds with probability tending to one. Thus the lower bound is compatible with every test whose failure probability under $P$ is exponentially small in $S$.

In particular a positive exponential count survives even after requiring different common values. The count does not force either selected set to be a zero subrelation.

## Matching two readings

We give the construction for a fixed alphabet $\mathcal C\subset\mathbb Z^a$ of size $D$ with $a\ge1$. Assume for each rational affine subspace $B\subseteq\mathbb Q^a$ that

~~~math
                |\mathcal C\cap B|/D\le\exp(\dim B-a).                \tag{2}
~~~

This includes the ternary alphabet in dimension one. Prescribe identical counts on the two halves, each $r/D+O(1)$. Let $`N_{\mathcal C}`$ count assignments of this type giving equality of the vector readings. We prove the analogue of (1) for $`\ln N_{\mathcal C}`$ with leading term $m(\ln D-a)$.

Under $P$ independently label each half uniformly with the prescribed counts. For one half write $`T_c`$ for the unsigned sum on its slots of label $c$. Its two readings are

~~~math
               z=\sum_c T_c,\qquad W=\sum_c c\,T_c .
~~~

By the [integer combination estimate (2)](what-a-partial-word-reveals-about-a-return.md#integer-combinations-of-partial-sums),

~~~math
                       \mathsf H(W\mid z)=am+o(S).                   \tag{3}
~~~

Indeed the groups of this half and the entire other half have positive limiting proportions. The rows for $(z,W)$ on these groups have rank $a+1$ modulo the all-ones row because the final column vanishes and (2) gives full affine span. Their law does not depend on which slots have each label, by exchangeability. The one-row estimate gives $\mathsf H(z)=m+o(S)$.

Construct $Q$ by drawing $(z,W)$ from this marginal law and then drawing two independent labeled halves given these readings. In particular each labeled half retains its original marginal. Let $`P_0`$ be $P$ with all $m$ labels independently uniform on $\mathcal C$ without count restrictions. Under $P$ the halves are independent given $z$. Matching the second reading in the conditional construction multiplies the density on matching pairs by $1/\Pr(W\mid z)$ relative to independent prescribed-type labeling, evaluated at their common value. The type costs $`O_D(\ln m)`$ by the multinomial count. Hence

~~~math
                         D(Q\Vert P_0)=am+o(S).                      \tag{4}
~~~

To show that the cost in (4) is spent on the labels, we need a bound on the largest atom for fresh digits on the coupled positions.

## Positions remaining after the match

For $`t<1`$ let $`A_z`$ consist of the $\lfloor tn\rfloor$ most probable positions of a single draw in a half given $z$, breaking ties deterministically. The expected probability of a miss is $o(1)$ by the [one-draw estimate (5)](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#predicting-a-single-draw). Indeed after observing the other half the next-draw law depends only on $z$ and is close in expected total variation to uniform on a set of size $(t+o(1))n$. For $t=1$ use all sites. These miss estimates apply to both halves under $Q$ by the marginal property.

Fix $`0<\delta<1`$. In each label group of each half keep a fraction $1-\delta$ of the slots, rounded down, using the first such slots in order. Let $l$ be the total number kept and $I$ their positions. Condition on the label patterns and on the $`T_c`$ in each half, collectively denoted by $B$. Under $Q$,

~~~math
                       \mathsf H(I\mid B)=l\ln(tn)+o(S).              \tag{5}
~~~

Given $B$, the words in different groups are independent uniform words of the given lengths and sums. Indeed the constraints defining the match already follow from $B$. In a group of length $k$ with sum $T$, the conditional probability of the observed $b$ kept positions, of sum $T'$, is

~~~math
                    n^{-b}\frac{q_{k-b}(T-T')}{q_k(T)},
~~~

where $`q_j`$ denotes the sum law of $j$ independent uniform positions. At either size $j=k-b,k$, the negative logarithm of the corresponding mass has mean $m+j\ln(1/t)+o(S)$ by the [partial-word likelihood and information (1)](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers). This applies because the marginal of that labeled half is unchanged, and both sizes are fixed positive fractions of $m$ with a positive fraction omitted. For the negative half reflect the sum. The estimates can be averaged directly since the exponential tails dominate the $O(m\ln n)$ bound for observed log masses, with $\ln n=o(S)$ by the retained degree bound. Subtracting the two means and summing proves (5).

Consequently $I$ can be coupled to $l$ independent uniform positions on $`A_z`$ given $B$, with expected number of disagreements $o(S)$. Indeed mix uniform on $`A_z`$ with a sufficiently slowly vanishing fraction of uniform on all positions. The expected cross entropy against the resulting product law is at most $l\ln(tn)+o(S)$ by the miss bound. Thus by (5) the conditional divergence in expectation is $o(S)$. Couple successive draws by maximal couplings. Pinsker's inequality and Cauchy–Schwarz bound the expected number of disagreements by the square root of $l/2$ times the square root of the expected divergence. Removing the softening costs another $o(S)$ changes. The same argument holds under $P$ with independent prescribed-type labels.

## The largest atom and the number of relations

Given the full positions $J$, use new independent uniform digits $`d_j`$ in $\mathcal C$ and write $`M_{\mathcal C}(J)`$ for the largest atom of their signed sum. Under either $Q$ or $P$ we have

~~~math
                  -\ln M_{\mathcal C}(J)\ge am-o(S)                  \tag{6}
~~~

in probability and in expectation. Use the [deterministic-set sampling proof (6)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#lower-bounds-inside-any-deterministic-set) on the coupled sample on $`A_z`$. To make the signs explicit, sample $\lfloor l/t\rfloor$ sites without replacement on the full interval. Its intersection with $`A_z`$ is uniform given its size, which is $l+o(S)$ in probability by the variance bound. Couple with the $l$ independent draws on $`A_z`$ by an initial segment of a common random permutation after deleting repeated draws. There are $o(S)$ repeats in expectation since $S=o(n)$. Thus all but $o(S)$ draws can be matched with distinct sites of the full sample with high probability.

The [critical sample bound (2)](critical-samples-with-several-simultaneous-linear-images.md#the-cost-of-a-vector-on-one-row) at stride $n$ and one period applies simultaneously on those matched sites for either choice of sign at each site, up to $o(S)$ deletions. Its limiting cost per site is

~~~math
        \min_{V\le\mathbb Q^a}
        \left\{\frac{\dim V}{1-\delta}
               -\ln\max_y\frac{|\mathcal C\cap(y+V)|}{D}\right\}
                           \ge a
~~~

by (2), unchanged by negation. Here $S/\lfloor l/t\rfloor\to1/(1-\delta)$. This gives a lower bound $al-o(S)$, uniformly in the choice of $`A_z`$ before sampling. A change of one position costs at most $\ln D$ in negative log largest atom, since convolution by a uniform digit law reduces the maximum mass by at most a factor $D$. Restoring omitted positions cannot decrease this entropy. Let $\delta$ decrease after the sequence limit. Boundedness by $m\ln D$ justifies taking expectations.

Under $Q$ the labels conditional on $J$ are supported on its $`N_{\mathcal C}(J)`$ relations. The fraction of all assignments that work is at most $`M_{\mathcal C}(J)`$. Thus

~~~math
 \begin{aligned}
    am+o(S)&=D(Q\Vert P_0)
       \\ &\ge D(Q_J\Vert P)+\mathbb E_Q[m\ln D-\ln N_{\mathcal C}(J)]
       \\ &\ge D(Q_J\Vert P)+\mathbb E_Q[-\ln M_{\mathcal C}(J)] .
 \end{aligned}
~~~

Equation (6) forces $`D(Q_J\Vert P)=o(S)`$ and leaves only $o(S)$ slack in both inequalities. In particular $`\ln N_{\mathcal C}(J)=m(\ln D-a)+o(S)`$ in mean absolute error under $Q$. The upper bound under $P$ is immediate from (6).

For the ternary case use the same proof of (6) with fresh binary digits. Their site cost is $\ln2$, so with high probability under $Q$ every target has at most $\exp(o(S))$ representations as $`Z_G`$ for a subset $G$. Hence each common value of $`Z_{G_+}`$ and $`Z_{G_-}`$ accounts for at most $\exp(o(S))$ pairs. This proves both conclusions in (1) under $Q$.

Finally the first-list marginal is unchanged. By the divergence chain rule, for first lists of probability tending to one the conditional second-list divergence is $o(S)$, and (1) holds with conditional $Q$-probability tending to one. Binary divergence gives the claimed conditional $P$-probability at least $\exp(-o(S))$. The construction gives no assertion that this lower bound tends to one.

## The common value in a sampled relation

The new ternary relation also has a common value of high entropy. In the ternary coupling write $`T_1,T'_1`$ for the unsigned sums on the slots labeled $1$ in each half. Then

~~~math
           \mathsf H(T_1-T'_1\mid z,W)=m+o(S).                        \tag{7}
~~~

Indeed the three sums of a single half have joint entropy $3m+o(S)$ by the same integer combination estimate as in (3). The data $`(z,W,T_1)`$ recover all three. Thus $`\mathsf H(T_1\mid z,W)=m+o(S)`$, and conditional independence proves the lower bound.

For the upper bound take another half with the original labeling law given $z$, independent of the two matched halves given $z$, and write $`T''_1`$ for its corresponding sum. Each of $`T_1-T''_1`$ and $`T''_1-T'_1`$ has entropy $m+o(S)$, since each pair of halves now has the original law with independent prescribed-type labels. Also $`\mathsf H(T''_1\mid z)=m+o(S)`$ by the rank of the two readings on one half. The pair of differences determines $`T_1-T'_1`$ and, given $`T_1,T'_1`$, recovers $`T''_1`$. Its conditional entropy given $z$ is therefore at least

~~~math
           \mathsf H(T_1-T'_1\mid z)+\mathsf H(T''_1\mid z).
~~~

This proves (7). Thus the two equal signed sums in the constructed ordinary collision carry entropy of order $m$ even after fixing both matching readings. This explains why the count alone does not imply many zero subrelations.
