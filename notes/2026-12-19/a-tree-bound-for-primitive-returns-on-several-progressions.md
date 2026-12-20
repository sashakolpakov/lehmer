# A tree bound for primitive returns on several progressions

For one stride put a different coefficient in front of each progression. When the sum of their lengths is within the algebraic degree, we bound the number of primitive signed relations of weight $k$ through any specified site by **an exponential whose base is independent of the lengths, the degree and the coefficients**. This also works for progressions of unlimited length at a sufficiently large stride.

## A bound at a marked site

Let $\gamma$ be a nontorsion algebraic unit, $D$ its degree and $h=\ln M(\gamma)$. Fix $s$ nonzero complex numbers $c_1,\ldots,c_s$. A site is a pair $(i,j)$ with $1\le i\le s$ and $j\in\mathbb Z$, and its value is $c_i\gamma^j$. Sites are distinct as labels. A primitive return is a signed set of sites of sum zero without a nonempty proper zero subsum.

Fix a site and a weight $k\ge2$. Require either one of these hypotheses.

* Within each color $i$ the available integers $j$ lie in a prescribed interval of length $l_i\ge1$, and $\sum_i(l_i-1)<D$.
* There is no restriction on the $j$ and $h>s\ln k$.

Then the number of primitive returns through the fixed site, with sign plus there, is at most

~~~math
                          (8s)^{k-1}.                                \tag{1}
~~~

Both hypotheses have rank-sensitive versions below. In particular take a unit $\beta$, stride $q$, $\gamma=\beta^q$, and $c_i=\beta^{a_i}$. If $\beta^q$ generates the field of $\beta$, the degree threshold is the degree of $\beta$ and the second hypothesis reads $q\ln M(\beta)>s\ln k$. Each progression may start anywhere.

## Specialization of grouped coordinates

Group the terms of a return by color into a row $F=(F_1,\ldots,F_s)$, with

~~~math
                F_i(T)=\sum_{j:\,(i,j)\ \mathrm{used}}\sigma_{ij}T^j,
                  \qquad \sum_i c_i F_i(\gamma)=0 .
~~~

Consider the row space $W$ over $\mathbb Q(T)$ of the family. Under either hypothesis its dimension equals the rank $r$ after evaluation at $\gamma$. The assertion also applies to any subfamily. We assume it is nonempty.

In the interval case clear the starts by separate column shifts, which are the same on every row. A nonzero minor has degree at most the sum of $l_i-1$ over the columns used and cannot vanish at $\gamma$. In the other case the sum of the absolute values of the entries of each row on the unit circle is at most $k$. Hadamard bounds the log Mahler measure of a nonzero minor of order $b$ by $b\ln k$, after clearing negative powers. A minor divisible by the minimal polynomial has log measure at least $h$. In either case only minors through order $r+1$ need be checked, since all minors of order $r+1$ vanish at $\gamma$ and a minor of order $r$ survives. Thus it suffices to take the sum of the largest $r+1$ widths $l_i-1$, or to require $h>(r+1)\ln k$. We have $r<s$ by the equation with the $c_i$.

No row formed from a nonempty proper subset of the **terms** of a solution can lie in $W$. Indeed augmenting by that row would leave the rank unchanged formally, so its value at $\gamma$ would belong to the evaluated span by the same minors argument. That would give a forbidden zero subsum. The implication uses rank preservation only on the original family.

## Recovering the exponents

Choose a matrix $B$ over $\mathbb Q(T)$ whose kernel is $W$, writing the rows as column vectors for this step. Each solution gives a formal sum

~~~math
                  \sum_{i,j}\sigma_{ij}T^j B_i=0,
~~~

where $B_i$ denotes column $i$. Every nonempty proper partial sum is nonzero. Work with the largest degree at infinity of a nonzero vector, taking the maximum over its coordinates.

Start with one block per term. Each block has a known vector up to a factor $T^{b}$, where $b$ is the exponent at a reference leaf. Among the blocks still present, at least two must tie at the greatest actual degree, since the sum is zero. Pick two that tie and merge them. Equating the two degrees uniquely fixes the difference between their reference exponents. Their sum, with the first reference retained, is known up to one common monomial factor. It is nonzero unless this was the final merge.

This gives a full binary tree, with no need to store the order in which disjoint branches were merged. Keep the marked leaf leftmost by orienting the children along its path. A plane full binary tree with $k$ leaves has at most $4^{k-1}$ possible shapes by the Catalan bound. Name the color and sign at each of the other leaves in at most $(2s)^{k-1}$ ways. Reading from the leaves up fixes all relative exponents by the degree ties. The marked exponent fixes the remaining common shift. The matrix $B$ is fixed for the family, so these choices suffice to recover a return. This proves (1).

This argument groups coordinates before applying the [rank and primitive restriction principle](counting-the-shapes-of-primitive-signed-returns.md#residues-and-rank). Counting by colors avoids a factorial for permuting sites with the same label $i$.

## A consequence for random subsets

Suppose the nonmarked sites are retained independently with probability at most $u$ and, given the mask, the bits on them are independent fair coins. Take two copies of all the binary words, and allow an edge whenever the difference of the words, with the marked plus sign adjoined, is a primitive return. A given return of weight $k$ can be used by at most an expected fraction $(u/2)^{k-1}$ of the starting words, since both the sites and the starting bits are specified. Under the first hypothesis, if $4su<1$, the expected fraction matched via moves of weight at least $K\ge2$ is therefore at most

~~~math
                         \frac{(4su)^{K-1}}{1-4su}.                   \tag{2}
~~~

Under the second hypothesis one can use the same bound for any range from $K$ up to a last weight satisfying that hypothesis. The estimate also bounds the chance of even one such move at a uniformly sampled starting word. It allows all the bits outside the progressions to be present provided those bits cannot change.

If the $k-1$ nonmarked terms have prescribed color counts $m_i$, replace (1) by

~~~math
           8^{k-1}\frac{(k-1)!}{\prod_i m_i!}
             \le \big(8\exp(\mathcal H(\pi))\big)^{k-1},
                \qquad \pi_i=\frac{m_i}{k-1},                         \tag{3}
~~~

where $\mathcal H$ is Shannon entropy in nats. Indeed one can assign the leaf colors by a permutation of this multiset. The inequality follows by sampling the colors independently with probabilities $\pi_i$. For site probabilities bounded by $u_i$ in color $i$, summing the first bound with the weights $\prod_i(u_i/2)^{m_i}$ gives $(4\sum_i u_i)^{k-1}$ at fixed weight.

The length restriction in the first hypothesis is essential to the specialization argument. For one progression the first nontrivial polynomial can already occur in length $D+1$. For slow multipliers we apply the bound after [covering moving sites by intervals along a stride](long-gaps-and-dispersed-moves-in-the-binary-matching-test.md).
