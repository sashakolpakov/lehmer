# How many balanced color exchanges each ordinary carry admits

Fix elements $`a_1,\dots,a_m`$ of an abelian group. On any set $`J`$ of positions let $`Y(J)`$ count the distinct binary subset sums. Take $`k\ge2`$ colors and write $`Q=1+k(k-1)`$. At each position of $`J`$ choose one of $`Q`$ symbols: leave it unused, or send its weight from one color to a different color. An assignment is balanced if the incoming and outgoing weights agree at every color.

**Theorem.** Every set of positions admits at least

~~~math
                  Q^{|J|}Y(J)^{-3(k-1)}                              \tag{1}
~~~

balanced assignments. In particular, a deficit by a factor $`e^{\delta m}`$ in the number of balanced assignments, even on just one specified set of positions, gives $`\ln Y(\{1,\ldots,m\})\ge\delta m/[3(k-1)]`$.

For three colors this controls the multiplicity at **every** genuine ternary carry. For more colors it forces simultaneous signed relations with overlapping supports and gives an explicit rate when such a configuration is absent.

## A two-function inequality for the color pair

Choose two colors $`U,V`$ with mass $`1/(kQ)`$ on each diagonal pair and $`1/Q`$ on each off-diagonal pair. Each marginal is uniform. Forget which color produced a diagonal pair to obtain the uniform law on the $`Q`$ symbols. Write $`E`$ for the uniform average on colors. For real functions the coupling satisfies

~~~math
 \mathbb E[f(U)g(V)]=(Ef)(Eg)-t\mathop{\mathrm{Cov}}(f,g),
 \qquad t=(k-1)/Q<1/k.                                               \tag{2}
~~~

For nonnegative $`f`$ put $`L(f)=(E\sqrt f)^2`$. Then

~~~math
                   L(f)^2+\mathop{\mathrm{Var}}(f)/k\le (Ef)^2.          \tag{3}
~~~

By homogeneity take $`Ef=1`$ and write $`u_i=\sqrt{f_i/k}`$. Read indices modulo $`k`$ and set $`c_h=\sum_i u_i u_{i+h}`$, so $`c_0=1`$. Cauchy–Schwarz applied to all shifts, and then to the $`k`$ summands for each nonzero shift, gives

~~~math
 L(f)^2=\left(k^{-1}\sum_h c_h\right)^2
 \le k^{-1}\sum_h c_h^2
 \le k^{-1}+\sum_{h\ne0}\sum_i u_i^2u_{i+h}^2
 =1+k^{-1}-\sum_i u_i^4.
~~~

This is (3). In (2) bound the covariance by the product of the standard deviations. By (3) the vector with coordinates $`L(f),\sqrt{t\mathop{\mathrm{Var}}(f)}`$ has norm at most $`Ef`$. Cauchy–Schwarz on this vector and its counterpart for $`g`$ proves $`\mathbb E[f(U)g(V)]\ge L(f)L(g)`$ for nonnegative functions.

The inequality holds for independent copies of the color pair on all positions, with $`L(F)=(\mathbb E\sqrt F)^2`$ under the uniform product marginal. Indeed, condition on the last color pair, apply induction to the two slices, and apply the one-coordinate inequality to their respective $`L`$ values. Taking the square root of a slice's $`L`$ just averages its square root, which proves the induction step.

## Counting balanced assignments

For a coloring of $`J`$ record the vector of weights assigned to its $`k`$ colors. The first $`k-1`$ entries determine the last by the total weight. Each is a binary subset sum, so there are at most $`Y(J)^{k-1}`$ possible vectors. Denote their probabilities under a uniform coloring by $`b_z`$. The exchange assignment between the two coupled colorings is balanced exactly when the two recorded vectors agree. Applying the product inequality to the indicator of the fiber over $`z`$ bounds the joint probability of this fiber below by $`b_z^4`$. Therefore

~~~math
        \Pr(\text{balanced})\ge\sum_z b_z^4\ge Y(J)^{-3(k-1)}.
~~~

This proves (1), including for the empty set.

## Every carry and every prescribed subset of its empty sites

Take $`a_i=x^{i-1}`$ in $`\mathbb F_p`$ with $`p>3`$. Call a vector in $`\{-1,0,1\}^m`$ true if its weighted sum vanishes. Three true vectors summing coordinatewise to zero modulo three have a true carry $`c`$, their coordinatewise integer sum divided by three. Fix any true $`c`$ and any subset $`J`$ of its zero positions. Require each of the three ordered parents to equal $`c`$ off $`J`$.

On each site in $`J`$ their entries are all zero or a permutation of $`(-1,0,1)`$. This is a three-color exchange. The parents are all true precisely when the assignment on $`J`$ is balanced. Thus there are at least $`7^{|J|}Y(J)^{-6}`$ ordered parent triples. Exactly one triple is constant. An exponential deficit of factor $`e^{\delta m}`$ among the $`7^{|J|}`$ possibilities at a single carry, including the constant triple in the count, gives $`\ln Y\ge\delta m/6`$ for the full support size $`Y`$. For $`x\ne1`$ the established bound on the near-maximal frequency count is $`N/p\le e^{\pi\sqrt{m/2}}/Y`$, so the same deficit gives exponential decay. [Frequency count and the average multiplicity bound](which-ternary-carries-must-occur-at-a-near-maximal-frequency.md#near-maximal-frequencies-and-a-discrete-gaussian)

## Overlapping signed relations on any large set of positions

In a balanced assignment let row $`r_a`$ record $`+1`$ for weights arriving at color $`a`$ and $`-1`$ for weights leaving it. All rows are true. For every subset of colors, the sum of its rows also has digits in $`\{-1,0,1\}`$ and is true, because the two contributions of any internal edge cancel. If every directed pair of colors occurs, each pair of rows overlaps, and the rows have rank $`k-1`$ over $`\mathbb F_3`$. A linear dependence makes the two coefficients equal at the ends of every occurring edge, forcing all coefficients equal. Furthermore the sums over nonempty proper color subsets are distinct as signed vectors: equal cuts have indicators differing by a constant on this connected graph, hence identical for proper nonempty subsets.

For uniform unrestricted assignments of $`j=|J|`$ sites, the count of each particular directed pair is binomial with mean $`j/Q`$. By a union bound the fraction in which some directed pair occurs fewer than $`j/(2Q)`$ times is at most $`k(k-1)e^{-j/(8Q)}`$. Consequently, if every balanced assignment misses that threshold for some pair, (1) gives

~~~math
        \ln Y(J)\ge \frac{j/(8Q)-\ln(k(k-1))}{3(k-1)}.               \tag{4}
~~~

In particular, along a sequence with $`\ln Y=o(m)`$, every prescribed set of at least $`\delta m`$ sites, for fixed $`\delta>0`$, contains such a balanced assignment for each fixed $`k`$ at sufficiently large widths. The conclusion also holds for growing $`k`$ whenever $`k^3\ln Y+k^2\ln k=o(m)`$. Every pair of rows then overlaps on at least $`j/Q`$ sites with opposite signs. The count forces this structure for slowly growing powers. A uniform obstruction to the structure for all eligible multipliers would still be needed to prove the general positive rate.
