# A uniform saving for reciprocal relations without short subsum zeros

## An exponent strictly below one third

Keep the [hypotheses and notation for the unpaired count](the-third-power-saving-for-unpaired-reciprocal-relations.md#counting-relations-without-canceling-pairs). At an $n$-bit prime $p$ we have

~~~math
 B=\left(\sum_{j=0}^{n-1}\{0,x^j\}\right)\setminus\{0\},
 \quad N=|B|,\quad S=\ln(N+1),\quad
 T=nH+d\ln n\sim S=o(\ln p),\qquad d\ln n=o(S).
~~~

Here $x$ lifts to a nontorsion algebraic unit of degree $d\to\infty$ and log Mahler measure $H$. For $k\ge5$ and arbitrary signs $`\epsilon_i`$ count ordered tuples in $B^k$ satisfying

~~~math
         \sum_{i=1}^k\epsilon_i/y_i=0\bmod p,\qquad
         \sum_{i\in I}\epsilon_i/y_i\ne0\bmod p
                      \quad(1\le |I|\le4).
~~~

If $`(k-1)T+d\ln k<\ln p`$ and $\ln k=o(\ln S)$, the count is at most

~~~math
                        \boxed{N^{(1/3-c)k}}                           \tag{1}
~~~

for an absolute $c>0$ and all sufficiently late inputs. In particular $c$ does not deteriorate as $k$ grows. The same bound holds for exact relations in the number field with these exclusions there, without imposing the displayed comparison with $\ln p$.

This strengthens the [unit-coefficient test (8)](the-third-power-saving-for-unpaired-reciprocal-relations.md#a-test-using-only-distinct-entries-and-unit-coefficients). At a minimizing input at each dyadic length, it suffices to force **at least $N^{2h/3}$** of the distinct-entry, balanced relations on $2h$ terms for some fixed $h\ge3$, excluding only subsums of sizes at most four. Under uniform exponential growth the proof of that test gives the required count even excluding all proper subsums, by choosing $h$ large. Conversely (1) precludes it at retained dyadic minima of vanishing rate. The required lower bound remains open.

## Reduction to ordering a weighted graph

Use the [levels and sequential count](the-third-power-saving-for-unpaired-reciprocal-relations.md#one-index-at-a-time) for the algebraic integers $`z_i=\epsilon_i y_i`$ upstairs. The full relation lifts by clearing denominators, and any zero subsum upstairs would remain zero on reduction. Divide every level weight by $T$. Thus a level $E$ is a set of at least two indices with weight $w(E)=\ln\mathrm N\mathfrak p/T$ and multiplicities are retained. Put

~~~math
     a_i=\sum_{E\ni i}w(E)=\ln|\mathrm N z_i|/T\le1,\qquad
     W_l=\sum_{|E|=l}w(E).
~~~

For a permutation write $`F_i,L_i`$ for the normalized weights on which $i$ is first and last, respectively. The log cost of specifying a tuple in this order is bounded using

~~~math
          T\,\mathcal C,\qquad
          \mathcal C=\sum_i(F_i-L_i)_+,
~~~

with the [additional costs for the records](the-third-power-saving-for-unpaired-reciprocal-relations.md#the-cost-of-describing-the-levels) totaling $o(kT)$. It suffices to show that for every tuple **some** order costs at most $`(1/3-c_0)k`$ in normalized units, for an absolute $`c_0>0`$. We can then decrease the constant to obtain (1).

Suppose otherwise along a sequence, allowing either fixed or growing $k$. The least cost is at least $k/3-o(k)$. The [random order estimate](the-third-power-saving-for-unpaired-reciprocal-relations.md#averaging-the-order), keeping the slack in its last inequality, reads

~~~math
 \mathbb E\mathcal C\le\frac{k}{3}
    -\frac16\sum_i(1-a_i)
    -\sum_{l\ge4}\left(\frac l6-1+\frac2{l+1}\right)W_l
    +O(kd/T).
~~~

The coefficient in parentheses is at least $l/60$ for $l\ge4$. Hence

~~~math
                    \sum_i(1-a_i)+\sum_{l\ge4}lW_l=o(k).              \tag{2}
~~~

For distinct indices put

~~~math
      q_{ij}=2\sum_{E=\{i,j\}}w(E)
                  +\sum_{\substack{E\supseteq\{i,j\}\\ |E|=3}}w(E),
        \qquad q_{ii}=0 .
~~~

The symmetric matrix has row sums at most two. Also $`q_{ij}\le1+o(1)`$ uniformly by the [pair divisibility inequality (5)](the-third-power-saving-for-unpaired-reciprocal-relations.md#averaging-the-order). For **every** order, writing $j\prec i$ when $j$ occurs earlier,

~~~math
              \mathcal C=\sum_i\left(1-\sum_{j\prec i}q_{ij}\right)_+
                                     +o(k).                           \tag{3}
~~~

Indeed on a triple the signed contribution to $`F_i-L_i`$ is its weight times one minus the number of earlier members. On a pair subtract twice the weight if the other member is earlier. Equation (2) pays for ignoring larger levels and completing each constant term to one.

Call a vertex good if its deficit $`1-a_i`$ plus its incident weight on levels of size at least four is $o(1)$, using a common threshold tending to zero sufficiently slowly that only $o(k)$ vertices fail. Each good vertex has row sum $2-o(1)$.

## Small sets must have weight leaving them

For any set $I$ of at most four good vertices, $I\ne\varnothing$, we claim

~~~math
                   \sum_{\{i,j\}\subset I}q_{ij}
                             \le |I|-1+o(1).                         \tag{4}
~~~

The sum counts unordered pairs. Let $`b_I=\sum_{i\in I}1/z_i\ne0`$ in the number field. At any prime ideal the exponent of its denominator is at most the smaller of the two maximum valuations on $I$ and its complement. This follows by writing $`b_I`$ also as the negative of the complementary sum. That smaller maximum counts the levels meeting both sides. On the archimedean side put $`W_\sigma=n\max(1,|\sigma\alpha|)^n`$. Each good vertex satisfies

~~~math
         \sum_\sigma \ln(W_\sigma/|\sigma z_i|)
                       =(1-a_i)T=o(T)
~~~

with nonnegative summands. Thus $`\ln|\mathrm N b_I|\le -T+o(T)`$ by taking the largest reciprocal at each embedding and paying $d\ln4$. The denominator ideal has log norm at least $T-o(T)$. The total normalized crossing weight is therefore at least $1-o(1)$. The levels of size four or more crossing this cut have weight $o(1)$ by goodness. A crossing pair or triple contributes twice its weight to the $q$-cut. Subtract the cut from the sum of the row sums on $I$ and divide by two to get (4).

## The expected cost at one vertex

For a nonnegative row of weights $`b_j`$ summing to two with every $`b_j\le1`$, insert a distinguished vertex in a uniform ordering of itself and the neighbors. Its expected cost

~~~math
                    \mathbb E\left(1-\sum_{j\text{ earlier}} b_j\right)_+
~~~

is at most $1/3$. The row is a convex combination of indicator vectors of pairs by the extreme points of the capped simplex. Convexity gives the result, since a pair costs one just when the vertex is first among three. This estimate is uniform up to $o(1)$ for row sums $2-o(1)$ and caps $1+o(1)$. Truncate weights exceeding one and add the missing mass in new entries. The total change in weights is $o(1)$ and cost is Lipschitz in this total change. A single row always costs at most one.

We need the following stability statement for each fixed $`0<\eta<1/10`$. If the row sum tends to two, the maximum weight is at most $1-\eta$, and expected cost tends to $1/3$, then the mass outside the three largest weights tends to zero. Each of those three is at least $2\eta-o(1)$.

First consider an exact row with sum two and cap strictly below one. Equality in the convexity bound forces all pairs in the convex combination to intersect one another. Indeed if two were disjoint, there is positive probability that the first pair lies entirely before the vertex and the second entirely after it. Their sums lie on opposite sides of the kink at one, forcing strict inequality. A pairwise intersecting family of two-element sets either shares a vertex or is contained in a triangle. A common vertex would have weight one. Thus equality forces support of size at most three.

For stability suppose at least a fixed mass $\delta>0$ lies outside the three largest weights. Complete any deficit with tiny new entries. Put $\kappa=\min(\delta,\eta)/10$. Keep all weights at least $\kappa$ separately and group smaller ones greedily until each group reaches $\kappa$, allowing a smaller final group. Each new group has weight at most $2\kappa$, so any three entries of the new row have sum at most $2-\delta+6\kappa$. The resulting row has bounded length, a cap below one and a positive mass outside any three entries. Grouping cannot decrease expected cost. Conditional on the distinguished vertex's uniform priority, the before-indicators are independent Bernoulli variables with the same parameter. Replacing two by a single indicator with the combined weight increases the expectation of any convex function of the sum, by the chord inequality. Iterate this operation. Compactness of the bounded-length rows now contradicts the equality case. This proves stability.

## Ordering pairs consecutively

For any matching, treat its edges as blocks of two vertices and all other vertices as singleton blocks. Order blocks uniformly and choose the order inside each pair by an independent fair coin. An unmatched vertex has the row cost above with weights to each block added together.

First there cannot be a positive fraction of vertices on edges whose weights approach one. Otherwise, on a subsequence, choose a matching of good vertices covering a positive fraction with weights $1-o(1)$. Indeed at most two such edges meet any vertex, and discarding edges at the $o(k)$ bad vertices and then taking a maximal matching still suffices. For an unmatched good vertex the new row has cap $1+o(1)$ by (4) on the triple containing it and any matched pair. Thus its expected cost is at most $1/3+o(1)$. A matched vertex, if second in its pair, costs $o(1)$. If first, the total weight outside the block is $1+o(1)$, and on average half of it is earlier, so the conditional expected cost is $1/2+o(1)$. Its average cost is $1/4+o(1)$. This contradicts the assumed least cost via (3).

We now choose a small fixed $\eta>0$ so that at most $k/100$ vertices have a weight exceeding $1-\eta$ along the remaining sequence. This follows by the preceding argument and diagonal selection. Under the ordinary uniform ordering the good vertices have expected cost at most $1/3+o(1)$. Since the least total cost is $k/3-o(k)$, all but $o(k)$ vertices have expected cost $1/3+o(1)$, uniformly after choosing a sufficiently slow rate. Call vertices regular if they are good, have this last property and have all weights at most $1-\eta$. By stability, each regular vertex has exactly three neighbors of weight at least $\eta$, with total remaining weight $o(1)$, uniformly.

At least $9k/10$ vertices are regular at threshold $\eta$. Next choose $`0<\eta'<\eta`$ small enough that at most $\eta k/100$ vertices are not regular with threshold $\eta'$. This is possible by the same exclusion of weights tending to one, adding $o(k)$ bad vertices and vertices with a cost deficit. Each excluded vertex has at most $2/\eta$ incident edges of weight at least $\eta$. Thus at least $k/2$ vertices regular at threshold $\eta$ have their three neighbors regular at threshold $\eta'$. In what follows the center and its neighbors may use these different thresholds.

Take such a center $i$ with neighbors $`j_1,j_2,j_3`$. At most one of the three edges among the neighbors has weight at least $\eta'$. Indeed two such edges share a neighbor $j$ which would then have all but $o(1)$ of its row inside these four vertices. The total internal weight would be at least

~~~math
                    4-q_{ij}-o(1)\ge3+\eta-o(1),
~~~

contradicting (4). Thus we can choose a neighbor $j$ whose weights to the other two are $o(1)$ by stability at threshold $\eta'$. In particular

~~~math
               \max_{v\ne i,j}\min(q_{iv},q_{jv})=o(1).              \tag{5}
~~~

Outside the three neighbors this uses the small tail at $i$.

Choose one such edge at each available center and extract a matching of size $\gg k$, since all the chosen edges have weight at least $\eta$ and maximum degree at most $2/\eta$. Use the block order on this matching. For every unmatched good vertex the new cap is at most $1+o(1)$, by (5). For either endpoint of a matched edge of weight $a\ge\eta$, the other two large neighbors are in distinct blocks by (5) applied to any other matched edge. Write $b,c$ for the two weights. They are bounded below by $\eta'$, all three weights are at most $1-\eta'$, and $a+b+c=2-o(1)$.

If the endpoint is first inside its block, the average over the three blocks is

~~~math
             \frac13+\frac{(1-b)+(1-c)}6+o(1)
                           =\frac13+\frac a6+o(1).
~~~

Indeed both other blocks earlier give zero. If second inside its block, only the case with neither other block earlier contributes, giving $(1-a)/3+o(1)$. Its unconditional cost is therefore

~~~math
                         \frac13-\frac a{12}+o(1).
~~~

The small remaining row weight changes costs by $o(1)$. The matching covers a positive fraction, so (3) again contradicts the least cost assumption. This proves (1).

## A test with ordinary integer addition

There is a version with only a distinctness restriction. Select one minimizing input at each dyadic bit length. Define, for $`t\in\mathbb F_p^\times`$,

~~~math
        D_t=\{a\in\mathbb Z:p/3\lt a\lt p/2,\quad
                            ay=t\bmod p\text{ for some }y\in B\}.
~~~

Choose $t$ maximizing $`|D_t|`$, breaking ties arbitrarily, and put $`M=|D_t|`$. The mean size is $(1/6+o(1))N$ by averaging over $t$, so $N/7\le M\le N$ eventually.

**Uniform exponential growth is equivalent to the following inequality.** For some fixed integer $h\ge2$, at every sufficiently late dyadic length,

~~~math
 \boxed{\displaystyle
   \#\left\{(a_1,\ldots,a_{2h})\in D_t^{2h}:
     \begin{array}{l}
     a_i\text{ all distinct},
     \\ a_1+\cdots+a_h=a_{h+1}+\cdots+a_{2h}
     \end{array}\right\}\ \ge\ M^{2h/3}.}                            \tag{6}
~~~

This is equality of ordinary integers. An upper bound on the number of sums is another sufficient condition if it forces enough **disjoint** representations.

Under uniform growth take $h$ large enough that $M^h/p\to\infty$. Before imposing distinctness, Cauchy–Schwarz gives at least $M^{2h}/(hp)$ solutions since there are at most $hp$ possible sums. The [repeated-pair argument for (8)](the-third-power-saving-for-unpaired-reciprocal-relations.md#a-test-using-only-distinct-entries-and-unit-coefficients) applies verbatim using the exponential sum $`\sum_{a\in D_t} e^{2\pi\mathrm i a\theta}`$ and integration on $0\le\theta\le1$. The proportion with a repeated pair is at most $`O_h((hp/M^h)^{1/(h-1)})=o(1)`$. This gives (6).

Conversely use the retained minima under failure. For each fixed $t$, reducing a solution of (6) modulo $p$ and dividing by $t$ gives a signed reciprocal relation. Two distinct entries cannot cancel, even modulo $p$. No three can cancel either. The sum of three positive entries is strictly between $p$ and $3p/2$, and two positive entries minus a third lie strictly between zero and $p$. Negating handles the other signs.

Remove any four-term vanishing subsums successively. Each removed block costs at most $N^{1+o(1)}$ choices by the [four-entry estimate](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields). A nonempty remainder has at least five entries and satisfies (1). Thus for an absolute $c'>0$ the left side of (6) is at most $N^{(1/3-c')2h}$ for every fixed $h$ eventually, uniformly in $t$. For instance take $`c'<\min(c,1/12)`$ to absorb the bounded number of choices of blocks. This contradicts (6). One can equally allow **any** $t$ with $M\ge N/7$. The missing assertion is the lower bound (6) for one fixed $h$.

There is an additional consequence at these retained inputs. Every $`D_t`$ with $M\ge N/7$ contains a subset of size at least $N^{2/3+c''}$ for some absolute $c''>0$ in which **all** sums of at most

~~~math
               \left\lfloor \frac{\ln p}{2T}\right\rfloor
~~~

distinct terms are different modulo $p$, including across different numbers of terms. Indeed for $4\le k\le\lfloor\ln p/T\rfloor$ the same block deletion bounds all signed relations on $k$ distinct entries by $N^{(1/3-c')k}$ after decreasing $c'$. This range satisfies $`(k-1)T+d\ln k<\ln p`$ since $d\ln n=o(S)$, and $\ln k=o(\ln S)$ by the degree floor. There are at most $\exp(O(k\ln(2k)))=N^{o(k)}$ choices of signs and blocks. Keep each element independently with probability $N^{-1/3+c'/2}$. The expected number of retained relations is bounded by $`\sum_{k\ge4}N^{-kc'/2}=o(1)`$, while the retained size concentrates about its mean. Take $`0<c''<c'/2`$. Canceling common entries in a purported equality proves the claim.
