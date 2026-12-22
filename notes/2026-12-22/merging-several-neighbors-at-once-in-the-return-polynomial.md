# Merging several neighbors at once in the return polynomial

Fix a nontorsion algebraic unit $\beta$ with $`0<H=\ln M(\beta)\le1/10`$ and any finite set $J$ of $n$ integer exponents. Choose either the signed binary alphabet $`\{-1,0,1\}`$ or the full integer alphabet. Put

~~~math
  W(u)=\sum_{\substack{c\ \text{on }J\\ \sum_i c_i\beta^i=0}}u^{|c|},
                 \qquad |c|=\sum_i|c_i|.
~~~

**Theorem.** Suppose there is no nonzero relation on this list of cost below the integer $K\ge2$ in the chosen alphabet. Then for absolute positive constants $`C,c_0`$,

~~~math
     \boxed{\displaystyle
          \ln W(u)\le C n u(C K u/H)^{K-1}
                   \qquad (0\lt u\le c_0 H/K).}                       \tag{1}
~~~

Thus the scale is linear in $K$ in the denominator. This strengthens the [two-sided contour bound](a-two-sided-contour-bound-for-integer-relations.md) under the stated exclusion. The older estimate also applies after restricting the counted vectors to avoid short subrelations when short relations elsewhere on the list are present.

The key is to remove the earliest available term in a Fourier polynomial. When several neighbors together can cancel a substantial part of its reading, we group them all with it, keeping the history as part of the new vertex. The other terms can be treated by a contour shift. The factorial from forgetting the order of the neighbors cancels the main extra cost of a large group.

## Shapes with a recorded history

Translate the exponents to have minimum zero and take $n>0$. We use [the common scalar product and its two sums](a-two-sided-contour-bound-for-integer-relations.md#a-common-scalar-product). We specify the changes to the shapes and weights.

A shape has a signed polynomial of degree at most $\max J$, with positive constant term, nonzero value at $\beta$, and cost $`s<K`$. Different histories of the same polynomial give **different** shapes. A leaf is an allowed single-site coefficient of magnitude $`1\le b<K`$, normalized positive. A nonleaf consists of a distinguished child called the center and an unordered set of $l\ge1$ other children. Their placements are mutually disjoint in occupied sites. Keep all relative positions and signs of the children, normalizing the least occupied exponent to zero and its coefficient positive. Only the overall translation and overall sign are removed. Costs add. All these lists are finite.

As in the cited construction let $U$ be the real vector of strictly contracting embeddings and $A$ the matrix for multiplication by $\beta$. For the metric with matrix $M^{-1}$ the vector $`w_{f,h}=A^h U(f(\beta))`$ has norm in $[e^{-H},e^H]$ at the at most two contributing indices $h$ of weights $`p_f(h)`$. These weights come from linear interpolation of the decreasing log norm at zero. A placement at $i$ has time $i-h$. For two placements with time difference $d\ge0$ from the first to the second, use the score

~~~math
                  R=|\langle w_{f,h},A^d w_{g,h'}\rangle|.
~~~

Reverse the order for a negative time difference. For every $1\le l\le K$ set

~~~math
                \eta_l=\frac{1}{100\sqrt{K l}} .
~~~

Let $`\psi_l`$ be zero through $`\eta_l/2`$, one from $`\eta_l`$ onwards and linear between them. Give leaves weight $\theta=1$. For a parent with children $`f_0,\ldots,f_l`$, where zero denotes the center, in their recorded relative positions, use

~~~math
     \theta_f=\left(\prod_{i=0}^l\theta_{f_i}\right)
         \mathbb E_{h_0,\ldots,h_l}
                  \prod_{i=1}^l\psi_l(R_{0i}).                      \tag{2}
~~~

The indices have independent laws $`p_{f_i}`$ and the same center index is used in every factor. Put $`N_s=\sum_{|f|=s}\theta_f`$ with $`|f|`$ the cost.

These are continuous weights for the fixed point proof in the cited construction. The norm and cyclicity conditions hold separately for every history since its value is nonzero. With weights $`\theta_f/(s^2(1+N_s))`$ their total is at most $`\sum_{s\ge1}s^{-2}`$. Thus [both operator sums (3)](a-two-sided-contour-bound-for-integer-relations.md#summing-in-both-directions) apply unchanged. In particular fixing one placement and one contributing index, and summing over shapes $g$ of cost $b$, all their relative locations and their indices $h'$ gives

~~~math
         \sum \theta_g p_g(h')\psi_l(R)
                  \le \frac{C K l}{H} b^2(1+N_b).                   \tag{3}
~~~

Indeed $`\psi_l(R)\le4R^2/\eta_l^2`$. Both time orders are included, even when the fixed placement is a neighbor of the center.

## Counting the histories

For $`1\le s<K`$ we have

~~~math
                     1+N_s\le 2(C K/H)^{s-1}.                      \tag{4}
~~~

To prove it, temporarily order the $l$ neighbors and divide by $l!$. All these orders are distinct because the occupied sites are disjoint. For fixed child costs $`b_0+\cdots+b_l=s`$ choose a largest child $`i_*`$ with a deterministic tie rule. Anchor that child at zero, leaving the global translation to be fixed later by the minimum site. On the star joining each other child to the center, orient the edges outwards from $`i_*`$. An edge has the same score in either orientation. Sum from the outside in, applying (3) to each child of this oriented tree, holding the index at its predecessor fixed. This uses the joint expectation in (2). The relative signs give at most $2^l$ options. Thus the contribution to $`N_s`$ is bounded by

~~~math
       \frac{2^l}{l!}(C K l/H)^l
            \prod_{i=0}^l(1+N_{b_i})\prod_{i\ne i_*}b_i^2 .
~~~

The prefactor is at most $(C' K/H)^l$. Sum over ordered positive compositions and allow a leaf term of weight one at each cost. Expanding this recurrence for $`1+N_s`$ gives ordered trees with internal arities $l+1\ge2$ and positive leaf costs adding to $s$. With $a$ leaves there are at most $2a-1$ vertices and $\sum l=a-1$. The number of shapes is bounded by an absolute constant to the power $s$, by the depth-first parenthesis encoding and the compositions of $s$ into leaf costs. Each leaf contributes at most two. The product of the factors $`b_i^2`$ over charged children is at most $e^{Cs}$, by distributing $`2\ln b_i`$ equally among the $`b_i`$ units of leaf cost below the child. On the path of any unit, the successive charged sizes at least double since a largest child is exempt. Hence the charge per unit is bounded. This proves (4) after changing the absolute constant.

Choose for each shape an index $`h_f`$ with $`p_f(h_f)\ge1/2`$ and use these indices throughout. A vertex is a placement supported on $J$ with $`\theta_f\ge4^{1-s}`$. Take just the normalized global sign. The chosen indices determine all times and scores. If $l$ disjoint neighbors have scores at least $`\eta_l`$ against a disjoint center, they can be merged into a vertex whenever their combined cost with the center is below $K$. The label cannot vanish by hypothesis. For any relative signs, (2) contributes at least $2^{-l-1}$ times the product of the child weights, and $2^{-l-1}\ge4^{-l}$.

With $`B=C_* K/H`$ for an absolute constant $`C_*`$ sufficiently large, we have the following bounds for the universe of all vertices.

* At most $B^{b-1}$ shapes have cost $b$ and meet the weight threshold. Thus there are at most $nB^{b-1}$ such vertices, with at most $K b B^{b-1}$ meeting the support of any given vertex.
* For any fixed vertex the sum of the squared scores against all cost-$`b`$ vertices is at most $(C/H)B^{b-1}$. Consequently at most $l B^b$ of them have score at least $`\eta_l`$ against it.

These follow from (4), the weight threshold and the two operator sums as in (3), before dividing by $`\eta_l^2`$ for the square sum. In this count the factor $2\cdot4^{b-1}b^2$ from the index and weights is absorbed by the constant and the exponential in $b-1$. We can choose $`C_*`$ to dominate the constants in both statements.

## The evolving polynomial

For a subset $V$ of this universe, allow any family with disjoint supports. **Only overlaps are conflicts.** With $`s_v`$ the cost, $`\xi_v`$ the label and $\chi$ a Haar character of $\mathbb Z[\beta]$, put

~~~math
   G_V(y)=\sum_{S\subseteq V\ {\rm disjoint}}
                       \prod_{v\in S}2u^{s_v}\cos y_v,\qquad
   e^{iy_v}=\chi(\xi_v),\qquad Z_V=\mathbb E_\chi G_V(y).
~~~

Thus $`Z_V`$ is the signed return count with these vertices and activities. It is monotone by Fourier expansion. Put $\rho=Bu$ and assume $\rho$ sufficiently small. The [complex shift bound (5)](a-two-sided-contour-bound-for-integer-relations.md#conflicts-and-the-shift) applies to every $V$. Indeed $K b B^{b-1}\le(2B)^b$. With $a=u/\sqrt\rho$ the neighbor sum in its deletion proof is bounded by $`\sum_{b\ge1}(2Ba)^b=O(\sqrt\rho)`$. In particular $`G_V`$ is positive for real angles, every Fourier coefficient is bounded in modulus by $`Z_V`$, and

~~~math
       |G_V(y+iTd)|\le G_V(y)
                   \exp\left(C T^2\sum_{v\in V}a^{s_v}d_v^2\right)
         \quad\text{if}\quad T\max_v|d_v|\le\tfrac12\ln(1/\rho).
                                                                         \tag{5}
~~~

Start with all leaf placements. At a step remove an earliest vertex $v$ of the current $V$, breaking ties deterministically. Adjoin all parents formed from $v$ as center and $l$ other current vertices, $1\le l\le K$, having disjoint supports, scores against $v$ at least $`\eta_l`$, and total cost below $K$. Include every relative sign. Call the updated set $V^+$. Every new vertex covers the support of $v$, so the new vertices are mutually incompatible. The history identifies the exact center vertex that had to be removed to create a parent. By induction on cost each vertex enters at most once. Leaves are never reintroduced. Since the universe is finite the process terminates, even if a new parent has an earlier time than all previous vertices.

Partition configurations containing $v$ according to whether there is such a group of neighbors at **any** total cost, retaining the cutoff $l\le K$. In the presence of a group choose one by a deterministic rule.

* For total cost below $K$, the entire signed configuration maps injectively to a returning configuration in $V^+$ by merging the chosen group with $v$. The parent history, its overall sign and the untouched vertices recover the original configuration. Its weight is unchanged. These images use a new vertex, so they are disjoint from the configurations omitting $v$.
* For total cost at least $K$, sum over all eligible signed groups including their center. For a fixed group the remaining vertices must avoid its support and give one prescribed reading. By Fourier positivity their total weight is at most $`Z_{V\setminus\{v\}}\le Z_{V^+}`$. Let $`E_v`$ be the sum of the weights of these large signed groups at this step.

Since a center is removed at most once, the cumulative second cost satisfies

~~~math
 \sum_v E_v
   \le \sum_{s\ge K}n B^{s-1}u^s
         \sum_{l=1}^{\min(K,s-1)}
                    \binom{s-1}{l}\frac{2^{l+1}l^l}{l!}
                 \le C n u(C'\rho)^{K-1}.                         \tag{6}
~~~

For the first inequality choose the $l+1$ positive costs summing to $s$ in order with the center first. Use $`nB^{b_0-1}`$ choices for that center and $`lB^{b_i}`$ for each neighbor, then divide by $l!$ because all orders of a disjoint neighbor set were counted. The last sum is at most an absolute constant to the power $s$.

## The case with no group

At the same step suppose the signed configuration contains $v$ but no qualifying group. For $v=(f,i)$ use the functional

~~~math
    D(\xi)=\frac{\langle w_{f,h_f}, A^{-(i-h_f)}U(\xi)\rangle}
                       {\|w_{f,h_f}\|^2}.
~~~

The center gives $`D(\xi_v)=1`$ and $`|D(\xi_w)|\le e^{2H}R(v,w)`$ for every other current vertex because $v$ is earliest.

Call a vertex other than $v$ near when $`R(v,w)\ge\eta_K=1/(100K)`$. Specify the full signed set $S$ of near vertices used by the configuration. There are fewer than $K$ of them and their $`l`$th largest score is less than $`\eta_l`$, or else a qualifying group exists. In particular

~~~math
       \sum_{w\in S}|D(\xi_w)|
             \le e^{2H}\sum_{l=1}^K\frac1{100\sqrt{K l}}
             \le e^{2H}/50 < 1/4 .
~~~

Every label needed to cancel the given signs on $v$ and $S$ has absolute $D$-value at least $3/4$. The remaining family is drawn from the far vertices avoiding their supports. Denote this set of available vertices by $V'$. For $`d_w=D(\xi_w)`$ on $V'$ and $T=4K\ln(1/\rho)$ we have $`T|d_w|\le\tfrac12\ln(1/\rho)`$. By the square sum bound,

~~~math
       T^2\sum_{w\in V'}a^{s_w}d_w^2
         \ll T^2 a/H\ll K\sqrt\rho\ln^2(1/\rho).
~~~

For a prescribed target $\gamma$, shifting all angles by $+iTd$ or $-iTd$ multiplies its Fourier coefficient by $`\exp(T|D(\gamma)|)`$ with the appropriate sign. This follows by directly expanding the finite polynomial. Thus by (5) the necessary coefficient on $V'$ is bounded by

~~~math
       \exp\big(-3T/4+O(K\sqrt\rho\ln^2(1/\rho))\big) Z_{V'} .
~~~

The cost of summing over all possible $S$ with their weights, including their signs, is at most

~~~math
     \exp\left(2\sum_{w\ {\rm near}}u^{s_w}\right)
                   \le\exp\left(2K\sum_{b\ge1}\rho^b\right)
                   \le e^{C K\rho},
~~~

using the neighbor bound with $l=K$. Taking $\rho$ sufficiently small, this cost together with the preceding exponential is at most $\rho^K$. Since $V'\subseteq V^+$, the entire contribution with no group is at most $`2u^{s_v}\rho^K Z_{V^+}`$.

## Summing the charges

The three cases prove the step inequality

~~~math
              Z_V\le(1+E_v+2u^{s_v}\rho^K) Z_{V^+}.
~~~

In particular the added vertices need no multiplicity factor in the leading term. Each vertex can be removed only once, and the weight summed over the whole universe is at most $nu/(1-\rho)$. Multiplying the step inequalities up to the empty list, taking logarithms and using (6) proves (1) for the initial leaf polynomial.

This already proves the signed binary result. For integer coefficients the leaf polynomial omits sites of magnitude at least $K$. Set aside these sites first. For any assignment on them the required Fourier coefficient of the remaining leaf polynomial is bounded by its constant coefficient, and hence by the initial $`Z_V`$. The extra factor is at most $`(1+2\sum_{s\ge K}u^s)^n`$, costing $O(nu^K)$ in the logarithm. This proves (1) in full.
