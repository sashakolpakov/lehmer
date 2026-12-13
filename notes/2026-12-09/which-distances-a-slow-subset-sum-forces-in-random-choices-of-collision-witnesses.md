# Which distances a slow subset sum forces in random choices of collision witnesses

Let $Y=|S_n(y)|$ be the number of distinct binary subset sums of $1,y,\ldots,y^{n-1}$ in a prime field. Write $h=(\ln Y)/n$. For a nonzero signed return $W$, let $D(W)$ be the positive differences between positions of coefficients having the same nonzero sign. A primitive return has no nonempty proper vanishing subsum with its given signs. Suppose we have $K\ge1$ nonempty lists $E_1,\ldots,E_K$ of distances such that for every primitive return of width at most $n$, some $E_j\subseteq D(W)$. Moving a return inside the window preserves its list. One may take the inclusion-minimal lists among all $D(W)$, so several different signed words can share one list. At the original widths with order greater than $p^{1/3}$, all the $D(W)$ are nonempty for sufficiently large primes. Indeed a return on at most two positions would force a power $y^i=\pm1$ with $0<i<n$.

Independently choose a distance from each list according to any specified laws. Write $q_d$ for the probability of selecting $d$ at least once. If $q_d\le\rho<1$ for all $d$, then
$$
 h\ \ge\ c_\rho\,\frac{\ln(2K)}K
       \sqrt{\frac{\ln(2K)}{\ln\ln(4K)}}.                             \tag{1}
$$
The bound is uniform in the prime, width and range of distances. A conservative sufficient hypothesis is that each choice has point probabilities at most $1/2$ and the sum of the individual probabilities of choosing any specified distance is bounded by an absolute constant $B$. Then $1-q_d\ge e^{-2B}$ by independence. A single deterministic choice per list gives the earlier bound of order $\ln(2K)/K$. [Equal-sign distance covers](which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md)

There is an inverse with a stronger conclusion than many additive triples. Fix $A>0$. If $h\le A\ln(2K)/K$, then for $K$ sufficiently large depending on $A$, **every independent choice of the laws** has a set of at least $K^{\delta_A}$ original sites on which all positive pair distances are distinct and all satisfy
$$
                         q_d>1-K^{-\delta_A},\qquad
                 \delta_A=c/(1+A)^2                                    \tag{2}
$$
for a sufficiently small absolute $c>0$. The sites can be translated to have minimum zero. For laws that choose uniformly from lists of size at least two, each of these distinct distances has $\sum_{j:d\in E_j}1/|E_j|\ge(\delta_A/2)\ln K$. The prior energy bound concerned the sumset of one fixed cover. Here the conclusion constrains nearly certain distances even when the witnesses are chosen afresh. [Earlier additive-energy conclusions](how-much-additive-structure-a-nearly-minimal-distance-cover-must-have.md)

## Counting on a graph with a prescribed largest clique

A selection gives a set $D$ of at most $K$ distances. The graph $G$ joins pairs of original sites with distances in $D$. Its independent sets have different subset sums. Indeed the signed difference of two distinct colliding independent sets has both same-sign supports independent. A primitive subsum would have a same-sign pair from one entire permitted list, which the selection hits, giving a contradiction.

For any graph on $n$ vertices with maximum degree bounded by $\Delta\ge2$ and clique number $r$, the number $i(G)$ of independent sets satisfies
$$
 \frac{\ln i(G)}n\ge c\frac{\ln(2\Delta)}{\Delta}
            \sqrt{\frac{\ln(2\Delta)}{\ln(2+r)}} .                    \tag{3}
$$
We give the proof to keep track of the clique needed for (2). It uses the local distribution of a random independent set. Related results use Ramsey bounds on the independence number and on uniform independent sets inside neighborhoods. [Bansal, Gupta and Guruganesh](https://ir.cwi.nl/pub/27843/15m1051002.pdf) · [Davies, Jenssen, Perkins and Roberts](https://arxiv.org/abs/1606.01043)

Write $b=(\ln i(G))/n$ and $L=\Delta b/\ln\Delta$. First $L\ge c_0>0$ absolutely. Indeed, by including or omitting a vertex, counts on any $m$ sites are at least $a^m$ whenever $a^{-1}+a^{-\Delta-1}=1$. Induct on the number of sites, using one for a graph with no sites. This root has $\ln a\gg\ln(2\Delta)/\Delta$, for instance by substitution at $a=\exp[\ln(1+\Delta)/(2(1+\Delta))]$.

At fugacity $\lambda=\Delta^{-1/2}$ give each independent set probability proportional to $\lambda^{|I|}$ and write $Z_G(\lambda)$ for the normalizing constant. Its mean occupancy per vertex $\alpha$ satisfies $\alpha\le2b/\ln\Delta=2L/\Delta$. This follows by integrating $n^{-1}d\ln Z_G/d\ln\lambda$ from $\lambda$ to one. The derivative is the mean occupancy, which is nondecreasing because its derivative is a variance divided by $n$.

Choose a uniform vertex $v$ and reveal the configuration outside its closed neighborhood. Let $H$ be the subgraph induced by the neighbors still available given this revelation, $m=|H|$, $P=Z_H(\lambda)$ and $u$ the mean independent-set size in $H$ at this fugacity. The conditional probability of occupying $v$ is $\lambda/(P+\lambda)$ and the conditional expected number of occupied neighbors is $Pu/(P+\lambda)$. On averaging, the first is $\alpha$ and the second is at most $\Delta\alpha$. Some revelation has both quantities at most four times their upper bounds by Markov and the union bound. For it, since $P\ge1\ge\lambda$,
$$
 P\ge\sqrt\Delta/(16L),\qquad u\le16L .
$$
Choose $T=\max(1,\lceil32L\rceil)$. At least half the probability in $H$ is on independent sets of size at most $T$. Thus with $M=1+m\lambda$ we have $P\le2\sum_{i\le T}\binom mi\lambda^i\le2M^T$.

Independently keep each vertex of $H$ with probability $\lambda/\sqrt M$. For $s=2T+2$, the expected number of independent $s$-subsets retained is at most $P M^{-s/2}\le 2/M$, whereas the expected number of vertices is $(M-1)/\sqrt M$. Delete one vertex for each such subset. When $M\ge16$, some remaining graph has at least $\sqrt M/2$ vertices, clique number at most $r$ and independence number less than $s$. The elementary Ramsey bound $R(r+1,s)\le\binom{r+s-1}{s-1}\le(r+1)^{s-1}$ now gives $\ln M\ll T\ln(2+r)$. The same inequality holds when $M<16$. Hence
$$
 \ln\Delta\le2\ln(32L)+2T\ln M\ll L^2\ln(2+r),
$$
using the absolute lower bound on $L$. This proves (3). Any subset of sites of density at least $\eta$ also obeys $i(G[U])\le Y$, so (3) gives the same local clique conclusion there with $A$ replaced by $A/\eta$.

## Choosing distances and keeping all pair differences

For $0<\rho<1$ set $D_*=\{d:q_d>\rho\}$ and $B=1+\lceil\ln(4K)/\ln(1/\rho)\rceil$. Let $r_*$ be the largest number of sites with distinct positive pairwise differences all lying in $D_*$, counting a singleton when $D_*$ is empty. There exists a selection for which
$$
                         r(G)\le 4\big((2B+3)r_*\big)^3.               \tag{4}
$$

For any distinct distances $d_1,\ldots,d_t$ their probability of all being selected is at most $\prod_i q_{d_i}$. To see this, the indicator coordinates of one categorical draw are negatively associated. For increasing functions of disjoint coordinate sets, subtract their values at the all-zero configuration. The resulting two nonnegative functions cannot be positive together. Their covariance is nonpositive. Independent products preserve this property by conditional expectation and a second application to the disjoint sets of remaining coordinates. Taking the maximum of all indicator coordinates for one distance also preserves the property since the input sets for different distances are disjoint. Applying it repeatedly to the hit indicators gives the stated product bound. Also $\sum_d q_d\le K$.

It suffices to count site sets $0=x_1<x_2<\cdots<x_t<n$ having all positive pair differences distinct. These are Sidon sets in the difference sense. Think of pairs with $q_{x_j-x_i}\le\rho$ as light. If at least $B(t-1)$ light pairs do not meet the anchor zero, the probability of this set forming a clique is at most $\rho^{B(t-1)}\prod_{j=2}^t q_{x_j}$. Summing the product over all choices of the other sites costs at most $K^{t-1}/(t-1)!$. The expected number of such cliques over all $t\ge2$ is at most $\exp(K\rho^B)-1<1$. Choose a selection with none. Every Sidon clique on $t$ vertices, including one translated to start elsewhere, now has fewer than $(B+1)t$ light pairs. Its graph of light pairs has an independent set of size at least $t/(2B+3)$ by the average-degree bound, obtained by keeping vertices earlier than all their neighbors in a random ordering. Those remaining sites have all their distances in $D_*$ and retain the Sidon property.

Every clique on $w$ integer sites contains a Sidon subset of size $t\ge(w/4)^{1/3}$. For a maximal such subset, all other sites would either repeat an old difference upon addition or create equal new differences on opposite sides. These possibilities are contained among $a\pm(b-c)$ and $(a+b)/2$ with $a,b,c$ in the subset. Together with the subset itself these use at most $4t^3$ sites. This proves (4).

Apply (3) with $\Delta=2K$ to (4). For $D_*=\varnothing$ we obtain (1). Under the hypothesis of (2), (3) forces $r(G)\ge K^{c_1/(1+A)^2}$ for large $K$. In (4) take $\rho=1-K^{-\delta_A}$, whence $B\ll K^{\delta_A}\ln(4K)$. Taking $\delta_A$ sufficiently small relative to $c_1/(1+A)^2$ forces $r_*\ge K^{\delta_A}$ and proves (2). The bound on uniform-list loads follows from $-\ln(1-t)\le2t$ for $t\le1/2$.

## A lower bound when the proposed distances miss some returns

The lists in this version can be arbitrary. Take any $K$ independent categorical choices on positive distances with laws $\pi_j$, fix $0<a<1$, and put $\lambda=(2K)^{-a}$. For each primitive return $W$, count its actual positions in the $n$ sites and one of its two global signs. Define
$$
 R=\sum_{W\ {\rm primitive}} \lambda^{|\operatorname{supp}W|}
               \prod_{j=1}^K(1-\pi_j(D(W))).
$$
If $\max q_d\le\rho<1$, then
$$
 \ln Y+6R\ \ge\ c_{a,\rho}\,\frac{n\ln(2K)}K
                \sqrt{\frac{\ln(2K)}{\ln\ln(4K)}} .                   \tag{5}
$$
More generally (2) continues to hold if $(\ln Y+6R)/n\le A\ln(2K)/K$, with the constant in $\delta_A$ allowed to depend on $a$.

First the lower bound (3) still holds with $\ln Z_G(\Delta^{-a})$ in place of $\ln i(G)$ and an absolute constant depending on $a$. To see this, carry out the argument there with observation fugacity $\lambda'=\Delta^{-(1+a)/2}$, integrating the occupancy up to $\Delta^{-a}$. The integral length on the log scale is $(1-a)\ln\Delta/2$. One now gets $P\gg_a\Delta^{(1-a)/2}/L$ and $u\ll_a L$ with $L=\Delta\ln Z_G(\Delta^{-a})/(n\ln\Delta)$. For the preliminary $L\gg_a1$, the vertex recurrence at the terminal fugacity uses $b^{-1}+\Delta^{-a}b^{-\Delta-1}=1$. Substituting $\ln b=(1-a)\ln(1+\Delta)/(4(1+\Delta))$ gives a lower bound for the root for all sufficiently large $\Delta$ depending on $a$. The remaining thinning and Ramsey argument is unchanged, with $M=1+m\lambda'$ and $T\ll_a L$.

Given a selection $D$, let $R_D$ be the sum of $\lambda^{|\operatorname{supp}W|}$ over actual primitive returns with $D\cap D(W)=\varnothing$. Then $\mathbb E R_D=R$. Weight each independent set $U$ by $\lambda^{|U|}$. For two such sets with the same endpoint, write their signed difference as a disjoint union of conformally primitive returns by repeatedly removing a minimal vanishing subsum. Both sign supports of every piece are independent in $G$, so all the pieces are missed by $D$. For a fixed signed difference, the common sites of the two original sets can contribute at most $Z_G(\lambda^2)$ to the pair weight after removing the factor $\lambda^{|\operatorname{supp}W|}$. Summing products over all possible disjoint decompositions, then dropping disjointness, bounds the weighted collision count by $Z_G(\lambda^2)\exp(2R_D)$. There are two orientations for each primitive piece. By Cauchy–Schwarz over endpoints,
$$
 Y\ge\frac{Z_G(\lambda)^2}{Z_G(\lambda^2)e^{2R_D}}
     \ge Z_G(\lambda)e^{-2R_D}.
$$
The probability of a forbidden Sidon clique in the proof of (4) is at most $e^{1/4}-1$. The event $R_D>3R$ has probability at most $1/3$ by Markov, with $R_D=0$ almost surely if $R=0$. There is a selection satisfying (4) and $R_D\le3R$. This proves (5) and its inverse. The argument requires control of an explicitly weighted sum of missed returns and allows a partial list of collision witnesses. [Unrestricted fair bits and their primitive-return expansion](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md)

## Exact check on the original subset sums

At $p=1031$, $y=10$ has order $103$, and the natural width is ten. The 1024 binary words have 625 distinct endpoints and 571 unordered colliding pairs. The first collision width is seven. From every colliding pair form all equal-sign distances in its difference and keep the inclusion-minimal lists. The six lists are
$$
 \{2,4\},\quad \{1,7,8\},\quad \{1,2,5,7\},\quad
 \{1,3,4,6\},\quad \{1,2,3,5,9\},\quad \{1,2,3,5,6,8\}.
$$
The 2880 uniform selections give 266 different distance graphs. All 512 subsets of the nine distances obey the simultaneous hit-probability bound in the proof of (4), checked with rational probabilities. The largest individual hit probability is $3/4$. The resulting graphs have between 17 and 108 independent sets, every one mapping injectively to the original field, and clique numbers ranging from two through seven. These counts can be reproduced by grouping binary words by their endpoint and then enumerating the Cartesian product of the displayed lists.

For a partial-list check keep only the first three displayed lists and use $\lambda=1/2$. Grouping the same colliding pairs by their signed difference and top sign gives 28 distinct positioned relations, of which 26 are primitive. The 24 possible selections give 20 distance graphs and $R=5/512$ exactly. At every one of the 20 graphs we enumerated all its independent sets, computed their endpoint weights and checked the weighted collision bound before replacing the return count by an exponential.

The result restricts how few collision templates and how little shared distance information can account for slow growth. A uniform upper bound on the required number of templates for all high-order multipliers, or an argument ruling out the concentrated distances in (2), remains open.
