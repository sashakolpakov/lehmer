# The size of a component in the primitive matching test

In the [binary matching test at every small modulus](a-binary-matching-test-at-every-small-modulus.md#the-test), suppose that uniform exponential growth fails. Then one can require much more than a large degree at each end of an edge. At every weight $k$ and every modulus $q\le k$, **each component containing an edge at a fixed pattern** must contain $\exp(c kQ)$ words on the same side at pairwise Hamming distance at least $c kQ$. These words even have the same counts of ones at all residues of every modulus through a constant times $\sqrt{k/\ln k}$.

We also give an upper bound on the matching fraction for any graph using the sizes of components after restricting to larger masks. This bound uses the matching at both endpoints. A single random nested sequence of masks can test all the sizes simultaneously.

## Graphs and the stronger local check

Use the [sites and moves of the test](a-binary-matching-test-at-every-small-modulus.md#the-test). Thus $n=\lceil\log_2 p\rceil$, the multiplier $x$ has order at least $n$, $B=\lfloor n/16\rfloor$, and

~~~math
       I=\{-2B,\ldots,2B+1\}\setminus\{0\},\qquad N=4B+1,
       \qquad Q\ge2048\text{ even},\qquad m=\lfloor N/Q\rfloor .
~~~

The graph $G$ has a left and a right copy of all binary words on $I$. The signed difference, left minus right, together with $+1$ at zero is a primitive zero sum on the powers of $x$, with at least one odd site. Write $k\ge\max(4096,Q^{1/5})$ for its weight and $K=k-1$ for the Hamming distance of the endpoints. Write $D(e)$ for the $K$ changed positions of an edge $e$. For $U\subseteq I$ keep all vertices and just the edges with $D(e)\subseteq U$ to obtain $G_U$. Put $P_G(U)=2^{-N}$ times its maximum matching size.

For each weight $k$ use the moduli $1\le q\le\lfloor kQ/2048\rfloor$. The pattern at $q$ is the ordered list of residues and signs from the test, keeping the marked site first. Fix **any nonempty subset** $\mathcal J$ of the allowed moduli. Group the weight-$`k`$ edges by the following data.

* Keep the full patterns at every $q\in\mathcal J$.
* Also keep the signed counts of the changed positions in every residue class modulo each $1\le j\le z_k$, where
  $z_k=\lfloor\sqrt{K/(8\ln(2K+1))}\rfloor$.
  The counts use the signs from left minus right.

Call these the joint data. Define

~~~math
        A_{\mathcal J}=\prod_{q\in\mathcal J}64(1+q/k),
          \qquad \alpha=1/(4Q).
~~~

At each vertex, consider any nonempty group of incident edges with fixed weight and joint data. Draw a fresh mask $W$ by independently retaining sites with probability $\alpha$. The additional check is

~~~math
 \boxed{\displaystyle
      \Pr\big(D(e)\subseteq W\text{ for at least one edge in the group}\big)
                     \ge A_{\mathcal J}^{-K}.}                       \tag{1}
~~~

The probability is a finite calculation on the group of incident edges. The same graph must satisfy all these checks.

**Theorem.** The equivalence of the original matching test still holds on adding (1) to its independence and multiplicity checks. In particular, failure of uniform growth supplies graphs satisfying all the checks with $Q\to\infty$ and mean matching fraction at least $0.9$ on a uniform $m$-element mask.

## Pruning by matching probability

Under failure use the [inputs and removal of short moves](a-binary-matching-test-at-every-small-modulus.md#what-a-failure-would-force) in the original proof. Here $N/Q\to\infty$. After the weight cutoff the mean maximum matching fraction is at least $0.96-o(1)$ for the mask of probability $\alpha$, since the independent site probabilities used there are bounded by $\alpha$. Fix a maximum matching separately for each such mask. Give each edge the weight

~~~math
                 w_e=\Pr(e\text{ belongs to the chosen matching}).
~~~

At either endpoint the total weight of any group of incident edges is at most the probability on the left of (1). Each individual weight is at most $\alpha^K$.

Repeatedly delete any nonempty group at a vertex with **total remaining weight** below $A_{\mathcal J}^{-K}$, retaining the original weights on the other edges. Each group can be deleted at most once. Deletion elsewhere may trigger a new failure, which is included in this procedure.

At one vertex and weight $k$ there are at most

~~~math
               2^K\binom{q+K-1}{K}
                  \le (4\mathrm e(1+q/k))^K
~~~

patterns for a single $q$. The extra counts through $z_k$ have at most $(2K+1)^{z_k(z_k+1)/2}\le e^{K/8}$ possibilities. Thus for specified $\mathcal J$ the total deleted weight charged at that vertex and weight is at most

~~~math
               e^{K/8}(\mathrm e/16)^{K|\mathcal J|}.
~~~

There are at most $kQ\le k^6$ allowed moduli. Summing over nonempty subsets and both sides of the graph, the normalized weight lost at weight $k$ is at most

~~~math
       2e^{K/8}\left((1+(\mathrm e/16)^K)^{k^6}-1\right).
~~~

This has an exponentially decreasing tail, so the total loss from $k\ge Q^{1/5}$ is $o(1)$. Restricting the chosen matchings to the remaining edges proves a mean matching fraction above $0.95$ eventually. In fact the probability that the restricted matching uses an incident edge of any specified surviving group is at least $A_{\mathcal J}^{-K}$. This proves (1).

The independence checks survive as well. Take $`\mathcal J=\{q\}`$ and any surviving group at a vertex. From its weight and $w_e\le\alpha^K$ it has at least

~~~math
                        \left(\frac{Q}{16(1+q/k)}\right)^K
~~~

edges. This exceeds the [upper bound on any deficient subfamily](a-binary-matching-test-at-every-small-modulus.md#the-number-lost-at-a-single-pattern), namely $(Q/(64(1+q/k)))^K$ for sufficiently large $k$ on these inputs. Thus even a group refined by the extra counts passes the required independence and multiplicity checks. The full pattern passes by using one such group.

Finally $|W|\le m$ with probability $1-o(1)$ since $N/Q\to\infty$. Conditional on size the mask is uniform. Its matching fraction is nondecreasing under adding positions, so the mean at size $m$ is eventually at least $0.9$. The forward implication under uniform growth holds for all graphs of the original test and hence for these graphs.

## Growth inside any one group of patterns

Fix $k,\mathcal J$ and the joint data. Keep only these edges, and start at any vertex incident to one of them. Write $A=A_{\mathcal J}$. For every integer

~~~math
                   1\le t\le \frac{Q}{128 A^{8/3}}                  \tag{2}
~~~

there are at least $2^{Kt}$ vertices reachable in exactly $t$ steps along these edges, allowing repetitions in the walk, whose words have pairwise Hamming distances **greater than** $Kt/4$. All those vertices are on one side. Consequently they have identical prime-cycle sums and identical counts of ones in every residue class at each of the recorded moduli. Indeed one crossing changes these values by the fixed signed differences and the reverse crossing undoes those changes.

In particular for one prescribed $q\le k$ the value $A$ is at most $128$, and we may take an even $t\gg Q$ for all sufficiently large $Q$. This proves the component assertion in the introduction, even on the starting side. More generally several full patterns can be imposed at once as long as (2) permits a positive integer. For example if every $q\in\mathcal J$ is at most $k$ and $|\mathcal J|\le(3/16)\log_{128} Q$, then $A^{8/3}\le Q^{1/2}$.

To prove the assertion, draw $t$ independent masks, each with retention $\alpha$. At each step, if any allowed incident edge has its changed positions covered by the new mask, follow one by a fixed rule. Stop on failure. At every reached vertex, including on the right side, the conditional success probability is at least $A^{-K}$ by (1). Therefore all $t$ steps succeed with probability at least $A^{-Kt}$.

Fix any target word $y$. If its distance from the starting word exceeds $5Kt/4$, no successful walk can finish within distance $Kt/4$ of $y$. Otherwise each intermediate word has distance at most $3Kt$ from $y$. For step $i$ let $Z_i$ count the positions where the current word differs from $y$ and the fresh mask retains the position. Use zero after a failure. Conditional on the past this is bounded in distribution by a binomial variable of parameters $3Kt,\alpha$.

If all steps succeed and the endpoint has distance at most $Kt/4$ from $y$, then

~~~math
                         \sum_{i=1}^t Z_i\ge3Kt/8 .
~~~

Indeed a step flipping $a$ positions toward $y$ increases distance by $K-2a$, and $a\le Z_i$. Iterating the conditional exponential moment bounds gives, for $\lambda>0$,

~~~math
         \mathbb E\exp\left(\lambda\sum_i Z_i\right)
                        \le \exp(3Kt^2\alpha(e^\lambda-1)).
~~~

Use $e^\lambda=Q/(2t)$ in Markov's inequality. The probability of success with endpoint in that ball is at most

~~~math
        (2\mathrm e\,t/Q)^{3Kt/8}
                  \le (2A)^{-Kt}
~~~

by (2). Take a maximal collection of successful endpoints at pairwise distance greater than $Kt/4$. Their closed balls of this radius cover every successful endpoint. Comparing with $A^{-Kt}$ proves the asserted cardinality.

There is also a bound for avoiding a prescribed set of sites. For $q\le k$, $`\mathcal J=\{q\}`$ and fixed $0<\eta<1$, any set of at most $c_\eta KQ$ sites can be given at a vertex after the joint data have been specified. At least half of the lower probability $128^{-K}$ in (1) is still available using only moves meeting that set in fewer than $\eta K$ places. Indeed the probability of retaining at least $\eta K$ of the prescribed sites is bounded by $(\mathrm e c_\eta/(4\eta))^{\eta K}$ by the same exponential moment estimate. Take $c_\eta$ small enough to bound this by $256^{-K}$.

## An upper bound from nested masks

The next estimate applies to **any** bipartite graph on the two copies of the words in which every edge changes at least $a\ge1$ bits. It needs no pattern conditions. Suppose $m\ge1$. For a uniform $\ell$-site mask $U$ with $4m\le\ell\le N$ and a uniform vertex $V$ independent of it, write $\mathcal C_U(V)$ for its component in $G_U$. For a uniform $m$-element mask $S$,

~~~math
 \boxed{\displaystyle
      \mathbb E P_G(S)\le
         \frac{8m}{a\ell}\mathbb E\ln|\mathcal C_U(V)| .}             \tag{3}
~~~

This also bounds the **mean total number of changed bits in a maximum matching divided by $2^N$**, by omitting the factor $1/a$ on the right. One may choose the maximum matching separately for every mask.

Fix $U$ and a component $C$ in $G_U$. Let $p_0=m/\ell$. Draw $t=\lfloor1/(2p_0)\rfloor$ independent uniform $m$-subsets of $U$. For each mask turn its chosen matching into an involution of the two copies of the words, interchanging matched endpoints and fixing unmatched vertices. These involutions preserve $C$ and its uniform distribution.

Starting uniformly on $C$, let $\mu_C$ be the mean Hamming distance moved in one step, including fixed points. Let $D_j$ be the distance of the word after $j$ steps from the starting word. At each step the expected number of flips toward the starting word, conditional on the past, is at most $p_0 D_j$ since each such site has probability $p_0$ of inclusion. Averaging and using stationarity gives

~~~math
        \mathbb E D_{j+1}\ge (1-2p_0)\mathbb E D_j+\mu_C,
        \qquad
        \mathbb E D_t\ge\frac{1-e^{-1/2}}{2p_0}\mu_C .                 \tag{4}
~~~

Here $1/4\le tp_0\le1/2$. Conditional on the starting vertex, arriving at any specified endpoint at distance $d$ requires all $d$ different sites to occur in the union of the masks. Its probability is at most $(tp_0)^d$. In fact assign each site to one of $t$ masks and take the union bound. The probability that one uniform mask includes $j$ specified sites is at most $p_0^j$, and the masks are independent.

Thus the entropy of the endpoint given the starting vertex is at least $(\ln2)\mathbb E D_t$. It is at most $\ln|C|$. Let $\theta_C$ be the probability that a uniform vertex of $C$ is matched under the random $m$-subset of $U$. We have proved

~~~math
             \ln|C|\ge\frac{\ell}{8m}\mu_C
                      \ge\frac{a\ell}{8m}\theta_C                   \tag{5}
~~~

since $(\ln2)(1-e^{-1/2})/2>1/8$. Averaging over the component of a uniform vertex and then over $U$ gives (3), since the smaller mask is unconditionally uniform and each matching edge contributes at both endpoints.

## A single chain of masks

Take a uniform random permutation of the $N$ sites. Write $U_\ell$ for the first $\ell$ sites as a set, and take the same independent uniform vertex $V$ for all lengths. If $\mathbb E P_G(S)\ge1-\epsilon$, then for $0<\eta<1$,

~~~math
 \boxed{\displaystyle
  \Pr\left(
      \ln|\mathcal C_{U_\ell}(V)|\ge
       \frac{(1-\eta)a\ell}{8m}
      \text{ for all }4m\le\ell\le N\right)
                          \ge 1-\frac{\epsilon}{\eta}.}              \tag{6}
~~~

To see this, expose the masks in decreasing order from $N$ through $m$. At level $\ell$ reveal the component of $V$ in $G_{U_\ell}$ as well, keeping the vertex itself hidden. Earlier components are determined by this one and the larger masks, since components can only split as sites are removed. Conditional on all the revealed data, $V$ is uniform within the current component and $U_m$ is a uniform $m$-subset of $U_\ell$, independently of that vertex. Hence the conditional probability of being unmatched at $U_m$ is exactly $1-\theta_C$ for the current component.

The probability that this conditional probability ever exceeds $\eta$ is at most $\epsilon/\eta$. Indeed sum over the disjoint events of a first exceedance, on each of which the probability of being unmatched is at least $\eta$. Use (5) at all the remaining outcomes to obtain (6).

Thus in a counterexample to the matching bound one must account for large components throughout the range of restrictions, as well as the separated sets inside each fixed group of patterns. These are necessary conditions. The upper bound (3) does not by itself exclude the graphs supplied by failure of uniform growth.
