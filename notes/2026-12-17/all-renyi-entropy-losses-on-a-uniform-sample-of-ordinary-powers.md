# The first terms of every Rényi entropy loss on a random block of powers

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. For a set $`B\subseteq\{0,\ldots,n-1\}`$, give the digits on $`B`$ independent fair binary values. Let $`H_t(B)`$ be the order-$`t`$ Rényi entropy in nats of their sum against the powers $`x^i`$. At $`t=0,1,\infty`$ use respectively the logarithm of the support size, Shannon entropy, and minus the logarithm of the maximum endpoint probability. Put $`D_t(B)=|B|\ln2-H_t(B)`$.

Fix an integer $`w\ge2`$ and $`0<\delta<1/2`$. Suppose no nonzero signed relation among the $`n`$ powers uses fewer than $`w`$ distinct sites, with all occupied coefficients in $`\{-1,1\}`$. Let $`N_w`$ count the $`w`$-site supports of such relations, identifying a signing and its negative. Choose $`B`$ uniformly among the $`q`$-subsets, where $`w\le q\le n^{1/2-\delta}`$. Write $`(v)_j=v(v-1)\cdots(v-j+1)`$. Uniformly over every eligible $`p,x,q`$ in this range and all $`0\le t\le\infty`$,

~~~math
 \mathbb E D_t(B)
   =c_{w,t}N_w\frac{(q)_w}{(n)_w}
       +O_{\delta,w}\big(n(q/n)^{w+1}\big),\qquad
 c_{w,t}=\frac{\ln(1+(2^t-2)/2^w)}{t-1}.                         \tag{1}
~~~

Use continuous limits $`c_{w,1}=2^{1-w}\ln2`$ and $`c_{w,\infty}=\ln2`$. Thus the expected base-two logarithm of the largest number of binary words at one endpoint is $`N_w(q)_w/(n)_w+O_{\delta,w}(n(q/n)^{w+1})`$. The coefficient uses the actual signed relations at the specified prime. The error is absolute and need not be small relative to the main term when $`N_w`$ is small.

The proof gives an expansion through any fixed order using the labeled binary partitions at the original mark. A fixed-source expansion for support size was previously obtained for independent thinning at one algebraic unit. Here sampling has fixed cardinality, and the estimates are uniform in the prime, the multiplier and the entropy order. [Fixed-source expansion](../2026-12-09/which-primitive-returns-meet-each-site-of-a-common-part-of-a-slow-power-list.md#every-fixed-order-of-the-thinned-free-energy)

## Coefficients through any fixed order

For a fixed integer $`K\ge2`$ and each site set $`A`$ define

~~~math
 c_t(A)=\sum_{V\subseteq A}(-1)^{|A|-|V|}D_t(V),\qquad
 Z_{K,t}(B)=\sum_{\substack{\varnothing\ne A\subseteq B\\ |A|\le K}}c_t(A).
~~~

Without any hypothesis on the shortest relation, uniformly for $`K\le q\le n^{1/2-\delta}`$,

~~~math
  \mathbb E\sup_{0\le t\le\infty}
       |D_t(B)-Z_{K,t}(B)|
         \ll_{\delta,K} n(q/n)^{K+1}.                                 \tag{2}
~~~

In particular the expansion of $`\mathbb E D_t(B)`$ is

~~~math
 \sum_{j=1}^K \frac{(q)_j}{(n)_j}
       \sum_{\substack{A\subseteq\{0,\ldots,n-1\}\\|A|=j}} c_t(A)
      +O_{\delta,K}\big(n(q/n)^{K+1}\big).                            \tag{3}
~~~

Only $`O_K(n)`$ sets in these sums have a nonzero coefficient. The estimates also apply when $`q<K`$ by exact finite inversion with no remainder.

## Removing the exceptional sites

Call a signed relation primitive if it has no nonempty proper zero subsum with the given signs. Every signed relation splits into primitive relations on disjoint supports by successively removing a minimal zero subsum.

Join two sites in a graph if they belong to a common primitive support of size at most $`K`$ anywhere in the original word. This graph has degree $`O_K(1)`$. Indeed, prescribe a site and its sign. After removing that site the remaining signed terms hit a prescribed nonzero target without a vanishing subsum. The uniform all-prime completion bound gives $`O_j(1)`$ possibilities for any fixed number $`j`$ of further terms. It applies since $`n=O(\ln p)`$ and the order is at least $`n`$. In particular the whole word contains $`O_j(n)`$ primitive supports of any fixed size $`j`$. [Completion bound, (1)](../../research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md)

We also need a uniform tail beyond fixed arity. Let $`b`$ be the maximum number of dissociated sites, meaning that their binary sums are all distinct. If $`R_j(B)`$ counts all signed returns of size $`j`$ on the sample, the weighted sampling inequality gives

~~~math
          \mathbb E R_j(B)\le
           \left(\frac{8e^3q^2}{bj}\right)^{j/2}.
~~~

The every-prime bound $`b\gg n(\ln\ln n/\ln n)^3`$ applies also at the ceiling width, by retaining the first $`\lfloor\log_2p\rfloor`$ sites. Thus $`8e^3q^2/b\le n^{-\delta}`$ for sufficiently large $`n`$ depending on $`\delta`$. Choose a fixed integer $`J>K`$ with $`\delta J/2>K+2`$. The expected number of returns with at least $`J`$ sites is $`O(n^{-\delta J/2})`$, by a geometric sum, and is $`O(n(q/n)^{K+1})`$ even for bounded $`q`$. For every intermediate $`K<j<J`$, the fixed-arity count gives an expected $`O_j(n(q/n)^j)`$ primitive supports, because any prescribed $`j`$ distinct sites survive with probability at most $`(q/n)^j`$. The expected total number of sampled primitive supports larger than $`K`$ is consequently $`O_{\delta,K}(n(q/n)^{K+1})`$. [Weighted return bound](../2026-12-15/finding-an-intact-binary-cube-in-a-short-list-of-power-positions.md#how-often-a-random-sample-is-already-dissociated) · [Every-prime dissociated-rank bound](../2026-12-11/one-sparse-random-set-retains-nearly-every-binary-digit-at-all-high-order-marks.md)

In the graph induced on $`B`$ delete the vertices of every connected component with more than $`K`$ vertices. Each deleted vertex belongs to some connected retained set of precisely $`K+1`$ sites. Bounded degree gives $`O_K(1)`$ such possibilities through each vertex, so the expected deletion cost is $`O_K(n(q/n)^{K+1})`$. Delete one site from each larger primitive support still contained in the sample. Deleting sites cannot create a new signed relation. The resulting mask $`B'`$ therefore has components of size at most $`K`$ and all of its primitive relations are internal to a component.

Every binary equality on $`B'`$ now preserves each component's endpoint, by decomposing its signed difference into primitive relations. Conversely componentwise equalities give an equality on $`B'`$. Independence of the digits makes the endpoint partition an exact product. Rényi entropy is additive on independent variables, so $`D_t`$ is additive on these components and on their restrictions.

For any $`|A|\le K`$ disconnected in the graph, the same argument gives $`c_t(A)=0`$. Indeed any primitive on a subset of $`A`$ is confined to a component, and the alternating sum of an additive function vanishes across two nonempty parts. Bounded degree thus leaves only $`O_K(1)`$ possible nonzero coefficients through a prescribed site. Since $`0\le D_t(V)\le |V|\ln2`$, their magnitudes are uniformly bounded in $`t`$. Removing one site therefore changes $`Z_{K,t}`$ by $`O_K(1)`$.

Removing one site changes $`D_t`$ by at most $`\ln2`$. Adding a fair digit replaces the previous endpoint law by the average of two translates, increasing its Rényi entropy by concavity of the power sum for $`0<t<1`$ and convexity for $`t>1`$, with the corresponding Shannon and endpoint cases by limits. The entropy increase is at most $`\ln2`$ because the sum is a deterministic image of the previous endpoint and one independent fair bit. On $`B'`$ finite Möbius inversion within each component gives $`Z_{K,t}(B')=D_t(B')`$. Both deletion estimates are simultaneous for all $`t`$. Taking the expected deletion count proves (2). Averaging $`Z_{K,t}(B)`$ using the exact inclusion probability of each $`A`$ gives (3).

## The first nonzero coefficient

Suppose every signed return uses at least $`w`$ sites. On a $`w`$-site support carrying a relation, every colliding pair of binary words differs on all $`w`$ sites and hence consists of complementary words. There is only one such unordered pair. If two full signings were distinct up to reversal, their difference divided by two would be a nonzero signed relation on a proper subset. Division by two is valid at an odd prime. Thus the partition has one fiber of size two and $`2^w-2`$ fibers of size one. Its entropy loss is exactly $`c_{w,t}`$ as given in (1). Every proper subset has zero loss, so this is its entire Möbius coefficient. At $`K=w`$, (2) even approximates the observed profile on the random mask by $`c_{w,t}`$ times the actual count of retained $`w`$-site supports, in expected supremum error. Equation (1) follows.

This estimates the fibers of a sampled word at growing sub-square-root widths. A bound on the full word at every eligible multiplier would require control at larger sampling densities.
