# How forbidden distances change the multiplicity and Fourier transform of binary sums

Write $S_n(y)$ for the ordinary subset sums of $1,y,\ldots,y^{n-1}$ in a field. A set of positions is admissible for $D\subseteq\{1,2,\ldots\}$ if no two of its positions have distance in $D$. The [distance-cover criterion](which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md) asks whether every admissible word has a different endpoint. Two relaxations of that condition have different consequences.

## Even a subexponential average list forces an exact cover

Let $k=|D|<\infty$. Write $A$ for the number of admissible words at width $n$, $B$ for their number of distinct endpoints and $L$ for the maximum size of a fiber. Suppose there is an uncovered signed return whose support $T$ has $s$ elements and fits in $\ell$ consecutive positions. Both its positive and negative supports are admissible. For $n\ge\ell$,

$$
 \log_2 L\ \ge\ \frac{n-\ell+1}{(2k+1)s^2},\qquad
 \frac{B}{A}\ \le\ (1-2^{-(2k+1)s})^{(n-\ell+1)/((2k+1)^2s^2)}.
$$

Translate $T$ so its least position is zero. Take starts in $[0,n-\ell]$. Two supported words on different translates can occupy a common position or neighboring positions in the distance graph only if their starts differ by an element of $T-T+F$, where $F=\{0\}\cup D\cup(-D)$. Each chosen start therefore rules out at most $(2k+1)s^2$ starts including itself. At each selected start independently choose either side of the return, leaving all other sites empty. All the resulting words have the same endpoint since translation multiplies the common endpoint by a power of $y$. The supports of different translates are disjoint and the two alternatives differ. This proves the maximum-fiber bound.

For the second bound use starts for which the translates of $T+F$ are pairwise disjoint, discarding positions outside the interval only after selecting the starts. At most $(2k+1)^2s^2$ starts are ruled out by each choice. In each selected neighborhood prescribe the lexicographically later side of the return and leave the rest vacant. This configuration is admissible whatever admissible configuration has been fixed outside the neighborhood. Conditional on those outside bits, the uniform law on admissible words gives the prescribed configuration probability at least $2^{-(2k+1)s}$. Replacing it by the earlier side gives a smaller word with the same endpoint. A lexicographically first representative must avoid all prescribed configurations. Their neighborhoods are disjoint, so the same conditional probability bound holds after imposing avoidance on earlier neighborhoods. The proportion of first representatives is $B/A$, which proves the assertion.

Fix a nonzero $y$ in a field. Suppose that along unbounded widths there are distance sets $D_n$ of size at most $K$ for which $\ln(A/B)=o(n)$. Pass to a subsequence along which membership of each positive integer stabilizes. Its limit $D_*$ has at most $K$ elements. If a native return were uncovered by $D_*$, its finite pattern would be uncovered by $D_n$ eventually. The second inequality above would then give $\ln(A/B)\gg_{K,s}n$, a contradiction. Thus one set of at most $K$ distances covers all returns at $y$ at every width. The converse follows with $A/B=1$. This also applies to a fixed algebraic unit if the subexponential list condition holds on unbounded prime reductions at their natural widths, since native equalities persist after reduction. In particular, requiring a subexponential average list at bounded $K$ at density-one primes and all high-order marks implies a bounded native cover for all nontorsion units via the [splitting and order argument](which-distances-must-occur-within-one-sign-of-an-ordinary-binary-return.md#a-fixed-ten-distances-suffice-for-the-transfer-to-algebraic-units).

## An endpoint bound uniform over all forbidden distances

The next test allows many representatives of any one endpoint. Let $G$ be any graph on the $n$ sites of a list of elements in an abelian group, let $\Delta$ be its maximum degree and let $r$ be the largest number of sites on which all binary sums are distinct. Sample an independent set $I$ with probability proportional to $\lambda^{|I|}$, where $0<\lambda\le1$. Write $\nu$ for the law of its endpoint. Then

$$
 \|\nu\|_\infty\ \le\
 \left(1+\frac{\lambda}{(1+\lambda)^\Delta}\right)^{-r}.
$$

Indeed fix such a dissociated set $R$ of size $r$. Each independent configuration off $R$ can be completed to a given endpoint in at most one way, whose additional weight is at most one. Hence the mass of any endpoint is at most $Z(G-R)/Z(G)$, where $Z(H)$ is the sum of the weights of the independent sets in $H$. Adding a vertex $v$ to $H$ multiplies the partition sum by $1+\lambda Z(H-N(v))/Z(H)$. Reinserting each neighbor can multiply the partition sum by at most $1+\lambda$, which proves the claim by adding back the vertices of $R$.

For the distance graph $\Delta\le2k$. At $\lambda=1/(2k+1)$ this gives, even when $k$ varies with $n$,

$$
 \frac{r}{2e(2k+1)}\ \le\ -\ln\|\nu\|_\infty\ \le\ \frac{n}{2k+1}.
$$

Here $(1+\lambda)^{2k}\le e$, and $\ln(1+u)\ge u/2$ for $0\le u\le1$. The upper bound comes from the empty word, which has probability $1/Z(G)\ge(1+\lambda)^{-n}$. At $\lambda=1$, the fair law on all admissible words gives the unweighted maximum-to-total bound $L/A\le(1+2^{-2k})^{-r}$.

In particular a uniform positive exponential rate for ordinary binary support is equivalent to the existence of $c>0$ such that

$$
 -\ln\|\nu\|_\infty\ \ge\ c\,n/(2|D|+1)
$$

at that activity simultaneously for **every** finite distance set $D$. The implication from support uses $2^r\le |S_n|\le\sum_{j\le r}\binom nj$: lexicographically first representatives can only shatter dissociated sets, so the upper bound follows from Sauer–Shelah. For the converse one may take just one fixed distance set, since the ordinary support size is at least $1/\|\nu\|_\infty$. These are pointwise implications in the list, so they preserve all the exceptional-prime and order quantifiers of a finite-field support test. In particular the same question can be asked with any one prescribed nonempty fixed set such as $D=\{1\}$. Establishing the required uniform rate at high-order marks remains open.

## The single-frequency comparison

For the uniform law on all admissible words, an elementary one-sided estimate holds at every phase:

$$
 \left|\mathbb E\exp\left(i\sum_{j\in I}\theta_j\right)\right|
 \le\exp\left[-\frac{2^{-\Delta-2}}{1+\Delta^2}\sum_j(1-\cos\theta_j)\right].
$$

Greedily color the square of $G$ in at most $1+\Delta^2$ colors and take a class $B$ capturing at least that fraction of the sum. Its vertices have disjoint open neighborhoods and no edges between them. Conditional on the bits off $B$, each $b\in B$ with all neighbors vacant contributes an independent fair switch, and each other bit in $B$ is forced to zero. The modulus of the conditional transform is the product of $|\cos(\theta_b/2)|$ over the free switches. Given all bits outside the open neighborhood of $b$, the all-zero choice on that neighborhood has probability at least $2^{-\Delta}$, since there are at most $2^\Delta$ legal choices and each has the same weight. The same lower bound therefore holds conditional on the free indicators of all preceding switches. Iterating expectations gives an upper bound on the mean product by $\prod_{b\in B}[1-2^{-\Delta}(1-|\cos(\theta_b/2)|)]$. Since $1-|\cos(\theta/2)|\ge(1-\cos\theta)/4$, this proves the estimate.

Put $U=\sum_j(1-\cos\theta_j)$. At smaller activity $x=\lambda(\Delta+1)\le1/32$ there is a two-sided estimate,

$$
 \left|\ln\left|\mathbb E\exp\left(i\sum_{j\in I}\theta_j\right)\right|+\lambda U\right|
 \ \le\ \frac{e^2x}{1-ex}\,\lambda U\ \le\ \tfrac13\lambda U.
$$

In particular for an additive character of $C_p$, take $\theta_j=2\pi t y^j/p$. The quantity $U$ is exactly the eigenvalue at $t$ of the unnormalized symmetric generator Laplacian with one unit total jump rate at each position. The estimate holds at every individual frequency and remains valid when the set of forbidden distances depends on $p$ and on the multiplier. At activity $\lambda=1/[32(2k+1)]$ the transform therefore lies in modulus between $e^{-4\lambda U/3}$ and $e^{-2\lambda U/3}$. Taking its squared modulus and averaging over frequencies bounds the endpoint collision probability on both sides.

Here are details of the expansion. For a tuple $\mathbf v=(v_1,\ldots,v_m)$ of vertices, let $H(\mathbf v)$ join labels whose vertices coincide or are adjacent. Define $a(\mathbf v)$ as the sum of $(-1)^{|E'|}$ over the connected spanning subgraphs $E'$ of $H(\mathbf v)$, with coefficient one for $m=1$. The formal expansion at $z=0$ is

$$
 \ln Z_G(z)=\sum_{m\ge1}\frac1{m!}\sum_{\mathbf v}a(\mathbf v)\prod_{i=1}^m z_{v_i}.
$$

To see it, expand over all labeled graphs with each chosen edge carrying the negative indicator of incompatibility. For a given tuple the full edge product vanishes if any pair is incompatible, and equals one otherwise. Grouping each graph by its connected components exponentiates the series on the right and gives $Z_G$. Moreover $|a(\mathbf v)|$ is at most the number of spanning trees of $H(\mathbf v)$. With a fixed strict edge order, group connected subgraphs by the spanning tree selected by Kruskal's algorithm. For each tree the optional edges are precisely those heavier than all edges on their tree path. Summing signs over their subsets contributes zero or a single sign.

For each pinned first vertex and each labeled tree there are at most $(\Delta+1)^{m-1}$ compatible assignments of the remaining vertices. Cayley's formula gives $m^{m-2}$ labeled trees when $m\ge2$. This proves absolute convergence for $\max_j |z_j|\le\lambda$ in the range above and justifies the logarithm by exponentiation. Subtract the real part of the expansion at $z_j=\lambda e^{i\theta_j}$ from its value at $z_j=\lambda$. The first degree contributes exactly $\lambda U$. For degree $m\ge2$ use

$$
 1-\cos\left(\sum_i\theta_{v_i}\right)\le m\sum_i(1-\cos\theta_{v_i}),
$$

by the triangle inequality for the telescoping product of unit phases and Cauchy–Schwarz. Summing over the choice of pinned label gives another factor $m$. Thus the absolute degree-$m$ contribution is at most $\lambda U(m^m/m!)x^{m-1}$. Summing with $m^m/m!\le e^m$ gives the displayed relative error. This comparison supplies a uniform transfer of angular estimates between constrained binary words and the ordinary power Laplacian. The uniform arithmetic estimate on its small eigenvalues is still needed.
