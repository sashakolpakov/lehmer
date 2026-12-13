# How much weighted subset growth a bounded number of expanding places can capture

Consider the points
$$
                     v_i=(z_1^i,\ldots,z_s^i),\qquad i=0,1,\ldots ,
$$
where the $z_j$ are distinct, $|z_j|>1$, and a nonreal multiplier and its complex conjugate occur only once between them. Use one real coordinate for a real multiplier and two for a nonreal one. Write $d_j$ for these multiplicities, $D=\sum_j d_j$, $H=\sum_j d_j\ln |z_j|$, and $A=1+1/K$ for a fixed real $K>1$.

For a set $J$ of retained positions, give each subset $S\subseteq J$ weight $K^{-|S|}$ at the vector $\sum_{i\in S} v_i$, including the empty word. Fix an observation radius $R>0$. Let $b_{K,R}$ be the lower limit, as $n\to\infty$, of the largest fraction of the first $n$ positions for which **every** Euclidean ball of radius $R$ receives total weight at most one.

For fixed $D$ and $K$, as $H\to0$,
$$
                  b_{K,R}=(1+o(1))\frac{H}{\ln(1+1/K)} .                     \tag{1}
$$
The result permits coalescing multipliers, unequal rates and angles tending to rational multiples of $2\pi$ at arbitrary speeds. Width tends to infinity for each tuple first. The lower estimate is witnessed, up to a finite initial omission, by periodic choices of the original exponents.

For a nontorsion algebraic unit, a set passing this ball test in any selected embeddings also passes the exact endpoint test. In particular, along any sequence of units of log Mahler measure $H_{\rm tot}\to0$ for which a bounded number of expanding embeddings account for $(1-o(1))H_{\rm tot}$, the optimal exact weighted-mask density satisfies
$$
                 b_K(\alpha)\sim \frac{H_{\rm tot}}{\ln(1+1/K)} .             \tag{2}
$$
Here a complex pair contributes twice its log radius. The remaining degree, including the number of unit-circle conjugates, can grow arbitrarily. Equation (2) describes what a sequence of small-measure units would do in the subset-sum problem. It leaves open whether such a sequence exists. [Exact weighted-mask density](the-exact-density-of-masks-with-exponentially-bounded-ordinary-subset-fibers.md) · [Every-prime formulation](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

## The volume upper bound

At width $n$, in coordinate $j$ all endpoints have modulus at most $(|z_j|^n-1)/(|z_j|-1)$. Their box is covered by $O_{z,R}(\exp(nH))$ balls of radius $R$. Since total mass on a mask with $m$ sites is $A^m$, this bounds even the upper limiting density by $H/\ln A$. For exact coincidences at a fixed algebraic unit use the full Minkowski embedding: algebraic integers in its binary endpoint box number $O_\alpha((n+1)^{\deg\alpha}\exp(nH_{\rm tot}))$. This follows by covering the box with bounded cells and using lattice discreteness; unit-circle coordinates contribute only polynomial growth. It gives the corresponding upper bound for (2).

## Allocating sites to transverse curves

We give the finite construction underlying the lower bound. Take $D$ continuously differentiable arcs in $\mathbb R^D$. Their tangent vectors at the chosen centers are the independent columns of a matrix $V$, and a real linear functional is strictly positive on all center points. Fix positive coordinate rates $c_1\ge\cdots\ge c_D$ with $\sum c_i=1$. For any $\eta>0$, choose $1<K_1<\cdots<K_D<K$ and set
$$
                  s=m(\ln(1+1/K_1)+\eta),\qquad \epsilon_i=e^{-sc_i}.
$$
For every large integer $m$ one can pick $m+O_D(1)$ points from short intervals of these arcs such that **every** axis-parallel box of half-widths $\epsilon_i$ receives full weighted mass at most one from their subset sums. This assertion is uniform over box centers. The intervals and all constants used to prove it may depend on the arcs, rates, $K_j$ and $\eta$.

For a subset $I$ of columns let $f(I)$ be the maximum of $\sum_{j\in Q}c_j$ over $|I|$-row sets $Q$ for which $V_{Q,I}$ is nonsingular; put $f(\varnothing)=0$. Taking independent rows greedily from largest weight to smallest gives
$$
 f(I)=\sum_{j=1}^D(c_j-c_{j+1})\,\operatorname{rank}V_{\{1,\ldots,j\},I},
 \qquad c_{D+1}=0 .
$$
Each rank on the right has decreasing marginal increments as columns are added, by inclusion of linear spans. In the fixed column order put $w_l=f(\{1,\ldots,l\})-f(\{1,\ldots,l-1\})$. Thus $\sum_lw_l=1$, each $w_l\ge c_D$ by the full-rank last term, and $\sum_{l\in I}w_l\le f(I)$ by decreasing increments. On arc $l$ sample $m_l=\lfloor w_l m\rfloor$ independent points with parameter uniform on a sufficiently short interval about its center.

Fix $I$ of size $j$ and a vector of subset cardinalities $(t_l)_{l\in I}$. Put $t=\sum_l t_l$. We prove, with probability tending to one simultaneously for all these choices, that each box contains at most $K_j^t$ words with these cardinalities, using just the indicated lanes. For any fixed total-size cutoff $T$, with probability tending to one no two distinct words of size at most $T$ on the full list have endpoints within $2\epsilon_i$ in every coordinate. Indeed they differ at some site; condition on all the other points. One coordinate derivative on its arc is bounded away from zero, so the probability is $O(\max_i\epsilon_i)$. Only $O_T(m^{2T})$ pairs need testing. This also covers the empty word.

Choose a fixed integer $k$ so that $(k-1)\eta>\ln(1+1/K_1)$. Suppose a box contains $M>K_j^t$ words of the prescribed type, and the desired bounds already hold on the proper subsets of $I$. For $t$ sufficiently large this produces at least $(M/2)^k$ ordered $k$-tuples whose incidence vectors in **each** lane are affinely independent. At each stage the affine span of the earlier choices in one lane contains at most $2^k$ binary vectors, by injective projection on pivot coordinates. Fixing one such lane word leaves a translate of the same full box for the other lanes. For $j>1$ this excludes at most $j2^k K_{j-1}^t$ choices. For $j=1$ at most $2^k$ choices are excluded. Either bound is less than $M/2$ for large $t$. Small $t$ were covered by the pair estimate. This induction requires only bounds on the original full boxes.

For any fixed tuple with these independences, the probability that all its endpoints belong to a common box is
$$
                      O_k\!\left(e^{-s f(I)(k-1)}\right).                     \tag{3}
$$
Choose rows $Q$ attaining $f(I)$. Within each lane the $k-1$ differences of incidence vectors from the first word have $k-1$ pivot sites forming an invertible signed matrix $P_l$. Condition on every other site. Send the $j(k-1)$ remaining parameters to the $k-1$ endpoint differences in the $j$ coordinates $Q$. At the central parameters the derivative has determinant, up to sign,
$$
                         (\det V_{Q,I})^{k-1}\prod_{l\in I}\det P_l .
$$
Indeed first apply the pivot matrices on the parameters of the individual lanes, then for each difference apply $V_{Q,I}$. For fixed $k,D$ there are only finitely many signed pivot matrices and row choices. Shorten the sampling intervals so each such derivative throughout its parameter box differs from its central matrix by less than half that matrix's least singular value. Integration along a line segment shows the map is injective there with a uniform lower Lipschitz bound. By change of variables the probability is bounded by a constant times the volume of the allowed difference box, whose half-widths are $2\epsilon_i$, $i\in Q$, repeated $k-1$ times. This proves (3) including when side lengths differ exponentially.

There are at most $\prod_{l\in I}\binom{m_l}{t_l}^{k}$ tuples to count. Divide their expected number in a common box by $(K_j^t/2)^k$. Using $\binom{m_l}{t_l}/K_j^{t_l}\le(1+1/K_1)^{m_l}$ and $\sum_{l\in I}m_l\le m f(I)$ bounds the probability of a first failure by
$$
 O_k(1)\exp\{m f(I)[\ln(1+1/K_1)-(k-1)\eta]\}.
$$
It tends to zero exponentially; the number of types is polynomial in $m$. This proves the induction over $j$. Enlarge the fixed $T$ if needed so that $\sum_{t>T}\binom{t+D-1}{D-1}(K_D/K)^t<1-1/K$. In any box these large types contribute at most this tail. A box can contain at most one smaller word, of weight at most $1/K$ if nonempty. Shrink the intervals to keep the common functional uniformly positive. For large $m$ no box can then contain both zero and a nonempty word, so the empty word also satisfies the required bound. This completes the finite construction.

## Placing and repeating a block on the original powers

Take any sequence of tuples with $H\to0$. To establish the lower limit it suffices to extract a further subsequence from any subsequence. Pass to limits of each ratio $\ln|z_j|/H$. Discard places with zero limiting ratio: their total is $o(H)$ since $D$ is bounded. Use the sum on the remaining places as the time scale $h$, so $h/H\to1$. Relabel the remaining real coordinate dimensions as $D$ and their positive limiting rates as $c_i$, repeated for each nonreal pair.

Use real changes of coordinates separately on groups with equal limiting rates. The normalized powers on bounded rescaled time intervals then approximate $D$ arcs with independent tangents and with centers in a common open half-space, after passing to a subsequence. The finite set of sample points can be approximated with any prescribed accuracy by original positions $i$ with $0\le hi\le U$ for some fixed $U$. In those same coordinates, translating backwards $b$ sites on a rate group $C$ has operator norm at most
$$
 C_D(1+bh)^{D} \exp(-b\,\min_{j\in C}\ln|z_j|).
$$
The construction and proof, including when several conjugates coalesce, are given in the [limiting orbit lemma](limiting-curves-of-powers-with-coalescing-expanding-conjugates.md). The upper time $U$ can be fixed after the arcs and sampling intervals are chosen, independently of the number of sampled points.

Fix the arc parameters $K_1,\ldots,K_D,\eta$ as above and $0<\gamma<1$. Choose one successful finite sample with distinct points and large $m$. With $s$ as in the construction, take period $G=\lceil(1+\gamma)s/h\rceil$. Choose $m$ large enough that $(1+\gamma)s>U+1$. For that fixed sample, sufficiently far along the source subsequence, all its points are approximated by distinct positions in the first period. Require that the sum of the coordinatewise approximation errors over all sampled sites be less than $\epsilon_i/4$ in coordinate $i$.

Repeat the same choices every $G$ sites. In any period, divide the readings by the multiplication operator for the starting exponent and work in the normalized coordinates. The sampled vectors have bounded norm, independent of $m$. The contributions of all earlier periods to any coordinate $i$ have magnitude bounded by
$$
 C m\sum_{l\ge1}(1+lhG)^D
                   \exp(-lG\,\min_{j\in C(i)}\ln|z_j|)<\epsilon_i/4.
$$
Indeed for each fixed $\gamma$ the exponent for $l=1$ is at least $(1+\gamma/2)s c_i$ eventually on the subsequence. Increasing $m$ absorbs the polynomial factor and the geometric tail. All comparisons take $m$ fixed before the source index tends to infinity.

For an observation ball of fixed radius in the original coordinates, omit an initial segment of $b_0$ sites before starting the periodic mask. For each fixed tuple the normalized images of such a ball under backwards translation by $b_0+jG$ have coordinate half-widths below $\epsilon_i/4$ for every $j\ge0$, by the displayed operator estimate; the original change of coordinates can have a tuple-dependent norm. The finite omission does not affect limiting density. At the last available period, possible template endpoints of its choices now lie in one box of half-widths $\epsilon_i$, allowing for the earlier periods, approximation and observation errors. Their weighted mass is at most one. Conditional on each last-period choice, the earlier periods aim at a translate of the original observation ball. Induction over the number of periods proves the mass bound on the entire list. The bound persists when an incomplete final period is restricted to the available positions.

Thus the achievable density divided by $h$ has lower limit at least $1/[(1+\gamma)(\ln(1+1/K_1)+\eta)]$, by taking $m\to\infty$ after the source lower limit. Let $\gamma,\eta\downarrow0$ and $K_1\uparrow K$. This proves (1) and gives (2) by the earlier box upper bound. In particular, one complex expanding pair contributes its full $2\ln|z|$ even when its argument tends arbitrarily rapidly to zero. No rate of convergence uniform in unbounded $D$ follows from the finite-dimensional construction.

## Interpretation at a prime

For a fixed algebraic unit of measure below two, take $n=\lceil\log_2 p\rceil$. At each sufficiently large prime with a scalar reduction of this unit, binary endpoint partitions in width $n$ and all shorter prefixes agree exactly with the native ones. A nonzero signed difference has integral norm at most $n^{\deg\alpha}M(\alpha)^{n-1}<p$. Consequently if the prefix width tends to infinity, its optimal full weighted density tends to $b_K(\alpha)$ along these reductions. Omitting the empty subset in the test gives the same limiting density. The prime tends to infinity for a fixed unit before the source varies in (2). A positive density uniform across all sources, as required in the [finite-group problem](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md), remains open.
