# How many lane-sum directions a binary fiber needs to obstruct a short tail

Let $n=\lfloor\log_2p\rfloor$, $y\in\mathbb F_p^\times$, $1\le k<n$. Write $R_k$ for the least nonzero circle distance among signed sums on sites $k,\ldots,n-1$. Separate the original positions into residue classes modulo an integer $s\ge2$. The vectors whose ranks occur below are differences of lane sums between actual words at one fixed endpoint.

## Twelve lanes and the fair original word

For $k=s=12$ draw a uniform binary word on the full $n$ sites and let $Z$ be its ordinary sum. At each endpoint $z$ consider the vectors in $\mathbb F_p^{12}$ recording the 12 separate lane sums of words in that precise fiber, including their geometric shifts. Write $r_z$ for the dimension of their affine span over $\mathbb F_p$. If $R_{12}>p^{1-\epsilon}\ge1$, then for $0\le r\le11$,

$$
\Pr(r_Z\le r)\le 2^{12}p^\epsilon\,2^{r\lceil n/12\rceil-n}.            \tag{1}
$$

Indeed a binary collision on any one lane, once divided by its initial differing power, represents $\pm1$ on positive multiples of $12$ below $n$, contrary to the hypothesis. Thus specifying a lane sum specifies its binary subword. Projection onto $r_z$ suitably chosen coordinates is injective on an affine $r_z$-plane. Consequently the fiber contains at most $2^{r_z\lceil n/12\rceil}$ words. Meanwhile original tail endpoints have pairwise circle distances at least $R_{12}$, so their number is at most $p/R_{12}$. The twelve omitted bits increase the number of full endpoints by a factor at most $2^{12}$. Summing the fiber bound proves (1).

For example, $\Pr(r_Z\le9)\ge e^{-o(n)}$ forces $R_{12}\le p^{3/4+o(1)}$ or $R_{12}=1$. The resulting exponent $1/4$ is strictly above $\log_2\lambda_{12}=0.2301424\ldots$ supplied by the [separated-word bound](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md). Equivalently a multiplier obstructing any exponent $\epsilon<1/4$ needs rank at least ten at all but an exponentially small fraction of fair words. The pointwise dimension may vary across endpoints.

## Other strides

Put $b=\lceil k/s\rceil$ and $L=\lfloor n/s\rfloor-b$. Suppose $L\ge1$. In each of the $s$ lanes independently choose a uniform binary word on $L$ sites with successive ones at distance at least $b$ within the lane. Interleave these words into the first $sL$ original sites. Each lane has $N=N_{L,b}\ge e^{Lt_b}$ choices, where $e^{-t_b}+e^{-bt_b}=1$. Let $r_z$ now refer to the affine dimension of the lane vectors in the fibers of this specific ensemble. If $R_k>1$, each lane map on these choices is injective: a collision at $y^s$ would yield a signed representation of one at $y^s$ on sites $b,\ldots,L+b-1$ by the same separated-word construction. Multiplication of these indices by $s$ puts all sites between $k$ and $n-1$.

The ordinary support of the interleaved words has at least $\Pr(r_Z\le r)N^{s-r}$ residues by projection within each fiber. The whole ensemble fits in $[0,n-k)$ because $sb\ge k$. Shifting it by $k$ and taking cyclic neighbors gives

$$
R_k\le \frac{p}{\Pr(r_Z\le r)N^{s-r}}                                  \tag{2}
$$

whenever the event has positive probability. The default alternative $R_k=1$ already supplies any subunit exponent. For fixed $s,k$, if ranks at most $r$ have probability $e^{-o(n)}$ this yields the power saving $(1-r/s)t_b/\log2-o(1)$ directly at the original multiplier.

If every collision splits into separate equalities on each residue class, all $r_z$ vanish. The resulting exponent is $t_{\lceil k/s\rceil}/\log2$, strictly better than $t_k/\log2$ whenever $k\ge2$ and $s\ge2$. More generally (2) allows a positive affine dimension and a nonexponentially small fraction of the fibers in the input probability law. [Criteria for splitting original prime collisions](which-prime-strides-split-an-ordinary-binary-collision-into-separate-returns.md)

At a native algebraic label $\alpha$, any $q=[\mathbb Q(\alpha):\mathbb Q(\alpha^s)]$ independent lanes over $\mathbb Q(\alpha^s)$ give at least $N^q$ joint ordinary values by fixing the other lanes, provided each lane is injective. This also holds when all native binary equalities transfer to the prime in both directions. The corresponding finite-field affine codimension is at least $q$ if the native coordinate equations reduce at the mark: express $1,\ldots,\alpha^{s-1}$ in a basis chosen from these powers over $\mathbb Q(\alpha^s)$, then reduce the resulting equations. Their identity block preserves row independence at primes avoiding the coordinate denominators. No low-rank hypothesis has been established for all high-order marks.
