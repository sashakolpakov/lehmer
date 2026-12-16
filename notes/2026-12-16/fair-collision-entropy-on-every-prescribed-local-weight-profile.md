# Fair collision entropy on every prescribed local weight profile

Let $p$ be an odd prime, $x\in\mathbb F_p\setminus\{0,1\}$ and $n\ge1$. Write $C$ for the probability that two independent fair binary words on $1,x,\ldots,x^{n-1}$ have the same sum. Partition the positions into consecutive blocks of lengths $s_i\ge1$. In each block prescribe exactly $k_i$ ones, and draw two independent uniform words satisfying all the prescriptions. Let $B$ be their collision probability and put $H=\sum_i\min(k_i,s_i-k_i)$. Then

$$
 -\log B\ \ge\
 \frac{2(1-2^{-1/2})\tanh(1/2)}{3}\,
 \frac{H}{2n-1}\,(-\log C).                                      \tag{1}
$$

The estimate compares collision entropy at the same prime and width. It holds for arbitrarily many blocks, including singletons and blocks whose bits are all fixed. For $n=\lceil\log_2 p\rceil$, a profile with $H\ge\delta n$ retains a fixed fraction of the full collision entropy, uniformly in the order of $x$. Its endpoint support has at least $1/B$ elements and its largest endpoint probability is at most $\sqrt B$. The earlier profile estimate uses the largest dissociated sublist of the full word. [Local weights and dissociated sites](../2026-12-09/how-many-prime-subset-sums-survive-exact-local-hamming-weights.md)

## Pair orientations in one block

In a block of size $s$ and weight $k$, put $\delta=\min(k,s-k)/s$ and fix any set of disjoint pairs. Call a pair active if it contains exactly one selected site. For any $m$ designated pairs among them,

$$
 \Pr(\text{all designated pairs are inactive})
 \le (1-a(\delta))^m,\qquad
 a(\delta)=1-\big[1-2\delta(1-2^{-1/4})\big]^2.                  \tag{2}
$$

Complement the block if needed to assume $k\le s/2$. Choose a uniform $2k$-subset $T$, put a uniform perfect matching on it, and select one endpoint of each matched edge independently and fairly. Permutation symmetry makes the selected $k$-set uniform. Write $L$ for the number of sites of $T$ in the designated pairs. Given $T$ and the matching, a designated pair that itself is a matched edge makes the event in (2) impossible. Otherwise each touched designated pair gives an equation over $\mathbb F_2$ in one or two orientation bits. One touched endpoint gives a unary constraint, and two endpoints give a prescribed parity between distinct bits. At least $L/2$ bits occur. On a connected component of $v\ge2$ bits, the edge equations on a spanning tree have rank $v-1\ge v/2$. An isolated bit has a unary constraint. Thus consistency has probability at most $2^{-L/4}$.

The distribution of $L$ is that obtained by sampling $2m$ sites without replacement from a population of $s$ with $2k$ marked. Hence $\mathbb E\,2^{-L/4}$ is the normalized elementary symmetric mean of order $2m$ of $2k$ entries $2^{-1/4}$ and $s-2k$ entries $1$. Maclaurin's inequality bounds this by their arithmetic mean to the power $2m$, giving (2).

For prescribed $0\le f_j\le1$ on the fixed pairs, independently designate pair $j$ with probability $1-f_j$. Averaging (2) over these choices gives

$$
 \mathbb E\prod_{j\ {\rm active}} f_j
 \le \prod_j\big(1-a(\delta)(1-f_j)\big).                          \tag{3}
$$

## From pair orientations to the full word

Use $\lfloor s_i/2\rfloor$ disjoint adjacent pairs in each block. Conditional on all their occupancies and the remaining unpaired bits, the active orientations are independent fair choices. The difference direction of the pair starting at $j$ is $(x-1)x^j$. Convexity of the squared norm bounds $B$ by the mean collision probability of these conditional endpoint laws. Fourier inversion, (3) independently in each block, and the substitution $\xi\mapsto(x-1)\xi$ give

$$
 B\le \frac1p\sum_{\xi\in\mathbb F_p}
             \exp\!\left(-\sum_{j<n}w_j\sin^2(\pi \xi x^j/p)\right),
 \qquad
 w_j=a(\delta_i)\ \text{at pair starts in block }i,
$$

with $w_j=0$ elsewhere and $\delta_i=\min(k_i,s_i-k_i)/s_i$. Here and below any integer lift in the squared sine gives the same value.

Let $K(w)$ denote minus the logarithm of this average, and $K(J)=K(\mathbf1_J)$. Hölder's inequality gives joint concavity in $w$. For every mask $J\subset[0,n)$ the heat estimate on translated masks gives $K(J)\ge |J|K([0,n))/(2n-1)$. Indeed $K(J)$ is increasing and submodular by the two-copy cosine covariance inequality. The translates $J+h$ for $1-n\le h<n$, clipped to $[0,n)$, cover each position exactly $|J|$ times. Submodularity bounds their total heat cost below by $|J|K([0,n))$, while translation invariance and monotonicity bound each cost above by $K(J)$. The heat time for the kernel $1-\cos(2\pi u)=2\sin^2(\pi u)$ here is $1/2$. Applying concavity to $w=\int_0^1\mathbf1_{\{j:w_j\ge t\}}\,dt$ now gives

$$
 K(w)\ge\frac{\sum_jw_j}{2n-1}K([0,n)).
$$

[Heat estimate and covariance proof](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#heat-return-at-every-time-after-erasures) · [Ginibre's correlation inequalities](https://doi.org/10.1007/BF01646537)

To compare with the fair collision, let $\rho=e^{-1}$. For $0\le u\le1$, $e^{-u}\le1-(1-\rho)u$. Applying this with $u=\sin^2(\pi \xi x^j/p)$ bounds the full heat average by the probability that two uniform binary words of Boolean noise correlation $\rho$ have equal endpoints. On each site the second word keeps the first bit with probability $\rho$ and otherwise takes a fresh fair bit. If $\pi_y$ is the fair endpoint probability and $A_y$ its fiber, Bonami–Beckner gives

$$
 \sum_y\|T_{\sqrt\rho}\mathbf1_{A_y}\|_2^2
 \le\sum_y\pi_y^{2/(1+\rho)}
 \le C^{(1-\rho)/(1+\rho)}.
$$

The last step interpolates $\sum\pi_y=1$ and $\sum\pi_y^2=C$. Thus $K([0,n))\ge\tanh(1/2)(-\log C)$. [Hypercontractivity on the Boolean cube, Chapter 9](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=247) · [Fair collision under random thinning](../../research/lehmer-mahler-measure/independent-alphabets-on-disjoint-sites-of-one-binary-word.md#choosing-the-reserved-sites)

Finally $a$ is concave on $[0,1/2]$ with $a(0)=0$ and $a(1/2)=1-2^{-1/2}$. Every block with positive minority count has $s_i\ge2$ and $\lfloor s_i/2\rfloor\ge s_i/3$. Consequently $\sum_jw_j\ge 2(1-2^{-1/2})H/3$, proving (1). A uniform positive lower bound on the original full-word collision exponent is still required to deduce exponential decay for every eligible multiplier.
