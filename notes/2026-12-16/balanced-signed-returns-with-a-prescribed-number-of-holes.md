# Balanced signed returns with a prescribed number of holes

Take any list $a_1,\ldots,a_n$ in an abelian group. Let $Y$ count its distinct binary subset sums and let $C$ be the probability that two independent fair binary subsets have equal sums. For $k$ even, let $D_k$ be the fraction of words with exactly $k/2$ plus signs, $k/2$ minus signs and $n-k$ zero coefficients whose signed sum is zero. Write $s=\ln((n+1)/C)$, so $s\le\ln((n+1)Y)$.

There is an absolute constant $A$ such that, for $k=n-r\ge n/2$ even,

$$
r\ge A\sqrt{ns}
\quad\Longrightarrow\quad
D_{n-r}\ge \exp(-3ns/r).
$$

Along every sequence with $r/\sqrt{ns}\to\infty$ and $r\le n/2$ the exponent improves to $(1+o(1))ns/r$. In the opposite direction, throughout $1\le r\le n/2$ one has $D_{n-r}\ll n C^{r/(n-r)}$. The bounds apply to each prime and multiplier individually when $a_i=x^{i-1}$ and $n=\lceil\log_2 p\rceil$.

For example, take $r=\lfloor n/3\rfloor+O(1)$ with $n-r$ even. The three symbol counts are exactly equal if $3\mid n$. A signed return probability at most $e^{-\gamma n}$ on this one composition, for fixed $\gamma>0$, forces $Y\ge e^{c_\gamma n}$ with $c_\gamma\gg\min(\gamma,1)$ for all large $n$. If $s=o(n)$, the sharper lower bound is $D_{n-r}\ge e^{-(3+o(1))s}$. The argument also permits $r=o(n)$. At every prescribed $r\ge A\sqrt{ns}$ with $r=o(n)$, there are at least $2^n\exp((1-o(1))r\ln(n/r))$ returning balanced words, by the two binomial factors counting this composition. The uniform exponential upper bound on $D_{2n/3}$ at eligible multipliers remains open.

The negative correlation of two words at distance greater than $n/2$ makes the distance significant. Earlier comparisons use a positive spectral estimate below half distance or give returns at typical ternary weight with a varying error in the prescribed weight. Here the number of holes can be prescribed down to the displayed square-root scale. [Fixed-distance spectrum below half distance](../2026-12-12/a-fixed-distance-cube-bound-for-balanced-subset-sums-at-each-prime.md#the-graph-on-binary-words-at-fixed-distance) · [Unconditioned signed returns and moment constraints](../../research/lehmer-mahler-measure/when-almost-all-signed-words-return-to-zero.md)

## A collision estimate on a pool of sites

On any pool $I$ color each binary word by the ordered pair consisting of its sum and its Hamming weight. If its color probabilities are $b_z$, then

$$
\sum_z b_z^2\ge C/(n+1)=e^{-s}.
$$

Indeed, convolution with the independent complement can only decrease the squared two-norm. Splitting each sum color by at most $n+1$ weights costs at most the additional factor $n+1$ by Cauchy–Schwarz.

Generate $U$ uniformly on the pool and flip its bits independently with probability $q\in[1/2,1)$ to get $V$. The correlation is $1-2q$. For any color of mass $b$, the probability that both words have that color is at least $b^{1/(1-q)}$ by reverse hypercontractivity. To use positive correlation in its statement, complement the second word and reflect its color class, preserving its mass. Since $t=1/(1-q)\ge2$, Jensen with weights $b_z$ gives $\sum b_z^t\ge(\sum b_z^2)^{t-1}$. Consequently the probability of a common color on this pool is at least $e^{-(t-1)s}$. [Reverse Bonami–Beckner inequality, Mossel, O'Donnell, Regev, Steif and Sudakov, Corollary 3.3](https://cims.nyu.edu/~regev/papers/beckner.pdf#page=9)

On a pool of $m$ sites, instead flip exactly $j$ uniformly chosen bits. Whenever $j$ is even and $3m/16\le j\le5m/16$, the probability of a common color is at least $e^{-s}-O(e^{-cm})$ for an absolute $c>0$. The averaging operator on the binary cube has constant eigenvalue one and every other eigenvalue at least $-O(e^{-cm})$ on this compact distance range. Applying its quadratic form to each color indicator and summing gives the claim. [Krawtchouk eigenvalue bound for every even distance in a compact subinterval of $(0,1/2)$](../2026-12-12/a-fixed-distance-cube-bound-for-balanced-subset-sums-at-each-prime.md#the-graph-on-binary-words-at-fixed-distance)

## Completing the exact distance on a random reserve

Choose a uniformly random reserve of $m=\lfloor r/2\rfloor$ sites. On the other $n-m$ sites flip independently with probability $q=(k-m/4)/(n-m)$. The number $d$ of flips has mean $k-m/4$; its complementary count is binomial with mean $r-3m/4$. Here $q\ge1/2$ and $t=(n-m)/(r-3m/4)\le2n/r$. A binomial Bernstein bound gives

$$
\Pr\big(|d-(k-m/4)|>m/16\big)
\le 2\exp(-c_1m^2/r)
$$

with absolute $c_1>0$. If $r\ge A\sqrt{ns}$ with $A$ sufficiently large, this error is at most half the common-color probability $e^{-(t-1)s}$ on the first pool. A common color forces $d$ even, since the two weights are equal.

For each even $d$ in this band, flip exactly $k-d$ uniformly chosen bits in the reserve. This even distance lies in $[3m/16,5m/16]$. Independently of the first pool, the reserve has a common color with probability at least $e^{-s}/2$, using the same lower bound on $r$ and $r\le n/2$. Common colors in both pools give equal sums and equal weights globally. Conditionally on any reserve, the unconditional probability of this joint success, with $d$ in the band, is at least $e^{-ts}/4$.

For comparison with the prescribed full-word distribution, first fix any admissible $d$ and average over the random reserve. The two uniform flip sets in the pools then have union uniformly distributed among *all* $k$-subsets, by permutation invariance. The starting word is uniform and independent of the flip sets. Thus the probability of a global common color at this fixed $d$ equals $2^{-k}\binom{k}{k/2}D_k$: the signs on the flipped sites are fair, and conditioning them to balance gives exactly the prescribed composition. The binomial probabilities of $d$ are independent of the chosen reserve and sum to at most one over the admissible band. Hence $D_k\ge e^{-ts}/4\ge e^{-3ns/r}$.

If $r/\sqrt{ns}\to\infty$, take $m=\lfloor r(ns/r^2)^{1/4}\rfloor$ instead. Then $m=o(r)$, $m/s\to\infty$, and $(m^2/r)/(ns/r)\to\infty$. Both error estimates still apply, while $t=(1+o(1))n/r$. This proves the sharper exponent.

## The upper comparison

Flip each of the $n$ bits independently with probability $k/n$. The absolute correlation is $u=2k/n-1$. On a sum fiber of mass $b$ the two-function Bonami–Beckner inequality bounds the probability that both words sit there by $b^{2/(1+u)}$, again reflecting the second fiber. Summing over the sum probabilities and using concavity with weights $b$ gives an upper bound $C^{(1-u)/(1+u)}=C^{r/k}$. The signs of the differences have independent site probabilities $k/(2n),k/(2n),r/n$. Stirling's inequalities lower-bound by $c/n$ the probability of obtaining the three prescribed counts at their means, uniformly in $k,r$ here. Conditional on those counts the zero probability is $D_k$. Dividing proves the upper comparison. [Two-function cube hypercontractivity applied to sum fibers](../2026-12-12/what-the-disjointness-graph-controls-in-four-balanced-subset-sums.md#comparing-with-the-ordinary-cube-at-each-prime)
