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

## Filling the unused sites down to the collision entropy

Put $E=-\ln C$. There are absolute constants $A_0,A_1$ such that, for every $r$ with $A_0(1+E)\le r\le n/2$ and $n-r$ even,
~~~math
              -\ln D_{n-r}\le A_1(1+E)\ln(n/r).
~~~
At $r=n/3+O(1)$, along $E=o(n)$, there is the sharper bound
~~~math
                       D_{n-r}\gg \frac{C^2}{1+E}.
~~~
Here the bounded rounding is chosen so $n-r$ is even. For powers $a_i=x^{i-1}$ these estimates count balanced signed polynomials vanishing at that very $x$ at every prime. More specifically, the lower bounds count the success probability of a random partition of their signed nonzero coefficients into blocks of geometrically decreasing sizes, **each block separately vanishing at $x$**. The partition law is specified below. Thus for $E=o(n)$ one can prescribe even support sizes all the way up to $n-O(1+E)$ and retain a fraction $\exp(-o(n))$ of that exact composition. In fact the two-stage proof holds whenever $E\le c_0 n$ for some absolute $c_0>0$. Thus an upper bound $D_{2n/3}\le \exp(-\gamma n)$ on the equal-thirds composition would give $n^{-1}\ln Y\ge E/n\ge\min(c_0,\gamma/2)-o(1)$. The unrestricted positive exponent remains open.

The scale $1+E$ in the number of holes is necessary up to a constant factor for general lists. Take $d$ distinct coordinate vectors in $\mathbb Z^d$ and $n-d$ zeros. A signed return omits all $d$ coordinate vectors, while $C=2^{-d}$. This example concerns general lists; the bounds above also include geometric powers with distinct entries.

Fix a compact interval $J\subset(0,1/2)$. On any pool of $m\ge A_J(1+E)$ original sites and for any even $j$ with $j/m\in J$, the **conditional fraction of balanced returns** on exactly $j$ active sites is at least
~~~math
                          c_J\frac{C}{\sqrt{1+E}}.                      \tag{1}
~~~
To see this, write $b_y$ for the unweighted sum probabilities on that pool and retain only words with weight within $B\sqrt{m(1+E)}$ of $m/2$, for a sufficiently large absolute $B$. The binomial tail bound gives discarded mass at most $C/8$. If $b'_y$ denotes the retained masses, then $\sum_y(b_y^2-(b'_y)^2)\le2\sum_y(b_y-b'_y)\le C/4$. Since $\sum_y b_y^2\ge C$ on every pool, Cauchy–Schwarz after subdivision into the $O(\sqrt{m(1+E)})$ retained weights gives joint sum-and-weight collision probability at least $c C/\sqrt{m(1+E)}$. The fixed-distance spectral estimate above costs $O_J(e^{-c'_Jm})$, at most half this lower bound once $A_J$ is large enough. Finally divide by $2^{-j}\binom{j}{j/2}\asymp_J m^{-1/2}$, the exact probability of balance at that distance. This proves (1) with no factor depending on the pool width.

Choose a schedule $m_0=n>m_1>\cdots>m_L=r$ of integers congruent to $n$ modulo two. At stage $i$ select $m_{i-1}-m_i$ unused sites uniformly and assign exactly half of them each sign, uniformly. Conditional on the past, the pool is fixed. If each active fraction $(m_{i-1}-m_i)/m_{i-1}$ lies in $J$, the probability of a balanced return at **every** stage is at least $(c_J C/\sqrt{1+E})^L$ by (1). Without conditioning on success, the union has exactly the prescribed three counts and its law is invariant under all permutations of the $n$ positions. It therefore has the uniform law defining $D_{n-r}$. Simultaneous success implies a return of this union.

For the first bound take $L=\lceil\ln(n/r)/\ln(3/2)\rceil$, and round $n(r/n)^{i/L}$ to the nearest integer of the required parity, using the exact endpoints. Since $r\le n/2$, the common unrounded ratio lies between $2/3$ and $\exp(-\ln(2)/(1+\ln(2)/\ln(3/2)))<0.78$. For sufficiently large $A_0$ the rounded active fractions all lie in $J=[1/6,3/8]$. This proves the asserted bound. For the equal-thirds estimate take $L=2$ and $m_1=\sqrt{nr}+O(1)$ with the correct parity. Both active fractions approach $1-1/\sqrt3\in(0,1/2)$, and the two applications of (1) give the stated quadratic comparison.

### Dense signed polynomials at a growing coset of multipliers

Let $p\to\infty$, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Suppose the fair binary collision entropy at $x$ satisfies $E=o(n)$. Choose any positive integer $t$ with $t(1+E)=o(n)$, allowing $t\to\infty$. Split $[0,n)$ into its $t$ residue classes, of sizes $m_j$. In each class prescribe the smallest $r_j\ge A_0(1+E)$ of the same parity as $m_j$. Form a signed polynomial $F(T)$ of degree below $n$ by assigning exactly $r_j$ zeros and exactly $(m_j-r_j)/2$ coefficients of each sign in every class, uniformly and independently across classes.

With probability at least
~~~math
        \exp\!\left[-O\!\left(t(1+E)
                     \ln\!\frac{n}{t(1+E)}\right)\right]
        =\exp(-o(n))
~~~
both of the following hold:
~~~math
      T^t-1\mid F(T)\quad\text{in }\mathbb Z[T],
      \qquad T^t-x^t\mid F(T)\quad\text{in }\mathbb F_p[T].
~~~
The total number of zero coefficients is $O(t(1+E))=o(n)$, and at least $2^{n-o(n)}$ distinct polynomials have these two divisors with the exact prescribed counts. The modular divisor places zeros at every point $x\omega$ with $\omega^t=1$ in the algebraic closure of $\mathbb F_p$. These are $t$ distinct points since $t<p$ for large $p$, and all belong to the original prime field whenever $t\mid p-1$.

Indeed, $m_j\sim n/t$ uniformly and each lane's binary collision entropy is at most $E$ by convolution. Apply the hole-filling estimate separately in each lane and multiply its probabilities to get the stated bound. Its success forces the signed sums on every lane to vanish at $x$. Writing $F(T)=\sum_{j=0}^{t-1}T^jF_j(T^t)$ gives $F_j(x^t)=0$ for all $j$, proving the modular divisibility. The prescribed balance gives $F_j(1)=0$ integrally. Finally the number of permitted sign assignments for any fixed hole pattern is at least $2^{n-\sum_jr_j}/\prod_j(m_j+1)$ by the central binomial bound. Both $\sum_j r_j$ and $t\ln(1+\lceil n/t\rceil)$ are $o(n)$, giving the count of distinct polynomials.

When $3\ln n\le t$ as well, all the polynomials counted by the separate lane returns have a common integral divisor of the form
~~~math
                         (T^t-1)P(T^t).
~~~
Here $P$ is fixed by the prime, multiplier, stride and choice of a collision factor, before the signs are sampled. It is the minimal polynomial of a nontorsion algebraic unit and satisfies, with $M=\lceil n/t\rceil$,
~~~math
 P(x^t)=0\pmod p,\qquad \deg P\le E/\ln2,\qquad
                  \ln M(P)\le (1+o(1))E/M .
~~~

Indeed, the first lane consists of all $M$ initial powers of $z=x^t$, and its fair binary collision entropy is at most $E=o(M)$. Thus it has a nontrivial signed collision. Trim the initial zero coefficients of that relation and normalize its leading sign to obtain a monic polynomial $A$ with constant coefficient $\pm1$. Fix an irreducible factor $P$ of $A$ vanishing at $z$ modulo $p$. For every signed difference $B$ of width $M$ with $B(z)=0$, a nonzero resultant would be divisible by $p$. Yet it has modulus at most $M^{3M/2}$ by the root product, since $\|B\|_1\le M$ and $M(P)\le M(A)\le\|A\|_2\le\sqrt M$. Its logarithm is at most $n/2+o(n)<\ln p$ for $t\ge3\ln n$. Hence every such $B$ is divisible by $P$ over $\mathbb Z$. Conversely, divisibility implies a modular collision, so the full binary partitions at $z$ and at a complex root of $P$ agree through width $M$.

The order of $z$ is at least $\lceil n/t\rceil=M$. If $P$ were cyclotomic, its root would have order at least $M$ too, since that order annihilates $z$ on reduction. Its first $M$ powers would be distinct roots of unity and have a dissociated subset of size at least $cM$ for an absolute $c>0$. Conditioning on the other bits would give collision entropy at least $cM\ln 2$, contradicting $E=o(M)$. For the degree bound, the first $\deg P$ native powers are linearly independent and hence dissociated. For the measure bound write $H=\ln M(P)$ and $v=\sqrt{1-e^{-2H}}$. The finite native largest-atom inequality gives $M(v\operatorname{arctanh}v-H)\le E$. Its factor in parentheses is positive and increasing for $H>0$ and equals $H+O(H^2)$ at zero. Thus $H\to0$ and $H\le(1+o(1))E/M$. Finally each balanced lane satisfies both $P\mid F_j$ and $T-1\mid F_j$ over $\mathbb Z$. These monic factors are coprime over $\mathbb Q$, so their product divides every $F_j$, proving the assertion after substitution. [Proportional dissociation for distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md) · [Native largest-atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
