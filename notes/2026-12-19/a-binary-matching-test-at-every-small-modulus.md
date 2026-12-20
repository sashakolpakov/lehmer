# A binary matching test at every small modulus

Here is a finite combinatorial criterion for exponential growth. The test uses positions, signs and sums in one prime cycle. Independence can be checked by formal addition and cancellation of monomials. A single graph must pass the tests **at both ends of every edge and at every integer modulus in an interval**.

## The test

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and let $x\in\mathbb F_p^\times$ have order at least $n$. Set $B=\lfloor n/16\rfloor$ and use the sites

~~~math
       I=\{-2B,-2B+1,\ldots,2B+1\}\setminus\{0\},\qquad N=4B+1 .
~~~

Choose an even integer $Q\ge2048$ and put $m=\lfloor N/Q\rfloor$. Take any simple bipartite graph $G$ on two copies of all binary words on $I$ with the following properties.

For each edge use the difference of its words, left minus right, with the marked term $+1$ at zero adjoined. Call this the move of the edge. It must sum to zero on the powers of $x$, use at least one odd site and have no nonempty proper zero subsum in its given signs. Thus the right word has sum one more than the left. Its weight $k$, the number of sites in the move including zero, must satisfy

~~~math
                   k\ge\max(4096,Q^{1/5}).
~~~

At each vertex group its incident edges by weight. Within each group make the following checks separately at every integer modulus

~~~math
                     1\le q\le \lfloor kQ/2048\rfloor .
~~~

Put the marked term first. Sort the other sites by their least nonnegative residue modulo $q$, then by exponent. The pattern is the ordered list of residues and signs. If site $i$ in this order has exponent $e_i$ and sign $\sigma_i$, its entry in the row is $\sigma_i T^{\lfloor e_i/q\rfloor}$. Each row starts with one.

Require that every pattern present at this vertex and modulus contains at least

~~~math
 \boxed{\displaystyle
  M_{k,q}=\left\lceil
       \left(\frac{Q}{128(1+q/k)}\right)^{k-1}
                      \right\rceil }                                \tag{1}
~~~

disjoint systems of incident edges, **each** with linearly independent rows over $\mathbb Q(T)$ and of size

~~~math
        1+\max\{1,\lfloor q/(Q\lceil\log_2(2k)\rceil^2)\rfloor\}.
                                                                    \tag{2}
~~~

An edge can be used once at each end for a given modulus. It can be used again at other moduli. Independence means that some square minor has a nonzero coefficient in its Laurent polynomial expansion.

Finally choose a uniformly random $m$-element subset $S$ of $I$. Keep just those edges whose endpoints agree outside $S$. Write $P_G(S)$ for the maximum matching size in this restricted graph divided by $2^N$. All the local checks are made **before** restricting to $S$.

**Theorem.** The following two statements are equivalent.

1. There is a $\delta>0$ such that the first $n$ powers at every sufficiently large eligible prime and multiplier have at least $e^{\delta n}$ distinct binary sums.
2. There exists $Q_0$ such that for every sufficiently large $n$, every eligible prime and multiplier, every even $Q\ge Q_0$ and every graph satisfying the conditions above,

~~~math
                        \mathbb E_S P_G(S)<1/2.                       \tag{3}
~~~

If statement 1 fails, there are examples with $Q\to\infty$ and mean at least $0.9$. In (1) the base is always at least eight. At every $q\le k$ it is at least $Q/256$. At the largest $q$ the required dimension grows on the order of $k/\ln^2 k$.

## Why uniform growth gives small matchings

Suppose statement 1 holds. For any mask, group words according to their bits off the mask. Every retained edge lies within one such group. Within each group the matching fraction is at most the overlap of the sum distribution on the mask with its translate by one, by counting the words in each pair of consecutive fibers. Thus the same bound holds on the whole graph. The fraction itself is nondecreasing under adding sites, since this only adds edges.

For independent retention of the nonzero sites with common probability $t$, the expected overlap is $O_\delta(t)$. Here there are **no short tests** on the input. We justify this version of the [marked bit estimate](one-marked-bit-and-any-second-residue-class.md#from-mean-entropy-to-a-fixed-site). Consider the longer consecutive list $[-4B,4B+1]$ of length $l=8B+2$. Its log support is at least $\delta n/3$ since three blocks of this length suffice to cover the first $n$ sites and translation preserves counts. Thus it contains a dissociated set of size at least $c_\delta l$ by the same shattering bound used in [the sparse entropy estimate](one-marked-bit-and-any-second-residue-class.md#entropy-estimates-on-translated-intervals).

For clarity let $g(t)$ denote the mean entropy of the longer masked sum given the mask. Translate the dissociated set of size $b$ by all $2l-1$ possible shifts meeting the interval, truncating to it. As in (7) there, each site occurs $b$ times and the Fourier and Hölder bound gives

~~~math
                 lt\ln2-g(t)\le C l^2 t^2/b\ll_\delta l t^2 .
~~~

Here one may include empty truncations. The deficit is convex. For $t\le1/2$ its derivative is $O_\delta(lt)$ by the value at $2t$. This derivative sums the conditional entropies of the forced bits given mask and total. Each of the $4B+1$ central sites has the full test list about it after translation. Its normalized posterior variance is at least the expected test overlap, and at most twice its conditional entropy, as proved in the marked bit argument. This gives the claimed estimate, trivially also for $t>1/2$.

If $m=0$ the matching is empty. Otherwise choose $t=4/Q$. The independent mask has mean size at least $4m$, and variance at most its mean. By Chebyshev it has size at least $m$ with probability at least $1/2$. Given its size it is uniform. Monotonicity therefore gives $\mathbb E_S P_G(S)\ll_\delta 1/Q$ for every graph, proving (3).

## What a failure would force

If statement 1 fails, use the strict record inputs of the [primitive matching construction](many-independent-primitive-returns-in-the-same-residue-pattern.md#matching-before-deletions) with stride two and offset one. Its two rows are exactly $I$ with the marked term adjoined. We recall the needed facts.

* A unit $\beta$ of degree $d<n^{1/3}$ reducing to $x$ preserves all equality partitions on intervals of length at most $n$. All powers preserve its degree. Its log measure $H$ satisfies $H/R\to1$ with $R$ the ordinary log support divided by $n$, and $R\to0$ with $R\gg(\ln n)^{-3}$.
* With $w=2R$, retain the nonzero even sites at probability $\epsilon w$ and the odd ones at probability $K w$ for fixed $0<\epsilon<1<K$. Before the weight and pattern restrictions, the graph allowing all primitive moves through the marked term and at least one odd site gives expected matching fraction above $0.96$ for suitable $\epsilon,K$. Indeed, for each mask the unrestricted graph splits into identical copies of the masked problem by fixing the bits outside it.

Take the largest even $Q\le1/(4K w)$. In particular $Q\to\infty$, $QH\to1/(8K)$ and $N/Q\to\infty$. Each nonzero site is retained with probability at most $1/(4Q)$.

## Deleting all short moves at once

Put $L=\lceil d H^{-5/4}\rceil$, so $4L+1=o(n)$. Every gap $g$ between successive sites of a primitive move satisfies $gH\le d\ln k$. Indeed, shift the last site before the gap to zero and evaluate the sum of the lower part at $\beta$. This is a nonzero algebraic integer by primitivity and the unit property. At embeddings with modulus of $\beta$ at least one, its absolute value is at most $k$. At the others use the opposite upper part, giving at most $k|\sigma\beta|^g$. The nonzero integer norm is at most $k^d e^{-gH}$.

For $k<Q^{1/5}$ the span is therefore bounded by $kd\ln k/H<L$ for large $Q$. Such edges change only sites within distance $L$ of zero. The share of a matching using these edges is at most the matching fraction for this interval with all other bits fixed, averaged over those outside bits.

By the [degree-uniform fourth root estimate (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) and the preserved partitions, the log support per site on $[-2L,2L]$ is at least a constant times

~~~math
         H^{15/16}\ln(1/H)^{3/4}\gg H\ln(1/H),
~~~

with the ratio tending to infinity. Hence the largest dissociated size $b$ there satisfies $b/(LH)\to\infty$. Otherwise the shattering upper bound $b\ln(\mathrm e(4L+1)/b)$ would give only $O(LH\ln(1/H))$ on a subsequence.

Apply the derivative argument in the forward implication with the longer interval $[-2L,2L]$ and the test interval $[-L,L]$. The derivative of its deficit at retention $t$ is at most $C L^2 t/b$, so the overlap on the test interval is at most $C L t/b$. Dominate both retention probabilities by $t=K w=O(H)$. Thus the expected fraction lost on dropping all edges of weight below $Q^{1/5}$ is $o(1)$. Eventually this covers the fixed cutoff as well.

## The number lost at a single pattern

Write $j=q/Q$, which need not be an integer, and put $`\rho=\max\{1,\lfloor j/\lceil\log_2(2k)\rceil^2\rfloor\}`$. At one fixed vertex, distinct incident edges give distinct moves since one word is fixed. Within one pattern at $q=jQ$, greedily take disjoint systems of $\rho+1$ formally independent rows until the remainder has formal rank at most $\rho$.

If $\rho=1$ the remainder contains at most one move. Its rows would be proportional with first coordinate one and hence identical, fixing all exponents and signs. If $\rho\ge2$, for all sufficiently large $k$ we have

~~~math
    \tfrac12(\rho+1)\ln(\rho+1)
      \ll j/\ln k < j QH =\ln M(\beta^q),
~~~

where the strict inequality holds with the implied constant included. This is uniform since $QH$ stays bounded below. Formal rank at most $\rho$ implies the same evaluated rank at $\beta^q$ by vanishing of minors. Thus the [rank bound for any subfamily](counting-the-shapes-of-primitive-signed-returns.md#residues-and-rank) bounds the remainder by $C_0^\rho\rho!=\exp(o(k))$, uniformly in $j$. The fixed anchor and canonical ordering ensure each class counts just once.

If a pattern fails (1)–(2), its current size is therefore at most

~~~math
     (\rho+1)M_{k,q}+\exp(o(k))
                  \le \left(\frac{2}{128(1/Q+j/k)}\right)^{k-1}
~~~

for large enough $k$, since the base in (1) is at least eight. This applies to every subcollection encountered in the deletion procedure.

## Simultaneous deletion at both endpoints

At one fixed vertex and fixed $k,q$ there are at most $2^{k-1}\binom{q+k-2}{k-1}$ patterns by ordering the residues before assigning signs. Whenever any nonempty pattern fails at any vertex and any required modulus, delete all the incident edges in that pattern. Iterate until no such failure remains. A pattern once deleted at a vertex never reappears, even though deletions can make other patterns fail, including at the other ends of the removed edges.

For a single edge to appear on the independent mask, its $k-1$ changed bits must be retained. This has probability at most $(1/(4Q))^{k-1}$. Thus the expected matching fraction lost on deleting it is at most $2^{-N}(1/(4Q))^{k-1}$, even if it belongs to every maximum matching when present.

Write $b=(1+q/k)/Q$. Summing over the $2^{N+1}$ vertices, the total expected loss charged to each $k,q$ over the entire iteration is at most

~~~math
       2\cdot 2^{k-1}\binom{q+k-2}{k-1}
             \left(\frac{2}{128 b}\right)^{k-1}
             \left(\frac1{4Q}\right)^{k-1}
                 \le 2\left(\frac{\mathrm e}{64}\right)^{k-1}.
~~~

Indeed the binomial coefficient is at most $(2\mathrm e Q b)^{k-1}$. There are at most $kQ\le k^6$ moduli at each remaining weight since $k\ge Q^{1/5}$. Summing from this growing cutoff costs $o(1)$. The surviving graph passes all the checks simultaneously and its expected matching fraction for the independent mask is still above $0.95$ eventually.

Finally dominate the independent choices by a common retention probability $1/(4Q)$. This only increases the mean matching fraction. The resulting mask has size at most $m$ with probability $1-o(1)$ by the variance bound since $N/Q\to\infty$. By uniformity conditional on size and monotonicity, the uniform $m$-site experiment has mean at least $0.9$ eventually. This contradicts (3) and proves the equivalence.

## A structural consequence at each modulus

Fix a surviving edge, one modulus and its pattern. Keep all edges of the graph with that pattern. In the connected component of the given edge, every vertex has degree at least $M_{k,q}$ times (2). Moreover all left words have identical counts of ones in each residue class modulo $q$, and the same holds separately on the right. Each crossing changes this vector by a fixed signed count, with the opposite change on the return crossing. The sum in the prime cycle is likewise fixed on either side.

The open step is to prove (3) for the graphs that survive the simultaneous restrictions. The component structure at one modulus need not persist on intersecting different patterns.
