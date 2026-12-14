# Which scales of primitive return distances force a positive selection?

Let $v_0,\ldots,v_{n-1}$ be nonzero elements of an abelian group. A primitive signed return consists of distinct sites, each assigned a sign, whose signed values sum to zero and have no nonempty proper zero subsum with those signs. Let $r$ be the maximum fraction of sites one can keep with all binary subset sums distinct. Choose **one positive distance between two sites of each primitive return**, and let $D$ be the set of different distances so chosen. For instance one can use the diameter of every return, or its smallest gap between consecutive sites.

Fix an integer $K\ge1$. Let $J_K$ count the dyadic intervals $[2^u,2^{u+1})$, $u\ge0$, that contain more than $K$ different members of $D$. Then

```math
 r\ \ge\ \frac{1}{240M\log_2(M)\,3^{J_K}},\qquad M=\max(4,2K).       \tag{1}
```

The same fraction of any prescribed nonnegative total site weight can be kept. There is no restriction on the number of primitive returns, their arities, the number of occupied intervals or the number of selected distances inside each of the $J_K$ exceptional intervals. Every choice of the marked pair in every return gives the bound. On a prime-field power list the selected binary sums satisfy the nonempty weight cap at each residue, since each residue is reached at most once. [Original prime-list formulation](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

## Choosing the original positions

Remove the distances belonging to the $J_K$ exceptional intervals, obtaining $D_0$. Every interval $[t,2t]$ with $t\ge1$ meets at most two dyadic intervals and thus contains at most $2K$ members of $D_0$. In increasing order its members satisfy $d_{i+M}>2d_i$ whenever both indices exist. If this finite list is nonempty it can be extended by appending successive triples of its last term. The rotation theorem of Peres and Schlag gives a real $\theta$ satisfying

```math
 \|d\theta\|_{\mathbb R/\mathbb Z}\ge\delta,
 \qquad d\in D_0,\qquad \delta=\frac{1}{240M\log_2 M}.
```

Take any $\theta$ if $D_0$ is empty. When the points $i\theta$ for selected sites all lie in one half-open circular arc of length $\delta$, no difference of two selected indices belongs to $D_0$. Averaging over the starting point of the arc retains at least $\delta$ of the total site weight. [Peres and Schlag, Theorem 3.1](https://arxiv.org/pdf/0706.0223#page=4)

For each exceptional interval $[s,2s)$ color site $i$ by $\lfloor i/s\rfloor$ modulo three. For a positive distance in $[s,2s)$ the two block indices differ by one or two. Restrict the surviving sites to their heaviest joint color over the exceptional intervals. They keep at least $3^{-J_K}$ of the weight surviving the arc, and their differences avoid all of $D$. Any collision of two distinct subsets would, after removing their common terms, contain a primitive signed return. Its marked distance would occur, proving (1).

Once the distances are supplied, the mask can be constructed with integer arithmetic in the width $n$. For $D_0$ nonempty maximize $`\min_{d\in D_0}\|d\theta\|`$ over rational $\theta\in[0,1]$ with denominator at most $2(n-1)$. This finite search includes a global maximizer. The objective is piecewise linear, with nonconstant pieces of slopes $\pm d$ and integer intercepts. At an interior local maximum two pieces with different slopes meet, giving a denominator at most $2\max D_0$. The maximum is positive and both endpoints have value zero. Use the achieved rational separation as the arc length, checking arcs that start at one of the finitely many site phases, and take the heaviest joint color. Empty $D_0$ permits using all sites before coloring. Independently, a proposed set $D$ can be checked by enumerating the at most $3^n$ signed words and testing that every nonzero return contains a marked distance. This test is equivalent to hitting the primitive returns. At the double-logarithmic width the enumeration is polynomial in the bit length of the input prime.

## How many crowded scales a failure would require

Suppose a sequence of inputs has $r\to0$. For each fixed $0<\gamma<1$ use $K=\lceil r^{-\gamma}\rceil$. Rearranging (1) gives, for **every** choice of distances,

```math
 J_K\ge\frac{(1-\gamma)\ln(1/r)-O(\ln\ln(1/r))}{\ln3}.
```

In particular this many different dyadic intervals must each contain more than $r^{-\gamma}$ distinct primitive diameters. The same holds for the minimum gaps, which can only be smaller than $\ln2/\ln R$ whenever the power list lifts to a nontorsion unit with a conjugate of modulus $R>1$. Indeed if a signed return had all its adjacent gaps at least $\ln2/\ln R$, the largest power at that conjugate would exceed the finite geometric sum of all preceding magnitudes. The short-prime transfer identifies the signed equalities on the original list with the equalities at its marked unit. [Transfer of the original signed relations](decoding-a-binary-power-cube-from-its-real-relation-space.md)

Bounded $K$ and bounded $J_K$ for one choice on each list would give a uniform fraction. The existence of such choices for all marked inputs, or a uniform positive selection in the remaining case, is open.

## Allowing primitive returns that contain none of the chosen distances

Take any set $D$ of positive distances below $n$, with no requirement that it hit every return. Let $U_t(D)$ count the different $t$-site supports of primitive returns whose pair differences all avoid $D$. Count a support once even if several signings work, and count its fitting translates as different supports. One may further restrict $U_t(D)$ to inclusion-minimal signable supports. Every collision mask contains one, and every signing witnessing such a support is primitive. All conclusions below hold with this smaller count. Suppose a random mask avoids all distances in $D$ and each site has the same inclusion probability $b>0$. Then at every $0<u\le1$,

```math
 r\ge bu\left(1-\frac1n\sum_{t\ge2}U_t(D)u^{t-1}\right).       \tag{2}
```

For the dyadic construction above one may take $`b=1/(240M\log_2(M)\,3^{J_K})`$. Choose the starting point of the arc uniformly and each exceptional color uniformly and independently. A larger value of $b$ can also be used. For example, for a run of $j$ consecutive exceptional dyadic intervals starting at $s$, their union is the integer interval from $s$ through $2^j s-1$. Pick uniformly a translate of $s$ consecutive residues modulo $(2^j+1)s-1$. Within one copy the differences are less than $s$, and between successive copies they are at least $2^j s$. Each site survives with probability $s/((2^j+1)s-1)$. Intersecting independent choices over the runs gives the product of these densities in place of $3^{-J_K}$. When $D$ is empty the full mask gives $b=1$.

Independently keep each site of the $D$-avoiding mask with probability $u$. A particular uncovered support of size $t$ survives with probability at most $bu^t$, since survival in the initial mask requires even its first site to be present. Delete one site from each surviving primitive support. All remaining binary sums are distinct, and the expected size is at least $bnu-\sum_t bU_t(D)u^t$. This proves (2). For prescribed nonnegative site weights replace $n$ in the parenthesis by total weight, replace $U_t$ by the sum of the least site weights over those supports, and delete a least-weight site from each. The argument gives the same lower bound on the retained weight fraction.

In particular, if $U_t(D)/n\le A^{t-1}$ for all $t$ and some $A\ge1$, take $u=1/(3A)$. The geometric series in (2) is at most $1/2$, hence at least **$`b/(6A)`$ of the original positions** have distinct subset sums. Arbitrarily many primitive returns can therefore lie outside the chosen distance classes. A bound on their number by size suffices.

Conversely, when $r\lt b/2$ choose $u=2r/b$. Then for at least one $t\ge2$,

```math
             \frac{U_t(D)}{n}\ge\left(\frac b{6r}\right)^{t-1}.   \tag{3}
```

Otherwise the sum in (2) would be less than $1/2$. For a power list, dividing the support count by $n$ also gives a lower bound on the number of shapes up to translation. On the original prime list all these primitive returns lift to the same nontorsion marked unit. Its normalized primitive signed patterns of any fixed weight form a uniformly bounded set by the unit-equation theorem. Consequently if $r/b\to0$ the weights witnessed by (3) must tend to infinity, even after imposing the forbidden distances. [Bound on primitive patterns and the short-list transfer](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md)

All terms in (2) can be computed on the given prime input. Enumerate signed words, keep their zero sums and discard any signing that contains a smaller zero subsum with the same signs. For each remaining support, retain it once if its pair distances miss $D$. One can also construct a mask attaining (2) by exhaustive search on the original sites. At the double-logarithmic width both computations take polynomial time in the bit length of the prime.


## A finite test using all rotations

For a real $\theta$ let $M$ consist of the sites whose phases $i\theta$ modulo one lie in an arc. Let $N_t(M)$ be the number of inclusion-minimal signable supports of size $t$ inside $M$. For any $0\le u\le1$ independent thinning and deletion give

```math
              nr\ge u|M|-\sum_{t\ge2}N_t(M)u^t.                 \tag{4}
```

Thus an arc containing a positive fraction of the sites can certify a positive selection even with collisions of unbounded arity. For instance, if $N_t(M)\le |M| A^{t-1}$ for all $t$ and $A\ge1$, the certified selection has size at least $|M|/(6A)$. One can construct a selection attaining the bound in (4) without guessing the surviving sites. Process the independent keep-or-delete decisions one at a time, taking the choice with the larger conditional expected value of the number of sites retained minus the number of surviving supports. After the last decision delete one site from each surviving support.

At width $n\ge2$ all masks obtainable by any rotation and arc occur among $O(n^4)$ candidates. The cyclic order of the phases can change only when $(i-j)\theta$ is an integer for two distinct sites. The breakpoints in $[0,1]$ therefore have denominators at most $n-1$. Between two consecutive breakpoints the mediant of the endpoints has denominator at most $2(n-1)$ and gives the same cyclic order. Include the breakpoints themselves and use contiguous arcs of the distinct phases, moving all sites with a tied phase together. Each ordering gives at most $n(n-1)+2$ masks. For each mask the right side of (4) is a concave polynomial in $u$, so its maximum can be obtained from its derivative and endpoints. This finite test uses only the original positions and their signed equalities. No uniform lower bound for its maximum over all admissible inputs is known. [Exact program for the original signed returns and the minimal supports](count_original_disagreement_supports.py)
