# How many primitive carry directions one ordinary word exhibits at its cuts

Let $x$ be an invertible multiplier in a prime field, $S_m$ the ordinary subset sums on $1,x,\ldots,x^{m-1}$ and $W$ a uniform binary word. The same statements apply to an algebraic unit $\alpha$ and its native sums. After its full endpoint $T$ is specified, read the bits of $W$. A bit is **forced** if every word compatible with the endpoint and the earlier readings agrees there. Denote their total number by $f(W)$. Then, exactly at every width,
```math
          \mathbb E 2^{f(W)}=|S_m|,\qquad
          \mathbb E[2^{f(W)}\mid T=t]=\frac1{\Pr(T=t)}.                 \qquad (1)
```

This holds for any reading order, including a rule that chooses the next unread position using the endpoint and the readings so far. At an algebraic source of degree $d\le m$, take the usual increasing order. For each unforced bit one can choose one alternative full word at the **same** ordinary endpoint as $W$. These same alternatives work simultaneously at every cut. If $r$ of the $d$ sites just before a cut are unforced, the actual carry differences there between $W$ and their respective alternative words generate a primitive rank-$`r`$ direct summand of $\mathbb Z[\alpha]$. Some $r$-by-$`r`$ minor is exactly $\pm1$, in the consecutive power basis at the cut.

Thus slow growth forces primitive independent *realized differences*, often at almost full degree, at almost every cut of one typical original word. The witnesses can be chosen once and kept through the whole trajectory. This complements a lower bound for the number of decompositions of a single endpoint at a specified cut. [Earlier one-cut count and affine-rank estimate](ordinary-sums-with-many-distinct-additive-decompositions-at-one-cut.md)

## The exact count on the ordinary endpoint fibers

Fix an endpoint $t$ and run down its tree of compatible partial readings. At a node with two available children choose either with probability one half, and at a node with one child choose it with certainty. This procedure stops at a full word $w$ in the fiber with probability $2^{-(m-f(w))}$. Its total probability is one. Since the ordinary input measure gives each $w$ probability $2^{-m}$, the sum of $2^{f(w)}2^{-m}$ over the fiber is one. Sum over fibers to get (1). In particular
```math
 \Pr\{f(W)\ge u\}\le |S_m|2^{-u},\qquad
 \Pr\{f(W)\ge u\mid T=t\}\le 2^{-u}/\Pr(T=t).
```

A union bound applies to any prescribed family of reading strategies, with its cardinality as extra factor. The underlying endpoint and word remain the same. For the increasing order, whether site $j$ is forced on $w$ depends only on the actual suffix from $j$ onward: the question is whether a signed move flipping $w_j$ and changing only later sites can preserve the endpoint.

For each unforced $j$ choose such an alternative $w^{(j)}$. Its difference from $w$ vanishes before $j$, is $\pm1$ at $j$, and points in the same prescribed direction $1-2w_i$ wherever it is nonzero. At a cut $k$ with $d\le k\le m$, form
```math
     v_{j,k}=\alpha^{-k}\sum_{i\lt k}(w^{(j)}_i-w_i)\alpha^i
              =-\sum_{i\ge k}(w^{(j)}_i-w_i)\alpha^{i-k}.
```

These are integral because $\alpha$ is a unit. The $d$ consecutive powers $\alpha^{-d},\ldots,\alpha^{-1}$ form an integral basis of the order. Take all unforced $j\in[k-d,k)$ and write the $v_{j,k}$ in that basis. At all coordinates before their respective pivot they are zero. On the pivot coordinates themselves the square restriction is triangular with diagonal entries $\pm1$. The indicated minor both proves independence and provides an integer left inverse to the inclusion of their span. This is a direct summand before and after every reduction of the coefficient lattice modulo an integer. The reduction to a *single* scalar prime-field multiplier need not preserve dimension. For a prime where the full labeled binary partition coincides with the native one the same words give the same modular prefix differences; their canonical short coefficient vectors have the displayed integral minor.

Each forced position belongs to at most $d$ preceding windows, so if $r_k(W)$ is the rank certified this way,
```math
              \sum_{k=d}^m(d-r_k(W))\le d f(W).                           \qquad (2)
```

For example put $s=m^{-1}\log|S_m|$. With failure probability at most $e^{-\lambda m}$, one has $f(W)\le(s+\lambda)m/\log2$. Except at most $(s+\lambda)m/(\gamma\log2)$ cuts, the exhibited rank is then at least $(1-\gamma)d$. If $s\to0$, then $d/m\le s/\log2$ by the first $d$ independent powers, and the fraction of exceptions tends to zero on choosing $\lambda$ and $\gamma$ tending to zero with $(s+\lambda)/\gamma\to0$. The same statement for a prescribed endpoint uses $-m^{-1}\log\Pr(T=t)$ in place of $s$.

## Simultaneous branching volume and independent local choices

Group the reading into successive packets of lengths $b_i$. Given the target and actual earlier packet settings, let $N_i(W)$ count the next packet settings which admit a completion to that target. Choosing uniformly among these settings gives the exact companion identity
```math
    \mathbb E\prod_i \frac{2^{b_i}}{N_i(W)}=|S_m|,qquad
    \mathbb E\left[\prod_i \frac{2^{b_i}}{N_i(W)}\ \middle|\ T=t\right]
                          =\frac1{\Pr(T=t)}.
```

In the natural degree-$`d`$ packets these $N_i$ settings all lead to different next carry values from the same incoming prefix. Simultaneously with the primitive-pivot estimate, the sum of their losses $b_i\log2-\log N_i$ is bounded by $\log |S_m|+\lambda m$ except on a set of probability $2e^{-\lambda m}$ for the two tests together.

There is genuine independence of choices across separated cuts if local endpoints are also kept fixed. Split the word into $B$ windows of width $n$, with $d\mid n$, and put $s_n=n^{-1}\log |S_n|$. A translated window has the same binary partition. In each window apply the two identities with its own ordinary endpoint. For $a>s_n$ a window fails one of the two bounds (forced count at most $an/\log2$ and sum of log branching losses at most $an$) with probability at most $2e^{-(a-s_n)n}$. Different windows use independent bits. In every passing window, for all but at most $2an/(\gamma d\log2)$ of its $n/d$ packet ends, that cut both certifies at least $(1-\gamma)d$ primitive directions and admits at least $2^{(1-\gamma)d}$ distinct next carry values from its actual preceding packet boundary. Here each forced position belongs to only one of the disjoint packets in this grid. At every passing window with $2a<\gamma\log2$ pick one such cut. Set the bits through its preceding packet boundary to the reference values, choose any of the admitted packet alternatives, and complete the window to its original local endpoint. In the full word these modifications are independent from one chosen window to the next. At the selected cuts their carry support therefore contains the Cartesian product of the local admitted values, inside one full ordinary endpoint fiber. This asserts a product of simultaneous local choices; unrestricted alternatives at different cuts need not be combinable.

## What the pivots mean for integer relations

The full difference columns for this one word have a unit triangular minor on all unforced positions, independent of the cut. Thus their integer span is a primitive direct summand of the full coefficient lattice. In particular every coefficient vector modulo those particular same-fiber moves has an integer representative supported on the forced sites: eliminate the unforced coordinates in their reading order. This procedure is an identity in the integer lattice; its intermediate coefficients can exceed the binary digit range.

One may choose each alternative by a support-minimal move compatible with the reference signs. Indeed any nonempty signed zero supported on changed sites either is minimal there or splits into disjoint nonempty signed zeros by removing a proper returning submask. Repeating gives a returning piece containing the pivot, and using just that piece still flips the requested bit. In a prescribed ordering the unforced positions are exactly the earliest vertices of these minimal oriented returning subsets of the sign pattern. A universal lower bound on $|S_m|$ would follow from showing a positive forced-bit density with suitable probability at an eligible mark. Equations (1) and (2) describe the necessary alternative-rich behavior if this fails.
