# How much weighted subset growth a bounded number of expanding places can capture

Consider the points
```math
                     v_i=(z_1^i,\ldots,z_s^i),\qquad i=0,1,\ldots ,
```
where the $z_j$ are distinct, $|z_j|>1$, and a nonreal multiplier and its complex conjugate occur only once between them. Use one real coordinate for a real multiplier and two for a nonreal one. Write $d_j$ for these multiplicities, $D=\sum_j d_j$, $H=\sum_j d_j\ln |z_j|$, and $A=1+1/K$ for a fixed real $K\ge1$.

For a set $J$ of retained positions, give each subset $S\subseteq J$ weight $K^{-|S|}$ at the vector $\sum_{i\in S} v_i$, including the empty word. Fix an observation radius $R>0$. Let $b_{K,R}$ be the limit, as $n\to\infty$, of the largest fraction of the first $n$ positions for which **every** Euclidean ball of radius $R$ receives total weight at most one.

For fixed $D$ and $K$, as $H\to0$,
```math
                  b_{K,R}=(1+o(1))\frac{H}{\ln(1+1/K)} .                     \tag{1}
```
At $K=1$ the selected positions have distinct subset sums, with every two sums more than $2R$ apart. The result permits coalescing multipliers, unequal rates and angles tending to rational multiples of $2\pi$ at arbitrary speeds. Width tends to infinity for each tuple first. The lower estimate is witnessed, up to a finite initial omission, by periodic choices of the original exponents.

For a nontorsion algebraic unit, a set passing this ball test in any selected embeddings also passes the exact endpoint test. In particular, along any sequence of units of log Mahler measure $H_{\rm tot}\to0$ for which a bounded number of expanding embeddings account for $(1-o(1))H_{\rm tot}$, the optimal exact weighted-mask density satisfies
```math
                 b_K(\alpha)\sim \frac{H_{\rm tot}}{\ln(1+1/K)} .             \tag{2}
```
At $K=1$ the $2^{|J|}$ distinct sums come from a single set of positions on which **every** binary word can be decoded. Here a complex pair contributes twice its log radius. The remaining degree, including the number of unit-circle conjugates, can grow arbitrarily. Equation (2) describes what a sequence of small-measure units would do in the subset-sum problem. It leaves open whether such a sequence exists. [Exact weighted-mask density](the-exact-density-of-masks-with-exponentially-bounded-ordinary-subset-fibers.md) · [Every-prime formulation](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

## The volume upper bound

At width $n$, in coordinate $j$ all endpoints have modulus at most $(|z_j|^n-1)/(|z_j|-1)$. Their box is covered by $O_{z,R}(\exp(nH))$ balls of radius $R$. Since total mass on a mask with $m$ sites is $A^m$, this bounds even the upper limiting density by $H/\ln A$. For exact coincidences at a fixed algebraic unit use the full Minkowski embedding: algebraic integers in its binary endpoint box number $O_\alpha((n+1)^{\deg\alpha}\exp(nH_{\rm tot}))$. This follows by covering the box with bounded cells and using lattice discreteness; unit-circle coordinates contribute only polynomial growth. It gives the corresponding upper bound for (2).

For completeness the density limit in the ball formulation exists for every fixed tuple, and is independent of $R>0$. A good width-$`m`$ block may be repeated with $g$ omitted positions between copies. After dividing by the first power of the latest block, each earlier coordinate has magnitude at most $|z_j|^{-g}/(|z_j|-1)$ by a backwards geometric series. Choose $g$ so their joint norm is below $R/3$, independently of $m$. An initial shift makes any prescribed physical observation radius less than $R/3$ at the normalized scale of every block. The possible latest-block sums lie in one $R$-ball. For each such latest choice the preceding blocks have a translated ball as their target, so induction bounds the total mass by one. If $M_m$ sites passed at radius $R$, the lower limiting density at any fixed radius is thus at least $M_m/(m+g)$. Letting $m$ follow a subsequence attaining its upper limiting density gives the assertion in both directions.

## A finite integer alphabet

For arbitrarily large $m$ there are distinct integer weights $B\le w_1,\ldots,w_m<2B$ with
```math
           \ln B=m\ln(1+1/K)+O_K(\ln m)
```
such that at each integer subset sum the full mass with weights $K^{-|S|}$ is at most one. For $K>1$, the [integer block lemma](the-sharp-weighted-mask-density-at-a-small-salem-number.md#finite-integer-weights-at-the-required-exponential-scale) proves this by independently sampling residues and counting affinely independent words in a common cardinality fiber. For $K=1$ take $B=2^m$ and $w_j=B+2^{j-1}$. Reduction modulo $B$ recovers each chosen subset exactly.

## Placing the alphabet on several curves

Take any sequence of tuples with $H\to0$. It suffices to pass to a further subsequence of an arbitrary subsequence. Pass to limits of all ratios $\ln|z_j|/H$. Discard places with zero limiting ratio; their total is $o(H)$ because dimension is bounded. Write $h$ for the sum of the retained log radii, counting real dimensions, so $h/H\to1$. Relabel the retained dimension as $D$. Write its positive limiting rates in descending order as $c_1\ge\cdots\ge c_D$, with $\sum_i c_i=1$.

The [limiting orbit lemma](limiting-curves-of-powers-with-coalescing-expanding-conjugates.md) supplies real changes of coordinates inside groups of equal limiting rate. In these coordinates the powers approximate smooth arcs $\gamma_i(u)$ with independent center vectors $C_i=\gamma_i(0)$ and independent tangent vectors $v_i=\gamma_i'(0)$. Rescaled times here are $h$ times the physical exponent. The lemma uses the largest log radius as time unit; rescaling by the sum changes it by a factor tending to a strictly positive constant. The assertions therefore hold in these time units as well. Its proof only uses the distinct multipliers and real linear algebra, so it applies to the stated tuples without an algebraicity condition. Slightly moving the centers preserves independence and allows their time intervals to be positive and disjoint. Any prescribed finite selection on the arcs, at distinct rescaled times, can then be approximated simultaneously by distinct original exponents at bounded rescaled times $[0,U]$.

Permute the arcs so that the tangent matrix $V$ (columns $v_i$) has all leading square submatrices invertible. Indeed, $s-1$ columns independent on the first $s-1$ rows are still independent on the first $s$. They extend to a basis there since the first $s$ rows have rank $s$. Write $\sigma>0$ for the smallest of the least singular values of these square matrices.

Take an integer alphabet as above and choose $q=\lceil C mB\rceil$ with a sufficiently large constant $C$ depending only on the arcs. For a large real $T$ put $N_i=\lfloor c_i T/\ln q\rfloor$. On arc $i$ select the $mN_i$ points with parameters
```math
                u_{k,j}=\delta q^{-k}w_j/B,\qquad
                1\le k\le N_i,\quad 1\le j\le m.                            \tag{3}
```
Here $\delta>0$ can depend on the alphabet and arcs, and is fixed before $T$ tends to infinity. Choosing $q>2$ keeps the scales disjoint. We show that for some $\xi>0$ independent of $T$, every box of half-widths $\xi e^{-c_i T}$ in the normalized coordinates receives total mass at most one.

First, all words with endpoints in a common box have the same total count on each arc, for sufficiently large $T$. Indeed their center contributions are integer combinations of the basis $(C_i)$. Any nonzero difference of these contributions has length bounded below by its least singular value. The sum of the norms of all offsets from the centers is at most $O(Dm\delta)$ by the geometric series; choose $\delta$ small enough.

Fix these counts. Work from scale $k=1$ to finer scales, conditioning on the exact subsets chosen at previous scales. At scale $k$ the active arcs are exactly $1,\ldots,s$ for some $s$, since $N_i$ is nonincreasing. All feasible choices have a **single vector of integer sums** at this scale, one sum of the $w_j$ on each active arc. To see this, subtract the known center contributions and earlier choices, and project the difference between any two completions onto the first $s$ coordinates. If the two vectors of integer sums differ, the norm of the current linear term is at least
```math
                       \sigma\delta q^{-k}/B .
```
The Taylor errors can be bounded by $\nu |u|$ per digit after taking $\delta$ sufficiently small, for any prescribed $\nu>0$. Thus the difference of the current Taylor errors costs at most $4Dm\nu\delta q^{-k}$. Take $\nu<\sigma/(16DmB)$. All finer scales together contribute at most $C_1m\delta q^{-k}/(q-1)$ to the difference, using the uniform first derivative bound and absorbing $D$ in $C_1$. The choice of $C$ makes this less than a quarter of the displayed lower bound. Meanwhile a difference inside the projected observation box has norm at most $`2\sqrt D\,\xi e^{-c_sT}\le2\sqrt D\,\xi q^{-k}`$, since $k\le N_s$. Choose $`\xi<\sigma\delta/(8\sqrt D\,B)`$. The three allowances contradict a difference of integer labels.

At each conditioned prefix the feasible next choices have total weight at most one, by multiplying the integer fiber bounds for the active arcs. Induction over the remaining scales now bounds the mass of all completions by one. This argument includes the empty word and compares all cardinalities. For $K=1$ it gives uniqueness of the entire subset in the box.

For a finite example use the integer weights $4,5,6,7$, where $4+7=5+6$. Take $\gamma_1(u)=(1+2u,u+u^2)$ and $\gamma_2(u)=(u+u^2,1+2u)$ with two scales on the first arc and one on the second, $\delta=1/128$ and $q=512$. For coordinate half-widths $\delta/(64q^2)$ and $\delta/(64q)$, the largest mass in a box over all 4,096 words is exactly one at $K=2$. A box can contain as many as eight words. The calculation scans all possible box locations with rational arithmetic. [Reproduce the two-coordinate calculation](verify_unequal_rate_subset_blocks.py)

## Repeating the positions at every width

There are $M=m\sum_iN_i$ sites in the template. Fix $0<\varepsilon<1$ and use a period of $G=\lceil(1+\varepsilon)T/h\rceil$ original positions. Take $T$ sufficiently large that $(1+\varepsilon)T>U+1$. With the finite template fixed, go sufficiently far along the source subsequence so its sites have distinct approximations in this first period, with total approximation error below $\xi e^{-c_iT}/4$ in coordinate $i$. Repeat these positions every $G$ exponents.

In the normalized coordinates, the inverse multiplication by $b$ powers in the group of coordinate $i$ has norm at most
```math
            C_D(1+bh)^D e^{-b s_i},\qquad
            s_i=\min_{j\ \mathrm{in\ this\ group}}\ln|z_j| .
```
This is the backwards estimate in the orbit lemma. The digits in a period have bounded normalized norm because the arcs lie at bounded rescaled times. Consequently the total contribution of all earlier periods, expressed at the scale of the latest one, has magnitude at most
```math
                 C_2 M\sum_{l\ge1}(1+lhG)^D e^{-lGs_i}
                     <\xi e^{-c_iT}/4
```
in coordinate $i$. Indeed $s_i/h\to c_i>0$ and hence $Gs_i\ge(1+\varepsilon/2)Tc_i$ eventually. Taking $T$ large first absorbs $\xi^{-1}$, the polynomial loss and $M=O_m(T)$.

For each fixed tuple omit a finite initial segment so that an observation ball of original radius $R$, expressed at the start of any retained period, has coordinate half-widths below $\xi e^{-c_iT}/4$. Such a shift exists by the inverse estimate, even if the coordinate normalization has a large norm. At the latest available period the possible template endpoints then lie in one box of the prescribed half-widths, allowing for all earlier terms, approximation error and observation radius. The total weight of its feasible choices is at most one. For each fixed choice the remaining periods aim at a translate of the original ball of the same radius. Induction proves the bound at all widths, including when only part of the last period is used.

The constructed density is $M/G$. Taking successively the lower limit along sources, $T\to\infty$, and $\varepsilon\downarrow0$ gives a lower limit for $b_{K,R}/h$ of at least $m/\ln q$. Finally let $m\to\infty$. Since $\ln q=m\ln A+O_K(\ln m)$, this proves (1). Applying the lower bound in the chosen embeddings and the full Minkowski upper bound proves (2). For $K=1$ there is also a [direct construction with geometrically decreasing arc parameters](entropy-optimal-dissociated-masks-at-finitely-many-expanding-places.md).

## When the expanding dimension varies

Order the expanding places by their contribution to $H_{\rm tot}$, counting both conjugates of a nonreal pair together. Write $H_r$ for the total contribution of the first $r$ places, or of all places if there are fewer. Along any sequence with $H_{\rm tot}\to0$, the fixed-dimensional theorem applied for each fixed $r$ gives
```math
 \limsup\left(1-\frac{b_K(\alpha)\ln A}{H_{\rm tot}}\right)
       \le \lim_{r\to\infty}\limsup\left(1-\frac{H_r}{H_{\rm tot}}\right).
```
Indeed the lower estimate captures $(1-o_r(1))H_r$ along the sequence for each fixed $r$, with $o_r(1)\to0$ in the source limit. This proves the sharp density also when the dimension grows but arbitrarily large fixed lists capture uniformly all but an arbitrarily small fraction of the expansion. A strict loss in the leading coefficient requires expansion spread among a growing number of places. This conclusion concerns the coefficient relative to $H_{\rm tot}$; a gap would require a positive lower bound for $H_{\rm tot}$ itself.

## Interpretation at a prime

For a fixed algebraic unit of measure below two, take $n=\lceil\log_2 p\rceil$. At each sufficiently large prime with a scalar reduction of this unit, binary endpoint partitions in width $n$ and all shorter prefixes agree exactly with the native ones. A nonzero signed difference has integral norm at most $n^{\deg\alpha}M(\alpha)^{n-1}<p$. Consequently if the prefix width tends to infinity, its optimal full weighted density tends to $b_K(\alpha)$ along these reductions. Omitting the empty subset in the test gives the same limiting density. The prime tends to infinity for a fixed unit before the source varies in (2). A positive density uniform across all sources, as required in the [finite-group problem](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md), remains open.
