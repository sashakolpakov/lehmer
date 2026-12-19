# Reducing the common signed sums at the size of the excess

There is a linear law for the log count of **the same signed sums** on several translates of one word. It depends on the distance between the two extreme starts. It works for overlapping blocks, adjacent blocks and arbitrarily large gaps. Even requiring every intermediate start gives the same answer. We also determine the size of the image of this set in every ideal quotient. The equalities between signed sums are imposed **before** reduction.

## The law

Use the [minimum and polynomial from the estimate on all masks](lifting-masks-at-the-actual-log-support.md#result). At $n=2^j$ choose any nontorsion algebraic unit minimizing the binary log support $S=ns_j$. Take $P$ to be the nontorsion part with multiplicities of the full gcd at threshold $\ln\sqrt2$. Put

~~~math
   R=\mathbb Z[T]/(P),\qquad d=\deg P,\qquad
   H=\ln M(P),\qquad X=S-nH .
~~~

Write $T$ also for its class in $R$, a unit. Work along any sequence on which

~~~math
                  s_j\to0,\qquad s_{j+1}/s_j\to1 .
~~~

Let $A$ be the set of all binary sums in $R$ on $1,T,\ldots,T^{n-1}$. For a finite nonempty set $D$ of integer shifts put

~~~math
   C(D)=\bigcap_{i\in D}T^i(A-A),\quad
   k=\max D-\min D,\quad
   b(k)=(S-kH)_+ .
~~~

For an ideal $J$ of $R$ write $\pi_J$ for reduction and $L=\ln|R/J|$, allowing infinity.

**Theorem 1.** Uniformly in the shifts, the minimizing choice and all ideals,

~~~math
 \boxed{\begin{aligned}
    \ln|C(D)|&=b(k)+o(X),
    \\ \ln|\pi_J C(D)|&=\min\{L,b(k)\}+o(X),
    \\ \ln\max_y |C(D)\cap\pi_J^{-1}(y)|
             &=(b(k)-L)_++o(X).
 \end{aligned}}                                                        \tag{1}
~~~

In particular at starts $0,n+g$ with $g\ge0$, the relevant log size is

~~~math
                         b(n+g)=(X-gH)_+ .
~~~

For a prime $p$ and any root $x$ of $P$ modulo $p$, the log number of distinct reductions of these common sums at $x$ is $`\min\{\ln p,(X-gH)_+\}+o(X)`$. This is an assertion about sums which already agree in $R$. Directly intersecting the reduced sets could introduce extra agreements. At $g=0$ the change of scale for reduction occurs at $X$, which is $o(S)$.

The conclusions hold for the image in $\mathbb Z[\alpha]$ of the chosen unit $\alpha$, since the evaluation kernel has infinite index. In that case there could again be additional signed equalities at $\alpha$.

## Upper bound from the two extreme blocks

We use the [Lewis metrics and the rank argument](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word). Recall the needed facts. In the power basis of $R$ let $A_0$ be multiplication by $T$, a unimodular matrix with characteristic polynomial $P$. The width-$`w`$ norm is

~~~math
                \|z\|_w^2=z^{\mathsf T}B_w^{-1}z,\qquad
                        D_w=\tfrac12\ln\det B_w .
~~~

We use (4), (6), (7) and (9) of the cited argument and the least squares formula there.

* We have $d=o(X)$, $X=o(S)$, $\ln|A|=S+o(X)$ and $D_{n+d}\le S+o(X)$.
* A signed reading at width $n$ has norm at most $\sqrt d$. Both the identity and $A_0$ are contractions from width $w$ to width $w+1$.
* For $n\le w\le n+d$ any sublattice of $\mathbb Z^d$ spanning a nonzero proper $A_0$-invariant subspace has log covolume at least $c_0 S/2$ in this norm, for an absolute $c_0>0$.

Translate the first start to zero. This preserves ideals and permutes their cosets. For $w=n,\ldots,n+d$ use the new squared norm

~~~math
             |z|_{w,k}^2=\|z\|_w^2+\|A_0^{-k}z\|_w^2 .
~~~

Both contractions still hold since the maps commute. The bound on covolumes of invariant sublattices still holds since the new norm dominates the old one. A difference of two elements of $C(D)$ has squared norm at most $8d$ at $w=n$ by the two extreme representations.

Write $D_{w,k}$ for minus the log covolume of $\mathbb Z^d$ in the new metric. With $B=B_w$ and $U=B^{-1/2} A_0 B^{1/2}$,

~~~math
 \begin{aligned}
       D_{w,k}
           &= D_w-\tfrac12\ln\det\big(I+(U^{-k})^{\mathsf T}U^{-k}\big)
           \\ &\le D_w-kH .
 \end{aligned} \tag{2}
~~~

Indeed, the subtracted term is at least the log product of the largest $a$ singular values of $U^{-k}$ for any $a$. This product dominates the product of the $a$ largest eigenvalue moduli by taking the operator norm and spectral radius in the $a$-th exterior power. Take $a$ to be the number of roots of $P$ inside the open unit disk, with multiplicities. Their inverse moduli have product $e^H$ since $P$ has unit constant term. This proves (2), including for repeated roots. In particular $D_{n+d,k}\le S-kH+o(X)$ with an error independent of $k$.

### Bounding one fiber

For any real $t\le c_0S/(4d)$ take the maximum $F_w(t)$ of $`t\mathop{\mathrm{rank}}K-\ln\det K`$ over sublattices $K$ of $J$, in the new metric at each $w$. Use a maximizer of largest rank. As in [the proof of (10)](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks), the next maximizer contains both the old one and its image under $A_0$. Indeed every orthogonal quotient of the old maximizer by a primitive sublattice has covolume at most $e^{rt}$ in rank $r$, whereas every nonzero sublattice of the new projected ideal has covolume strictly greater than $e^{rt}$. The two contractions force both projected maps to vanish. These comparisons use no lower bound on $t$.

A nonzero maximizer of rank less than $d$ must therefore gain rank. A plateau would give a proper invariant span of log covolume at least $c_0S/2$ and hence negative objective. Thus if the first maximizer is nonzero, by $w=n+d$ the ideal has full rank and is itself the maximizer. The objective cannot decrease. Hence

~~~math
                 F_n(t)\le(D_{n+d,k}+dt-L)_+ ,                        \tag{3}
~~~

also for infinite index when the starting maximizer is zero.

Subtracting one point in a nonempty fiber gives distinct elements of $J$ of squared norm at most $8d$. For $0\le t\le c_0S/(4d)$ the [Gaussian argument giving (11)](lifting-masks-at-the-actual-log-support.md#counting-a-single-fiber) now gives

~~~math
   \ln |C(D)\cap\pi_J^{-1}(y)|
           \le (D_{n+d,k}+dt-L)_++C_1 d e^{-t}.                      \tag{4}
~~~

The constant in the radius changes only $C_1$. At $t=0$ this proves the upper bound on fibers in (1). Taking $J=R$ gives the total upper bound and hence also the image upper bound.

For any fixed $\epsilon>0$, if $L+kH\ge S+\epsilon X$ then the right side of (4) is at most $C_1 d\exp(-\epsilon X/(2d))$ on taking $t=\epsilon X/(2d)$. For $J=R$ this applies at every gap with $gH\ge(1+\epsilon)X$. This bound on the **log** count may still exceed zero appreciably when $d$ is large.

## Lower bound for all intermediate starts

Write $A(I)$ for the binary sums on the sites in $I$. For a consecutive interval of length $m$ with $n/2\le m\le n$, we have

~~~math
       \ln|A(I)|=mH+X+o(X),\qquad
                 \ln|A(I)-A(I)|\le mH+X+o(X).                        \tag{5}
~~~

The first estimate is [the remainder count (4)](lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum). For the second add unit cells in the power basis to the signed remainders, after translating the first site to zero. As in [the volume estimate (7)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word), they fit in the remainder zonotope dilated by three. Its log volume before dilation is at most $(m-d)H+X+o(X)$ by that proof, and $d\ln3=o(X)$.

Only $kH\le S$ needs consideration for a lower bound. In particular $k\le n+X/H=(1+o(1))n$. Assume the starts go from zero to $k$ and require **every** integer start in this range. Put $h=\lceil k/4\rceil$. Use the four sets

~~~math
             A_i=A([ih,ih+n-h)),\qquad i=1,2,3,4 .
~~~

For any integer start between $(i-1)h$ and $ih$ the entire interval defining $A_i$ lies in the corresponding length-$`n`$ block. Each pair of consecutive intervals lies in one interval of length $n$. Apply (5) and use the map

~~~math
    (z_1,z_2,z_3,z_4)\ \longmapsto
           \ (z_2-z_1,z_3-z_2,z_4-z_3),\qquad z_i\in A_i .
~~~

Each output coordinate has at most $\exp(S+o(X))$ possibilities. Its largest joint fiber has log size at least

~~~math
           4((n-h)H+X)-3S-o(X)=S-kH-o(X),
~~~

since $0\le4h-k\le3$ and $H=o(X)$. Subtract a fixed tuple of that fiber from all its members. The four coordinates in each difference agree, and their common values are distinct. They belong to every $A_i-A_i$ and hence to all the required translates of $A-A$. This proves the total lower bound even for $k=0$.

The image lower bound now follows by dividing by the largest possible fiber in (4). The maximum fiber lower bound follows by dividing by the image upper bound. This proves (1).

### Disjoint representations at every start

The same three conclusions hold with one more restriction. For each of the four intervals above prescribe an arbitrary grouping into groups of $r$ sites, allowing a shorter last group. There is a coloring of each interval with one site of each color per full group, at most one per color in the last group, for which the conclusions hold even with $C(D)$ replaced by

~~~math
                  \bigcap_{i=1}^4\bigcap_{a=1}^r (A_{ia}-A_{ia}),
~~~

where $A_{ia}$ uses color $a$ of the $i$-th interval. This assertion is for $kH\le S$, with starts normalized to begin at zero. The four colorings can be different. Put $V=\ln(1/s_j)$. Any power of two $2\le r=o(V/\ln V)$ works. Apply [the coloring estimate (12)](common-signed-returns-after-splitting-every-group-of-sites.md#from-volume-to-ordinary-words-in-a-color) at $\alpha$ on a word of length $n-h$. At every length $m$ between $n/2$ and $n$ the log count at $\alpha$ is $mH+X+o(X)$ by (5) and the [infinite-index fiber estimate (1)](lifting-masks-at-the-actual-log-support.md#result) for evaluation at $\alpha$. Its own full gcd has log measure at least $H$ by nesting of the minimizing rows up to $n$, so the excess used by the coloring estimate is $O(X)$. Thus each $A_{ia}$ has log size at least $(n-h)H+X-o(X)$ since its image at $\alpha$ already does. Start with the common values just constructed and intersect successively with suitable translates of each $A_{ia}$. At each step the log size drops by at most $\ln|3A_i|-\ln|A_{ia}|$ by averaging, since the current set lies in $A_i-A_i$ and $-A_i$ is a translate of $A_i$.

In fact this last cost is $O(X\ln(rV)/V)$ uniformly. At $\alpha$ this follows from (12) and (13) of the coloring estimate since $m$ is comparable to $n$ and the log support per bit is comparable to $s_j$. To lift the tripling upper bound back to $R$ use [the infinite-index estimate following (11)](lifting-masks-at-the-actual-log-support.md#counting-a-single-fiber) with digits $0,\ldots,3$. A difference has norm at most $3\sqrt d$ by least squares, changing only the absolute constant in the Gaussian bound. Thus the additional log cost is $O(d\exp(-c_0S/(4d)))=o(X/V)$ since $d\ll X/V$. Summing over $4r$ steps costs $o(X)$. The final differences prove the total lower bound with disjoint representations. The fiber upper bound is inherited, so all conclusions follow.

## Bounds for all additive subgroups

The two-block metric also controls projections that have no compatibility with multiplication by $T$. Write $b=b(k)$ and $a=(b-L)_+$. For any additive subgroup $K$ of $J$ of rank $r$, let $e_1\mid\cdots\mid e_r$ be its positive Smith factors in $J$. These are the diagonal entries obtained by changing integral bases in the inclusion $K\hookrightarrow J$.

**Theorem 2.** For all these choices and all nonempty intersections,

~~~math
 \boxed{\displaystyle
      \ln|C(D)\cap(y+K)|
         \le \sum_{i=1}^r \left(\frac a d-\ln e_i\right)_++o(X)
         \le \frac rd a+o(X).}                                        \tag{6}
~~~

For the proof, translating the starts by an integer replaces $K$ by an automorphic image inside $J$, preserving its Smith factors. Use (3) with the **negative** threshold $t=-a/d$. By (2), $F_n(t)\le o(X)$, hence every rank-$`l`$ sublattice $M$ of $J$ satisfies in our two-block metric

~~~math
                      -\ln\det M\le la/d+o(X).
~~~

If $M\subseteq K$, apply this first to its saturation in $J$. The index in that saturation is at least $e_1\cdots e_l$. Indeed every $l$-row minor in Smith coordinates is divisible by this product and their gcd is the index. It follows that

~~~math
        -\ln\det M\le la/d-\sum_{i=1}^l\ln e_i+o(X).
~~~

The maximum over $M\subseteq K$, including the zero lattice, is bounded by the sum in (6) up to $o(X)$. Apply the same Gaussian estimate as in (4) at threshold zero to $K$ with this maximum. This adds only $O(d)=o(X)$, proving (6).

### Arbitrary linear projections

Take $J=R$. If $\ell:R\to(\mathbb Z/q\mathbb Z)^m$ is any surjective additive map with $1\le m\le d$, its kernel has $d-m$ Smith factors one and $m$ factors $q$. Dividing the total count by (6) shows

~~~math
       \boxed{\displaystyle
        \ln|\ell(C(D))|\ge m\min(\ln q,b/d)-o(X).}                    \tag{7}
~~~

In particular for $q\le e^{b/d}$ the error from the whole output log size is $o(X)$ simultaneously for **all** surjective linear maps. The same bounds hold for the disjoint representations above. These are log estimates and need not guarantee full coverage of the target.

For any fixed $\eta>0$ and $b\ge\eta X$, a subset of $C(D)$ of log size at least $\delta b$ has affine dimension at least $(\delta-o(1))d$ over the rationals. Indeed intersect its translated linear span with the integral lattice and use (6). Moreover by (1) the same subset can lie in a translate of a single ideal only if $L\le(1-\delta)b+o(X)$ for fixed $\delta>0$.

## A spectral consequence

Return to $U$ in (2) at width $n+d$. For a matrix $M$ write $p(M)$ for the sum of the positive logarithms of its singular values. Then, uniformly for $0\le kH\le S$,

~~~math
                      kH\le p(U^{-k})\le kH+o(X).                     \tag{8}
~~~

Indeed the first inequality is the exterior power argument in (2). If $kH\le S-\epsilon X$ for any fixed $\epsilon>0$, (1) and (4) at $J=R$ give $D_{n+d,k}\ge S-kH-o(X)$ since the positive part is then active. Thus (2) gives the upper bound as $D_{n+d}\le S+o(X)$. For the entire stated range split $k$ into $\lfloor k/2\rfloor$ and $\lceil k/2\rceil$. Both halves have the required slack eventually. Use $p(VW)\le p(V)+p(W)$ since $\exp p(V)$ is the maximum of the exterior power norms including order zero. Unimodularity gives the same estimate for $U^k$.

Consequently, for all $k\ge0$ the error in (8) is bounded by $o(X)(1+k/n)$ by dividing into blocks of length $n$ and a final shorter block. The metric in this assertion depends on the minimizing polynomial and the width but is fixed across all powers. The estimate controls the total log expansion in that metric. Proving a uniform positive lower bound for $H$, or a summable bound for the relevant normalized losses, remains open.

## Counting directly in the minimizing prime cycle

There is a version with no polynomial in the test. At $n=2^j$ take any prime $p$ of bit length $n^2$ and any multiplier $x$ of order at least $n^2$ minimizing the binary log count in width $n$ among such pairs. Let $A_x$ be this binary set and put

~~~math
        S=\ln|A_x|,\qquad Q=2S-\ln|A_x+x^n A_x|.
~~~

Use the rates $s_j=S/n$ at the successive minima. This time assume $s_j\to0$ and $s_{j+2}/s_j\to1$ along the tested indices. The extra width allows us to count all agreements after reduction.

**Theorem 3.** Uniformly for every nonempty set of integer starts $D$ of diameter $0\le k\le2n$,

~~~math
 \boxed{\displaystyle
     \ln\left|\bigcap_{i\in D} x^i(A_x-A_x)\right|
         =\left(S-\frac{k}{n}(S-Q)\right)_++o(Q).}                   \tag{9}
~~~

In particular take $D$ to consist of every integer from zero to $n+g$, for $0\le g\le n$. The log count is $(Q-g(S-Q)/n)_++o(Q)$. For each fixed $0<\theta<1$ this retains a proportion $1-\theta+o(1)$ of the adjacent-block log count at gap $\lfloor\theta nQ/(S-Q)\rfloor$. After the predicted cutoff the error is additive on the log scale. It does not imply that zero is the only common value.

### Why the future width suffices

Use the [ordinary lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) at this minimizing pair. Thus $S$ agrees with the ordinary minimum used in Theorem 1 and evaluation $T\mapsto x$ defines a quotient of $R$. Since $\ln p>S$, (1) gives the lower bound $b(k)-o(X)$ directly. To prove the reverse bound we need to count possible discrepancies in $R$ between two signed representatives which agree at $x$.

First we extend the [invariant subspace separation (8)–(9)](lifting-masks-at-the-actual-log-support.md#excluding-a-proper-invariant-subspace) to ordinary Lewis metrics through width $3n+d$. For every proper nonconstant monic divisor $G$ of $P$, putting $h_G=\ln M(G)$ and writing $E_G(l)$ for the log volume of $l$ shifts minus $lh_G$, we have for an absolute $c>0$

~~~math
                     3n h_G+E_G(3n)>(3+c)S .                         \tag{10}
~~~

Indeed assume the reverse. Then $E_G(3n)=O(S)$ and the angular comparison in that proof gives $E_G(4n)\le E_G(3n)+o(S)$. Count binary remainders modulo $G$ at width $4n$. Every root is nontorsion, so by the hypothesis on the later minimum and by the unit cell upper bound there,

~~~math
       4S-o(S)\le4nh_G+E_G(3n)+o(S)\le (3+c)S+nh_G+o(S).
~~~

Here the binomial term is $o(S)$ by the same estimate since $d\ll X/\ln(1/s_j)$. Thus $nh_G\ge(1-c)S-o(S)$ and $E_G(3n)\le4cS+o(S)$. The remaining factor $P/G$ has $n\ln M(P/G)\le cS+o(S)$ and $E_{P/G}(n)\ll cS+o(S)$ by the signed combination estimate in the cited proof, using $E_G(n)\le E_G(3n)$. Its nontorsion root contradicts minimality at $n$ by the ordinary comparison there for sufficiently small fixed $c$. This proves (10).

The log inverse covolume $D_{3n+d}$ is at most $3nH+X+o(X)\le3S+o(X)$. Use [the zonotope bound (7)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) with $E_P(3n)\le E_P(n)+o(X)$ by the angular comparison and $U_{3n+d}(P)\le U_n(P)+O(d)$ in that notation. Subtracting this bound from (10) as in the proof of invariant separation gives a lower bound $cS/2$ for the log covolume of every lattice spanning a nonzero proper invariant subspace through width $3n+d$.

Take the ideal of evaluation at $x$. Its index is $p$. The [rank and Gaussian argument (10)–(11)](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) from width $3n$ to $3n+d$ at threshold zero applies since $\ln p>D_{3n+d}$. Therefore at most $\exp(O(d))$ elements of this ideal have norm at most $2\sqrt d$ in the ordinary metric at $3n$.

Normalize the starts by translation to begin at zero. For each value in the modular intersection choose one signed representative at each extreme, with readings $z,z'$ in $R$. Their discrepancy $z-z'$ belongs to that ideal and has coefficients bounded by two on a width-$`3n`$ word. Its norm is at most $2\sqrt d$ by the weighted least squares formula. Group the modular values according to this discrepancy. Within each group subtract a fixed pair from all pairs. Each resulting pair has equal readings in $R$, distinct for distinct modular values. Each common reading has squared norm at most $8d$ in the two-block metric at width $n$. The proof of (4) at $J=R$ and threshold zero therefore bounds the log size of each group by $b(k)+o(X)$. The number of groups contributes only $O(d)=o(X)$. This proves the matching upper bound.

Taking $`D=\{0,n\}`$ now gives log count $X+o(X)$. By the two [shared-return injections](common-signed-returns-after-splitting-every-group-of-sites.md#shared-returns-at-a-cut), this log count lies between $Q$ and $Q+2(\ln|3A_x|-S)=Q+o(X)$. Consequently $Q=X+o(X)$ and $H=(S-X)/n$. Substitution into $b(k)$ proves (9) since $k/n\le2$. Rounding the displayed gap changes the linear expression by at most $S/n=o(Q)$.

The profile measures how a loss persists as the starts are separated. Bounding the sum of the normalized losses across scales is still open.

## A finite gap test even at large decreases

The linear lower bound needed for a series test holds without assuming that rates at successive widths are close. Here we use pairs of starts at every gap in a range. We can even require **one coloring chosen in advance for all the gaps**. The sets of shared values may vary with the gap.

Use the minimizing prime cycle and $A_x,S,Q$ in Theorem 3. Put

~~~math
 s=S/n,\quad V=\ln(1/s),\quad E=\frac{\ln(2+V)}{1+V},
       \qquad u=\ln(|3A_x|/|A_x|).
~~~

Choose a power of two $r$ with $1\le r\le n$. Group the $n$ sites arbitrarily into groups of $r$, allowing a shorter last group. Color injectively in each group. Write $A_a$ for the binary sums of each color and put

~~~math
        B=\bigcap_{a=1}^r(A_a-A_a),\qquad
            M_g=\ln|B\cap x^{n+g} B| .
~~~

For this coloring take the largest integer $1\le G\le n$ satisfying

~~~math
               M_g\ \ge\ 2u+(G-g)s
                         \quad\text{for every integer }0\le g\le G.   \tag{11}
~~~

Take zero if none exists. Maximize this integer over colorings, then minimize it over groupings to obtain $G_j(r)$. All comparisons here can be made with integers. For instance (11) says

~~~math
       |B\cap x^{n+g}B|^n\,|A_x|^{2n}
                          \ge |3A_x|^{2n}\,|A_x|^{G-g}.
~~~

**Theorem 4.** We always have $sG_j(r)\le Q$. As $s\to0$, uniformly for dyadic $r$ with $rE=o(1)$ and at every minimizing tie,

~~~math
          \boxed{\displaystyle
             (1-O(rE))Q-s\le sG_j(r)\le Q.}                          \tag{12}
~~~

For example at every index choose $r_j$ to be the largest power of two at most $\min(n,E^{-1/2})$, or simply take $r_j=1$. Uniform exponential growth in the original prime problem is equivalent to

~~~math
               \boxed{\displaystyle
                    \sum_j\frac{G_j(r_j)}{2^j}<\infty .}              \tag{13}
~~~

Under failure of growth, the Abel sums of these terms are asymptotic to those of $Q/S$. This conclusion includes all scales.

### Proof

At gap zero the injection into the product of two triple sumsets gives $M_0\le Q+2u$, proving the upper bound. For the lower bound take $s$ small and use the lift at the minimizing pair. Write $L_v$ for the log binary support at the same multiplier in width $v$. First we claim that for every integer $0\le g\le(1-2E)n$,

~~~math
                   L_{n-g}\ge S-gs-O(E(gs+Q)).                       \tag{14}
~~~

Indeed take $q=\lceil nE\rceil$. Then $q\le2nE$ eventually, since even $S\ge\ln2$ gives $V=O(\ln n)$. On $q\le v\le n$ the rates $L_v/v$ are at most $s/E$, with log reciprocals at least $V-O(\ln V)$. Use [the overlap interpolation following (5)](ordinary-decreases-persist-at-every-later-width.md#interpolation-on-the-earlier-widths) with $z=n$. Its error $K$ is $O(E X)$ by applying the estimate there with parameter $\ln(E/s)$, and $X\ll Q$ by the [two-block bound (1)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md). Interpolating $L_q\ge0$ and $L_n=S$ now gives

~~~math
      L_{n-g}\ge S-\frac{g S}{n-q}-O(EQ)
                        =S-gs-O(E(gs+Q)).
~~~

For the unrestricted signed sets put $R_g=(A_x-A_x)\cap x^{n+g}(A_x-A_x)$. Use only the last $n-g$ sites in the first block while retaining the whole second block. The two sets of sites $[g,n)$ and $[n+g,2n+g)$ fit together in an interval of length $2n$. A largest fiber of addition and subtraction of one representative give

~~~math
           \ln|R_g|\ge L_{n-g}+S-L_{2n}
                     \ge Q-gs-O(E(gs+Q)).
~~~

This step needs no upper estimate at any increased width.

For any grouping take a single coloring from [the color support and tripling bounds (12)–(13)](common-signed-returns-after-splitting-every-group-of-sites.md#from-volume-to-ordinary-words-in-a-color), using the whole width $n$. Thus $u=O(EQ)$ and $S-\ln|A_a|\ll EQ$ for each color since $\ln(rV)=O(\ln V)$. These estimates are immediate for the support when $r=1$. For each $g$ intersect $R_g$ successively with suitable translates of $A_a$ and $x^{n+g}A_a$ for every $a$. Each step loses $O(EQ)$ in log size by the same translation average as before. The final differences belong to $B\cap x^{n+g}B$. Thus

~~~math
             M_g\ge Q-gs-O(rE Q)
         \quad (0\le g\le(1-2E)n,\ gs\le Q) .
~~~

Since $Q\le S$, taking $G=\lfloor(1-CrE)Q/s\rfloor$ with a sufficiently large absolute $C$ proves the lower bound in (12).

Finally $Q/S\le2(1-s_{j+1}/s_j)$ by testing the next minimum, so positive limiting rate gives convergence in (13). If the rate tends to zero, the [other side of the two-block comparison (2)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) implies that $\sum_j Q/S$ diverges. By (12) the normalized gap differs from $Q/S$ by a relative error tending to zero and an additive error at most $2^{-j}$. Positivity gives divergence with the same leading coefficient both for partial sums and for Abel sums. The [ordinary comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) proves the equivalence. What is missing is an upper bound summable over widths for the length of the interval in (11), divided by the word length.
