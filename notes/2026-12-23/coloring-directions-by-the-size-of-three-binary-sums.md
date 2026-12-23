# Coloring directions by the size of three binary sums

## A graph in one prime cycle

Take a prime $p>2^{n-1}$ and an element $x$ of order at least $n$ modulo $p$. Put

~~~math
 A_v=\sum_{i=0}^{v-1}\{0,x^i\},\qquad S_v=\ln|A_v|,\qquad
 A=A_n,\quad S=S_n,\quad s=S/n,\qquad Z=2S-S_{2n}.
~~~

Assume $s$ sufficiently small. On the whole vertex set $`\mathbb F_p`$ join distinct $y,z$ when

~~~math
            \ln |A+yA+zA|\le S+T .                                   \tag{1}
~~~

The three words are independent. Use $`e_0=Z/\ln(1/s)`$. When the pair minimizes the binary count at length $n$ over $n^3$-bit primes and multipliers of order at least $n^3$, use the smaller $`e_0=s^\rho Z`$ for a sufficiently small absolute $\rho>0$.

**Theorem.** There is an absolute $C$ such that for $`0\le T<S-C e_0`$ the graph admits a proper coloring with at most

~~~math
                        \boxed{\exp(T+C e_0)}                          \tag{2}
~~~

colors. Consequently every finite nonempty $`Y\subseteq\mathbb F_p`$ satisfies

~~~math
     \boxed{\displaystyle
       \max_{y,z\in Y}\ln|A+yA+zA|\ \ge
             \ S+\min(S,\ln|Y|)-O(e_0).}                               \tag{3}
~~~

In fact a single color class in $Y$ gives at least $`|Y|\exp(-T-Ce_0)`$ vertices with every distinct pair above (1). The factor multiplying $`\ln|Y|`$ in (3) is one. The [individual bound on directions](multiplicative-energy-and-rich-lines-at-every-prime.md#the-maximum-on-each-direction) alone would yield a factor of one half. Here no hypothesis on addition or multiplication in $Y$ is needed.

For $`Y=A_l`$ with $1\le l\le n$ write

~~~math
                  J_l=\max_{y,z\in A_l}
                      \ln\frac{|A+yA+zA|}{|A+x^l A|}.
~~~

At the minimizing inputs the following holds simultaneously for all $l$,

~~~math
                 J_l\ge S_l+S-S_{n+l}-O(s^\rho Z).                    \tag{4}
~~~

Indeed $`A+x^l A\subseteq 2A_{n+l}`$ and use the [covering and doubling bounds (5)–(6)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). Thus two coefficients taken from one short word can force at least the entire log loss from joining that word to a long one, up to the displayed error.

## A determinant bound for several projections

We first give a height inequality independent of the subset sums. For a rational subspace $W$ write $\mathcal H(W)$ for the log absolute maximal minor sum of a basis of its integer points. Let $`V_D`$ be the recurrence space on $m$ positions associated to a monic integer polynomial $D$ of degree $d\le m$ with unit constant term. Integral initial values of length $d$ give a lattice basis. Use $T$ for the forward shift on the extended sequences.

Suppose $`W\subseteq V_D^t`$ is rational and invariant under the simultaneous shift. Let its projections be $`V_{D_i}`$ where $`D_i\mid D`$ and $`\mathop{\mathrm{lcm}}(D_i)=D`$. On a collection of irreducible primary components $R^a\parallel D$, suppose projection onto the last channel is an isomorphism onto $`V_{R^a}`$. Then the other channels are endomorphisms commuting with $T$ on that component. On $`V_R`$ they act by elements $`\beta_{i,R}`$ of $`K_R=\mathbb Q[T]/(R)`$ since the shift is cyclic. Write $`\beta_{t,R}=1`$.

For a tuple $\beta$ in a number field $K$ with one coordinate equal to one, write $`H_K(\beta)`$ for the sum of $`\ln\max_i|\beta_i|_v`$ over the places with local degree weights and absolute values extending those over $\mathbb Q$. We claim

~~~math
 \boxed{\displaystyle
        \mathcal H(W)\ge\mathcal H(V_D)
                 +\sum_R a H_{K_R}((\beta_{i,R})_i).}                                                        \tag{5}
~~~

Use independent indeterminates $`z_1,\ldots,z_{t-1}`$ and the projection

~~~math
               L_z(v)=v_t+\sum_{i\lt t} z_i v_i .
~~~

Over the rational function field this maps onto $`V_D`$. Indeed on each primary component some projection attains the full multiplicity. A corresponding maximal minor stays nonzero in the generic combination, by specialization or by taking its highest power of one variable. The primary decompositions given by polynomials in the shift allow all the components at once.

Write $r=\dim W$. Take an integral basis of $W$ and the map sending it to the first $d$ coordinates of $`L_z`$ together with $r-d$ fixed original coordinates chosen so the determinant $Q(z)$ is nonzero. This is an integral polynomial. Replacing these first $d$ coordinates by any $d$ positions in the projected window multiplies the determinant by the corresponding minor of the initial-value basis of $`V_D`$. On the other hand the sum of coefficient one-norms of the resulting determinants over all choices of $d$ positions is at most $\exp(\mathcal H(W))$. Indeed expand each of the $d$ projected coordinates as a sum, obtaining original minors times monomials. Any nonzero minor occurs at most once in these expansions. Delete the fixed $r-d$ coordinates from its index set. The remaining coordinates recover the $d$ selected positions and the channel chosen at each one. Consequently

~~~math
       \mathcal H(W)\ge\mathcal H(V_D)+\ln\|Q\|_1.                      \tag{6}
~~~

For the remaining step, $Q$ is divisible over the rationals by

~~~math
        J(z)=\prod_R
            N_{K_R/\mathbb Q}\left(1+\sum_{i\lt t}z_i\beta_{i,R}\right)^a.
~~~

To see this, split the $`V_D`$ outputs into their primary spaces by a constant rational change of basis. Start a rational basis of $W$ with the specified primary components. The corresponding primary output rows vanish on every other component. Their square blocks on the chosen components have the indicated determinants up to constant factors. Indeed the successive quotients of the filtration $`V_R\subset\cdots\subset V_{R^a}`$ all have the same action, using $R(T)^{i-1}$ to identify $`V_{R^i}/V_{R^{i-1}}`$ with $`V_R`$. Expanding by these rows proves the divisibility, regardless of the extra original coordinates used to complete the determinant.

At the infinite place the logarithmic Mahler measure of a nonzero polynomial is the mean log modulus on the unit torus. At a finite place use the log coefficient maximum. Both are additive on products, by integration and Gauss's lemma respectively. Their sum over $\mathbb Q$ is nonnegative for every nonzero rational polynomial. Indeed scale to primitive integral coefficients by the product formula and use repeated one-variable Jensen on the leading coefficients. At the infinite place the measure of a linear form is at least the log of its largest coefficient, by applying Jensen in each variable and then to the remaining constant term. At a finite place its measure is exactly that quantity with the local absolute value. Applying these facts to the conjugate linear forms in $J$ gives

~~~math
    \ln\|Q\|_1\ge\sum_v m_v(Q)\ge\sum_v m_v(J)
                  \ge\sum_R a H_{K_R}((\beta_{i,R})_i).
~~~

Here $`m_v`$ denotes the indicated local measure. For the first inequality $Q$ is integral. At each rational place the embeddings of $`K_R`$ into an algebraic closure of the completion count the local degrees, explaining the height normalization. This proves (5). In particular the proof retains the full finite-place contribution without choosing any integer specialization of the $`z_i`$.

## Simultaneous lifts on the edges

Use the [simultaneous height theorem (1)–(3)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#one-field-for-every-small-dilate) and its notation for the scalar ordinary optimizer, of codimension $k$ and excess $X$. Put $\epsilon=k+s^{1/48}X$. Then $`\epsilon\ll e_0`$. For arbitrary inputs this is the [scalar bound](the-weighted-cost-of-two-modular-readings.md#an-arbitrary-multiplier-and-an-arbitrary-dilate). At a minimum use the [power saving in the proof of (5)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#at-one-length).

Each nonzero endpoint of an edge satisfies $`\ln|A+yA|-S\le T`$, so it has a lift $`\beta_y`$ in the same field $K$ of degree $d\le k$, reducing to $y$. Use the version with error $O(\epsilon)$ in [comparison (5)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#the-comparison-in-a-number-field). We prove for the indicated lifts and every edge with both vertices nonzero,

~~~math
     \boxed{\displaystyle
        H_K(1,\beta_y,\beta_z)
                 \le\ln|A+yA+zA|-S+O(\epsilon).}                      \tag{7}
~~~

Here are details ensuring that the choices do not vary between edges. Use the greatest-rank weighted optimizers at price $\ln\sqrt2$ on the three channels with weights $(1,y,z)$ and the pairs $(1,y),(1,z)$. At the original width the three-channel minimum differs from $`\ln|A+yA+zA|`$ by $O(\epsilon)$. This is the [pair comparison (1)](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images) with three channels. Interleaving three copies of the scalar lattice for the gcd $G$ gives the kernel for $G(T^3)$. Its ordinary optimizer is three copies of the scalar one by the direct sum argument there. Both the codimension and the excess triple. The weighted optimizer in the larger modular kernel contains those three copies, so the [common metric estimate (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) applies with the required error.

Choose a width $n\le m\le n+7k$ where the three codimensions all agree with their respective next values. They start at most $3k,2k,2k$ and are nonincreasing by the [endpoint and inclusion proof](the-weighted-cost-of-two-modular-readings.md#saturation-and-the-marked-factor). Padding through $m+1$ costs $O(k)$ and all costs stay strictly below $\ln p$, hence all optimizers are saturated in the ambient lattice. Let $W$ be the orthogonal complement of the three-channel optimizer there. It has

~~~math
                  \mathcal H(W)\le\ln|A+yA+zA|+O(\epsilon)
~~~

by complementary minors and the [weighted estimate (4)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant). The [same restriction argument](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces) gives rational shift invariance and coordinate projections $`V_{D_i}`$ with $`D_i\mid G`$. Indeed restriction to either window is injective by the three endpoint ranks, hence an isomorphism by the equal codimensions. All translates of the scalar optimizer are present in each channel.

The first projection polynomial $`D_1`$ vanishes at $x$ modulo $p$. Its coefficient row on that channel fits and lies in the saturated optimizer. Also $`\mathcal H(V_{D_1})\le\mathcal H(W)`$ by the [coordinate projection bound (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels). At width $n$ its height can only decrease by dropping generators of the remainder zonotope. Thus $`D_1`$ belongs to the [common family (8)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#a-single-factor-chosen-before-testing-the-dilates), since $`2S+O(\epsilon)+k\ln3<\tfrac12\ln p`$ for small $s$. In particular the fixed marked factor $P$ defining $K$ divides $`D_1`$. We also have $`\mathcal H(V_{D})\ge S-k\ln 2`$ at $`D=\mathop{\mathrm{lcm}}_i D_i`$ by the unit cell argument there, since $D(x)=0$.

On either pair of channels the projection of $W$ is contained in the orthogonal complement of the pair optimizer by weighted submodularity. At this width the [marked graph proof (6)–(7)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#reading-every-marked-component-of-this-relation) applies unchanged to both pair optimizers. In fact the proof only used padding by $O(k)$ sites to a consecutive equality. Each projected pair contains $P$ on its first channel. Neither pair optimizer's orthogonal complement has a pure $P$ component since the pair log count is at most $`2S-C e_0`$. The $P$-primary components of these orthogonal complements are graphs, restricting on $`V_P`$ to the two fixed lifts by the [uniqueness test (11)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#lifting-equations-among-the-multipliers).

It follows that the $P$-primary part of $W$ projects isomorphically onto the $P$-primary part of its first projection. The other two projections on this part have no larger multiplicity. Reorder to put the first channel last and apply (5) with just $P$, dropping its multiplicity above one. This proves (7).

## Coloring bounded joint heights

Here is a general finite coding fact. For a number field $K$ of degree $d$ and $L\ge0$, color its elements so that distinct elements with $`H_K(1,y,z)\le L`$ have distinct colors. We need at most

~~~math
                             16^d e^L                                \tag{8}
~~~

colors. Choose a rational prime $l$ with $`2 e^{L/d}<l\le4 e^{L/d}`$ by Bertrand's postulate applied to the integer part of the lower endpoint. For each prime ideal $\mathfrak p$ over $l$, choose a local uniformizer $`\pi_{\mathfrak p}`$. Record

~~~math
   a_{\mathfrak p}=\max(0,-\mathop{\mathrm{ord}}_{\mathfrak p} y),\qquad
   \pi_{\mathfrak p}^{a_{\mathfrak p}}y
          \bmod l\mathcal O_{K,\mathfrak p}.
~~~

Use zero for the exponent at $y=0$. Only elements with $`H_K(1,y)\le L`$ have to be considered. Their exponent sums are at most $L/\ln l\le d$, so there are at most $\binom{2d}{d}\le4^d$ exponent profiles. The residues have at most $l^d$ possibilities by the ideal norm of $`l\mathcal O_K`$, with ramification included. The remaining vertices may reuse any color.

If $y,z$ have the same code, the quotient

~~~math
               \frac{|y-z|_v}{\max(1,|y|_v,|z|_v)}
~~~

is at most $`|l|_v`$ at each $v\mid l$ by equality of both recorded data. At the other finite places it is at most one, and at the infinite places at most two. For distinct elements the product formula therefore gives

~~~math
                1\le 2^d l^{-d}\exp H_K(1,y,z),
~~~

impossible for a joint height at most $L$. This proves (8).

Use $L=T+O(\epsilon)$ with the upper error in (7), assigning one extra color to zero. Isolated vertices can reuse any color. As $1\le d\le k\le\epsilon$, the result is (2). A clique on $Y$ needs $`|Y|`$ colors, proving (3) by taking the edge threshold to be the maximum excess over $S$ on $Y$, or using the cutoff directly if that maximum is too large.

## Consequence at a possible failure of growth

At the [stable endpoints (11)](the-shift-of-an-overlap-at-every-short-scale.md#endpoints-with-arbitrarily-small-relative-losses-over-three-doublings) under failure, write $h$ for the indicated reference delay and $`b=\ln|(A-A)\cap x^{-n}(A-A)|`$. There $s\to0$, $b/S\to0$ and $`F_h\sim hb/n`$ in the notation of the [angular test (16)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#a-finite-sufficient-inequality-with-a-choice-of-delay). Take $\beta$ for the mesh sufficiently small compared with $\rho$.

By partitioning $[0,n)$ into $n/h$ intervals, $`S_h\ge hs`$. Thus (4) and the [ordinary increment estimate (7)](localizing-the-gap-cost-for-short-delays.md#the-two-line-counts) give

~~~math
                     J_h\ge(1-o(1))\,hb/n .                            \tag{9}
~~~

In particular a fixed fractional upper saving on this extra growth at every such endpoint would suffice. The two coefficients witnessing (9) can be **ordinary binary words** from the first $h$ positions. Restricting them to individual powers would give $`J_h=O(s^\rho Z)`$ as an upper bound since the three sets would all lie on the same interval of length $n+h$. The result does not exclude (9).
