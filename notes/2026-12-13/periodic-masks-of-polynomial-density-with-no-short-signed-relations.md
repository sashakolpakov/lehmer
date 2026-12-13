# Periodic masks of polynomial density with no short signed relations

Let $\alpha$ be any nontorsion algebraic unit, $d$ its degree and $H=\ln M(\alpha)$. For every integer $k\ge2$ there is a periodic set of exponents such that no nonzero signed relation on its powers has weight at most $k$, of density at least
```math
            \frac{1}{1+\min(64k^2,H^{-1})\ln k}.                             \tag{1}
```
In particular, for each $n$ a translate provides at least $n/(1+256t^2\ln(2t))$ of the original $n$ positions whose $t$-element subsets have distinct sums. This holds at every source and every width, also if signed terms of unequal positive and negative counts are tested. For large $k$ the absolute coefficient $64$ in (1) can be replaced by $2+o(1)$, uniformly in the sources. The bound uses a lower bound on the diameter of a sparse relation and an upper bound on its individual gaps. Its conclusion controls all bounded cardinalities simultaneously on the selected mask. [Fixed-cardinality criterion and transfer to cyclic groups](testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md)

## The two length bounds

Translate the first occupied site of a nonzero signed relation to zero, and let $E$ be its diameter. If its weight is $s\le k$, then its polynomial is a multiple of the minimal polynomial of $\alpha$ with largest coefficient magnitude one and sum of coefficient magnitudes $s$. The coefficient correlation bound gives
```math
             E\ge d,\qquad E\ge\frac{d}{64Hs^2}\ge\frac{d}{64Hk^2}.            \tag{2}
```
The same estimate gives $E\ge(1/2-o(1))d/(Hk^2)$ uniformly as $k\to\infty$. Indeed on a potentially violating sequence the parameter $EH/d$ would be $O(1/k^2)$, and the sharper coefficient ratio bound would give $1/k\le1/s\le(\sqrt2+o(1))\sqrt{EH/d}$. [Coefficient correlation estimate (1) and its small-parameter refinement](../../solved-conjectures/research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md)

If the relation is primitive, the gap $g$ between any consecutive pair of its sites satisfies
```math
                             g H\le d\ln k.                                   \tag{3}
```
To see this, let $a$ be the final site on the left and $b=a+g$ the first on the right. Divide the signed sum on the right by $\alpha^b$. It is a nonzero algebraic integer by primitivity. At a conjugate of modulus at most one its absolute value is at most $k$ from the right-hand sum. At a conjugate $z$ of modulus greater than one use the negative of the left-hand sum divided by $z^b$, giving at most $k|z|^{-g}$. The absolute algebraic norm is at least one, proving (3). [Individual gap norm bound](testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md#why-testing-a-typical-subset-misses-large-fibers)

## Periodic blocks and a simultaneous coloring

Keep blocks of $w$ consecutive integer positions followed by $v$ omitted positions, where
```math
       w=\max\!\left(d,\left\lceil\frac{d}{64Hk^2}\right\rceil\right),
       \qquad v=\left\lfloor\frac{d\ln k}{H}\right\rfloor .
```
A signed return of weight at most $k$ contains a primitive subreturn of weight at most $k$. That primitive part cannot fit inside a kept block, whose diameter $w-1$ is strictly below the lower bound in (2). It cannot meet two kept blocks either, since consecutive occupied positions on opposite sides of an omitted block are at least $v+1$ apart. This contradicts (3). The density $w/(w+v)$ gives (1). Averaging translates of the mask over one period proves the finite-window assertion. Subtracting two different $t$-element subsets would give a nonzero signed return of weight at most $2t$.

One can also partition **all** integers into at most $1+\lceil\min(64k^2,H^{-1})\ln k\rceil$ such masks. Partition into consecutive blocks of width $w$, and color the blocks cyclically with $1+\lceil v/w\rceil$ colors. Two blocks of the same color have at least $v$ intervening positions. Using the sharper version of (2) throughout gives the stated asymptotic improvement. For sources with $H\ge\eta>0$, the native binary dissociation theorem gives a further lower bound for the density attainable in every finite interval, uniform in $k$, of $\tfrac1{10}\min(1,\eta/(2\ln64))$. [Uniform native dissociation as a function of Mahler measure](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

At primes outside $X^{o(1)}$ exceptions in the dyad $X=2^{n-1}<p<2X$, all signed zero patterns of weight at most $k=o(n)$ at a given mark coincide with those at a single algebraic source if there is any such pattern. At orders above $2n^2$ the source is automatically nontorsion. The cutoff $n^{1-o(1)}$ requires a further relative-density-zero deletion to exclude marked cyclotomic factors. Consequently (1) with the universal $64k^2$ bound and the stated coloring both transfer to the entire original finite window, simultaneously at all eligible marks. This gives a polynomially decreasing density for growing cardinalities. A positive lower bound independent of the growing cardinality would prove the Mahler gap. [Simultaneous sparse lift](testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md#all-sparse-equalities-lift-at-the-same-mark) · [Order cutoff](the-order-cutoff-for-full-width-primitive-relation-counts.md)

## Three-element sums at a unit of small measure

There are absolute constants $H_0,C>0$ such that every nontorsion unit with $0<H<H_0$ admits a periodic mask of density at least $3/4-CH$ on which all subsets of at most three sites have distinct sums. The bound is uniform in the signature and the length of the window after translating the mask. At a source without a signed relation on six or fewer distinct sites, take every position.

Indeed the small-measure sparse-factor results exclude all signed words on at most five sites. Every signed six-site return is a pair of disjoint packets $`A(T)+\epsilon T^m A^*(T)`$ with $A$ a signed trinomial of degree $D_A<m/40$. All returns of coefficient cost at most six give at most two normalized shapes. For two six-site shapes, their lags $m$ coincide and their left packets, with a common scale $h>0$, have either the supports $`h\{0,1,3\},h\{0,4,5\}`$ or the supports $`h\{0,2,3\},h\{0,1,5\}`$. Each packet in either pair contains two positions at distance $h$. The same holds for each reflected packet. With one six-site shape, take any positive distance between two sites in its left packet, which again works in its reflection. Relations involving a coefficient of magnitude two cannot be the signed difference of ordinary subsets and impose no further restrictions here. [Catalogue and explicit packet supports](../2026-12-09/which-six-term-returns-can-coexist-at-one-prime.md) · [Earlier half-density construction for the Salem case](../2026-12-09/how-many-triple-collisions-a-salem-number-near-one-can-have.md#the-positive-layer-and-a-mask-of-density-one-half)

Let $D$ be the largest packet degree of the six-site shapes. The end-triple estimate gives $D\le35d$. For a shape attaining this maximum, (2) gives $m+D\ge d/(64\cdot36H)$. Since $m>40D$, it follows that $D/m=O(H)$ with an absolute constant. [End-triple degree bound](../../solved-conjectures/research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md)

Keep every position of each even-indexed slab $[jm,(j+1)m)$. In each odd-indexed slab retain only the first $m-D$ positions as candidates. Split these according to the parity of $\lfloor(i-jm)/h\rfloor$ and use the larger class, with the same choice on every odd slab. This class has at least $(m-D)/2$ sites and never contains two at distance $h$. Every forbidden translate has packet starts $u,u+m$ in slabs of opposite parity. If the start in the odd slab is retained, its entire packet lies in that slab, where the required pair at distance $h$ cannot both be retained. The resulting mask has period $2m$ and density at least $1/2+(m-D)/(4m)=3/4-O(H)$. Any collision between distinct subsets of size at most three would give one of the excluded signed words upon cancellation.
