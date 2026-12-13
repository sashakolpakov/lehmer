# The polynomial of all failing weighted power masks

At a nonzero element $z$ of a field let $D_a(z)$ be the largest size of a subset of positions $0,\ldots,a-1$ on which every fiber of the power sum has nonempty weight at most one. Each nonempty subset $S$ contributes $2^{-|S|}$ to the fiber of its sum, including the fiber at zero. The empty subset contributes zero. For integers $0\le k<a$ define $G_{a,k}$ as the product, taken once each, of the minimal polynomials of all nontorsion algebraic units $\alpha$ such that $D_a(\alpha)\le k$. An empty product is one. This polynomial is finite. The first $k+1$ positions have a collision, so its factors divide signed words of degree at most $k$. The test is identical at every algebraic conjugate.

**Lehmer's conjecture is equivalent to each of the following tests.** In each test some fixed $0<\delta<1/12$ must work. Put $G_a=G_{a,\lfloor\delta a\rfloor}$ and let $\nu(G)$ be the number of distinct irreducible factors. It suffices to have any one of
```math
 \liminf_{a\to\infty}\frac{\nu(G_a)}{a}=0,\qquad
 \liminf_{a\to\infty}\frac{\deg G_a}{a^2}=0,\qquad
 \liminf_{a\to\infty}\frac{\ln M(G_a)}a=0.                              \tag{1}
```
Here $M$ is Mahler measure. At the prescribed prime-field width, a single reduction of $G_a$ detects all failing multipliers. The currently available upper bound on its size is given in (3) below.

## What a counterexample forces into the polynomial

A positive uniform logarithmic Mahler gap gives $D_a(\alpha)\ge\delta_0a$ at every nontorsion unit for some $\delta_0>0$, by the native dissociation estimate. Choose $\delta<\min(\delta_0,1/12)$ and every $G_a$ equals one. [Extraction estimate and proof](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#proof-of-the-extraction-estimate-from-the-supplied-manuscript) · [Native dissociation at every width](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

For any $m\ge2$, $0\le k<m$ and $j\ge1$, a native root $\alpha$ with $D_m(\alpha)\le k$ gives
```math
    D_A(\beta)\le (k/m)A+(1-k/m)j(m-1)\qquad (\beta^j=\alpha).
```
Partition the first $A$ positions by index modulo $j$, then split each list into complete blocks of $m$ positions and a remainder. Each block reads the first $m$ powers of $\alpha$ times a common nonzero scalar. A passing mask uses at most $k$ sites in each block, since even one failing submask already violates the nonempty cap. At most $j(m-1)$ sites remain. Thus $G_{m,k}(T^j)$ divides the catalogue at width $A$ with the integer part of the displayed allowance, whenever the allowance is below $A$. The least common multiple of the divisors from all permitted $j$ divides it as well.

In particular fix any irreducible factor $f$ in $G_{m,k}$. Its polynomials $f(T^j)$ are squarefree, and distinct indices give coprime polynomials because every root has absolute logarithmic Weil height $h(\alpha)/j>0$. At width $A=mb$ there are no remainders for $j\mid b$. Hence
```math
           \prod_{j\mid b} f(T^j)\mid G_{mb,kb}(T),\qquad
           \deg G_{mb,kb}\ge(\deg f)\sum_{j\mid b}j .
```
This conclusion works at the original density $k/m$ itself. For instance, for $b$ the product of the primes up to $y$, the degree divided by $mb$ grows without bound, since $\prod_{q\le y,\ q\ {\rm prime}}(1+1/q)$ diverges.

At any density $k/m<\delta<1$, choose $0<c<1$ so that $k/m+(1-k/m)c(m-1)<\delta$. The same bound now yields, at **every sufficiently large width**,
```math
           \prod_{j=1}^{\lfloor cA\rfloor} f(T^j)
                    \mid G_{A,\lfloor\delta A\rfloor}(T).                \tag{2}
```
Each index contributes at least one new irreducible factor, degree $j\deg f$ and log Mahler measure $\ln M(f)>0$.

If Lehmer's gap fails, every fixed $0<\delta<1/12$ admits the requisite finite witness. Choose a nontorsion unit $\alpha$ of degree $d$ with $H=\ln M(\alpha)<\delta\ln(3/2)$. At $m$ consecutive powers there are at most $(6m)^d e^{(m-1)H}$ distinct subset sums. Put each embedding coordinate in intervals of length at most $1/2$, using two real coordinates for a complex place. At a conjugate $z$ the coordinates have magnitude at most $m\max(1,|z|)^{m-1}$. Distinct sums cannot share a box, since their nonzero algebraic integer difference would have modulus less than one at all embeddings. The total nonempty weight on a passing mask is $(3/2)^{|J|}-1$ and cannot exceed the support size. Thus $\limsup_m D_m(\alpha)/m\le H/\ln(3/2)<\delta$. Take $k=D_m(\alpha)$ at a width with $k/m<\delta$. Summing the contributions in (2) proves all three converses in (1).

## Degree of the catalogue from failure on every large mask

There is an absolute $q_0>0$ such that for $1\le k\le q_0 a$, with $L=\ln(a/k)$,
```math
  \ln(1+\deg G_{a,k})
       \ll 1+\frac{k^2}{a\ln(2k)}\sqrt{L\ln(2+L)}.                    \tag{3}
```
For any factor, write $d$ for its degree and $H$ for its log measure. The first $d$ powers are independent and the extraction estimate gives $d\le k$, $H\le12(\ln2)k/a$. To use the failure of all large masks, choose the lexicographically first binary word representing each distinct endpoint. If these representatives shatter a set of positions, all its subset sums are distinct, since a collision on the positions would permit swapping the later pattern for the earlier one in a representative. Hence the dimension in the Sauer–Shelah lemma is at most $k$. The number of endpoints is at most $\sum_{j=0}^k\binom aj\le(ea/k)^k$. Minus the log largest fair binary atom is therefore at most $k\ln(ea/k)$. [Canonical representatives and the Sauer bound](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#testing-a-largest-native-dissociated-set)

For all nontorsion units that atom exponent is at least a constant times $d v^{3/2}/\sqrt{\ln v}$ when $v=\ln(a/d)$ is sufficiently large. Since $v\ge L$, taking $q_0$ small gives $d\ll k\sqrt{\ln(2+L)/L}$. The height-sensitive census for degree at most $d$ and log measure at most $u\le1$ has logarithmic size $O(u\ln(e/u)d/\ln(2d)+d^{11/16}\sqrt{\ln(2d)})$. Apply it with $u=12(\ln 2)k/a$ and the largest actual degree $d$ in the catalogue. Voutier's bound $u\ge H>2/(\ln(3d))^3$ at a contributing degree absorbs the residual and the extra factor $d$ for counting roots. It also implies $L\le O(1)+3\ln\ln(3k)$, so the log of the upper degree cutoff is comparable to $\ln(2k)$ for large $k$. Substitution gives (3), including empty catalogues and bounded degrees by adjustment of the absolute constant. [Native binary atom bound](../../research/lehmer-mahler-measure/logarithmic-width-and-the-largest-binary-atom-of-an-algebraic-unit.md) · [Height-sensitive polynomial census](../../research/lehmer-mahler-measure/counting-polynomials-of-small-log-mahler-measure.md) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## One polynomial for all primes at the prescribed width

Let $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $k\le\delta a$ for fixed $\delta<1/12$. For every sufficiently large $p$, reducing $G_{a,k}$ gives a squarefree polynomial whose scalar roots are **exactly** the $x$ with multiplicative order at least $n$ and $D_a(x)\le k$.

For a failing eligible mark the finite resultant transfer gives a nontorsion unit factor with its exact partition of the binary cube. Conversely, at a reduction of any catalogue factor $f$, a nonvanishing signed word on the $a$ sites has an integral resultant of modulus at most $a^{\deg f}M(f)^{a-1}<p$. Thus all submask fibers transfer. Its reduced order $r$ satisfies $p\le 2^{\deg f} M(f)^r$. Since $\log_2 M(f)\le12\delta<1$ and $\deg f\le a$, this excludes $r<n$ for all sufficiently large $p$. Distinct catalogue factors have nonzero mutual resultants bounded by $2^{a^2}a^a<p$, using $M(f)\le\sqrt a$ from a short signed multiple. The difference-of-roots bound gives the same discriminant bound for each factor. Thus every reduction remains squarefree and no roots from separate factors coincide. [Every-prime exact lifting](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

The degree of $\gcd(G_{a,k},T^p-T)$ modulo $p$ counts all these marks. At each fixed $0<\delta\le q_0$, (3) gives $\deg G_{a,k}=n^{o(1)}$. Its full coefficient list also has $n^{o(1)}$ bits, since a monic polynomial of degree $D$ has coefficients at most $2^D M(G)$ in magnitude and $\ln M(G)\le12(\ln2)\delta D$. This representation applies at every prime with the same $a$. The upper bound (3) still exceeds the thresholds in (1).
