# How many primes can fail the product test at three ordinary widths?

Put $n=\lceil\log_2p\rceil$ and let $Y_t=|S_t(x)|$ count the ordinary subset sums of the first $t$ powers of $x\in\mathbb F_p^\times$. For a nontorsion algebraic unit $\alpha$, write $s(\alpha)=\lim_{t\to\infty}t^{-1}\ln|S_t(\alpha)|$ and let $`s_*`$ be the infimum of these rates. If $`6s_*\ge\ln2`$, at most $O(X^{0.6415})$ primes in $X<p\le2X$ admit an $x$ of order greater than $2n^2$ with

```math
                        Y_nY_{2n}Y_{3n}\lt p .
```

The estimate includes $`6s_*=\ln2`$. Unconditionally, outside the same number of primes, every violating $x$ is a root modulo $p$ of the minimal polynomial of a nontorsion unit $\alpha$ of degree at most $n$ and log Mahler measure at most $4$, with

```math
                s(\alpha)\le\frac{\ln p-3\ln2+o(1)}{6n-3}.             \tag{1}
```

The error is uniform in the prime and multiplier on the dyad. Thus the exception estimate also applies when the finite list of possible sources at the given width has no unit satisfying (1). [Three-width threshold](a-triangular-product-of-ordinary-subset-counts-at-the-same-prime.md#what-a-fixed-number-of-factors-would-establish)

In particular every such violation outside the exceptional set gives an irreducible reciprocal polynomial of even degree, with root $x$ modulo $p$ and Mahler measure strictly between $1$ and $2^{1/6}\exp(0.00000084)<1.122462992$. Indeed (1) puts the support rate strictly below $(\ln2)/6$ for all sufficiently large $p$. The Gaussian interval estimate gives the stated upper bound on the measure. Smyth's lower bound for nonreciprocal units then forces reciprocity, and inversion pairs up the conjugates since the unit is nontorsion. In the other direction, any fixed nontorsion unit of measure below $2^{1/6}$ gives violations on a positive proportion of primes in each sufficiently large dyad. [Support-to-measure bound](three-ordinary-subset-counts-at-every-reduction-of-a-short-signed-relation.md#converting-the-support-threshold-to-a-measure-threshold) · [Smyth's nonreciprocal theorem](https://doi.org/10.1112/blms/3.2.169) · [Reduction of a fixed source](a-triangular-product-of-ordinary-subset-counts-at-the-same-prime.md#what-a-fixed-number-of-factors-would-establish)

## A growing support or an algebraic source at the same multiplier

Write $Q=\ln p$. For a length $b\le n$, an even positive integer $L$, and a real $T\ge2$, put

```math
       g^2=\frac{\pi L^2}{8T},\qquad
       e^w=\frac{\sqrt\pi L}{4\sqrt e\,T}.
```

If $w>2Q/b$, either $|L S_b(x)|\ge p\exp(-8b e^{-T})$, or a primitive irreducible polynomial $P$ of degree less than $b/2$ vanishes at $x$ and satisfies $\ln M(P)<Q/b$. Here $L S_b$ uses digits from zero to $L$. To check the parameters, use the stable filtration at cutoff $w$ on each prefix lattice of modular relations. At a prefix of length $v\le b$ with no slopes above $w$, the whole lattice has determinant $p$. The Gaussian digit estimate there gives log support at least $Q-8v e^{-T}$. Indeed $g^2/(2e^{1+2w})=\pi L^2/(8g^2)=T$. These terms control the low lattice mass and the probability lost in restricting all digits to the centered interval, respectively. Zero padding gives the asserted bound at $b$. If every prefix has positive rank above the cutoff, the last equal pair of ranks gives $0<k<b/2$ and a primitive marked polynomial of log measure $H$ with $Q>(b-2k)H+wk$. Thus $H<Q/b$, and an irreducible marked factor inherits this bound. This uses the determinant at the equal pair and the full-lattice case of the Gaussian estimate, so it works at the displayed $w$ even when $w-\ln((1-e^{-1/(2e)})^{-1})-2Q/b$ is negative. [Gaussian estimate, equation (4)](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure) · [Equal-pair determinant, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Set $y_t=Q^{-1}\ln Y_t$. Plünnecke's inequality with base set $S_a(x)$ and summand $x^a S_b(x)$ gives

```math
           |L S_b(x)|\le Y_a (Y_{a+b}/Y_a)^L .
```

Indeed their sum is $S_{a+b}(x)$, and division by $x^a$ preserves the size of the iterated summand. In the large-support case this implies

```math
        y_{a+b}\ge (1-1/L)y_a+\frac{1-8(b/Q)e^{-T}}{L}.                \tag{2}
```

This use of one summand allows the base set to have a different width. [Plünnecke's inequality, Theorem 1.1](https://arxiv.org/pdf/0810.1488#page=1)

Set $m=\lfloor n/3\rfloor$. Use two choices of parameters.

| $b$ | $L$ | $T$ | $w$ to five decimals | Limit of $1-8(b/Q)e^{-T}$ |
| --- | ---: | ---: | ---: | ---: |
| $n$ | 68 | 4.56 | 1.38826 | $\tau_1=1-8 e^{-4.56}/\ln2$ |
| $n-m$ | 124 | 4.15 | 2.08324 | $\tau_0=1-16 e^{-4.15}/(3\ln2)$ |

The two cutoffs strictly exceed $2\ln2$ and $3\ln2$, respectively, which are the limits of $2Q/b$. Either polynomial alternative already provides a source with log measure below $4$. Its marked factor is noncyclotomic, since the order divides a cyclotomic conductor and $\varphi(\mathop{\rm ord}_p x)\ge\sqrt{\mathop{\rm ord}_p x/2}>n$. An irreducible factor with a nonunit leading or constant coefficient is allowed at this stage.

If both large-support alternatives hold, set $u=67/68$. Use (2) first with $a=n,2n$ and $b=n$. A violating product gives $y_n+y_{2n}+y_{3n}<1$, so

```math
          y_n\le A_1+o(1),\qquad
          A_1=\frac{1-(2-u-u^2)\tau_1}{1+u+u^2}<0.32523 .
```

Using (2) once more with $a=m$ and $b=n-m$ gives

```math
       y_m\le A_0+o(1),\qquad
       A_0=\frac{124 A_1-\tau_0}{123},\qquad
       0.64144<2A_0<0.64146 .                                         \tag{3}
```

## The cost of finding the first bounded-measure source

Consider a violation with no marked noncyclotomic primitive irreducible of log measure at most $4$ and degree at most $n$. Draw two independent differences $W,W'$ of pairs of independent fair binary words of width $m$. For either draw the probability of a nonidentically zero return at $x$ is at least $Y_m^{-1}-2^{-m}$ by Cauchy–Schwarz. By (3) this is at least $p^{-A_0-o(1)}$, since $m/n\to1/3>A_0$.

Trim each nonzero returning difference and assign it one marked monic irreducible factor, with the leading sign normalized. Trimming makes both ends units, and the order excludes cyclotomic factors. For every individual possible factor $P$ the unconditional probability it divides $W$ is at most $\exp[-m I(4)]$. Here the native maximal-atom estimate uses $H=\ln M(P)>4$, $I$ increasing and

```math
         I(H)=v\mathop{\rm arctanh}(v)-H,\qquad
         v=\sqrt{1-e^{-2H}},\qquad
         I(4)/(3\ln2)>0.33>A_0 .
```

The native collision probability is at most the largest native atom. Thus each individual assignment has conditional probability $o(1)$ given a nonzero return at $x$. Two independent such returns have distinct assignments with conditional probability $1-o(1)$. [Native maximal-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For fixed draws, distinct assigned factors have a nonzero integral resultant divisible by $p$. There are at most $m^2$ candidate pairs of factors of the two trimmed words. Each has degree at most $m$ and measure at most $\sqrt m$ by Jensen and Parseval. The product formula for the resultant gives log magnitude $O(m^2+m\ln m)$ by bounding each root difference by $2\max(1,|z|)\max(1,|z'|)$. Hence only polynomially many dyadic primes can witness the event for fixed draws. For each prime admitting a violating multiplier without a source in this catalogue, choose one such multiplier before drawing the words, and sum the preceding probability lower bound. There are only $O(1)$ possible widths on the dyad, so these primes number at most $X^{2A_0+o(1)}$. [Two-draw sieve for a marked factor](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

## Truncating the three comparisons

Take all primitive irreducible polynomials of positive leading coefficient, degree at most the largest $n$ on the dyad, and measure at most $e^4$. There are $X^{o(1)}$ by the bounded-measure polynomial count. For a root $\alpha$ of each polynomial and for $j=1,2,3$, choose one ordinary representative from each of

```math
        R_j=\min\left(|S_{jn}(\alpha)|,\ \left\lceil2\,2^{jn/6}\right\rceil\right)
```

distinct native values, before examining reducing primes. For a nonzero difference $W(\alpha)$ of two selected representatives the resultant $\mathrm{Res}(P,W)$ is nonzero and has log magnitude at most $\deg(P)\ln(jn)+(jn-1)\ln M(P)$. This formula includes nonmonic $P$ by the leading-coefficient factor in the resultant. Thus only $O(\ln(2n))$ dyadic primes can identify this pair at any reducing root.

For the uniform law on the $R_j$ representatives, let $D_p$ be the maximum over reducing roots of its modular collision probability in excess of $1/R_j$, or zero if there is no root. Bounding it by the probability that a distinct pair agrees at some root gives $\sum_p D_p=O(\ln(2n))$. The primes with $D_p>1/(nR_j)$ number $O(nR_j\ln(2n))$ for this list. Union over the three widths and the polynomial catalogue costs $X^{1/2+o(1)}$ because $R_j\le 2^{jn/6+O(1)}$. At each remaining compatible root, Cauchy–Schwarz gives $Y_{jn}\ge R_j/(1+1/n)$. [Bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Prime divisor comparison for uniform representatives](when-one-prime-residue-still-identifies-an-ordinary-subset-sum.md#a-single-set-of-primes-for-all-the-sources-and-widths)

Write $\sigma=(\ln2)/6$. A nonunit source has $2^{jn}$ native endpoints, since a signed collision trimmed at both ends can only have unit factors. Such a source forces the product above $p$ by the three truncation bounds. For a unit, let $v=\min(s(\alpha),\sigma)$. The shared-digit estimate gives $|S_{jn}(\alpha)|\ge 2\exp((jn-1)s(\alpha))$. Each truncation cap is at least $2\exp((jn-1)v)$ as well. Hence a violation implies

```math
        3\ln2+(6n-3)v < Q+3\ln(1+1/n).
```

The choice $v=\sigma$ makes the left side $n\ln2+\tfrac52\ln2>Q+3\ln(1+1/n)$ for large $n$. It follows that $v=s(\alpha)<\sigma$, and the last display gives (1). The two sieves together cost $X^{2A_0+o(1)}+X^{1/2+o(1)}=O(X^{0.6415})$ primes. [Shared-digit lower bound](../../solved-conjectures/research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md)
