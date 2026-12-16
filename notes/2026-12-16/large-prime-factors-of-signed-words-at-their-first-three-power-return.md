# Large prime factors of signed words at their first three-power return

Fix a nontorsion algebraic unit $\alpha$, with monic minimal polynomial $P$, degree $d$ and logarithmic Mahler measure $0<H<(\ln2)/3$. Let $j=3^k$ and choose the signs $e_i$ independently and fairly. Put
~~~math
 R_j(T)=\sum_{i=0}^{j-1}e_i T^i,\qquad Z_j=|\operatorname{Res}(P,R_j)|,
 \qquad L_j=\frac{\ln P^+(Z_j)}{jH},
~~~
where $P^+$ denotes the largest rational prime factor and $P^+(1)=1$. Write $I(s)=v\operatorname{arctanh}(v)-s$ for $v=\sqrt{1-e^{-2s}}$. Then $Z_j$ is always positive. For every fixed pair of real numbers satisfying
~~~math
              \frac12<a<b<\frac{I(2H)}{2H},
 \qquad \lim_{k\to\infty}\Pr\{a\le L_{3^k}\le b\}=\ln(b/a).          \tag{1}
~~~
In particular the interval $[13/25,16/25]$ works throughout the stated measure range, with limit $\ln(16/13)>1/5$. One can additionally require that the prime factor $p$ admits a common root $x$ of $P$ and $R_j$ in $\mathbb F_p$ with multiplicative order larger than $\sqrt p/f(p)$ for any prescribed $f(p)\to\infty$. In the event in (1), the common root is unique for all sufficiently large $j$, and its first power-of-three width with odd binary support is exactly $j$. Thus the same prime detects the *least* level of the corresponding three-power section. [Conductor of the section](the-least-modular-level-detected-by-the-parity-of-ordinary-binary-supports.md#the-exact-section-from-the-support-counts)

The Gaussian estimate improves the allowed upper endpoint $b$ to $0.9135$ throughout this whole measure range. Sending $a\downarrow1/2$ and $b\uparrow0.9135$ therefore gives
~~~math
     \liminf_{k\to\infty}\Pr\{P^+(Z_{3^k})>e^{3^kH/2}\}
                  \ \ge\ \ln(1.827)>3/5 .
~~~
The same lower bound holds if the prime must detect the exact three-power level at a root of the indicated large order. [Two-strip Gaussian rate and its universal constant](the-abel-harmonics-of-the-prime-average-of-modular-levels.md#a-bound-on-the-discrepancy-in-all-signatures)

This gives an equivalent signed-word problem. Find $c>0$ such that for each fixed $P$ in the stated range, at every sufficiently large power-of-three length $j$, **at least three fifths** of the $2^j$ sign words have a resultant with a prime divisor at least $e^{cj}$. A positive gap $H\ge h>0$ gives this statement by the preceding bound, with $c=h/2$. In the other direction $Z_j\le j^d e^{(j-1)H}$ implies $H\ge c$, even if just one such word exists at arbitrarily large lengths for each $P$. Units above the stated range already have a positive lower bound. The onset in $j$ may depend on $P$. Formula (1) locates prime divisors on the scale $jH$ and leaves the positive absolute scale $cj$ open.

## The norm and the first return

Write $K=\mathbb Q(\alpha)$ and $\bar P=P\bmod 2$. At a power-of-three length a signed native zero would imply that $(T-1)\bar P$ divides $T^j-1$. The order $t$ of $T$ modulo $(T-1)\bar P$ would then be a power $3^h>1$. This squarefree modulus has a root of exact order $t$, since the least common multiple of its root orders is $t$. Thus $d\ge\operatorname{ord}_{3^h}(2)=2t/3$. Also $\alpha^t-1$ and $\alpha^t+1$ both belong to $2\mathbb Z[\alpha]$. Their product has nonzero absolute norm at least $4^d$ and at most $2^d e^{2tH}$, implying $H\ge(\ln2)/3$. This contradicts the hypothesis. The archimedean estimate
~~~math
              1\le Z_j=|N_{K/\mathbb Q} R_j(\alpha)|
                           \le j^d e^{(j-1)H}                            \tag{2}
~~~
follows by multiplying the bounds $j\max(1,|z|)^{j-1}$ at the conjugates.

Every prime in the band $[e^{ajH},e^{bjH}]$ exceeds the square root of the upper bound in (2) for all sufficiently large $j$. When one divides $Z_j$, it is the largest prime divisor and has exponent one. There is precisely one prime ideal above it dividing $R_j(\alpha)$, of residue degree one. All primes under discussion eventually avoid the fixed order index and discriminant, so this is exactly one common root in $\mathbb F_p$. A signed return at an earlier power of three would give an integer norm at most $j^d e^{jH/3}<p$, contradicted by (2) at that shorter width. Reflection of the binary support in its midpoint identifies odd cardinality with a signed return.

## Averaging over all degree-one prime ideals

Take the first dyadic $s$ for which $s/[K:\mathbb Q(\alpha^s)]=2$, write $e=s/2$ and $\beta=\alpha^s$. Such an $s$ exists because the ratio starts at one, stays fixed or doubles at each step, and tends to infinity. The log measure of $\beta$ is $2H$. Split each period of $s$ positions into two strips of $e$ consecutive positions. On each strip the $e$ residue classes modulo $s$ contribute independent $\beta$-words in linearly independent coordinates over $\mathbb Q(\beta)$, up to a common scalar. Each class has $j/s+O(1)$ sites. The native largest atom at length $l$ is at most $e^{-l I(2H)}$, and hence so is the fair collision probability. Changing binary digits to signs preserves collision probabilities. The collision probability of each strip is therefore at most $\exp(-jI(2H)/2+O_P(1))$. [Native atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For all degree-one prime ideals $\mathfrak p$ with $X\le N\mathfrak p<2X$, the sum of the absolute errors in their divisibility probabilities satisfies
~~~math
 \sum_{\mathfrak p}
   \left|\Pr(R_j(\alpha)\in\mathfrak p)-\frac1{N\mathfrak p}\right|
 \ll_P \left(X+\frac{j^d e^{jH}}{X}\right)e^{-j I(2H)/2}.            \tag{3}
~~~
Indeed Fourier inversion bounds the left by $1/X$ times the sum over these ideals and their nontrivial additive characters of the product of the two strip transforms in absolute value. Cauchy–Schwarz separates the strips. The rectangular additive large sieve bounds each sum of squared transforms by its native collision probability times $O_K(X^2+V)$. The strip is supported on algebraic integers in a rectangle of volume parameter $V\le j^d e^{jH}$, counting both dimensions of each complex place. [Rectangular large sieve and proof by frequency separation](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#a-rectangular-additive-large-sieve)

On all $O_P(j)$ dyads meeting the band, (3) decays exponentially in $j$. Indeed $bH<I(2H)/2$ and $(1-a)H<I(2H)/2$. By Mertens' theorem for prime ideals, the sum of their reciprocals over the band tends to $\ln(b/a)$. The omitted ideals of residue degree at least two have a convergent reciprocal sum. By (2) the divisibility events being summed are disjoint, which proves (1). For the numerical interval use $I'(s)=e^{-2s}\operatorname{arctanh}(v)/v\ge e^{-2s}$. Thus $I(2H)/(2H)\ge(1-e^{-4H})/(4H)>16/25$ throughout the range. [Number-field Mertens theorem](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/explicit-mertens-theorems-for-number-fields/969F21CD6A8BA66944D9CF1A99A8AC80)

For the order claim, on a dyad use $U=\sqrt{2X}/\inf_{X\le p<2X} f(p)$. Every prime for which any reduction root has order at most $U$ divides $\prod_{1\le i\le U}N_{K/\mathbb Q}(\alpha^i-1)$. The logarithm of its absolute value is $O_P(U+U^2)$, so these primes have harmonic mass $O_P((U+U^2)/(X\ln X))$. Summation over dyads in the band gives $o_P(1)$. The absolute error bound (3) also applies to the restricted list, proving the same probability limit with the order condition.

## A wider band for the ordinary fair word

For sufficiently small $H$ one may use any $1/2<a<b<1-Ce^{-c/H}$ in (1), with absolute constants $C,c>0$. The following form of the averaging argument will also be used for several primes at once. Choose a dyadic $s$ with $r=s/[K:\mathbb Q(\alpha^s)]$ such that $(\ln2)/2\le rH\le\ln2$, and set $e=s/r$, $m=r/2$. Split each period into $r$ strips of $e$ positions. The $m$-fold convolution of each strip law has collision probability at most
~~~math
               \exp\{-jH(1-Ce^{-c/H})+O_P(1)\}.                       \tag{4}
~~~
Indeed in each of its $e$ independent coordinates the log collision cost per digit is at least $rH-O(e^{-c_0m})$ for the unit $\alpha^s$. Each coordinate has $j/s+O(1)$ digits. This is the Gaussian collision estimate at variance $m/2$ in the source below. For signs the convolution is an affine image of the binary convolution, with the same collision probability. Hölder's inequality over the primes and characters with exponent $r=2m$ now replaces the two-strip Cauchy–Schwarz inequality. The $2m$-th power of a strip transform is taken in absolute value and is the squared absolute transform of its $m$-fold convolution. Its rectangle volume parameter is $O_P(j^d e^{jH})$. This gives (3) with exponential rate $H(1-Ce^{-c/H})$, proving the wider-band assertion. [Convolution estimate (6) and disjoint-strip argument](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#full-coverage-from-two-independent-parts-of-the-same-word)
