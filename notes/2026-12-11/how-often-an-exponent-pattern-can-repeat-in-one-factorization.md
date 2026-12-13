# How often an exponent pattern can repeat in one factorization

Write $`n=\lfloor\log_2p\rfloor`$ and $`h=n^{-1}\ln K`$, where $`K`$ counts the binary sums of the powers $`1,y,\ldots,y^{n-1}`$ at a prime and $`\mathrm{ord}_p(y)>p^{1/3}`$. A signed part is primitive if it sums to zero and none of its nonempty proper signed subwords does. Identify two signed exponent patterns if they agree after an affine change of the exponents with nonzero rational slope and a possible overall sign change. This identifies translations, all strides, and reversal. Equivalently normalize the least exponent to zero and the gcd of the remaining exponents to one, then identify a polynomial with its reversal and overall negative.

If Lehmer fails, there exist sequences of the original high-order prime multipliers with $`h\to0`$ and the following property. Fix $`\lambda\ge1`$, put $`D=\ln(1/h)`$, $`L=nh`$, $`S=2\lceil\lambda L/D\rceil`$, and $`c_\lambda=1-1/(2\lambda)`$. For each fixed $`0<\epsilon<c_\lambda/3`$, there is a single signed return occupying at least $`n-\lfloor n/\sqrt D\rfloor`$ sites which has at least

```math
         \exp\bigl[(c_\lambda-\epsilon-o(1))nD\bigr]                 \tag{1}
```

distinct ordered lists of affine patterns of disjoint primitive parts. Here the order is the deterministic extraction order below, and every part has at most $`S`$ sites. Each list is realized by a factorization of this same word with the following stronger property. For every $`s`$, no size-$`s`$ pattern appears again within the next $`B_s`$ size-$`s`$ parts, where

```math
       B_s=\left\lfloor h^{-(c_\lambda-2\epsilon)(s-1)}\right\rfloor .
```

Thus if a factorization has $`b_s`$ parts of size $`s`$, each pattern occurs at most $`1+b_s/(B_s+1)`$ times. When $`b_s\le B_s+1`$, all its size-$`s`$ parts have inequivalent affine patterns. In every such factorization at least $`(1-o(1))D/(2\lambda h)`$ pieces have pairwise inequivalent patterns. Formula (1) counts ordered lists. Different placements of those same ordered patterns contribute just once.

## Bounding the number of strides of a single pattern

Suppose first that there is a nontorsion algebraic unit $`\alpha`$ reducing to $`y`$ at a prime ideal over $`p`$, that all signed relations in the original window lift to this unit, and that $`H=\ln M(\alpha)\ge c h`$ for a fixed $`c>0`$. For a representative $`Q`$ of an affine pattern on $`s`$ sites, let $`J`$ be all positive strides $`j`$ for which $`Q(\alpha^j)=0`$. Write $`d=[\mathbb Q(\alpha):\mathbb Q]`$. The minimal polynomials of the powers $`\alpha^j`$ are distinct since their absolute Weil heights are distinct. Their product divides $`Q`$. Consequently

```math
     \sum_{j\in J}\frac{j H}{[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]}
            \le \ln M(Q)\le \tfrac12\ln s .                           \tag{2}
```

The left side adds the logarithmic measures of those distinct irreducibles. The right inequality follows by Parseval and the arithmetic-geometric mean inequality on the circle, since all nonzero coefficients are signs. Each field index is at most $`j`$, so $`|J|\le\ln(s)/(2H)`$. If the conjugates of $`\alpha`$ have pairwise nontorsion ratios, every index is one, giving the stronger $`|J|(|J|+1)H\le\ln s`$. At a fixed *last* exponent, each positive stride determines the translation. Allowing reversal and both overall signs gives at most $`2\ln(s)/H`$ realizations of one affine class at that site. [Landau's inequality](https://www.ams.org/proc/2007-135-01/S0002-9939-06-08454-1/S0002-9939-06-08454-1.pdf#page=2)

There is an alternative when $`\alpha`$ has a real conjugate. Each positive stride gives a different real root of $`Q`$, since a nonzero nontorsion real unit has absolute value different from one. Descartes' rule on the positive and negative real axes bounds the number by $`2(s-1)`$. Including reversal and overall sign costs a factor of four. Consequently all the conclusions hold on **any** slow sequence of primes having such a real lift for every signed collision, with no comparison between $`h`$ and $`H`$ required.

## Keeping many choices after removing repeated patterns

Use the natural order on the exponents. As long as at least $`m=\lfloor n/\sqrt D\rfloor`$ sites remain, choose a deterministic $`m`$-subset of them. Its layer estimate gives some deterministic site $`v`$ and arity $`s\le S`$ with at least $`a^{s-1}`$ oriented primitive returns inside that subset ending at $`v`$, where $`a=h^{-(c_\lambda-\epsilon)}`$. The minimum possible witnessing arity $`s_0`$ tends to infinity because each fixed arity has boundedly many completions through a prescribed site. [Induced-set layer estimate and bounded-arity completion](short-primitive-relations-forced-by-one-subset-sum-layer.md#the-arities-and-multiplicities-required-at-a-slow-prime-multiplier)

Retain a separate history for each arity. At a size-$`s`$ step, forbid the affine patterns seen in the last $`B_s`$ entries of that history. The number of forbidden returns through $`v`$ is at most $`B_s T_s`$, with $`T_s=2\ln(s)/H`$ in the first case and $`T_s=8(s-1)`$ in the real case. Uniformly over the possible arities, $`\ln(2+T_s)=o((s-1)D)`$, since $`s\ge s_0\to\infty`$ and in the first case $`H\ge ch`$. Thus $`B_sT_s\le a^{s-1}/2`$ for sufficiently large primes. Choose an allowed return uniformly, delete its occupied sites, and continue. Each occurrence of a pattern is now separated from the next by the prescribed number of size-$`s`$ steps.

In a terminal history with $`b`$ parts on $`t`$ sites, $`t\ge n-m`$ and $`b\le n/s_0=o(n)`$. Its probability is at most $`2^b a^{-(t-b)}`$. A single signed word therefore has at least $`\exp[(c_\lambda-\epsilon-o(1))nD]`$ such histories since there are at most $`3^n`$ words. For one ordered list of affine patterns with successive sizes $`s_i`$, each successive placement has at most $`T_{s_i}`$ possibilities, as the preceding placements determine the next pivot. Their product is $`\exp(o(nD))`$, uniformly by the bound on $`\ln(2+T_s)`$ and $`\sum s_i\le n`$. This proves (1). At a fixed terminal collection of parts, the extraction order is also recoverable inductively because exactly one of its parts contains the prescribed pivot.

For the count of inequivalent parts, $`b\ge(n-m)/S=(1-o(1))D/(2\lambda h)`$. Here $`L/D\to\infty`$ follows also from $`S\ge s_0\to\infty`$. The minimum $`B_s`$ over witnessing arities exceeds $`D/h`$ by a factor tending to infinity. The first $`\min(b,1+\min B_s)`$ parts of this history have mutually inequivalent patterns, proving the claim.

## Realizing the scale at the original prime window

Under failure of Lehmer choose successively nontorsion algebraic units of logarithmic measures $`H\to0`$. Fix one with $`H<\ln2`$ and a root $`\alpha`$. In degree $`d`$, the ordinary native binary endpoints occupy at most $`(C n)^d e^{nH}`$ cells of a fixed small mesh in real and complex embedding coordinates, with $`C`$ absolute. Each embedding has radius at most $`n\max(1,|\sigma\alpha|)^{n-1}`$. Boxes of mesh $`1/3`$ in real coordinates distinguish endpoints since distinct integral values have nonzero integer norm. Thus $`h\le 2H`$ at all sufficiently large reducing primes for this fixed source. Also every signed relation at the reduction is native once $`n^d e^{(n-1)H}<p`$, by the norm of a nonzero value. This holds eventually as $`n=\lfloor\log_2p\rfloor`$ and $`H<\ln2`$.

The primes splitting completely in the normal closure have positive density for this fixed source. In a dyad $`[X,2X]`$, primes with any chosen reduction of order at most $`p^{1/3}`$ divide the product of the nonzero integers $`|N(\alpha^j-1)|`$ for $`1\le j\le(2X)^{1/3}`$. Each norm has logarithm at most $`d\ln2+jH`$, so these exceptional primes number $`O_\alpha(X^{2/3}/\ln X)`$. The assertions are therefore available at positive relative prime density separately for each fixed sufficiently small source and its scale cutoffs. Choosing primes beyond the successive source-dependent cutoffs gives the stated sequences. The conclusion narrows the patterns a failure would require. An upper bound excluding these factorizations of consecutive powers remains open. [Split-prime and native-support estimates for small units](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)
