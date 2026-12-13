# When reversing a subset-sum collision certifies coverage

Use the positions $`1,x,\ldots,x^{n-1}`$ in the additive group of $`\mathbb F_p`$. For a word $`F`$ of width $`n`$ its reversal is $`T^{n-1}F(T^{-1})`$, including the zero padding. A collision of two binary words is a relation $`F(x)=0`$ with coefficients in $`\{-1,0,1\}`$. It disappears after reversal exactly when $`F(x^{-1})\ne0`$.

Let $`\vartheta>1`$ satisfy $`\vartheta^3=\vartheta+1`$. Fix $`C>1/\log\vartheta`$, put $`n=\lceil C\log p\rceil`$, and take $`x`$ of order at least $`(\log_2p)^2`$. At every sufficiently large prime, **one binary collision that disappears after reversal guarantees that every residue is attainable using integer digits of magnitude at most $`O_C(n\sqrt{\log(2n)})`$ at the same width**. If the collision uses at most $`s`$ positions, the bound improves to $`O_C(s\sqrt{\log(2n)})`$. The hypothesis can be checked using only the two subset sums and their reversals.

There is also an unconditional conclusion for every eligible multiplier satisfying a signed trinomial relation anywhere in the $`n`$ positions. At such a multiplier digits bounded by $`O_C(\sqrt{\log(2n)})`$ suffice for every residue. No degree restriction below the window width is needed. Shorter trinomials admit digits bounded by one. [Ternary coverage for short trinomials](bounded-digits-and-character-projections-at-logarithmic-width.md)

## One factor governs all short relations at a missing residue

For a general budget $`m`$ use $`w=\log(m/(4\sqrt{\log(2n)}))`$. Suppose $`w>2\log p/n`$ and that some residue is missed by the coefficient box $`[-m,m]^n`$. A full low-slope space at a prefix would give primal maximum-norm covering radius at most $`\sqrt{2\mathrm e/\pi}\,e^w\sqrt{2\log(2n)}<m`$. At the last equal pair of positive codimensions, the determinant argument supplies a primitive irreducible, noncyclotomic $`Q`$ with $`Q(x)=0\bmod p`$, and

```math
    d=\deg Q\le k\lt n/2,\qquad H=\log M(Q)<\frac{\log p}{n},
    \qquad (n-2k)H+wk<\log p.                                         \tag{1}
```

The order cutoff excludes cyclotomic factors. The factor is distinct from $`T`$ since $`x\ne0`$. [Last equal pair and the marked factor](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair) · [Maximum-norm covering estimate](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

If $`R`$ is an integral polynomial of degree below $`n`$ with $`R(x)=0`$ and $`\|R\|_1\le \exp(w-2H)`$, then **$`Q\mid R`$ over the rationals**. Otherwise their nonzero integral resultant is divisible by $`p`$ and

```math
 \log p\le\log|\mathrm{Res}(Q,R)|
      \le d\log\|R\|_1+\deg(R)H
      \le k(w-2H)+nH<\log p .
```

This uses the same $`Q`$ simultaneously at all positions through the full width. The converse $`Q\mid R\Longrightarrow R(x)=0`$ follows from primitivity and Gauss's lemma. Thus every pair of words whose difference has coefficient one-norm at most $`\exp(w-2H)`$ collides modulo $`p`$ exactly when it collides at any complex root of $`Q`$. The multiplicities in any collection of such words are preserved as well.

Here $`H<1/C<\log\vartheta`$. Smyth's bound makes $`Q`$ reciprocal, since nonunits already have measure at least two. Hence all the relations in this cost range persist under reversal. If $`F`$ is a relation of cost $`s\ge1`$ that disappears on reversal, choose $`m=\lceil 8 e^{2/C}s\sqrt{\log(2n)}\rceil`$. It gives $`w>2\log p/n`$ and $`\exp(w-2H)>s`$, contradicting the missing residue. For a binary collision $`s\le n`$. [Smyth's lower bound](https://doi.org/10.1112/blms/3.2.169)

For a signed trinomial trim initial zero coefficients and normalize its sign. Its form is $`F=T^r+bT^i+c`$ with $`0<i<r`$ and $`b,c\in\{-1,1\}`$. Subtract its reciprocal normalized to have leading coefficient one. A nonzero difference is a monomial or a binomial whose nonzero roots are roots of unity. If the difference vanishes identically then $`c=1`$ and $`r=2i`$, so the trinomial itself has only roots of unity. Consequently it has no noncyclotomic reciprocal factor. A missing residue at the displayed budget with $`s=3`$ would force exactly such a factor by (1), giving the stated conclusion even if the trinomial has a repeated root modulo $`p`$.

## The first asymmetric binary collision in base two

For $`x=2`$ or $`x=2^{-1}`$ at an odd prime $`p>3`$ with $`p+1`$ not a power of two, the first possible width is exactly $`n=\lceil\log_2 p\rceil`$. At smaller widths ordinary binary expansions in base two give distinct residues. At this width $`p+1<2^n`$, so the expansions $`D_p,D_{p+1}`$ of $`p,p+1`$ give the two collisions $`D_p(2)=0`$ and $`D_{p+1}(2)=1`$ modulo $`p`$. At least one disappears after reversal. Indeed let $`j=v_2(p+1)`$, the number of trailing ones of $`p`$. Adding one gives

```math
             D_{p+1}(T)-D_p(T)=T^j-(1+T+\cdots+T^{j-1}).
```

If both collisions persisted, this difference at $`T=1/2`$ would be one modulo $`p`$. Its value is $`3/2^j-2`$, forcing $`p\mid 2^j-1`$. But $`1<2^j<p+1`$ and $`2^j-1<p`$. Reversing the witness gives a witness in the opposite orientation as well. If $`p=2^j-1>3`$, the first asymmetric collision occurs at width $`j+1`$. At width $`j`$ the only collision is the zero word with the all-ones word, which persists on reversal. At width $`j+1`$ the relation $`1+T^j-T`$ disappears at $`T=1/2`$ since its value modulo $`p`$ is $`3/2`$. These primes have multiplicative order at most $`j`$.

## A test involving only the order of the words

For $`n\ge2`$ and $`x\ne x^{-1}`$ let $`a_n(p,x)`$ be the least coefficient one-norm of an integral word $`F`$ of degree below $`n`$ with $`F(x)=0`$ and $`F(x^{-1})\ne0`$. Every such word describes a collision of two nonnegative-digit words, by separating its positive and negative coefficients. If $`D_n(p,x)`$ is the ordinary signed diameter with repetitions, then

```math
                          a_n(p,x)\le 2D_n(p,x)+1 .                       \tag{2}
```

Take a representative word $`W_t`$ of cost at most $`D_n`$ for each residue, with $`W_0=0`$, and put $`f(t)=W_t(x^{-1})`$. If all relations of cost at most $`2D_n+1`$ persisted under reversal, the relations $`W_t+1-W_{t+1}`$ would imply $`f(t+1)=f(t)+1`$ throughout the prime cycle. Thus $`f(t)=t`$. But the relation $`T-W_x`$ would force $`f(x)=x^{-1}`$. This proves (2). At $`p=13,x=5,n=2`$ the two-step ball already covers the field; the one-step ball has size five. The smallest nonzero relation has cost five, as is seen by checking the multiples of five with coefficient magnitude at most four. The relation $`3+2T`$ has that cost and disappears on reversal, so the additive one in (2) is needed in general.

Consequently Lehmer is equivalent to the existence of a fixed $`C`$ for which, at each eligible $`x`$ on a density-one set of primes, there is a collision that disappears after reversal with cost $`p^{o(1)}`$ uniform in $`x`$. Under a positive gap take $`C`$ large enough and use the diameter bound in (2). For the reverse implication, if the gap vanishes choose a fixed nontorsion unit with $`H<\min(1/C,\log\vartheta)`$. Its minimal polynomial is reciprocal. At a positive density of primes it has eligible reductions. At any such reduction, an integral word vanishing at $`x`$ and failing at $`x^{-1}`$ cannot be divisible by the minimal polynomial. The norm bound gives $`p\le\|F\|_1^{d}e^{(n-1)H}`$ where $`d`$ is the fixed degree. This rules out a uniform subpower cost. [Eligible reductions and the diameter theorem](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-two-sides-of-the-threshold)

The binary version proved above is a sufficient certificate. The forward implication of the equivalence uses coefficient repetitions. To settle the gap by binary collisions it would suffice to exhibit an asymmetric one for every eligible multiplier except $`O(\log p/\log\log p)`$ on a density-one set of primes at one fixed $`C>1/\log\vartheta`$. The exceptional-multiplier criterion applies because $`O_C(n\sqrt{\log(2n)})`$ fits in the cubic logarithmic box. [Allowable number of exceptions](how-many-multipliers-can-miss-one-half.md)
