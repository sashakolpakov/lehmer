# What one binary collision in three short intervals forces

Let $`n=\lfloor\log_2p\rfloor`$, let $`S_n(x)`$ be the set of ordinary binary sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, and fix $`\kappa>0`$. Write $`h=n^{-1}\ln|S_n(x)|`$. Suppose two distinct words at $`x`$ agree outside the union of three intervals of at most $`k`$ sites each and give the same sum. Then for every sufficiently large prime and every $`x`$ of multiplicative order at least $`\kappa n`$,

```math
                      h\ge \exp(-C_\kappa k\ln(2k)).                 \tag{1}
```

The gaps between the three intervals are unrestricted. If all three intervals are taken along the same arithmetic progression of sites with arbitrary positive step $`v`$, then $`h\ge c(\kappa,k)>0`$, independently of $`v`$. These conclusions use one ordinary binary collision at the original coordinate. They give a necessary local injectivity property for any sequence of vanishing ordinary exponents. They leave open the existence of such sequences.

## Native factor degree

Let $`F`$ be a nonzero polynomial with coefficients in $`\{-1,0,1\}`$. Trim it by a monomial so the constant coefficient is nonzero. Partition its support into at most three ordered nonempty groups, each in an interval of $`k`$ sites, and let $`L=\deg F`$. Overlapping covering intervals may be replaced by disjoint intervals of lengths at most $`k`$ covering the same sites, by shortening each interval at the end of the previously covered portion. Let $`\beta`$ be a nontorsion root, $`d=[\mathbb Q(\beta):\mathbb Q]`$. Then either $`\beta`$ annihilates one individual group, after its own monomial has been removed, or

```math
                  d \ge L\exp(-Ck\ln(2k)).                           \tag{2}
```

In both alternatives,

```math
                 \ln M(\beta)\ge \exp(-Ck\ln(2k)).                  \tag{3}
```

The end coefficients of $`F`$ are units, so $`\beta`$ is an algebraic unit. Also $`M(\beta)\le M(F)\le\sqrt{3k}`$ by the coefficient norm bound. When an individual group vanishes, apply Dobrowolski's sparse-factor lemma to the polynomial of degree below $`k`$ for that group. Otherwise apply it to $`F`$ and (2). In detail, for a root of a degree-$`L`$ integral host with at most $`s`$ monomials, the lemma gives $`M(\beta)\ge1+0.31d/(s!L)`$. Here $`s\le3k`$ and $`d\le L`$, which proves (3). [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3).

### Choosing an isolated end

It suffices to treat $`L>10k`$. There are at least two groups. For three groups, the sum of the gaps between successive groups (start of the later group minus last index of the earlier) is at least $`L-3(k-1)`$. One of these gaps is at least $`(L-3k)/2`$. For two groups the single gap is at least $`L-2k`$. Reverse the polynomial and replace $`\beta`$ by $`1/\beta`$ if appropriate, so the group at the upper end is isolated by a gap $`G\gg L`$. Its trimmed polynomial is $`A`$, which we choose monic by a sign. For every conjugate $`z`$ of $`\beta`$ with $`R=|z|>1`$, the lower groups have at most $`2k`$ nonzero terms, which gives

```math
                      R^G |A(z)| \le 2k.                              \tag{4}
```

If $`A(\beta)=0`$ the first alternative already applies. Otherwise its norm is a nonzero rational integer. Bounding every factor other than the selected one by $`k\max(1,|z_i|)^k`$ gives

```math
           G\ln R\le \ln(2k)+(d-1)\ln k+k\ln M(\beta).
                                                                          \tag{5}
```

### Conjugates outside a thin annulus

Take $`\delta=\exp(-C_0 k\ln(2k))`$ with an absolute sufficiently large $`C_0`$. If any conjugate has $`\ln R>\delta`$, then (5), $`M(\beta)\le\sqrt{3k}`$, and $`d+k\le(k+1)d`$ already give (2). We can therefore assume every exterior conjugate satisfies $`1<R\le e^\delta`$.

Each root $`a`$ of $`A`$ off the unit circle satisfies $`|\ln|a||\ge4\delta`$. Indeed form the monic squarefree part of $`A(T)T^{\deg A}A(1/T)`$, adjusting its sign. Its degree is at most $`2k`$ and its Mahler measure is at most $`k`$. The roots $`a`$ and $`1/\overline a`$ are distinct. Their distance is at least $`\exp(-C_1k\ln(2k))`$, by the Vandermonde discriminant estimate for two marked roots. Since that distance is $`2|\sinh(\ln|a|)|`$, increasing $`C_0`$ gives the assertion. Thus $`|z-a|\gg\delta`$ on the exterior annulus whenever $`a`$ is off the circle. [Vandermonde estimate with constants uniform in the blocks](what-an-actual-binary-collision-in-two-short-intervals-forces.md#equal-autocorrelations-at-arbitrary-separation).

### Removing opposite roots

Write the minimal polynomial of $`\beta`$ as $`g(T^q)`$ for the largest such power of two $`q`$ (including $`1`$). The polynomial $`g`$ is irreducible, has degree $`d/q`$, and is the minimal polynomial of $`y=\beta^q`$. It has no pair of opposite roots, since irreducibility would otherwise make it even. In particular distinct conjugates of $`y`$ have distinct squares. All $`q`$ rotations of every conjugate $`z`$ of $`\beta`$ by $`q`$th roots of unity are also conjugates.

If $`q>k`$, group the terms of $`F(\beta)`$ by exponent modulo $`q`$. Inverting the rotation Fourier matrix shows that each nonempty residue group separately vanishes, as a signed polynomial at $`y`$, after removing a power of $`\beta`$. Each such group has at most one term from each of the three intervals. One term cannot vanish, and two distinct terms would force $`y`$ torsion. Hence there are three, one from each interval. The first and last are within $`k`$ sites of the respective ends of $`F`$. The resulting signed trinomial at $`y`$, after trimming, has degree $`b\ge (L-2k)/q`$. It has an isolated end gap at least $`b/2`$. Reverse the trinomial and replace $`y`$ by $`1/y`$ if needed, so that (4) for this single-monomial end gives $`|w|^{b/2}\le2`$ at every exterior conjugate $`w`$. Dimitrov's house theorem gives $`\ln\max|w|\ge c/[\mathbb Q(y):\mathbb Q]=cq/d`$, with an absolute $`c>0`$, since $`y`$ and its inverse are nontorsion algebraic integers. Combining the two inequalities yields $`d\gg L`$. [Dimitrov, Theorem 1](https://arxiv.org/abs/1912.12545).

### The cut tree for the angular positions of the end-block roots

We now have $`q\le k`$. Use the monic polynomial

```math
   A_*(W)=\prod_{j\in\{2,4\}}\ \prod_{A(a)=0,\ |a|=1}(W-a^{jq}),
     \qquad s=\deg A_*\le2k,
```

counting multiplicities in the inner product. For $`j=2,4`$ and $`1\le |z|\le e^\delta`$,

```math
           |A_*(z^{jq})|\le \exp(C_2 k^2\ln(2k))|A(z)|.              \tag{6}
```

For the factor corresponding to each circle root at this same $`j`$, factor $`z^{jq}-a^{jq}`$ by $`z-a`$, whose cofactor has modulus at most $`4k e^{4k\delta}`$. The factors from the other value of $`j`$ have modulus at most $`1+e^{4k\delta}`$. Upon dividing by the off-circle factors of $`A(z)`$, their reciprocals cost at most $`(C/\delta)^k`$. This proves (6) including its removable equalities.

Take $`N=\lfloor G/(4q)\rfloor`$. If $`G<8q`$ then $`L=O(k)`$ already. Otherwise mark $`w=y_i^j`$ for the $`d/q`$ conjugates of $`y`$ and for $`j=2,4`$. Each can be written $`z^{jq}`$ at a conjugate $`z`$ of $`\beta`$. If $`|z|>1`$, (4) and (6) give $`|w^N A_*(w)|\le\exp(C_3 k^2\ln(2k))`$. If $`|z|\le1`$, then $`|w^N A_*(w)|\le2^s`$ directly.

Apply the existing cut-tree estimate to these $`2d/q`$ marks and the polynomial $`W^N A_*(W)`$. It constructs a compact set containing zero and the marks, with simply connected exterior and capacity at most

```math
      \exp\!\left(\frac{C_3 k^2\ln(2k)}{N+s}\right)
                             4^{-1/(2d/q+4s)} .
```

The integral nonrational square-root series associated with $`y_i^2,y_i^4`$ forces this capacity to be at least one by Bertrandias. The hypotheses are exactly nontorsion, integrality, and absence of opposite conjugates, verified above. Hence

```math
                d\ge c\frac{G}{k^2\ln(2k)}-C_4 k^2 .
```

When $`G`$ exceeds a sufficiently large constant times $`k^4\ln(2k)`$ we absorb the subtractive term. Otherwise $`L=O(k^4\ln(2k))`$ and $`d\ge1`$ suffices for (2). This proves the native estimate. [Cut-tree inequality](../../solved-conjectures/research/lehmer-mahler-measure/a-factorwise-mahler-gap-for-every-fixed-curve-section.md#a-cut-tree-for-a-finite-set-of-points-in-the-disk) · [Square-root series and the capacity lower bound](../../solved-conjectures/research/lehmer-mahler-measure/a-factorwise-mahler-gap-for-every-fixed-curve-section.md#the-linear-bound-at-the-complex-place).

## Returning to the original finite-group sum

At a sufficiently small exponent $`h`$, the every-prime inverse supplies a nontorsion unit $`\alpha`$ with $`d_0=[\mathbb Q(\alpha):\mathbb Q]\ll_\kappa nh`$, $`H_0=\ln M(\alpha)\ll_\kappa h`$, whose minimal polynomial vanishes at $`x`$ modulo $`p`$. Write $`W`$ for the signed difference of the two ordinary words, trimmed by a monomial. If $`W(\alpha)\ne0`$, its norm is a nonzero integer divisible by $`p`$, and

```math
      \ln |N W(\alpha)|\le d_0\ln(3k)+(n-1)H_0 .
```

This is strictly below $`\ln p`$ whenever $`h<c_\kappa/(1+\ln(3k))`$. Thus the given collision lifts and (3) gives (1), by decreasing the threshold for $`h`$ if necessary. [Every-prime degree and height inverse](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier).

For intervals along a single progression of sites, write the trimmed word as $`W(T)=F(T^v)`$. The same norm argument lifts it at $`\alpha`$, and $`\beta=\alpha^v`$ is a nontorsion root of the three-interval host $`F`$. If one group vanishes, it gives $`\beta`$ a relation with at most $`k`$ terms of width at most $`k\deg(\beta)`$. Otherwise (2) gives a relation with at most $`3k`$ terms of width at most $`\exp(Ck\ln(2k))\deg(\beta)`$. In both cases $`M(\beta)\le\sqrt{3k}`$. The sparse division-line theorem applied to $`\alpha^v=\beta`$ yields an effective positive lower bound for $`\ln M(\alpha)`$ depending only on $`k`$. The inverse bound $`H_0\ll_\kappa h`$ proves the claimed common-stride version. [Sparse division-line theorem](../../solved-conjectures/research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md).
