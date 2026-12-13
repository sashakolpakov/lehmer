# Binary subset sums of the reciprocal trace powers

For a nonzero field element $`x`$, write $`S_n(x)`$ for the binary subset sums of $`1,x,\ldots,x^{n-1}`$, and put
```math
 C_j(x)=x^j+x^{-j},\qquad
 T_n(x)=\left\{\sum_{j=1}^n b_j C_j(x): b_j\in\{0,1\}\right\}.
```
The sequence $`C_j`$ starts at $`C_0=2`$ and satisfies $`C_{j+1}=C_1 C_j-C_{j-1}`$. These are Chebyshev polynomials evaluated at $`x+x^{-1}`$. For reciprocal algebraic units they are the field traces of the powers. Taking the trace preserves the limiting binary support growth rate, including when the trace field has complex embeddings.

## Comparing the two finite-field counts

In any field with $`x^2\ne1`$ one has
```math
                \sqrt{|S_n(x)|/2}\ \le |T_n(x)|\le |S_{2n+1}(x)|.
```
Indeed $`(x-x^{-1})x^j=C_{j+1}-x^{-1}C_j`$. The first list on the right for $`0\le j<n`$ has subset sums $`T_n(x)`$. Subset sums of the second, before scaling, belong to a union of two translates of $`T_n(x)`$ because $`C_0=2`$. For the upper bound multiply a trace sum by $`x^n`$. Each selected $`j`$ uses the two distinct positions $`n-j,n+j`$ of a palindromic word of width $`2n+1`$.

Consequently Lehmer's conjecture is equivalent to the existence of $`C,\epsilon>0`$ such that at every sufficiently large prime $`p`$, each $`x`$ of order at least $`(\log_2p)^2`$ satisfies $`|T_{\lceil C\log p\rceil}(x)|\ge p^\epsilon`$. A bound $`|S_{\lceil C\log p\rceil}(x)|\ge p^\eta`$ gives the trace bound at the same width with any $`\epsilon<\eta/2`$ for large $`p`$. A trace bound gives the ordinary bound with the same exponent and any width constant larger than $`2C`$. Under Lehmer the trace bound thus holds for each fixed $`C>0`$, with an exponent depending on $`C`$. An unconditional uniform positive exponent remains open. [Every-prime binary criterion](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

Products also have a finite-width comparison. For integers $`r,s\ge1`$ and $`a\ge2s+1`$,
```math
                     T_r(x^a)\,T_s(x)\ \subseteq\ T_{ar+s}(x).
```
In fact $`C_{aj}C_k=C_{aj+k}+C_{aj-k}`$. For $`1\le j\le r`$, $`1\le k\le s`$, all positive indices on the right are distinct, so the expanded product still has binary coefficients. This bound allows the index range to grow to $`ar+s`$.

## How many native sums have one trace?

Let $`\alpha`$ be a nontorsion algebraic unit with reciprocal irreducible minimal polynomial of degree $`d`$. In $`K=\mathbb Q(\alpha)`$, inversion of $`\alpha`$ defines an automorphism $`\iota`$ of order two, with fixed field $`\mathbb Q(\alpha+\alpha^{-1})`$. The map $`u\mapsto u+\iota(u)`$ sends $`\alpha S_n(\alpha)`$ onto $`T_n(\alpha)`$. Every fiber contains at most $`(2n+1)^{d/2}`$ distinct native sums. For a fixed $`\alpha`$, if $`c`$ is its number of conjugates on the unit circle, the bound improves to $`O_\alpha((n+1)^{c/2})`$. In particular the fibers are bounded uniformly in the width when $`c=0`$.

For the proof take two words of the same trace. The difference $`u`$ of their native values has two signed expansions, one in $`\alpha,\ldots,\alpha^n`$ and the negative of the corresponding expansion in $`\alpha^{-1},\ldots,\alpha^{-n}`$. At each embedding choose the expansion whose base has modulus at most one. Thus $`|\sigma u|\le n`$ for every embedding. Fix one value in the fiber and subtract it from the rest. The resulting algebraic integers lie in the real Minkowski space of the $`(-1)`$-eigenspace of $`\iota`$, of dimension $`d/2`$. In the normalized Euclidean norm $`(d^{-1}\sum_\sigma|\sigma u|^2)^{1/2}`$, distinct points are separated by at least one by the nonzero integer norm and AM–GM. Disjoint balls of radius $`1/2`$ give the first bound.

At a noncompact embedding the contracting geometric series instead gives a bound depending only on $`\alpha`$. At a compact embedding the inverse is the complex conjugate, so the coordinate of $`u`$ is purely imaginary. Its conjugate pair contributes just one real coordinate of size at most $`n`$. The other coordinates in the anti-invariant space stay in a fixed bounded box. Enlarging this box by a fixed ball and packing again gives the stated power $`c/2`$.

It follows that $`n^{-1}\log |T_n(\alpha)|`$ converges to $`\lim_n n^{-1}\log|S_n(\alpha)|`$, which exists by submultiplicativity. For fair bits the two Shannon entropies also differ by at most the log of the fiber bound, as do their min-entropies. This gives equality of the respective rates even if compact conjugates are present.

## Inversion at one prime

Fix $`C>0`$, $`N=\lceil C\log p\rceil`$, and an eligible $`x`$ as above with $`|S_N(x)|\le p^\delta`$, for sufficiently small fixed $`\delta>0`$ depending on $`C`$. Take the marked algebraic unit supplied by the every-prime lifting theorem. Its Mahler measure is below the plastic number once $`\delta`$ is small, so its minimal polynomial is reciprocal by Smyth's theorem. Put $`w=(\log2)/(8\delta)`$ and $`E(w)=O((1+w)e^{-2w})`$ as in that theorem. [Lifting theorem and fiber bound](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md) · [Smyth's reciprocal threshold](https://doi.org/10.1112/blms/3.2.169)

For binary polynomials $`F`$ of degree below $`N`$, each residue $`F(x)`$ admits at most $`e^{NE(w)}`$ possibilities for $`F(x^{-1})`$. Indeed $`F(\alpha)`$ determines $`\iota F(\alpha)=F(\alpha^{-1})`$, which reduces to $`F(x^{-1})`$ under the same marked reduction. Apply the lifting theorem's fiber bound to $`F(\alpha)`$. Exchanging the two coordinates gives the same bound by reversing a word and rescaling. In particular the conditional Shannon entropy in either direction is at most $`NE(w)`$ for any distribution on words.

There is a sharper support bound for shorter trace lists. If $`4r+2\le N`$ and $`x^{4r+2}\ne1`$, then
```math
                       |T_r(x)|^2\le e^{NE(w)}|S_N(x)|.
```
Use two disjoint palindromic blocks of width $`2r+1`$, with center exponents $`r`$ and $`3r+1`$ and center digits zero. Their joint evaluations at $`x,x^{-1}`$ are independent choices of a trace sum times the respective column $`(x^j,x^{-j})`$. The two columns are linearly independent by the condition on $`x^{4r+2}`$. The joint support therefore contains $`|T_r(x)|^2`$ distinct points, while the preceding fiber bound gives its upper bound. The order condition here is automatic in the eligible logarithmic window for large primes.

These comparisons apply to $`x^j+x^{-j}`$. The ordinary powers $`(x+x^{-1})^j`$ have binomial coefficients after expansion, so the palindromic binary-word constructions do not give the same logarithmic-width bounds for that progression.
