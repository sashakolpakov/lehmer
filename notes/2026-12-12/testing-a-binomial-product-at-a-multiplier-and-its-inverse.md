# Testing a binomial product at a multiplier and its inverse

Let $S_n(x)$ be the subset sums of $1,x,\ldots,x^{n-1}$, and let $V_B(X)=\prod_{j\in B}(1+X^j)$ for a subset $B$ of $`\{1,\ldots,n-1\}`$. Write $D=\sum_{j\in B}j$. At the marked minimizing primes $2^n<p<2^{n+1}$, the unit lifting the multiplier $x$ is denoted $\alpha$, its degree $d$ and its log Mahler measure $H$.

Outside a set containing at most $2^{n/2+o(n)}$ primes per dyad, simultaneously at all sufficiently large marked minimizers, the following two conditions are equivalent.

- $V_B(x)\in S_n(x)$ and $V_B(x^{-1})\in S_n(x^{-1})$. The two witnessing ordinary words may differ.
- There is one ordinary width-$`n`$ word $W$ such that $V_B(\alpha)=W(\alpha)$.

In particular, for such a prime a mask accepted only after reduction may pass at at most one member of each reciprocal pair of roots of the marked factor. The prime can also be selected deterministically with this guarantee by the original positive-density selection at every fixed prefix width.

There is a lower bound without a prescribed mark. On a set of primes of relative natural density one, put $n=\lfloor\log_2p\rfloor$. If $`\mathop{\mathrm{ord}}(x)>2n^2`$ and both modular tests above pass for one mask with $D\ge n(\log(3n))^4$, then
```math
            |S_n(x)|>\sqrt p\,\exp(-A\log p/\log\log p)
```
for an absolute constant $A$. This conclusion holds more generally if one observed power $x^\ell$ is a quotient of two nonzero ordinary sums and $n(\log(3n))^4-n\le\ell\le n^2$.

## A long power as a quotient of ordinary sums

Inversion reverses any ordinary word after a monomial shift, giving $S_n(x^{-1})=x^{-(n-1)} S_n(x)$. For the product the shift is its total degree, since $V_B(x^{-1})=x^{-D}V_B(x)$. Assuming both memberships, choose two nonzero ordinary sums $W(x),U(x)$ so that
```math
          V_B(x)=W(x)=x^{D-(n-1)}U(x).
```
Here nonvanishing follows from $`\mathop{\mathrm{ord}}(x)>2n`$ for all parameters under consideration.

In characteristic zero suppose $W(\alpha)=\alpha^\ell U(\alpha)\ne0$ for two ordinary words and $\ell>n-1$. At expanding embeddings $z$ of $\alpha$ bound $|U(z)|$ by $n|z|^{n-1-\ell}$ using this equation. At all other embeddings use $|U(z)|\le n$. Since $U(\alpha)$ is a nonzero algebraic integer, this yields
```math
          (\ell-n+1)H\le d\log n.
```
The estimate uses the full product of the expanding moduli, allowing all reciprocal signatures.

## Uniform lifting at the short minimizing factors

At large marked minimizers $H<\log(13/10)$, $d\le\log n$, and the native support has size $K\le 2^{n/4+O(\log n)}$. The same support and representatives work at all reducing roots. Enumerate the $n^{O(1)}$ irreducible factors of the signed hosts of degree at most $\log n$, retaining factors satisfying these bounds. For each factor test $K^2$ pairs of ordinary representatives against every exponent $\ell=D-(n-1)$ through $D\le n^2$. Clear negative powers first. Each nonzero difference has log absolute norm $O(n^2+d\log(2n))$, and hence has $O(n)$ dyadic prime divisors. All comparisons lift together outside the claimed $2^{n/2+o(n)}$ primes. [Marked factors and support](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width) · [Height cap and reciprocity](counting-ordinary-sums-over-arithmetic-progressions-at-the-minimizing-multipliers.md)

For a mask passing at both inverse roots these comparisons give $D\le 2n-2+d\log n/H=(2+o(1))n$, including trivially the case $\ell\le n-1$. The last bound uses $H\gg1/d$. The difference $V_B(\alpha)-W(\alpha)$ now has, if nonzero, log absolute norm bounded by
```math
       \max(D,n-1)H+d\log\!\left(2^{\sqrt{2D}}+n\right)
                     \le (2+o(1))n\log(13/10)+o(n)<\log p .
```
It vanishes modulo the prime, so the native equality follows. Conversely, a native equality reduces to both modular equalities since reciprocity sends $\alpha$ to a conjugate $\alpha^{-1}$. The estimate and the tests are uniform in $B$. [Binomial difference norm](how-many-products-of-two-term-sums-are-ordinary-before-reduction.md)

The equivalent test for the deterministic selection may require just that every mask accepted at both inverse roots have $D\le 11n/5$ at every eligible minimizing multiplier. This is a finite modular test. The sieve just proved admits a positive proportion of passing primes at every sufficiently large fixed prefix width as the dyad grows. At growing retained widths the same direct binomial norm estimate applies, since $(11/5)\log(13/10)<\log 2$. Thus the test restores the stated equivalence at those selected primes without requiring a field comparison in the selection itself. [Selecting at each fixed prefix width](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#choosing-the-prime-and-the-short-prefix)

## The criterion using only the observed prime multiplier

Take a dyad $X<p\le2X$ and put $L=\log X$. Assume $Y=|S_n(x)|\le\sqrt p\exp(-A\log p/\log\log p)$ for $A$ sufficiently large. An established averaged inverse theorem supplies, outside $o(X/L)$ primes, a monic unit factor of degree $d<n$ vanishing at $x$ and with log measure $H<\log(38/25)$. The census has $\exp(O(L/\log L))$ candidates for this dyad, with at most two possible widths. Each small-support root can be given a label with $|S_n(\alpha)|\le2Y$. An order greater than $2n^2$ rules out cyclotomic labels since $\varphi(t)^2\ge t/2$. [Averaged inverse, support bound and label census](../2026-12-11/the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#bounding-the-mahler-measure-at-small-original-support)

For each retained label with native support below $3\sqrt X\exp(-(A-1)L/\log L)$, choose one representative per native sum. For every pair of representatives and every $0\le\ell\le n^2$, discard dyadic prime divisors of the nonzero comparison norm for $W(\alpha)-\alpha^\ell U(\alpha)$. Each comparison costs $O(n+\log n)$ primes, even when $d$ approaches $n$. The square of the support cutoff costs $O(X\exp(-2(A-1)L/\log L))$. All widths, exponents, labels and polynomial factors together still give $o(X/L)$ discarded primes for $A$ sufficiently large. Thus any quotient witnessed in the prime field must already hold at the native label.

Dobrowolski's bound at $d<n$ gives $H\gg(\log\log(3n)/\log(3n))^3$ uniformly, treating bounded degrees separately. The native quotient inequality now forces
```math
     \ell\le n-1+O\!\left(n\frac{(\log(3n))^4}{(\log\log(3n))^3}\right).
```
This is below $n(\log(3n))^4-n$ for all sufficiently large $n$. The contradiction gives the asserted lower bound, and the binomial claim follows by taking $\ell=D-(n-1)$. Summing the dyadic exceptions gives relative density zero. The strengthened short minimizing marks from the first part exclude such masks. The certificate can detect other multipliers with large ordinary support. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)
