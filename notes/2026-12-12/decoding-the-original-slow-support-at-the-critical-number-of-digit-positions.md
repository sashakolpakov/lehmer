# Decoding the original slow support at the critical number of digit positions

For an odd prime $`p`$ put $`n=\lfloor\log_2p\rfloor`$. Let $`S_n(y)`$ be the set of distinct binary sums of $`1,y,\ldots,y^{n-1}`$. Use **this whole observed set** as a digit alphabet $`A`$ with $`K=|A|`$. For a second mark $`x`$, the $`r`$-digit reading is

```math
              (a_0,\ldots,a_{r-1})\longmapsto\sum_{j=0}^{r-1}x^j a_j,
                          \qquad a_j\in A .
```

Fix $`0<\eta<1`$. For an absolute sufficiently small $`\delta>0`$, on a density-one set of primes the following holds simultaneously for every pair $`x,y`$ of orders above $`(\log_2 p)^2`$ with $`|S_n(x)|,|S_n(y)|\le p^\delta`$ and with no equality $`x^i=y^j`$ for $`0<|i|,|j|\le\log p`$. Use the mark with larger assigned algebraic degree as the scalar $`x`$, interchanging the names if necessary. Equal degrees allow either orientation. At every integer $`r\ge1`$ up to and including $`r_0=\lceil\log p/\log K\rceil`$ the following bounds hold.

- If $`|A-A|^r\le p^{1-\eta}`$, **every one** of the $`K^r`$ digit words has a distinct reading. This always holds when $`K^r\le p^{(1-\eta)\log_3 2}`$.
- If $`K^r\le p^{1-\eta}`$, the fraction of the $`K^r`$ words with a second representation is at most $`p^{-\eta+o(1)}`$.
- At $`r_0`$ the reading takes at least $`p^{1-o(1)}`$ different values. More precisely at every such $`r`$ its support has size at least $`(K^{-r}+p^{-1+o(1)})^{-1}`$.

For Lehmer’s degree-ten source the transition occurs between four and five positions. At a relative density-one set of completely splitting primes, four positions give exactly $`K^4`$ different residues and five positions give every residue, each with $`p^{5\log_2\lambda-1+o(1)}`$ genuinely distinct digit representations. This holds simultaneously for every ordered pair of conjugates outside the same reciprocal pair.

The error terms are uniform in the marks and the digit positions. The earlier mixed-grid result gives the last estimate up to the relative field degree and imposed a degree cutoff in terms of $`\log\log p`$ to reach $`r_0`$. Here the actual observed $`K`$ removes that cutoff in the indicated orientation. The injectivity and the fraction of uniquely decodable words also concern the original digit values, each counted once. [Earlier support estimate and degree condition](../2026-12-11/when-two-slow-multipliers-have-nearly-all-residues-as-mixed-binary-sums.md#repeating-the-observed-binary-set-at-the-second-multiplier)

## The relative degree is automatically sufficient

On the dyad $`X<p\le2X`$ there are at most two widths $`n`$. Use the existing exact-partition inverse theorem at each width. Outside $`X^{2\delta+o(1)}`$ primes it supplies each slow mark with a nontorsion algebraic-unit lift of degree below $`n`$, whose binary partition at width $`n`$ is identical to the modular partition. All possible lifts, with every conjugate included, lie in a fixed catalogue of size $`\exp(O_\delta(n/\log(2n)))`$. Choose branches at the same prime above $`p`$. Write $`u,v`$ for the lifts of the scalar and digit marks, $`d_1,d_2`$ for their degrees, $`H_i`$ for their logarithmic Mahler measures. In particular the integer $`|S_n(v)|`$ is exactly the observed $`K`$. [Catalogue and exact partition theorem](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group)

The finite-word maximal-atom estimate gives $`\log|S_n(v)|\ge n I(H_2)`$, where $`I(H)>0`$ is increasing and $`I(H)=H+O(H^2)`$ near zero. The same holds at $`u`$. By taking $`\delta`$ small we get $`0<H_i<1`$ and arbitrary fixed lower bounds on $`d_1,d_2`$. Indeed the support cap forces $`H_i`$ below any given constant as $`\delta\to0`$, and bounded-degree nontorsion integral units have a positive measure gap by Northcott. Shrink the fixed ceiling enough that $`I(H_i)\ge H_i/2`$. Thus, at large primes,

```math
            r_0\le 1+\frac{\log p}{n I(H_2)}\le \frac{4}{H_2} .
```

Also $`K\ge n+1`$ by successive addition of the two-point sets $`\{0,y^j\}`$ in $`\mathbb F_p`$, so $`r_0\le n`$ for all sufficiently large primes. The value $`r_0`$ uses the actual support cardinality and can vary between sources of the same degree. [Finite-word atom theorem](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The two lifts are multiplicatively independent. If they lay on one rational line modulo torsion then units of log measure at most one on that line would have equal nonzero powers with exponents of magnitude at most $`C\max(d_1,d_2)`$, with an absolute $`C`$. Here each assigned degree is at most $`1+\log_2 |S_n|`$ since the first degree-many powers are independent. Making $`\delta`$ sufficiently small ensures the common powers would be visible within the excluded length $`\log p`$. [Common-power bound for two low-measure lifts on one line](subset-sums-of-products-of-two-unrelated-slow-multipliers.md#counting-modular-collisions-by-their-norms)

Let $`d=\max(d_1,d_2)`$ and $`e=[\mathbb Q(u,v):\mathbb Q(v)]`$. Pontreau's height-product inequality in the joint field, whose degree is at most $`d^2`$, gives the absolute estimate

```math
      e\gg \frac{d_1}{H_1 H_2(\log(3d))^{26}} .
```

Combining with the bound on $`r_0`$ cancels $`H_2`$ and gives $`e/r_0\gg d_1/[H_1(\log(3d))^{26}]`$. In the stated orientation $`d_1=d`$. Since $`H_1<1`$, we can force $`e\ge r_0`$ by choosing the absolute degree cutoff sufficiently large, then fixing $`\delta`$ as above. More generally the proof works in any orientation satisfying $`d_1\ge C H_1(\log(3d))^{26}`$, or directly whenever $`e\ge r_0`$. No degree cutoff depending on $`p`$ is needed in the larger-degree orientation. [Pontreau, Corollary I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3)

## The exact and weighted prime sieves

For an ordered catalogue pair choose one native binary representative in $`S_n(v)`$ for each distinct native endpoint. Put $`K=|S_n(v)|`$ natively, retaining only the bounded-measure, slow catalogue. The resulting digit alphabet and its representative words depend only on the pair and width. For $`1\le r\le\min(e,n)`$, the powers $`1,u,\ldots,u^{r-1}`$ are linearly independent over $`\mathbb Q(v)`$. Therefore every two distinct native $`r`$-digit words have a nonzero difference

```math
               D=\sum_{j\lt r} u^j (F_j(v)-G_j(v)),
```

where the polynomials are width-$`n`$ binary representatives. The value is an algebraic integer in a field of degree at most $`n^2`$. All individual conjugate moduli of the two units are at most $`\exp(O_\delta(1))`$. Consequently $`\log |N(D)|=O_\delta(n^3)`$ for $`D\ne0`$, uniformly in $`r\le n`$. At most $`O_\delta(n^3)`$ dyadic primes divide each such norm. Every extra collision at any common reduction is charged to one of those primes.

For exactness use the native signed alphabet $`D_v=S_n(v)-S_n(v)`$. Its cardinality equals the observed $`|A-A|`$ outside $`X^{4\delta+o(1)}`$ further primes. Indeed for native supports of size at most $`(2X)^\delta`$ it suffices to preserve every nonzero difference of two signed values, involving four endpoints. The same norm count and catalogue size give the bound. We take $`\delta<1/4`$. Equivalently one may use the existing exact two-word-sum lift, since complementing one binary word translates differences into sums.

In the sum with powers $`1,u,\ldots,u^{r-1}`$, count the distinct coefficient tuples in $`D_v^r`$. Every nonzero tuple gives a nonzero native value. Sum the prime-divisor estimate over the $`r`$ satisfying $`|D_v|^r\le(2X)^{1-\eta}`$, both widths and all catalogue pairs. This costs at most $`X^{1-\eta+o(1)}`$ primes. At every remaining prime, the condition $`|A-A|^r\le p^{1-\eta}`$ falls within the tests. Finally $`A-A`$ is a translate of $`A+A`$, and the sharp digit-alphabet comparison gives $`|A+A|\le K^{\log_2 3}`$ for every binary subset-sum set in any abelian group. This proves the universal cutoff. [Sharp digit-alphabet comparison](../../solved-conjectures/research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md)


For the remaining widths draw two native digit words independently and uniformly, each from the $`K^r`$ words. They may have unequal binary representation counts; the chosen representatives give a uniform distribution on actual digits. For a catalogue pair and $`r`$, the sum over dyadic primes of the probability that a nonzero $`D`$ has norm divisible by $`p`$ is $`O_\delta(n^3)`$, by expectation of the preceding bound. Summing over all catalogue pairs, both widths and the at most $`n`$ values of $`r`$ costs $`\exp(O_\delta(n/\log(2n)))`$. Markov's inequality then gives, outside $`o(X/\log X)`$ dyadic primes, a uniform excess collision probability at most

```math
                   X^{-1}\exp(O_\delta(n/\sqrt{\log(2n)}))=p^{-1+o(1)} .
```

Indeed the exceptional count for a threshold $`X^{-1}\exp(n/\sqrt{\log(2n)})`$ is at most $`X\exp(O_\delta(n/\log(2n))-n/\sqrt{\log(2n)})`$. The native collision probability is exactly $`K^{-r}`$. Cauchy–Schwarz on the modular law proves the support estimate. For the separate decoding claim, the number of digit words with a second preimage is at most the number of ordered collisions between distinct words. Dividing this count by $`K^r`$ bounds their fraction by $`K^r p^{-1+o(1)}`$. At $`r=r_0`$ one has $`K^{-r}\le p^{-1}`$.

## Five positions at Lehmer's number

For the fixed degree-ten Lehmer source the theorem on the sieves applies without the uniform smallness cutoff. At splitting primes the original support has $`K=p^{h+o(1)}`$, where $`h=\log_2\lambda=0.2342325\ldots`$, and exact native partition for large $`p`$. For conjugates in distinct reciprocal pairs the relative degree is eight in either orientation. Indeed the trace action is doubly transitive and the sign subgroup contains all even sign changes, so the stabilizer of an oriented root acts transitively on the eight roots in the remaining four pairs. Thus the critical number of digit positions is five. [Lehmer's trace group and root calculations](every-mixed-product-of-two-lehmer-conjugates-separates-binary-words.md)

The native signed digit alphabet has at most $`(Cn)^{10}\lambda^{n-1}=p^{h+o(1)}`$ distinct values by packing its embedding box. At all good splitting primes the walks with two, three and four positions therefore have exactly $`K^2,K^3,K^4`$ distinct endpoints, as $`4h<1`$. Five positions cover the entire prime field with the representation counts proved below, while $`K^5>p`$ forces some collisions. More generally, for every fixed Salem source $`1<\lambda<2`$ the native signed and binary support sizes both have logarithms $`n\log\lambda+O_\lambda(\log(2n))`$. Thus whenever the relative degree permits, the exact sieve decodes every digit word at $`K^r\le p^{1-\eta}`$ in this fixed-source regime. These are estimates for the mixed walk with the given original digit alphabet. The original binary support at one arbitrary high-order multiplier still lacks a uniform exponential lower bound.

## Fourier energy at five positions for the degree-ten source

Keep Lehmer's source, and write $`h=\log_2\lambda`$. On a density-one set relative to the splitting primes, five independent **uniform digits from the observed support** have total variation distance from uniform at most $`p^{(1-5h)/2+o(1)}`$. With nine positions every residue has

```math
               \frac{K^9}{p}\left(1+O\!\left(p^{1-9h/2+o(1)}\right)\right)
```

digit representations, uniformly in the residue. The exponents for the total variation distance at five and the relative pointwise error at nine are respectively $`-0.0855813\ldots`$ and $`-0.0540463\ldots`$.

To prove this, let $`M=\mathbb Q(u,v)`$ for two conjugates in different reciprocal pairs. Its degree is $`80`$ and its degree over the digit field is eight. For each dyadic width use the native law $`\nu_5`$ obtained from five independent digits chosen uniformly from $`S_n(v)`$. Its squared $`\ell^2`$ norm is exactly $`K^{-5}`$ by field independence. At every embedding $`\tau`$, its support fits inside the disk of radius $`5n\max(1,|\tau u|)^4\max(1,|\tau v|)^{n-1}`$. The product of these radii over all eighty embeddings satisfies

```math
                              V\le (5n)^{80}\lambda^{8(4+n-1)}=X^{8h+o(1)}.
```

The powers of eight arise because each original conjugate of either unit occurs eight times. The field discriminant is fixed and $`8h<2`$. The rectangular large sieve in $`M`$ consequently bounds the sum of the nontrivial Fourier energies over all degree-one prime ideals above the dyad by

```math
 \sum_{X\lt p\le2X}\sum_{N\mathfrak p=p}\sum_{a\in\mathbb F_p^\times}
 |\widehat\nu_{5,\mathfrak p}(a)|^2
       \ll_M (V+|\Delta_M|X^2)K^{-5}=X^{2-5h+o(1)}.
```

Use the estimate for the at most two widths and finitely many ordered pairs. Markov's inequality with an additional subpower factor, for example $`\exp(\sqrt{\log X})`$ to dominate all fixed powers of $`\log X`$, gives $`E_5=\sum_{a\ne0}|\widehat\nu_{5,\mathfrak p}(a)|^2\le p^{1-5h+o(1)}`$ except on $`o(X/\log X)`$ primes. Splitting in the fixed normal field has positive density, so the resulting relative density is one there. At these primes the reduced law is exactly that using the observed digits, by injectivity of the digit reduction. [Rectangular large sieve, estimate (2)](../../solved-conjectures/research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible)

With unnormalized finite-field Fourier transform on the probability law, Parseval gives $`\sum_z|\nu_5(z)-1/p|^2=E_5/p`$. Every missing residue contributes $`1/p^2`$. Cauchy–Schwarz bounds total variation by $`\sqrt{E_5}/2`$. Four positions are exactly injective at the retained primes, so their uniform-digit Fourier energy is $`E_4=p/K^4-1`$. The nine-position law is a convolution of these two independent blocks with a nonzero dilation on the second one. Multiplication by this dilation permutes frequencies. Fourier inversion and Cauchy–Schwarz bound the relative pointwise error by $`\sqrt{E_4E_5}\le p^{1-9h/2+o(1)}`$. The exponent is strictly negative, giving coverage and the stated representation count. The numerical threshold $`4h<1<5h`$ can also be checked by rational arithmetic from $`1.176<\lambda<1.177`$ and $`1.177^4<2<1.176^5`$.


## Sharp coverage at five positions

For this section write $`A=S_n(v)`$ for the native binary digit set and identify its reduction with the observed alphabet. In addition to the law with uniform $`A`$-digits, use the native alphabets

```math
             t=\lfloor n/2\rfloor,\qquad B=S_t(v^2),\qquad 2A=A+A.
```

Both have cardinality $`p^{h+o(1)}`$ uniformly on the dyad, where $`h=\log_2\lambda`$. For $`2A`$ the lower bound follows by inclusion of $`A`$ and the upper bound by packing the embedding box for digits $`0,1,2`$. For $`B`$, the conjugate $`\lambda^2`$ satisfies $`1<\lambda^2<2`$. Its real subset sums at width $`t`$ have gaps at most one. Indeed, the union of unit intervals based at those sums is $`[0,1+\sum_{j<t}\lambda^{2j}]`$, by induction using $`\lambda^2\le2`$. Thus there are at least $`\lambda^{2(t-1)}`$ different sums. Since $`2t\in\{n-1,n\}`$ and $`B\subset A`$, this gives the asserted rate. All three alphabets reduce injectively for sufficiently large splitting primes. Each difference at the original unit has norm at most $`(2n)^{10}\lambda^{n-1}<p`$ if nonzero, as $`h<1`$. In particular $`B+vB\subset A`$ before and after reduction, by choosing the even and odd binary sites independently.

For each $`C\in\{A,B,2A\}`$ let $`\nu_C`$ be the law of the five-position reading with independent uniform digits from $`C`$. Its native squared $`\ell^2`$ norm is $`|C|^{-5}`$ by the same relative degree eight. The radii in the preceding large-sieve argument increase by at most a factor two for $`2A`$ and work without increase for $`B\subset A`$. Their products are still $`X^{8h+o(1)}`$. Thus on a single relative density-one set of completely splitting primes all three reduced laws have nontrivial Fourier energy at most $`p^{1-5h+o(1)}`$. This is simultaneous over all the ordered noninverse conjugate pairs. In detail, besides the at most $`X^{4h+o(1)}`$ primes from exact four-position decoding, each of the finitely many laws and widths discards $`o(X/\log X)`$ rational primes from the dyad by the rectangular sieve. The union has relative density zero among the completely splitting primes by the prime number theorem for this fixed Frobenius class. There is no assumption about the distribution of discriminants of varying fields.

Write $`R_5(z)`$ for the number of genuine ordered $`A`$-digit words with endpoint $`z`$. Put $`E=p^{1-5h+o(1)}`$, which tends to zero. The convolution of $`\nu_B`$ with its dilation by $`v`$ is pointwise between $`(1-E)/p`$ and $`(1+E)/p`$, by Fourier inversion and Cauchy–Schwarz. On the digit level it uses $`b+vb'`$, with independent uniform $`b,b'\in B`$. A single $`A`$-digit has at most $`|B|`$ such representations, since choosing $`b`$ determines $`b'`$. Thus each ordered $`A`$-digit word has probability at most $`|B|^{-5}`$ under this auxiliary law, and

```math
                         R_5(z)\ge (1-E)|B|^5/p .
```

For the upper bound convolve $`\nu_{2A}`$ with the reflected law of $`\nu_A`$. The same Fourier argument puts its mass at every residue below $`(1+E)/p`$. Each original $`a\in A`$ has at least $`K`$ representations $`(a+b)-b`$ with $`a+b\in2A`$, $`b\in A`$. Hence before applying the five-position reading this auxiliary law gives every original digit at least $`1/|2A|`$ mass, and every ordered original word at least $`|2A|^{-5}`$. Therefore, at every residue,

```math
     (1-E)|B|^5/p\ \le\ R_5(z)\ \le\ (1+E)|2A|^5/p,
               \qquad R_5(z)=p^{5h-1+o(1)}.
```

The exponent is $`5h-1=0.1711626\ldots`$ and the error in the exponent is uniform in $`z`$. These are counts of distinct observed digit words, so repeated binary representatives for a digit do not increase the count. Four positions cannot cover because $`K^4=p^{4h+o(1)}<p`$. The nine-position estimate above gives the stronger relative asymptotic $`1+o(1)`$ for the uniform-digit representation count.
