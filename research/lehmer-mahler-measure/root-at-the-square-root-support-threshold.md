# Native roots for binary supports at and above the square-root threshold

Let $`S_n(x)`$ be the sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, and write $`s_n(x)=|S_n(x)|`$. A multiplier is eligible if its order is at least $`(\log_2 p)^2`$. Fix $`0<\delta<1`$, a sufficiently large $`C`$ depending on $`\delta`$, and $`n=\lceil C\log p\rceil`$. The following conclusions hold for a threshold $`T_p=p^{\delta+o(1)}`$, outside a density-zero set of primes.

- Every eligible $`x`$ with $`s_n(x)\le T_p`$ is a root modulo $`p`$ of a monic irreducible nontorsion unit polynomial $`P`$. At a complex root $`\alpha_P`$, its native support satisfies $`s_n(x)\le s_n(\alpha_P)\le(1+p^{-\eta})s_n(x)`$, for some fixed $`\eta=\eta(C,\delta)>0`$. The number of such multipliers is at most $`p^{\Gamma_C(\delta)+o(1)}`$.
- If $`\delta<1/\log_2 3`$, then the complete binary collision partition agrees at $`x`$ and $`\alpha_P`$. The eligible multipliers are exactly the disjoint union of the reduced root sets of all monic irreducible nontorsion unit polynomials with $`s_n(\alpha_P)\le T_p`$. Thus the catalog can be filtered at any smaller cutoff using the exact native size. This includes $`T_p=\sqrt p`$ and $`T_p=p^{1/2+\kappa/\log\log p}`$ for every fixed $`\kappa`$.

For $`u=\delta/C`$ and $`L>1`$ defined by $`L e^{-L}=u`$, the full-width exponent is

```math
       \Gamma_C(\delta)=\frac{\delta}{2L}
           \left(u+\frac{113}{2940}u^3+O(u^4)\right).
```

The constant in the remainder is absolute. The count uses the native degree–measure estimate at width $`n`$. The preliminary root construction below uses a shorter window but holds at every sufficiently large prime. [Native degree–measure tradeoff and polynomial count, (5)–(6)](counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials)

## A short list containing a root at every prime

Let $`a=1/(\pi e^3)`$. Choose a positive integer $`j=O(\log(2C/(1-\delta)))`$ such that

```math
         \frac Cj\,|\log(1-e^{-aj})|<\frac{1-\delta}{2}.
```

For instance $`j=\lceil a^{-1}\log(8C/(1-\delta))\rceil`$ works for $`C\ge1`$. Increase $`C`$ as needed so that $`C>2j`$, $`j/C<\log(1.3247)`$ and $`\sigma=j/(2C)<1-\delta`$. Put $`n_0=\lfloor n/j\rfloor`$.

For $`t\le n_0`$ take the lattice of integral polynomials of width $`t`$ vanishing at $`x`$ modulo $`p`$. Write $`k_t`$ for the number of slopes strictly above $`1`$ in its Euclidean stable filtration. If $`k_t=0`$, use the fair-bit case of the mixing bound at level $`w=1`$. Its derivation bounds the absolute sum of the nontrivial Fourier coefficients using Hölder on $`j`$ shifted blocks and the Gaussian mass of the dual lattice after scaling by $`e`$. With fair digit collision deficit $`1-\sum_i\Pr(i)^2=1/2`$, equation (4) there gives the mass bound

```math
 p\max_z\Pr\left(\sum_{i=0}^{jt-1}\varepsilon_i x^i=z\right)
       \le (1-e^{-aj})^{-t}.
```

Reciprocating shows $`s_n(x)\ge s_{jt}(x)\ge p(1-e^{-aj})^t> T_p`$ for all large $`p`$. Hence at any small-support mark all $`k_t`$ for $`1\le t\le n_0`$ are positive. [Fourier and Gaussian estimate, (4)](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#mixing-with-one-use-of-each-consecutive-position)

Now $`1>2\log p/n_0`$ for large $`p`$. Apply the last equal-codimension step of the stable filtration at width $`n_0`$. The codimensions satisfy $`k_t\le\lfloor\log p\rfloor`$. The consecutive padding maps give an equal-codimension pair at some $`t\ge n_0-k_t`$, where the low space consists of the multiples of one primitive polynomial. Its saturated lattice vanishes at $`x`$, and the determinant bound there is $`\log p>(n_0-2k_t)\log M(P_0)+k_t`$ for the primitive generator $`P_0`$. Thus an irreducible factor $`P`$ vanishing at $`x`$ satisfies

```math
        \deg P\le\lfloor\log p\rfloor,\qquad
        \log M(P)<\frac{\log p}{n_0}=\frac jC+o(1).
```

The order assumption excludes cyclotomic factors, whose reduced orders are $`O((1+\deg P)^{3/2})`$. The root is nonzero and the measure is below two, so both endpoint coefficients are units. [Last equal-codimension step and determinant bound, (2)](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)

On $`X<p\le2X`$ these candidate polynomials form a single list of size at most $`X^{\sigma+o(1)}`$. Indeed, Dubickas–Konyagin bounds the count up to a sufficiently small fixed measure cap $`U>1`$ at degree $`d`$ by $`U^{(1/2+o(1))d}`$ as $`d\to\infty`$. Sum over degrees through $`\log(2X)`$, taking a fixed log cap just above $`j/C`$ and then decreasing it to $`j/C`$. Bounded degrees contribute only a bounded number. [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

## Comparing support sizes at the full width

Fix one of the $`O_C(1)`$ possible widths on the dyad and write $`T=X^{\delta+o(1)}`$ for a common upper bound for $`T_p`$. For each preliminary polynomial $`P`$, choose one binary representative per distinct native value at width $`n`$. A difference $`F`$ of distinct representatives has nonzero integral norm of log absolute value at most $`(\deg P)\log n+n\log M(P)`$. Across the dyad it vanishes at at most $`O_C(\log(2n))`$ pairs $`(p,x)`$ with $`P(x)=0`$. Indeed distinct roots at one prime give comaximal ideals of index $`p`$ in the power order. The product of their indices divides the absolute norm whenever all those roots annihilate the difference.

Draw two representatives independently and uniformly. Summed over reduced roots, their extra collision probability above the native contribution $`1/s_n(\alpha_P)`$ is at most $`O_C(\log(2n))`$ per label. Cauchy–Schwarz bounds the modular collision probability below by $`1/s_n(x)`$. Thus if $`s_n(x)\le T`$ and $`s_n(\alpha_P)>(1+p^{-\eta})s_n(x)`$, the extra probability is $`\gg X^{-\eta}/T`$. Choose $`0<\eta<1-\delta-\sigma`$. The offending pairs across the list number at most $`X^{\sigma+\delta+\eta+o(1)}=o(X/\log X)`$. Every native equality reduces, giving the opposite inequality $`s_n(x)\le s_n(\alpha_P)`$. This proves the claimed size comparison for all small marks simultaneously. [The uniform representative norm charge](counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support)

Every remaining small multiplier therefore has a label in the pool of all monic irreducible nontorsion units with $`s_n(\alpha_P)\le2T`$. This pool is defined independently of the modular roots. Its degrees are below $`n`$ since $`2^n>2T`$. The full-window native bound gives at most $`X^{\Gamma_C(\delta)+o(1)}`$ members, using $`\log(2T)/n=\delta/C+o(1)`$. Multiplication by at most $`n`$ roots per polynomial preserves the exponent. This count applies for every fixed $`\delta<1`$ under the stated choice of $`C`$.

## When every binary collision lifts

Suppose $`\delta<1/\log_2 3`$. Increase $`C`$ so that $`\Gamma_C(\delta)+\delta\log_2 3<1`$ and $`2\Gamma_C(\delta)<1`$. Central symmetry and the sharp digit-alphabet comparison bound the number of distinct signed native values at every label in the full pool by

```math
   |S_n(\alpha_P)-S_n(\alpha_P)|
      = |2S_n(\alpha_P)|\le (2T)^{\log_2 3},
```

where $`2S`$ denotes a sumset. Choose a representing word for each nonzero signed value. Its norm can introduce only $`O_C(\log(2n))`$ primes on the dyad, by the norm bound and the bounded native log measures. The resulting deletion costs at most $`X^{\Gamma_C(\delta)+\delta\log_2 3+o(1)}=o(X/\log X)`$. All remaining reductions of the full pool preserve the complete binary partition. [Sharp digit-alphabet comparison](sharp-comparison-of-digit-alphabets-for-subset-sums.md)

Distinct labels can reduce to the same root only at a divisor of their nonzero resultant. Bounded measure and degrees $`O_C(\log X)`$ bound its logarithm by $`O_C((\log X)^2)`$, so this costs $`X^{2\Gamma_C(\delta)+o(1)}=o(X/\log X)`$ primes. Delete also divisors of each label's nonzero resultants with $`T^i-1`$ for $`i\le(\log_2(2X))^2`$, at a total cost $`X^{\Gamma_C(\delta)+o(1)}`$. All reduced roots are now eligible and the root sets are disjoint. Filtering the full pool at the true threshold $`T_p`$ proves both directions of the exact catalog.

An exact finite example illustrates the square-root cutoff. At $`p=161627=402^2+23`$ the roots of $`T^3-T-1`$ are $`56410,108888,157956`$, of orders $`80813,766,161626`$. At width twelve the native root and all three reductions have $`402`$ values, and at width thirteen all have $`568`$. To reproduce the counts, start the power vector at $`(1,0,0)`$ and iterate $`(a,b,c)\mapsto(c,a+c,b)`$ in the basis $`1,\alpha,\alpha^2`$. Subset sums give $`402`$ vectors and $`2853`$ differences at width twelve, and evaluation at each listed root is injective on the binary values.

## A square-root argument without Gaussian mixing

At $`T_p=p^{1/2+\kappa/\log\log p}`$, $`0\le\kappa\le10^{-6}`$, there is another route to the preliminary list. Let $`m=\lfloor n/2\rfloor`$ and $`M=\sqrt{2X}/(\log X)^3`$. The common upper bound $`T=(2X)^{1/2+\kappa/\log\log X}`$ works on the dyad.

If $`s_m(x)\le M`$, the averaged discriminant estimate for a difference $`F`$ of two fair binary words, conditioned to be nonzero, gives a marked irreducible factor with $`a_P=\Pr(P\mid F)\ge1/(4M)`$, outside $`O_C(M^2\log(2m))`$ pairs. Here $`2^{-m}=o(1/M)`$. Summing the representative norm budgets at width $`m`$ over these frequent factors costs only $`O_C(M\log(2m))`$ by combining $`1\le4Ma_P`$, $`\sum_Pa_P\deg P\le m`$ and $`\sum_P a_P\log M(P)\le\mathbb E\log M(F)\le\tfrac12\log m`$. If $`s_m(\alpha_P)>2M`$, the extra collision probability is at least $`1/(2M)`$. This discards $`O_C(M^2\log(2m))=o(X/\log X)`$ further pairs and leaves native labels counted by $`X^{\Gamma_{C/2}(1/2)+o(1)}`$. The signed words have unit endpoint coefficients after trimming zeros, and the order condition excludes cyclotomic labels. [Averaged factor estimate, (3)](counting-small-binary-supports-at-a-fixed-positive-exponent.md#a-short-list-of-factors-on-the-full-window)

If $`s_m(x)>M`$, let $`A=S_m(x)`$. Central symmetry, Ruzsa's triangle inequality and $`A+x^m A=S_{2m}(x)\subseteq S_n(x)`$ give $`K=|A+A|/|A|\le(T/M)^2`$. For $`R=\max(1,\lceil7\log_2 K\rceil)`$ we have $`R\log\log p\le(14\kappa/\log2+o(1))\log p`$. The growing-doubling inverse applies with $`\epsilon=2/5`$. It gives a marked factor of degree $`O(\log p/\log\log p)`$ and log measure at most $`(1+o(1))\log p/m`$. At large $`C`$ these add only $`X^{o(1)}`$ admissible unit polynomials. Thus one can start the full-width comparison with this list and $`\sigma=\Gamma_{C/2}(1/2)<1/2`$ in place of the lattice list. [Growing-doubling inverse, (1)–(2)](an-all-prime-inverse-for-binary-power-supports-with-growing-doubling.md)

If the infimum $`h_*`$ of nontorsion unit binary support rates is positive and $`C h_*>\delta`$, the near-equality of support sizes already excludes all eligible small marks on the density-one set, for every fixed $`\delta<1`$ and the stated sufficiently large $`C`$. At the exact threshold $`T_p=p^\delta`$ equality $`C h_*=\delta`$ also suffices because $`s_n(\alpha)\ge2\exp((n-1)h_*)\ge2e^{-h_*}p^\delta`$ and $`h_*<\log2`$, for instance from the golden ratio and its signed relation. Moreover, under a Mahler gap the preliminary construction alone rules out $`s_n(x)\le T_p`$ at every sufficiently large prime once $`C`$ is large enough that $`j/C`$ lies strictly below that gap. [Finite-width factor from one shared digit](one-shared-digit-in-binary-subset-sums.md)
