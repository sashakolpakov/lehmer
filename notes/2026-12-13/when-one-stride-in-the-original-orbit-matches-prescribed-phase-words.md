# When one stride in the original orbit matches prescribed phase words

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbf F_p^\times`$ have order $`m>\sqrt p`$. For $`h\in\mathbf F_p`$ let $`W(h)`$ record which of $`q`$ equal half-open arcs contains $`hx^j/p\bmod 1`$ at each $`0\le j\lt n`$. Fix $`q\ge2`$, a Hamming error fraction $`0<b<1-1/q`$ and a stride-window exponent $`0<\gamma<1/2`$. The cuts may be translated separately at every site. When the cuts are constant across sites, the records $`W(gx^s)`$ are precisely the ordinary successive windows of the actual circular word on the coset $`g\langle x\rangle`$.

Write $`Y`$ for the number of ordinary binary subset sums of the $`n`$ powers. Along any sequence of such marks with $`\ln Y=o(n)`$, for each fixed $`r`$ a proportion tending to one of the target tuples $`(h_1,\ldots,h_r)\in\mathbf F_p^r`$ has the following property simultaneously for every exponent interval $`J`$ of length $`p^\gamma\le |J|\le m`$ and for every $`g\ne0`$. There is a $`k\in J`$ coprime to $`m`$ with

```math
             d_{\rm Ham}(W(gx^{ik}),W(h_i))\le bn
                     \qquad(1\le i\le r).                                \tag{1}
```

The $`r`$ windows may be required to be pairwise disjoint on the orbit. The same bound permits arbitrary nonzero $`g_i`$ in place of the common $`g`$. Conversely, if $`\ln Y\ge c_0 n`$, some fixed $`r=r(c_0,b,q)`$ makes the proportion of target tuples achievable by (1) exponentially small, even when both the common starting coset representative $`g`$ and the stride $`k`$ can be chosen after seeing the targets. Thus bounded failure of simultaneous matching on the high-order marks in a density-one set of primes is equivalent to the uniform exponential subset-sum bound in Lehmer's conjecture. Here probability over targets gives equal weight to each seed, counting the multiplicities of their words. [Finite covering and the prime quantifiers](covering-half-the-prime-phase-words-with-a-quarter-of-the-bits-wrong.md)

## Controlling the cuts simultaneously on a large set of seeds

Put $`F(u)=\prod_{j<n}\cos^2(\pi ux^j/p)`$ and $`e^{-E}=p^{-1}\sum_u F(u)`$. This is the fair subset-sum collision probability, so $`E\le\ln Y`$. Use normalized Fourier coefficients on the field. The expansion of $`F`$ has nonnegative coefficients with sum $`F(0)=1`$. All translates therefore have Fourier coefficient absolute sum one. Also

```math
                 F(u)\le\exp\!\left[-4\sum_{j\lt n}
                          \|u x^j/p\|_{\mathbf R/\mathbf Z}^2\right].
```

For $`0<\eta<1/(2q)`$, define $`G_\eta`$ to be the seeds with at most $`bn/2`$ sites at distance at most $`\eta`$ from a cut. Each single phase is uniform on the field grid, so $`|G_\eta|/p\ge1-(4q/b)(\eta+1/p)`$ by Markov. For $`h\in G_\eta`$ there is a uniform implication

```math
       d_{\rm Ham}(W(v),W(h))>bn
               \quad\Longrightarrow\quad F(v-h)\le e^{-2bn\eta^2}.       \tag{2}
```

Indeed at least $`bn/2`$ mismatches must cross a cut from a starting phase at distance greater than $`\eta`$ from every cut.

Let $`(V_1,\ldots,V_r)`$ be any random field vector whose nonconstant joint additive Fourier coefficients have magnitude at most $`\Delta`$. Expand the product of $`F(V_i-h_i)`$ by Fourier inversion. Its constant contribution is $`e^{-rE}`$ and the error is at most $`\Delta`$ since the absolute coefficient sum is one. The product is at most one, and whenever one comparison fails at a target tuple in $`G_\eta^r`$ its value is at most the right side of (2). Consequently

```math
 \Pr\{d_{\rm Ham}(W(V_i),W(h_i))\le bn\ \text{for all }i\}
                    \ge e^{-rE}-\Delta-e^{-2bn\eta^2}.                   \tag{3}
```

This finite inequality allows arbitrary deterministic target choices in $`G_\eta^r`$.

## A generating stride from each long interval

Choose $`k`$ uniformly from $`J`$ with $`\gcd(k,m)=1`$, and put $`V_i=g_i x^{ik}`$. For fixed $`r,\gamma`$ its nonconstant joint Fourier coefficients are $`O(p^{-\kappa})`$ with $`\kappa=\kappa(r,\gamma)>0`$. To verify this, use Möbius inversion for coprimality. The summand indexed by a squarefree divisor $`d\mid m`$ reads successive powers of the bases $`x^{id}`$ on an interval of length $`|J|/d+O(1)`$. For $`d\le p^{\gamma/4}`$, the orders of the active bases and their pairwise ratios are at least $`m/(rd)>p^{\gamma/4}`$ eventually, and the interval length also exceeds $`p^{\gamma/4}`$. Bourgain's incomplete sparse exponential-sum theorem gives a power saving, uniform in the nonzero active coefficients and the interval's offset. Sum over the divisors, of which there are $`p^{o(1)}`$. For $`d>p^{\gamma/4}`$, the trivial bounds total at most $`p^{o(1)}(|J|p^{-\gamma/4}+1)`$. The normalizing number of eligible strides is $`|J|\phi(m)/m+O(\tau(m))=|J|p^{-o(1)}`$. This proves the stated bias estimate. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5) · [Coprime restriction on a common shift](../2026-12-09/which-projections-control-simultaneous-binary-mixing-at-several-generators.md)

Take any $`\eta\to0`$ so slowly that $`n\eta^2/(1+E)\to\infty`$. For fixed $`r`$, (3) gives success probability at least $`(1-o(1))e^{-rE}`$ relative to the eligible strides, uniformly over $`h_i\in G_\eta`$ and the specified intervals and $`g_i`$. These tuples have density tending to one. With a common $`g`$, intersection of two windows requires $`(i-j)k\equiv s\bmod m`$ for some $`|s|<n`$. There are $`O_r(n)`$ exceptional strides in an interval of length at most $`m`$. The preceding lower count is $`|J|p^{-o(1)}`$, so the windows can be required to be disjoint.

For the converse let $`B`$ be the maximal number of positions with distinct binary subset sums. Every radius-$`bn`$ record ball has seed mass at most $`C_1 e^{-c_1B}`$. For each fixed pair $`(g,k)`$ independent targets all fall in the required balls with probability at most $`(C_1e^{-c_1B})^r`$. A union bound over fewer than $`p^2`$ pairs and the Sauer estimate $`Y\le\sum_{j\le B}\binom nj`$ yield the converse for $`\ln Y\ge c_0 n`$. In particular a fixed missing tuple in $`G_\eta^r`$, at fixed $`\eta>0`$, forces $`E\ge c_{r,b,\eta,\gamma}n`$ for all sufficiently large marks, directly by (3). [Uniform mass bound for translated record balls](covering-half-the-prime-phase-words-with-a-quarter-of-the-bits-wrong.md#two-bounds-in-the-finite-cyclic-group)

## A length estimate when the subgroup exceeds the square-root scale by a power

Take the full interval of $`m`$ exponents and suppose $`m\ge p^{1/2+\xi}`$ for fixed $`\xi>0`$. For $`V_i=g_i u^i`$ with $`u`$ uniform on the generators of $`\langle x\rangle`$, the Fourier-bias estimate is now $`\Delta\le r p^{-\xi+o(1)}`$ for $`1\le r\lt p`$. Indeed, use Möbius inversion over all subgroups of $`\langle x\rangle`$ and expand each subgroup indicator in multiplicative characters of the field with total absolute Fourier coefficient sum one. Each mixed complete sum of the nonconstant polynomial phase $`\sum_i a_i g_i u^i`$ and a multiplicative character is $`O(r\sqrt p)`$ by Weil's bound. Divide the total error by $`\phi(m)`$. [Mixed polynomial character bound](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)

Fix $`\eta>0`$ small enough that $`G_\eta`$ contains at least half the seeds. Formula (3) gives interpolation for every target tuple in $`G_\eta^r`$ whenever $`r(E+1)\le c_{b,\eta,\xi}\ln p`$ with a sufficiently small constant. Conversely, even with a free starting representative, independent uniform targets on $`G_\eta`$ have total success probability at most $`p^2(2C_1e^{-c_1B})^r`$. Thus, when $`E=o(n)`$ and $`B\to\infty`$, the largest length at which **every** such tuple is attainable lies between constant multiples of $`n/(E+1)`$ and $`n/B`$. For the hypothetical Salem reductions with $`H=\ln M\to0`$ and $`d\ln(2n)=o(nH)`$, the length has order $`1/H`$: there $`E\le\ln Y=(1+o(1))nH`$ and the sharper uniform ball-mass bound is $`\exp[-(1-b/(1-1/q)-o(1))nH]`$. An absolute upper bound for the length on all required high-order marks would force the uniform Lehmer gap and remains open. [Sharp count of observed records](the-sharp-cost-of-too-few-arc-visits-at-a-salem-reduction.md#how-many-words-cover-the-observed-phase-records)
