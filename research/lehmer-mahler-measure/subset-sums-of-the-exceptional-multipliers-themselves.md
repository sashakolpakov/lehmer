# Subset sums of the exceptional multipliers themselves

Write $`E_p(C,\delta)`$ for the multipliers $`y\in\mathbb F_p^\times`$ of order at least $`(\log_2p)^2`$ for which the binary sums $`S_n(y)`$ on $`1,y,\ldots,y^{n-1}`$, $`n=\lceil C\log p\rceil`$, have size at most $`p^\delta`$. For a set of residues $`D`$, let $`\Sigma D`$ denote the sums of subsets of $`D`$, using each residue once. Logs without a subscript are natural.

**If Lehmer fails**, fix any $`C,\delta,L>0`$ and $`0<a<1`$. At a set of primes of positive lower density there is an ordered list of more than $`L\log p`$ distinct elements of $`E_p(C,\delta)`$. Each has $`|2S_n(y)|/|S_n(y)|\ge p^\kappa`$ for some fixed $`\kappa>0`$. For every consecutive sublist of length $`k`$, its sum with independent fair binary coefficients has collision probability at most

```math
             2^{-k}+\frac{\exp(A(\log p)^a)}{p}.                         \tag{1}
```

Here $`A`$, $`\kappa`$ and the lower density may depend on the fixed parameters. Every such sublist is dissociated (all binary words have distinct sums) if $`k\log3\le\log p-A(\log p)^a`$, after increasing $`A`$. By Cauchy–Schwarz its number of distinct sums is at least the reciprocal of (1). If $`k\log2\le\log p-2A(\log p)^a`$, the fraction of words having another word with the same sum is at most $`\exp(-A(\log p)^a)`$.

**Unconditionally**, these conclusions hold whenever a fixed nontorsion algebraic unit $`\alpha`$ has $`C h_{\mathrm{bin}}(\alpha)<\min(\delta,1)`$, where $`h_{\mathrm{bin}}(\alpha)=\lim_{j\to\infty}j^{-1}\log|S_j(\alpha)|`$. Concatenation gives this limit by subadditivity. The archimedean embedding bound gives $`h_{\mathrm{bin}}(\alpha)\le\log M(\alpha)`$, so failure of Lehmer supplies such a source for every $`C,\delta>0`$. Lehmer's degree-ten Salem number supplies an unconditional example when $`C\log(1.176280818\ldots)<\min(\delta,1)`$. The small-support and doubling conditions concern powers of each individual multiplier. The lower bounds from (1) concern sums across different multipliers.

## A common number field for the labels

Fix such an $`\alpha`$ with minimal polynomial $`P`$, and put $`K=\mathbb Q(\alpha)`$. Every $`b`$th root $`\beta`$ of $`\alpha`$ has relative degree $`e=[K(\beta):K]\gg_\alpha b`$. Indeed, its relative norm is a root of unity times $`\beta^e`$, so its absolute logarithmic Weil height is $`e h_{\mathrm{W}}(\alpha)/b`$. It is a nontorsion unit of the fixed field $`K`$, where its height has a positive lower bound by Northcott's theorem. Thus $`P(T^b)`$ has $`O_\alpha(1)`$ irreducible factors, each of degree comparable to $`b`$. Their Mahler measures are at most $`M(P)`$, by multiplicativity and $`M(P(T^b))=M(P)`$.

On a dyad $`X<p\le2X`$, set $`B=\lfloor s\log X\rfloor`$. Choose $`C h_{\mathrm{bin}}(\alpha)<\theta<\min(\delta,1)`$. For small enough fixed $`s>0`$, every $`B/2<b\le B`$ and every $`\beta^b=\alpha`$ have $`|S_n(\beta)|\le p^\theta`$. Group the sites by their exponents modulo $`b`$. The block lengths are $`\lfloor n/b\rfloor`$ or $`\lceil n/b\rceil`$, and for all sufficiently long blocks the native log size per site is strictly smaller than $`\theta/C`$, with a fixed margin. Multiplying bounds all native and reduced binary supports. Also choose $`s`$ so $`\deg(\beta)\le b\deg(P)\le n`$. The independent first $`\deg(\beta)`$ powers and the native box-doubling bound give $`|2S_n(\beta)|/|S_n(\beta)|\ge(3/2)^{\deg(\beta)}`$. [Native doubling in terms of degree](bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling).

To retain this gain after reduction, sample two independent uniform elements of the native ternary support of size $`T=|2S_n(\beta)|`$. Represent each by one ternary word. For distinct elements their difference has nonzero norm of log absolute value at most $`\deg(\beta)\log(2n)+n\log M(P)`$. Thus its reduction can vanish somewhere above only $`O_\alpha(\log\log X)`$ primes in the dyad. Averaging over pairs gives the same upper bound for the sum of the excess collision probabilities over primes, taking the largest among reductions at each prime. There are $`O_{\alpha,C}(\log X)`$ choices of factor, denominator and length. Markov's inequality outside $`o(X/\log X)`$ primes therefore bounds every modular collision probability by $`1/T+(\log X)^4/X`$. Dividing the resulting lower bound for the ternary size by the binary size gives reduced doubling at least

```math
 \tfrac12 \min\left((3/2)^{\deg(\beta)},\,
                    \frac{X}{p^\theta(\log X)^4}\right)\ge p^\kappa
```

for some fixed $`\kappa>0`$ and all sufficiently large $`X`$. Eligibility of all these roots outside a density-zero set follows by the nonzero norms of $`\alpha^j-1`$ through the order cutoff. [Uniform native representatives and the norm estimate](binary-sums-at-power-preimages-of-a-fixed-unit.md#exact-equalities-and-support-size-after-reduction).

Take $`m`$ to be the product of the primes up to a large fixed $`z`$, including those ramified in the splitting field of the source. Write $`Y=\lfloor B^a\rfloor`$. Use denominators $`b=tv`$ with $`t\mid m`$, $`(v,m)=1`$, and with every prime power dividing $`v`$ at most $`Y`$. The decomposition is unique. All these $`b`$ divide

```math
 D=m\mathop{\mathrm{lcm}}(1,\ldots,Y),\qquad \log D=O_m(Y).
```

The estimate is Chebyshev's bound for the sum of the logarithms of primes over prime powers up to $`Y`$. For each irreducible factor of $`P(T^D)`$, fix one root $`\gamma`$ with $`\gamma^D=\alpha`$ by choosing a conjugate, and fix a primitive $`m`$th root $`\zeta_m`$. For each allowed $`b`$ put $`\zeta_t=\zeta_m^{m/t}`$ and keep the labels

```math
                \zeta_t^j\gamma^{D/b},\qquad 0\le j<\varphi(t).
```

They are rationally linearly independent for each choice of factor. Over $`K(\zeta_m)`$ the degree of $`\gamma`$ is at least $`c_\alpha D/[K(\zeta_m):K]`$ by the relative norm bound. All the exponents $`D/b`$ are distinct across denominators and are below that degree for large $`X`$. At any single denominator the $`\varphi(t)`$ displayed powers of $`\zeta_t`$ are rationally independent. The common field $`K(\zeta_m,\gamma)`$ has degree $`O_{\alpha,m}(D)`$. Every complex embedding of every label has modulus bounded by $`\max(1,\max_\sigma|\sigma\alpha|)`$.

## Keeping enough labels in the prime field

Require $`p`$ to split completely in the splitting field of the whole polynomial $`P(T^m)`$. Fix a reduced root $`x_0`$ of the source, which is an $`m`$th power, and keep exactly the denominators above with $`(v,p-1)=1`$. Let $`V`$ be the least common multiple of their $`v`$ (one for an empty list). Then $`(V,p-1)=1`$ and $`mV\mid D`$. There is a $`u\in\mathbb F_p`$ with $`u^{mV}=x_0`$. In the algebraic closure take $`r`$ with $`r^{D/(mV)}=u`$. All the required $`r^{D/b}=u^{mV/b}`$ belong to $`\mathbb F_p`$. Since $`P(r^D)=0`$, some irreducible factor of $`P(T^D)`$ vanishes at $`r`$ modulo $`p`$. Sending its chosen root $`\gamma`$ to $`r`$ gives a reduction of its order. Extend a prime to the common field and choose the residue embedding extending this evaluation. The reduction of $`\zeta_m`$ is a primitive root already in $`\mathbb F_p`$. Every retained label is now an actual $`b`$th root of $`x_0`$ in the prime field. Distinct denominators give distinct residues since $`\mathop{\mathrm{ord}}_p(x_0)>B`$. At one denominator the selected phases give distinct residues.

Put $`V_z=\prod_{q\le z}(1-1/q)`$ over primes and $`d_a=\rho_{\mathrm{D}}(1/a)>0`$, where $`\rho_{\mathrm{D}}`$ is Dickman's function. For fixed $`t,m`$ the number of integers $`B/(2t)<v\le B/t`$ coprime to $`m`$ with largest prime factor at most $`Y`$ is asymptotic to $`d_a V_z B/(2t)`$. This follows from the fixed-power smooth-number asymptotic and inclusion-exclusion over divisors of $`m`$, taking the difference of endpoint counts. Imposing the prime-power condition removes $`o(B/t)`$, since the sum of reciprocals of all powers $`q^j>Y`$ with $`j\ge2`$ tends to zero. [Dickman's estimate and continuity of its density function](https://dms.umontreal.ca/~andrew/PDF/psinaps1.pdf#page=4).

On a positive lower proportion of the splitting primes we have $`\sum_{q>z,\,q\mid p-1}1/q\le 3/\lfloor z\rfloor`$, by the fixed-prime sieve. Requiring $`(v,p-1)=1`$ therefore loses at most $`3B/(t\lfloor z\rfloor)`$ integers per divisor. For large fixed $`z`$ at least $`d_a V_z B/(4t)`$ remain for each $`t\mid m`$. Counting the phases gives at least

```math
 \frac{d_a V_z B}{4}\sum_{t\mid m}\frac{\varphi(t)}{t}
     =\frac{d_a V_z B}{4}\prod_{q\mid m}(2-1/q)
```

multipliers. The product times $`V_z`$ tends to infinity with $`z`$, so choose $`z`$ after $`s,a,L`$ to exceed the requested count. [Conditional sieve on the splitting primes](how-many-small-ramified-fields-represent-residues-at-one-prime.md).

## Collision probability and exact dissociation

Order the native labels first by $`b`$ and then by $`j`$. Except for $`o(X/\log X)`$ primes in the dyad, $`p-1`$ has at most $`6\log\log(2X)`$ distinct prime factors. Indeed $`\sum_{h\le 2X}2^{\omega(h)}\ll X\log X`$ by counting squarefree divisors. The possible choices of denominators that survive $`(v,p-1)=1`$ therefore number at most $`\exp(O((\log\log X)^2))`$, since only primes up to $`B`$ matter. For each choice there are $`O_m(B^2)`$ consecutive sublists.

Fix one such sublist. Two different binary words give a nonzero integral difference by native independence. Its absolute norm has logarithm $`O_{\alpha,m}(D\log(2B))`$ by the embedding bound. For a fixed word pair, at most that quantity divided by $`\log X`$ primes in the dyad can identify it under *any* reduction. Average over independent uniform words, assigning zero cost to identical words. The sum over primes of the probability of a nonidentical pair colliding somewhere above the prime obeys the same bound. Summing over the bounded number of source factors and all sublists and masks costs at most $`\exp(O((\log X)^a))`$. Markov's inequality discards $`o(X/\log X)`$ primes if the threshold for any one probability is $`X^{-1}\exp(A_0(\log X)^a)`$ for a large fixed $`A_0`$. The identical-word probability is exactly $`2^{-k}`$. This proves (1), adjusting constants between $`X`$ and $`p`$. Multiplying the excess collision probability by $`2^k`$ bounds the fraction of words sharing their value.

For exact injectivity, at a sublist of size $`k`$ there are at most $`3^k-1`$ nonzero signed differences. Charge their nonzero norms as above, now without probability weights. For $`k\log3\le\log X-A_1(\log X)^a`$, the exceptional prime count over all such sublists and masks is $`o(X/\log X)`$ for sufficiently large $`A_1`$. This gives the asserted simultaneous dissociation, after increasing the constant. Removing these exceptional primes from the splitting primes preserves positive lower density.

## A counting target involving only the set of multipliers

Let $`h_*`$ be the infimum of $`h_{\mathrm{bin}}(\alpha)`$ over all nontorsion algebraic units. For $`0<\delta<1/2`$ there is a strict-threshold dichotomy. If $`\delta/C>h_*`$, a single fixed source as above gives (1) and the long dissociated sublists on a positive lower density of primes. If $`\delta/C<h_*`$, then $`E_p(C,\delta)`$ is empty on a density-one set of primes. Indeed the preliminary inverse theorem at any exceptional multiplier there gives a nontorsion native unit with binary support at most $`2p^\delta`$, whereas subadditivity bounds every such support below by $`\exp(nh_*)`$. The strict gap absorbs the factor two. The preliminary inverse applies since $`\delta<C h_*\le C\log2`$. At equality, the finite-width overlap estimate implies the same density-one emptiness. [Proof at the critical exponent](one-shared-digit-in-binary-subset-sums.md#the-prime-field-count-at-its-critical-exponent) [Preliminary native labels](counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support).

Fix $`C=1`$. Each of the following existential statements is equivalent to Lehmer's conjecture.

- For some $`\delta,\epsilon>0`$ with $`\epsilon<1`$, outside a density-zero set of primes, $`|\Sigma E_p(1,\delta)|\le p^{1-\epsilon}`$.
- For some $`\delta>0`$ and $`0<c<1/\log3`$, outside a density-zero set of primes every dissociated subset of $`E_p(1,\delta)`$ has at most $`c\log p`$ elements.

Lehmer supplies a positive $`\delta`$ for which the exceptional set of multipliers is empty at a density-one set of primes. Conversely, under failure, take $`L>2/\log2`$. The list above has a prefix of length $`\lceil\log_2p\rceil`$, whose subset sums have size at least $`p\exp(-O((\log p)^a))`$. It also has a dissociated prefix of length $`(\log p-O((\log p)^a))/\log3+O(1)`$. These contradict the respective bounds for every proposed fixed exponent on a positive lower density of primes. [Finite-field equivalence and conversion of logarithm bases](binary-sums-at-power-preimages-of-a-fixed-unit.md) · [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3).

There is also an exact consequence for ratios with disjoint supports. Take two disjoint consecutive sublists, each of length $`k=\lfloor\tfrac12\log_2p\rfloor+1`$. By exact dissociation their respective sets $`S,T`$ of subset sums have size $`2^k>\sqrt p`$ for large $`p`$. For every nonzero $`c\in\mathbb F_p`$, two distinct pairs in $`S\times T`$ have the same $`u-cv`$, with distinct second components. Thus every residue is a ratio of two signed sums of exceptional multipliers, one drawn from each sublist, with nonzero denominator. Zero uses a zero numerator. Estimate (1) gives $`p^{1-o(1)}`$ ordinary subset sums on the indicated prime sets. Whether those sums cover a proportion tending to one, or cover the whole field, remains open here. Establishing either proposed upper bound at some fixed positive support exponent would prove Lehmer's conjecture.

## The constant from a finite set of roots of unity

Let $`G`$ be any fixed nonempty binary-dissociated subset of the $`d`$th roots of unity. Put $`g=|G|`$ and $`J=|\Sigma G-\Sigma G|`$. The construction allows the dissociation cutoff $`k(\log J)/g\le\log p-A(\log p)^a`$, with (1) still valid. Consequently the second equivalence above also holds with $`1/\log3`$ replaced by the supremum of $`g/\log J`$ over such finite sets. This supremum is bounded above by $`1/\log2`$ since already $`|\Sigma G|=2^g`$.

To see this, take $`m=d\prod_{q\le z,\,q\nmid d}q`$ with $`z`$ larger than every prime dividing $`d`$. Use just $`t=d u`$ with $`u\mid m/d`$. At a denominator take $`\varphi(u)`$ copies of $`G`$, multiplied respectively by $`1,\zeta_u,\ldots,\zeta_u^{\varphi(u)-1}`$ and by the common radical. The powers of $`\zeta_u`$ are linearly independent over $`\mathbb Q(\zeta_d)`$ since the conductors are coprime. Distinct denominators still give independent powers over $`K(\zeta_m)`$. Thus binary words on the copies remain distinct, and the signed support of each complete copy has exactly $`J`$ values. The multiplier count retains the unbounded factor $`(g/d)V_z\prod_{q\le z,\,q\nmid d}(2-1/q)`$. Ordering by complete copies, any consecutive sublist of length $`k`$ has at most $`3^{2g}J^{k/g}`$ signed values, allowing two incomplete copies. Charge one norm per nonzero signed value. This gives the improved cutoff.

For a strict example, take $`G=\{\zeta_{105}^{i}:i\in I\}`$ with

```math
 I=(0,3,4,8,10,14,19,21,23,28,31,34,42,52,53,63,64,68,79,83).
```

Reducing $`T^i`$ modulo $`\Phi_{105}`$ and taking the rational nullspace of the 20 coefficient columns gives the single primitive relation, in the displayed order,

```math
 (-1,-1,-1,1,1,1,-1,-1,1,-1,1,-1,-1,1,1,-2,-1,1,-1,1).
```

For a rank certificate, the first 19 columns on coefficient rows $`0,1,2,3,4,5,6,8,9,10,14,19,21,23,28,31,34,38,42`$ have determinant $`-1`$. Its coefficient of magnitude two ensures binary dissociation. Two distinct signed words in $`\{-1,0,1\}^{20}`$ have equal values only if they differ by this row up to sign. Exactly $`2^{19}`$ unordered pairs do so, with one choice at the coefficient of magnitude two and two choices elsewhere after fixing the direction of the difference. The same coefficient precludes fibers of three or more words. Hence $`J=3^{20}-2^{19}`$ and $`20/\log(3^{20}-2^{19})>1/\log3`$.
