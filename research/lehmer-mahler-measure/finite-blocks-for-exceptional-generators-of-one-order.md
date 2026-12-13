# Finite blocks for exceptional generators of one order

Fix $`C>0`$ and $`0\lt t<1`$. Put $`n=\lceil C\log p\rceil`$ and let $`S_j(x)`$ be the binary sums of $`1,x,\ldots,x^{j-1}`$, with $`S_0(x)=\{0\}`$. For $`r\mid p-1`$ let $`E_p(r)`$ count the elements $`y\in\mathbb F_p^\times`$ of exact order $`r\ge(\log_2 p)^2`$ satisfying $`|S_n(y)|\le p^\delta`$. Use zero below this order cutoff. For a nontorsion algebraic unit define its binary growth rate by

```math
 h_{\mathrm{bin}}(\alpha)=\inf_{j\ge1}\frac{\log |S_j(\alpha)|}{j}
              =\lim_{j\to\infty}\frac{\log |S_j(\alpha)|}{j}.
```

Concatenation gives the limit by subadditivity. For every sufficiently small fixed $`\delta>0`$ depending on $`C,t`$, the following statements are equivalent.

1. On a set of rational primes of density one, $`\max_{r\le p^t}E_p(r)=o(\log p)`$.
2. For every fixed nontorsion algebraic unit $`\alpha`$ with $`h_{\mathrm{bin}}(\alpha)<\delta/C`$, the primes at which its minimal polynomial has a root in $`\mathbb F_p`$ of order at most $`p^t`$ have density zero.

The same cutoff $`p^t`$ occurs in both statements. A linear family at a given order determines a source whose reduction has order dividing that order, with quotient $`O_C(\log p)`$. The constants in the number of sources and the cutoff for their degrees may depend on the positive coefficient in the linear lower bound.

## Strict growth loss at a finite binary collision

Write $`s_j=|S_j(\alpha)|`$ for any nonzero field element. If $`s_j<2^j`$, take the difference of two equal words and trim its initial zero coefficients. This gives a nonzero polynomial $`F`$ of degree at most $`j-1`$ with coefficients in $`\{-1,0,1\}`$, $`F(0)=\pm1`$ and $`F(\alpha)=0`$. Shift it by $`T^{j-1}`$. Its positive and negative parts give two pairs in $`S_j(\alpha)\times S_j(\alpha)`$ with the same concatenation. The first coordinates differ by $`\pm\alpha^{j-1}`$. Consequently

```math
 s_{2j}\le s_j^2-1,\qquad
 h_{\mathrm{bin}}(\alpha)\le\frac{\log(s_j^2-1)}{2j}
                   \lt\frac{\log s_j}{j}.
```

If $`h_{\mathrm{bin}}(\alpha)<\log 2`$ the last strict inequality between the rate and the finite ratio also holds when $`s_j=2^j`$. In particular, a single finite native support with $`s_n\le p^\delta`$ certifies $`h_{\mathrm{bin}}(\alpha)<\delta/C`$ whenever $`\delta<C\log 2`$. The ceiling convention for $`n`$ matters for this last inequality. An earlier application of the shifted relation quantified the loss across long blocks. [Boundary collision estimate](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#an-aligned-loss-on-a-positive-proportion-of-primes)

A quantitative form of the overlap argument also settles the equality case in the prime-field census throughout its range below exponent one half. [Uniform finite-width factor](one-shared-digit-in-binary-subset-sums.md#the-prime-field-count-at-its-critical-exponent)

## Finite approximation to the set of generators

For integers $`b\ge1`$ write $`n=mb+v`$ with $`0\le v<b`$, and set

```math
 P_{n,b}(\alpha)=|S_m(\alpha)|^{b-v}|S_{m+1}(\alpha)|^v .
```

Given any $`u>0`$ there is a finite set $`\mathcal A`$ of nontorsion algebraic units, and constants $`a>0`$ and $`B_0>0`$, with the following property on density-one primes. For each eligible $`r\le p^t`$ form the set of order-$`r`$ elements $`y`$ for which some integer $`a n\le b\le B_0n`$ and some $`\alpha\in\mathcal A`$ satisfy both conditions below.

* The power $`y^b`$ is a root modulo $`p`$ of the minimal polynomial of $`\alpha`$.
* The native block product satisfies $`P_{n,b}(\alpha)\le p^\delta`$.

Every such $`y`$ is exceptional, and this set misses at most $`u\log p`$ exceptional elements at each exact order. For every included element the witnessing source satisfies $`h_{\mathrm{bin}}(\alpha)<\delta/C`$. Only the native counts at widths up to $`\lceil 1/a\rceil`$ enter the test.

For the containment, group the $`n`$ positions by residue modulo $`b`$. Within each class the word evaluates at a reduction of $`\alpha`$. Equalities in characteristic zero survive reduction. Thus the number of possible values is at most $`P_{n,b}(\alpha)`$. Moreover $`\log P_{n,b}(\alpha)/n`$ is a weighted average of the finite native log rates at the positive block lengths. A source with rate at least $`\delta/C`$ either has rate $`\log2`$ and all sums distinct, or has every positive finite rate strictly above $`\delta/C`$ by the preceding lemma. Either possibility contradicts the block threshold when $`\delta<C\log 2`$.

For the approximation in the other direction, use the exact prime-field transfer with $`\delta<\min(1/3,C\log2)`$. On a dyad $`X<p\le2X`$ the frequent-factor proof there supplies $`X^{\delta+o(1)}`$ candidate units, including their conjugates. Retain the nontorsion candidates of degree $`B=O_C(\log X)`$ and bounded log Mahler measure $`H_0`$ having native support at most $`2(2X)^\delta`$ at some one of the possible widths. The inverse bound on their measure holds for sufficiently small $`\delta/C`$. On density-one primes every exceptional residue has a label from this list with exactly its binary partition. At one common reduction place above $`p`$ every reduced root arises from some conjugate. [Prime-field list, native measure bound and exact transfer](counting-small-binary-supports-at-a-fixed-positive-exponent.md)

Choose an integer $`k`$ with $`(1+1/k)t<1`$ and then take $`\delta`$ so small that $`k\delta+(1+1/k)t<1`$. Outside density-zero primes the norm sieve puts all labels in any one subgroup of size at most $`p^t`$ in multiplicative rank less than $`k`$ modulo torsion. Put $`d_\beta=\min_{j\ge1}[\mathbb Q(\beta^j):\mathbb Q]`$ for a label $`\beta`$. At one exact order the number of residues admitting a label of stable degree $`d_\beta\ge D`$ is

```math
 \ll_{k,H_0}\frac{B}{D}\bigl(\log(2D)\bigr)^{O_k(1)} .
```

Choose $`D`$ fixed and sufficiently large that this is at most $`u\log p/2`$. [Simultaneous subgroup rank bound](exceptional-binary-generators-in-a-subgroup-of-prescribed-size.md#a-sieve-for-independent-algebraic-generators) · [Stable-degree tail](bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

For a remaining label $`\beta`$ let $`K`$ be its stable field of degree $`d_\beta<D`$, $`A=K(\mu_\infty)`$, $`b=[A(\beta):A]`$ and $`\alpha=\beta^b`$. The Kummer and height calculations in the tail bound give

```math
 \alpha\in A,\qquad [\mathbb Q(\beta):\mathbb Q(\alpha)]=b,\qquad
 \log M(\alpha)=\log M(\beta),\qquad
 [\mathbb Q(\alpha):\mathbb Q]\ll_{H_0}D(\log(2D))^4 .
```

For the last bound multiply the cyclotomic intersection bound there by the relative degree over the cyclotomic closure, at most $`d_\beta`$. Bounded degree and bounded measure give a finite list $`\mathcal A`$. The powers $`1,\ldots,\beta^{b-1}`$ are independent over $`\mathbb Q(\alpha)`$, so grouping into exponent classes now gives the exact native count $`|S_n(\beta)|=P_{n,b}(\alpha)`$. The exact transfer gives the same cardinality at $`y`$. We have $`b\le B\le B_0 n`$ and $`y^b`$ is a reduction of $`\alpha`$. [Kummer computation and relative height estimate, equation (4)](bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

Let $`z`$ be any reduced root from this fixed, finite list. For a fixed exact order $`r`$, at most $`L`$ elements of that order have $`y^b=z`$ for some $`1\le b\le L`$. Indeed put $`s=\mathrm{ord}(z)`$. A solution forces $`s\mid r`$ and $`b=(r/s)j`$ with $`(j,s)=1`$. For each $`j`$, the power $`y^{r/s}`$ is determined in the order-$`s`$ group and has at most $`r/s`$ preimages in the order-$`r`$ group. There are at most $`L/(r/s)`$ such $`j`$. The total number of roots $`z`$ across the list is bounded by the sum of its degrees. Taking $`a`$ small enough therefore removes at most another $`u\log p/2`$ residues per order. This proves the approximation. [Exact-order fiber formula](counting-exceptional-multipliers-of-one-prescribed-order.md#counting-the-preimages-of-one-seed)

## Recovering and using a single source

Suppose that for infinitely many dyads a positive proportion of primes have $`E_p(r)\ge c\log p`$ at some eligible $`r\le p^t`$. Apply the approximation with $`u=c/2`$. At each of those primes outside the density-zero exceptions, one of the finitely many sources accounts for a positive multiple of $`\log p`$ generators. A single fixed source therefore accounts for such a family on a set of positive upper prime density. Its root $`y^b`$ has order $`r/\gcd(r,b)\le p^t`$, with quotient at most $`B_0 n`$. This proves that statement 2 implies statement 1, using the elementary equivalence of convergence in prime density and convergence along a density-one set. The latter follows by taking successive cutoffs for tolerances $`1/j`$.

Conversely fix a unit $`\alpha`$ with $`h_{\mathrm{bin}}(\alpha)<h'<\delta/C`$ and a set of positive upper prime density with roots $`z`$ of order $`s\le p^t`$. There are infinitely many dyads in which the set has relative density at least some $`\theta>0`$. Exclude the primes where any root has order at most $`(\log_2(2X))^2+O_C(\log X)`$. They divide the product of the nonzero norms of $`\alpha^j-1`$ through that bound, whose log absolute value is $`O_{\alpha,C}((\log X)^4)`$. This leaves $`s`$ eligible and larger than all the exponents used below.

Choose $`J`$ so $`|S_j(\alpha)|\le e^{j h'}`$ for $`j\ge J`$ and put $`L=\lfloor c_1\log X\rfloor`$ with $`c_1>0`$ small enough that $`\lfloor n/L\rfloor\ge J`$. On a positive fraction of the selected primes, at least $`c_2 L`$ integers $`b\le L`$ are coprime to $`p-1`$. For details, first exclude from $`b`$ the primes up to a fixed $`Z`$. Their surviving proportion is $`\prod_{q\le Z}(1-1/q)+O_Z(1/L)`$, of order $`1/\log Z`$ by Mertens' theorem. The further loss is at most $`\sum_{Z<q\le L,\ q\mid p-1}1/q`$. By Brun–Titchmarsh its mean over dyadic primes is $`O(1/Z)`$, summing $`1/(q(q-1))`$. Choose $`Z`$ in terms of $`\theta`$ and apply Markov's inequality. [Brun–Titchmarsh bound used for the dyadic sieve](https://doi.org/10.1112/S0025579300004708)

For each surviving $`b`$ the unique solution of $`y^b=z`$ in the order-$`s`$ subgroup is a generator of that subgroup. Distinct $`b\le L<s`$ give distinct generators. Each has $`|S_n(y)|\le P_{n,b}(\alpha)\le e^{nh'}\le p^\delta`$ for sufficiently large $`p`$. Thus $`E_p(s)\gg_{\alpha,C,\delta,\theta}\log p`$ on a set of positive upper prime density, proving the remaining implication.

The equivalence concerns each fixed $`t<1`$. A proof of the uniform Mahler-measure gap would also have to handle orders approaching $`p`$ in logarithmic exponent.
