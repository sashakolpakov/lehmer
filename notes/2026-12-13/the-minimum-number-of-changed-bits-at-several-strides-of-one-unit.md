# The minimum number of changed bits at several strides of one unit

Let $`\alpha`$ be a fixed nontorsion algebraic unit admitting a nonzero signed polynomial relation. Let $`h`$ be the least number of nonzero coefficients in such a relation. Put $`m=\lceil\log_2 p\rceil`$. Choose a squarefree $`D=D_m`$ with $`m<D\le Cm`$, smallest prime factor tending to infinity, and $`\sum_{\ell\mid D}1/\ell=o(1)`$ over its prime factors. Consider every scalar reduction $`y`$ of $`\alpha`$ and every $`w\in\mathbb F_p^\times`$ with $`w^D=y`$.

Apart from $`X^{o(1)}`$ primes per dyad $`X=2^{m-1}<p\le2X`$, the minimum Hamming distance between distinct width-$`m`$ binary words having the same tuple $`(U(w^\ell))_{\ell\in J}`$ is exactly
```math
                              h^{|J|}                                  \tag{1}
```
simultaneously for every nonempty subset $`J`$ of the prime divisors. These compatible readings occur at orders above $`\sqrt p`$ on a positive fraction of each sufficiently large dyad. [Construction of the readings](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#a-construction-giving-the-complete-list-of-growth-rates)

If the minimal polynomial $`P`$ of $`\alpha`$ is signed and has degree $`d`$, the **first width** at which any two words have the same tuple is exactly
```math
                          1+d\sum_{\ell\in J}D/\ell.                    \tag{2}
```
At that width the only nonzero signed differences are the two signs of $`\prod_{\ell\in J}P(T^{D/\ell})`$ and their weight is $`\mathrm{wt}(P)^{|J|}`$. The minimum in (1) allows longer words. For the degree-ten Lehmer unit and $`D=rs`$ with the first two primes above $`\sqrt m`$, the first joint collision has width $`10(r+s)+1`$ and changes 81 bits. For the golden ratio it has width $`2(r+s)+1`$ and changes nine. The golden ratio also has $`h=3`$, since a signed binomial cannot vanish at a nontorsion unit. [Universal two-stride bound](when-two-or-three-prime-strides-distinguish-the-same-binary-words.md)

## Coordinate lines and the equality case

Fix $`\theta^D=\alpha`$. Put $`b_\ell=D/\ell`$ and $`\beta_\ell=\theta^\ell`$. For sufficiently large $`m`$, the powers of $`\beta_\ell`$ of exponents zero through $`b_\ell-1`$ are linearly independent over $`K=\mathbb Q(\alpha)`$. Indeed, if $`e=[K(\beta_\ell):K]`$, then $`b_\ell[N\beta_\ell]=e[\alpha]`$ in the unit lattice modulo torsion. The fixed nonzero class $`[\alpha]`$ is indivisible by every sufficiently large prime. Thus $`b_\ell\mid e`$, and the defining binomial gives equality. In particular the minimal polynomial of $`\beta_\ell`$ is $`P(T^{b_\ell})`$. Sending $`\alpha\mapsto y`$ and $`\beta_\ell\mapsto w^\ell`$ defines a reduction of the resulting monic polynomial order.

Embed the positions $`0,\ldots,m-1`$ into $`\prod_{\ell\mid D}\mathbb Z/\ell\mathbb Z`$ by the Chinese remainder theorem. Extend any signed difference by zero to the rest of this grid. Vanishing at $`\beta_\ell`$ implies that on each residue class modulo $`b_\ell`$ the signed coefficients, read in increasing order of exponents spaced $`b_\ell`$ apart, form a relation at $`\alpha`$. Each nonempty coordinate line in direction $`\ell`$ consequently contains at least $`h`$ occupied sites.

A nonempty array with this property in $`j`$ directions has at least $`h^j`$ sites. To see this, an occupied line in the first direction meets at least $`h`$ distinct layers, and each such layer obeys the other $`j-1`$ constraints. At equality all occupied lines meet the same $`h`$ layers and every layer has the same support in the remaining coordinates. Induction yields a Cartesian product of $`h`$-point sets in the active axes, with a single value at every inactive axis. Two signed relations on that minimum support must agree up to sign, since otherwise their half-sum gives a nonzero signed relation of smaller weight. Thus on any one such minimum support, with the remaining bits fixed, exactly one complementary pair of inputs coincides.

For the reverse bound take a fixed relation $`W`$ of weight $`h`$ and degree $`L`$. The product $`\prod_{\ell\in J}W(T^{b_\ell})`$ has degree at most $`LD\sum_{\ell\mid D}1/\ell=o(m)`$. Its monomials have distinct exponents. Indeed, reduction modulo each $`\ell\in J`$ recovers the exponent chosen from that factor because $`L<\ell`$ and $`b_\ell`$ is invertible there. At every tested stride one of the factors evaluates to $`W(\alpha)=0`$. This proves (1) in characteristic zero. For (2), the distinct irreducibles $`P(T^{b_\ell})`$ all divide any joint relation. Their product is signed by the same argument and attains the degree lower bound.

## How few prime characteristics can change the answer

Let $`k`$ be the number of prime divisors of $`D`$. Since their minimum tends to infinity, $`k=o(\ln m)`$, so $`h^k=m^{o(1)}`$. The number of signed words with at most that many nonzero coefficients among $`m`$ positions is $`\exp(o(m))`$. There are also only $`\exp(o(m))`$ signed words of width at most $`1+d\sum_{\ell\mid D} b_\ell=o(m)`$. For each of these differences $`V`$ and each $`\ell`$ with $`V(\beta_\ell)\ne0`$, exclude the prime divisors of its nonzero integral norm. The log absolute norm is at most $`d b_\ell\ln m+m\ln M(P)`$ by the conjugate product bound and $`M(P(T^{b_\ell}))=M(P)`$. All these norms together cost $`X^{o(1)}`$ primes in the dyad. Elsewhere a common modular collision in either test range is a common native collision. The exhibited products give the opposite inclusion at every compatible reading. This proves both assertions, including the equality cases.

## Information in the joint reading

The rational rank of the native linear evaluation on the first $`m`$ positions is $`\min(m,d\sum_{\ell\in J}b_\ell)`$, by division by the product of the minimal polynomials. The same polynomial product has logarithmic Mahler measure $`tH`$, where $`t=|J|`$ and $`H=\ln M(P)>0`$. For the uniform binary input every native joint output has probability at most $`e^{-m I(tH)}`$, with
```math
        I(v)=\ln2-H_{\mathrm e}\big((1-\sqrt{1-e^{-2v}})/2\big),
```
where $`H_{\mathrm e}`$ is binary entropy in nats. This follows from the Gaussian fiber bound for monic unit polynomials, which permits reducible inputs. [Binary word fiber bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Suppose the fixed source has binary support rate $`s(\alpha)=\lim_j j^{-1}\log_2|A_j(\alpha)|<1/2`$. The individual native equality partitions survive simultaneously on the positive-proportion family of primes in the preceding construction. Thus the same atom bound holds there for every joint reading. As $`t\to\infty`$, $`I(tH)\to\ln2`$, so even the largest joint fiber has at most $`2^{o(m)}`$ words. Consequently nearly all of the $`m`$ bits can survive in the joint output even while each reading separately takes only $`p^{s(\alpha)+o(1)}`$ values, and even while the joint rational rank is $`o(m)`$. The bound depends on $`H`$ and gives no positive lower bound for the rate of an individual stride uniformly in the source. [Full native equality partitions at the separate strides](binary-subset-sums-at-all-strides-of-one-fast-multiplier.md#how-many-distinct-native-sums-can-merge-modulo-the-prime)
