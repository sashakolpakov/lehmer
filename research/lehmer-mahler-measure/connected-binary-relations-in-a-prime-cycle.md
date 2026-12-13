# Connected binary relations in a prime cycle

Let $`A_j(x)`$ be the subset sums of $`1,x,\ldots,x^{j-1}`$. Make a graph $`G_j(x)`$ on these $`j`$ numbered positions. Join two positions if they occur together in a signed sum equal to zero with no proper nonempty zero subsum keeping the given signs. Each coefficient is $`-1,0`$ or $`1`$. Thus the graph is determined by equalities between ordinary binary subset sums.

Fix $`C>0`$, let $`n=\lceil C\log p\rceil`$, and choose any integer $`2\le k(p)\le\sqrt n`$ tending to infinity, however slowly. In the prime cycle $`(\mathbb F_p,+)`$ count the multipliers $`x\in\mathbb F_p^\times`$ satisfying

```math
 \mathop{\mathrm{ord}}(x)>\sqrt p,\qquad
 |A_n(x)|\le p^\delta,\qquad G_{k(p)}(x)\ \text{is connected}.
```

**If Lehmer fails, the dyadic prime mean of this count tends to infinity for every $`C,\delta>0`$, even after deleting any density-zero set of primes. Under Lehmer, at each fixed $`C`$ a sufficiently small positive $`\delta`$ makes this count zero at every sufficiently large prime.** Hence it suffices to bound the mean by a constant for one choice of $`C,\delta,k`$. The same conclusions hold in the norm-one group of $`\mathbb F_{p^2}`$, counting $`x,x^{-1}`$ once. There the graph is still observable in the additive prime cycle. Test a signed polynomial at $`x`$ by taking its two scalar traces after multiplication by $`1,x`$. They vanish together precisely when the polynomial vanishes at $`x`$. [Prime-field formulation](https://arxiv.org/pdf/1810.13363#page=3) · [Every-prime support bound](testing-lehmer-on-the-nonsplit-norm-one-tori.md#lifting-a-small-support-in-any-finite-field)

## The partition determined by the binary words

For any partition of the positions, the product of its separate subset-sum supports maps onto the full support by addition. This map is a bijection exactly when each connected component of $`G_j`$ lies in a single part. Indeed any signed return decomposes into disjoint minimal zero subsums with its original signs, by induction on support size. If one minimal return crosses a partition, its restriction to some part has nonzero value, giving two distinct tuples of part sums with the same total. This proves the assertion for arbitrary generators of an abelian group.

For a nontorsion algebraic unit $`\alpha`$ put $`h(\alpha)=\lim_j j^{-1}\log|A_j(\alpha)|`$. The limit is the infimum by submultiplicativity. If $`h(\alpha)<\log2`$, at least one signed return exists. Let $`g`$ be the gcd of the spacings between sites in all minimal signed returns at all widths. All these returns are contained in single residue classes modulo $`g`$. Consequently the support at every width is the direct product by these classes, and

```math
                         h(\alpha^g)=h(\alpha).
```

Minimal returns at $`\alpha^g`$ dilate to minimal returns at $`\alpha`$. Conversely each minimal return at $`\alpha`$ becomes one at $`\alpha^g`$ after translation and division of the indices by $`g`$. Thus the gcd at $`\alpha^g`$ is one.

More quantitatively, if the spacings of the minimal returns at width $`m`$ have gcd one, $`G_j`$ is connected for every $`j\ge2m`$. Translate one such return so its extreme sites are $`0,s`$, where $`1\le s<m`$. All translates of this edge by $`0,\ldots,j-s-1`$ exist, so every residue class modulo $`s`$ is connected. Each other return of width at most $`m`$ has at least $`s`$ consecutive translates inside the window. Modulo $`s`$ its spacings therefore join every pair of residues separated by each of its spacings. These differences generate $`\mathbb Z/s\mathbb Z`$. In particular a gcd of one at infinite width is witnessed at a finite width and gives connectivity at every sufficiently large width. The proof also applies directly to modular returns.

For exact minimizing units this gives a finite-width consequence. Outside the exceptional dyadic intervals of the shorter-word recovery theorem, the signed returns at $`m=\lceil N/5\rceil`$ mix every nontrivial modulus. If a prime divided all minimal spacings at $`m`$, every return would split by that modulus. Thus every exact minimizer at such $`N`$ already has a connected graph at width $`2m`$. Under failure one can take $`m=o(N)`$ on the density-one family of dyadic indices in that theorem. [Shorter-word recovery and simultaneous mixing](why-exact-subset-sum-minimizers-mix-exponent-classes.md#recovering-the-minimizing-polynomial-from-a-shorter-word)

## Why failure contributes without a degree loss

Failure gives reciprocal nontorsion units of arbitrarily small positive logarithmic Mahler measure. Their support rates are at most those measures. Each rate is positive: at an expanding embedding some fixed power has modulus at least two, so a positive proportion of positions already have distinct binary sums. Apply the gcd normalization above. It preserves these rates and reciprocity. Hence at every fixed positive threshold we can choose arbitrarily many distinct minimal polynomials whose roots have rate below $`\delta/C`$ and connected short graphs eventually. Choose any fixed number $`J`$ of them. [Native growth comparison](the-smallest-geometric-subset-sum-in-a-prime-cycle.md#what-the-minimum-would-have-to-satisfy) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Fix such a root $`\alpha`$ of degree $`d`$ and logarithmic measure $`H`$. For any signed word $`F`$ of width $`k`$ with $`F(\alpha)\ne0`$,

```math
        \log |N_{\mathbb Q(\alpha)/\mathbb Q} F(\alpha)|
                      \le d\log k+(k-1)H .
```

This is $`o(\log p)`$ for the prescribed $`k`$. Thus every signed relation on this prefix transfers in both directions simultaneously at every large reduction of this fixed polynomial. At full width reduction can only decrease support, giving $`|A_n(x)|\le p^\delta`$ for large $`p`$ by the strict rate margin. Distinct fixed polynomials share no reduced roots outside finitely many resultant primes.

The mean number of roots of a fixed irreducible polynomial in $`\mathbb F_p`$ tends to one by Chebotarev and transitivity. For a reciprocal polynomial the mean number of nonsplit inverse pairs tends to $`1/2`$: for each root a proportion $`1/d`$ of the Galois group sends it to its inverse. The fixed points of inversion itself, $`\pm1`$, are excluded. The condition on orders removes a density-zero set for each fixed source. Indeed the norms of $`\alpha^i-1`$ through $`i\le \sqrt X/\log X`$ remove $`o(X/\log X)`$ primes in $`(X,2X]`$. Ford's shifted-prime divisor estimate removes a further $`o(X/\log X)`$ primes with a divisor of $`p-1`$ or $`p+1`$ between that cutoff and $`\sqrt{2X}`$. This also works up to $`p^{1/2+\eta(p)}`$ for any fixed nonnegative $`\eta(p)\to0`$. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3) · [Shifted-prime order argument](many-long-period-parameters-in-the-nonsplit-trace-test.md#keeping-periods-above-the-square-root) · [Ford, Theorem 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12)

The number of roots in this fixed finite family is pointwise bounded by its total degree, so any further zero-density deletion preserves its mean. The resulting mean lower bound is $`J`$ in the prime field and $`J/2`$ for nonsplit inverse pairs. Letting $`J`$ be arbitrarily large proves the assertion.

## One string of powers at a single exact order

In the prime cycle a smaller forbidden configuration suffices. Under failure, for **every fixed** $`L\ge1`$ a positive proportion of primes in every sufficiently large dyadic interval admit an $`x`$ such that

```math
 \begin{gathered}
 \mathop{\mathrm{ord}}(x)=\mathop{\mathrm{ord}}(x^2)=\cdots
       =\mathop{\mathrm{ord}}(x^L)>\sqrt p,
 \\ |A_n(x^j)|\le p^\delta,\qquad G_{k(p)}(x^j)\ \text{connected}
                         \quad(1\le j\le L).
 \end{gathered}
```

The $`L`$ multipliers are distinct for large $`p`$. Thus it suffices to exclude this particular string on a density-one set for **one** fixed $`L,C,\delta,k`$.

Choose a unit $`\alpha`$ with every positive power generating its field and with $`H=\log M(\alpha)>0`$ arbitrarily small, as in the power-substitution reduction below. Each $`\alpha^j`$ has logarithmic measure $`jH`$. Choose $`LH<\min(\delta/C,\log2)`$ so small that $`I(2t)>t`$ throughout $`0<t\le LH`$ for the native rate bound $`I`$ below. The rate of each $`\alpha^j`$ is at most $`jH`$ and its spacing gcd is one: a gcd $`g\ge2`$ would preserve its rate on raising to power $`g`$, where the rate is at least $`I(gjH)>jH`$. For the finitely many $`j`$ this gives connected prefixes and small full supports at all large reductions.

In $`K=\mathbb Q(\alpha)`$ the multiplicative group generated by $`\alpha`$ is torsion-free. The prescribed-valuation theorem of Perucca and Sgobba gives positive natural density of prime ideals of $`K`$ at which its reduced order is coprime to $`L!`$, by prescribing valuation zero at each prime through $`L`$. For $`L=1`$ use all prime ideals. Degree-one prime ideals account for asymptotically the whole prime-ideal count. Each rational prime has at most $`[K:\mathbb Q]`$ prime ideals above it, so a positive lower proportion of rational primes in each large dyad admit such a reduction $`x\in\mathbb F_p^\times`$. The order deletion already proved preserves this positive proportion. Every one of the first $`L`$ powers then has exactly the order of $`x`$. [Perucca–Sgobba, Theorem 6](https://orbilu.uni.lu/bitstream/10993/36399/1/PeruccaSgobba2.pdf#page=3)

## An unconditional stopping bound under repeated squaring

At every sufficiently large prime in either group, there is a quantitative obstruction to keeping both properties under squaring. Fix $`C>0`$, use the same $`n,k`$, and take $`x`$ of order above $`\sqrt p`$. Put $`\rho=1/(8C)`$ and fix $`0<\delta<C I(\rho)`$, with the increasing native atom exponent $`I`$ cited below. For some integer $`j\ge0`$ with

```math
             j\le 3\log_2\!\left(\frac{\log k}{\log\log k}\right)+O_C(1)
```

either $`G_k(x^{2^j})`$ is disconnected or $`|A_n(x^{2^j})|>p^\delta`$. Under failure the preceding string theorem gives runs of every fixed length in the prime cycle, even with all the powers of the same odd order. A bound on these run lengths independent of $`k,p`$, on a density-one set of primes, would therefore suffice for Lehmer.

If $`G_k(x)`$ is connected, choose a nonzero signed relation of width $`k`$, trim initial zero coefficients and normalize its leading sign. Some monic irreducible unit factor has a root $`\alpha`$ reducing to $`x`$. Its degree $`d`$ is less than $`k`$ and $`H_0=\log M(\alpha)\le\tfrac12\log k`$ by Parseval and Jensen's inequality. It is nontorsion because a cyclotomic factor vanishing at a root of order $`r`$ has degree at least $`\varphi(r)`$, which exceeds $`k`$ here.

Put $`\alpha_j=\alpha^{2^j}`$ and $`H_j=\log M(\alpha_j)`$. At each step $`H_{j+1}\le2H_j`$. While the graph stays connected, equality holds. To see this inductively, start with $`H_0\le\tfrac12\log k`$. At a term with $`H_j\le\log k`$, every nonzero signed word of width $`k`$ at $`\alpha_j`$ has log absolute norm at most $`d\log k+kH_j\le2k\log k<\log p`$. Thus its native and modular equality partitions agree. If the modular graph is connected, its native signed relation again gives $`H_j\le\tfrac12\log k`$. And if $`\mathbb Q(\alpha_j)`$ had degree two over $`\mathbb Q(\alpha_j^2)`$, every signed return would split between its even and odd positions, contradicting connectivity. The field therefore has the same degree after squaring, giving $`H_{j+1}=2H_j\le\log k`$. This also proves the norm bound needed at the next step.

If $`H_0\ge\rho`$, keeping all graphs connected past $`\log_2\log k+O_C(1)`$ steps would violate $`H_j\le\tfrac12\log k`$. If $`H_0<\rho`$, take the first $`j`$ with $`2^j H_0\ge\rho`$. Dobrowolski's theorem gives $`H_0\gg(\log\log k/\log k)^3`$, including bounded degrees by decreasing the constant. This gives the displayed bound on $`j`$. If the earlier graphs are connected, $`\rho\le H_j<2\rho`$. Every nonzero signed word of **full** width $`n`$ at $`\alpha_j`$ has log absolute norm at most $`d\log n+nH_j<\log p`$, since $`d\le\sqrt n`$ and $`2C\rho=1/4`$. The two full supports coincide and their size is at least $`\exp(nI(H_j))\ge\exp(nI(\rho))>p^\delta`$. This proves the stopping bound without exceptional primes. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401) · [Native atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The same bound, with an additive constant depending on $`C,\delta`$, holds for every $`0<\delta<\min(1,C\log2)`$ outside $`X^{\delta+o(1)}`$ primes per dyad. Choose $`h_0`$ with $`C I(h_0)>\delta`$, using $`I(t)\to\log2`$. At $`t=\lceil3\log_2(\log k/\log\log k)+B_0\rceil`$ with sufficiently large fixed $`B_0`$, connectivity at the preceding steps gives $`H_t=2^tH_0\ge h_0`$. For one initial factor, fix one word per native full-width value at $`\alpha_t`$ and sample two such values uniformly. Their native collision probability is at most $`e^{-nI(h_0)}`$. At a prime where the reduced support is at most $`p^\delta`$, the additional collision probability is at least $`(2X)^{-\delta}-e^{-nI(h_0)}`$. For any unequal native pair the log norm of its difference is at most $`d\log n+n2^t H_0=(\log X)^{O(1)}`$. Thus each such pair can collide at only $`(\log X)^{O(1)}`$ dyadic primes, even allowing a different marked reduction at each prime. Summing probabilities bounds the exceptional primes per factor by $`X^{\delta+o(1)}`$. There are $`X^{o(1)}`$ factors of signed words of width at most $`\sqrt n`$ and only polynomially many choices in $`\log X`$ for $`n,k,t`$. This gives the asserted exceptional count.

## What can be bounded unconditionally across orders

At every prime the connected-prefix count is at most $`k(3^k-1)/2`$. A connected graph on at least two sites supplies a nonzero signed polynomial vanishing at the multiplier. Opposite polynomials have the same roots and each degree is less than $`k`$. Thus for **any** prescribed upper envelope tending to infinity we can choose $`k(p)\to\infty`$ slowly enough that the count stays within that envelope at every sufficiently large prime. The remaining question is whether its prime mean is bounded at one fixed positive support exponent.

There is a pointwise constant bound for the contribution of all radicals from any fixed finite list of nontorsion algebraic-unit sources, up to root exponents $`O(\log p)`$, outside $`X^{o(1)}`$ primes per dyadic interval. More generally this holds for all labels of degree $`O(\log p)`$ and bounded Mahler measure with some positive power in an abelian extension of a field of bounded degree. In both cases the labels have minimal polynomials $`P_\theta(T^e)`$ irreducible for the exponents used, with $`\theta`$ in one fixed finite set and $`e=O(\log p)`$. For the second case this is the finite-source reduction cited below. For the first, take $`\beta^a=\theta_0`$, $`L=\mathbb Q(\theta_0)^{\mathrm{ab}}`$ and $`e=[L(\beta):L]`$. The cyclic radical action gives $`\theta=\beta^e\in L`$, with $`e\mid a`$. The abelian height lower bound bounds $`a/e=h_{\mathrm W}(\theta_0)/h_{\mathrm W}(\theta)`$, where $`h_{\mathrm W}`$ is the absolute Weil height. Thus the possible $`\theta`$ form a finite set, and base extension and the binomial degree bound give $`[\mathbb Q(\beta):\mathbb Q(\theta)]=e`$. [Finite-source reduction and abelian height bound](the-prime-mean-of-nonsplit-trace-parameters-from-one-source.md#what-a-logarithmic-mean-controls)

For each of these polynomials and every signed word of width at most $`k\le\sqrt n`$, exclude the dyadic prime divisors of its resultant with that polynomial whenever the resultant is nonzero. There are $`X^{o(1)}`$ words and exponents in total on the dyad. Each logarithmic norm is $`O(e\log(2k)+k)`$ with constants depending only on the finite sources. All short equality patterns therefore agree with their native patterns outside the claimed set. If $`e>1`$, the powers through $`e-1`$ are independent over $`\mathbb Q(\theta)`$, so every minimal return stays in one residue class modulo $`e`$. There are at least two occupied classes and the graph is disconnected. Only $`e=1`$ can contribute. The total is then at most the sum of the degrees of the fixed source polynomials, across all multiplicative orders.

## Testing the same base at every short power preimage

The divergent lower mean continues to hold if, in addition, each counted base $`x`$ must satisfy the following simultaneous test. Put $`B=\lfloor\sqrt{\log p}\rfloor`$. For every $`1\le b\le B`$ and every $`y`$ in the same multiplicative group with $`y^b=x`$, require $`|A_n(y)|\le p^\delta`$ and require the connected components of $`G_n(y)`$ to be **exactly the index classes modulo $`b`$**. In particular this tests independence against every partition of the positions. The test is entirely in $`\mathbb F_p`$ in the split case.

To see this choose the fixed small-measure sources with every power generating their field and every substitution $`P(T^b)`$ irreducible, using the simultaneous power-substitution reduction. The rates satisfy $`I(H)\le h(\alpha)\le H`$, where $`I`$ is increasing and $`I(t)=t+O(t^2)`$ near zero. For sufficiently small $`H`$, these sources have spacing gcd one already. Otherwise $`g\ge2`$ would give $`h(\alpha)=h(\alpha^g)\ge I(gH)\ge I(2H)>H`$, since every power has full degree. Choose the sources with $`CH<\min(1,\delta)`$. [Simultaneous substitutions](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#simultaneous-power-substitutions-and-units-on-the-same-rational-line) · [Native rate bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

At a root $`\beta^b=\alpha`$ the degree is $`bd`$ and the logarithmic measure remains $`H`$. Every signed word of width $`n`$ that is nonzero there has log absolute norm at most $`bd\log n+nH<\log p`$ for all large $`p`$, uniformly for $`b\le B`$. This transfers all binary equalities for every preimage. In the native field each minimal return lies in one class modulo $`b`$, by independence over $`\mathbb Q(\alpha)`$. Each occupied class, after compression, has the graph of the base at width $`\lfloor n/b\rfloor`$ or $`\lceil n/b\rceil`$. These widths tend to infinity uniformly, so all classes are connected. The support is the product of the class supports, and its log size is at most $`n(h(\alpha)+o(1))`$. This proves the additional test for the same fixed families used in the mean calculation.
