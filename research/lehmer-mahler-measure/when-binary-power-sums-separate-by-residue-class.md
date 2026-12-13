# When the powers in a binary subset sum separate by residue class

Write $`S_m(x)`$ for the binary subset sums of $`1,x,\ldots,x^{m-1}`$ in the additive group of $`\mathbb F_p`$, and $`s_m(x)=|S_m(x)|`$. Call $`x`$ eligible here if its multiplicative order is odd and at least $`(\log_2p)^2`$. The restriction to odd order makes squaring a permutation of the group being tested.

Fix $`C>1/\log2`$ and $`n=\lceil C\log p\rceil`$. For each power of two $`b\le n`$, write $`n=bq+r`$, $`0\le r<b`$. Test the single equality

```math
             s_n(x)=s_{q+1}(x^b)^r s_q(x^b)^{b-r}.                    \tag{1}
```

Let $`B_p(C)`$ be the largest passing $`b`$ at any eligible $`x`$, or zero if there is no eligible multiplier. Then **Lehmer's conjecture is equivalent to the existence of a fixed $`C`$ for which the mean of $`B_p(C)/n`$ over $`X<p\le2X`$ tends to zero along some sequence $`X\to\infty`$.** Under a positive gap one can even bound $`B_p(C)`$ by a constant at every sufficiently large prime for a suitable fixed $`C`$. If the gap fails, then for every fixed $`C`$ there are $`c,\rho>0`$ such that $`B_p(C)\ge cn`$ on at least a fraction $`\rho`$ of the primes in every sufficiently large dyadic interval. These constants may depend on the chosen small unit and on $`C`$.

## What the equality counts

Separate the indices into classes modulo $`b`$. Each class sum, after division by its initial power of $`x`$, is a binary sum at $`x^b`$. Independent choices in the classes give a surjection from their product to $`S_n(x)`$. Equality in (1) says this map is injective. In other words, whenever two subsets have the same sum, their restrictions to each residue class already have equal sums there. Equivalently, every signed return polynomial of degree below $`n`$ is divisible by $`T^b-x^b`$ modulo $`p`$. Its remainder has, in position $`i<b`$, the corresponding signed class sum divided by $`x^i`$. The test uses three scalar support counts and applies even when $`b\nmid p-1`$. Splitting for $`b`$ implies splitting for every divisor of $`b`$.

For example, modulo $`653491`$ the multiplier $`643304`$ has odd order $`326745`$. At width $`20`$ there are more words than residues. The $`1048576`$ words give precisely $`160000=20^4`$ different sums. Each of the four index classes has $`20`$ possible class sums, and all combinations remain distinct after adding. Here $`4\nmid p-1`$. [Exact finite verifier](verify_dyadic_splitting_of_binary_sums.py)

## What a large passing stride forces at a single prime

Fix $`D\ge2`$. If $`b\ge n/D`$ passes, pigeonhole gives a nonzero signed return at $`x`$, since $`2^n>p`$. At least one of its class restrictions is a nonzero polynomial vanishing at $`z=x^b`$ of width at most $`\lceil D\rceil`$. Thus $`z`$ must be a root of one of a fixed finite list of ternary polynomials. For each candidate $`b`$ the map from $`x`$ to $`z`$ is injective on the odd-order subgroup. There are at most $`1+\lfloor\log_2D\rfloor`$ such powers of two, so only $`O_D(1)`$ different multipliers can pass at these strides, at every prime.

For all sufficiently large primes depending only on $`D`$, the binary partitions at each relevant compressed width agree with those in one fixed number field for that $`z`$. Indeed, list all monic irreducible factors of the nonzero signed differences through width $`\lceil D\rceil`$, after removing initial powers of $`T`$ and normalizing signs. Exclude the finitely many prime divisors of the nonzero resultants between distinct factors. Now a reduced root belongs to a unique listed factor $`P`$. A word difference vanishes there precisely when divisible by $`P`$ in characteristic zero. This applies at both occupied widths of (1), including the case $`r=0`$. A cyclotomic factor of this fixed list has bounded reduced order and is ineligible at large primes. Every remaining factor is a unit polynomial by its extreme coefficients.

For a root $`\alpha`$ of this $`P`$, put $`h(\alpha)=\inf_{j\ge1} j^{-1}\log s_j(\alpha)`$. Submultiplicativity makes this the binary support growth rate. Substitution in (1) gives $`p\ge\exp(nh(\alpha))`$, hence $`h(\alpha)\le1/C`$. The native growth theorem bounds $`h(\alpha)`$ below by an absolute positive constant times $`\min(\log2,\log M(\alpha))`$. Under Lehmer one can therefore fix $`C`$ to exclude these strides for **every** fixed $`D`$ at all sufficiently large primes depending on $`D`$. This proves $`B_p(C)/n\to0`$ by a finite-list argument. [Native growth theorem, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

For the stronger bounded conclusion, use the all-prime support estimate under Lehmer: at width $`\lceil\log p\rceil`$ every eligible base has at least $`p^\delta`$ binary sums for some fixed $`\delta>0`$. Choose a fixed power of two $`b_0>1/\delta`$ and then $`C>b_0`$. If any $`b\ge b_0`$ passes, $`b_0`$ also passes. Its $`b_0`$ classes all contain at least $`\lceil\log p\rceil`$ sites for large primes, and $`x^{b_0}`$ has the same order as $`x`$. Their product exceeds $`p`$, a contradiction. [All-prime support estimate](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

Unconditionally, Balandraud's subset-sum theorem gives a numerical obstruction. The first $`q`$ powers of $`x^b`$ are distinct and have no opposite pair for all sufficiently large $`p`$ at fixed $`C`$. Thus every passing $`b`$ satisfies

```math
                     \left(1+\frac{q(q+1)}2\right)^b\le p.              \tag{2}
```

Here $`q^2=o(p)`$, so there is no truncation in the theorem. At any fixed $`C`$, (2) still permits $`b`$ proportional to $`n`$ with a sufficiently small positive constant. [Balandraud's addition theorem](https://arxiv.org/abs/0907.3492)

One can make the possible fraction much smaller uniformly as the width coefficient increases. For some absolute $`c>0`$ and all sufficiently large fixed $`C`$,

```math
              \limsup_{p\to\infty}\frac{B_p(C)}{n}
                 \le \exp(-c C^{1/3}\log C).                            \tag{3}
```

Indeed the finite list above supplies a nontorsion unit of degree $`d<\lceil D\rceil`$ and $`h(\alpha)\le1/C`$ whenever $`b\ge n/D`$ at a sufficiently large prime. The native growth bound and Dobrowolski's theorem imply $`h(\alpha)\gg (\log\log(3d)/\log(3d))^3`$, absorbing bounded degrees into the constant. With $`D=\exp(c C^{1/3}\log C)`$ this lower bound exceeds $`1/C`$ throughout $`d\le\lceil D\rceil`$ if $`c`$ is sufficiently small. This proves (3). The prime threshold depends on $`C`$. The open step is to obtain vanishing at one finite $`C`$. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## Why a small unit produces a linear number of classes on many primes

Suppose a fixed nontorsion unit has logarithmic Mahler measure $`H<1/C`$. Replace it if necessary by a fixed iterated square root $`\alpha`$ without increasing $`H`$, until its minimal polynomial $`P`$ has every $`P(T^{2^j})`$ irreducible. To see termination, start with a compatible tower over the original field $`K`$. At depth $`j`$, the relative norm of the radical has absolute logarithmic height equal to its relative degree times the original height divided by $`2^j`$, since its conjugates differ by roots of unity. It is nontorsion in $`K`$, so Northcott's theorem bounds this height away from zero. Relative degrees grow at least proportionally to $`2^j`$ and each step has degree one or two. Only finitely many degree-one steps occur. Write $`d=\deg P`$ and now use $`H=\log M(\alpha)`$.

On the dyadic interval take the common upper width $`N=\lceil C\log(2X)\rceil`$. At a root $`\beta^b=\alpha`$ of the irreducible substitution, count **distinct signed values** of width $`N`$. For the fixed base $`\alpha`$ the signed values of width $`j`$ number at most $`e^{jH}(2+j)^{O_\alpha(1)}`$. Split by residues modulo $`b`$ and multiply the bounds at the compressed widths. The count is at most

```math
                 \exp\!\left(NH+O_\alpha\!\left(b\log(2+N/b)\right)\right).
```

This counts each signed value just once, regardless of the number of word pairs producing it. Choose $`a>0`$ small enough that the count is at most $`X^{1-2\eta}`$ for some fixed $`\eta>0`$, simultaneously for $`b\le a\log X`$. This uses $`CH<1`$ and $`a\log(2+C/a)\to0`$. For each distinct nonzero value choose one representing word. Its nonzero integral norm has logarithm at most $`bd\log N+(N-1)H`$, hence is divisible by at most $`O_{\alpha,C}(\log\log X)`$ primes of the dyad. Taking the union over the dyadic strides costs at most $`O_{\alpha,C}(X^{1-\eta})`$ primes. At every remaining reduction of every one of these substituted polynomials, precisely the native signed returns vanish throughout the window. This argument also covers all integer strides in the same range whenever all the substitutions are irreducible, since an extra $`O(\log X)`$ factor is harmless. [Fixed-source lattice count, Lemma 5](https://arxiv.org/pdf/1810.13363#page=4)

A positive proportion of degree-one prime ideals of $`\mathbb Q(\alpha)`$ have reductions $`z`$ of odd order, by the density theorem for reduction of a torsion-free multiplicative group. Higher residue degrees cost $`O_\alpha(\sqrt X)`$ ideals. Removing primes dividing a norm of $`\alpha^i-1`$ for $`i\le(\log_2(2X))^2`$ costs only $`O_\alpha((\log X)^4)`$ rational primes. Each rational prime accounts for at most $`d`$ degree-one ideals, so a positive proportion of rational primes remains on every sufficiently large dyad after both deletions and the signed-value sieve. [Debry and Perucca, Theorems 2 and 3](https://arxiv.org/pdf/1312.6620#page=2)

At each surviving prime take the largest power of two $`b\le a\log X`$, shrinking $`a`$ so that $`b\le n`$. There is a unique $`x`$ in the odd-order subgroup with $`x^b=z`$. Its order equals that of $`z`$. In characteristic zero the elements $`1,\beta,\ldots,\beta^{b-1}`$ are independent over $`\mathbb Q(\alpha)`$. Thus every native signed return at $`\beta`$ separates into its $`b`$ class returns. The sieve transfers this conclusion to $`x`$ and (1) holds with $`b\gg_{\alpha,C} n`$. The lower bound on the dyadic mean follows. A uniform Mahler gap would follow from proving the vanishing normalized mean in the opening statement for one fixed width coefficient; this estimate remains open.

## A certificate using one finite list of binary sums

For a specified $`C`$, the lower construction also works from the strict inequality $`s_j(\gamma)<\exp(j/(C\log_2 3))`$ at any single width $`j`$ for one nontorsion algebraic unit $`\gamma`$. The sharp comparison of digit alphabets gives at most $`s_j(\gamma)^{\log_2 3}`$ distinct signed values at that width. Partitioning longer words into ordinary consecutive blocks shows that the exponential growth rate of the number of signed values is strictly below $`1/C`$. Taking a square root cannot increase this rate, since a word splits into its even and odd parts. Hence the fixed normalized root $`\alpha`$ used above also has signed growth rate below $`1/C`$. Choose $`H'<1/C`$ greater than that rate. Submultiplicativity bounds the signed counts at every width $`m`$ by $`K e^{mH'}`$ with one fixed $`K`$. At stride $`b`$ the number of values to sieve is at most $`K^b e^{NH'}`$; choosing $`a`$ sufficiently small again gives a power saving. The norm of each individual value still uses the actual fixed Mahler measure. Its logarithm enters only the polynomial-in-$`\log X`$ count of large prime divisors per value. [Sharp comparison of digit alphabets](sharp-comparison-of-digit-alphabets-for-subset-sums.md)

In the other direction, a passing stride $`b\ge n/D`$ at arbitrarily large primes gives a true finite certificate at the looser threshold. At least one occupied class width $`j\le\lceil D\rceil`$ of the finite-list source has $`s_j(\alpha)\le \exp(j/C)`$, since otherwise their product in (1) exceeds $`p`$. Thus disproving exponential binary growth at every positive rate would force a positive proportion of primes with proportional splitting at every width coefficient. A uniform positive rate is precisely the estimate still needed.
