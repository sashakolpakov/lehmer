# Joint binary recovery by generators of one exact order

Let $`P`$ be the monic minimal polynomial of a nontorsion unit $`\alpha`$, with degree $`d`$ and $`H=\log M(P)`$. Assume $`P(T^b)`$ is irreducible for every positive integer $`b`$. Fix $`C>0`$ and $`H\lt\gamma\lt\min(\log2,1/(2C))`$, and put $`n=\lfloor C\log p\rfloor`$. One can choose a seed with this irreducibility property from any nontorsion unit of sufficiently small measure without increasing the measure. [Strongly irreducible seed reduction](forcing-even-degree-in-lehmers-problem.md#one-polynomial-with-every-power-substitution-irreducible).

Fix any positive integer $`s`$. On a positive proportion of primes in every sufficiently large dyadic interval there are $`\gg_{P,C,\gamma,s}n`$ disjoint groups of $`s`$ distinct multipliers in $`\mathbb F_p^\times`$ with the following properties.

* All the multipliers have the same multiplicative order, greater than $`p^{1/2+\eta}`$ for some fixed $`\eta=\eta(P,C,\gamma,s)>0`$.
* At every multiplier at most $`\exp(\gamma n)`$ values occur among the $`2^n`$ binary words. Within each group the multipliers give exactly the same partition into equal-value classes.
* There is a constant $`K=K(P,\gamma)`$, independent of $`s`$, for which the values at any $`K`$ different groups, using any one multiplier from each, recover every binary word.

Thus individual evaluations can have many collisions while any two different words agree at fewer than $`K`$ groups. In particular a linear bound in $`\log p`$ for individually slow generators at one order could be sharp even with perfect joint recovery. The implied proportion of primes and the constant in the linear count may depend on the input. This construction supplies a bounded multiple of $`\log p`$ for each fixed choice of parameters.

## Keeping every scalar equality

Write $`A_j(\alpha)`$ for the ordinary binary sums through position $`j-1`$. A binary word in the order $`\mathbb Z[\alpha]`$ has embedding coordinates bounded by $`j\max(1,|\sigma\alpha|^j)`$. Counting in the fixed order lattice gives $`|A_j(\alpha)|\le O_P((j+1)^d)e^{jH}`$. Choose a fixed integer $`L\ge d`$ so that $`|A_j(\alpha)|\le e^{\gamma j}`$ at every $`j\ge L`$.

Fix a power of two $`m\ge2s`$. For any integer $`u`$ in the range

```math
                    \frac{n}{2mL}\le u\le\frac{n}{mL}
```

let $`b=mu`$ and choose a root $`\beta_b`$ of $`P(T^b)`$. A binary word separates into its $`b`$ residue classes of exponents. Each class has length at least $`L`$. The powers $`1,\ldots,\beta_b^{b-1}`$ are independent over $`\mathbb Q(\beta_b^b)`$ by irreducibility. Therefore the native support at $`\beta_b`$ is a product of $`b`$ ordinary supports at a conjugate of $`\alpha`$, of total length $`n`$. It has size at most $`e^{\gamma n}`$. [The residue-class product](binary-sums-at-power-preimages-of-a-fixed-unit.md).

For each native value choose one representative word. For any two different representatives the difference $`F`$ has nonzero integral norm at $`\beta_b`$, with

```math
 \log |N_{\mathbb Q(\beta_b)/\mathbb Q} F(\beta_b)|
 \le db\log n+nH .
```

This follows by multiplying the conjugate-wise triangle bound and using $`M(P(T^b))=M(P)`$. Across $`X\lt p\le2X`$ there are $`O_C(1)`$ possible lengths and $`O_C(\log X)`$ choices of $`b`$. Discard prime divisors of these norms for all pairs. This costs at most $`X^{2C\gamma+o(1)}`$ primes. At every remaining prime the native word partition transfers exactly to **every** reduced root of $`P(T^b)`$, including roots corresponding to different reduction places. Equal native values agree because their difference is divisible by the monic polynomial, while equality between different representatives would make their norm divisible by $`p`$. [Entropy bounds for simultaneous evaluations at fixed exponents](near-full-binary-entropy-at-several-power-preimages.md).

## Constructing the groups and recovering the word

Use the positive proportion of primes splitting $`P(T^m)`$ completely with distinct roots. These primes contain all $`m`$th roots of unity. Choose a root $`x_0`$ of $`P`$ there, of order $`r`$. Primes for which any such root has order at most $`(\log p)^A+2n`$ have density zero. Indeed, on a dyad they divide the product of the nonzero norms of $`\alpha^i-1`$ through that bound; its log absolute value is polynomial in $`\log X`$. Of the $`m`$ elements with $`y^m=x_0`$, at least $`m/2`$ have order exactly $`mr`$. In a cyclic group these lie in the cyclic subgroup of order $`mr`$, which exists since the full fiber exists. Writing $`x_0`$ as a primitive power of the $`m`$th power of a generator of that subgroup, the preimages have exponents all coprime to $`r`$. For even $`r`$ they are all odd, and for odd $`r`$ half are odd. This gives the asserted count since $`m`$ is a power of two.

On a positive proportion of these splitting primes, $`\gg_{P,C,\gamma,m}n`$ integers $`u`$ in the displayed interval are coprime to $`p-1`$. Here are details for the dependence on the prime. The prime-dyadic means of $`\sum_{q\mid p-1}1/q`$ over prime divisors $`q`$ are bounded by an absolute constant, by Brun–Titchmarsh for $`q\le\sqrt X`$ and the trivial bound for larger $`q`$. Bound this sum by a sufficiently large fixed constant to retain a positive fraction of the splitting primes. Also discard the density-zero set where the number of distinct prime factors of $`p-1`$ exceeds $`6\log\log X`$. This follows from the mean of $`2^{\omega(j)}`$ on integers $`j\le 2X`$, which is $`O(\log X)`$. For the remaining primes first sieve the interval by the divisors $`q\le z=12\log\log X`$. Its surviving fraction is $`V+o(1)`$ where $`V=\prod_{q\mid p-1,\,q\le z}(1-1/q)`$ is bounded below by a positive constant. Sieving each larger $`q`$ separately costs its interval length times $`V/q`$, with error $`O(2^{\pi(z)})`$. Their reciprocal sum is at most $`1/2`$, and all the rounding errors together are $`(\log X)^{o(1)}`$. The interval has length proportional to $`\log X`$. The discarded norm primes also have density zero since $`2C\gamma<1`$. [Dyadic sieve for exponents coprime to the group order](how-often-is-an-affine-almost-invariant-vector-exceptionally-stable.md#a-prime-average-criterion-for-lehmer).

One can also keep the order above a fixed power of the square root threshold. Let $`\kappa>0`$ be the dyadic prime proportion obtained before this restriction. Norms through $`i\le Y=\sqrt X/\log X`$ exclude $`o(X/\log X)`$ primes, since their total log is $`O_P(Y^2)`$. For $`0<h<1/4`$ put $`Z=(2X)^{1/2+h}`$. Ford's shifted-prime divisor bound for $`p-1`$ gives an upper dyadic proportion $`O((2h)^{\delta_0}(\log(1/h))^{-3/2})`$ in the limit for primes where $`p-1`$ has any divisor in $`(Y,Z]`$, with absolute $`\delta_0>0`$. Choose $`h=\eta`$ small enough that this costs less than $`\kappa/2`$. Every remaining order $`r`$ exceeds $`p^{1/2+\eta}`$. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12) · [Dyadic divisor estimate](many-long-period-parameters-in-the-nonsplit-trace-test.md#keeping-periods-above-the-square-root).

For each surviving $`u`$ use the unique solutions $`z^u=y`$ for $`s`$ of the selected preimages of $`x_0`$. They have exact order $`mr`$. Different $`u`$ give disjoint groups, since equality of a multiplier for $`u,v`$ would imply $`mr\mid m(u-v)`$, whereas $`0\lt |u-v|\lt r`$. Each group consists of reduced roots of the same irreducible polynomial $`P(T^{mu})`$, so all its scalar partitions agree by the norm exclusion.

If two different words agree at one multiplier in each of $`k`$ groups, their nonzero difference polynomial is natively divisible by each of the $`k`$ distinct irreducibles $`P(T^{mu})`$. Their degrees sum to at least $`kd n/(2L)`$, while the difference has degree less than $`n`$. Thus $`K=\lceil2L/d\rceil`$ suffices. This also bounds list sizes under partial agreement. At each of $`g`$ different groups prescribe a list of at most $`b_0`$ values at a chosen multiplier. If $`t^2>g b_0(K-1)`$, the number of words meeting at least $`t`$ lists is at most

```math
                \frac{t-(K-1)}{t^2/(g b_0)-(K-1)} .
```

Indeed assign exactly $`t`$ hits to each qualifying word. If there are $`w`$ words, the sum of squared occupancies of the at most $`g b_0`$ prescribed group-value pairs is at least $`(wt)^2/(g b_0)`$ and at most $`wt+w(w-1)(K-1)`$, by the pairwise agreement bound.

The construction is unconditional whenever a fixed seed meets the displayed height and length inequalities. For example, $`C=1`$ and $`0.17<\gamma<1/2`$ are available starting with Lehmer's degree-ten unit and applying the seed reduction. If Lehmer's conjecture fails, every fixed $`C>0`$ and every target exponent $`\delta>0`$ admit a seed and $`\gamma`$ with $`C\gamma<\delta`$. The same construction then gives individually slow supports of size $`\le p^\delta`$, with perfect joint recovery on the indicated positive proportion. [Lehmer's polynomial and measure](forcing-even-degree-in-lehmers-problem.md).

As a finite check take $`P=T^2-T-1`$, $`p=10000000019`$ and $`n=13`$. The root $`x_0=965815051`$ has order $`p-1`$. Its unique cube and fifth roots are $`8491172882`$ and $`6337452586`$, both of order $`p-1`$. Starting with the single pair $`(0,0)`$, at each site adjoin the translate by the pair of powers from that site. The two projections have respectively 2,880 and 5,488 values, and the pairs have 8,192. The individual counts also follow from the residue-class products at the golden ratio, with class lengths $`(5,4,4)`$ and $`(3,3,3,2,2)`$.

## When several small projections still compress the word

Fix a nonzero signed multiple $`F`$ of $`P`$ of degree $`\ell`$ with $`t`$ nonzero coefficients. Such a multiple exists because $`|A_j(\alpha)|<2^j`$ for large $`j`$; remove any initial power of $`T`$. Fix the number $`k`$ of distinct groups. For all but $`O_{F,k}(n^{k-1})`$ of the ordered $`k`$-tuples among the $`\gg n`$ groups, all monomials in the expansion of $`\prod_{i=1}^k F(T^{b_i})`$ have distinct degrees. Indeed, a coincidence gives $`\sum_{i=1}^k h_i b_i=0`$ for a nonzero vector of differences of exponents of $`F`$. There are finitely many such vectors, and fixing all but one coordinate of a tuple on each hyperplane determines the last coordinate.

For those tuples the product is a signed polynomial with $`t^k`$ terms, degree $`D=\ell\sum_i b_i`$, and value zero at every chosen multiplier. If $`D<n`$, each of its $`n-D`$ shifts inside the window gives two different binary patterns on its support with the same joint value. A fixed shift meets at most $`t^{2k}`$ shifts, including itself, by taking all differences of its support indices. Therefore at least $`(n-D)/t^{2k}`$ shifts have pairwise disjoint supports. On each of those sets at most $`2^{t^k}-1`$ joint values occur. Multiplying the bounds for the disjoint sets gives

```math
 \left|\left\{(W(z_i))_{i=1}^k:W\text{ a binary word of length }n\right\}\right|
 \le 2^n(1-2^{-t^k})^{(n-D)/t^{2k}}\qquad(D\lt n).
```

If the minimal polynomial $`P`$ itself is signed, set $`\ell=d`$. For a proportion $`1-O_{P,k}(1/n)`$ of the tuples the map on binary words is then injective exactly when $`d\sum_i b_i\ge n`$. When the degree sum is at most $`(1-\epsilon)n`$, the number of joint values falls below $`2^n`$ by an exponential factor at fixed $`k,\epsilon>0`$. For example, the golden ratio is a fundamental unit of $`\mathbb Q(\sqrt5)`$ and supplies a signed strongly irreducible seed with $`C=1`$ and $`\gamma=0.49`$. [Irreducibility for units primitive modulo torsion](forcing-even-degree-in-lehmers-problem.md#one-polynomial-with-every-power-substitution-irreducible).

There is also a lower bound $`2^{\min(D,n)}`$ on the joint support when $`F=P`$. The first $`\min(D,n)`$ bits already give distinct values by divisibility by the product. Thus below the threshold the logarithmic loss is bounded above and below by positive constant multiples of $`n-D`$ at fixed $`P,k`$.

In particular, suppose $`D<n`$ and the distinct exponents in the signed product are separated by at least $`n-D`$. All its $`n-D`$ shifts then occupy disjoint sets. Every joint signed difference is an integer polynomial multiple of the monic product, with cofactor of degree less than $`n-D`$. On any one shift support all its entries are multiples of the same signed vector. This identifies exactly one pair among the $`2^{t^k}`$ binary patterns there. Conversely such replacements may be made independently on the disjoint supports. The joint count is exactly $`2^n(1-2^{-t^k})^{n-D}`$. For the two golden-ratio preimages in the finite check, $`D=16`$ and the product has nine distinct terms. At width 17 the formula gives 130,816 joint values; the direct residue recursion also gives 130,816.
