# Odd masked subset counts from two chains of residue orders

At an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$. Let $`Y_n(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. A mask is a nonempty subset $`I`$ of the positions in $`[0,3n)`$, translated to start at zero. Form its polynomial $`B_I(T)=\sum_{i\in I}T^i`$ over $`\mathbb F_2`$. Suppose it is squarefree. Write $`\mathcal R`$ for the distinct multiplicative orders of its geometric roots. For odd $`s`$ define $`E_s=|\langle2,-1\rangle|`$, with the subgroup taken modulo $`s`$ and $`E_1=1`$. Impose the two conditions

* $`\mathcal R`$ is the union of at most two chains under divisibility.
* $`E_s\ge10s/11`$ at every order in $`\mathcal R`$.

On a set of primes of relative density one, at every sufficiently large retained prime and **every** $`x`$ of multiplicative order at least $`n`$, an odd number of distinct subset sums of $`(x^i)_{i\in I}`$ implies

~~~math
                           Y_n(x)>p^{13/50}.
~~~

The prime set works simultaneously for every allowed mask. Its span may be three times the width at which the conclusion holds. The odd count is equivalent to an equality between two complementary subsets of the mask. Indeed complement induces an involution on endpoints with at most one fixed point, the half-total. The same argument works for complex algebraic powers.

For example take arbitrary $`u=11^a`$ and $`v=13^b`$, with $`a,b\ge1`$ and $`u+v-1\le3n`$. Use the odd coefficient positions in $`(1+\cdots+T^{u-1})(1+\cdots+T^{v-1})`$. These are ordinary sites, each used once. The factors are squarefree in characteristic two and their root orders are disjoint. Two is primitive modulo 11 and 13 by testing the prime divisors of 10 and 12. Neither $`2^{10}-1`$ nor $`2^{12}-1`$ is divisible by the square of the corresponding prime, so lifting the exponent gives primitivity at every power. The two hypotheses hold for all choices of $`a,b`$. The one-chain midpoint problem has a previous native bound. [Midpoints at prime-power widths](odd-subset-counts-at-prime-power-widths.md)

## A sharp-benchmark exclusion from two readings of the kernel form

Let $`P`$ be any monic irreducible integer polynomial of a nontorsion unit such that $`\bar P\mid B_I`$, where the bar denotes reduction modulo two. Put $`d=\deg P`$ and $`H=\log M(P)`$. We claim

~~~math
                    H\ge H_0=\frac{5}{11}\log(3/2)>0.184.
~~~

In particular none of these polynomials can furnish a first Graeffe drop below the degree-ten benchmark. This tests the reduction of the candidate polynomial itself. A complementary collision at a root of $`P`$ implies the required divisibility by reducing its signed difference modulo two.

By Smyth's nonreciprocal bound it suffices to treat reciprocal $`P`$. Partition its residue orders between the two chains, assigning any overlap to just one. Select the chain carrying a fraction $`\eta\ge1/2`$ of the degree and let $`k`$ be its largest occurring order. One root there forces an entire orbit under Frobenius and inversion, so $`\eta d\ge E_k\ge10k/11`$. Put $`s(j)=\deg\gcd(\bar P,T^j-1)`$. All roots in the selected chain occur in $`T^k-1`$ and $`\bar P`$ is squarefree, hence $`s(2k)\ge s(k)\ge\eta d`$. The norm estimate from the two readings $`s(k),s(2k)`$ of the candidate's kernel modular form yields

~~~math
 H\ge\frac d{4k}\log\frac{2^{4\eta}+2^{2\eta}}4
 \ge\frac{10}{11}\frac1{4\eta}\log\frac{2^{4\eta}+2^{2\eta}}4.
~~~

The logarithm is convex in $`\eta`$ with value $`-\log2`$ at zero. Its quotient by $`\eta`$ is increasing for positive $`\eta`$, and the value of the last expression at $`1/2`$ is $`H_0`$. [Two-nullity norm estimate, equation (1)](a-measure-bound-from-two-coefficients-of-the-parity-kernel-form.md) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For the native binary support at any width $`n`$ use $`\log Y_n(P)\ge n f(H)`$ with $`f(H)=\log\Theta(1)-\log\Theta(e^{2H})`$ and $`\Theta(s)=\sum_{j\in\mathbb Z}e^{-sj^2}`$. This increasing function has $`f(H_0)>(13/50)\log2`$. Indeed Poisson summation gives $`f(H_0)\ge H_0-\log\Theta(\pi^2e^{-2H_0})`$. Here $`\pi^2e^{-2H_0}>6.8`$, and $`\Theta(6.8)\le1+2e^{-6.8}/(1-e^{-20.4})<1.0023`$. Hence $`f(H_0)>0.1817>(13/50)\log2`$. [Native binary Gaussian lower bound](reading-the-dyadic-degree-from-ordinary-binary-partitions-in-one-prime-cycle.md#binary-collisions-for-two-different-factors)

## Preserving the half-total at moving masks and moving multipliers

On a dyad $`X=2^h<p<2X`$ we have $`n=h+1`$. There are $`X^{o(1)}`$ masks to inspect. Indeed each maximal occurring order $`k`$ has $`k\le(22/10)\deg B_I`$ because the Frobenius orbit alone has at least $`E_k/2`$ elements. The squarefree mask divides the product of at most two binomials $`T^k-1`$ from these maximal orders. The $`O(n^2)`$ such products have degrees $`O(n)`$. Each has $`O(n/\log(2n))`$ distinct irreducible factors over $`\mathbb F_2`$. To see this split the degrees at $`(\log_2 n)/2`$, bounding the number of small factors by the number of monic polynomials up to that degree and charging larger factors to the total degree. Counting squarefree divisors proves the assertion, including the constant mask.

On density-one primes every multiplier with $`Y_n(x)\le p^{13/50}`$ is marked by a polynomial $`P`$ in a dyadic list of $`X^{o(1)}`$ monic irreducible unit polynomials of degree below $`n`$ and bounded measure, allowing cyclotomic polynomials. Marking means $`P(x)=0`$ modulo $`p`$. On a further density-one set the representative-word estimate gives $`Y_n(P)\le p^{13/50+o(1)}`$ at every such mark, uniformly. In particular we may restrict the list to $`Y_n(P)\le X^{27/100}`$ while preserving the sharper support comparison at the selected primes. [Square-root catalogue including torsion](isolation-of-a-slow-full-width-word-under-torsion-twists.md#the-degree-test-and-averaging-binary-collisions) · [Uniform native support comparison](the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#comparing-full-width-supports-at-many-polynomials-at-once)

Fix one remaining $`P`$ and one mask, and let $`\alpha`$ be a root. Among all signings of the mask, the number of **distinct** values $`\sum_{i\in I}\pm\alpha^i`$ is at most $`Y_n(P)^3`$. Each signed value is twice a binary endpoint minus the fixed total. Splitting the positions into three consecutive blocks of length $`n`$ gives the bound. Choose one representative word for each nonzero signed value. Its absolute norm is a nonzero integer at most $`(3n)^dM(P)^{3n}`$ by bounding each conjugate individually. The sum of the log absolute norms over every label, mask and such representative is $`O(X^{81/100+o(1)})`$. The number of primes of the dyad dividing any of these norms is $`o(X/\log X)`$. At every other prime all the nonzero native values stay nonzero at every scalar root of $`P`$. This uses only the support of the signed words, with no enumeration of their individual sign patterns in the prime bound.

An odd masked count now forces a native signed relation, whence $`\bar P\mid B_I`$. If $`P`$ is nontorsion, the previous section gives a uniform native exponent strictly above $`(13/50)\log2`$, contradicting the support comparison. If $`P=\Phi_R`$, then $`R\le2\varphi(R)^2<2n^2<p`$ for large $`p`$, so $`x`$ has order exactly $`R\ge n`$. Write $`R=2^j s`$ with $`s`$ odd. The residue polynomial has roots of exact order $`s`$ with multiplicity $`\varphi(2^j)`$ by cyclotomic factorization modulo two. Squarefreeness gives $`j\le1`$. Thus $`d=\varphi(s)\ge E_s\ge10s/11\ge5n/11`$. The first $`d`$ powers of $`\alpha`$ are rationally independent, giving $`Y_n(P)\ge2^d`$ and the same contradiction. This proves the prime-field result. A proof that every slow eligible multiplier produces such an odd masked count would yield a uniform positive rate. The two-chain criterion alone leaves the possibility that all these counts are even at that multiplier.

## Combining arbitrary masks at the original multiplier

At width $`m=\lfloor13n/10\rfloor`$ take any nonempty collection of masks on which the number of ordinary subset sums is odd at the same $`x`$. Normalize their polynomials to start at zero and take their gcd $`D`$ in $`\mathbb F_2[T]`$. The conclusion $`Y_n(x)>p^{13/50}`$ holds if $`D`$ is squarefree and its root orders satisfy the two chain and orbit-size conditions. The individual masks in the collection may have arbitrary factorization and the collection may depend on $`x`$. In particular one may use the gcd of **all** masks of odd count at this width.

Indeed on the same degree and measure catalogue, refine the sieve to labels of native support at most $`X^{261/1000}`$, which still includes every selected label when $`Y_n(x)\le p^{13/50}`$. For each label the number of native signed values at width $`m`$ is at most

~~~math
                 Y_n(P)^2\,3^{m-n}
                 \le X^{522/1000+(3/10)\log_2 3+o(1)} .
~~~

The first $`n`$ signs give a difference of two ordinary endpoints. Each remaining position admits three possible signs including zero. The exponent is strictly below one. One representative norm for each nonzero native value again excludes $`o(X/\log X)`$ primes and protects *every* mask at once. Thus $`\bar P`$ divides every normalized odd mask, since $`\alpha`$ is a unit. It divides $`D`$ and the previous measure or degree lower bound applies.

At the original width $`m=n`$ there is an additional bound independent of the two-chain test. If the gcd of any such collection is one, then $`Y_n(x)\ge p^{1/2-o(1)}`$ on a density-one set of primes. Indeed for each fixed $`\epsilon>0`$ all marks of support at most $`p^{1/2-\epsilon}`$ have a label on the square-root list and native support at most $`X^{1/2-\epsilon/2}`$ eventually. There are at most $`X^{1-\epsilon}`$ distinct signed values per label. The norm sieve at these widths therefore forces every odd mask to be divisible by the nonconstant $`\bar P`$, contrary to a unit gcd. Taking a cutoff tending to infinity slowly for the sequence $`\epsilon=1/j`$ gives one density-one set for the stated asymptotic. This gcd is defined entirely by the parities of finite subset counts and does not require choosing signs for their equalities.
