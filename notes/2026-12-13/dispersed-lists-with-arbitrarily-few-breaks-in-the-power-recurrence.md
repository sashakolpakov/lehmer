# Dispersed lists with arbitrarily few breaks in the power recurrence

Let $`n=\lceil\log_2p\rceil`$ and prescribe any integer function $`k=k(n)\to\infty`$ with $`k\le\sqrt n`$. On a set of primes of relative density one there exists an ordered list $`A_p`$ of $`n`$ distinct field elements, with a multiplier $`x`$, having all the following properties.

- All but $`k-1`$ consecutive steps satisfy $`a_{i+1}=x a_i`$. Every quotient of two distinct elements of the list has multiplicative order greater than $`p^{1/3}`$.
- The number of pairwise products of elements of $`A_p`$ is $`(4+o(1))n`$. The number of its binary subset sums is $`\exp(o(n))`$. The ordinary list $`1,x,\ldots,x^{n-1}`$ at the very same prime has at least $`2^{\lfloor n/4\rfloor}`$ distinct binary sums.
- For every fixed rank $`r`$ and every fixed $`\delta>0`$ with $`\delta<1`$, no translated generalized arithmetic progression of cardinality at most $`p^{1-\delta}`$ on at most $`r`$ generators contains more than $`o(n)`$ of the sites. This holds uniformly over the progression, including all dilations of it.

Thus even simultaneous dispersion at all fixed ranks and all fixed power savings in size can coexist with slow binary growth and arbitrarily long consecutive geometric runs. The example extends earlier low-support rectangles by imposing this dispersion and by realizing them on a relative-density-one set of primes. [Earlier two-generator examples](../2026-12-09/how-few-breaks-in-a-power-list-permit-subexponential-prime-subset-sums.md) · [Dispersion criterion for unbroken powers](a-bounded-degree-polynomial-from-a-small-progression-at-every-prime.md)

## A rectangle at a fixed algebraic degree

For a fixed odd prime $`D`$, put $`\alpha=2+2^{1/D}`$, choosing the positive root. Its minimal polynomial is $`(T-2)^D-2`$, by Eisenstein's criterion after translation. It has degree $`D`$, and every positive power of $`\alpha`$ still has degree $`D`$. Indeed its identity embedding has strictly largest modulus, so it is the only conjugate with the same given power as $`\alpha`$. The separable extension degree $`[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]`$ is therefore one. In particular $`\alpha`$ and 2 are multiplicatively independent. At every prime $`p`$ with $`p\ne D`$ and $`p\not\equiv1\bmod D`$, raising to the $`D`$-th power permutes the nonzero residues. Hence there is a reduction $`\alpha\mapsto x`$ in the prime field. Omit the finitely many primes dividing the norm of $`\alpha`$.

Put $`m=\lfloor n/k\rfloor`$ and $`u=n-km`$. Read by rows $`i`$ the following elements, in increasing order of $`j`$ within each row:
```math
        2^i x^j,\qquad 0\le i\lt k,\qquad 0\le j\lt m+\mathbf1_{i\lt u}.
```
In the number field, every conjugate of a binary sum of the corresponding elements has magnitude at most $`n2^k4^m`$, as $`|\sigma(\alpha)|\lt4`$. Covering its real and complex embedding coordinates by cubes of side $`1/4`$ shows that the number of sums has log at most $`O(D(\ln n+k+m))`$. Two distinct algebraic integers cannot share a cube, by the nonzero integer norm of their difference. Reduction only decreases the count. At fixed $`D`$ the bound is $`o(n)`$ under the hypotheses on $`k`$.

On a dyad $`X<p\le2X`$, let $`N=\lceil\log_2(2X)\rceil`$. For all integer pairs $`(a,b)\ne(0,0)`$ of magnitude at most $`2N`$, clear the negative exponents from $`(\alpha^a2^b)^l-1`$ and take the nonzero absolute norm. Its logarithm is $`O_D(1+Nl)`$. For $`1\le l\le(2X)^{1/3}`$ the product of all these integers has logarithm $`O_D(N^3 X^{2/3})`$. Outside the prime divisors of this product the quotients of distinct sites have order greater than $`p^{1/3}`$ and distinct exponent pairs on the doubled rectangle remain distinct. The number of products is bounded below by $`(2k-1)(2m-1)`$ from the full rectangle and above by $`(2k-1)(2m+1)`$. Each row join would satisfy the recurrence only if $`2=x^{\text{row length}}`$, also excluded. The common ratio itself has the required high order.

We can simultaneously enforce dissociation of the first $`\lfloor n/4\rfloor`$ ordinary powers of $`x`$. Every nonzero signed polynomial $`W`$ of degree less than $`\lfloor N/4\rfloor`$ takes a nonzero value at $`\alpha>2`$, by its leading term. Each norm of $`W(\alpha)`$ has logarithmic magnitude $`O_D(N+\ln N)`$. There are at most $`3^{N/4}`$ words. Their norms exclude $`O_D(3^{N/4})`$ dyadic primes, a vanishing proportion. This verifies exponential ordinary growth for the common row multiplier independently of the slow count for the complete rectangle.

## Dispersion inside every row

Fix $`r,\delta,\eta`$ and choose $`D>r/\delta`$. Suppose a translated rank-$`r`$ progression $`B`$ of size at most $`p^{1-\delta}`$ contained $`\eta n`$ sites. Some row of length $`m`$ or $`m+1`$ has density at least $`\eta`$ in $`B`$. For sufficiently large $`m`$ the visiting exponents there contain $`D+1`$ sites in arithmetic progression with positive stride $`l`$ bounded in terms of $`D,\eta`$. This follows by applying the finite progression theorem in a bounded block with density at least $`\eta/2`$. Their $`D`$ consecutive differences are $`c(x^l)^h`$, $`0\le h<D`$, for a nonzero scalar $`c`$. Each difference belongs to $`B-B`$. [Szemerédi's theorem](https://doi.org/10.4064/aa-27-1-199-245)

The sums of these differences with coefficients in $`[0,H]`$ lie in at most $`(2DH+1)^r`$ translates of $`B`$, by covering its enlarged coordinate intervals. As in the fixed-source volume obstruction, take $`H`$ to be a sufficiently large constant times $`p^{(1-\delta)/(D-r)}`$, rounded up. The number $`(H+1)^D`$ of coefficient vectors exceeds the number of possible residues. Hence there is a nonzero polynomial of degree less than $`D`$, of height at most $`H`$, vanishing at $`x^l`$. Its value at $`\alpha^l`$ is a nonzero algebraic integer. Its norm is divisible by $`p`$, yet has magnitude at most
```math
       C_{D,\eta,r}\,H^D\ll_{D,\eta,r}p^{D(1-\delta)/(D-r)}=o(p).
```
The constant is uniform since only boundedly many strides occur at fixed $`D,\eta`$. This contradiction rules out the proposed density. [Fixed-source rank and volume estimate](../2026-12-12/the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md#covering-a-positive-fraction-of-the-powers)

## Choosing the degrees on a set of primes of density one

At stage $`s\ge2`$ choose a fixed odd prime $`D_s>2s^2`$. Apply the row argument with $`(r,\delta,\eta)=(s,1/s,1/s)`$. At fixed $`D_s`$ and all sufficiently large dyads, the native binary log count is at most $`n/s`$ since $`k,m\to\infty`$. The reductions, order condition, short-word sieve and occupancy bound all hold on the dyad outside a proportion at most $`2/s`$ of its primes. Indeed the unsuitable congruence class has limiting relative dyadic density $`1/(D_s-1)`$ by the prime number theorem in arithmetic progressions, and both sieves cost $`o_D(X/\ln X)`$ primes.

Choose increasing dyadic starting points for the stages so every subsequent dyad at the current degree meets these bounds, and use a single stage on each dyad until the next starting point. The stage index tends to infinity. Summing the exceptional dyadic bounds gives relative density zero, also for partial final dyads by comparison with the preceding full dyad. For each fixed $`r,\delta`$ all sufficiently late stages apply since $`s\ge r`$ and $`1/s\le\delta`$. This yields the asserted uniform $`o(n)`$ occupancy while the log subset count is also $`o(n)`$.
