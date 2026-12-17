# How many roots of one ordinary collision can lie in a multiplicative subgroup?

At a prime $`p`$ put $`n=\lceil\log_2 p\rceil`$. Draw independent uniform words $`U,V\in\{0,1\}^n`$, regard them as polynomials, and put $`F=U-V`$. Fix $`0<\theta<1`$ and $`0<\kappa\le1`$. Let $`E_p`$ be the event that $`F\ne0`$ and at least $`\kappa n`$ distinct roots in $`\mathbb F_p^\times`$ have multiplicative order at most $`p^\theta`$. This counts all eligible orders together.

On a set of primes of relative natural density one,

~~~math
             \Pr(E_p)\le p^{-\min(\kappa,1-\theta)+o(1)}.                \tag{1}
~~~

For example, the exponent is $`\min(\kappa,2/5)`$ for scalar roots of orders up to $`p^{3/5}`$. A second form allows arbitrary roots in $`\overline{\mathbb F}_p^\times`$. For a fixed integer $`J\ge1`$ let $`E_{p,J}`$ be the event that $`F\ne0`$ and at least $`\kappa n`$ distinct roots belong to a union of at most $`J`$ multiplicative cosets of subgroups of sizes at most $`p^\theta`$. The cosets and their subgroups may all differ and can be chosen after seeing both words. Fix an integer $`t\ge2`$ and $`\delta>0`$ with $`(1+1/t)\theta+\delta<1`$. Apart from at most $`X^{(1+1/t)\theta+\delta+o(1)}`$ primes in each dyad $`X<p\le2X`$,

~~~math
             \Pr(E_{p,J})\le p^{-\min(\kappa,\delta)+o(1)}.                 \tag{2}
~~~

Write $`Y_n(x)`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. At the primes of (1), every $`x\in\mathbb F_p^\times`$ with $`\Pr(E_p\mid F(x)=0)\ge p^{-o(1)}`$ satisfies $`Y_n(x)\ge p^{\min(\kappa,1-\theta)-o(1)}`$. Indeed $`\Pr(F(x)=0)\ge1/Y_n(x)`$ by Cauchy–Schwarz on the endpoint probabilities. The counted roots can have unrelated orders. Whether enough roots occur at these orders in a typical collision at a putative slow multiplier remains open.

## Transferring the rank for a random word

For a fixed nonzero difference $`F`$, remove its initial power of $`T`$ and normalize the leading sign. The resulting $`W`$ is monic with signed coefficients and unit constant term. Every root is an algebraic unit, and every complex root and its inverse have absolute value at most two by the elementary root bound on $`W`$ and its reversal. A constant has no roots.

Put $`B=\lceil(2X)^{\theta/t}\rceil`$. For every nonzero vector $`v\in\mathbb Z^t`$ with $`\|v\|_\infty\le B`$, take the product of all nonzero values

~~~math
                      (\alpha_1/\alpha_0)^{v_1}\cdots(\alpha_t/\alpha_0)^{v_t}-1
~~~

over ordered choices of $`t+1`$ complex roots of $`W`$. The product is a nonzero rational integer by integrality and Galois invariance, with the empty product equal to one. Its log absolute value is at most $`n^{t+1}(1+2tB)\ln2`$. Summing over the $`O_t(B^t)`$ vectors bounds the number of dyadic prime divisors of all these integers by $`X^{(1+1/t)\theta+o(1)}`$, for each word pair. Assign no divisors to the zero difference. Taking expectations separately at the at most two dyadic word lengths and applying Markov, we obtain the exceptional-prime count in (2). At each retained prime the probability that any of the products has $`p`$ as a divisor is at most $`X^{-\delta}`$.

Fix a reduction place over such a prime. Outside the discarded word event, for **every** coset of a subgroup $`H`$ of size at most $`p^\theta`$, the complex roots of $`W`$ reducing into that coset have multiplicative rank at most $`s=t`$ modulo roots of unity. Indeed, choose one such root $`\alpha_0`$, if any. If $`t`$ of the ratios $`\alpha_i/\alpha_0`$ were independent, their $`(B+1)^t`$ products with exponents from $`0`$ to $`B`$ would have two equal reductions in $`H`$. Their quotient gives a nonzero vector $`v`$ in the range tested, with a nonzero algebraic factor reducing to zero. This would make $`p`$ a divisor of the corresponding integer. The ratios thus have rank at most $`t-1`$, and adjoining $`\alpha_0`$ raises rank by at most one. Every residual root has a lift among the complex roots at this one place. This is the reduced-subgroup norm sieve applied to each actual word before averaging. [Subgroup norm sieve](../../research/lehmer-mahler-measure/exceptional-binary-generators-in-a-subgroup-of-prescribed-size.md#a-sieve-for-independent-algebraic-generators)

## How much of a conjugate orbit can lie in low rank?

For a monic irreducible nontorsion factor $`P`$ of $`W`$ with degree $`m`$, let $`r`$ be the multiplicative rank of its entire complex root set modulo roots of unity. View the root classes in $`\overline{\mathbb Q}^{\times}\otimes_{\mathbb Z}\mathbb Q`$. A subspace of dimension at most $`s`$ contains the classes of at most $`sm/r`$ of the $`m`$ roots, counting different roots in the same class separately. To see this, choose $`r`$ roots with independent classes. Under a uniform element of the splitting Galois group, every one of these roots is uniform among the $`m`$ conjugates. The expected number landing in the subspace is $`r`$ times the desired proportion. Independence bounds the number by $`s`$ at every group element.

For each fixed integer $`A\ge1`$, every factor with $`r\le A`$ has a root $`\alpha`$ whose stable degree $`d=\min_{a\ge1}[\mathbb Q(\alpha^a):\mathbb Q]`$ is at most $`D=3^{A^2}`$. Indeed, take $`a`$ divisible by the orders of all torsion ratios of conjugates. Then $`d`$ is precisely the number of distinct conjugate classes modulo torsion: two $`a`$th powers agree exactly at such a ratio. The integer lattice generated by the orbit classes has rank $`r`$. Its finite Galois action has image of order at most $`|\mathrm{GL}_r(\mathbb F_3)|\le3^{r^2}`$. For completeness, the kernel of reduction modulo three on $`\mathrm{GL}_r(\mathbb Z)`$ has no nonidentity finite-order element. Otherwise take a prime-order element $`I+3^j C`$ in this kernel with $`j\ge1`$ and $`C\not\equiv0\pmod3`$. Raising to its prime order $`q`$ gives a nonzero first term modulo $`3^{j+1}`$ for $`q\ne3`$, or modulo $`3^{j+2}`$ for $`q=3`$, by binomial expansion. The orbit size is thus at most $`D`$.

## Counting the possible factors over the integers

For fixed $`D`$ there are at most $`n^{O_D(1)}`$ possibilities for a nontorsion factor $`P`$ of stable degree at most $`D`$ occurring in any such $`W`$. Put $`K=\mathbb Q(\alpha^a)`$ for a power giving the stable degree $`d`$, $`e=[\mathbb Q(\alpha):K]\le n`$, and $`\eta=N_{\mathbb Q(\alpha)/K}(\alpha)`$. Its $`e`$ relative conjugates are $`\alpha`$ times roots of unity. Hence $`\alpha^e=\eta\xi`$ for a root of unity $`\xi\in\mathbb Q(\alpha)`$ of order $`v\le2n^2`$, using $`\varphi(v)\ge\sqrt{v/2}`$. Every positive power of $`\alpha^a`$ generates $`K`$ by minimality of its degree. The identity $`\eta^a=(\alpha^a)^e`$ therefore gives $`\mathbb Q(\eta)=K`$. Absolute logarithmic height satisfies $`h(\eta)=e h(\alpha)`$, so $`\ln M(\eta)=d h(\eta)=\ln M(P)`$. Here $`M`$ denotes Mahler measure. [Stable field and norm identity](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

Jensen and Parseval give $`M(P)\le M(W)\le\sqrt n`$. Every coefficient of the minimal polynomial of $`\eta`$ has magnitude at most $`2^D\sqrt n`$. Thus $`\eta`$ has $`n^{O_D(1)}`$ choices, allowing conjugates. There are $`O(n^4)`$ choices for $`\xi`$, at most $`n`$ for $`e`$, and at most $`e`$ roots of $`Z^e=\eta\xi`$ for each choice. This proves the count. Moreover $`\ln M(\eta)\ge c_D>0`$: the monic integer polynomials of degree at most $`D`$ and measure at most two form a finite set, and a nontorsion unit has measure strictly above one by Kronecker's theorem. Consequently each individual $`W`$ has at most $`O_D(\ln n)`$ distinct nontorsion factors of stable degree at most $`D`$. Their squarefree product therefore has $`\exp(O_D((\ln n)^2))`$ possible values.

The squarefree product of all cyclotomic factors has $`\exp(O(n^{2/3}))`$ possibilities. Its index set satisfies $`\sum_m\varphi(m)\le n`$. For $`0<u\le1`$, the number of such sets is at most $`e^{un}\prod_{m\ge1}(1+e^{-u\varphi(m)})`$. The logarithm of the product is $`O(u^{-2})`$ by $`\varphi(m)\ge\sqrt{m/2}`$. Take $`u=n^{-1/3}`$.

## Charging the root count to the fair parity bits

Take cosets witnessing $`E_{p,J}`$ outside the discarded word event. For every factor of rank $`r>A`$, its contribution of distinct residual roots in these cosets is at most $`Js\deg(P)/A`$ by the orbit bound. Their sum is at most $`Jsn/A`$. The squarefree product $`G`$ of the cyclotomic factors and the nontorsion factors of rank at most $`A`$ must therefore have degree at least $`(\kappa-Js/A)n`$. For each fixed $`A`$ our count gives $`\exp(o_A(n))`$ possibilities for $`G`$. Its monic reduction modulo two divides the raw $`F\bmod2`$. That raw polynomial has $`n`$ independent fair bits, so the probability of divisibility by any fixed monic polynomial of degree $`j\le n`$ is exactly $`2^{-j}`$.

Taking a union bound and restoring the discarded word event gives $`X^{-\delta}+2^{-(\kappa-Js/A)n+o_A(n)}`$. On the retained primes, which were defined independently of $`A`$, taking successively larger fixed $`A`$ proves (2).

## Covering all scalar orders at once

Fix $`0<b<\min(\kappa,1-\theta)`$ and choose $`\theta'>\theta`$, $`t`$ and $`\delta>b`$ with $`(1+1/t)\theta'+\delta<1`$. For any prescribed exceptional proportion $`h>0`$, there is a fixed number $`J=J(h,\theta,\theta')`$ such that outside a set of upper dyadic prime proportion at most $`h`$, every divisor $`r`$ of $`p-1`$ with $`r\le p^\theta`$ divides one of at most $`J`$ divisors of $`p-1`$ of size at most $`p^{\theta'}`$. Here is the covering argument. Put $`y=X^{1/K}`$ with $`K\ge3`$ fixed. The mean of $`\sum_{\ell\mid p-1,\ \ell\le y}\ln\ell`$ over dyadic primes is $`O(\ln y)`$ by Brun–Titchmarsh and the prime harmonic sum, with $`\ell`$ prime. Also $`\ln((p-1)/\mathrm{rad}(p-1))=o(\ln X)`$ in dyadic probability. Indeed, if $`(p-1)/\mathrm{rad}(p-1)>X^a`$ for fixed $`a>0`$, the square root of the largest square dividing $`p-1`$ exceeds $`X^{a/2}`$. Summing $`2X/u^2+1`$ over $`X^{a/2}<u\le\sqrt{2X}`$ gives $`o(X/\ln X)`$ such primes. Markov's inequality now makes the full part of $`p-1`$ supported on primes at most $`y`$ smaller than $`p^{(\theta'-\theta)/2}`$ outside upper proportion $`h`$, upon taking $`K`$ large enough. [Simultaneous order covering](../2026-12-09/counting-slow-multipliers-over-all-orders-below-a-power-of-the-prime.md#covering-orders-simultaneously)

For every eligible $`r`$, remove the small-prime part from $`(p-1)/r`$. The remaining divisor $`d`$ satisfies $`(p-1)/d\le p^{\theta'}`$ and $`r\mid(p-1)/d`$. There are at most $`2K`$ prime factors above $`y`$ in $`p-1`$, counted with multiplicity, hence at most $`J=2^{2K}`$ choices for $`d`$. The corresponding subgroups cover all the eligible scalar roots. Apply (2) with this fixed $`J`$ at $`\theta'`$. The upper dyadic proportion of primes with $`\Pr(E_p)>p^{-b}`$ is at most $`h`$. Letting $`h`$ decrease to zero proves density one for each fixed $`b`$. Let $`b`$ increase to $`\min(\kappa,1-\theta)`$ along a sequence, taking sufficiently late binary dyads at each step that both the error in the exponent and the exceptional proportion tend to zero. This proves (1).
