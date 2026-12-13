# A single binary collision tests the Mahler gap

For a prime $`p`$ and nonzero $`x\in\mathbb F_p`$, form the subset sums of the list $`1,x,\ldots,x^{n-1}`$. A collision is a pair of binary words with the same sum. Call $`x`$ eligible if its multiplicative order is at least $`(\log_2 p)^2`$. All unmarked logarithms below are natural.

Each of the following assertions is equivalent to Lehmer's conjecture.

- **Reverse the digits.** For some fixed $`C>0`$, every eligible $`x`$ admits a collision of length $`n=\lceil C\log p\rceil`$ whose two reversed words have different sums.
- **Keep the even digits.** For some fixed $`D>0`$, every eligible $`x`$ of odd order admits a collision of length $`2m`$, $`m=\lceil D\log p\rceil`$, whose two even-position sums differ. Positions start at zero.

In either assertion one may require the test on all sufficiently large primes or just on a set of primes of natural density one. Reversal also works with the odd-order restriction. One may even allow exceptions whose **mean number per prime is $`o(\log X)`$ on $`X<p\le2X`$**. Unconditionally, for every $`\epsilon>0`$ a fixed width coefficient gives at most $`p^\epsilon`$ exceptions at each sufficiently large prime. The sublogarithmic mean at one fixed width coefficient remains open.

Write $`S_m(z)`$ for the binary sumset and $`s_m(z)`$ for its size. For parity put $`A=S_m(x^2)`$ and $`\Delta=A-A`$. The complete test at an individual multiplier has three equivalent forms,

```math
 \begin{aligned}
 &|A+xA|<|A|^2,
 \\&a+xb=a'+xb'\quad\text{for some }a,a',b,b'\in A,\ a\ne a',
 \\&x\in\{u/v:u,v\in\Delta,\ uv\ne0\}.
 \end{aligned}
```

The equivalence follows by subtracting the two representations. It is enough to force a single mixed collision even if $`|A|^2\le p`$. For instance, at $`p=13751`$, $`x=3250`$, $`m=7`$, the set $`A`$ has 116 elements. There is a set of 118 elements whose pairwise differences all belong to $`\Delta`$. Two distinct ordered pairs from this larger set must give the same value of $`a+xb`$, since $`118^2>p`$. Their differences yield the required binary collision. An explicit one is $`1+x^4+x^5+x^6+x^{11}=x`$, whose even part is $`5684\bmod p`$. [Difference packing and finite verification](packings-from-differences-of-binary-power-sums.md)

## Why a positive gap forces both collisions

Put $`h=\inf_\alpha\log M(\alpha)`$ over nontorsion algebraic units, where $`M`$ denotes Mahler measure. Assume $`h>0`$. For fixed $`k`$ distinct eligible multipliers $`x_1,\ldots,x_k`$, let $`J_u\subset\mathbb F_p^k`$ consist of the joint evaluations of one binary word of width $`u`$. For every fixed $`0<\epsilon<1`$ we claim that

```math
 |J_u|\ge p^{k(1-\epsilon)}
 \qquad\text{at }u=\lceil C_{h,\epsilon}k\log p\rceil.                 \tag{1}
```

The constant is independent of $`k`$, with a prime threshold allowed to depend on fixed $`k`$. At $`k=1`$ choose $`\epsilon<1/2`$ and apply (1) to $`x^2`$, which has the same order as $`x`$ when the latter is odd. Then $`s_m(x^2)^2>p`$, forcing the parity collision. In fact the fraction of class pairs surviving as distinct sums is at most $`p^{-1+2\epsilon}`$. At $`k=2`$ the same choice gives more than $`p`$ joint values for every pair of distinct eligible multipliers $`x,y`$. Two words agree at $`x`$ and disagree at $`y`$. Take $`y=x^{-1}`$, since the reversed word of length $`n`$ evaluates to $`x^{n-1}`$ times the original word evaluated at $`x^{-1}`$.

Here is a sumset proof of (1). Choose $`A_0>1/h`$ and $`n_0=\lceil A_0 k\log p\rceil`$. The signed diameter bound says every vector has a representative with integer coefficients of total absolute value at most $`K n_0`$, with $`K`$ depending only on $`A_0`$. [Proof of the joint signed diameter bound](how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles)

Fix a large integer $`B`$, write each coefficient uniquely as $`(2B+1)v_i+r_i`$ with $`|r_i|\le B`$, and note that $`\sum_i|v_i|\le K n_0/(B+1)`$. This follows from $`|(2B+1)v+r|\ge (B+1)|v|`$ for nonzero integer $`v`$. The remainder sums are a translate of $`rJ_{n_0}`$ with $`r=2B`$, where $`rJ`$ is an ordinary repeated sumset. Counting the possible quotient vectors gives

```math
 |rJ_{n_0}|\ge p^k \exp[-n_0 f(K/(B+1))],\qquad
 f(a)=\inf_{0\lt z<1}\left(\log\frac{1+z}{1-z}-a\log z\right).
```

Indeed $`((1+z)/(1-z))^{n_0}`$ is the generating function for their total absolute value before imposing the budget. Since $`f(a)\to0`$ as $`a\downarrow0`$, take $`B`$ large enough to get $`\log|rJ_{n_0}|\ge k(1-\epsilon/2)\log p`$. For $`u\ge n_0`$ let $`V`$ denote coordinatewise multiplication by $`(x_i^u)_i`$. Then $`J_{2u}=VJ_u+J_u`$. Plünnecke's inequality applied with first set $`VJ_u`$ and summand $`J_u`$ gives

```math
 |rJ_{n_0}|\le|rJ_u|\le |J_u|
        \left(\frac{|J_{2u}|}{|J_u|}\right)^r .
```

Indeed the inequality bounds the size of a nonempty subset of $`VJ_u`$ plus $`rJ_u`$ by the right hand side, and that sum contains a translate of $`rJ_u`$. Thus at every width doubling the deficit of $`\log |J_u|`$ below $`\log |rJ_{n_0}|`$ is multiplied by at most $`1-1/r`$ as long as it is positive. A fixed number of doublings gives (1). Arbitrary extra digits preserve each support by zero padding. [Petridis, Plünnecke's inequality](https://arxiv.org/abs/1101.2532)

## Two palindromes and a four-position test for reversal

The general reversal test can even restrict both words to two consecutive palindromes. To see this, take two blocks of length $`2r+1`$ and keep the central digit zero in each. In each block the independent symmetric pairs give the scalar set $`T_r=\{\sum_{j=1}^r e_j(x^j+x^{-j}):e_j\in\{0,1\}\}`$. For the joint marks $`x,x^{-1}`$, the two blocks contribute this set in directions $`(x^r,x^{-r})`$ and $`(x^{3r+1},x^{-3r-1})`$. Their determinant is nonzero if the order exceeds $`4r+2`$. Their joint sumset therefore has exactly $`|T_r|^2`$ elements. Under a positive gap, (1) at two marks gives joint support greater than $`p^{3/2}`$ at some logarithmic width $`r`$. Summing the two coordinates of the joint evaluations at positions 1 through $`r`$ maps onto $`T_r`$ with fibers of size at most $`p`$. Hence $`|T_r|>\sqrt p`$, and even this restricted family gives a collision that disappears under reversal. The small-unit argument below obstructs every family of binary words.

There is an unconditional shortcut for a collision using exactly four positions. At width $`n`$ and order greater than $`2(n-1)`$, every such collision disappears under reversal. Write its four signed powers as $`u_i=\pm x^{a_i}`$ with distinct exponents. If both orientations vanished, $`\sum_i u_i=\sum_i u_i^{-1}=0`$. The first and third elementary symmetric functions would vanish, making $`\prod_i(T-u_i)`$ even. At an odd prime this pairs a root with its negative, forcing $`x^{2(a_i-a_j)}=1`$ for different positions. A surviving five-position collision occurs for the reciprocal polynomial $`T^6-T^4-T^3-T^2+1`$, which has a real root greater than one, and the corresponding relation persists at arbitrarily large eligible reductions. At logarithmic width the four-position argument covers at most $`O(n^4)`$ multipliers per prime, by translating the lowest exponent to zero and counting the roots of the resulting polynomials.

## Obstructions from small units

For reversal, suppose $`h=0`$ and fix any proposed $`C`$. Choose a nontorsion unit $`\alpha`$ with $`H=\log M(\alpha)<1/C`$ and $`M(\alpha)`$ below the real root of $`t^3-t-1`$. By Smyth's theorem its minimal polynomial $`P`$ is reciprocal, so $`\alpha^{-1}`$ is a conjugate. Take degree-one reductions $`x`$ of $`\alpha`$. For every signed word difference $`F`$ of width $`n`$ with $`F(x)=0`$, the integer norm of $`F(\alpha)`$ is divisible by $`p`$. On the other hand its absolute value is at most $`n^{\deg P}\exp((n-1)H)<p`$ at all sufficiently large primes. Hence $`F(\alpha)=0`$, $`P\mid F`$, and $`F(x^{-1})=0`$. Every collision survives reversal. [Smyth's nonreciprocal bound](https://www.pure.ed.ac.uk/ws/portalfiles/portal/1874954/Smyth240707.pdf#page=8)

There are enough eligible reductions even after restricting to odd order. Apply Debry and Perucca to the infinite cyclic subgroup generated by $`\alpha`$ at the prime 2. A positive density of the prime ideals have odd reduction order. In a dyad $`(X,2X]`$, ideals of residue degree greater than one account for $`O_\alpha(\sqrt X)`$. Rational primes at which the reduction order is below $`(\log_2(2X))^2`$ divide the product of norms of $`\alpha^i-1`$ up to this exponent. The logarithm of the absolute product is $`O_\alpha((\log X)^4)`$. Deleting these primes and counting at most $`\deg P`$ degree-one ideals per prime still leaves a positive proportion of rational primes in each sufficiently large dyad. [Debry and Perucca, Theorems 2 and 3](https://arxiv.org/pdf/1312.6620#page=2)

For parity there is a direct obstruction as soon as a nontorsion unit has $`2D\log M(\alpha)<1`$. First replace it by a fixed iterated square root without increasing its measure so that the new minimal polynomial $`P`$ has $`P(T^2)`$ irreducible. In a compatible square-root tower the relative degrees over the starting field grow at least proportionally to $`2^j`$ at depth $`j`$ because the relative norm has absolute logarithmic height equal to that relative degree times $`2^{-j}`$ times the original height, and Northcott bounds these nontorsion heights away from zero in the fixed field. Thus only finitely many tower steps have relative degree one. Use a base beyond the last such step. [Square-root normalization](when-binary-power-sums-separate-by-residue-class.md#why-a-small-unit-produces-a-linear-number-of-classes-on-many-primes)

Write $`\beta^2=\alpha`$ for the next root, with $`[\mathbb Q(\beta):\mathbb Q(\alpha)]=2`$. Its Mahler measure equals that of this normalized $`\alpha`$. Reduce $`\beta`$ at the eligible odd-order degree-one primes just described. Since $`2D\log M(\beta)<1`$, the same norm bound shows that every width-$`2m`$ return at the reduced $`x`$ vanishes at $`\beta`$. Writing it as $`E(\beta^2)+\beta O(\beta^2)=0`$ gives $`E(\alpha)=O(\alpha)=0`$ by linear independence. In particular the even-position sums agree modulo $`p`$. This prevents the mixed collision on a positive fraction of every large dyad. At a specified $`D`$ the proposed parity criterion therefore requires $`2Dh\ge1`$. Lehmer's explicit number of measure $`1.176280818\ldots`$ already rules out every $`D<3.07962`$.

## Counting the exceptional multipliers

A small unit actually supplies logarithmically many exceptions. Fix a total width coefficient $`C_0>0`$, let reversal use width $`\lceil C_0\log p\rceil`$ and let parity use $`2\lceil(C_0/2)\log p\rceil`$. If some nontorsion unit has log measure strictly below both $`1/C_0`$ and the logarithm of the plastic number, then a positive proportion of the primes in every sufficiently large dyad have at least $`c\log p`$ distinct eligible odd-order multipliers failing **both** tests. The constant $`c>0`$ depends on the source and $`C_0`$. Thus for either test Lehmer is equivalent to the existence of one fixed width coefficient at which the mean number of exceptions is $`o(\log X)`$ on $`X<p\le2X`$. A density-zero set of primes may be discarded, and even a vanishing normalized mean along one sequence of dyads suffices.

For the proof one can choose the unit $`\alpha`$ to have $`P(T^b)`$ irreducible for every $`b\ge1`$ without increasing its measure. In the original field take a primitive generator of the rank-one summand containing the unit class in the free abelian unit group modulo torsion. Its absolute logarithmic height does not increase and its degree does not exceed the original degree. Primitivity makes the class indivisible by every prime $`q`$, excluding a $`q`$th power in the original field. It also excludes $`-4\gamma^4`$ since $`2\gamma^2`$ would be a unit whose square is $`-\alpha`$. The binomial irreducibility criterion now applies to all exponents. Its minimal polynomial $`P`$ is reciprocal by the measure bound and Smyth's theorem. [Full-degree normalization for all radicals](binary-sums-at-power-preimages-of-a-fixed-unit.md)

On $`X<p\le2X`$ use $`N=\lceil C_0\log(2X)\rceil+2`$ and all $`1\le b\le B=\lfloor a\log X\rfloor`$. Put $`\beta^{2b}=\alpha`$ and $`H=\log M(\alpha)`$. Every signed word of width $`N`$ at $`\beta`$ splits into $`2b`$ words at $`\alpha`$. At the fixed source the number of distinct signed values through width $`j`$ is at most $`e^{jH}(2+j)^{O_\alpha(1)}`$ by counting lattice points in its embedding box. Multiplication over the classes bounds the number of values at $`\beta`$ by $`\exp(NH+O_\alpha(b\log(2+N/b)))`$. Since $`C_0 H<1`$, take $`a>0`$ sufficiently small that this is $`O(X^{1-\eta})`$ for some $`\eta>0`$ at all these strides. Each nonzero value has integral norm with log absolute value at most $`2b(\deg P)\log N+(N-1)H`$. It can introduce at most $`O_{\alpha,C_0}(\log\log X)`$ primes in the dyad. The union over all values and all strides costs $`o(X/\log X)`$ primes. At all remaining reductions, every width-$`N`$ collision lifts to a multiple of the irreducible reciprocal $`P(T^{2b})`$. All such returns survive reversal and split by parity. [Distinct signed values in the power-preimage sieve](when-binary-power-sums-separate-by-residue-class.md#why-a-small-unit-produces-a-linear-number-of-classes-on-many-primes)

Take the positive proportion of primes where $`\alpha`$ has an eligible odd-order reduction $`z`$. On a positive subproportion one also has $`\gg B`$ exponents $`1\le b\le B`$ coprime to $`p-1`$. Indeed the fraction of indices coprime to the product of all primes up to a fixed $`Y`$ is asymptotically $`\gg1/\log Y`$. Larger prime divisors of $`p-1`$ delete a fraction at most $`\sum_{Y<q\le B,\ q\ \mathrm{prime},\ q\mid p-1}1/q`$, whose prime mean is $`O(1/Y)`$ by Brun–Titchmarsh. Choose $`Y`$ so large that Markov's inequality discards less than half the original prime proportion. For every remaining $`b`$ there is a unique odd-order $`x`$ with $`x^{2b}=z`$. Each has the order of $`z`$. A repeated $`x`$ for two exponents would have order at most $`2B`$, contradicting eligibility for large $`X`$. This proves the multiplicity assertion. [Coprime exponent count on a dyad](when-the-mean-number-of-small-binary-supports-exceeds-log-p.md#counting-coprime-exponents-at-primes-with-a-root)

## First collision at a fixed Salem reduction

For a **fixed Salem number** $`1<\alpha<2`$ the parity test has an elementary endpoint at every sufficiently large prime. Let $`z=x^2`$ be any reduction of $`\alpha`$ modulo $`p`$. If $`D\log\alpha\ge1/2`$, every such $`z`$ satisfies $`s_m(z)>\sqrt p`$. Thus every square root $`x`$ admits a mixed collision, including when $`D\log\alpha=1/2`$. If $`D\log\alpha<1/2`$ and the minimal polynomial $`P`$ of $`\alpha`$ has $`P(T^2)`$ irreducible, the preceding norm and independence argument gives separation at every such square root. The substitution assumption applies only to this last direction.

To prove the endpoint, take just the first $`k=\lceil\log p/(2\log\alpha)\rceil`$ positions, so $`k\le m`$. The ordered real binary sums at $`\alpha`$ have largest adjacent gap at most one. Inductively, adding the next position takes a union with a translate by $`\alpha^i`$, with $`\alpha^i\le1+\sum_{j<i}\alpha^j`$ since $`\alpha<2`$. The largest sum is $`(\alpha^k-1)/(\alpha-1)`$, so $`s_k(\alpha)\ge1+(\alpha^k-1)/(\alpha-1)>\sqrt p`$. A difference of unequal real sums has nonzero integral norm of absolute value at most $`k^{\deg P}\alpha^{k-1}<k^{\deg P}\sqrt p`$, since $`M(\alpha)=\alpha`$. For fixed $`\alpha`$ this is below $`p`$ for all sufficiently large primes. Thus all the native values at this prefix remain distinct at every reduction. More generally the proof is uniform whenever $`k^{\deg P}\le\sqrt p`$.

There is also a two-sided estimate for the first width with a mixed collision. Suppose $`\alpha`$ is a fixed Salem number below the real root of $`t^3-t-1`$, its degree is $`d`$, and $`P(T^2)`$ is irreducible. At every root $`x`$ of $`P(T^2)`$ modulo a sufficiently large prime the first total width is

```math
       \frac{\log p-2(d-2)\log\log p}{\log\alpha}+O_\alpha(1).
```

In fact put $`V(m)=\alpha^m m^{d-2}`$. At $`\beta^2=\alpha`$, every signed difference at width $`2m`$ has norm of absolute value at most $`K_\alpha V(m)^2`$. The two expanding embeddings each contribute $`O_\alpha(\alpha^m)`$, the two contracting embeddings contribute bounded factors and the remaining $`2(d-2)`$ embeddings contribute $`O(m)`$ each. When $`K_\alpha V(m)^2<p`$ every relation lifts and splits by parity. In the other direction the real binary support at $`\alpha`$ has size at least $`c_\alpha V(m)`$, and distinct real values remain distinct at $`z=x^2`$ while $`K'_\alpha V(m)<p`$ by the same embedding bound in the base field. Take the first $`m`$ with $`c_\alpha V(m)>\sqrt p`$. Since consecutive ratios of $`V`$ are bounded, the lifting condition still holds there for large $`p`$. The two thresholds differ by at most $`O_\alpha(1)`$ positions. Existence of a mixed collision is monotone under zero padding, so odd widths between two even widths affect the answer by at most one. [Binary support of a fixed small Salem number](how-many-binary-subset-sums-does-a-small-salem-number-have.md)

## Obstructions as the polynomial varies

For every $`\epsilon>0`$ one may choose $`C`$ so that at most $`p^\epsilon`$ eligible multipliers fail the reversal test at **every** sufficiently large prime. Here is the estimate without assuming a positive gap. If reversal preserves every collision at $`x`$, the joint binary support for $`x,x^{-1}`$ has size at most $`p`$. Put $`a=1/(\pi e^3)`$, take $`j=\lceil a^{-1}\log(8C)\rceil`$, and let $`n_0=\lfloor n/j\rfloor`$. Consider the level-one filtration of the joint evaluation lattice. If its low part fills a prefix of length $`t\le n_0`$, the fair binary sum $`Y`$ of $`jt`$ positions satisfies

```math
       p^2\max_v\Pr(Y=v)\le(1-e^{-aj})^{-t}\lt p .
```

Indeed the characters of $`\mathbb F_p^2`$ index distinct cosets of the integral lattice in the dual evaluation lattice at that prefix, by Vandermonde. For each character let $`v_\xi`$ be its centered representative. The Fourier modulus at a single block is at most $`\exp(-2\|v_\xi\|_2^2)`$, by multiplying the fair-bit cosine bounds. Shifting each block permutes the characters. Hölder bounds the sum of the nontrivial Fourier moduli at $`jt`$ by $`\sum_{\xi\ne0}\exp(-2j\|v_\xi\|_2^2)`$. The same scaled-dual Gaussian bound as for one coordinate gives the displayed estimate by inversion, using $`t\le n/j`$ for the strict inequality. This would require more than $`p`$ joint values. [Scalar Gaussian mass argument](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#mixing-with-one-use-of-each-consecutive-position) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19)

Thus every prefix through $`n_0`$ has positive high codimension. For $`C`$ large, $`n_0>8\log p`$. The last equal pair in the joint determinant proof yields an irreducible unit polynomial of degree at most $`2\log p`$ and log measure below $`2\log p/n_0`$, vanishing at one of $`x,x^{-1}`$. Indeed the determinant inequality there, at $`w=1`$, is $`(2-s)\log p>(n_0-2q)\log M(P_0)+q`$, where $`q\le2\log p`$ and $`s`$ counts unmarked coordinates of the primitive polynomial $`P_0`$. This gives the measure bound by division, and $`s<2`$ supplies a marked factor. The order cutoff excludes cyclotomic factors. Smyth's bound makes the factor reciprocal when $`C`$ is large, so it vanishes at both coordinates. The polynomial count of Dubickas and Konyagin with a fixed cap just above $`2j/C`$ for the logarithmic measure bounds the number of possible roots by $`p^{2j/C+o(1)}`$. Here bounded degrees give only finitely many candidates, and each polynomial has at most $`2\log p`$ roots. Taking $`C`$ large proves the claimed scarcity. [Joint determinant inequality](how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles) · [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

At an eligible odd-order $`x`$ with no mixed collision, $`s_m(x^2)\le\sqrt p`$. For sufficiently large fixed $`D`$, the all-prime inverse at this threshold supplies a reciprocal nontorsion unit polynomial $`P`$ at $`x^2`$ of degree at most $`\log p`$ and logarithmic measure $`O(\log D/D)`$. In particular at every sufficiently large prime at most $`p^{O(\log D/D)+o(1)}`$ eligible odd-order multipliers fail this parity test. Indeed the all-prime list of polynomials in that inverse has this size, each has at most $`\log p`$ roots, and squaring is injective on the odd-order subgroup. Outside a density-zero set of primes the entire binary collision partition at $`x^2`$ agrees with that at a complex root of such a polynomial. The bound there is

```math
 \log M(P)\le \frac1{2D}+\frac{113}{23520D^3}+O(D^{-4})+o_{p\to\infty}(1).
```

Here $`D`$ is fixed before taking $`p\to\infty`$. This identifies an algebraic obstruction at each exception. Proving that one finite $`D`$ rules out all those exceptions on a density-one set of primes would establish the uniform gap. [Inverse theorem at square-root support](root-at-the-square-root-support-threshold.md)

Allowing a slowly growing number of copies makes the logarithmic growth exponent at one fixed width equal to the Mahler infimum. The same infimum determines the exact width at which every residue has at least four even–odd representations. [Fixed-width formula](the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md) · [Threshold for multiple representations](the-critical-width-for-a-fixed-fraction-of-mixed-binary-collisions.md)
