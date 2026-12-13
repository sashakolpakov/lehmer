# How often both binary collision tests have more than a logarithmic allowance of exceptions

Fix $`D>0`$ and use the $`n=2\lceil D\log p\rceil`$ positions $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. A collision is a signed polynomial $`F`$ of degree below $`n`$ with coefficients in $`\{-1,0,1\}`$ and $`F(x)=0`$. Let $`N_p`$ count the multipliers of odd order at least $`(\log_2 p)^2`$ at which **every** collision remains an equality both after reversing the digits and after retaining only the even positions. Write $`\Pr_X,\mathbb E_X`$ for the uniform probability and mean over the primes $`X<p\le2X`$. Unmarked logarithms are natural.

If Lehmer's conjecture fails, then for every fixed $`D`$ the proportion with many simultaneous exceptions satisfies

```math
 \liminf_{X\to\infty}\Pr_X\{N_p>T\log p\}
 \ \ge\ \exp\!\left[-\left(\frac{2}{\log 2}+o(1)\right)
                              \log T\,\log\log T\right]
 \qquad(T\to\infty).                                                    \tag{1}
```

In particular, Lehmer's conjecture is equivalent to the existence of fixed $`D>0,L\ge0`$ for which

```math
       \liminf_{X\to\infty}
       \frac{\mathbb E_X (N_p-L\log p)_+}{\log X}=0 .                    \tag{2}
```

The same equivalence holds for the exceptions to either test separately and after omitting a fixed set of primes of relative density zero from the sums. Indeed, a positive Mahler gap forces both types of distinguishing collision at every eligible odd-order multiplier for sufficiently large $`D`$ and $`p`$. Under failure take any fixed $`T>L`$ large enough for (1). Reversal at width $`n`$ tests $`F(x^{-1})=0`$, so zero padding allows a common width for the two tests. [The two collision criteria](one-binary-collision-tests-the-mahler-gap.md#why-a-positive-gap-forces-both-collisions)

## One reciprocal source supplies the exceptions

Choose a nontorsion unit $`\alpha`$ of logarithmic Mahler measure $`H<1/(2D)`$ with reciprocal minimal polynomial $`P`$ such that $`P(T^s)`$ is irreducible for every positive integer $`s`$. Under failure, taking a primitive generator modulo torsion on a small unit's line does not increase its measure, and the binomial irreducibility criterion gives all the substitutions. Taking the initial measure below the plastic number gives reciprocity by Smyth's theorem. [Primitive source construction](binary-sums-at-power-preimages-of-a-fixed-unit.md#the-contributions-of-the-residue-classes-of-exponents) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For some fixed $`a>0`$ put $`B=\lfloor a\log X\rfloor`$. Except at $`o(X/\log X)`$ primes of the dyad, simultaneously for $`1\le b\le B`$ and every root $`x`$ of $`P(T^{2b})`$ modulo $`p`$, each signed collision at $`x`$ is divisible over $`\mathbb Q`$ by $`P(T^{2b})`$. At a complex root $`\beta^{2b}=\alpha`$, grouping coefficients by exponent modulo $`2b`$ gives at most $`\exp(nH+O_\alpha(b\log(2+n/b)))`$ different signed values. This follows by bounding each block of length $`k`$ in the embedding lattice of $`\mathbb Z[\alpha]`$ by $`\exp(kH)(2+k)^{O_\alpha(1)}`$. Use the largest width on the dyad and choose $`a`$ small enough that the resulting bound is $`X^{1-\eta}`$ for some $`\eta>0`$. Each nonzero value has integral norm of absolute value at most $`n^{2b\deg P}\exp(nH)`$. Removing its prime divisors in the dyad for all values and exponents costs $`X^{1-\eta}(\log X)^{O(1)}`$ primes. A remaining collision thus vanishes at $`\beta`$, giving divisibility. The divisor is even in $`T`$ and reciprocal, so the even part of the collision polynomial is also divisible by it, and $`F(x^{-1})=0`$. [Block count and reduction](binary-sums-at-power-preimages-of-a-fixed-unit.md#the-contributions-of-the-residue-classes-of-exponents)

We may also require every reduction $`z`$ of $`\alpha`$ to have order greater than $`(\log_2(2X))^2+2B`$. Exclude the prime divisors of the nonzero integers $`N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^i-1)`$ through this cutoff. Their logarithms are $`O_\alpha(i+1)`$, so only a power of $`\log X`$ primes are lost.

## Prescribing odd order and many odd roots at the same prime

Apply Debry and Perucca's Theorem 2(a) to $`\langle\alpha\rangle`$ over $`K=\mathbb Q(\alpha,i)`$ at the prime 2. It supplies a fixed $`j\ge2`$ such that, with

```math
 F=K(\zeta_{2^j},\alpha^{1/2^j}),\qquad F'=F(\zeta_{2^{j+1}}),
 \qquad [F':F]=2 .
```

Let $`M`$ be any squarefree product of odd primes outside the ramified rational primes of the normal closure of $`F'`$. Put $`E=F(\zeta_M,\alpha^{1/M})`$. That normal closure and $`\mathbb Q(\zeta_M)`$ are linearly disjoint since their intersection is unramified at every finite prime of $`\mathbb Q`$ and hence is $`\mathbb Q`$ by Minkowski's discriminant bound. Thus $`F'`$ is quadratic over $`F`$ even after base change to $`F(\zeta_M)`$. The further radical extension has degree dividing the odd integer $`M`$. Consequently $`F'\cap E=F`$. [Debry–Perucca, Theorem 2(a)](https://arxiv.org/pdf/1312.6620#page=2)

Both extensions are Galois over $`F`$. Chebotarev therefore gives density $`1/(2[E:F])`$ among prime ideals of $`F`$ for the Frobenius that splits $`E`$ and acts nontrivially on $`F'`$. Higher residue degrees contribute $`O_F(\sqrt X)`$ ideals on the dyad. At most $`[F:\mathbb Q]`$ degree-one ideals lie over a rational prime. Since $`[E:F]\le M\varphi(M)`$, for each fixed $`M`$ at least $`c_F/M^2`$ of the rational primes on every sufficiently large dyad have such an ideal, with $`c_F>0`$ independent of $`M`$. At that ideal $`v_2(p-1)=j`$, $`M\mid p-1`$, and the reduction $`z`$ of $`\alpha`$ is both a $`2^j`$th power and an $`M`$th power. Thus $`z`$ lies in the odd-order subgroup and has an $`M`$th root in that subgroup.

## Counting distinct multipliers

Set $`Y=M^4`$. For each $`t\mid M`$, take integers $`B/(2t)<u\le B/t`$ coprime to all primes up to $`Y`$ and to $`p-1`$. With only the first condition, periodicity and Mertens' product give $`\gg B/(t\log Y)`$ such integers as $`X\to\infty`$ at fixed $`M`$, with an absolute implied constant. The number removed by the second condition is at most

```math
       \frac Bt\sum_{\substack{Y\lt q\le B\\q\ \mathrm{prime},\ q\mid p-1}}\frac1q .
```

The prime mean of the sum is $`O(1/Y)`$ by Brun–Titchmarsh, since $`B=O(\log X)`$ and $`\sum_{q>Y}1/(q(q-1))=O(1/Y)`$. Markov's inequality discards $`O((\log Y)/Y)`$ of the primes to keep at least half the first count, simultaneously for every $`t`$. For large $`M`$ the proportion left from the previous section is at least $`c_F/(2M^2)`$, after reducing $`c_F`$ if necessary for the earlier density-zero exclusions. [Coprime exponents in a dyad](when-the-mean-number-of-small-binary-supports-exceeds-log-p.md#counting-coprime-exponents-at-primes-with-a-root)

For each retained $`u`$ put $`b=tu`$. The equation $`x^{2b}=z`$ has exactly $`t`$ roots in the odd-order subgroup, since $`t`$ divides its order, $`z`$ is a $`t`$th power there and $`2u`$ is invertible on that subgroup. Different pairs $`(t,u)`$ give different exponents since $`\gcd(b,M)=t`$. A common root for two exponents would have order at most $`2B`$, whereas its power $`z`$ has larger order. Each root is eligible and fails to exhibit either distinguishing collision. Summing over the divisors gives

```math
       N_p\gg \frac{B\,2^{\omega(M)}}{\log M}
       \quad\text{on a dyadic prime proportion at least }c_F/(2M^2).
```

Take $`M`$ to be the product of the allowed primes up to $`w`$. The prime number theorem gives $`\log M\sim w`$ and $`\omega(M)\sim w/\log w`$. For any fixed $`\epsilon>0`$ take $`w=(1+\epsilon)(\log T)(\log\log T)/\log2`$. The last count exceeds $`T\log p`$ for all sufficiently large $`T`$, followed by sufficiently large $`X`$. Letting $`\epsilon`$ decrease to zero gives (1).

For comparison, for this same fixed $`P`$, the prime mean of the total number of roots of $`P(T^s)`$ summed over all $`s\le 2B`$ is $`(1+o(1))2B`$. This bounds the first moment of the multipliers constructed here even though they exceed every fixed logarithmic allowance on a positive proportion of primes. The unrestricted first moment of $`N_p/\log p`$ can also receive contributions from other sources. [Exact prime mean of power preimages](the-exact-prime-mean-of-binary-power-preimages.md#the-arithmetic-normalization-at-a-single-prime)
