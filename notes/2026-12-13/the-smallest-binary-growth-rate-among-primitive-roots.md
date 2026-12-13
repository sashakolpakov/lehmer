# The smallest binary growth rate among primitive roots

For any multiplier $`z`$ let $`A_n(z)`$ consist of all binary sums on $`1,z,\ldots,z^{n-1}`$. Put $`m=\lceil\log_2p\rceil`$ and define the dimensionless exponent

```math
 \sigma=\inf_\alpha\inf_{n\ge1}\frac{\ln |A_n(\alpha)|}{n\ln2},
```

where $`\alpha`$ ranges over nontorsion algebraic units. Concatenating ordinary words proves submultiplicativity in the length, so the inner infimum is also the limiting growth rate in base two. Lehmer's conjecture is equivalent to $`\sigma>0`$ by the inequalities between native word growth and Mahler measure. Algebraic numbers that are neither units nor zero cannot satisfy a nontrivial binary word collision, since removing the initial monomial of a signed difference leaves a monic polynomial up to sign with constant term of absolute value one. [Native growth bounds and the finite-field formulations](https://arxiv.org/html/1810.13363)

At logarithmic width the following statements identify the exact threshold, including the number of near-minimizing generators one may discard.

- **Lower bound.** Apart from $`X^{2B+o(1)}`$ primes in $`X<p\le2X`$, every $`x`$ of order greater than $`\sqrt p`$ satisfies $`|A_m(x)|\ge p^\sigma`$. Here $`B=\log_2\tau<0.235`$ and $`\tau`$ is Lehmer's degree-ten number. This is unconditional.
- **Attainment at one order.** For every $`\epsilon>0`$, a positive fraction of the primes in every sufficiently large dyad have one order $`U>\sqrt p`$ containing at least $`c_\epsilon\ln p`$ distinct $`z`$ with $`|A_m(z)|\le p^{\sigma+\epsilon}`$. This is unconditional.
- **Attainment at the full order.** Under GRH for the fields in the one-unit residual-index theorem, the preceding statement holds at $`U=p-1`$. The primitive roots in this conclusion can also be selected by taking inverse powers of one primitive root, as described below. The constants and the fraction of primes may depend on $`\epsilon`$.

Consequently a density-one lower bound $`|A_m(z)|\ge p^\delta`$ for some $`\delta>0`$, allowing $`o(\ln p)`$ exceptions **per exact order** above $`\sqrt p`$, is equivalent to Lehmer. With the stated GRH it suffices to impose the bound just at order $`p-1`$. The $`o(\ln p)`$ condition is uniform over the orders being tested. The lower bound supplies no numerical positive value of $`\sigma`$.

## Why the lower bound has the exact exponent

Native growth is at most Mahler measure, so $`\sigma\le B`$ by using $`\tau`$. If $`|A_m(x)|>p^B`$ the claim follows. Otherwise the existing partition-lifting estimate through the Lehmer-number threshold supplies, outside the stated exceptional set of primes, a nontorsion unit $`\beta`$ whose binary words of width $`m`$ have exactly the same partition by endpoint as at $`x`$. Hence $`|A_m(x)|=|A_m(\beta)|\ge 2^{m\sigma}\ge p^\sigma`$. [Complete partition lift at natural width](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md)

## Transferring a fixed finite binary block

Choose $`\alpha`$ and a fixed integer $`J\ge1`$ with $`\log_2 |A_J(\alpha)|/J\le\sigma+\epsilon/4`$. Both choices precede the prime. At any scalar reduction $`y`$ of $`\alpha`$, and for any $`z`$ satisfying $`z^k=y`$, split the sites of a length-$`m`$ word into their $`k`$ residue classes. Each class is a word at $`y`$ times a fixed power of $`z`$. Divide each class into blocks of $`J`$ sites and one remainder of length less than $`J`$. Each complete block contributes at most $`|A_J(\alpha)|`$ choices, and at most $`k(J-1)`$ sites lie in the remainders. Therefore

```math
       \log_2|A_m(z)|\le (\sigma+\epsilon/4)m+k(J-1).                 \tag{1}
```

Taking $`1\le k\le c m`$ for $`c=\min(1,\epsilon/(4J))`$ gives $`|A_m(z)|\le p^{\sigma+\epsilon}`$ for sufficiently large $`p`$, including the rounding in $`m`$. This transfer is a finite combinatorial inequality valid at every prime. It simultaneously controls all the allowed roots and exponents.

Unconditionally a positive fraction of each sufficiently large dyad has a scalar reading $`y`$ of this fixed unit with order $`U>\sqrt p`$ and $`\sum_{\ell\mid U}1/\ell\le1/16`$, the sum over prime divisors. For each $`1\le j\le cm`$ coprime to $`U`$ there is a unique $`z`$ in the order-$`U`$ subgroup satisfying $`z^j=y`$. It generates that subgroup. At least $`(15/16)\lfloor cm\rfloor`$ choices of $`j`$ are coprime, by the union bound. The $`z`$ are distinct since a coincidence requires $`U\mid j-j'`$. This proves the unconditional attainment statement. [Single-source prime selection](counting-multipliers-of-one-exact-order-from-independent-units.md#an-unconditional-bound-for-one-source-and-its-powers)

## Lifting all the way to primitive generators

Under the indicated GRH one can additionally take $`U=(p-1)/h`$ for a fixed positive integer $`h`$ and the same reciprocal-prime bound. Only the one-unit case is required. [Residual-index selection](counting-multipliers-of-one-exact-order-from-independent-units.md#choosing-the-order-with-few-excluded-denominators) · [Järviniemi and Perucca, Unified treatment of Artin-type problems](https://link.springer.com/article/10.1007/s40993-022-00418-6)

Put $`N=p-1=hU`$. For every $`j\le cm/h`$ with $`(j,U)=1`$, the equation $`z^{hj}=y`$ has exactly $`\varphi(N)/\varphi(U)`$ solutions of order $`N`$. Indeed, for a generator $`g`$ write $`y=g^{hv}`$ with $`(v,U)=1`$. The primitive solutions are $`z=g^a`$ with $`a\equiv vj^{-1}\pmod U`$ and $`(a,N)=1`$. The reduction of unit groups from modulus $`N`$ to its divisor $`U`$ is onto by the Chinese remainder theorem. All fibers have the stated cardinality. Different $`j`$ give disjoint fibers because $`z^h`$ has order $`U`$ and $`cm/h<U`$ eventually. Each solution obeys (1) with $`k=hj`$. In particular the number produced is at least

```math
  \frac{15}{16}\left\lfloor\frac{cm}{h}\right\rfloor
              \frac{\varphi(p-1)}{\varphi((p-1)/h)}.                    \tag{2}
```

For $`h`$ fixed this is $`\gg_{\epsilon}\ln p`$. More precisely $`\varphi(N)/(h\varphi(U))=\prod_{\ell\mid h,\,\ell\nmid U}(1-1/\ell)\ge\varphi(h)/h`$. This accounts for every prime dividing the index without assuming $`h`$ or $`j`$ coprime to $`N`$.

Take any one of the primitive lifts $`g_0^h=y`$. For every $`j\le cm/h`$ coprime to $`N`$, the primitive root $`g_0^{j^{-1}\bmod N}`$ lies in the indicated fiber. In particular, prescribe any positive integer bound $`b(p)=o(\ln p)`$, with $`b(p)\ge1`$. Even the statistic

```math
 \min_{\mathop{\rm ord}(g)=p-1}
 \ \max_{1\le j\le b(p),\ (j,p-1)=1}
       \frac{\ln |A_m(g^{j^{-1}\bmod (p-1)})|}{\ln p}                  \tag{3}
```

has density-one lower threshold exactly $`\sigma`$ under the stated GRH because it is at least $`\sigma`$ outside the explicit prime exceptional set, and at most $`\sigma+\epsilon`$ on a positive fraction of each large dyad for every $`\epsilon>0`$. With the minimum over all generators of order above $`\sqrt p`$ and the inverses taken modulo each generator's own order, this last assertion is unconditional. Thus searching every eligible denominator through any sublogarithmic cutoff cannot raise the threshold. The uniform positivity of that threshold is the remaining finite-group question.
