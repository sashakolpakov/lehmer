# How few consecutive powers are ratios of short integral words

Let $`x\in\mathbf F_p^\times`$ be a reduction of a nontorsion algebraic unit $`\alpha`$, let $`n=\lceil\log_2p\rceil`$, $`d=\deg\alpha`$, $`H=\ln M(\alpha)`$, and fix $`A>0`$. Form the set $`\mathcal R`$ of all nonzero prime ratios $`P(x)/Q(x)`$, where $`P,Q`$ are arbitrary integral polynomials of degrees below $`n`$, each with coefficient one-norm at most $`n^A`$, and $`Q(x)\ne0`$. Suppose $`H\to0`$ and $`d\ln(2n)=o(nH)`$. For every fixed integer $`k\ge1`$ and every nonempty $`S\subset\mathcal R`$, writing $`S^{(k)}`$ for its set of products of $`k`$ factors, one has uniformly

```math
                  \ln|S^{(k)}|\ \ge\ k\ln|S|-o_{k,A}(nH).               \tag{1}
```

In particular every multiplicative interval of $`T\le\exp(C nH)`$ successive powers, with an arbitrary nonzero initial factor and any nonzero common ratio, contains at most $`\exp(o_{A,C}(nH))`$ **distinct residues** from $`\mathcal R`$. Indeed its $`k`$-fold products occupy at most $`kT`$ residues. Apply (1) to its intersection, divide by $`knH`$, take the upper limit and then send $`k\to\infty`$. This applies to the first $`T`$ shifts of a prime phase record as well as to intervals beginning arbitrarily far along the same orbit. The first $`n`$ powers themselves lie in $`\mathcal R`$, consistent with $`\ln n=o(nH)`$. The same intersection bound holds on multiplicative progressions of fixed rank and cardinality at most $`e^{C nH}`$ presented properly, since the $`k`$-fold products then have cardinality at most $`k^{\rm rank}e^{C nH}`$.

The hypotheses would apply to counterexamples to the Mahler gap with sufficiently large reducing primes chosen successively at each source. They permit arbitrarily many expanding conjugates. For rational numbers, product bounds for sets of fractions of bounded height were established by Bourgain, Konyagin and Shparlinski and strengthened by Cilleruelo. Here the degree, the field and the reduction may all vary. [Cilleruelo, *A note on product sets of rationals*](https://arxiv.org/abs/1405.1187)

## Comparing products before reduction

Choose a single representing pair of polynomials for each residue in $`S`$ and lift its value to $`z=P(\alpha)/Q(\alpha)`$ in $`K=\mathbf Q(\alpha)`$. The chosen lifts are distinct. With all embeddings counted including both members of each complex pair, write $`L=nH+A d\ln n`$. For each nonzero numerator or denominator value $`w`$,

```math
       \sum_\sigma \ln^+|\sigma w|\le L,\qquad
       1\le |N_{K/\mathbf Q}w|\le e^L,\qquad
       |\ln|\sigma w||\le L .
```

The first inequality evaluates the coefficient bound in each embedding, and the other two use integrality. Products of $`k`$ chosen lifts agree after reduction only if they agree already in $`K`$. Clearing the original denominators of two products gives a polynomial difference of degree at most $`2k(n-1)`$ and coefficient one-norm at most $`2n^{2kA}`$. A nonzero evaluation has norm at most $`(2n^{2kA})^d e^{2knH}<p`$ for large marks, since $`k`$ is fixed, $`H\to0`$ and $`\ln p\sim n\ln2`$. Any vanishing residue forces divisibility of the norm by $`p`$, also when reduction was given only on the power order, by the resultant. It suffices to count the distinct products of the chosen lifts.

## Removing cancellation and counting factorizations

Use the full ring of integers of $`K`$. Write the principal fractional ideal $`(z)`$ uniquely as $`\mathfrak a_z/\mathfrak b_z`$ with coprime integral ideals. Both norms are at most $`e^L`$, by the chosen representation. The following two bounds are uniform in the field. Every ideal of norm at most $`e^{kL}`$ has $`o_{k,A}(nH)`$ distinct prime ideal factors and at most $`\exp(o_{k,A}(nH))`$ ideal divisors. To see this put

```math
                         Z=\sqrt{nH/(d\ln(2n))}\longrightarrow\infty.
```

There are at most $`dZ`$ prime ideals of norm at most $`Z`$, by lying over rational primes at most $`Z`$. Their exponents are at most $`kL/\ln2`$, so their contribution to the logarithm of the divisor count is $`O_{k,A}(dZ\ln(2n))=o(nH)`$. Among primes of norm greater than $`Z`$ the sum of exponents is at most $`kL/\ln Z=o_{k,A}(nH)`$. This gives the two bounds since an exponent $`j`$ allows $`j+1\le2^j`$ divisors at its prime.

Independently give each prime ideal appearing in the finite family a positive or negative sign with equal probability. Keep a lift if the prime ideals dividing its numerator ideal are positive and those dividing its denominator ideal are negative. On average a fraction at least $`\exp(-o_A(nH))`$ survives. Choose a labeling attaining the average and denote the kept set by $`S'`$. No numerator ideal of any kept element shares a prime factor with any kept denominator ideal. In any $`k`$-fold product of kept elements the reduced numerator and denominator ideals are consequently the respective products of their factors, each of norm at most $`e^{kL}`$. For a prescribed nonzero product the divisor bound shows that there are at most $`\exp(o_{k,A}(nH))`$ choices for all $`2k`$ component ideals.

Two chosen lifts with identical component ideals differ by a unit. In each archimedean embedding the log modulus of their quotient lies in $`[-4L,4L]`$. In this box there are at most $`\exp(O_A(d\ln(2n)))`$ possible units. Indeed a nontorsion unit of degree at most $`d`$ has some logarithmic embedding modulus greater than $`c/d^2`$, by Dobrowolski's lower bound and the positive bounded-degree minimum. Its degree inside this field may be smaller than $`d`$ without weakening the stated inequality. Distinct log-unit vectors are therefore $`c/d^2`$-separated in maximum norm. Cover the box by smaller cubes to get at most $`(1+C d^2 L)^d`$ vectors. The kernel consists of roots of unity by Kronecker's theorem, and their number in a degree-$`d`$ field is at most $`2d^2`$ since $`\varphi(t)\ge\sqrt{t/2}`$. Here $`d\le n`$ eventually and $`L=O_A(n)`$. This verifies the bound, whose logarithm is $`o(nH)`$. [Dobrowolski's lower bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

Thus any prescribed product has at most $`\exp(o_{k,A}(nH))`$ ordered representations among $`(S')^k`$. The number of ordered inputs is $`|S'|^k\ge |S|^k\exp(-o_{k,A}(nH))`$. Counting the output values, then reducing at the prime, proves (1).

## Application to forward shifts

For a Salem number in this range, the planar cell construction for a forward shift $`u`$ samples pairs of evaluations of integer polynomials of degree below $`n`$ and coefficient one-norm $`O_b(n)`$. Any two distinct pairs with coincident projection $`a+ub`$ force $`u`$ to be a ratio of their coordinate differences at the prime. The denominator is nonzero because distinct pairs remain distinct there. Thus in any prescribed interval of at most $`e^{C nH}`$ distinct forward shifts all but $`e^{o(nH)}`$ have **every** such cell projection injective, simultaneously for all templates. For the remaining shifts the single-lag exponential estimate at distortion below one third absorbs their number. This gives an arithmetic alternative to the planar incidence bound for the chronological lower return estimate. The incidence argument also treats arbitrary sets of shifts, which need not lie in a short interval. [Cell construction and prescribed-shift bound](how-many-multiplicative-shifts-can-match-one-observed-phase-word.md) · [Chronological quantiles](the-first-approximate-repetition-on-the-same-prime-orbit.md)
