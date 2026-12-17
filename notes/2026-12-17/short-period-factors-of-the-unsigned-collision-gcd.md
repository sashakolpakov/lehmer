# Short-period factors of the unsigned collision gcd

Let $`p`$ be a prime, $`n=\lceil\log_2p\rceil`$ and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y`$ be the number of distinct subset sums of the first $`n`$ powers and $`g=(\ln Y)/n`$. Select any nonempty family of nonzero signed relations on these positions. Write $`w`$ for the largest number of nonzero terms in a selected relation. Forget the signs and form the polynomial

~~~math
 C(T)=\gcd_{S}\left(\sum_{i\in S}T^i\right)\quad\hbox{in }\mathbb F_2[T],
~~~

over the selected supports $`S`$. Fix $`A>0`$ and $`0<\delta\le1`$. Suppose that for every nonconstant monic reciprocal divisor $`D\mid C`$ of degree $`d`$ and constant term one, there is an integer $`1\le r\le Ad`$ such that

~~~math
              b_r(D)=\deg\gcd(D,T^r-1)\ \ge\ \delta d.                 \tag{1}
~~~

Divisors may be reducible. All gcd degrees include multiplicities. The period $`r`$ may depend on $`D`$. A gcd with no such reciprocal divisor satisfies the condition vacuously.

**Growth at the original multiplier.** On a density-one set of primes, (1) gives $`Y\ge\exp(c n)`$ for some $`c=c(A,\delta)>0`$ at all sufficiently large primes, for arbitrarily large selected supports. At every prime the same conclusion holds if $`w`$ is bounded by a fixed constant, with the exponent allowed to depend on that bound. More generally, on every sequence satisfying (1) for which $`g\to0`$ and $`p\to\infty`$,

~~~math
                  \liminf\frac{g\ln w}{\ln(1/g)}\ge\ln2 .             \tag{2}
~~~

In particular, even at unrestricted weights the family satisfying (1) has $`g\ge(\ln2-o(1))\,\ln\ln n/\ln n`$ at every sufficiently large prime. The selected supports can have arbitrary exponent doubling and may all end at the same site.

For example, suppose the nonzero roots of $`C`$ have orders that are powers of three or powers of five and multiplicity at most a fixed $`U`$. This gives (1) with $`\delta=1/2`$ and $`A=3U`$. In any divisor $`D`$, one of the two families accounts for at least half the degree, assigning the root one to either family. Write $`q^a`$ for the largest order in that family, with $`q=3`$ or $`5`$. An irreducible factor carrying that order has degree at least $`2q^a/3`$ if $`a\ge1`$. Indeed the order of two modulo $`q^a`$ is $`(q-1)q^{a-1}`$. Here two generates the units modulo $`q`$, and $`q^2\nmid 2^{q-1}-1`$. Raising $`1+q^j u`$ with $`q\nmid u`$ to its $`q`$th power increases $`j\ge1`$ by one, by the binomial formula. If $`a=0`$, the order is one. Now $`r=2^{\lceil\log_2 U\rceil}q^a\le3Ud`$ covers the entire chosen family with multiplicities. The exponents $`a`$ and the number of irreducible factors can grow. This gives a criterion in terms of the unsigned gcd alone, without testing the possible characteristic-zero lifts individually.

## What one short period contributes

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and let $`H=\ln M(P)`$. Set $`D=P\bmod2`$. Every $`r\ge1`$ and integer $`j\ge0`$ satisfy

~~~math
  2^j r H\ge
   \left(b_r(D)+\sum_{i=0}^{j-1}b_{2^ir}(D)-d\right)\ln2
  \ \ge\ \big((j+1)b_r(D)-d\big)\ln2 .                                \tag{3}
~~~

Indeed multiplication by $`T^r-1`$ on $`\mathbb Z[T]/P`$ has nonzero determinant and nullity $`b_r(D)`$ after reduction modulo two. The determinant is divisible by $`2^{b_r(D)}`$ by integer row operations or Smith normal form. Multiplication by $`T^{2^ir}+1`$ gives the same conclusion with $`b_{2^ir}(D)`$. Multiply these determinants using the factorization of $`T^{2^jr}-1`$. Its absolute norm at $`\alpha`$ is at most $`2^d M(P)^{2^jr}`$ by the complex embeddings. This gives the first inequality. The second follows by divisibility of periods. [Related auxiliary-polynomial bounds for partial periods](../2026-12-16/applying-auxiliary-polynomials-to-partial-residue-periods.md)

If (1) holds for this particular $`D`$, take $`j=\lceil1/\delta\rceil`$. Then

~~~math
                         H\ge\frac{\delta\ln2}{2^j A}.                 \tag{4}
~~~

In the other direction, assume $`H\le(1+o(1))g`$ along a sequence with $`g\to0`$ and set $`L=\ln(1/g)`$. For every fixed $`0\le\theta<1`$, uniformly for $`1\le r\le d g^{-\theta}`$, (3) gives

~~~math
                \frac{b_r(D)}d
                  \le \frac{\ln2+o(1)}{(1-\theta)L}.                  \tag{5}
~~~

Take $`j=\lfloor((1-\theta)L-2\ln L)/\ln2\rfloor`$. The term $`2^j rH/d`$ is then $`O(L^{-2})`$. Thus the common divisor required by slow growth must have small overlap even with periods growing faster than its degree.

## Why the same divisor governs the selected supports

The all-prime inverse theorem supplies a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$ along every sequence with $`g\to0`$. Its degree and height obey $`H\le g+o(g)`$ and $`d/n\le(1+o(1))g/\ln(1/g)`$. The nonreciprocal measure gap makes $`P`$ reciprocal eventually. Outside a single exceptional set of $`O(\sqrt X)`$ primes through $`X`$, for all sufficiently small fixed growth rates the reduction of a suitable such source identifies its binary endpoint partition with the one at $`x`$. Consequently the same $`P`$ divides the signed polynomials of **all** binary collisions there. Indeed any signed relation equates its positive and negative subsets. Reduction modulo two then makes $`D=P\bmod 2`$ a divisor of the unsigned gcd for every selection. Combining (4) with $`H\to0`$ proves the density-one bound by contradiction. [All-prime height and degree inequalities, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Simultaneous preservation of the binary endpoints](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md#one-exceptional-set-for-all-choices-at-the-prime) · [Reciprocity at small measure](../2026-12-15/equal-sums-on-geometric-blocks-with-different-index-centers.md#the-all-prime-estimates)

At the remaining primes, suppose along a subsequence that $`g\ln w/\ln(1/g)\le\ln2-\epsilon`$ for fixed $`\epsilon>0`$. For each chosen signing let $`F`$ be its integer polynomial. Its nonzero value at $`\alpha`$, if any, would have nonzero integral norm divisible by $`p`$ since $`F(x)=P(x)=0\bmod p`$. But the norm is bounded by

~~~math
        \ln\big|\mathop{\mathrm{Norm}} F(\alpha)\big|
                 \le d\ln w+(n-1)H
                 \le n(\ln2-\epsilon+o(1))<\ln p .
~~~

Thus every selected relation lifts at this prime as well. Equation (4) again contradicts $`H\to0`$, proving (2). Bounded $`w`$ immediately rules out any such sequence. For general $`w\le n`$, a violation of the stated lower bound for $`g`$ would have $`g\le(\ln2-\epsilon)\ln\ln n/\ln n`$ and hence $`\ln(1/g)\ge(1-o(1))\ln\ln n`$. This contradicts (2).

For the density-one formulation of the subset-sum conjecture, a hypothetical vanishing growth rate must therefore meet two simultaneous requirements. The short circuits at almost every site require the large covering numbers in the linear-rank theorem. Their supports, including after private deletions, all share the **same** reciprocal divisor satisfying (5). Whether actual powers can meet both requirements on the relevant primes remains open. [Rank bound and precise covering numbers](linear-rank-of-short-collisions-at-the-original-prime.md)
