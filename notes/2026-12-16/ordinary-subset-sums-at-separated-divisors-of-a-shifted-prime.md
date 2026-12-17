# Ordinary subset sums at separated divisors of a shifted prime

At an odd prime put $`n=\lceil\log_2p\rceil`$. Let $`Y_t(x)`$ count the distinct sums of subsets of $`1,x,\ldots,x^{t-1}`$ in the prime field. Choose any integer $`w=w(p)\to\infty`$ with $`w\le n^{1/4}`$, such as the integer part of $`\log\log\log p`$ at large primes. Put $`m=\lfloor\sqrt n\rfloor`$.

* Factor $`p-1=AM`$ with $`1\le A\le w`$, $`\gcd(A,M)=1`$ and $`M`$ squarefree. Require $`v/u>p^{1/w}`$ for every pair of divisors $`u<v`$ of $`M`$.
* Take $`y`$ of order $`R\mid M`$ with $`R>p^{1/2+1/w}`$. Put $`t_0=\lfloor w/A\rfloor`$. Require $`Y_{t_0}(y)<2^{t_0}`$ and $`Y_m(y)\le2^{m/3}`$. The first subset test leaves fewer than $`w3^w`$ candidate residues per prime, by counting roots of nonzero signed polynomials of degree below $`w`$.
* Put $`J=\lfloor n/(8w\log n)\rfloor`$. For each $`1\le j\le J`$ take the unique $`y_j\in\langle y\rangle`$ with $`y_j^j=y`$. Use every $`z`$ of order $`AR`$ with $`z^A=y_j`$. Score $`(A,y)`$ by the **largest** $`Y_n(z)`$ among these $`z`$.

Let $`T_p`$ be the smallest score, with $`T_p=p`$ for an empty test. Here $`J\to\infty`$ uniformly and every prime factor of $`R`$ exceeds $`p^{1/w}>n`$ eventually. The $`y_j`$ exist and are distinct. Each has one $`A`$-th root in $`\langle y\rangle`$, whose products with the elements of exact order $`A`$ give precisely the required preimages. This gives $`\varphi(A)J`$ different $`z`$, all with squarefree index $`M/R`$ coprime to their order.

**The remaining finite-group assertion is that some absolute $`\delta>0`$ satisfies $`T_p\ge p^\delta`$ for every sufficiently large prime.** This is equivalent to positive exponential growth in the original prime-field formulation. It suffices to prove the inequality outside $`o(X/(\log X)^2)`$ primes per dyad. The function $`w`$ may grow arbitrarily slowly. [Original prime-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

More precisely let $`\eta=\inf_\alpha\lim_{t\to\infty}t^{-1}\log_2Y_t(\alpha)`$, taking the counts in characteristic zero and the infimum over nontorsion algebraic units. The limits exist by submultiplicativity. We prove $`T_p\ge p^\eta`$ at every sufficiently large prime. For each fixed $`\delta>\eta`$ there are $`\gg_\delta X/(\log X)^2`$ primes in every sufficiently large dyad on which $`T_p<p^\delta`$. The threshold may depend on $`w`$. Consequently, for every fixed real $`s>0`$,

~~~math
 \lim_{X\to\infty}\min_{X\lt p\le2X}\frac{\log T_p}{\log p}=\eta,\qquad
 \frac{\sum_{X\lt p\le2X}T_p^{-s}}{\pi(2X)-\pi(X)}=X^{-s\eta+o(1)} .
~~~

Native packing bounds the rate in natural logs by $`\log M(\alpha)`$. The native atom estimate gives a positive lower rate whenever the Mahler measures stay bounded away from one. Thus $`\eta>0`$ is equivalent to the desired gap. The degree-ten unit gives $`\eta\le\log_2(1.1763)<1/4`$. [Native rates and packing](the-prime-moments-of-collisions-of-ordinary-binary-words.md#the-native-rate-and-lower-bounds)

## All the word partitions lift at every tested prime

Trim a nonzero signed return through the first $`t_0`$ positions and normalize its sign. This gives a monic unit polynomial of log measure at most $`(\log w)/2`$ by Jensen and Parseval. Some irreducible factor $`P`$ vanishes at $`y`$ modulo $`p`$. Write $`H=\log M(P)`$. For a signed word difference $`F`$ of width $`t`$ with $`P\nmid F`$, evaluation on the conjugates gives

~~~math
            \log|\mathrm{Res}(P,F)|\le(\deg P)\log t+(t-1)H .
~~~

At $`t=m`$ the bound is $`o(\log p)`$ uniformly. Thus every width-$`m`$ equality lifts at $`P`$. The native atom bound gives $`(1-e^{-2H})/2\le m^{-1}\log Y_m(P)`$, using the first term of the positive series for its exponent. Our second test bounds the right side by $`(\log2)/3<1/4`$, whence $`M(P)<\sqrt2`$. [Native binary atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Each tested $`z`$ satisfies $`z^{Aj}=y`$. Pick an irreducible factor $`Q`$ of $`P(T^{Aj})`$ vanishing at $`z`$ modulo $`p`$. Its measure is at most $`M(P)`$ and its degree is at most $`A t_0j\le wj\le n/(8\log n)`$. It is a nontorsion unit polynomial. Indeed $`\Phi_k`$ of degree below $`n`$ has $`k\le2n^2`$ by $`\varphi(k)^2\ge k/2`$, whereas the order of a root of $`\Phi_k`$ divides $`k`$ and the order of $`z`$ exceeds $`\sqrt p`$. At width $`n`$ the same nonzero resultant bound is at most $`n/8+(n-1)(\log2)/2<\log p`$ eventually. Thus **every binary word equality at every tested $`z`$ is exactly equality at a complex root of its $`Q`$**. Submultiplicativity gives $`Y_n(z)\ge2^{n\eta}`$. The bounds hold uniformly over all permitted inputs.

At $`j=1`$ every $`Q`$ just constructed has degree at most $`A t_0\le w`$. Louboutin's degree bound gives $`\log M(Q)\ge(9/4-o(1))(\log\log w/\log w)^3`$ uniformly in this range, by eventual monotonicity and finiteness in bounded degree at bounded measure. The native atom exponent $`I(H)=H+O(H^2)`$ as $`H\downarrow0`$ is increasing. Thus at **every** sufficiently large prime,

~~~math
 \frac{\log T_p}{\log p}\ge
       \left(\frac{9}{4\log2}-o(1)\right)
       \left(\frac{\log\log w}{\log w}\right)^3 .
~~~

The choice of how slowly $`w`$ grows is free. The lower bound still tends to zero for every admissible choice. [Louboutin's constant, reviewed by Dubickas](https://www.numdam.org/item/JTNB_1998__10_2_301_0.pdf#page=3)

## Primes on which all divisor sizes are separated

Fix a nontorsion algebraic unit $`\alpha`$. There exist an even integer $`A`$ and constants $`b,\rho,h>0`$, all depending only on $`\alpha`$, such that each sufficiently large dyad $`X<p\le2X`$ contains at least $`bX/(\log X)^2`$ primes with the following properties. Write $`p-1=AM`$. Then $`(A,M)=1`$, $`M`$ is squarefree, and every pair of distinct divisors $`d_1<d_2`$ of $`M`$ satisfies

~~~math
                              d_2/d_1>p^\rho .
~~~

At the same prime, a degree-one reduction $`y`$ of the original $`\alpha`$ has order $`R\mid M`$ with $`R>p^{1/2+h}`$. In particular every prime divisor of $`M`$ exceeds $`p^\rho`$, by taking $`d_1=1`$.

Use the fixed-integer construction and the lower-bound sieve for shifted primes with $`\alpha`$ as radicand. They give a fixed even $`A`$ and constants $`b_0,c>0`$ such that at least $`b_0X/(\log X)^2`$ primes in the dyad have $`p-1=AM`$, $`(A,M)=1`$, and $`M`$ squarefree with every prime factor exceeding $`X^c`$. Each has a degree-one reduction of $`\alpha`$ whose order divides $`M`$. The construction chooses a Frobenius element fixing a specified $`A`$-th root of $`\alpha`$, and prescribes the exact valuations of $`p-1`$ at the primes dividing $`A`$. Its positive sieve level depends on the fixed field. These statements there use only that $`\alpha`$ is a nontorsion unit. Decrease $`c`$ to be below $`1/10`$. Call an integer rough if all its prime factors exceed $`X^c`$. [Construction of the fixed small factor](../2026-12-13/testing-one-exact-squarefree-order-with-no-small-prime-factors.md#removing-the-fixed-small-prime-part-of-the-order) · [Lower sieve in the dyad](../2026-12-13/testing-one-exact-squarefree-order-with-no-small-prime-factors.md#sieving-the-shifted-primes)

Let $`0<\kappa<c/4`$. We bound the number of primes in this family with two divisors of $`M`$ of ratio at most $`X^\kappa`$. Cancel their gcd to obtain coprime divisors $`a<b\le aX^\kappa`$ and write $`M=abt`$. The case $`a=1`$ is impossible because $`b>1`$ is rough. In particular $`a,b>X^c`$. Two elementary upper sieve estimates will be used, with constants uniform in $`\kappa`$.

* If $`X^c/2\le U\le2X`$, there are $`O_c(U/\log X)`$ rough integers in $`[U,2U]`$. Consequently the sum of their reciprocals over $`[X^c,2X]`$ is $`O_c(1)`$. Over any intersection with $`[V,VX^\kappa]`$ it is $`O_c(\kappa+1/\log X)`$.
* Let $`m`$ be rough and $`H=X/(Am)\ge X^c/3`$. There are $`O_{A,c}(H/(\log X)^2)`$ rough $`w`$ with $`X<Amw+1\le2X`$ prime. Indeed, sieve the interval of length $`O(H)`$ for $`w`$ by the residue classes $`w=0`$ and $`Amw+1=0`$ modulo each prime up to $`X^{c/100}`$. These classes are distinct except at primes dividing $`A`$, where only zero is forbidden. As $`2\mid A`$, no local factor vanishes. The dimension-two Selberg upper sieve gives the asserted bound: at level $`D=X^{c/4}`$ the divisor remainders for a squarefree modulus $`d`$ are $`O(2^{\omega(d)})`$ by the Chinese remainder theorem, and the weighted error is $`O(D(\log D)^{O(1)})=o(H/(\log X)^2)`$. Here $`\omega(d)`$ counts distinct prime factors. The product of the local surviving proportions is $`O_{A,c}((\log X)^{-2})`$ by Mertens' theorem. The one-dimensional version with one forbidden class proves the first estimate by dyadic summation. [Upper-bound sieve and dimension estimates](https://pub.math.leidenuniv.nl/~evertsejh/Fundamental%20Lemma.pdf)

If $`t>1`$, then $`t>X^c`$. Given $`a,b`$ that occur in this case, $`X/(Aab)\ge X^c/3`$. Apply the second estimate with $`m=ab`$ to count $`t`$. Sum the resulting $`O_{A,c}(X/(ab(\log X)^2))`$ over rough $`a`$ and rough $`b\in[a,aX^\kappa]`$. The two reciprocal-sum estimates give

~~~math
        O_{A,c}\!\left(\left(\kappa+\frac1{\log X}\right)
                             \frac{X}{(\log X)^2}\right).
~~~

If $`t=1`$, the inequalities $`M=ab`$ and $`a<b\le aX^\kappa`$ place $`a`$ between $`((X-1)/(AX^\kappa))^{1/2}`$ and $`(2X/A)^{1/2}`$. This interval meets $`O(1+\kappa\log X)`$ dyadic intervals. Sum the second estimate with $`m=a`$ to count $`b`$, using the first estimate for the reciprocal sum over these $`a`$. This gives the same bound. Choose $`\kappa>0`$ small enough that the two bounds remove less than half the initial lower count for large $`X`$. On every retained prime all distinct divisors differ by a factor exceeding $`X^\kappa>p^{\kappa/2}`$.

Finally remove primes at which a degree-one reduction of $`\alpha`$ has order at most $`T=\lfloor\sqrt{2X}/\log X\rfloor`$. They divide the product of the nonzero absolute norms of $`\alpha^j-1`$ for $`1\le j\le T`$. Its logarithm is $`O_\alpha(T^2)`$, so at most $`O_\alpha(X/(\log X)^3)`$ such primes occur in the dyad. At every remaining prime $`R>T`$. The complementary divisors $`R,M/R`$ are distinct because $`M>1`$ is squarefree. Set $`\rho=\kappa/2`$. If $`R<M/R`$, the spacing gives $`R^2<Mp^{-\rho}`$, contradicting $`R>T`$ for large $`X`$. Hence $`R^2>Mp^\rho`$. As $`M=(p-1)/A`$ and $`A`$ is fixed, we obtain the asserted order bound with $`h=\rho/3`$.

## The largest subset count over the roots

Fix $`\delta>\eta`$. Choose a fixed nontorsion unit $`\alpha`$ whose limiting native rate $`b=\lim_t t^{-1}\log_2Y_t(\alpha)`$ is below $`\min(1/3,\delta)`$. The preceding primes supply $`y`$. Eventually the fixed $`A`$ is at most $`w`$ and the fixed divisor and order margins exceed $`1/w`$ in base $`p`$. Native equalities persist under reduction, so $`Y_{t_0}(y)\le Y_{t_0}(\alpha)<2^{t_0}`$ and $`Y_m(y)\le Y_m(\alpha)\le2^{m/3}`$ eventually.

For every tested $`z`$, split its $`n`$ powers by their exponents modulo $`Aj`$. Each part of the binary sum is a scalar multiple of a word evaluated at $`y=z^{Aj}`$, of length $`t_i`$ equal to the floor or ceiling of $`n/(Aj)`$. Therefore

~~~math
        Y_n(z)\le\prod_{i\lt Aj}Y_{t_i}(\alpha)
               \le 2^{(b+o(1))n}\lt p^\delta .
~~~

The error is uniform over the whole family because the shortest length tends to infinity and the lengths sum to $`n`$. This supplies the claimed witnesses even for the largest of all these counts. The prime proportion $`\gg_\delta 1/\log X`$ costs $`X^{o(1)}`$ in any fixed moment, proving both limits. Establishing a positive lower bound for the common exponent $`\eta`$ remains open.
