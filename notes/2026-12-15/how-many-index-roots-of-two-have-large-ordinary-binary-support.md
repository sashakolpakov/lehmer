# How many index roots of two have large ordinary binary support

For an odd prime $`p`$ write $`n=\lceil\log_2p\rceil`$, $`s=\mathop{\mathrm{ord}}_p(2)`$ and
$`Y_p(x)=\#\{\sum_{j<n}b_jx^j:b_j\in\{0,1\}\}`$, with positions starting at zero. Define the fibre

~~~math
 \mathcal F_i(p)=\{x\in\mathbb F_p^\times:x^i=2,\ \mathop{\mathrm{ord}}_p(x)=is\}.
~~~

On a set of primes of relative density one, the following bounds hold simultaneously at every nonempty fibre for every sufficiently large $`p`$. Put $`B=\log p`$.

* Every member has $`Y_p(x)\ge B^{-9}\max(\sqrt p,p/i^2)`$.
* A fraction $`1-O(1/B)`$ of the members of **each** fibre have
  $`Y_p(x)\ge B^{-9}\max(\sqrt{pi},p/i)\ge B^{-9}p^{2/3}`$.
  The two bounds inside this maximum cross at $`i=p^{1/3}`$.

Both conclusions concern the original word of length $`n`$. In particular they include composite extraction indices. Two different averages enter the second assertion. A pair of binary words is first tested against all roots of $`T^i-2`$. The other average counts prime–multiplier pairs without a common small-measure algebraic unit label. [Earlier uniform bound at genuine extraction indices](forced-power-relations-and-binary-growth-at-large-orders.md)

## A bound on exceptional prime–multiplier pairs

Fix $`0<\epsilon<1`$ and put $`X=2^h`$. For $`X<p<2X`$ the word length is always $`n=h+1`$. There is a common catalogue of $`\exp(O_\epsilon(\log X/\log\log X))`$ monic irreducible nontorsion unit polynomials of degree at most $`n`$ and Mahler measure at most a fixed $`H_\epsilon`$ with the following property. For any $`1\le M\le 2(2X)^{1-\epsilon}`$ the number of pairs $`(p,x)`$ in this dyad of order greater than $`n^2`$, with $`Y_p(x)\le M`$ and without a catalogue root at $`x`$, is

~~~math
                          O_\epsilon(n M^2\log(2n)).
~~~

The estimate counts pairs even when the right side exceeds the number of primes.

Here are the ingredients for the threshold uniformity. Let $`D`$ be the difference of two independent fair words conditioned to be nonzero as a polynomial. Put $`c_{p,x}=\Pr(D(x)=0)`$ and $`a_P=\Pr(P\mid D)`$. In the maximum below only irreducible unit factors marked at $`x`$ are considered since $`x\ne0`$; the empty maximum is zero. The averaged resultant inequality is

~~~math
 \sum_{p,x}c_{p,x}\left(c_{p,x}-\max_{P(x)=0}a_P\right)
                \le 3n\log(2n)/\log X .
~~~

If $`Y_p(x)\le M`$, the unconditioned collision probability is at least $`1/M`$ by Cauchy–Schwarz. Conditioning removes diagonal probability $`2^{-n}=o(1/M)`$ uniformly in the indicated range. Except at $`O(M^2\log(2n))`$ pairs, there is therefore a factor with $`a_P\ge1/(4M)`$. Summing $`a_P`$ over factors gives at most $`n`$, so the selected list has at most $`4nM`$ members. At order above $`n^2`$ the factors are nontorsion for large $`n`$: a cyclotomic factor of degree at most $`n`$ would have order $`O(n\log\log(3n))`$ and its reduction has order at most that. All marked factors are monic unit polynomials since the trimmed differences have extreme coefficients of absolute value one. [Two-word resultant inequality and preliminary inverse, equations (3) and (4)](../../research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#from-a-frequent-collision-to-the-cardinality-of-the-native-support)

For each selected $`P`$ with complex root $`\alpha`$, choose one representative word for each distinct sum at $`\alpha`$. If there are more than $`2M`$ such sums, two uniformly chosen representatives have probability greater than $`1/(2M)`$ of a new collision at any marked $`x`$ with $`Y_p(x)\le M`$. For distinct representatives the difference has nonzero norm of log absolute value at most $`n\log n+n\log M(P)`$, where $`M(P)\le\sqrt n`$ because $`P`$ divides a nonzero signed word difference. Each distinct common reduced root charges $`\log p`$ to this cost, by the determinant of multiplication on the power order reduced modulo $`p`$. Thus the sum of new collision probabilities is $`O(\log(2n))`$ over all marked pairs for each selected polynomial. Summing over the list discards at most $`O(nM^2\log(2n))`$ pairs and leaves native support at most $`2M`$.

Finally the native fair collision probability is at most $`2^{-n}\vartheta(M(P)^2\log 2)^n`$, where $`\vartheta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}`$. Since $`\vartheta(t)\to1`$, native support at most $`2M`$ forces $`M(P)\le H_\epsilon`$ with a fixed bound throughout the threshold range. All such polynomials are covered by the bounded-measure census. In particular thresholds up to $`X^{0.76}`$ admit one common bound and one catalogue. [Gaussian comparison and bounded-measure census](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group)

## A distribution bound for arbitrary sets of multipliers

For each fixed $`\epsilon`$, on a density-one set of primes and at **every** $`1\le M\le p^{1-\epsilon}`$, the number of unlabelled high-order roots with support at most $`M`$ is at most

~~~math
                         (\log p)^6 M^2/p .                            \tag{1}
~~~

Indeed, on each dyad take powers of two for the tested thresholds, rounding $`M`$ up. At each threshold Markov's inequality with the preceding pair count removes $`O(X\log(2n)/(\log X)^4)`$ primes if the allowed count is $`(\log X)^5 M^2/X`$. There are $`O(\log X)`$ thresholds. The sixth logarithmic power absorbs rounding and the dyadic endpoints. Summing the exceptional fractions over dyads gives relative density zero. Labelled roots contribute at most the catalogue size times $`n`$. Orders at most $`n^2`$ contribute at most $`O(n^4)`$. Consequently the count over **all** $`x\in\mathbb F_p^\times`$ is at most

~~~math
       \exp(O_\epsilon(\log p/\log\log p))+(\log p)^6 M^2/p .         \tag{2}
~~~


For example, fix $`0<a<1/2`$. Simultaneously for every family $`E\subset\mathbb F_p^\times`$ of size between $`p^a`$ and $`p^{1-a}`$, a fraction $`1-O(1/\log p)`$ has $`Y_p(x)\ge\sqrt{p|E|}/(\log p)^5`$. Take $`\epsilon=a/2`$ in (2). This allows the entire family to be chosen after seeing the prime and all support sizes.

## Applying the catalogue bound to index roots

Use $`\epsilon=1/5`$ in the preceding argument. On a density-one set the entire catalogue misses every genuine root of two. To recall the sieve, write $`A_X=X^{o(1)}`$ for a bound absorbing the catalogue size, degrees and measure costs. Each polynomial $`P`$ on the list has a nonzero resultant with $`T^i-2`$ since a power of an algebraic unit cannot equal two. Its log absolute value is at most $`(\deg P)\log3+i\log M(P)`$ by the root product. For $`i\le \sqrt{2X}\exp(-f_X)`$, summing these costs gives $`o(X)`$ when $`f_X=o(\log X)`$ tends to infinity sufficiently fast in terms of $`\log(2A_X)`$. The order bound for the fixed seed two, including Ford's deletion of the narrow interval around the square root, gives $`s>\sqrt{2X}\exp(f_X)`$ outside another $`o(X/\log X)`$ primes, which places every genuine index in the sieved interval since $`is\le p-1`$. In particular these roots have order greater than $`n^2`$. [Extraction-index sieve and the square-root interval](forced-power-relations-and-binary-growth-at-large-orders.md#the-extraction-index)

The preceding sieve leaves $`i\le\sqrt{2X}`$. At the threshold $`M=\sqrt p/B^4`$ the right side of (1) is less than one, giving the all-root square-root bound up to logarithms. For an individual nonempty fibre, its size is at least $`\varphi(i)\ge i/(1+\log_2 i)`$. Indeed it consists of the generators of the subgroup of order $`is`$ whose $`i`$th power equals two. If $`z`$ generates that subgroup and $`2=z^{ij}`$, then $`\gcd(j,s)=1`$. A lift exponent $`a\equiv j\pmod s`$ must avoid multiples of the primes dividing $`i`$ but not $`s`$, giving exactly $`i\prod_{\ell\mid i,\,\ell\nmid s}(1-1/\ell)`$ choices. The totient lower bound follows by sorting the distinct prime divisors and bounding the $`k`$th from below by $`k+1`$. At $`M=\sqrt{pi}/B^5`$ equation (1) allows at most $`i/B^4`$ exceptional points in the fibre. Both thresholds are below $`p^{4/5}`$ for all sufficiently large retained primes.

## Averaging the nonunit resultants directly

For each off-diagonal pair of binary words let $`D`$ be its trimmed signed monic difference. Its degree is less than $`n`$, its constant term is a unit and $`M(D)\le\sqrt n`$. It has no common complex root with $`T^k-2`$ for any $`k\ge1`$. If there are $`w`$ distinct common scalar roots at $`p`$, then $`p^w`$ divides their resultant: the cokernel of multiplication by $`T^k-2`$ on $`\mathbb F_p[T]/(D)`$ has dimension at least $`w`$. A constant $`D`$ gives no roots. The log absolute resultant is at most $`n\log3+(k/2)\log n`$. Hence for any dyadic index bin $`J\le k<2J`$, the number of triples $`(p,k,x)`$ on the prime dyad where this word pair collides at a root of $`T^k-2`$ is

~~~math
                         O(J+J^2\log(2n)/\log X).
~~~

Average this bound over the two fair words, assigning zero to diagonal pairs. At a given $`p`$ it now counts the sum of the off-diagonal collision probabilities. Outside $`o(X/\log X)`$ primes the sum in every bin $`J\le\sqrt{2X}`$ is at most $`J^2(\log X)^4/X`$. Indeed there are $`O(\log X)`$ bins and Markov removes $`O(X/(\log X)^4)`$ primes per bin.

For each individual member of $`\mathcal F_i(p)`$ the total collision probability is consequently at most $`2^{-n}+O(i^2B^4/p)`$. Its reciprocal gives the all-root $`p/i^2`$ bound up to logarithms. In the same fibre, at most $`O(i/B^3)`$ members can have off-diagonal collision probability above $`iB^7/p`$. The fibre size bound makes this an $`O(1/B)`$ fraction. Adding back $`2^{-n}`$ proves the stated $`p/i`$ bound up to logarithms. Taking the union of the two exceptional subsets within each fibre establishes the joint maximum. An unrestricted multiplier need not belong to any of these fibres.
