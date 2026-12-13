# Exact central moments on an almost full set of binary positions

Let $`n`$ tend to infinity, and take $`k=k(n)\ge1`$ with $`k^2\ln(2n/k)=o(n)`$ and $`k\le n`$. There is a deterministic set $`M_{n,k}\subseteq\{0,\ldots,n-1\}`$ missing only $`O(k^2\ln(2n/k))`$ positions on which a uniform random sign sequence has probability $`e^{-o(n)}`$ of satisfying **all** the central equations
```math
       \sum_{j\in M_{n,k}}\epsilon_j\binom{j}{h}=0,
                            \qquad 0\le h\lt k.                     \tag{1}
```
The indices are the original positions. Fill the missing positions with zeros to view each solution as a polynomial $`W(T)=\sum_{j\in M_{n,k}}\epsilon_j T^j`$. Every such polynomial is divisible by $`(T-1)^k`$, and its coefficients are signs on the same prescribed set.

The mask is independent of the group, the prime, and the multiplier. For any $`x\in\mathbb F_p^\times`$ let $`E_n(x)`$ be the negative log of the maximum atom of the fair binary sum $`\sum_{j<n}b_jx^j`$. On $`M_{n,k}`$ use the uniform law on solutions of (1) and put $`b_j=(1+\epsilon_j)/2`$. Its endpoint min-entropy $`E_M^{\rm cen}(x)`$ satisfies
```math
        E_M^{\rm cen}(x)\ \ge\ E_n(x)-O\!\left(K\ln(2n/K)\right),
        \qquad K=1+\sum_{h=0}^{k-1}\ln\!\left(1+\binom n{h+1}\right).  \tag{2}
```
In particular the loss is $`o(n)`$. The bounded-order exact central constructions on the full interval use the arithmetic of spectral-null codes. Removing a vanishing fraction of positions allows $`k`$ to grow almost as fast as $`\sqrt n`$. [Full-interval central fibers and their length restrictions](../../solved-conjectures/research/lehmer-mahler-measure/how-much-binary-growth-survives-prescribing-integer-moments.md)

## Filling most positions with signed zero sums

Suppose a list $`v_0,\ldots,v_{n-1}`$ in an abelian group has at most $`D`$ binary subset sums. Write $`K=1+\ln D`$, and suppose $`K=o(n)`$. For a mask $`U`$ let $`P(U)`$ be the probability that independent fair signs on exactly those positions give sum zero. There exists a mask $`M`$ with
```math
        n-|M|\le C K,\qquad -\ln P(M)\le C K\ln(2n/K) .            \tag{3}
```
An absolute constant works for all groups, including ones with torsion.

Indeed take a residual set of $`m`$ positions and two independent fair binary words there. Their endpoints agree with probability at least $`1/D`$ by Cauchy–Schwarz, since their support is contained in the original one. The differing positions $`U`$ form a fair independent mask, and conditional on $`U`$ the differences on it are independent fair signs. Hence $`\mathbb E_U P(U)\ge1/D`$. The probability $`|U|<m/4`$ is at most $`e^{-m/8}`$ by Hoeffding's inequality. If $`m>16K`$, there exists a mask on at least $`m/4`$ positions with $`P(U)\ge1/(2D)`$. Choose one such mask, breaking ties lexicographically. Remove it from the residual list. After $`O(\ln(2n/K))`$ steps at most $`16 K`$ residual positions remain. The union of the removed masks has probability at least $`(2D)^{-O(\ln(2n/K))}`$ of a signed zero sum, since the disjoint blocks can each have a zero sum independently. This proves (3).

Apply the construction with $`v_j=(\binom{j}{h})_{0\le h<k}`$ in $`\mathbb Z^k`$. Its $`h`$th coordinate has at most $`1+\binom{n}{h+1}`$ possible values, by the binomial summation identity. Thus the $`K`$ in (2) is a valid budget and is $`O(k^2\ln(2n/k))`$ by $`\binom nj\le(\mathrm e n/j)^j`$. The same stopping rule and bounds apply using this upper budget. This proves (1).

For any other additive list on these same sites, fixing all the omitted bits costs at most $`(n-|M|)\ln2`$ in min-entropy: the peak of the full list is at least $`2^{-(n-|M|)}`$ times the peak of the retained list. Conditioning on its central event increases any atom by at most $`P(M)^{-1}`$. This proves (2), simultaneously for all lists. For an odd prime the signed and binary endpoints on the mask differ by an invertible affine map.

## Requiring the same retained positions in many successive periods

The mask may also be required to be a union of parts of **any prescribed partition** into $`q`$ parts, when $`K=o(q)`$. There is such a union omitting at most $`16K`$ parts with
```math
                      -\ln P(M)\le C K\ln(2q/K).                     \tag{3a}
```
In particular the holes may be entire residue classes modulo $`q`$. In that case the mask omits at most $`16K\lceil n/q\rceil`$ sites. One can take $`q=o(n)`$ and $`K=o(q)`$ simultaneously. Then a single pattern is repeated over a number of periods tending to infinity and only $`o(n)`$ sites are absent.

To see this, first put independent fair signs $`\sigma_j`$ at every site, and assign to each part $`J`$ the single group element $`w_J=\sum_{j\in J}\sigma_j v_j`$. The $`q`$ binary part-sums have at most $`D`$ values: orienting the negative coordinates by complementing their bits embeds all part-sums in a translate of the original binary support. For each fixed orientation, (3) supplies a collection $`I`$ of all but at most $`16K`$ parts with signed zero probability at least $`\exp[-C K\ln(2q/K)]`$, using independent fair signs per retained part. There are at most $`\exp[C' K\ln(2q/K)]`$ candidate collections. Sum their probabilities and then average over the initial orientations. For a fixed collection, multiplying the independent site signs by common independent part signs leaves the site signs independent and fair. Hence the averaged probability is exactly $`P(\bigcup_{J\in I}J)`$. At least one fixed collection attains (3a), after changing the constant.

For the moment observations alone, taking any such $`q`$ yields a periodic exact central test with $`o(n)`$ loss in (2) after allowing the larger number of omitted sites. For example, at $`k\le\sqrt n/(\ln n)^2`$, take $`q=\lfloor n/(\ln\ln n)^2\rfloor`$. The omitted sites and the log probability cost are together $`O(n(\ln\ln n)^2/(\ln n)^3)`$. Thus the same periodic pattern still retains $`(1-o(1))E_n(x)`$ at every multiplier of order at least $`\kappa n`$ at the natural width, by the all-prime bound below.

## A necessary condition at the slow multiplier itself

Write $`Y=|\{\sum_{j<n}b_jx^j:b_j\in\{0,1\}\}|`$ and $`K'=K+\ln Y`$. If $`K'=o(n)`$, there is a **single** mask $`M_x`$ missing at most $`16K'`$ sites such that the number of flat sign polynomials on exactly this support satisfying
```math
                 (T-1)^k\mid W\ \text{ in }\mathbb Z[T],
                 \qquad W(x)=0\ \text{ in }\mathbb F_p               \tag{4}
```
is at least $`2^{|M_x|}\exp[-C K'\ln(2n/K')]`$. Apply (3) to the direct product of the integer-moment list and the prime endpoint. The hypothesis and all bounds also work for any simultaneous collection of prime readings if $`\ln Y`$ is replaced by the log of their joint support size.

Conversely, at odd primes suppose a mask with $`o(n)`$ omissions has a fraction $`e^{-o(n)}`$ of signings satisfying (4). The full fair signed list hits one endpoint with probability at least $`2^{-(n-|M_x|)}e^{-o(n)}`$, by fixing the omitted bits and requiring a signing counted in (4). Thus $`E_n(x)=o(n)`$, and the shattering argument below gives $`\ln Y=o(n)`$. Consequently a uniform upper bound $`e^{-c n}`$ on the fraction of such signings, on all sufficiently dense masks at every eligible multiplier, would rule out subexponential support. The small-support hypothesis itself produces the nearly full common mask and its many simultaneous zero signings.

On these masks there are also site sets of size $`(1/2-o(1))n`$ on which **every** assignment extends to a signing in (4). In fact the signing family has size $`2^{(1-o(1))|M_x|}`$, so Sauer's inequality forces a shattered set of that size by the binomial tail bound. Each completion satisfies the same prime relation and the same integer moment conditions.

## The finite group counting problem on this one mask

At the usual width $`n=\lceil\log_2 p\rceil`$, a uniform positive exponent for the unrestricted binary support is equivalent to one for the counts
```math
 \left|\{W(x):\mathop{\rm supp} W=M_{n,k},
           W_j\in\{-1,1\}\ (j\in M_{n,k}),\ (T-1)^k\mid W\}\right|
```
on the same primes and multipliers. Indeed the constrained support is bounded above by the unrestricted one after an affine change. Conversely, let $`b`$ be the maximum number of positions on which all binary subset sums are distinct. Conditioning on the other positions gives $`E_n(x)\ge b\ln2`$. The family containing the lexicographically least representative of each endpoint shatters only such sets: a later of two equal patterns on a shattered set could be replaced with the earlier pattern, preserving the outside bits and the endpoint. Thus Sauer's inequality bounds the full support by $`\sum_{j\le b}\binom nj`$. A full support exponent bounded below away from zero gives $`b/n`$ bounded below away from zero. The $`o(n)`$ error in (2) then preserves a positive exponent on the prescribed mask. These implications hold along arbitrary sequences and so preserve the density-one quantifier as well. [Shattering bound for the ordinary power list](../../solved-conjectures/research/lehmer-mahler-measure/one-positive-abel-trace-at-three-quarters-detects-slow-binary-subset-sums.md#an-upper-bound-from-dissociated-positions)

There is a uniform unconditional comparison even on the subexponential scale. For $`\mathop{\rm ord}_p(x)\ge\kappa n`$ at the natural width and any fixed $`\kappa>0`$, the all-prime bound gives $`E_n(x)\gg_\kappa n(\ln\ln n/\ln n)^3`$. For $`k\le\sqrt n/(\ln n)^2`$ we have $`K=O(n/(\ln n)^3)`$ and the error in (2) is $`O(n\ln\ln n/(\ln n)^3)`$. The central min-entropy is therefore at least $`(1-o(1))E_n(x)`$ simultaneously at every sufficiently large prime and eligible multiplier. The remaining step is still a positive exponential lower bound uniform in those multipliers. [Ordinary all-prime estimate](../../solved-conjectures/research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md)

For comparison, after shifting away initial zero coefficients, a nonzero polynomial of degree below $`n`$ with coefficients in $`\{-1,0,1\}`$ has vanishing order at one at most $`C\sqrt n`$. Thus the power $`1/2`$ of $`n`$ in the admissible number of exact central moments is optimal up to subpower factors, even with arbitrary choices of the retained positions. [Borwein, Erdélyi and Kós, multiplicity of a zero at one](https://www.impan.pl/pl/wydawnictwa/czasopisma-i-serie-wydawnicze/acta-arithmetica/all/159/4/82821/the-multiplicity-of-the-zero-at-1-of-polynomials-with-constrained-coefficients)
