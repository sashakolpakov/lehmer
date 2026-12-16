# Reading the nearest conjugate to the unit circle from signed sums at the two ends

Let $`n=\lceil\log_2p\rceil`$, let $`x\in\mathbb F_p^\times`$ have order at least $`n`$, and let $`Y`$ count the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$. Put $`g=(\log Y)/n`$. All other logarithms are natural. The following test in the prime field gives exponential growth from a relation at a distance from the boundary proportional to its **degree**, allowing that degree to grow. It also separates the remaining problem into two ranges. We consider sufficiently large primes throughout.

Set $`A=\log n`$ and $`w=\lceil(\log A)^2\rceil`$. At a center $`i`$ in $`[0,n-1]`$ test for a congruence

~~~math
 a x^i=\sum_{0<|j|\le w} c_j x^{i+j},\qquad
 1\le a\le n,\qquad 0<\sum_j |c_j|\le a/A .                         \tag{1}
~~~

Only indices $`0\le i+j<n`$ are allowed, and all coefficients are integers. A successful test expresses one power by a signed sum of others of total coefficient magnitude at most $`1/A`$ after division by $`a`$. For each allowed pattern of offsets, all the centers where it fits form an interval containing $`[w,n-1-w]`$. The successful centers therefore form one interval if any test succeeds. Call the numbers of missed sites at its left and right ends $`L,R`$, and put $`Q=L+R`$. If every test fails put $`Q=n`$.

When some test succeeds, define $`D`$ in the prime field as the least degree of any nonzero integer polynomial of degree at most $`2w`$ and coefficient one-norm at most $`n^3`$ vanishing at $`x`$ modulo $`p`$. Trimming an observed relation supplies one. The calculation of $`D`$ and the interval uses only $`p,x`$.

**Uniform bound.** Outside $`X^{o(1)}`$ exceptional primes up to $`X`$, simultaneously for every eligible multiplier with sufficiently small $`g`$ and $`Q<n`$, there are absolute $`C,c>0`$ such that

~~~math
                    g+C e^{-c/g}\ \ge\ \frac{D\log A}{Q}.             \tag{2}
~~~

In particular, for every fixed $`K>0`$, if $`Q\le K D\log\log n`$ and a test succeeds, then $`Y\ge\exp(c_Kn)`$, with $`c_K\gg 1/(1+K)`$. The exceptional set works for all $`K`$. At each fixed nontorsion algebraic unit there is also an exact asymptotic description of the two ends, at every sufficiently large prime admitting that reduction.

## Transferring the local test uniformly

For sufficiently small $`g`$ the ordinary binary inverse bound supplies a monic irreducible polynomial $`P`$ of a nontorsion unit, with a root reducing to $`x`$, degree $`d\le n`$ and log Mahler measure $`H\le g+C e^{-c/g}`$. In particular $`H\le1`$ after reducing the absolute threshold on $`g`$. The number of possible integer polynomials of degree at most $`n`$ and measure at most $`e`$ is $`\exp(O(n/\log n))`$. [Inverse bound, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Bounded-measure census, equation (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

On a dyad $`(X,2X)`$ with $`X`$ a power of two, $`n`$ is fixed. Consider all nonzero integer polynomials $`F`$ of degree at most $`2w`$ and coefficient one-norm at most $`n^3`$. Their number is at most $`(2n^3+1)^{2w+1}=\exp(o(n))`$. For any catalogue $`P`$ not dividing $`F`$, the nonzero integer resultant satisfies

~~~math
               \log|\operatorname{Res}(P,F)|\le 3d\log n+2wH .
~~~

This follows by multiplying the elementary bounds on $`F`$ over the roots of the monic $`P`$. Delete the prime divisors of all these nonzero integers in the dyad. The count, even after summing the dyads up to $`X`$, is $`X^{o(1)}`$. At the remaining primes every observed $`F`$ at a slow multiplier vanishes at the native root $`\alpha`$ of $`P`$. Conversely, all the local relations at $`\alpha`$ reduce to relations at $`x`$.

If a test succeeds, its trimmed polynomial has degree at most $`2w`$ and one-norm at most $`2n`$. Its factor $`P`$ has $`d\le2w`$ and coefficient one-norm at most $`2^d e^H\le n^3`$ for large $`n`$. It qualifies in the definition of $`D`$. Every other candidate is divisible by $`P`$, so $`D=d`$.

Any unit-circle conjugate would give $`a\le\sum|c_j|\le a/A`$ in (1), which is impossible. Every contracting conjugate $`z`$ at the first successful site gives $`1\le |z|^{-L}/A`$: all offsets are at least $`-L`$. Similarly every expanding conjugate at the last successful site gives $`1\le |z|^R/A`$. There is at least one of each kind by the unit norm. In particular $`L,R>0`$. If their respective counts with multiplicity are $`d_-,d_+`$, then

~~~math
                 LH\ge d_-\log A,\qquad RH\ge d_+\log A .
~~~

The sums of the absolute log moduli on the contracting and expanding sides each equal $`H`$. Since $`d_-+d_+=D`$, this proves (2). For small $`g`$ its left side is at most $`2g`$, giving the asserted growth estimate. If the label is reciprocal, reversing any lifted relation gives another one at the same root. In that case the two missed lengths are exactly equal.

There is a weaker rate requiring no prime deletion. Along any sequence of eligible multipliers with at least one successful test,

~~~math
                  \liminf_{p\to\infty}g\,\frac{\log n}{\log\log n}
                              \ \ge\ \log 2 .
~~~

Indeed suppose $`g\le(\log2-\epsilon)(\log\log n)/\log n`$ on a subsequence. The same inverse estimate gives $`d/n\le(1+o(1))g/\log(1/g)`$ and $`H\le(1+o(1))g`$. Using monotonicity of $`u/\log(1/u)`$ and the assumed upper bound shows that $`d\log(2n)+2wH<\log p`$ eventually. Thus the first successful relation, of coefficient one-norm at most $`2n`$, must lift even at this prime. This gives $`d\le2w`$. Now $`3d\log n+2wH=o(n)`$, so all the tests lift at this prime and (2) follows as before. Its right side is at least $`\log A/(2w)`$ since $`Q\le2w`$, contradicting the assumed rate.

## The two end lengths at a fixed algebraic unit

Fix any nontorsion algebraic unit $`\alpha`$ with minimal polynomial $`P`$. For every sufficiently large reducing prime and every scalar reduction $`x`$, all the defining local tests agree at $`x`$ and at $`\alpha`$. Indeed for this fixed $`P`$ the bound $`3d\log n+2wH`$ is $`o(\log p)`$, so no nonzero resultant in the bound can be divisible by $`p`$. This statement requires no exceptional-prime deletion or bound on the measure of the fixed unit. The same observation applies to the definition of $`D`$ whenever a test succeeds.

If $`P`$ has a unit-circle root, $`Q=n`$. Otherwise define

~~~math
 \eta_-=\min_{|z|<1}(-\log |z|),\qquad
 \eta_+=\min_{|z|>1}\log |z|
~~~

over its roots. At every sufficiently large reducing prime,

~~~math
 D=d,\qquad L=\frac{\log A}{\eta_-}+O_P(1),\qquad
 R=\frac{\log A}{\eta_+}+O_P(1).                                    \tag{3}
~~~

The lower bounds were proved directly at the two ends. For the upper bounds identify the order $`\mathbb Z[\alpha]`$ with $`\mathbb Z^d`$ in its power basis, write $`T`$ for multiplication by $`\alpha`$ and $`v`$ for the vector of one. The matrix $`T`$ is integral unimodular and diagonalizable over $`\mathbb C`$. Split $`v=v_-+v_+`$ over $`\mathbb R`$ into its components in the contracting and expanding invariant subspaces. In the power basis, for all positive $`l,r`$,

~~~math
 \|T^l v_-\|_1\le C_P e^{-l\eta_-},\qquad
 \|T^{-r}v_+\|_1\le C_P e^{-r\eta_+}.
~~~

Choose $`l=\lceil\log(8C_P A)/\eta_-\rceil`$ and $`r=\lceil\log(8C_P A)/\eta_+\rceil`$, increasing $`C_P\ge1`$ if necessary. The identity $`v=T^{-l}u+T^r v'`$ holds with $`u=T^l v_-`$, $`v'=T^{-r}v_+`$. Round $`v'`$ coordinatewise to a vector $`v''`$ with denominator $`n`$, and take $`u'=T^l v-T^{l+r}v''`$. Both $`u',v''`$ have denominator dividing $`n`$. Their total one-norm is at most

~~~math
       (4A)^{-1}+\frac{d}{n}(1+\|T^{l+r}\|_1)\le A^{-1}
~~~

for sufficiently large $`n`$, since $`l+r=O_P(\log A)`$ makes the matrix norm at most a fixed power of $`A=\log n`$. In powers of $`\alpha`$ the exact identity uses the two offset blocks $`[-l,-l+d-1]`$ and $`[r,r+d-1]`$. For large $`n`$ they omit zero and lie within $`[-w,w]`$. Clearing the denominator gives (1) with $`a=n`$, at every center from $`l`$ through $`n-r-d`$ inclusive. This proves (3), including the assertion that these are the two ends of a single interval.

## Two ranges suffice for the finite cyclic conjecture

Fix any $`K>0`$ and any prescribed $`\omega(n)\to\infty`$. It suffices to prove one positive exponential rate on a density-one set of primes for the following two classes of eligible multipliers. Different positive rates in the two classes also suffice by taking their minimum.

* Every test fails, so $`Q=n`$.
* The two missed ends are equal and $`K D\log\log n<Q\le\omega(n)D\log\log n`$, with a nonempty interval of successful tests.

Indeed suppose there are nontorsion units of arbitrarily small positive $`H`$. Choose one with $`H`$ smaller than the proposed rates and than $`c_K`$. It can be chosen reciprocal by Smyth's lower bound for nonreciprocal units. Its binary support at every reduction is at most $`C_P n^{C_P}\exp(nH)`$ by counting integral points in a box over the embeddings. A positive density of primes split completely in its normal closure, and its reductions have order at least $`n`$ there for large $`p`$: the nonzero norms of $`\alpha^j-1`$ have size at most $`2^d\exp(nH)<p`$ for $`1\le j<n`$ if $`H<\log2`$. At these primes either all tests fail or (3) puts $`Q/(D\log\log n)`$ below the prescribed growing cutoff eventually, with equal ends. For ratios at most $`K`$, (2) already gives the positive rate. Each outcome contradicts the upper bound on the binary support on intersecting with the density-one prime sets. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Counting at a fixed unit, and the exceptional-prime formulation, Theorem 4 and Lemma 5](https://arxiv.org/pdf/1810.13363#page=3)

This proves sufficiency for the full positive gap. The first class includes all small fixed Salem sources. In the second class (2) loses its fixed margin when the normalized length grows. A uniform positive exponent across these two ranges remains open.

If the generator may be replaced inside its subgroup, a further theorem reduces the problem to one class with no short bounded-coefficient relations at all, while preserving a vanishing order minimum asymptotically. The two-end estimates here apply to the given generator. [Replacement at the same prime and exact order](a-generator-of-the-same-order-with-no-short-relation-and-nearly-the-same-binary-growth.md)
