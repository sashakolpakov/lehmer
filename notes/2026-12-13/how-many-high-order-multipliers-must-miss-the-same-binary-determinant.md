# How many high-order multipliers must miss the same binary determinant?

For an odd prime $`p`$ let $`A_n(x)`$ consist of the ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Fix $`K>0`$ and put $`n=\lceil K\log_2p\rceil`$. Count the nonzero multipliers $`x`$ of order greater than $`\sqrt p`$ for which

```math
          1/2\notin A_n(x)A_n(x)-A_n(x)A_n(x).
```

Call this count $`E_K(p)`$. **Lehmer's conjecture is equivalent to the existence of fixed constants $`K,C>0`$ for which $`E_K(p)\le C\ln p`$ on a density-one set of primes.** A different sufficient condition uses prime averages. It suffices that for arbitrarily large dyads the prime average of $`\min(1,E_K(p)/\ln p)`$ tends to zero.

The converse estimate has two positive constants. If Lehmer fails, then for every fixed $`K`$ there are $`c_1,c_2>0`$ such that on **every sufficiently large dyad** $`X<p\le2X`$, at least a proportion $`c_1`$ of its primes satisfy

```math
                           E_K(p)\ge c_2\ln p .                            \tag{1}
```

All these exceptional multipliers at a given prime can be chosen as distinct roots of equations $`x^k=y`$ for one common high-order residue $`y`$. The constants may depend on the fixed source and on $`K`$. The same conclusions hold for the original subset-sum question: for a fixed width coefficient $`K`$ and threshold exponent $`\delta>0`$, count marks with $`|A_n(x)|<p^\delta`$. Failure of Lehmer gives (1) for each such pair. Conversely, an $`o(\ln p)`$ bound on those counts for some fixed $`K,\delta>0`$, or the same capped-average condition, implies Lehmer. Under Lehmer such a pair exists and all sufficiently large primes have zero misses.

## Why one small source produces many different multipliers

Suppose Lehmer fails. For prescribed $`K`$ and any fixed $`0<\epsilon<1/4`$, choose a nontorsion unit $`\alpha`$ with $`H=\ln M(\alpha)>0`$ sufficiently small that $`(K/\ln2)H<\epsilon`$. Let $`P`$ be its minimal polynomial and $`d`$ its degree. All subsequent constants may depend on this single fixed field. For a binary word of width $`v`$ the box of its field embeddings has coordinate radii $`(v+1)\max(1,|\sigma\alpha|)^v`$. Subdivision into cells of diameter less than one in each embedding and the integral norm give

```math
              \ln|A_v(\alpha)|\le vH+C_\alpha\ln(2+v).                 \tag{2}
```

Set $`Q=\ln X`$ and $`D=\lfloor cQ\rfloor`$ for a sufficiently small fixed $`c>0`$. For every $`1\le k\le D`$, every irreducible factor $`P_0`$ of $`P(T^k)`$, and a complex root $`\beta`$ of that factor, group the positions of a word according to their residue $`i`$ modulo $`k`$. Each group reads as $`\beta^i`$ times a word in $`\beta^k`$, a conjugate of $`\alpha`$. Their lengths add to $`n`$. No independence of the groups is required. Using (2) and concavity of the logarithm gives

```math
      \ln|A_n(\beta)|\le nH+C_\alpha k\ln(2+n/k)\le\epsilon Q .         \tag{3}
```

This holds simultaneously for all the $`O_K(1)`$ widths on the dyad. Indeed $`c\ln(2+O_K(1)/c)\to0`$ as $`c\downarrow0`$, and $`k\ln(2+n/k)`$ is increasing in $`k`$. The field degree of $`\beta`$ is at most $`kd`$, and $`M(\beta)\le M(\alpha)`$ because $`M(P(T^k))=M(P)`$. All roots are units.

Equation (3) bounds the number of distinct native determinants at each such $`\beta`$ by $`X^{4\epsilon}`$. For each native determinant $`u`$ the integral element $`2u-1`$ is nonzero, since division by two does not preserve integrality of one. Its norm has log absolute value at most

```math
            kd\ln(4n^2+1)+2(n-1)H=O_{\alpha,K}(Q\ln(2Q)).
```

This follows by bounding each word by $`n\max(1,|\sigma\beta|)^{n-1}`$ at each embedding. Any prime on the dyad at which this native value reduces to $`1/2`$ at any scalar root of $`P_0`$ divides that nonzero norm. This statement holds in the monogenic order, including primes dividing its index, by the resultant formula. Thus there are $`O_{\alpha,K}(\ln(2Q))`$ such primes per determinant. Taking the union over $`k`$, factors, widths and determinants costs at most $`O_{\alpha,K}(Q^2\ln(2Q)X^{4\epsilon})=o(X/\ln X)`$ primes. At every surviving prime, if $`P(x^k)=0`$ and $`k\le D`$, then $`1/2`$ is absent from the determinant set for $`x`$. In addition $`|A_n(x)|\le X^\epsilon`$ follows directly from (3), at every prime with this mark. For a requested threshold $`\delta`$ take $`\epsilon<\delta`$. Counting determinants is what allows the same prescribed residue to be excluded across this many different radicals.

## Counting eligible radical degrees at the same prime

On every sufficiently large dyad a fixed positive proportion $`b`$ of primes have at least one scalar reading $`y`$ of $`P`$ with order above $`\sqrt p`$. For example one may use primes splitting in the normal closure of $`\mathbb Q(\alpha)`$, and discard the zero-density set admitting a low-order reading of this fixed unit. The latter estimate uses divisibility of norms of $`\alpha^j-1`$ for orders below $`\sqrt X/(\ln X)^2`$ and the shifted-prime divisor bound near $`\sqrt X`$. [Fixed-source high-order estimate and prime quantifiers](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks)

For a fixed cutoff $`T`$ let $`L`$ be the product of the primes up to $`T`$ and let $`v_T=\varphi(L)/L`$. At least $`v_T D-O(L)`$ integers $`1\le k\le D`$ are coprime to $`L`$. Among these, removing all multiples of larger prime divisors of $`p-1`$ costs at most

```math
                  D\sum_{\substack{T<\ell\le D,\ \ell\mid p-1\\ \ell\ {\rm prime}}}
                              \frac1\ell .
```

The mean of this sum **without** its factor $`D`$, over the dyadic primes, is $`O(1/T)`$. Indeed for each prime $`\ell\le D=O(\ln X)`$ the Brun–Titchmarsh inequality gives $`O(X/((\ell-1)\ln X))`$ primes in the dyad with $`p\equiv1\pmod\ell`$. Divide by the dyadic prime count and sum $`1/(\ell(\ell-1))`$. Since $`v_T\gg1/\ln(2T)`$ by Mertens' product theorem, choose $`T`$ sufficiently large in terms of $`b`$ that on all but a proportion less than $`b/3`$ of the primes the sum is below $`v_T/3`$. For large $`X`$ this leaves at least $`v_T D/2`$ exponents coprime to $`p-1`$. Intersect with the high-order primes and remove the determinant exceptions above. A fixed positive proportion of the dyad survives. [Brun–Titchmarsh inequality](https://math.dartmouth.edu/~carlp/aks0328.pdf#page=30)

At such a prime take one eligible $`y`$. For each remaining $`k`$ the power map is an automorphism of $`\mathbb F_p^\times`$, so the unique solution of $`x^k=y`$ has the same order as $`y`$. If two exponents had the same solution, that order would divide their difference, which is smaller in magnitude than $`D<\sqrt p`$. Thus these are at least $`v_T D/2`$ **distinct** eligible multipliers, proving (1). The argument uses one prime field throughout the count.

## The natural width already has a logarithmic family of counterexamples

The proof of (1) for a given source needs only $`KH/\ln2<1/4`$. Indeed one can take any $`\epsilon`$ strictly between that ratio and $`1/4`$ in (3) by making $`c`$ small. Thus the obstruction is unconditional for Lehmer's degree-ten Salem number $`\tau=1.176280818\ldots`$ whenever $`K<\ln2/(4\ln\tau)=1.06731549\ldots`$. In particular at $`n=\lceil\log_2p\rceil+9`$ a positive proportion of every large dyad has at least $`c_2\ln p`$ **distinct multipliers of order above $`\sqrt p`$** missing $`1/2`$. The additive nine has no effect on (3). At the same width the elementary upper bound at each prime is $`O(\sqrt p\log p)`$. [Upper bound at this width](how-many-sites-a-difference-of-two-products-of-binary-words-needs.md#a-direct-bound-for-the-original-prime-problem)

The sieve also tests many prescribed targets on the same family. For any fixed $`0<\gamma<1/2`$, under failure of Lehmer take a source with $`KH/\ln2<\epsilon`$ where $`4\epsilon+2\gamma<1`$. Simultaneously exclude every reduced nonintegral fraction $`a/b`$ with $`2\le b`$ and $`|a|+b\le X^\gamma`$. The integral element $`bu-a`$ cannot vanish, since a rational algebraic integer lies in $`\mathbb Z`$. Its log norm is $`O_{\alpha,K,\gamma}(Q^2)`$, and there are $`O(X^{2\gamma})`$ fractions. The union of the exceptional prime divisors still costs $`o(X/\ln X)`$. Thus the same high-order multipliers miss every one of these fractions, reduced modulo the prime. Since $`2\gamma<1`$, different reduced fractions in this height range remain different modulo $`p`$ for large $`X`$. This uses the first-moment count of all native determinant values across the radicals.

## The finite criterion

If Lehmer holds, choose a fixed height cutoff $`h>0`$ smaller than the gap. The logarithmic-width theorem for a single product then leaves zero exceptional high-order multipliers at every sufficiently large prime. Its fixed-row determinant bound supplies the prescribed half for every such mark. The ordinary subset sums there also have positive-power size, since their twofold product covers the field. This gives the forward implications. [Uniform logarithmic-width estimate and its list of possible exceptions](how-many-sites-a-difference-of-two-products-of-binary-words-needs.md#a-logarithmic-window-leaving-only-a-subpower-number-of-possible-exceptions)

Conversely, (1) gives a fixed positive lower bound for the capped dyadic mean if Lehmer fails. Deleting a density-zero set of primes does not affect that conclusion because the summands lie in $`[0,1]`$. This proves both equivalences. Present bounds leave a gap between a bound of $`\exp(O(\ln p/\ln\ln p))`$ exceptions at a sufficiently large fixed logarithmic width and the logarithmic count that would settle the question.

The counting of roots of a common finite-field element already applies to additive words with a growing digit cap. A separate construction gives logarithmic families of high-order generators with small binary support and expansion after adjoining other generators. Here the lane count and the nonzero norm of $`2(ad-bc)-1`$ exclude one prescribed value from the determinant of four ordinary binary words at every radical in the family. This is the step specific to the determinant test. [Additive half-target test](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-miss-one-half.md) · [Families of small-support generators at one order](../2026-12-09/a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md)

## How frequent are large numbers of misses?

Let $`d_K(B)`$ be the lower limit over dyads of the fraction of primes with $`E_K(p)>B\ln p`$. We count many roots of the same field element by taking exponents divisible by subsets of a fixed list of primes. In the absence of a Mahler gap it gives, for every fixed $`K`$,

```math
 d_K(B)\ge\exp\!\left[-\left(\frac{2}{\ln2}+o_K(1)\right)
                            \ln B\,\ln\ln B\right]\qquad(B\to\infty).       \tag{4}
```

The same bound holds unconditionally at $`n=\lceil\log_2p\rceil+9`$ using Lehmer's number. For each $`B`$ the limit in the prime variable is taken first. The prime-counting argument is the one for intervals of binary support sizes. Its application here relies on the simultaneous absence of the prescribed determinant at all the radical degrees through $`D`$ established in (3) and the norm sieve. [Earlier multiplicity estimate and prime sieve](../../solved-conjectures/research/lehmer-mahler-measure/counting-multipliers-in-one-interval-of-binary-subset-sum-sizes.md#multiplying-the-number-of-field-elements-at-one-prime)

For detail, let $`M`$ be the product of the first $`j`$ primes and let $`L=\mathbb Q(\zeta_M,\alpha^{1/M})`$. A positive proportion at least $`1/(dM^2)`$ of asymptotic dyadic primes have a degree-one prime in $`L`$, by Chebotarev and $`[L:\mathbb Q]\le dM\varphi(M)`$. These primes have $`M\mid p-1`$ and a scalar reading $`y`$ of $`\alpha`$ that is an $`M`$th power. Discard the density-zero low-order and determinant exceptions. In the earlier coprimality argument take the prime cutoff $`T=M^4`$, for all sufficiently large fixed $`M`$. The proportion failing the reciprocal-sum condition is $`O(\ln T/T)<1/(4dM^2)`$. As $`X\to\infty`$ with $`M`$ fixed, at least a proportion $`1/(2dM^2)`$ remains. For every $`t\mid M`$ among $`1\le u\le D/t`$ at least $`\gg D/(t\ln(2M))`$ integers are coprime to $`p-1`$. The lower bound follows from the same periodic small-prime sieve and reciprocal tail, uniformly over the finitely many divisors once $`X`$ is large. For $`k=tu`$ we have $`\gcd(k,p-1)=t`$ and $`y`$ is a $`t`$th power. There are exactly $`t`$ roots of $`x^k=y`$, each of order at least the order of $`y`$. Different exponents $`k\le D`$ have disjoint root sets. Thus the number of eligible misses exceeds a constant times $`2^j Q/\ln(2M)`$ on this proportion of primes.

By the prime number theorem, $`\ln M=(1+o(1))j\ln j`$. Choose the least $`j`$ that makes this last count larger than $`B\ln p`$. Then $`j=(1/\ln2+o(1))\ln B`$. The probability bound $`1/(2dM^2)`$ proves (4). For any proposed fixed upper coefficient $`C`$, take $`B>C`$. Each sufficiently large dyad has a positive proportion of primes violating that upper bound. This proves the stated equivalence with $`E_K(p)=O(\ln p)`$ on a density-one set. The simultaneous exclusion of reduced fractions above also survives this fixed-$`B`$ selection.

For example, take any fixed $`\eta>0`$ and put $`Z_p=E_K(p)/\ln p`$. Lehmer's conjecture holds if and only if, for some fixed $`K`$, the prime averages on an unbounded sequence of dyads of

```math
                       \exp\big((\ln(2+Z_p))^{1+\eta}\big)
```

remain bounded. Under failure these averages have infinite lower limit. For every fixed $`B`$, their lower limit is at least the value of the displayed function at $`B`$ times $`d_K(B)`$, and this lower bound tends to infinity by (4). Under a gap a sufficiently large $`K`$ has $`Z_p=0`$ eventually. The available upper estimate $`E_K(p)\le\exp(O(\ln p/\ln\ln p))`$ at every prime falls short of this criterion.

## One half-target hit forces large ordinary support at that multiplier

Let $`n_0=\lceil\log_2 p\rceil`$, $`n=\lceil K\log_2 p\rceil`$ and $`s=\lceil K\rceil`$. On a density-one set of primes, simultaneously for **every nonzero multiplier** $`x`$, a single representation $`ad-bc=1/2`$ with $`a,b,c,d\in A_n(x)`$ implies

```math
        \ln|A_{n_0}(x)|\ \ge
              \ \frac{\ln p}{4s}-O_K\!\left(\frac{\ln p}{\ln\ln p}\right).
```

In particular a hit at the original binary width gives at least $`p^{1/4-o(1)}`$ distinct ordinary sums there. The comparison uses one observed target and requires no restriction on multiplicative order.

Here is a direct way to preserve the entire ordinary word partition for the required support sizes. On $`X<p\le2X`$ put $`Q=\ln X`$, $`T=(2X)^{1/4}`$ and $`l=\lceil\log_2(2T)\rceil`$. Treat the at most two possible widths $`n_0`$ separately. If the observed size $`Y=|A_{n_0}(x)|`$ is at most $`T`$, some two distinct binary prefixes of length $`l\le n_0`$ have equal value. Remove the starting power and normalize the leading sign of their difference. At least one irreducible factor $`P`$ vanishes at $`x`$ modulo $`p`$. The catalogue of these factors from all such ternary polynomials has size $`O(l3^l)=T^{\log_2 3}Q^{O(1)}`$. Each factor is monic of degree at most $`l`$, has unit constant and satisfies $`M(P)\le\sqrt l`$ by Jensen and Parseval.

For each candidate fix a complex root $`\beta`$ and one representative word per distinct native value at width $`n_0`$, stopping at $`\lfloor T\rfloor+1`$ representatives. A nonzero difference of two chosen values has log absolute norm at most $`d\ln(2n_0)+(n_0-1)\ln M(P)=O(Q\ln(2Q))`$, with $`d=\deg P`$. A merger at any scalar reading therefore costs one of at most $`O(\ln(2Q))`$ dyadic primes per pair. Across the initial catalogue and both widths the entire exclusion costs

```math
      X^{(2+\log_2 3)/4+o(1)}=o(X/\ln X).
```

Outside it the chosen representatives have distinct reductions. Consequently whenever $`Y\le T`$, the full native support of its factor has size $`R=Y`$: the stopping cap cannot have been reached, and all native values reduce onto the field support.

These factors in fact satisfy the **fixed cap** $`M(P)\le2`$. For a nontorsion unit factor with $`H=\ln M(P)>0`$, the finite binary peak estimate gives $`R\ge\exp(n_0 I(H))`$, where $`I(H)\ge(1-e^{-2H})/2`$. The latter follows from the first positive term of the entropy series in $`1-e^{-2H}`$. If $`H\ge\ln2`$, then $`I(H)\ge3/8`$, whereas $`\ln R/n_0\le(\ln2)/4+o(1)`$. Cyclotomic factors already have measure one. The number of all monic irreducible factors of degree at most $`n_0`$ under this fixed cap is at most $`\exp(O(Q/\ln(2Q)))`$. [Finite peak bound and entropy series](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Fixed-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Choose $`T_s=X^{1/(4s)}\exp(-LQ/\ln(2Q))`$ with a sufficiently large fixed $`L`$. For each remaining candidate with $`R\le T_s`$, a width-$`n`$ binary digit has at most $`R^s`$ native values by splitting it into at most $`s`$ consecutive blocks of width $`n_0`$ and padding with zeros. A four-word determinant then has at most $`R^{4s}`$ native values. For each such value $`z`$, the nonzero integral norm of $`2z-1`$ has logarithm $`O_K(Q\ln(2Q))`$, because $`n\le s n_0`$, $`d\le n_0`$ and $`M(P)\le2`$. There are only $`O_K(1)`$ possible widths on the dyad. The number of dyadic primes supporting any of these hits is therefore at most $`\exp(O_K(Q/\ln(2Q)))T_s^{4s}=o(X/\ln X)`$ for the chosen $`L`$. At every remaining prime a hit forces $`Y>T_s`$, proving the bound. The proof uses a sharper support count for a successful individual mark than one obtains by counting the exceptional marks alone.
