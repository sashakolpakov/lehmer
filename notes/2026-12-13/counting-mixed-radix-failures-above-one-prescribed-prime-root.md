# Counting mixed radix failures above one prescribed prime root

Fix an integer $`r\ge2`$. In the dyad $`2^{m-1}<p<2^m`$ put $`B=2^m`$ and take a single prime $`q=q_m`$ with $`q\to\infty`$ and $`q=o(m)`$, for example the first prime above $`\sqrt m`$. Fix arbitrary positive integer cutoffs $`w=w_m\le m`$ and $`A=A_m`$ both tending to infinity. The statistic below costs at most $`(w-1)A`$ at **every** prime. For any prescribed envelope tending to infinity, the cutoffs can be taken sufficiently slow to stay below that envelope.

For $`z\in\mathbb F_p^\times`$ use the partition of $`\{0,1\}^w`$ by equality of the sums $`\sum_{i<w}b_i z^i`$. Only consider partitions with a nonsingleton part. Let $`C`$ be a class of all marks giving the same such partition. Its size is at most $`w-1`$ since each mark is a root of the same nonzero signed difference polynomial. At width $`m`$ write $`g_m(x)`$ for the gcd of all within-support spacings of the minimal signed returns at $`x`$. Here minimality forbids any nonempty proper subcollection of the signed terms from having sum zero. A return exists since $`2^m>p`$, and at a nonzero mark it has at least two sites.

If $`q\nmid p-1`$, let $`T_r(p,C)`$ count the distinct $`x`$ solving $`x^q=z^a`$ for some $`z\in C`$ and $`1\le a\le A`$, subject to three tests:

- Its order exceeds $`2m^2`$.
- Its measured period is $`g_m(x)=q`$.
- On the ordinary binary endpoint set $`S_m(x)`$, the map $`(v_0,\ldots,v_{r-1})\mapsto\sum_{i=0}^{r-1} B^i v_i`$ is injective.

Put $`T_r(p)=\max_C T_r(p,C)`$, with zero for an empty maximum or when $`q\mid p-1`$. Let $`\mathbb E_m`$ denote the uniform dyadic prime mean. For every nontorsion algebraic unit $`\alpha`$ one has
```math
     \liminf_{m\to\infty}\mathbb E_m T_r(p)
     \ \ge\ \#\{a\ge1:r a\log M(\alpha)<\log 2\}.                 \tag{1}
```
In particular, a finite upper bound $`K`$ on the liminf at one fixed arity forces $`M(\alpha)\ge2^{1/[r(\lfloor K\rfloor+1)]}`$ for every such unit. Failure of Lehmer forces the means to tend to infinity at *every* fixed arity, however slowly the two cutoffs grow. Conversely a Mahler gap gives zero mean eventually at a sufficiently large fixed arity by the logarithmic-width all-prime growth theorem. Thus boundedness at one arity is an equivalent form of the conjecture. The deterministic $`(w-1)A`$ bound follows because the prescribed root is unique. This selects a much smaller collection than counting all failures; the finite uniform bound for the selected statistic remains open. [Mixed radix and the full-width growth implication](mixed-collisions-at-the-next-power-of-two.md#counting-the-primes-at-one-fixed-algebraic-unit)

## The prescribed root retains the full period

Work first with a fixed unit $`\beta`$ primitive modulo torsion in $`K=\mathbb Q(\beta)`$, with $`\mathbb Q(\beta^b)=K`$ for every positive integer $`b`$. Write $`H=\log M(\beta)`$ and let $`a`$ run over the fixed finite list $`raH<\log 2`$. For large $`m`$ the prime $`q`$ exceeds every such $`a`$. If $`u^q=\beta^a`$, taking norms to $`K`$ and comparing primitive exponents in its unit lattice gives $`q\mid[K(u):K]`$. The degree is at most $`q`$, so it equals $`q`$. Consequently the first $`m`$ powers of $`u`$ split into $`q`$ independent coordinate classes over $`K`$. On each class the compressed powers have multiplier $`\gamma=\beta^a`$. Its logarithmic measure is $`H_a=aH`$.

The native gcd of all within-support spacings of minimal returns at $`\gamma`$ is one. Indeed $`h(\gamma)=\lim_n n^{-1}\log|S_n(\gamma)|\le H_a<\log2`$ by the usual embedding box, so returns exist. If their gcd were $`b>1`$, splitting into residue classes would give $`h(\gamma)=h(\gamma^b)`$. The finite binary atom bound yields $`h(\gamma^b)\ge I(b H_a)\ge I(2H_a)>H_a`$. To see the strict inequality on the entire range needed here, $`I(t)=\sum_{j\ge1}(1-e^{-2t})^j/(2j(2j-1))`$, so $`I(2s)\ge(1-e^{-4s})/2>s`$ for $`0<s\le(\log2)/2`$, by strict concavity and the endpoint value $`3/8>(\log2)/2`$. This contradiction shows there is a finite set of native primitive returns whose spacings already have gcd one. Every lane has length tending to infinity. Native minimal returns at $`u`$ lie within a lane; placing these finitely many returns inside one lane witnesses period exactly $`q`$. [Finite atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Period from the primitive return supports](../2026-12-12/the-period-of-primitive-binary-switches-at-a-reciprocal-unit.md#a-finite-width-inverse-using-ordinary-word-equalities-alone)

For completeness, the signed coordinate values $`F(u)`$ from polynomials of degree below $`m`$ number at most $`\exp(mH_a+O_\gamma(q\log(2+m/q)))`$. Each of the $`q`$ lanes has $`O_\gamma((s+1)^{[K:\mathbb Q]}e^{sH_a})`$ signed sums at length $`s`$, by enclosing fixed integral-lattice cells in the conjugate-coordinate box. Multiply across lanes. Since $`q=o(m)`$ the error is $`o(m)`$. Every conjugate of $`u`$ has modulus less than two, since $`M(u)=e^{H_a}<2`$. Each signed digit has magnitude less than $`B`$ in every embedding. For any tuple of signed digits with a nonzero member, its radix sum $`W=\sum_i B^i F_i(u)`$ is nonzero. Otherwise the first nonzero digit would be divisible by $`B`$ but have norm strictly between zero and $`B^{[\mathbb Q(u):\mathbb Q]}`$ in absolute value.

Each nonzero $`W`$ has absolute log norm $`O_{\beta,a,r}(qm)`$ since its embedding absolute values are at most $`rB^r`$. A spurious ordinary relation or any modular mixed collision at any scalar reduction of $`u`$ requires some such norm to be divisible by $`p`$. The number of prime divisors in this dyad, summed over all tuples and the fixed list of $`a`$, is at most $`\exp(rm\max_a H_a+o(m))`$. The strict inequality $`r\max_a H_a<\log2`$ therefore discards a vanishing proportion of primes. On the others the full ordinary equality partition, hence its measured period, agrees with the native one for every candidate radical simultaneously. Its radix map is injective there.

## Obtaining coefficient one for every numerator

Let $`R_\beta(p)`$ count scalar roots of the minimal polynomial of $`\beta`$. It is bounded by its degree and has dyadic prime mean tending to one by the fixed-field prime ideal theorem (equivalently, Chebotarev and the orbit-counting lemma). At all sufficiently large primes every scalar root gives exactly the native ordinary equality partition at width $`w`$. Indeed any nonzero signed difference has norm at most $`w^{[K:\mathbb Q]}e^{wH}<2^{m-1}`$ eventually, since $`H<\log2`$ and $`w\le m`$. A fixed native return appears once $`w`$ is large, so all these roots are in the same eligible class $`C`$.

Brun–Titchmarsh bounds the fraction of dyadic primes with $`q\mid p-1`$ by $`O(1/q)`$ since $`q=o(m)`$. Outside a further vanishing proportion, for every scalar root $`z`$ and each of the fixed exponents, $`z^a`$ has order greater than $`2m^2`$. For example exclude divisors of the norms of $`\beta^j-1`$ for $`j\le 2m^2\max a`$; their product has log magnitude $`O_\beta(m^4)`$ for this fixed list. There is now one $`q`$th root of each $`z^a`$ in the prime field, and it has the same order. Every such $`x`$ is a scalar root of the minimal polynomial $`P_{\beta^a}(T^q)`$ covered by the preceding sieve. For fixed $`a`$ the powers of distinct conjugates of $`\beta`$ stay distinct modulo sufficiently large primes because powers generate $`K`$. For distinct numerators the powered conjugate sets are disjoint by their different absolute logarithmic heights. Their reductions thus stay disjoint outside finitely many primes. All the resulting $`x`$ are distinct and belong to the count of the same $`C`$. The lower bound is $`R_\beta(p)`$ times the number of numerators. Taking means gives coefficient one for each numerator, independently of the splitting density or degree.

Finally, from any nontorsion unit $`\alpha`$ one may choose such a primitive power-stable $`\beta`$ on its rational multiplicative line modulo torsion with $`0<\log M(\beta)\le\log M(\alpha)`$. Explicitly pass to the field of a power identifying all torsion-related conjugates, then take the primitive generator of the unit line in that field. The relative norm of $`\alpha`$ has the original absolute height multiplied by its relative degree and is an integral multiple of the primitive class there. Its logarithmic Mahler measure computed with the stable field degree is the original one. Every positive power of the primitive generator generates the stable field since a further power of it equals a power of the original stable element. This proves (1), with the empty-list case immediate. [Primitive stable generator and measure identity](../../solved-conjectures/research/lehmer-mahler-measure/real-signs-and-mahler-measures-in-a-division-hull.md)

## Harmonic weights identify the contribution of one whole family

Keep the fixed primitive stable $`\beta`$, one fixed $`a`$ with $`raH<\log2`$, and write $`P_a`$ for the minimal polynomial of $`\beta^a`$. At a denominator $`j\le m`$ and a scalar root $`x`$ of $`P_a(T^j)`$, give weight $`1/j`$ if $`(a,j)=1`$, the order exceeds $`2m^2`$, the measured period is $`j`$, and the radix map is injective. Write $`U_a(p)`$ for the sum. Then
```math
                  \mathbb E_m U_a(p)
                  =\left(\frac{\varphi(a)}a+o(1)\right)\log m.        \tag{2}
```
One can instead use only prime denominators $`j`$ coprime to $`p-1`$. For the resulting sum $`U_a'(p)`$ one has the elementary formula
```math
                  \mathbb E_m U_a'(p)=(1+o(1))\log\log m.             \tag{3}
```
In both formulas the source and numerator are fixed before taking the width limit. A different denominator counts a different mark because the measured period identifies it. Distinct fixed numerators give disjoint marks at all large primes for any common denominator, by the height argument above. Thus in (3) each numerator below the strict threshold contributes another full unit to the coefficient. No uniformity in the degree is required to add any fixed finite list.

For all $`(j,a)=1`$, the same relative norm proof gives the full relative degree $`j`$. There is $`\eta>0`$, depending on the fixed source and numerator, such that the order, period and injectivity tests hold at every scalar root outside an exponentially small proportion of dyadic primes, simultaneously for all $`j\le\eta m`$ coprime to $`a`$. Indeed choose $`\eta`$ sufficiently small to fit the finite native gcd witnesses on every lane and to absorb $`O_{\beta,a,r}(j\log(2+m/j))`$ in the strict margin $`m(\log2-raH)`$. Counting nonzero tuple norms over the $`O(m)`$ polynomials costs only a further polynomial factor. The high-order exclusion still costs polynomially many primes. The total weight per prime is always at most $`m\deg P_a`$, so these exclusions cost $`o(1)`$ in either mean.

For (3), at each prime denominator coprime to $`p-1`$ the arithmetic root count is exactly $`R_\beta(p)`$ for all sufficiently large $`p`$. Ignore the finitely many divisors of $`a`$. The cost in prime mean of excluding the denominators dividing $`p-1`$ is bounded by $`O_\beta(\sum_{j\ \mathrm{prime}}1/j^2)`$ by Brun–Titchmarsh. Mertens' theorem for the prime reciprocal sum on $`j\le\eta m`$ and on $`j\le m`$ yields the same leading term at both ends, proving (3) by squeezing.

For (2), write $`N_j(p)`$ for the number of scalar roots of $`P_a(T^j)`$. The fixed-source mean over radical degrees gives
```math
      \frac{1}{k}\sum_{j\le k,\ (j,a)=1}\mathbb E_m N_j(p)
                          \longrightarrow \varphi(a)/a
      \quad (k=k(m)\to\infty,\ k\le m).
```
Here are details on the two changes to the fixed-source result. Its finite prime-power truncation yields bounded periodic functions of $`j`$ outside exceptional prime events of arbitrarily small probability. Its reciprocal-tail error for averaging through $`k`$ is bounded by the same reciprocal tail through $`m`$, since at most $`k/\ell`$ indices up to $`k`$ are divisible by $`\ell`$. Its uniform moment bound for the normalized total mass remains valid with cutoff $`k`$. The bound by the truncated divisor count of the index through $`m`$ is independent of $`k`$. Consequently the finite periodic averages converge for any $`k\to\infty`$ in the indicated range, with uniform integrability. Insert the fixed periodic coprimality indicator for $`a`$. On the Haar side each retained radical polynomial is irreducible by the relative norm, giving mean root count one at every retained degree. The same integrable majorant applies. The limiting mean is therefore the density $`\varphi(a)/a`$. Partial summation gives $`(\varphi(a)/a+o(1))\log m`$ for the harmonic sum truncated at either $`m`$ or $`\eta m`$. The measured count is squeezed between these two arithmetic counts up to the vanishing contribution from exceptional primes. [Fixed-source mean and the two cutoff estimates](../2026-12-09/the-mean-number-of-full-width-multipliers-from-one-algebraic-unit.md#the-distribution-over-radical-degrees)

For the unrestricted sum over all high-order injective marks, weighted by $`1/g_m(x)`$, (2) therefore gives a liminf after division by $`\log m`$ of at least $`\sum_{1\le a<\log2/(rH)}\varphi(a)/a`$. Restricting to prime measured periods coprime to $`p-1`$, (3) gives a liminf after division by $`\log\log m`$ of at least the number of these numerators. Either normalized mean diverges at every fixed arity if Lehmer fails.

## A bound independent of how many numerators are tested

Take $`\sqrt m<q\le2\sqrt m`$, $`A=\lfloor m^{1/3}\rfloor`$, and $`w=m^{o(1)}`$ tending to infinity. Uniformly at every sufficiently large prime, the following stronger estimate holds:
```math
    T_r(p)\ \ll_r\ w\log(3w)
           \left(\frac{\log(3w)}{\log\log(3w)}\right)^3.            \tag{4}
```
The same estimate holds for other parameters whenever $`q\to\infty`$, $`q=o(m)`$, $`w\log m=o(m)`$ and $`A\log(2w)=o(q)`$. Thus one may test a power of the full width in the numerator while the upper bound depends only on the short reference width.

Fix one eligible class and take a single signed difference shared by all its roots, normalized to be monic with nonzero constant term by removing its initial monomial and choosing its sign. Call this polynomial $`F`$. It has degree less than $`w`$ and $`M(F)\le\|F\|_2\le\sqrt w`$. For each $`z`$ in the class some irreducible factor $`P`$ of $`F`$ vanishes there modulo $`p`$. Fix a complex root $`\beta`$ of $`P`$ with the reduction $`\beta\mapsto z`$, and write $`d=\deg P`$. All these roots are algebraic units. A root of unity of degree below $`w`$ has order at most $`2w^2`$ by $`\varphi(t)\ge\sqrt{t/2}`$. Its reductions and their powers cannot pass the order test once $`w\le m`$ and $`q\nmid p-1`$.

Let $`x`$ pass the three tests at a numerator $`a`$. Write $`s=\lfloor m/q\rfloor`$. Restrict the ordinary binary words to their first $`sq`$ positions. Since every minimal return at $`x`$ lies in a single residue class modulo $`q`$, the number of endpoints on those positions is exactly $`|S_s(z^a)|^q`$. Indeed two tuples of lane endpoints can represent the same sum only if their signed difference decomposes into same-lane zero sums. The injective radix reading gives $`|S_m(x)|^r\le p`$, whence $`\log|S_s(z^a)|/s\le(\log2)/r+o(1)`$, uniformly.

Every ordinary comparison at $`z^a`$ on $`s`$ sites lifts to the corresponding equality at $`\beta^a`$. For nonzero native $`G(\beta^a)`$ the log norm, computed over $`\mathbb Q(\beta)`$, is at most
```math
           d\log s+(s-1)a\log M(\beta)
                 \le w\log m+\tfrac12(m/q)A\log w=o(m).
```
Consequently a nonzero norm is too small in absolute value to be divisible by $`p`$. The finite atom bound gives $`I(\log M(\beta^a))\le(\log2)/r+o(1)`$, so $`\log M(\beta^a)\le C_r`$ for some fixed $`C_r`$, since $`I`$ increases to $`\log2`$. Write $`d_a=[\mathbb Q(\beta^a):\mathbb Q]`$. The absolute logarithmic height identity and Dobrowolski's lower bound, with a constant adjustment for bounded degrees, imply
```math
  a d_a=\frac{d\log M(\beta^a)}{\log M(\beta)}
     \ll_r d D(w),\qquad
  D(w)=\left(\frac{\log(3w)}{\log\log(3w)}\right)^3 .
```
At numerator $`a`$ the powered conjugates of this fixed factor contribute at most $`d_a`$ distinct modular values $`z^a`$ and hence at most $`d_a`$ distinct $`x`$. Terms with $`a\gg_r dD(w)`$ cannot occur even once. Summing $`O_r(dD(w)/a)`$ through this upper limit costs $`O_r(dD(w)\log(3w))`$. Finally sum over the irreducible factors of the one shared polynomial, whose total degree is less than $`w`$. This proves (4). The remaining gap for this statistic is the dependence on the degree of the shared signed return. [Dobrowolski and short-width lifting for power-list returns](../2026-12-12/the-period-of-primitive-binary-switches-at-a-reciprocal-unit.md#a-finite-width-inverse-using-ordinary-word-equalities-alone)

## Exact counts for the powers of a fixed Salem number

For a fixed Salem number $`\lambda`$, replace the reference class by the complete set of scalar roots of its fixed minimal polynomial. Retain the order, period and radix tests, and the choice $`\sqrt m<q\le2\sqrt m`$, $`A=\lfloor m^{1/3}\rfloor`$. If $`R_\lambda(p)`$ is the number of those roots, then outside a vanishing proportion of dyadic primes the count equals
```math
         R_\lambda(p)\,\#\{a\ge1:r a\log\lambda<\log2\}.             \tag{5}
```
Its dyadic mean tends to the number on the right after omitting $`R_\lambda(p)`$. Thus for Lehmer's degree-ten number the exact means are two at arity two, one at arities three and four, and zero at all larger arities.

Every power of $`\lambda`$ generates its field since $`\lambda`$ is its only conjugate of modulus $`\lambda`$. If $`a`$ is on the strict list, the relative degree of a $`q`$th root of $`\lambda^a`$ is $`q`$ for large $`m`$. In the relative norm argument it suffices that the moving prime $`q`$ ultimately avoids the fixed content of $`\lambda`$ in the unit lattice and the fixed exponents $`a`$. All previous conclusions on this list apply. Conversely every admitted $`x`$ forces $`|S_s(\lambda^a)|^q\le p`$ by the lift in (4), uniformly for all tested numerators, even at the exceptional primes of the lower bound. At real $`1<v<2`$ the binary sums on $`s`$ sites have gaps at most one, by adding successive translates by $`v^i`$ to the earlier sums. The range then gives $`|S_s(v)|\ge 1+(v^s-1)/(v-1)\ge v^s`$. At $`v\ge2`$ all $`2^s`$ endpoints are distinct. It follows that $`r\min(\log2,a\log\lambda)\le\log2+o(1)`$ is necessary. Equality at the cutoff would give $`\lambda^{ra}=2`$, impossible for an algebraic unit. There is a fixed positive gap to the first excluded integer numerator, and hence every such numerator is excluded at all sufficiently large primes. This also uniformly bounds the count at each prime, justifying the mean in (5). [Lehmer's Salem unit and its real root interval](../2026-12-09/the-mean-number-of-full-width-multipliers-from-one-algebraic-unit.md#a-numerical-lower-bound-at-the-085-threshold)

## The fraction of tuples with a unique reading at larger radical degrees

For the same fixed primitive stable $`\beta`$ with $`H<\log2`$, put $`Y_s=|S_s(\beta)|`$. Use all integer denominators $`j\le m`$ with numerator one. For a prime-field root $`x`$ of $`P_\beta(T^j)`$, let $`f(p,x)`$ be the fraction of tuples in $`S_m(x)^r`$ whose radix reading has exactly one preimage. For $`0<t\le1`$, put $`u=\lfloor1/t\rfloor`$ and
```math
   L(t)=((u+1)t-1)\log Y_u+(1-ut)\log Y_{u+1}.
```
For each fixed positive margin, uniformly at all these roots on all but a vanishing proportion of dyadic primes, $`f(p,x)=1-o(1)`$ for $`rL(j/m)\le\log2-\epsilon`$, and $`f(p,x)=o(1)`$ for $`rL(j/m)\ge\log2+\epsilon`$. Consequently for any fixed $`0<b<1`$ the dyadic prime mean of the number of such high-order roots with $`f(p,x)>b`$, divided by $`m`$, tends to
```math
                      |\{0\lt t\le1:rL(t)<\log2\}| .                      \tag{6}
```
Here endpoints of measure zero may be ignored, and high order means order greater than $`2m^2`$. Approaching one in this statement allows a small fraction of collisions. The exact injectivity required in (1)–(5) uses the stronger norm count.

For each $`j`$ the full-degree native root has support $`Y_*=e^{mL(j/m)}`$ by counting the two possible lengths of its independent lanes. Sample independent uniform native tuples, and write $`Q_j(p,x)`$ for the probability that two distinct tuples have the same reduced radix reading. Distinct native tuples have different native readings by the divisibility argument above. Given a pair of distinct tuples its nonzero norm has log magnitude $`O_{\beta,r}(m^2)`$, hence its reduction at any of the roots can vanish at $`O_{\beta,r}(m)`$ dyadic primes. The expected total of these charges over $`j\le m`$ is polynomial in $`m`$. Using one union over root occurrences costs at most a further $`O_\beta(m)`$ factor. The same argument applies to two independent single endpoints. Markov's inequality on primes therefore bounds both off-diagonal collision probabilities by $`X^{-1+\delta}`$ for every root and denominator outside a vanishing proportion of primes, for any fixed $`\delta>0`$, where $`X=2^{m-1}`$.

In the lower range set $`U=Y_*^r`$, so $`U X^{-1+\delta}=o(1)`$ for sufficiently small $`\delta`$. At most $`U^2 Q_j(p,x)=o(U)`$ native tuples share their reading with another. Every remaining tuple has a different reduced tuple and a unique modular reading. Since there are at most $`U`$ modular tuples, the claimed lower range follows. In the upper range the single-endpoint bound and Cauchy–Schwarz give $`|S_m(x)|\ge(Y_*^{-1}+X^{-1+\delta})^{-1}`$. Consequently $`|S_m(x)|^r/p\to\infty`$ uniformly there if $`\delta`$ is sufficiently small. At most $`p`$ tuples can have a unique reading, proving the upper range.

On each lane interval $`L`$ is affine, and cannot be constant at $`(\log2)/r`$. That would require $`Y_u^r=2^u`$ and $`Y_{u+1}^r=2^{u+1}`$ simultaneously, although $`r\ge2`$ cannot divide consecutive integers. The boundary therefore has measure zero. The fixed-source mean over radical degrees, with its uniform integrability, now integrates the two bounds against ordinary length, first away from a small boundary neighborhood on $`[1/K,1]`$ and then as $`K\to\infty`$. The order exclusion costs polynomially many primes. Roots for distinct $`j`$ overlap only at prime divisors of nonzero resultants of distinct irreducible polynomials, again polynomially many primes since $`j\le m`$. This proves (6). [Mean distribution over denominator intervals](../2026-12-09/the-mean-number-of-full-width-multipliers-from-one-algebraic-unit.md#the-distribution-over-radical-degrees)
