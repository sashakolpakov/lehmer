# Primitive partitions with the signs fixed by one normal binary sequence

Read the binary digits of a fixed base-two normal number and replace zero by a minus sign and one by a plus sign. One explicit choice is the sequence formed by concatenating the positive integers in binary. These signs can be prescribed before the prime, the multiplier and the word length are known. [Copeland–Erdős normality theorem](https://users.renyi.hu/~p_erdos/1946-01.pdf)

If Lehmer fails, there are primes and multipliers of order greater than $`p^{1/3}`$ for which $`h=(\ln K)/n\to0`$, with $`n=\lfloor\log_2p\rfloor`$ and $`K`$ the number of subset sums of their first $`n`$ powers. For those lists there is a mask with the prescribed signs on its occupied sites such that

```math
  |\mathop{\mathrm{supp}}W|\ge(1-O(\sqrt h))n,
  \qquad Z(W)\ge(1/(30h))^n .
```

Here $`Z(W)`$ counts unordered partitions of the mask into zero subsums that are minimal for its given signs. The mask may depend on the multiplier. At each sufficiently small prescribed stage one gets a set of primes of positive relative density. One may prescribe in advance a finite lower exclusion on the size of all signed relations at each stage, and a common upper bound $`f(n)\to\infty`$, however slowly, for the span of every counted part. These are the same prime and size quantifiers as in the [bound with freely chosen signs](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md).

## An inverse moment of the number of colorings

Use any finite list in an abelian group in which doubling is injective. On a random mask $`A`$ with arbitrary law, put independent fair signs. Let $`a_I`$ denote the zero-sum probability for fair signs on the fixed set $`I`$, including $`a_\varnothing=1`$. For a signed word $`V`$ of zero sum let $`F_k(V)`$ be the fraction of $`k`$-colorings whose classes all have sum zero. For any power of two $`k\ge2`$, even one chosen as a function of the occupied set, we have

```math
 \mathbb E\big[\mathbf1_{\{V\ {\rm returns}\}}
                   F_k(V)^{-1/(k-1)}\big]\le1 .
```

The integrand is defined to be zero on nonreturns. To prove this, fix the occupied set $`I`$ with $`a_I>0`$ and condition on return. Draw a second independently uniform returning signing on $`I`$. Split $`I`$ according to agreement and disagreement with the first signing. Both parts return by injectivity of doubling. Given the first signing, all its valid ordered splits have the same probability $`2^{-|I|}/a_I`$, since the split determines the other signing. Without conditioning on the first signing, the probability of the ordered split $`(U,I\setminus U)`$ is $`2^{-|I|}a_Ua_{I\setminus U}/a_I^2`$. Conditional on the split, the first signing restricts to independent uniform returning signings on the children.

Repeat with independent companions in every cell for $`r=\log_2 k`$ levels. Put $`B_i=\sum_C -\ln a_C`$ over the cells at level $`i`$. Given the revealed sets through that level, the split law gives $`\mathbb E[\exp(B_{i+1}-2B_i)]\le1`$ conditionally. Indeed cancellation leaves the uniform split probabilities of those children for which both returns are possible. For $`S=\sum_{i=0}^{r-1}B_i`$,

```math
 \frac{S}{k-1}=B_0+\sum_{i=0}^{r-2}
  \frac{2^{r-1-i}-1}{k-1}(B_{i+1}-2B_i).
```

All coefficients of the increments lie in $`[0,1]`$. Conditional Jensen followed by successive conditioning bounds $`\mathbb E[\exp(S/(k-1))\mid I,{\rm return}]`$ by $`1/a_I`$. Given the original signing $`V`$, each valid final coloring has sampling probability $`k^{-|I|}\exp S`$. Its labels determine the whole splitting tree. Hence $`F_k(V)=\mathbb E[e^{-S}\mid V]`$, and convexity of $`x^{-1/(k-1)}`$ proves the moment bound after multiplying by $`a_I`$ and averaging over the masks. [Earlier splitting construction](../2026-12-09/how-many-primitive-decompositions-one-sparse-signed-return-must-have.md)

In particular, the *unconditional* probability that $`V`$ returns and $`F_k(V)<e^{-(k-1)Q}`$ is at most $`e^{-Q}`$ for any $`Q>0`$. If all nonempty signed returns have size at least $`g`$, a fixed primitive refinement of each valid coloring gives $`Z(V)\ge F_k(V) k^{(1-1/g)|I|}`$. Any one refinement has at most $`|I|/g`$ parts to which the colors could have been assigned.

## A count on a typical prescribed signing

Let $`N`$ be the list length and $`L=\ln K`$. Suppose $`L\to\infty`$, $`h=L/N\to0`$, and $`g/\ln(1/h)\to\infty`$. Pick a fair independent binary tape $`X`$ on the list. Except on a fraction at most $`2\exp(-\sqrt L-10)`$ of tapes, one can keep the signs $`2X_i-1`$ on a mask of size at least $`N-O(\sqrt{NL})`$ and achieve

```math
 h Z(W)^{1/N}\ \ge\ c_0-o(1),\qquad
 c_0=\frac{\ln2}{32}\prod_{k=1}^{\infty}(1-2^{-k})^{-2^{-k}}
     =0.03365109\ldots>1/30 .
```

Use $`D=\ln(1/h)`$, $`J=\lceil 2\log_2 D\rceil`$, $`w_0=\sqrt L+10`$, and $`w_{i+1}=2w_i+L+5`$. All the following steps use subsets of the original list, so the same $`K`$ bounds the number of binary endpoints.

Start with $`v`$ residual sites at level $`i<J`$, and set $`Q=w_{i+1}`$. Stop immediately if $`v<64Q`$. Otherwise seek a tape $`Y`$ with the same endpoint as $`X`$ on the residual sites. The difference $`V=X-Y`$ is automatically a subword of the prescribed signing. Require its size $`m`$ to satisfy $`|m-v/2|\le\sqrt{vQ}`$. Put $`b=1-1/g`$. Choose $`k`$ to be the smallest power of two at least $`(\ln2) b m/Q`$, with minimum two. On the required size range $`kQ/(bm)\in[\ln2,2\ln2]`$. Require $`F_k(V)\ge e^{-(k-1)Q}`$ and require that the unused sites with their original signs have a successful continuation. Fix the occupied mask when defining $`k`$, including outside the required size range. At level $`J`$ use the terminal rule below.

For **every fixed residual list** the probability under its own fair tape of having no such continuation is at most $`2e^{-w_i}`$. Prove this backwards. For independent fair $`X,Y`$, the size is binomial with parameter one half, so its failure probability is at most $`2e^{-2Q}`$ by Hoeffding. The inverse moment bounds the joint probability of equal endpoints and a failed color condition by $`e^{-Q}`$. Conditional on the entire signed difference $`V`$, the bits of $`X`$ at its unused sites are independent fair bits: on each such site the pair was either $`(0,0)`$ or $`(1,1)`$ with equal probability. Thus the probability of a failed continuation is at most $`2e^{-Q}`$ by induction. These bounds also apply when restricting the joint experiment to returning differences.

If the bad set of first tapes has fair measure $`z`$, stratify it by endpoint. For each endpoint let $`z_c`$ be its bad mass and $`p_c`$ its total mass. The probability of $`X`$ bad and the endpoints equal is $`\sum_c z_c p_c\ge\sum_c z_c^2\ge z^2e^{-L}`$. Each such pair fails at least one requirement, so $`z^2e^{-L}\le5e^{-Q}`$. Our recurrence for $`Q`$ gives $`z\le2e^{-w_i}`$. Immediate small leaves can declare success with the empty word.

At level $`J`$, use a single return of the prescribed signs leaving few holes. For a fiber of fair mass $`p_c>0`$, the Hamming distance of a fair tape to this fiber has mean at most $`\sqrt{v\ln(1/p_c)/2}`$. This follows by bounded differences and the lower tail at distance zero. Fibers of mass below $`e^{-L-w_J}`$ together have mass at most $`e^{-w_J}`$. For each remaining fiber, bounded differences gives probability at most $`e^{-L-w_J}`$ that the complement of a uniform tape has distance greater than $`\sqrt{2v(L+w_J)}`$ to that fiber. A union over at most $`e^L`$ fibers gives another $`e^{-w_J}`$. Outside the two failures, take $`Y`$ in the actual fiber of $`X`$ nearest its complement. The difference $`X-Y`$ leaves at most $`\sqrt{2v(L+w_J)}`$ holes. Fix any one primitive partition of it. The empty residual needs no choices.

## Summing the choices

Along any successful path from the full list, the successive residual sizes satisfy $`v_{i+1}=v_i/2+O(\sqrt{v_iw_{i+1}})`$. Taking square roots gives $`|\sqrt{v_{i+1}}-\sqrt{v_i/2}|\le\sqrt{2w_{i+1}}`$. Iteration and $`w_i=O(2^i L)`$ give $`\sqrt{v_i}=2^{-i/2}\sqrt N+O(2^{i/2}\sqrt L)`$ uniformly through $`J`$. Since $`2^J=O(D^2)`$, the relative error in $`v_i=2^{-i}N(1+O(D^2\sqrt h))`$ tends to zero even after multiplication by $`D`$. For all sufficiently small $`h`$ the estimates exclude an early small leaf on such a path. The occupied sizes are $`m_i=2^{-i-1}N(1+O(D^2\sqrt h))`$. At level $`J`$ we have $`v_J=O(N/D^2)`$, $`w_J=O(D^2 L)`$, so the terminal rule leaves $`O(\sqrt{NL})`$ holes.

Keep one such path, including its signed differences. The primitive partitions chosen inside the different occupied masks combine injectively. At step $`i`$, writing $`x=kQ/(bm_i)`$ and using $`\ln x-x\ge\ln(\ln2)-\ln2`$ on $`[\ln2,2\ln2]`$, its contribution satisfies

```math
 \ln Z(V_i)\ge b m_i\left[\ln(bm_i/Q)+\ln(\ln2)-\ln2\right].
```

The explicit recurrence gives $`Q/L=(2^{i+1}-1)(1+O(1/\sqrt L))`$ uniformly. The terminal cost of omitting all its partition choices is at most $`O(Dv_J/N)=o(1)`$ in the lower estimate per original site, and $`D/g=o(1)`$. Taking logarithms and summing gives

```math
 \frac{\ln Z(W)}{N}
 \ge D+\ln(\ln2)-\ln2
 -\sum_{i\ge0}2^{-i-1}\big((i+1)\ln2+\ln(2^{i+1}-1)\big)-o(1).
```

The sum converges absolutely. Using $`\sum_{j\ge1}j2^{-j}=2`$ gives precisely $`\ln c_0`$ for the constant term. For the strict comparison with $`1/30`$ it already suffices to retain the first three factors of the product, since every factor exceeds one.

## One deterministic tape at the original prime width

Under failure, use the [tuned algebraic sources and prime transfer](a-constant-factor-bound-for-primitive-partitions-of-a-power-word.md#realizing-the-two-size-restrictions-at-primes). At each stage the fixed source has positive limiting binary support rate, tending to zero across stages. Its minimum relation size may be prescribed so that $`g/D\to\infty`$. Choose a finite native width $`N`$ sufficiently large at that stage that the support rate approximates its limit to vanishing relative error, $`L=N h`$ is large, and the exceptional tape fraction $`2e^{-\sqrt L-10}`$ times $`D`$ tends to zero. Among the $`2^N`$ possible length-$`N`$ sign patterns, all but that fraction have a conformal mask meeting the finite bound. The estimates are uniform under the stated limiting hypotheses.

In a normal binary sequence the fraction of overlapping length-$`N`$ windows matching any given pattern tends to $`2^{-N}`$ at each fixed $`N`$. Hence the good windows have at least their fair limiting proportion. Split their starting positions into the $`N`$ residue classes modulo $`N`$. One class supplies at least the average number of good windows, and windows in that class are disjoint. On each of them choose one good mask and retain its partitions. The discarded fraction from end effects is $`O(N/n)`$. At fixed stage take the prime width sufficiently large that the frequency error times $`D`$ disappears across stages, and that the discarded bad and end fractions are also $`O(\sqrt h)`$. The latter is possible by choosing the native $`N`$ large enough first. Translating the sites multiplies all native sums by the same unit, so each choice remains valid. Restricting the combined partition to each window recovers its independent choices.

On the positive-density set of faithful high-order reductions furnished at that fixed source, all the signed relations and their proper subsums agree with the native ones, and the observed prime support rate approaches the native limit. Eventually $`N\le f(n)`$ at that stage. The strict margin $`c_0>1/30`$ absorbs the approximation and frequency errors and gives the asserted bound. An upper bound excluding these counts for the single prescribed sign sequence on one density-one set of primes would imply Lehmer. Such an upper bound for consecutive powers remains open.

## Arbitrarily few changes of sign at logarithmic prime width

The same $`1/30`$ bound also holds for a prescribed family of sign tapes with at most $`r(n)`$ changes, for **any** $`r(n)\to\infty`$. This family can depend on the width. If a span cap $`f(n)\to\infty`$ is imposed simultaneously, the construction works whenever $`r(n)f(n)/n\to\infty`$. The bound with one fixed normal sequence above has no such tradeoff.

Choose a prime $`b=b(n)\to\infty`$ with $`b=o(n)`$ and $`b\ge n/r(n)`$. With the span requirement choose also $`b=o(f(n))`$. For example put $`A=\max(1,n/r(n))`$ and $`M=\min(n,f(n))`$, using $`M=n`$ without a cap. The assumptions give $`A=o(M)`$. Bertrand's postulate gives a prime between $`\lceil\sqrt{AM}\rceil`$ and twice that integer, meeting the requirements eventually. Prescribe at site $`i`$ the sign with index $`\lfloor i/b\rfloor`$ in the normal sequence, starting the indices at zero. Thus the same sign is used in blocks of $`b`$ consecutive positions. On each residue class of the exponents modulo $`b`$ the observed signs are the ordinary prefix of the fixed sequence.

At a fixed good native source $`\alpha`$ with field $`K_0`$, let $`\theta_b^b=\alpha`$. For all sufficiently large primes $`b`$, its degree over $`K_0`$ is $`b`$. If $`X^b-\alpha`$ had a proper monic factor of degree $`s`$, the product $`c`$ of that factor's roots would belong to $`K_0`$ and satisfy $`c^b=\alpha^s`$. Since $`1\le s<b`$, Bézout would make $`\alpha`$ a $`b`$-th power in $`K_0`$. Any such root of the unit $`\alpha`$ is itself a unit. By the unit theorem the vector of $`\alpha`$ in the free abelian part of the unit group is nonzero, and only finitely many primes divide all its coordinates. This proves the degree assertion. Consequently the rational minimal polynomial is $`P_\alpha(X^b)`$. Its logarithmic Mahler measure is that of $`\alpha`$.

The $`b`$ residue classes of powers of $`\theta_b`$ are independent over $`K_0`$, with representative basis $`1,\theta_b,\ldots,\theta_b^{b-1}`$. The native binary support is exactly the product of the supports of the corresponding $`\alpha`$ lists of lengths $`\lfloor n/b\rfloor`$ or $`\lceil n/b\rceil`$. Each length tends to infinity. Hence the native rate at this varying radical converges to the fixed rate $`b(\alpha)`$, where $`b(\alpha)`$ denotes the limiting log support per site. Every native primitive relation lies wholly in one residue class. Each class has the same normal-prefix sign prescription. Use the preceding good-window argument independently on the classes and multiply the counts. A template interval of length $`N`$ within a class has span at most $`bN`$ on the original sites, eventually at most $`f(n)`$ under the simultaneous scheduling condition.

For the prime transfer the radical field now varies with the width. In the dyad $`2^n\le p<2^{n+1}`$ the number of distinct nonzero native endpoint differences is at most $`\exp((2b(\alpha)+o(1))n)`$ at fixed source. Each has norm of absolute value at most $`n^{bd}\exp((n-1)H)`$, where $`d`$ and $`H`$ are the fixed degree and log measure of $`\alpha`$. Thus at most $`O_\alpha(1+\ln n)`$ primes of the dyad divide any one such norm. Since $`2b(\alpha)<\ln2`$, the union costs relative prime density zero. Also exclude $`p\equiv1\pmod{b(n)}`$. The Brun–Titchmarsh inequality bounds their proportion in the dyad by $`O(1/(b(n)-1))`$, tending to zero since $`b(n)=O(n)`$. [Brun–Titchmarsh inequality](https://ramare-olivier.github.io/TME-EMT/Latex/booklet.pdf#page=91)

On the remaining completely split primes for the fixed source, take a reducing root $`z`$ of order greater than $`p^{1/3}`$ as above. Powering by $`b`$ is bijective on the prime multiplicative group. The unique root $`y`$ of $`y^b=z`$ has the same order as $`z`$. Substitution into $`P_\alpha(X^b)`$ specializes $`\theta_b`$ to $`y`$. The norm sieve ensures that all signed relations at the prime are native at this width. Therefore all the occupation, arity, partition-count and sign-run assertions hold simultaneously on a set of positive relative prime density at the fixed stage.

One can even keep the number of macroscopic sign intervals **bounded as the primes grow at each fixed stage**, allowing the bound to grow from stage to stage. Choose a fixed integer $`T`$ large enough at that source that the prescribed normal prefix of length $`T`$ supplies the required masks and count with room inside the strict constant margin. Choose $`T`$ also large enough that the width-$`T`$ binary rate is arbitrarily close to $`b(\alpha)`$ and strictly below $`(\ln2)/2`$. Prescribe the sign on site $`i`$ by the normal digit with index $`\lfloor Ti/n\rfloor`$. Choose primes $`b\sim n/T`$ by the prime number theorem. There are $`b(1-o(1))`$ residue classes in which all $`T`$ desired sites $`s+bj`$ lie in their prescribed macroscopic intervals $`[jn/T,(j+1)n/T)`$ for $`0\le j<T`$. Indeed it suffices that $`T|b-n/T|\le s<n/T-T|b-n/T|`$ and $`0\le s<b`$. Discard the other classes and any extra sites. The proportion of original sites discarded this way tends to zero at fixed $`T`$. The full native log support per site now tends to the width-$`T`$ rate: a fraction $`1-o(1)`$ of the classes have length $`T`$ and the others have length differing by one. The varying-radical transfer applies as before since $`b=O(n)`$. This gives at most $`T-1`$ sign changes all the way to arbitrarily large primes at this stage. The bound on the number of parts' sites survives, while their physical span can grow proportionally to the prime width. All these constructions still use consecutive powers with the same multiplier at every step.
