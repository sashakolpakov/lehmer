# Comparing the ordinary subset counts at two block lengths

At an odd prime $`p`$ put $`n=\lceil\log_2 p\rceil`$. Let $`Y_j(z)`$ count the distinct sums of subsets of $`1,z,\ldots,z^{j-1}`$ in the field containing $`z`$. For a fixed integer $`k\ge2`$ the following ratio counts the average number of tuples of block values per occupied endpoint of the full ordinary word. Each value in a single block is counted once.

~~~math
       R_k(p,x)=\frac{Y_n(x)^k}{Y_{kn}(x)},\qquad
       x\in\mathbb F_p^\times,\quad \mathop{\mathrm{ord}}_p(x)\ge n.
~~~

Let $`b(\alpha)=\inf_{j\ge1}j^{-1}\ln Y_j(\alpha)`$ for each nontorsion algebraic unit and put $`b_*=\inf_\alpha b(\alpha)`$. Concatenation makes the first infimum a limit. Let $`c_k`$ be the supremum of all real $`c`$ such that $`R_k(p,x)\ge e^{cn}`$ for all eligible $`x`$ at all sufficiently large primes of some set of relative natural density one.

**Theorem.** The exact exponent is

~~~math
                         c_k=(k b_*-\ln2)_+ .
~~~

For $`\ell_n=\lceil\exp((\ln(2n))^2)\rceil`$, uniform exponential growth of $`Y_n`$ on a density-one set of primes is equivalent to $`R_k\ge\ell_n`$ there for some fixed $`k`$. For any particular $`k`$ satisfying this last inequality, every nontorsion unit has $`b(\alpha)>(\ln2)/k`$. On a density-one set one then has $`Y_n(x)\ge p^{1/k}`$ for every eligible $`x`$. A fixed source at exact equality $`k b(\alpha)=\ln2`$ already violates the ratio test on a positive-density set of primes. These implications hold with any superpolynomial $`\ell_n`$ satisfying $`\ln\ell_n=o(n)`$. The case $`k b_*=\ln2`$ with unattained infimum is compatible with $`c_k=0`$ and is not decided by the exponent formula.

The finite-field formulation uses the unmodified consecutive powers at both lengths. One need only count the occupied endpoints in those two sets. The earlier decoding test uses the individual probabilities inside the fibers. [Unbroken binary blocks](the-decoding-threshold-for-separated-ordinary-subset-sums.md#one-guess-from-an-unbroken-ordinary-word) · [Finite-field formulation, Breuillard and Varjú](https://arxiv.org/abs/1810.13363)

## A polynomial error at a fixed algebraic source

Write $`K_j=Y_j(\alpha)`$ and $`d=[\mathbb Q(\alpha):\mathbb Q]`$. The following bounds hold at every width,

~~~math
                 e^{j b(\alpha)}\le K_j\le (8j)^d e^{j b(\alpha)} .
~~~

Indeed if $`u+\alpha^jv`$ is fixed with $`u,v`$ in the width-$`j`$ support, differences of second coordinates have size at most $`j`$ at every conjugate. Use the second words when the conjugate has modulus at most one and the first words divided by that conjugate to power $`j`$ otherwise. Distinct algebraic integers have distance at least one in the maximum of their conjugate absolute values, by the norm. Packing balls gives at most $`(2j+1)^d`$ pairs per fiber. Thus $`K_{2j}\ge K_j^2/(2j+1)^d`$. Iterating and summing the logarithmic errors with weights $`2^{-i-1}`$ gives the displayed bound. The lower bound is submultiplicativity. Counting algebraic integers in the box of embeddings also gives $`b(\alpha)\le\ln M(\alpha)`$, with $`M`$ the Mahler measure. In particular the degree-ten Salem unit gives $`b_*\le\ln(1.1763)<(2/5)\ln2`$. [Finite-width packing bound](the-first-width-of-an-ordinary-residue-at-the-measured-support-rate.md#the-native-support-and-its-rate)

Fix $`\alpha,k`$ and a dyad $`X=2^{n-1}<p\le2X`$. Pick two independent uniform values from the $`K_{kn}`$ distinct native endpoints, with one word representative per value. Each nonzero difference has nonzero integer norm of log absolute value at most $`d\ln(kn)+kn\ln M(\alpha)`$. If the two representatives agree at any reduction of $`\alpha`$ above $`p`$, then $`p`$ divides the norm. Averaging the norm bound gives $`O_{\alpha,k}(1)`$ for the sum over the primes in the dyad of the probability of an unequal pair colliding at some reduction. Markov's inequality discards at most $`O_{\alpha,k}(X/(\ln X)^2)`$ primes. At every remaining reduction the collision probability of the two residues is at most $`K_{kn}^{-1}+(\ln X)^2/X`$. Cauchy–Schwarz on the image and the native lower bound therefore give

~~~math
 Y_{kn}(x)\gg_{\alpha,k}
        \min\{e^{kn b(\alpha)},p/(\ln p)^2\}.
~~~

The upper bound $`Y_n(x)\le K_n`$ gives at these marks

~~~math
 1\le R_k(p,x)\ll_{\alpha,k}
 n^{kd+2}\max\{1,\exp(kn b(\alpha))/p\}.                         \tag{1}
~~~

Completely split primes have positive relative density by Chebotarev. Removing the exceptional primes above costs density zero, as does removing primes where any marked root has order below $`n`$. For the latter take the product of the nonzero norms of $`\alpha^j-1`$ through $`j=n`$, whose log size is $`O_\alpha(n^2)`$. Hence any density-one uniform lower exponent is at most $`(kb(\alpha)-\ln2)_+`$. Taking the infimum proves the upper bound for $`c_k`$. Equation (1) yields the polynomial obstruction even when $`k b(\alpha)=\ln2`$.

Conversely the faithful endpoint sieve gives $`Y_n(x)\ge e^{n b_*}`$ simultaneously on density-one primes. Indeed whenever $`Y_n(x)<p^{2/5}`$ there is a nontorsion marking source with exactly the same width-$`n`$ support cardinality. Larger supports clear the bound since $`b_*<(2/5)\ln2`$ and $`n\ln2-\ln p<\ln2`$. Now $`R_k\ge\max\{1,e^{knb_*}/p\}`$, proving the formula. If $`Y_n(x)\ge p^\delta`$ holds uniformly, any integer $`k>1/\delta`$ gives $`R_k\ge p^{k\delta-1}\ge\ell_n`$ eventually. In the reverse direction (1) forces $`b(\alpha)>(\ln2)/k`$ for every fixed source and thus $`b_*\ge(\ln2)/k`$. The faithful bound gives $`Y_n(x)\ge p^{1/k}`$. Since $`\ln(1.1763)<(\ln2)/4`$, this requires $`k\ge5`$. [Faithful endpoint sieve for small supports](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

## How a five-block exception constrains the fifth powers

Use the displayed choice of $`\ell_n`$ and write $`\lambda=(\ln2)/5`$. On the same density-one set, suppose $`R_5(p,x)<\ell_n`$. Then $`Y_n(x)<(p\ell_n)^{1/5}<p^{2/5}`$ eventually. For each of its faithful catalogue sources $`\alpha`$,

~~~math
       \ln Y_n(\alpha)\lt n\lambda+\tfrac15\ln\ell_n,\qquad
       56\le d\lt n/22.89,\qquad M(\alpha)<1.1486997 .                 \tag{2}
~~~

For the degree bound write $`n=qd+t`$ with $`0\le t<d`$. The support dominates the number of linearly independent sublists of the generators, including the empty sublist. Adding a vector gains at least one point on each occupied coset of its rational span. Induction using deletion and projection gives the count. There are $`q`$ full consecutive bases and one independent tail. Choosing a subset of the tail and then using the bases after projecting gives at least $`(q+1)^{d-t}(q+2)^t`$ independent sublists. Thus with $`v=n/d\ge1`$, the lower rate is at least the linear interpolation of $`\ln(q+1)`$ at integral $`q`$, divided by $`v`$. This is decreasing, since the interpolation is concave and starts at zero at $`v=0`$. Its value at $`v=22.89`$ exceeds $`\lambda`$, equivalently $`23^{55}24^{445}>2^{2289}`$. Degrees $`d\ge n`$ already give $`2^n`$ sums. The Gaussian four-group measure estimate gives $`b(\alpha)\ge B_4(\ln M(\alpha))`$ with $`B_4`$ strictly increasing and $`B_4(\ln(1.1486997))>\lambda`$. The first inequality in (2) therefore gives the measure bound for all sufficiently large $`n`$. Smyth's theorem forces reciprocity, and the low-degree measure bound forces $`d\ge56`$. [Independent sublists](../2026-12-15/binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight) · [Four-group measure bound](../2026-12-16/the-expanding-conjugates-and-height-of-an-injective-five-block-map.md#a-height-ceiling-for-all-signatures) · [Smyth](https://doi.org/10.1112/blms/3.2.169) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

Put $`j=\lfloor n/5\rfloor`$. There are two alternatives, distinguished by the single count $`Y_j(x^5)`$.

* If $`Y_j(x^5)=2^j`$, then $`d<(\ln\ell_n/5+\ln2)/\ln3`$ and $`5\ln M(\alpha)\ge\ln2-d\ln(8j)/j`$.
* If $`Y_j(x^5)<2^j`$, the product of the five largest expanding conjugate moduli is at most $`2^{1/5}\ell_n^{1/(5n)}`$. Take the whole expanding product if there are fewer than five. The same inequality holds for the reciprocal of $`\alpha`$. In particular a source with at most five expanding or five contracting roots then satisfies $`M(\alpha)\le2^{1/5}\ell_n^{1/(5n)}`$.

For the first case all the stride-five native row words are distinct. Put $`\beta=\alpha^5`$. If $`[\mathbb Q(\alpha):\mathbb Q(\beta)]\ge2`$, then two rows already give $`2^{2j}`$ distinct values by independence of $`1,\alpha`$ over $`\mathbb Q(\beta)`$, contradicting (2) for large $`n`$. Otherwise $`\beta`$ has degree $`d`$. In each row its first $`d`$ generators form an integral basis of that row's lattice and $`j>d`$ by (2). Removing the basis leaves exactly $`2^{j-d}`$ distinct row values. For any preceding finite sumset $`A`$, adding this row increases the $`d`$th root of its size by at least $`(2^{j-d})^{1/d}`$. To see this, write the row as $`U+C`$, with $`C`$ the binary cube of the removed basis. Thicken $`U`$ by a half-open fundamental unit cube, and thicken $`A`$ by the same cube separately in each occupied lattice coset. The doubled cube lies in $`C`$ plus a single unit cube. Brunn–Minkowski in each coset, followed by the binomial theorem and $`\sum_i a_i^\theta\ge(\sum_i a_i)^\theta`$ for $`0<\theta\le1`$, gives $`|A+U+C|^{1/d}\ge |A|^{1/d}+|U|^{1/d}`$. Starting with one full row and adding the other four yields $`Y_n(\alpha)\ge 2^j3^d`$. Equation (2) gives the stated degree bound. Finally $`Y_j(\beta)=2^j\le(8j)^d e^{j b(\beta)}`$ and $`b(\beta)\le\ln M(\beta)=5\ln M(\alpha)`$. [Power-row Brunn–Minkowski bound](../2026-12-15/a-two-width-support-test-for-geometric-subset-sums.md#a-power-basis-block-that-costs-little-to-reserve)

In the second case faithfulness transfers the finite collision at $`x^5`$ to $`\alpha^5`$, because all its sites lie below $`n`$. A stride-five collision makes the two first-digit pieces of the stride-five expanding attractor intersect. Its five shifted copies then project onto positive volume in up to five real expanding directions, giving $`b(\alpha)`$ at least the sum of the five largest expanding logarithms. Reversing the word gives the same collision and the same rate for $`\alpha^{-1}`$. Applying (2) proves the bounds. Neither alternative currently excludes every eligible source. [Stride collision and the volume bound](../2026-12-11/how-a-stride-collision-bounds-the-largest-expanding-conjugates.md#project-the-sum-onto-independent-directions)

## What one degree-cutoff cusp certifies for the original word

There is a density-one set of primes on which the following holds at every sufficiently large prime. Set $`D=\lfloor n/22.89\rfloor`$ and let $`C_2(D)`$ be the normalized radial value at $`-1`$ of the partition product of least winning degrees through cutoff $`D`$. If $`C_2(D)\le28`$, then at **every** eligible multiplier,

~~~math
                   Y_n(x)\ge p^{1/5+10^{-8}},\qquad
                   R_5(p,x)\ge p^{5\cdot10^{-8}}.
~~~

Indeed, at any single cutoff $`D\ge10`$ whose minimum measure is below the degree-ten benchmark, the least attaining degree $`E_D`$ is at least 56. The cutoff cusp inequality gives $`C_2(D)\ge56-B_{3/4}(54)>28`$. Thus the stated upper bound at this $`D`$ ensures every unit of degree at most $`D`$ has at least benchmark measure. [Cutoff cusp inequality](the-cusp-at-minus-one-for-the-winning-degree-partition-product.md#the-size-of-the-error-at-every-rational-cusp)

For $`Y_n(x)<p^{2/5}`$ use a faithful catalogue source. If its degree is at most $`D`$, its measure exceeds $`1.1486997`$. The four-group Gaussian bound gives native support rate greater than $`(1/5+2\cdot10^{-8})\ln2`$ there. If its degree exceeds $`D`$, the independent-sublist estimate above gives rate at least $`(0.11\ln23+0.89\ln24)/22.89`$, or $`\ln2`$ when $`d\ge n`$. This also exceeds $`(1/5+10^{-8})\ln2`$. For example, $`16\cdot23^{55}24^{445}>17\cdot2^{2289}`$ gives a margin of at least $`\ln(17/16)/(500\cdot22.89)`$. Faithfulness transfers the bound to $`x`$. Larger supports already satisfy the assertion, and $`Y_{5n}(x)\le p`$ proves the ratio bound. This implication uses the one cutoff determined by the actual prime width. [Gaussian margin and explicit constants](the-entropy-rate-and-measure-at-a-five-block-decoding-exception.md#four-groups-of-power-progressions)
