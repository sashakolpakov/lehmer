# A fixed integer dilation separates the ordinary cyclic subset sums

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, $`x\in\mathbb F_p^\times`$, and $`S`$ the set of sums of subsets of $`1,x,\ldots,x^{n-1}`$. Set $`Y=|S|`$ and $`b=2^n\bmod p`$. The integer dilation $`2^n`$ depends only on the width. Consider the map on ordered tuples

~~~math
 \Phi_t(u_0,\ldots,u_{t-1})=\sum_{i=0}^{t-1} b^iu_i,\qquad u_i\in S .
~~~

Two sufficient tests for growth refer directly to $`\Phi_2`$. On a density-one set of primes, simultaneously for every $`x`$ of order at least $`n`$, the following hold for sufficiently large $`p`$, with an absolute $`A>0`$ and $`L=\log p`$.

* If even **one pair** of different ordered endpoint pairs has the same image, then

  ~~~math
  Y>p^{1/(2\log_2 3)}\exp(-A L/\log L).
  ~~~

  The exponent is $`0.31546\ldots`$. Equality of endpoint values is tested before declaring the pairs different.
* If $`|\Phi_2(S^2)|\le(1-1/n)Y^2`$, then

  ~~~math
  Y>\sqrt p\,\exp(-A L/\log L).
  ~~~

  The same conclusion holds if at least $`1/n`$ of uniformly sampled ordered pairs share their image with a different pair. Without a prescribed order, for each $`\epsilon>0`$ even a single collision implies $`Y>p^\delta`$ outside $`O_\epsilon(X^\epsilon)`$ primes up to $`X`$, for any fixed $`0<\delta<\epsilon/(3\log_2 3)`$ with $`\delta<1/2`$.

There is a bound for any number of packed copies up to $`n`$. For all the eligible $`x`$ on the density-one set with $`Y\le\sqrt p\exp(-A L/\log L)`$, take independent, identically distributed $`U_i`$. Their common law can be uniform on the distinct endpoints or induced by fair binary words. Put $`C=\Pr(U_0=U'_0)`$ for an independent copy, and $`Z_t=\sum_{i<t}b^iU_i`$. Then for $`1\le t\le n`$ and independent $`Z_t'`$,

~~~math
 0\le\Pr(Z_t=Z_t')-C^t\le p^{-1}\exp(A L/\log L).                       \tag{1}
~~~

In particular, for uniform endpoints,

~~~math
 |\Phi_t(S^t)|\ge\big(Y^{-t}+p^{-1}\exp(A L/\log L)\big)^{-1}.           \tag{2}
~~~

These estimates use the same deterministic dilation at every mark. The earlier radix construction selected reductions of particular algebraic sources. [Radix encoding at a prescribed family of roots](../2026-12-13/counting-mixed-radix-failures-above-one-prescribed-prime-root.md)

## Separation over the integers

On a dyad $`X<p\le2X`$ with $`X`$ a power of two, $`n`$ is fixed. A word of width $`j`$ is a polynomial of degree below $`j`$ with coefficients zero or one. For a catalogue root $`\alpha`$ let $`E_j`$ be the set of values of those words at $`\alpha`$. Stop at the first $`j\le n`$ with $`|E_j|>B`$, or at $`n`$ if there is no crossing. There are at most $`2B`$ values at the stopped width. Discard prime divisors of the nonzero norms of the differences there. At any retained prime, if $`\alpha`$ reduces to a mark with $`Y\le B`$, there could have been no crossing, and the reduction of $`E=E_n`$ onto $`S`$ is bijective. All word multiplicities are preserved. [The labelled endpoint sieve](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

Whenever $`|E|<2^n`$, the root satisfies a nonzero difference of two binary words. Removing its initial monomial gives a signed monic polynomial up to sign, with unit constant term. Its conjugates have moduli strictly below two by the geometric series bound. Every difference of two elements of $`E`$ therefore has modulus less than $`2^n`$ at every embedding. A nonzero such difference cannot be divisible by the integer $`2^n`$ in the ring of integers, by taking the field norm. It follows, by reduction modulo $`2^n`$ and induction, that

~~~math
       E^t\longrightarrow \mathbb Z[\alpha],\qquad
       u\longmapsto \sum_{i<t}2^{ni}u_i
~~~

is injective for all $`t`$. The assertion holds equally for torsion sources. A nonzero difference of two encoded outputs has log absolute norm $`O(tn^2)`$ when $`\deg\alpha\le n`$.

For the density-one estimates use the bounded-measure catalogue with at most $`\exp(C_0\log X/\log\log X)`$ labels on the dyad. Outside $`o(X/\log X)`$ primes this covers every eligible $`x`$ of support at most $`\sqrt X\exp(-A_0\log X/\log\log X)`$ for any fixed $`A_0>0`$ and sufficiently large $`X`$. Its degrees are less than $`n`$. For eligible marks the sources are nontorsion after the totient exclusion in the cited endpoint sieve. Take $`B`$ equal to this cutoff, with $`A_0`$ sufficiently large in terms of $`C_0`$. Excluding the differences in the stopping argument costs $`o(X/\log X)`$ additional primes since there are $`O(B^2)`$ norms per source and their logarithms are polynomial in $`n`$, by the bounded measure. [Catalogue and shorter-width inverse collision threshold](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field)

## Counting a single collision

Put $`\rho=\log_2 3`$. For the binary sums of any list in an abelian group, $`|E-E|=|E+E|\le |E|^\rho`$ by the sharp comparison between binary and ternary digit alphabets. A nontrivial collision in $`\Phi_t`$ makes the rational prime divide a nonzero norm of $`\sum_{i<t}2^{ni}v_i`$ with $`v_i\in E-E`$. The integer separation proves that every choice other than the zero vector gives a nonzero value. For fixed $`t`$ the number of norms is at most $`B^{t\rho}`$ per noncrossing source. For each $`2\le t\le n`$ use the cutoff $`B_t=(X\exp(-A_0\log X/\log\log X))^{1/(t\rho)}`$. It lies below the square-root cutoff for all large $`X`$. Run the stopping exclusions separately for each $`t`$. The norms per noncrossing source cost at most $`B_t^{t\rho}`$ times a polynomial in $`n`$ in total log weight. The stopping costs are at most $`O(B_t^2)`$ times a polynomial in $`n`$. Even after summation over all $`t`$ and all catalogue entries the dyadic deletion is $`o(X/\log X)`$. Thus for every $`t`$ in this range a collision forces $`t\rho\log Y>\log p-O(\log p/\log\log p)`$. This gives the first test at $`t=2`$. [Sharp digit comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md#counting-the-larger-words)

For the $`O(X^\epsilon)`$ statement set $`B=(2X)^\delta`$. Every mark below $`B`$ satisfies a nonzero signed relation on its first $`k=\lfloor\log_2 B\rfloor+1`$ powers. Its signed polynomial after stripping initial zeros is monic up to sign with unit constant. List every algebraic root of all such polynomials, at most $`k3^k\ll k B^\rho`$ labels, each of degree at most $`k`$ and of house below two. At least one label admits a reduction to the given $`x`$ by lying over. For fixed $`t\ge2`$, the stopping exclusions and the $`t`$-digit norm exclusions together cost $`n^{O_t(1)}B^{(t+1)\rho}`$ on the dyad. At $`t=2`$ this is $`n^{O(1)}B^{3\rho}`$. The strict inequality for $`\delta`$ absorbs the logarithms and sums over dyads. These are the ordinary binary exceptional-prime quantifiers in Theorem 4(c) of Breuillard and Varjú for the multipliers passing the collision test. In their notation the order threshold is $`(\log_2p)\log_2\log_2\log_2p`$ and the degree bound $`\lfloor\log_2p\rfloor`$ uses exactly $`n`$ positions at odd primes. [Published formulation, p. 3](https://arxiv.org/pdf/1810.13363#page=3)

## How much information can be lost on reduction

For each noncrossing source below the square-root cutoff, choose one of the two laws on $`E`$ and sample two independent $`t`$-tuples before the prime is chosen. Conditional on any two distinct tuples, a collision at any reduction above $`p`$ forces $`p`$ to divide the nonzero difference norm. Summing the logarithms of such primes gives $`O(tn^2)`$. Averaging gives the same bound for $`\sum_{X<p\le2X} q_p\log p`$, where $`q_p`$ is the probability of distinct tuples whose difference norm is divisible by $`p`$. This bounds all residue maps of the label simultaneously. It holds for each law and each $`t\le n`$. After summation over both laws, the widths and the catalogue, the budget is $`\exp(C_0\log X/\log\log X)n^{O(1)}`$. Discard primes for which any $`q_p>X^{-1}\exp(C_1\log X/\log\log X)`$, with $`C_1>C_0+1`$. Their number is $`o(X/\log X)`$ by Markov's inequality. The retained primes satisfy (1) because the probability that the two tuples agree coordinate by coordinate is precisely $`C^t`$. Cauchy–Schwarz proves (2).

For uniform inputs there are $`Y^t`$ tuples. A fiber of size $`m`$ contains $`m(m-1)`$ ordered different pairs and contributes $`m-1`$ to the deficit in the number of outputs. If a fraction $`\gamma`$ of the tuples belong to fibers of size at least two, then $`\Pr(Z_t=Z_t')-Y^{-t}\ge\gamma/Y^t`$. The same lower bound follows if the output count is at most $`(1-\gamma)Y^t`$. For $`t=2`$ and $`\gamma=1/n`$, (1) proves the second test, after taking $`A`$ larger than the cutoff and probability constants. The dyadic deletions in each argument give a single set of relative density one for the three displayed density-one conclusions.

## A smaller integer dilation and fair words

The scalar $`a=\lceil\sqrt n\rceil`$ gives a second test. Let $`W,W'`$ be independent fair word values at $`x`$, let $`\mathcal H`$ denote Shannon entropy in nats, and fix $`K\ge1`$. On a density-one set of primes, for every eligible multiplier and all sufficiently large $`p`$ depending on $`K`$,

~~~math
 \mathcal H(aW+W')-\mathcal H(W)\le K\log(2n)
 \quad\Longrightarrow\quad
 \frac{\log Y}{n}\gg
       \left(\frac{\log\log(4+K)}{\log(4+K)}\right)^3 .                 \tag{3}
~~~

The implied constant is absolute. The condition uses the actual digit probabilities.

To prove it below the square-root cutoff use the native word $`V`$ in $`R=\mathbb Z[\alpha]`$ of rank $`d`$, with $`V'`$ independent of $`V`$. Conditioning on $`V'`$ and noting that the residue of $`aV+V'`$ modulo $`aR`$ is precisely $`V'\bmod aR`$ gives

~~~math
    \mathcal H(aV+V')\ge\mathcal H(V)+\mathcal H(V\bmod aR).
~~~

There are $`k=\lfloor n/d\rfloor`$ complete consecutive blocks of $`d`$ powers, each a unimodular basis of $`R`$ because $`\alpha`$ is a unit. On the character group of $`R/aR`$ the absolute Fourier transform of each basis block is, in its own coordinates, a product of $`d`$ factors $`|\cos(\pi u/a)|`$. Apply Hölder to the product of the $`k`$ squared transforms. By Parseval the collision probability modulo $`aR`$ is bounded by

~~~math
 \left(\frac1a\sum_{u=0}^{a-1}|\cos(\pi u/a)|^{2k}\right)^d
       \le (C/\sqrt k)^d .
~~~

The remaining sites only reduce the Fourier magnitudes. The last bound uses the Gaussian estimate for the cosine and $`a\ge\sqrt k`$. One basis alone has entropy $`d\log2`$ modulo $`aR`$, which independent additions can only increase. Combining this with the collision bound gives $`\mathcal H(V\bmod aR)\gg d\log(1+k)`$.

For the weighted transfer, the native variable $`Z=aV+V'`$ takes at most $`B^2`$ values per noncrossing source. Given one sampled value $`z`$, compare it to every other native value $`z'`$. The sum of the logarithms of primes dividing these difference norms is at most $`B^2 n^{O(1)}`$. Average over $`z`$ with its native law, then sum over the catalogue. Outside $`o(X/\log X)`$ primes the total native probability of outcomes merging with a different outcome at any chosen reduction is at most $`n^{-3}`$, by Markov and the square-root cutoff. A singleton fiber has zero conditional entropy, so reduction costs at most $`n^{-3}\log(B^2)=o(1)`$ in the entropy of $`Z`$. It preserves $`\mathcal H(V)=\mathcal H(W)`$ exactly. Thus the measured entropy increment is at least $`c d\log(1+k)-o(1)`$.

Under the hypothesis of (3), $`d\ge\sqrt n`$ would already violate this estimate for large $`n`$. For $`d<\sqrt n`$ the logarithm is at least a constant times $`\log(2n)`$ and $`d\ll K+1`$. Dobrowolski's degree estimate and the native binary lower bound now give (3), including bounded degree by finiteness. Above the support cutoff the conclusion already holds with an absolute positive rate. [Native growth and degree estimates](additive-doubling-of-every-large-subset-of-the-original-endpoints.md#removing-the-source-degree)

## Two thresholds and a standalone finite-group question

Let $`m`$ be the first $`t`$ for which $`\Phi_t`$ has a collision between different endpoint tuples. Let $`r`$ be the first $`t`$ with $`|\Phi_t(S^t)|\le(1-1/n)Y^t`$. On the same density-one set and for every eligible $`x`$,

~~~math
 \frac{L-O(L/\log L)}{\rho\log Y}\le m\le 1+\frac L{\log Y},\qquad
 \frac{L-O(L/\log L)}{\log Y}\le r
       \le 1+\frac{\log(p/(1-1/n))}{\log Y}.                            \tag{4}
~~~

The upper estimates follow by pigeonhole. The lower bound on $`m`$ is the uniform-in-$`t`$ single-collision sieve. For $`r`$, (1) bounds the off-diagonal collision probability and the deficit contributes at least $`1/(nY^r)`$ to that probability. When $`Y`$ exceeds the square-root cutoff, $`r\ge2`$ already gives the stated lower estimate. Both thresholds are at most $`n`$ for large $`p`$, since the distinct powers and zero alone give $`Y\ge n+1`$. In particular, along any sequence of retained marks with $`\log Y=o(\log p)`$, the first fractional loss occurs at $`(1+o(1))\log p/\log Y`$.

Here is a question using only congruences. Is there a fixed integer $`T\ge2`$ such that, on a set of primes of relative density one, at every sufficiently large such $`p`$ and every $`x`$ of multiplicative order at least $`(\log_2 p)\log_2\log_2\log_2p`$, there exist $`T`$ polynomials $`D_0,\ldots,D_{T-1}`$ of degree below $`n`$, with coefficients in $`\{-1,0,1\}`$, satisfying

~~~math
      \sum_{i=0}^{T-1}2^{ni}D_i(x)=0\pmod p,\qquad
      D_j(x)\ne0\pmod p\ \text{for at least one }j\ ?
~~~

The second clause ensures that two tuples of distinct endpoint labels have collided. Every signed row is a difference of binary words, so the displayed assertion is exactly $`m\le T`$. Its affirmative answer is equivalent to the positive Mahler gap. In one direction Theorem 4(c) of Breuillard and Varjú gives a positive support exponent on density-one primes. Choosing $`T`$ above its reciprocal gives a collision by pigeonhole. Conversely (4) yields $`Y>p^\delta`$ there for any fixed $`\delta<1/(T\rho)`$ at all sufficiently large primes. For sufficiently small fixed $`\delta`$ every $`(\delta,\epsilon)`$-very bad prime in their definition is $`\delta`$-bad, for every sufficiently small $`\epsilon>0`$. The monotonicity in $`\epsilon`$ then covers every larger $`\epsilon`$, so their Theorem 4(b) implies the gap. [Theorem 4 and its two notions of exceptional prime](https://arxiv.org/pdf/1810.13363#page=3)

Equivalently one can require for every $`\epsilon>0`$ a fixed $`T=T(\epsilon)`$ with only $`O_\epsilon(X^\epsilon)`$ exceptions up to $`X`$. The forward direction again uses Theorem 4(c). For the reverse direction take $`\delta<\min(1/2,\epsilon/((T+1)\rho))`$ and apply the short-catalogue count above, which gives the exceptional-prime bound of Theorem 4(c). Either formulation asks for a uniform bound on a number of signed rows. Whether such a bound exists remains open.

## An unconditional lower bound on the number of rows

If a given $`T\ge2`$ works in the density-one question, every nontorsion algebraic unit has Mahler measure at least $`2^{1/T}`$. In particular $`T=2,3,4`$ are excluded. There is a positive-density set of primes carrying an eligible multiplier with both thresholds in (4) **exactly five**.

For the first assertion fix a nontorsion unit $`\alpha`$ with $`H=\log M(\alpha)<(\log 2)/T`$. Its conjugates all have modulus less than two since $`M(\alpha)<2`$. Thus the radix separation proof applies. Its difference digits form a set of size at most $`O_\alpha(n^d)e^{nH}`$ in its fixed degree $`d`$. To verify this estimate, use the Minkowski embedding of $`\mathbb Z[\alpha]`$. Each difference lies in the box with radii $`n\max(1,|\sigma\alpha|^{n-1})`$. Adding a fixed bounded fundamental parallelepiped of the lattice changes its volume by at most a constant factor, and gives the bound after counting each complex coordinate twice. At fixed $`T`$ there are at most $`\exp(TnH+O_\alpha(T\log n))`$ difference norms, each with logarithm at most $`O_{\alpha,T}(n)`$. On a dyad their combined log weight is $`o(X)`$ by $`TH<\log 2`$. Outside $`o(X/\log X)`$ primes there is therefore no modular collision between different tuples at any scalar reduction of this source. Completely split primes in the Galois closure have positive density. Removing the primes of small reduction order still leaves positive density, by the norm sieve of Breuillard and Varjú, Lemma 6. At those reductions $`m>T`$. [Split-prime and order argument](https://arxiv.org/pdf/1810.13363#page=4)

More specifically, suppose $`\alpha\in(1,2)`$ is a real algebraic unit with $`M(\alpha)=\alpha`$, including a Salem number or a Pisot unit in this interval. Put $`t_0=\lceil\log 2/\log\alpha\rceil`$. The ratio inside the ceiling cannot be an integer, since $`\alpha^j=2`$ is impossible for a unit. The preceding proof gives $`m\ge t_0`$ at all its scalar reductions outside a density-zero set, with the case $`t_0=2`$ immediate. At every sufficiently large scalar reduction the original binary endpoints are distinct whenever their native values are distinct, since the absolute norm of a nonzero difference is at most $`n^d\alpha^{n-1}<p`$. In the chosen real embedding the largest gap between successive native sums is at most one. Indeed at each stage the two translated copies have largest gap at most one internally, and $`\alpha^j\le 1+\sum_{i<j}\alpha^i`$ prevents a larger gap between the copies. Equivalently the intervals of length one starting at all sums cover the entire interval from zero to $`1+\sum_{j<n}\alpha^j`$. Thus $`Y\ge1+\sum_{j<n}\alpha^j\ge\alpha^n`$. Since $`\alpha^{t_0}>2`$, we have $`(1-1/n)Y^{t_0}>p`$ eventually. Hence $`m=r=t_0`$ at all these reductions. The degree-ten Lehmer number lies strictly between $`7/6`$ and $`19/16`$, and $`(7/6)^5>2>(19/16)^4`$, giving $`t_0=5`$. Thus a five-row upper bound, if proved uniformly, would give the explicit gap $`M\ge 2^{1/5}`$ and would attain the row count forced by this example. [Degree-ten polynomial and certified benchmark](a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure)

Conversely, if the five-row map is injective at any sufficiently large eligible mark on the retained primes, there is a nontorsion unit of Mahler measure **less than $`1.1487`$**. Indeed $`Y^5\le p`$, giving $`g=(\log Y)/n<(\log2)/5`$. Since $`Y\le p^{1/5}`$ the endpoint sieve gives a nontorsion unit with exactly this native support. Write $`H`$ for its log measure. The finite native atom bound gives $`g\ge(1-e^{-2H})/2`$, hence $`H<1/6`$. To sharpen this use the four-row Gaussian collision estimate for this same native support:

~~~math
 H\le g+\tfrac14\log\frac{\Theta(2e^{-8H})}{\Theta(2)},
 \qquad \Theta(v)=\sum_{j\in\mathbb Z}e^{-2\pi^2 vj^2}.
~~~

For completeness the fixed-row inequality comes from choosing a stride $`4e`$ with $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{4e})]`$. Such a stride results by iterating the degree map from stride four. Hölder over the four groups of $`e`$ rows at widths $`4ej`$ gives the collision bound for four folded copies at the powered unit of log measure $`4H`$. Taking the reciprocal bounds the support from below, and the elementary upper bound $`|S_{4en}(\alpha)|\le |S_n(\alpha)|^{4e}`$ gives the displayed estimate at arbitrary $`n`$. [Finite atom inequality](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision) · [Power-row argument](a-two-width-support-test-for-geometric-subset-sums.md#the-exponential-error-in-the-native-support-estimate) · [Gaussian estimate (6) for any positive integer fold count](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

With $`v=4\pi^2 e^{-8H}`$ the added term is at most $`e^{-v}/(2(1-e^{-3v}))`$, by $`\log(1+z)\le z`$ and $`j^2\ge1+3(j-1)`$ for $`j\ge1`$. Initially $`v>10`$, so $`H<(\log2)/5+0.51e^{-10}<0.139`$. Now $`v>12.9`$, giving $`H<(\log2)/5+1.3\cdot10^{-6}`$ and $`e^H<1.1487`$. In particular a universal lower bound of $`1.1487`$ would suffice for the five-row statement, while the five-row statement would prove the lower bound $`2^{1/5}=1.14869835\ldots`$. There is also an exact restriction on every conjugate of the recovered source. If a conjugate $`z`$ had $`|z|^5\ge2`$, the indices $`0,5,10,\ldots<n`$ would give $`\lceil n/5\rceil`$ dissociated powers by domination of the highest differing power. Exact native support would give $`Y^5\ge2^n>p`$, a contradiction. Thus the source has house strictly below $`2^{1/5}`$. If it has only one exterior conjugate, its Mahler measure is its house and the tighter threshold $`M<2^{1/5}`$ holds. Neither five-row alternative is decided for all eligible multipliers.

## Collisions whose signed rows have a large common factor

Write $`K`$ for the inverse collision probability of two independent fair binary words at $`x`$ of width $`n-1=\lfloor\log_2 p\rfloor`$, and set $`D(p)=\sqrt p/(\sqrt{\log p}\log\log p)`$. Fix $`0<\epsilon<1`$. On a density-one set of primes, the following holds for every sufficiently large $`p`$, every $`x\in\mathbb F_p^\times`$ and every $`2\le t\le n`$. Suppose signed polynomials $`D_0,\ldots,D_{t-1}`$ of degree below $`n`$ satisfy

~~~math
 \sum_{i<t} b^i D_i(x)=0,\qquad D_j(x)\ne0\text{ for some }j.
~~~

Divide the rows by their monic greatest common divisor $`G`$ in $`\mathbb Z[T]`$, ignoring zero rows in the gcd. This gcd is integral since every nonzero signed row is monic up to sign. Write $`F_i=D_i/G`$ and $`r=\max_{F_i\ne0}\deg F_i`$. Then

~~~math
              t(2r+1)\log_2 3\le(1-\epsilon)n
                  \quad\Longrightarrow\quad K>D(p).                    \tag{5}
~~~

In particular $`Y\ge K>D(p)`$. At $`t=2`$ the degree cutoff is asymptotic to $`(1-\epsilon)n/(4\log_2 3)`$, about $`0.15773(1-\epsilon)n`$. The original rows may be dense and their common factor may depend on the multiplier.

To count the possible tuples $`[F_0:\cdots:F_{t-1}]`$ over $`\mathbb Q(T)`$, first remove the largest common power of $`T`$ from the signed rows. At least one resulting row has constant term $`\pm1`$, and the primitive tuple is unchanged. The first $`2r+1`$ signed coefficients of each resulting row determine its primitive tuple up to a common sign. Indeed if two signed arrays share these prefixes, all their two-by-two minors vanish modulo $`T^{2r+1}`$. The remaining gcds have nonzero constant terms, so the same holds for all minors of their primitive arrays. Those minors have degree at most $`2r`$ and hence vanish identically. Primitive integer polynomial tuples in the same projective direction differ by a sign. Thus for degree at most $`r`$ there are at most $`3^{t(2r+1)}`$ possible tuples up to sign, including those with zero rows.

Suppose $`K\le D(p)`$. On the dyad $`X=2^{n-1}<p<2X`$ the square-root inverse supplies a monic integral label $`P`$ marked by $`P(x)=0`$, with degree below $`n`$ and bounded log Mahler measure. There are at most $`\exp(O(n/\log n))`$ such labels. At its root $`\alpha`$ the collision probability at width $`n-1`$ is at least $`1/(2K)>2^{-(n-1)}`$. Thus $`\alpha`$ satisfies a nonzero signed difference at that width, and every conjugate of $`\alpha`$ has modulus less than two. This argument includes cyclotomic labels. [Square-root inverse and bounded-measure catalogue](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md#transfer-from-a-complex-conjugate-to-the-finite-field) · [Native collision probability at the shorter width](../2026-12-11/when-the-traces-of-a-high-order-multiplier-force-square-root-binary-growth.md#the-algebraic-source-at-the-square-root-threshold)

Every nonzero $`F_i`$ has Mahler measure at most $`\sqrt n`$ by multiplicativity and the coefficient $`\ell^2`$ bound on its signed multiple $`D_i`$. Factoring $`F_i`$ gives $`|F_i(z)|\le\sqrt n(1+|z|)^r`$. Under (5) this is less than $`2^n`$ for all conjugates $`z`$ of $`\alpha`$ and all large $`n`$. A nonzero coordinate $`F_i(\alpha)`$ is therefore indivisible by $`2^n`$ in the ring of integers, by its field norm. The first nonzero coordinate shows that $`\sum_i2^{ni}F_i(\alpha)\ne0`$. For any actual witness, $`G(x)\ne0`$, so its primitive tuple has at least one nonzero coordinate modulo $`p`$ and its packed sum vanishes modulo $`p`$. Consequently $`p`$ divides the nonzero absolute norm of the native packed sum. That norm has logarithm $`O(tn^2)`$. For each $`t`$ take the largest $`r`$ allowed in (5), omitting $`t`$ if none is allowed. Summing these log norms over the candidate directions and labels costs at most $`2^{(1-\epsilon)n}\exp(O(n/\log n))n^{O(1)}=o(X)`$, even after summing over $`t`$. This removes $`o(X/\log X)`$ primes from each dyad and proves (5).

## How many directions a single collision forces

Put $`V=S-S`$. Let $`\mathcal P_t(V)`$ be the set of projective directions in $`\mathbb P^{t-1}(\mathbb F_p)`$ represented by nonzero vectors of $`V^t`$. On a density-one set of primes there is an absolute $`C`$ such that, simultaneously for every $`x\in\mathbb F_p^\times`$ and $`2\le t\le n`$,

~~~math
 \Phi_t\text{ has a collision between distinct tuples}
 \quad\Longrightarrow\quad
 |\mathcal P_t(V)|\ge p\exp\!\left(-C\frac{\log p}{\log\log p}\right).   \tag{6}
~~~

At $`t=2`$, $`V=-V`$, so a collision means precisely $`b\in V/(V\setminus\{0\})`$. This ratio set contains all the determined directions except the vertical one. Equation (6) thus bounds the number of other slopes forced by the prescribed one.

First suppose $`K\le D(p)`$ and use the same catalogue. For each label $`\alpha`$ of house below two, form the native endpoint set $`E`$ and the projective directions of $`(E-E)^t`$ over $`\mathbb Q(\alpha)`$. Write $`N`$ for their number. Before choosing the prime, select one representative $`v`$ in $`(E-E)^t`$ for each direction. All coordinates have modulus less than $`2^n`$ at every embedding. The integer radix argument gives a nonzero $`B_v=\sum_{i<t}2^{ni}v_i`$ with log absolute norm $`O(tn^2)`$. For two distinct directions choose a nonzero minor $`v_iw_j-v_jw_i`$, whose log absolute norm is $`O(n^2)`$. For each $`v`$ choose one nonzero coordinate, also of log absolute norm $`O(n^2)`$.

For each dyadic prime, take the fraction of chosen representatives with $`p\mid N_{\mathbb Q(\alpha)/\mathbb Q}(B_v)`$, the fraction with $`p`$ dividing the norm of the chosen nonzero coordinate, and the fraction of all $`N^2`$ ordered pairs that are distinct and whose chosen minor has norm divisible by $`p`$. For each fraction, its sum over dyadic primes weighted by $`\log p`$ is $`O(tn^2)`$ by averaging over the choices. Summing over the catalogue and all $`t\le n`$, and applying Markov's inequality, makes each fraction at most $`\lambda=X^{-1}\exp(C_0 n/\log n)`$ outside $`o(X/\log X)`$ primes, for a sufficiently large absolute $`C_0`$. These bounds hold at every reduction of a label at a retained prime.

A modular collision gives a vector $`w`$ in $`(E-E)^t`$, with nonzero reduction, whose reduction is annihilated by the packed linear form. Its chosen native representative $`v`$ might reduce to zero. In that case $`B_v`$ reduces to zero. Otherwise the vanishing two-by-two minors of $`v,w`$ imply that their nonzero reductions represent the same direction, and $`B_v`$ again reduces to zero. Thus the first fraction is at least $`1/N`$, giving $`N\ge1/\lambda`$. At any fixed reduction, at most a fraction $`\lambda`$ of all representatives reduce to zero by the second test. Push the uniform mass of the remaining representatives to their modular directions, retaining its total mass of at least $`1-\lambda`$. Its sum of squared masses is at most $`1/N+\lambda`$ by the minor test. Cauchy–Schwarz gives at least $`(1-\lambda)^2/(1/N+\lambda)`$ modular directions, proving (6) in this range.

If $`K>D(p)`$, take $`A\subseteq S`$ of size $`m=\min(Y,\lfloor\sqrt p\rfloor)`$. Since $`m^2<p`$, the Cartesian product direction theorem gives at least $`m^2-m+2`$ directions from $`A\times A`$. These belong to $`\mathcal P_t(V)`$ by adjoining zero coordinates. Here $`m\gg D(p)`$, so this count already exceeds the lower bound in (6) for sufficiently large $`p`$. [Di Benedetto, Solymosi and White, Theorem 1](https://arxiv.org/abs/2001.06994)
