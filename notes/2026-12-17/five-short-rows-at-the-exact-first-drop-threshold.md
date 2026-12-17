# Five short rows at the exact first-drop threshold

Let $`\tau`$ be the Mahler measure of the degree-ten polynomial $`T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$. Write $`\lambda=\ln\tau`$. The assertion that no nontorsion algebraic unit has smaller measure is equivalent to the collision statement below. Each row uses fewer than $`n=\lceil\log_2 p\rceil`$ positions at all large primes.

## Five rows over the prime field

For an odd prime $`p`$ put

~~~math
 w=\left\lceil\frac{\ln p}{5\lambda}\right\rceil,\qquad B=\lceil256\ln n\rceil,\qquad
 S=\left\{\sum_{j=0}^{w-1}c_jx^j: c_j\in\{0,\ldots,B\}\right\}
          \subseteq\mathbb F_p .
~~~

Take $`x\in\mathbb F_p^\times`$ of order at least $`n^2`$ and put $`y=(x-1)/(x+1)`$. For a nonzero scalar $`u`$ ask whether two different tuples in $`S^5`$ have the same value under

~~~math
        (s_0,s_1,s_2,s_3,s_4)\longmapsto
                 s_0+u s_1+u^2s_2+u^3s_3+u^4s_4 .                       \tag{1}
~~~

The tuples must differ in at least one **residue**. Writing the same residue with two different strings of digits gives no witness.

**Theorem.** The following three assertions are equivalent.

1. Every nontorsion algebraic unit has measure at least $`\tau`$.
2. At every sufficiently large prime and every such $`x`$, (1) has a collision for $`u=y^n`$.
3. On one set of primes of relative natural density one, for every sufficiently large prime in the set and every such $`x`$, (1) has a collision for at least one choice
   $`u=x^a y^b`$ with $`|a|\le n^2`$ and $`\lceil n/8\rceil\le |b|\le n^2`$.

In fact (1) has a collision for **every** scalar $`u`$ under assertion 1. If assertion 1 fails, one fixed algebraic unit with log measure $`H<\lambda`$ gives a positive-density family of primes with a mark missing every collision in assertion 3. Among the degree-one reductions of this unit, primes in $`(X,2X]`$ admitting even one of these collisions number at most $`X^{H/\lambda}(\ln X)^{O_\alpha(1)}`$. Thus the extra freedom in $`a,b`$ preserves the sharp benchmark. The first-drop theorem for the unrestricted Graeffe scores identifies assertion 1 with persistence of the benchmark on the dyadic grid starting at 64. [First-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

The cap has an exact binary realization. Let $`t=\lceil\log_2(B+1)\rceil`$. Use one independent binary row for each weight $`1,2,\ldots,2^{t-2}`$ (successive powers of two), and one more of weight $`B-(2^{t-1}-1)`$. The first weights cover the integers from zero to $`2^{t-1}-1`$. The last lies between one and $`2^{t-1}`$, so the full digit set is exactly $`\{0,\ldots,B\}`$ at every position. Each of the five rows therefore uses $`O(\log\log n)`$ weighted binary rows at this cap.

### Why the number of rows suffices at the benchmark

Write $`h=\inf_\alpha\ln M(\alpha)`$ over nontorsion algebraic units. We use the finite degree-and-measure estimate for a digit box, at the fixed width constant $`D=1/(5\lambda)`$. Put $`T=2\ln n`$, $`K=(1-e^{-1/(2e)})^{-1}`$ and define

~~~math
 z=\ln\!\frac{\sqrt\pi B}{4\sqrt e\,T},\qquad q=z-\ln K-2/D .
~~~

Here $`q>0.04`$ eventually: $`z\to\ln(32\sqrt{\pi/e})>3.53`$, $`\ln K<1.79`$ and $`10\lambda<1.70`$. For every sufficiently large prime at the stated order, either $`\ln|S|\ge\ln p-8w e^{-T}`$, or a primitive irreducible noncyclotomic polynomial $`P`$ vanishes at $`x`$ and satisfies

~~~math
       wH+q d\le \ln |S|+8w e^{-T},\qquad H=\ln M(P),\quad d=\deg P. \tag{2a}
~~~

This estimate applies with a changing cap and does not require a known measure gap. [Finite degree-and-measure estimate (3)](../../research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#a-finite-bound-involving-the-degree-and-the-measure)

Suppose (1) is injective at even one scalar. Then $`\ln|S|\le(\ln p)/5\le w\lambda`$. The first alternative is impossible. In (2a), $`8w e^{-T}=O(1/n)`$, so $`H<\lambda`$. This polynomial is a unit polynomial up to sign since its measure is below two and it has nonzero endpoints. A zero constant term could only give the irreducible polynomial $`T`$, excluded by $`x\ne0`$. Thus a failed collision yields a sub-benchmark polynomial at the **same** mark. Conversely, under assertion 1, $`|S|^5>p`$ and (1) has a collision for every scalar. The width ratio $`w/n\to\ln2/(5\lambda)<1`$ accounts for the use of five rows.

With the larger cap $`B'=n^2`$, a failure gives an earlier upper bound on the width of the first Graeffe drop. In the same estimate $`q=2\ln n-\ln\ln n+O(1)`$. The marked polynomial satisfies

~~~math
       w(\lambda-H)\ge qd-O(1/n).
~~~

At any integer width $`t>(2d-10)\ln2/(\lambda-H)`$ its score is at most $`2^{2d}e^{tH}<2^{10}e^{t\lambda}`$, strictly below the benchmark score. Choosing the next strictly larger dyadic width on the grid from 64 proves that the first loss has width at most $`(2\ln2+o(1))w/\ln n`$. This implication holds at every sufficiently large eligible prime. The equivalence of the three assertions also holds with this larger cap, by the same forward proof and the polynomial-cost counting below.

There is a direct consequence for the three-cube-root trace $`L(s)`$, with explicit normalizer $`Z(s)`$ and effective width $`W(s)`$ from the preceding cusp estimate. If the five-row map with cap $`n^2`$ is injective at one prime, the same marked factor gives

~~~math
 \frac{L(s)}{Z(s)}
 \ge \left(\frac{W(s)q}{w}-2\ln2\right)d+10\ln2
                    -O\!\left(\frac{W(s)}{nw}\right).
~~~

Indeed the trace averages the score deficit at widths divisible by three with positive weights. Testing the marked factor gives $`L(s)/Z(s)\ge W(s)(\lambda-H)+(10-2d)\ln2`$. In particular fix $`A>(9/7)\ln2`$ and take a radius with $`W(s)=A w/\ln n`$. Such a radius exists for all large $`n`$ by continuity and divergence of $`W`$. Then $`L(s)>42(\ln2) Z(s)`$ for all sufficiently large failed inputs, since $`d\ge56`$ and $`q/\ln n\to2`$. At these matched widths an independently certified upper bound on the trace would force a five-row collision at every eligible mark. [Definition and positive trace identity](the-ordinary-score-series-at-rational-cusps-on-every-scale.md#a-finite-width-certificate-for-the-first-drop)

Unconditionally, at each sufficiently large prime there are at most
$`\exp(O(n/(\ln n\,\ln\ln n)))`$ eligible marks where the logarithmic-cap test can fail. At cap $`n^2`$ the bound improves to $`\exp(O(n/(\ln n)^2))`$. All other eligible marks have $`|S|^5>p`$ and hence a collision for every scalar. To count the marks with $`|S|^5\le p`$ use the same degree estimate a second time with $`T=\max(2,\sqrt{\ln B})`$. Its full-field alternative is impossible since $`8w e^{-T}=o(\ln p)`$. The marked polynomial has $`d\le(\ln p)/z=O(n/\ln B)`$ and $`H\le\lambda+o(1)`$. It can be normalized to a monic polynomial because its measure is less than two. The number of monic irreducibles of bounded measure and degree at most $`d_0`$ is $`\exp(O(d_0/\ln(2d_0)))`$. Each has at most $`d_0`$ scalar roots. Substituting the two caps gives the stated counts, without making an assumption on $`h`$. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

### Separation in characteristic zero

Let $`\alpha`$ be a nontorsion unit of log Mahler measure $`H<\lambda`$. It is conjugate to its inverse and has degree $`d\ge56`$ by the nonreciprocal lower bound and the degree census. Write $`h_{\rm W}`$ for the absolute logarithmic Weil height, so $`h_{\rm W}(\alpha)=H/d`$. Set $`\beta=(\alpha-1)/(\alpha+1)`$. The height inequality of Beukers and Zagier applied to $`\alpha\beta,\beta,-\alpha`$ gives

~~~math
 h_{\rm W}(\beta)\ge\tfrac14\ln\big((1+\sqrt5)/2\big)-H/d.
~~~

Indeed their sum is $`-1`$. The inverses would sum to $`-1`$ only if $`1+\alpha-\beta+\alpha\beta=0`$, which forces $`\alpha=\beta`$ and hence $`\alpha^2=-1`$. Corollary 2.1 therefore bounds the sum of their heights below by half the log of the golden ratio. Conjugation sending $`\alpha`$ to $`\alpha^{-1}`$ sends $`\beta`$ to $`-\beta`$. Multiplying $`\gamma=\alpha^a\beta^b`$ by this conjugate gives $`(-1)^b\beta^{2b}`$. Consequently $`h_{\rm W}(\gamma)\ge |b|h_{\rm W}(\beta)`$, uniformly in $`a`$. [Beukers and Zagier, Corollary 2.1](https://people.mpim-bonn.mpg.de/zagier/files/acta/79-2/fulltext.pdf#page=3) · [Degree and reciprocity inputs](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

Let $`c_i=P_i(\alpha)`$, where the integer polynomials $`P_i`$ have degree below $`w`$ and coefficient magnitudes at most $`B`$. If some $`c_i\ne0`$ and $`\sum_{i<k}c_i\gamma^i=0`$, the height of a root gives

~~~math
        h_{\rm W}(\gamma)\le \ln(k w B)+(w-1)H/d.                        \tag{2}
~~~

To verify this, take the highest nonzero coefficient $`c_l`$. At each finite place a root has absolute value at most $`\max_i|c_i|/|c_l|`$ when its absolute value exceeds one. At an infinite place the corresponding bound includes a factor $`k`$, by the triangle inequality in the equation. In both cases the maximum ratio is at least one. Take normalized logarithms, sum and use the product formula on $`c_l`$. All coefficients are integral, and at any embedding their moduli are at most $`wB\max(1,|\sigma\alpha|)^{w-1}`$. This proves (2), including coefficient lists with internal or initial zeros.

For $`k=5`$ and the indicated $`b`$, the lower bound on the height is larger than the right side of (2) for all sufficiently large $`p`$. Indeed $`\lambda<0.17`$, $`d\ge56`$, and $`(w-1)H/d\le n\ln2/(5d)`$, whereas $`h_{\rm W}(\beta)>0.117`$. Thus every nonzero row-difference tuple remains nonzero when evaluated at the native scalar $`\gamma`$.

### Counting all possible collisions at a fixed unit

For fixed $`\alpha`$, the number of distinct signed row values at $`\alpha`$ is at most

~~~math
       C_\alpha (wB)^d e^{(w-1)H}.
~~~

In the real and complex embeddings these values are lattice points of the ring of integers in intervals or disks of radii $`wB\max(1,|\sigma\alpha|)^{w-1}`$. Each radius is at least one. Enlarging all of them by a fixed additive constant covers the fundamental cells of all the counted points. Their volumes give the bound, counting each conjugate pair twice in the exponent.

Work on dyads $`X<p\le2X`$ with $`X`$ a power of two. The bit length is fixed and only a bounded number of row widths occur. Choose the five signed row values in characteristic zero before choosing a prime. There are at most $`X^{H/\lambda}(\ln X)^{O_\alpha(1)}`$ such tuples. For each permitted pair $`a,b`$ and each nonzero tuple, clear the denominators in $`\sum_{i<5}c_i(\alpha^a\beta^b)^i`$. For $`b>0`$ one may multiply by $`(\alpha+1)^{4b}`$, and for $`b<0`$ use $`(\alpha-1)^{4|b|}`$. Negative powers of $`\alpha`$ are integral. The result is a nonzero algebraic integer whose norm has logarithmic absolute value $`O_\alpha(n^2)`$, by bounding each factor at the finitely many embeddings. If a tuple collides after reduction and differs in any modular coordinate, its chosen native lifts differ as well, and the prime divides this norm. The denominators are nonzero at eligible marks. Summing over the polynomially many choices of $`a,b`$ proves the exceptional bound.

Primes splitting completely in the splitting field of $`\alpha`$ have positive natural density. Reductions of order below $`n^2`$ occur at only polynomially many primes per dyad: each divides one of the integer norms of $`\alpha^j-1`$ through $`j\le n^2`$, whose total logarithmic size is $`O_\alpha(n^4)`$. After both deletions the remaining split primes retain their original density. This proves the converse in the theorem. [Prime splitting and order selection for fixed inputs](https://arxiv.org/pdf/1810.13363#page=6)

The same proof gives a test with just **one prescribed residue** if a longer row is allowed. Use $`w_1=\lceil\ln p/\lambda\rceil`$ and cap $`2B`$. Apply the same local estimate with $`D=1/\lambda`$. Under assertion 1 the marked-factor alternative would give a log cardinality above $`\ln p`$ by the positive degree term. The other alternative makes the size at cap $`B`$ exceed $`p/2`$. Adding this set to itself covers the field at cap $`2B`$. Conversely it suffices that these digits represent just $`y^n`$ for every eligible mark on a density-one set. Indeed at a sub-benchmark unit $`h_{\rm W}(\beta^n)>0.117n`$ while a single row has height at most $`\ln(2w_1B)+(w_1-1)H/d\le O(\ln n)+n\ln2/d`$. Thus equality fails natively, and the same one-row norm count gives $`X^{H/\lambda}(\ln X)^{O_\alpha(1)}`$ exceptional primes. The five-row version keeps every row within the original bit length.

## A sufficient condition using ordinary binary digits

Here $`S=A_n(x)`$ consists of the ordinary binary endpoints on all $`n`$ sites, $`Y=|S|`$, and $`D=S-S`$. Only order at least $`n`$ is required. Use the same $`y=(x-1)/(x+1)`$. There is an absolute $`C`$ and a density-one set of primes such that for every sufficiently large prime in the set and every eligible mark with $`Y\le e^{n/55}`$, the following holds simultaneously for $`|a|\le n^2`$, $`u=x^ay^n`$ and $`1\le k\le n`$. Write $`L_p=\exp(C\ln p/\ln\ln p)`$ and $`\Phi_k(s_0,\ldots,s_{k-1})=\sum_{i<k}u^is_i`$. Then

~~~math
 \begin{aligned}
 |D|^k\le p/L_p&\quad\Longrightarrow\quad \Phi_k\text{ is injective on }S^k,
 \\ |\Phi_k(S^k)|&\ge (Y^{-k}+L_p/p)^{-1}.
 \end{aligned}\tag{3}
~~~

In particular a single collision among **24 binary rows** at any one of these multipliers implies $`Y>e^{n/55}`$. A loss of at least one percent of the potential outputs among **38 binary rows** implies the same bound. For the first assertion use $`|D|\le Y^{\log_2 3}`$, since $`D`$ is a translate of the ternary digit box, and $`24\log_2 3/55<\ln2`$. For the second use $`38/55<\ln2`$ in (3). The earlier integer-dilation theorem packs rows at the same scalar for every input. Here the admissible scalars depend on the input through the projective map and a power of the input itself. [Sharp binary-to-ternary comparison](../../research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md) · [Integer-dilation theorem](../2026-12-15/a-fixed-integer-dilation-separates-the-ordinary-cyclic-subset-sums.md)

For (3) use the fixed-scale inverse at the stated slow rate. It supplies a marked reciprocal nontorsion unit of degree $`d\le n`$, log measure $`H<3/160`$ and native binary support at most $`\exp((1/55+10^{-7})n)`$. There are only $`\exp(O(n/\ln n))`$ minimal polynomials of the allowed degree and measure. The native signed difference set has at most the native support size to the power $`\log_2 3`$. Exclude primes dividing the norm of a nonzero difference between two of these signed values. Each norm has log size polynomial in $`n`$, and $`2(1/55+10^{-7})\log_2 3<\ln2`$. Hence the discarded primes have density zero even after summing over the catalogue. At every retained mark the native signed set and the native binary set both project bijectively onto their modular versions, since differences of two binary values can also be tested against zero in the signed set. [Inverse and size of the native support](cross-ratios-of-four-signed-powers-at-a-slow-prime-multiplier.md#the-integral-polynomial-and-its-norm) · [Catalogue bound](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

The native separation applies with $`w=n`$, digit bound one, $`b=n`$ and every $`k\le n`$. Indeed $`H/d\le3/160`$ and $`h_{\rm W}(\beta)>0.10`$. For every native tuple of signed differences with a nonzero entry, the cleared value of $`\sum_{i<k}c_i(\alpha^a\beta^n)^i`$ has nonzero integer norm of logarithmic absolute value $`n^{O(1)}`$, uniformly in the catalogue. Whenever the signed-set size to the power $`k`$ is at most $`2X/\exp(C'\ln X/\ln\ln X)`$, this bounds the total cost of testing all tuples. Summing over the catalogue and the polynomially many parameters leaves $`o(X/\ln X)`$ primes per dyad for sufficiently large $`C'`$. Enlarging $`C`$ in (3) proves exact injectivity in its stated range.

For the size estimate sample two independent tuples, each with $`k`$ independent coordinates uniform on the native binary endpoint set. Each value of the set gets one vote irrespective of how many words represent it. For unequal tuples the sum, over dyadic primes, of the probabilities that the prime divides their nonzero difference norm is at most $`n^{O(1)}`$. This follows by averaging the log-norm bound over all pairs, irrespective of how many pairs there are. Markov's inequality summed over the catalogue and parameters excludes $`o(X/\ln X)`$ primes at a cutoff of order $`X^{-1}\exp(C''\ln X/\ln\ln X)`$. At a retained mark the chance that the two sums agree is at most $`Y^{-k}+L_p/p`$: equal native tuples contribute exactly $`Y^{-k}`$. Cauchy–Schwarz bounds support below by the reciprocal collision probability, proving (3).

Consequently, for the **positive-gap** question with ordinary bits, proving just one collision at a bounded number $`K`$ of rows for every eligible mark on a density-one set would suffice. Below the slow-rate threshold, (3) would force $`Y>(p/L_p)^{1/(K\log_2 3)}`$. Conversely a uniform binary bound $`Y\ge p^\delta`$ on such a set forces a collision as soon as $`K>1/\delta`$, already at $`a=0`$. To see directly why the positive density-one binary bound rules out units of arbitrarily small measure, take reductions of any fixed such unit. Its native endpoint count is at most $`O_\alpha(n^d)e^{nH}`$ by the embedding argument above, and the eligible split primes have positive density. [Finite-field formulation and quantifiers, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

The outstanding requirement of the five-row test is existence of a collision for every eligible mark on the asserted prime set. The counting argument establishes exactly how a smaller unit would defeat this requirement. For strictly binary rows the 24-row implication is sufficient for the stated numerical rate and carries its own density-one condition.
