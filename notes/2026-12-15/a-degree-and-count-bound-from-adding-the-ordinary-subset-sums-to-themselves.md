# A degree and count bound from adding the ordinary subset sums to themselves

At an odd prime $`p`$ put $`n=\lceil\log_2 p\rceil`$. Let $`x`$ have multiplicative order at least $`n`$ and let $`A`$ consist of the residues of all sums of subsets of $`1,x,\ldots,x^{n-1}`$. Write $`2A=A+A`$ for the ordinary sumset. Use natural logarithms and put

~~~math
   g=\frac{\log|A|}{n},\qquad D=\frac{1}{n}\log\frac{|2A|}{|A|},
   \qquad \sigma=\frac{\pi^2}{2e}.
~~~

It suffices to prove a uniform positive lower bound on $`g`$ at the marks satisfying the single test

~~~math
                        D\le e^{-\sigma/g}.                              \tag{1}
~~~

A failure of the gap gives arbitrarily small rates passing (1) at arbitrarily large primes, including orders above $`p^{1/3}`$. Cauchy–Davenport alone shows $`\liminf g\log n\ge\sigma`$ on the passing set. The degree bound below gives a positive correction. Along any passing sequence with $`g\to0`$,

~~~math
   \liminf\frac{g^{1/3}}{\log(1/g)}
             \left(\log n-\frac{\sigma}{g}\right)\ge12^{-1/3}.         \tag{2}
~~~

The test also gives a bound on how many multipliers can be slow at one prime. Let $`E_p(s)`$ count passing marks of order at least $`n`$ with $`g\le s`$. There are absolute constants $`s_0,C>0`$ such that for every sufficiently large prime and every $`0<s\le s_0`$, on putting $`U_s=n\exp(-\sigma/s)`$,

~~~math
     \log(1+E_p(s))\le C\frac{s\log(e/s)\,U_s}{\log(2+U_s)}.           \tag{3}
~~~

The same bound, with a change of the absolute constant, holds for the log of one plus the size of a single list of minimal polynomials covering the passing marks of that width and rate cutoff. For example, in every set of at least $`\exp(\kappa n/\log n)`$ **passing** multipliers, all but a vanishing fraction have $`g\ge (1-\eta)\sigma/\log(1/\kappa)`$ for any fixed $`0<\eta<1`$, sufficiently small fixed $`\kappa>0`$ and sufficiently large primes. These are uniform estimates at individual primes. They still allow individual slow multipliers.

## Why the test contains witnesses of a failure

Suppose nontorsion algebraic units have log Mahler measures $`H>0`$ approaching zero. Fix one such unit $`\alpha`$, of degree $`d`$. Write $`K_j`$ for its number of distinct native binary sums at width $`j`$ and let $`h=\lim j^{-1}\log K_j=\inf j^{-1}\log K_j`$. The all-width binary collision bound, optimized at the integer nearest $`1/(2H)`$, and the elementary embedding-box upper bound give

~~~math
             H(1-Ce^{-\sigma/H})\le h\le H
~~~

for sufficiently small $`H`$ with an absolute $`C`$. The set $`2A_n(\alpha)`$ has digits from zero to two and occupies at most $`(C'n)^d e^{nH}`$ distinct algebraic integers by the same box argument. At every sufficiently large prime with a scalar root $`x`$ of the minimal polynomial, all equalities of those ternary-word endpoints lift since the norm of any nonzero difference is at most $`(2n)^d e^{(n-1)H}<p`$ for this fixed unit with $`H<\log 2`$. Thus $`g\ge h`$ and $`g\to h`$ and $`\limsup D\le H-h`$. As $`H\downarrow0`$,

~~~math
 \sigma(1/h-1/H)=O(e^{-\sigma/H}/H)=o(1),\qquad
          (H-h)e^{\sigma/h}\le CH(1+o(1)).
~~~

Consequently $`H-h<e^{-\sigma/h}`$ for every sufficiently small source. All its large scalar reductions satisfy (1). The completely split primes have positive density at a fixed source, and primes where any reduction has order at most $`p^{1/3}`$ have relative density zero by the norms of $`\alpha^j-1`$ up to $`(2X)^{1/3}`$ in a dyad. Conversely a sequence of eligible marks with $`g\to0`$ has nontorsion algebraic witnesses of log measure tending to zero, by the measured-rank inverse. [Optimized native pressure estimate](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md#the-unconditional-rate-on-the-passing-set) · [All-prime inverse and order hypothesis](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

Cauchy–Davenport gives $`|2A|\ge2|A|-1`$ when $`2|A|-1\le p`$. Since $`|A|\ge2`$, this implies $`nD\ge\log(3/2)`$ whenever $`g`$ is sufficiently small. Combining with (1) gives $`\log n\ge\sigma/g+\log\log(3/2)`$.

## Lifting with the measured doubling constant

Write $`K=|2A|/|A|`$. For sufficiently small $`g`$, there exists a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\pmod p`$, of degree $`d`$ and log measure $`H`$, satisfying

~~~math
 H\ll g,\qquad d\log(3/2)\le n\big[D+O(D^2\log(2/D))\big].           \tag{4}
~~~

All constants are absolute. The elementary inequality $`|2A|\le |A|^2`$ gives $`D\le g`$. We use the slope filtration of the modular relation lattices with a cutoff chosen from $`D`$. The estimates needed from that construction are recalled below. [Slope filtration, covering estimate and Gaussian projection bound](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Let $`L=\log p`$, take $`w=\log(1/D)-C_0`$ with $`C_0`$ sufficiently large and fixed, and put $`b=\lfloor L/w\rfloor`$. Shrink the absolute threshold on $`g`$ so $`w`$ is sufficiently large and $`b+1<n`$. At width $`t`$ let $`V_t`$ be the span of the maximal-rank primitive sublattice minimizing log covolume minus $`w`$ times rank in the integral lattice of relations modulo $`p`$. Its codimension is at most $`b`$, and all nonzero rank-$`j`$ sublattices of the relation lattice projected off $`V_t`$ have covolume greater than $`e^{wj}`$. If $`V_t`$ has full dimension at some $`n\le t\le n+b+1`$, the covering estimate gives largest atom at most $`p^{-3/4}`$ for uniform independent digits in $`\{0,\ldots,J-1\}`$ for an integer $`A_0e^w\le J\le 2A_0e^w`$ for an absolute positive constant $`A_0`$. This follows by applying the covering estimate at the natural width, with $`t\le2n`$. Thus their support size is at least $`p^{3/4}`$.

On the other hand, Plünnecke's inequality gives $`|jA|\le K^j|A|`$ for every positive integer $`j`$ (choose the usual nonempty minimizing subset of $`A`$). At any $`t\le2n`$ the digit support is contained in the sum of two scaled copies of $`(J-1)A`$, including truncated blocks. Its cardinality is at most $`\exp(2n(g+JD))`$. Here $`JD\le 2A_0 e^{-C_0}`$ with the same absolute covering constant. Choose $`C_0`$ first, then the threshold on $`g`$, so $`2n(g+JD)<(3/4)L`$. This rules out full dimension. [Plünnecke's inequality, Theorem 1.1](https://arxiv.org/pdf/1101.2532)

The two width-increasing embeddings by padding at either end put $`V_t+TV_t`$ inside $`V_{t+1}`$ in polynomial coordinates. Hence the positive codimensions have a plateau in this range. At a plateau the low space is precisely the multiples within its width of a primitive integral polynomial vanishing at $`x`$ of degree at most $`b`$. In a fixed modular fiber, the projections of ternary words of width $`n`$ lie in a lattice translate inside a ball of radius $`\sqrt n`$ about the projected cube center. For binary words the radius is $`\sqrt n/2`$. The translated Gaussian estimate at Gaussian parameter $`r^2=e^{2w}/(4e(1+w))`$ therefore bounds the number of projections in either fiber by $`\exp(n\epsilon)`$, where

~~~math
                \epsilon=C(1+w)e^{-2w}\ll D^2\log(2/D).
~~~

Indeed enlarging the binary radius to $`\sqrt n`$ multiplies only its quadratic term $`\pi n/(4r^2)`$ in the log bound by four. Some binary fiber contains at least $`2^n/|A|>e^{n\epsilon}`$ words, so a nonzero signed difference lies in the low space and is divisible by its primitive polynomial. Its leading and lowest nonzero coefficients are units. Choose any irreducible factor $`P`$ of the primitive polynomial reducing to zero at $`x`$; it is monic with unit constant up to sign. Equal projections imply a common value at any complex root $`\alpha`$ of $`P`$. Writing $`A'=A_n(\alpha)`$ and reducing in the other direction as well gives

~~~math
  |A|\le|A'|\le |A| e^{n\epsilon},\qquad
               |2A|\le |2A'|\le|2A|e^{n\epsilon}.                      \tag{5}
~~~

A cyclotomic root of conductor $`q`$ would have $`q\ge n`$ since the residue order divides $`q`$. Its first $`\lfloor n/C_1\rfloor`$ powers have largest atom at most $`\exp(-c n)`$ for absolute constants, and thus $`|A'|\ge\exp(cn)`$. This contradicts (5) when $`g`$ is small. For a nontorsion root the native support bound $`\log|A'|/n\ge (1-e^{-2H})/2`$ gives $`H\ll g+\epsilon\ll g`$. Since $`d\le b<n`$, the first $`d`$ powers form an independent rational basis. The basis-cube Brunn–Minkowski inequality gives $`|2A'|\ge(3/2)^d|A'|`$. This and (5) prove (4). [Cyclotomic prefix estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) · [Native support inequality](an-explicit-all-prime-bound-for-ordinary-binary-words.md) · [Basis-cube bound (5)](../../research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

## From the degree bound to the number of multipliers

For a passing mark with $`g\to0`$ we have $`\epsilon=o(g^2)`$, $`H\le g+O(g^2)`$ by the same native support inequality, and $`d\le Cn e^{-\sigma/g}`$. Louboutin's asymptotic height estimate yields

~~~math
        \log d\ge (12^{-1/3}-o(1))g^{-1/3}\log(1/g).
~~~

Indeed $`d\to\infty`$ and $`H\ge(9/4-o(1))(\log\log d/\log d)^3`$. First $`\log d\gg g^{-1/3}`$, then $`\log\log d\ge\tfrac13\log(1/g)-O(1)`$. Combining with the upper bound on $`d`$ proves (2). There is also a direct proof of (2) on any purported violating subsequence. There $`g\log n=O(1)`$, and the ordinary inverse gives $`d\ll ng/\log(1/g)`$ and $`H\ll g`$. The norm bound $`(2n)^d e^{(n-1)H}<p`$ then makes both partitions in (5) exact. The basis-cube inequality alone gives $`d\le nD/\log(3/2)`$, with the same conclusion. [Height estimate as stated by Voutier on page 2](https://arxiv.org/pdf/1211.3110#page=2) · [Ordinary marked degree bound (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For a fixed width and cutoff $`s`$ use every nontorsion polynomial with $`d\le C U_s`$ and $`H\le 2s`$. The uniform small-measure polynomial census at degree cutoff $`t\ge3`$ and log measure cutoff $`h\le1`$ bounds its log count by

~~~math
      O\!\left(\frac{t h\log(e/h)}{\log(2t)}
                   + t^{11/16}\sqrt{\log(2t)}\right).
~~~

Its constants are absolute because the angular encoding uses a single fixed measure cap $`e`$. At a dyadic band of folding depths $`i`$ the expected number of exterior roots is $`O(h2^{-i}t/\log t)`$ with $`O(2^it/\log t)`$ angular sampling cells. The encoding cost is concave in the root count, giving an additional factor at most $`O(i+1+\log(1/h))`$. The tolerances decay quadratically in $`i`$, so summing these costs gives the first term. The trace-encoding error gives the second and is uniform in $`h`$. [Full uniform census (1) and its proof](../2026-12-11/counting-polynomials-of-small-log-mahler-measure.md#keep-the-height-in-the-count-of-exterior-roots)

Take $`t=\max(3,\lceil C U_s\rceil)`$ and $`h=2s`$. If the list is nonempty, Voutier gives $`s>1/\log^3(3t)`$, whence the second term above and the logarithmic cost of at most $`t`$ scalar roots per polynomial are bounded by a constant times the first term. Bounded values of $`t`$ can be excluded by reducing $`s_0`$, by the same inequality. This proves (3), also when the list is empty. At fixed $`s`$ the denominator in (3) is asymptotic to $`\log n`$. For $`s=(1-\eta)\sigma/\log(1/\kappa)`$, its coefficient is $`O(s\log(e/s)\kappa^{1/(1-\eta)})=o(\kappa)`$ as $`\kappa\downarrow0`$. In the family at the beginning of the note at most the square root of its size can therefore have rate this small, for sufficiently small fixed $`\kappa`$ and sufficiently large $`n`$. The one-multiplier, positive-rate assertion in (1) remains open. [Effective degree lower bound, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## Recovering the exact degree from two larger sumsets at one prime

Fix $`0<\eta<1`$. Form $`B=nA`$, allowing digits from zero to $`n`$ at the same $`n`$ positions. Fix $`0<c<(\log 2)/4`$ and take $`W\ge2`$ with $`\log W\le c(\log n/\log\log n)^2`$. Keep precisely the marks of order at least $`n`$ with

~~~math
                         |B|\le p^\eta,\qquad |2B|\le W|B|.              \tag{6}
~~~

At **every** passing mark at every sufficiently large prime there is a unique monic polynomial of least degree among the width-$`n`$ modular relations with coefficients of magnitude at most $`2n`$. It is the minimal polynomial $`P`$ of a nontorsion algebraic unit, and

~~~math
 d=\deg P=\mathop{round}\!\left(\log_2\frac{|2B|}{|B|}\right),
 \qquad H=\frac{\log |B|-d\log n}{n}
                         +O_\eta\!\left(\frac{d\log(2n)}n\right).       \tag{7}
~~~

In particular $`d\le\log_2 W+1/2`$. Every fixed noncyclotomic unit of log measure $`H<\eta\log2`$ gives passing marks at all sufficiently large primes with eligible scalar roots, for **any** prescribed $`W=W(n)\to\infty`$ in this range. Thus the uniform positive-rate question for the original binary $`A`$ is equivalent to the same question on (6). A constant $`W`$ restricts the degrees that can be witnessed. A diverging $`W`$ can be chosen in advance to grow arbitrarily slowly.

For a concrete fixed threshold take $`W=2^{10^{19}}`$. Every sufficiently large qualifying prime then has $`d\le10^{19}`$ by (7) and integrality. The powered-discriminant certificate gives $`2H>1/1000`$, so exact agreement of the binary counts and the native bound give $`g\ge(1-e^{-2H})/2>1/2002`$. The last strict inequality uses $`e^{1/1000}>1001/1000`$. [Integer certificate for the degree range](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md#one-integer-certificate-for-the-degree-range)

To see the lifting assertion put $`e^w=c_\eta n^2/\log W`$ with $`c_\eta>0`$ sufficiently small. Here $`b=\lfloor(\log p)/w\rfloor=O(n/\log n)`$. If the low space is full at any $`n\le t\le n+b+1`$, the covering estimate bounds the largest uniform $`J`$-digit atom by $`p^{-(1+\eta)/2}`$ for $`A_\eta e^w\le J\le2A_\eta e^w`$, with $`A_\eta`$ large but fixed. Indeed the upper bound on that atom is $`p^{-1}\exp(2t\sqrt{2C e^w/J})`$ with an absolute $`C`$. Its Shannon entropy must then be at least $`((1+\eta)/2)\log p`$.

Let $`h_t`$ be this discrete entropy for the $`J`$-digit law. Its increments decrease in $`t`$. Each increment is the mutual information between the first digit and the sum, since dropping that digit rescales the sum on $`t-1`$ sites. Adding independent later digits can only decrease this information. In particular $`h_t\le(t/n) h_n`$ for $`t\ge n`$. The digit support at width $`n`$ is contained in $`jB`$ with $`j=\lceil(J-1)/n\rceil`$, so by Plünnecke

~~~math
 h_t\le(1+O(1/\log n))(\log |B|+j\log W)
      \le(1+O(1/\log n))(\eta\log p+2A_\eta c_\eta n+\log W).
~~~

This contradicts the full-space entropy lower bound on taking $`c_\eta`$ sufficiently small and $`n`$ sufficiently large. At the resulting plateau, every nonzero vector in the projected relation lattice has norm greater than $`e^w`$. Every width-$`n`$ modular relation with coefficients of magnitude at most $`2n`$ has Euclidean norm at most $`2n\sqrt n<e^w`$, and therefore zero projection. There is a binary collision because $`|A|\le p^\eta<2^n`$. Its signed polynomial, which is divisible by the plateau polynomial, again supplies a monic unit irreducible factor $`P`$ marked at $`x`$. At any complex root of $`P`$, **every** digit relation in the stated coefficient window now holds if and only if it holds modulo $`p`$. Thus the counts of $`A,B,2B`$ all agree with their native counts. The preliminary degree bound from the plateau gives $`d<n`$.

Identify the native power basis with $`\mathbb Z^d`$ and use $`[0,j]_{\mathbb Z}`$ for the integer interval. Reserving the first $`d`$ directions with their full multiplicities writes $`B=U+[0,n]_{\mathbb Z}^{d}`$ natively. Set $`B_-=U+[0,n-1]_{\mathbb Z}^{d}`$. In extending one basis interval from $`[0,n-1]_{\mathbb Z}`$ to $`[0,n]_{\mathbb Z}`$, each line parallel to that coordinate starts with components of at least $`n`$ consecutive points. Extending adds at most one point per component. Doing this successively on the $`d`$ coordinates gives $`|B_-|\ge(n/(n+1))^d|B|`$. The discrete Brunn–Minkowski inequality with the added binary cube, or directly Brunn–Minkowski after thickening both inputs by $`[0,1)^d`$, gives

~~~math
 |2B|^{1/d}=|B+B_-+\{0,1\}^d|^{1/d}
       \ge |B|^{1/d}+|B_-|^{1/d}
       \ge \left(2-\frac1{n+1}\right)|B|^{1/d}.                        \tag{7a}
~~~

Hence $`d\le\log W/\log(2-1/(n+1))=O(\log W)`$, and $`2^d\le W(1-1/(2n+2))^{-d}=W\exp(O(d/n))`$. A cyclotomic root would have conductor at most $`2d^2<n`$ and divisible by the residue order. The native binary theta bound gives $`g\ge \log2-\log\vartheta(e^{2H}\log2)`$, with $`\vartheta(v)=\sum_{k\in\mathbb Z}e^{-vk^2}`$. Since $`g\le\eta\log2`$ and $`\vartheta(v)\to1`$, we have $`H\le C_\eta`$. It follows that $`R=\|P\|_1\le e^H2^d\ll_\eta W`$. Throughout $`W\le n/(\log n)^2`$ this already gives $`dR/n=O_\eta(1/\log n)`$. For the larger stated range, Mignotte's one-variable estimate gives

~~~math
 R\le\sqrt{d+1}\, e^{\sqrt d}
       (d+2\sqrt d+2)^{1+\sqrt d} e^{H(1+\sqrt d)} .
~~~

Indeed $`R`$ is at most $`\sqrt{d+1}`$ times the Euclidean coefficient norm. Consequently $`\log R\le(1+o_\eta(1))\sqrt d\log d`$ as $`d\to\infty`$. By (7a), $`d\le(c/\log2+o(1))(\log n/\log\log n)^2`$ uniformly in this range. Thus $`\log R/\log n\le2\sqrt{c/\log2}+o_\eta(1)`$, with bounded degrees also satisfying the estimate. The leading constant is strictly less than one, so $`dR/n=o_{\eta,c}(1)`$. [Mignotte's one-variable bound quoted by Amoroso and Mignotte, page 2](https://iris.unito.it/retrieve/d319db0a-3c6d-4f6d-ab8e-9ab54916190b/inequa.pdf#page=2)

The polynomial $`P`$ itself now lies in the protected coefficient window. Every other relation there is divisible by it over $`\mathbb Q`$, proving the uniqueness claim and giving coefficient recovery by a finite search. [Basis-cube inequality (4)](../../research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling) · [Binary theta bound](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

For completeness, let $`Z`$ be the real zonotope generated in the power basis by the first $`n`$ columns $`v_i`$ of powers of this root, taking the segments $`[0,v_i]`$. Its first $`d`$ columns form the standard basis. For any integer $`q>2a+1`$ with $`a=\lceil R/2\rceil`$, the native support satisfies

~~~math
     (q-2a-1)^d\mathop{vol} Z\le |qA_n(\alpha)|
                                      \le(q+1)^d\mathop{vol} Z .         \tag{8}
~~~

Indeed every lattice point in $`(q-2a)Z`$ has an integral word on the first $`d`$ positions and a real word of width $`n`$ with coefficients between zero and $`q-2a`$. Their difference is divisible by $`P`$ over the reals since they agree in all the power-basis coordinates. Rounding each coefficient of the real cofactor to an integer gives, after subtraction from the integral word, another integral word with all digits in $`[-a,q-a]`$. A common translation then puts all digits into $`[0,q]`$. To count the lattice points in $`vZ`$ use disjoint fundamental cubes centered at lattice points. The centered translate of $`Z`$ contains the centered unit cube. Thus even for an arbitrary translate of $`vZ`$, the point count times the unit cell volume lies between $`(v-1)^d\mathop{vol}Z`$ and $`(v+1)^d\mathop{vol}Z`$ for $`v\ge1`$. This gives (8). [Integral zonotope rounding estimate](../../research/lehmer-mahler-measure/the-mahler-infimum-from-one-binary-list-in-a-prime-field.md#a-finite-test-and-its-degree-correction)

By (8) at $`q=n,2n`$, the log ratio in base two differs from $`d`$ by $`O(d(R+1)/n)=o_{\eta,c}(1)`$ uniformly under (6). This proves the rounding in (7). The volume is the sum of absolute maximal minors of the power matrix. Its logarithm differs from half the logarithm of the Gram determinant of these rows by between zero and $`\frac12\log\binom nd`$, by the inequalities for the one- and two-norms. The Gram estimate gives $`(n-d)H\le\tfrac12\log\det G_n\le(n-1)H+(d/2)\log n`$. Using $`H\le C_\eta`$ and (8) gives the other estimate of (7). [Gram estimate (4)](the-last-nonzero-frequency-in-a-near-maximal-power-sum.md#real-phases-and-the-volume-of-an-ellipsoid)

For a fixed source with $`H<\eta\log2`$, the norm of any nonzero signed difference in the protected box is at most $`(2n^2)^d e^{(n-1)H}<p`$ eventually. Thus (8) and the Gram bounds give $`|B|=\exp(nH+O_\alpha(\log n))\le p^\eta`$ and $`|2B|/|B|\to2^d`$ at every scalar reduction. This proves the assertion for each fixed unit. A uniform bound on $`g`$ throughout (6) at even one diverging schedule would give a positive gap. The unconditional lower bound there, for $`W\to\infty`$, is

~~~math
       g\ge (9/4-o(1))
         \left(\frac{\log\log(\log_2 W)}{\log(\log_2 W)}\right)^3.
~~~

This follows from the native binary pressure bound at small $`H`$, Louboutin's height estimate, and $`d\le\log_2 W+1/2`$. Bounded degree or log measure bounded below already supplies a constant by the native binary atom inequality. This lower bound still tends to zero. Earlier estimates give a degree cutoff from the size of a single growing-alphabet support, controlled by $`\log p/\log n`$ at this alphabet. The observed doubling ratio in (7) determines the individual integral degree itself. [Earlier growing-alphabet degree and count bound](../../research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md)
