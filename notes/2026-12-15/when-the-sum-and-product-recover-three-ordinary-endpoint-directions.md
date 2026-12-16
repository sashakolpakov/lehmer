# Recovering three ordinary endpoint directions from their sum and product

Let $`p`$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and suppose $`x\in\mathbb F_p^\times`$ has order at least $`n`$. Write $`S`$ for the set of ordinary subset sums of the first $`n`$ powers, $`Y=|S|`$ and $`g=(\log Y)/n`$. All entropies and logarithms use natural units.

At **every prime**, suppose two triples from $`1,x,\ldots,x^{31n}`$ have the same sum and the same product, but are different as unordered multisets of residues. Then $`Y>\exp(n/55)`$. The product test on the exponents is just equality of their sums modulo the order of $`x`$. A second sufficient condition, for different triple sums colliding without the product condition, is given below.

There is also a statement for **all ordinary binary endpoints** on a set of primes of relative density one. For an ordinary word $`W`$ and an integer $`1\le t\le16Y`$, put

~~~math
 U_t(W)=
 \frac{W(x)-t-t^2x}{W(x^{-1})-t-t^2x^{-1}}.
 \tag{1}
~~~

Assign the value one whenever either the numerator or denominator is zero. At all sufficiently large primes of the set, for every eligible $`x`$ with $`Y<e^{n/16}`$ and every such $`t`$, the map

~~~math
            \{u,v,w\}\longmapsto (u+v+w,uvw)
 \tag{2}
~~~

is injective on all unordered triples of values of (1), **including repetitions**. For at least one of these centers $`t`$ the image $`A`$ of all ordinary words has $`|A|\ge Y/8`$. Moreover the same center can retain the entropy of the actual fair word to within $`\log 8`$. Consequently, for every subset $`B\subseteq A`$,

~~~math
 |B+B+B|\,|B\cdot B\cdot B|\ \ge\ \binom{|B|+2}{3}.
 \tag{3}
~~~

For three independent images $`U,V,W`$ at that center, sampled from the original fair binary word law, the corresponding unconditional bound is

~~~math
 H(U+V+W)+H(UVW)\ \ge\
            3H(\text{ordinary endpoint})-3\log8-\log6 .
 \tag{4}
~~~

In particular the test operates on a set of size comparable to $`Y`$. A violation of (2) at even one prescribed center in the window forces $`Y\ge e^{n/16}`$ on these primes. The expansion in (3) concerns the transformed endpoints. It does not itself give a positive exponent for the size of the original set at all multipliers.

## How reflection recovers the missing coefficients

Let $`u_1,\ldots,u_h`$ be nonzero field elements, with $`h<p`$, and denote their elementary symmetric functions by $`e_j`$. Then

~~~math
 e_{h-j}(u_1,\ldots,u_h)
      =e_h(u_1,\ldots,u_h)e_j(u_1^{-1},\ldots,u_h^{-1}).
 \tag{5}
~~~

Write $`b=\lfloor h/2\rfloor`$. If two tuples have the same product and the same sums of powers $`\sum_i u_i^j`$ and $`\sum_i u_i^{-j}`$ for every $`1\le j\le b`$, they agree as multisets. Newton's identities determine the first $`b`$ coefficients from the positive readings and those for the inverse tuple from the negative readings. Equation (5) then determines the whole monic polynomial of the tuple. For triples this requires only the first power on each side.

Let $`\alpha`$ be a root of an irreducible reciprocal unit polynomial marked at $`x`$. In $`\mathbb Q(\alpha)`$ the map $`\sigma:\alpha\mapsto\alpha^{-1}`$ is an automorphism of order at most two. Every nonzero native value $`v/\sigma v`$ goes to its own inverse. If a positive power-sum equality of such ratios lifts to the native field, applying $`\sigma`$ and reducing supplies the negative power-sum equality in the prime field. The product needs to agree **only in the prime field**.

For the first result, suppose $`g\le1/55`$. The elementary support bound excludes $`n\le255`$. For $`n\ge256`$ the fixed-scale inverse theorem provides a reciprocal marked polynomial of degree $`d\le(\log p)/12`$ and log measure $`H<3/160`$. A triple-sum equality has an integral difference polynomial $`F`$ with coefficient one-norm at most six and exponent span at most $`31n`$. The norm of any nonzero value after removing the initial monomial has logarithm at most $`d\log6+31nH<\log p`$: indeed $`(\log p)/n>11/16`$ and $`31(3/160)<(11/16)(1-(\log6)/12)`$. Its vanishing at $`x`$ thus forces native vanishing. Reflect and reduce to get equality of the two sums of inverse powers. Equation (5) proves the result, including tuples with repeated entries. [Fixed-scale degree and measure estimates](erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

More generally, consider powers with exponents in $`[0,T]`$. For the first $`b`$ power sums the norm test is $`d\log(2h)+bT H<\log p`$. Thus the first $`b`$ *positive* power sums and the product recover every unordered $`h`$-tuple under that condition. At any fixed $`C,\epsilon>0`$ with $`\epsilon<\log2`$ and $`T\le Cn`$, this holds on every sequence $`g\to0`$ for all $`h\ge2`$ with $`hg\le 2(\log2-\epsilon)/C`$, eventually. Indeed the simultaneous inverse estimates give $`d/n=O(g/\log(1/g))`$ and $`H\le g+O(\exp(-c/g))`$. The term $`d\log(2h)/n`$ tends to zero. [Simultaneous bounds, equation (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## A four-factor test for any triple collision of powers

For an integer $`i`$ set $`D_i=(1-x^i)(1-x^{-i})=D_{-i}`$. Suppose a nontrivial triple-sum collision occurs on exponents in $`[0,T]`$ with $`T\le31n`$. If **no product of four nonzero chords $`D_i`$ with $`1\le i\le T`$ equals a product of two nonzero chords $`D_j`$ with $`1\le j\le3T`$**, then $`Y>e^{n/55}`$.

To prove this, assume $`g\le1/55`$ and write the two triples as $`a_i=x^{A_i}`$, $`b_i=x^{B_i}`$. They are disjoint after identifying equal residues: one common entry would give an off-diagonal pair collision, already excluded out to $`32n`$ in the fixed-scale theorem. They have respective products $`P,Q`$ with $`P\ne Q`$ by (2)'s cubic reconstruction for powers. Their reciprocal sums agree by the same norm argument. Set $`R=\sum_i b_i^{-1}`$. Subtracting their two monic cubics gives $`(P-Q)(RZ-1)`$. At $`Z=b_j`$, multiply the resulting identity by its analogue on the two inverse tuples. Since $`(b_jR-1)(b_j^{-1}\sum_i b_i-1)=(1+b_k/b_l)(1+b_l/b_k)`$ for the other two indices $`k,l`$, this gives

~~~math
 \prod_{i=1}^3D_{B_j-A_i}
       =D_{\sum_i A_i-\sum_i B_i}\,(4-D_{B_k-B_l}).
 \tag{6}
~~~

Choose the triple on the second side and the index $`j`$ so that $`b_k\ne b_l`$. This is possible since two different constant triples cannot have equal sums when $`p>3`$. Multiply (6) by $`D_{B_k-B_l}`$ and use $`D_i(4-D_i)=D_{2i}`$. All four factors on the left are nonzero. On the right the two indices have absolute value at most $`3T`$ and $`2T`$, respectively. This gives the stated test with repetitions allowed among chord factors.

## Simultaneous prime transfer for the original words

The higher-arity form of (2) uses $`\lfloor h/2\rfloor`$ positive readings and one product. There is one density-one set of primes on which, for every fixed $`\epsilon>0`$, all sufficiently large eligible inputs with $`Y<e^{n/16}`$ satisfy the following. Simultaneously for all $`t`$ in (1) and integers $`h\ge2`$ with

~~~math
                (2h+1)\log(16Y)\le(1-\epsilon)\log p ,
 \tag{7}
~~~

the first $`\lfloor h/2\rfloor`$ positive power sums and the product determine the multiset of the $`h`$ directions. For $`h=3`$, the entire indicated support range meets (7), for example with $`\epsilon=1/4`$ at large $`n`$.

Here are the prime exclusions. On $`X=2^{n-1}<p<2X`$ the fixed-cutoff inverse theorem supplies a reciprocal marked polynomial of degree below $`n`$ and log measure below $`7/25`$ for each input in this range. There are $`\exp(O(n/\log n))`$ such labels. Fix one root $`\alpha`$ for each polynomial. All reductions of this abstract root to scalar roots are covered by deleting rational prime divisors of its nonzero integral norms. [Fixed-cutoff inverse theorem and catalogue size](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime)

Take $`\eta_n=1/\sqrt{\log n}`$ and $`h\le2n/\log n`$. Since $`Y\ge n`$, this upper bound includes (7) eventually. Put $`B_h=X^{(1-2\eta_n)/(2h+1)}`$. Stop each label at the first prefix whose native endpoint count exceeds $`B_h`$, or at width $`n`$ if it never exceeds $`B_h`$. The stopped set has size at most $`2B_h`$, since each added bit at most doubles the support. Delete primes dividing nonzero differences of these endpoints. For every integer $`t\le16B_h`$ let $`v=z-t-t^2\alpha`$ at each stopped endpoint $`z`$. Include the constant direction one as a separate symbol. For every pair of $`h`$-tuples of symbols and each $`1\le j\le\lfloor h/2\rfloor`$, clear denominators in the difference of their $`j`$th power sums for the ratios $`v/\sigma v`$. Use numerator and denominator one for the constant symbol. Delete the prime divisors of every nonzero resulting algebraic integer. This can be done even when a cleared denominator vanishes, since only tuples with nonzero modular denominators need the implication.

All of these norm logarithms are $`n^{O(1)}`$. At an embedding, the logarithm of $`\max(1,|z|,|\sigma z|,|t+t^2\alpha|,|t+t^2\alpha^{-1}|)`$ is $`O(n+\log n)`$: the degree is below $`n`$, the unit and its inverse each have house at most $`e^{7/25}`$, and $`t\le16B_h\le16X`$. The cleared expressions have at most $`2h`$ summands, each of degree $`2hj`$ in numerator and denominator values. Thus even summing over embeddings costs only a polynomial in $`n`$. The total number of excluded primes across all arities and labels is bounded by

~~~math
 \exp(O(n/\log n))\,n^{O(1)}
 \max_{2\le h\le 2n/\log n}(17B_h)(2B_h+1)^{2h}
 \ \le\ X^{1-2\eta_n}\exp(O(n/\log n))=o(X/\log X).
~~~

This gives relative density one after summing dyads. At a surviving prime, (7) implies $`Y\le B_h`$ eventually. Injectivity on the stopped set rules out a crossing, since every smaller-width modular image is contained in the final modular image. Every original endpoint therefore has a unique native value, and its inverse reading is the reduction of the conjugate of that value. For valid modular ratios the native numerator and denominator are nonzero. Any equality of the positive power sums lifts, reflects and reduces, while the direction one is fixed by reflection. Equation (5) finishes the proof. [Stopping argument for full binary endpoint sets](one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve)

There is an all-prime version of this transfer for sparse endpoints and fixed rationally specified centers. If all input words use at most $`k`$ sites, set $`D=2+k+t+t^2`$. After denominator clearing, a $`j`$th power-sum test is an integral Laurent polynomial of span at most $`4hjn`$ and coefficient one-norm at most $`2h D^{2hj}`$. The constant symbol also obeys these bounds. Hence the same reconstruction works at every sufficiently slow eligible prime whenever $`d\log(2h D^{2hb})+4hbnH<\log p`$ for a marked reciprocal label as above. For any fixed arity, site bound and center, it holds for all sufficiently small $`g`$ by the simultaneous inverse estimates. This includes the center zero when all nonzero directions are formed with $`W(x)/W(x^{-1})`$.

## Retaining the size and entropy at one center

Use one pair $`(s,s')=(W(x),W(x^{-1}))`$ for each distinct endpoint $`s`$. The transfer shows this pair is independent of its representing word. At large primes in the stated support range $`16Y<p`$. The candidate centers $`(t+t^2x,t+t^2x^{-1})`$ are the image of $`(t,t^2)`$ by an invertible linear map, since $`x\ne x^{-1}`$. A line contains at most two of them. For each center, first keep the full projective direction of each endpoint pair, reserving a separate symbol if the point equals the center. Two distinct points give the same direction only if the center is on their common line.

For any fixed probability law on the endpoint pairs, the entropy lost in taking this direction is at most the mean logarithm of the size of the resulting fiber. For any one point, its average fiber size over $`J=16Y`$ centers is at most $`1+2(Y-1)/J`$, by counting the other points on the same line. Concavity of the logarithm bounds the mean entropy loss, averaged over the centers, by $`\log(9/8)`$. Apply this both to the uniform law on endpoints and to the actual fair word law. At one center the sum of the two losses is at most $`2\log(9/8)`$. Mapping zero, infinity and the coincident-point symbol to one as in (1) merges at most four symbols altogether and costs at most $`\log4`$ in each entropy. Thus the entropy loss for each law is at most $`2\log(9/8)+\log4<\log8`$. The uniform law gives the image size assertion. The same proof works for any other prescribed endpoint law in place of the fair word law.

Finally (2) counts exactly $`\binom{|B|+2}{3}`$ joint outputs on $`B`$. For independent samples the joint output entropy is at least three times the input entropy minus $`\log6`$, since an unordered triple has at most six orderings. Subadditivity gives (4). More generally under (7) the product and the first $`\lfloor h/2\rfloor`$ sums of powers have joint entropy at least $`hH(U)-\log(h!)`$ for independent samples from any law of the directions. No marginal independence of these readings is required.
