# Erasing binary positions to separate the two halves of an ordinary sum

Let $`A_j(x)`$ be the set of sums of subsets of $`1,x,\ldots,x^{j-1}`$ in a prime field. Consider the map adding the two endpoint values of the first and last $`n`$ sites in a word of length $`2n`$. We count each pair of endpoint values once, regardless of how many binary words give it. Let $`e_n(x)`$ be the smallest number of sites one must delete to make this addition injective on the remaining endpoint sets. Let $`g_n(x)`$ be the corresponding minimum when only the last $`t`$ positions of the first half may be deleted. Both numbers are at most $`n`$.

At each fixed $`n`$, minimize $`|A_{2n}(x)|`$ over primes $`p>(2n)^{2n-1}`$ and multipliers of order greater than $`8n^2`$. Among the minimizers let $`E_n`$ and $`G_n`$ be the least $`e_n(x)`$ and $`g_n(x)`$, respectively. They are finite, computable integers. If there is no uniform positive exponential growth rate for ordinary geometric subset sums, then already on the dyadic grid

~~~math
 \limsup_{n=2^k\to\infty}\frac{E_n(\ln n)^4}{n(\ln\ln n)^3}\ge\frac{27}{2}.
~~~

In particular, proving $`E_n\le Cn/(\ln n)^4`$ on the dyadic grid, with any absolute $`C`$, would suffice for positive growth. Deletions may be chosen independently at every width. On the class of units of stable degree at most 55, the contiguous deletion count of the actual minimizers is $`(8/\ln\tau)\ln n+O(1)`$, where $`\tau=1.176280818\ldots`$ is the degree-ten Salem number. Here an arbitrary deletion pattern still needs at least $`8\log_2 n-O(1)`$ sites.

## What a deletion certificate gives at one prime

Write $`b_j`$ for the least ordinary $`j`$-site cardinality over nontorsion algebraic units. This equals the finite-cyclic minimum at width $`j`$ with the prime and order cutoffs above adjusted to that width. Indeed every eligible marked prime gives the labeled partition of the binary words at a nontorsion unit, and every such partition occurs at infinitely many eligible primes. Deletion and injectivity at each cut are properties of that labeled partition. Thus one can compute $`E_n,G_n`$ by enumerating the noncyclotomic factors of the nonzero ternary signed differences through degree $`2n-1`$ and including one collision-free partition. Alternatively choose one prime splitting every such unit polynomial, avoiding the finitely many nonzero resultants with signed differences and with $`T^j-1`$ for $`1\le j\le8n^2`$. Take it sufficiently large for the prime cutoff and to possess an eligible multiplier giving the collision-free partition. The finite exclusions and splitting conditions are effective. [Equality of the prime-field minima and the exact labeled partitions](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

Deleting $`t`$ sites from a half reduces its endpoint count by at most $`2^t`$. At a minimizing mark each unaltered half has at least $`b_n`$ endpoints. Injectivity after the optimal deletions gives

~~~math
 b_{2n}\ge 2^{-E_n}b_n^2,\qquad
 a_n-a_{2n}\le\frac{E_n\ln 2}{2n},\qquad a_n=\frac{\ln b_n}{n}.
~~~

The first difference is nonnegative by concatenation at an $`n`$-site minimizing unit. The sequence $`a_n`$ tends to the unrestricted ordinary support exponent $`h`$: for each unit concatenation gives a limit equal to the infimum of its normalized counts, and then one takes the infimum over units. Positivity of $`h`$ is equivalent to the uniform growth conjecture. [Finite-field and algebraic growth exponents](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md)

Put $`v(n)=(\ln\ln n/\ln n)^3`$. One has $`a_n\ge(9/4-o(1))v(n)`$. To verify it on any sequence where $`a_n\to0`$, a minimizing unit of degree $`d`$ has $`d<n`$, since its first $`d`$ powers are independent. Its log measure $`H`$ tends to zero by the two-group theta bound, which gives a fixed positive rate whenever $`H`$ stays above a positive constant. At small $`H`$ the ordinary bound $`\ln |A_n|/n\ge H(1-C_1e^{-c_1/H})`$ applies, uniformly at every width. Louboutin's height bound gives $`H\ge(9/4-o(1))v(n)`$ here: the degree tends to infinity and $`v(d)`$ eventually decreases. [Uniform binary count, (4)](a-two-width-support-test-for-geometric-subset-sums.md#the-exponential-error-in-the-native-support-estimate) · [Two-group bound](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder) · [Louboutin's estimate as stated by Voutier, p. 2](https://arxiv.org/pdf/1211.3110#page=2)

Telescope $`a_n-h`$ along the dyadic widths. The sum of $`v(2^in)/\ln(2^in)`$ over $`i\ge0`$ is asymptotic to $`v(n)/(3\ln2)`$ by integral comparison with $`(\ln y)^3/y^4`$ on the grid $`y=\ln n+i\ln2`$. If the stated limsup of the deletion count were below $`27/2`$, the two inequalities for $`a_n`$ would then contradict $`h=0`$. More concretely, an explicit bound $`E_n\le Cn/(\ln n)^4`$ at all dyadic $`n`$ beyond a specified onset gives

~~~math
 h\ge a_n-\frac{C\ln 2}{2}\left(\frac1{(\ln n)^4}+\frac1{3\ln2\,(\ln n)^3}\right).
~~~

Computing $`b_n`$ at successive dyadic widths eventually certifies a positive right side under this hypothesis, since the unconditional floor has the extra factor $`(\ln\ln n)^3`$. The conjecture remains open for the unrestricted minimizing marks.

## Exact size of the ambiguity across an interval of blank sites

For a fixed nontorsion unit $`\alpha`$ let $`H=\ln M(\alpha)>0`$, let $`d`$ be its degree, and let $`u`$ count its conjugates of modulus one. Write $`Y_n=|A_n(\alpha)|`$. Form the sum of two $`n`$-site endpoint values with $`g\ge0`$ blank sites between the blocks. A fiber is the set of distinct pairs $`(a,b)\in A_n^2`$ with the same value of $`a+\alpha^{n+g}b`$. At every unit, all these fibers have size at most $`(1+2T^{1/d})^d`$, where

~~~math
 T=e^{-(g+1)H}\prod_{\rho}\sum_{j=0}^{n-1}\min(|\rho|,|\rho|^{-1})^j.
~~~

If $`T<1`$, every fiber has at most one member. Indeed set $`s_i=\sum_{j<n}|\rho_i|^j`$ and $`R_i=s_i\min(1,|\rho_i|^{n+g})`$. For expanding coordinates use the difference of the first blocks; for contracting coordinates use the equality with minus the difference of the shifted second blocks. Thus differences of first endpoints in a fiber lie in the box of radii $`R_i`$. Its product of embedding radii is $`T`$, since the product of the contracting moduli is $`e^{-H}`$. A nonzero difference has nonzero integer norm, so in the box gauge distinct points are separated by at least $`T^{-1/d}`$. Packing translates of half the separation box in a translate of the enlarged box proves the first assertion, including complex places counted twice. The same upper bound applies to shorter blocks of length at most $`n`$ with a gap of at least $`g`$: shift the left block down so its last place has index $`-1`$ and use the past and future expansions relative to the gap. Equivalently pad both blocks at their outer ends.

Suppose the native support satisfies $`Y_n\asymp_\alpha e^{nH}(1+n)^u`$. This holds in particular for every Salem number with $`3H\le\ln2`$, including $`\tau`$. More generally the full-volume condition follows when the expanding attractor at a stride of at least three has interior. For each fixed unit the formula for $`T`$ gives $`T\asymp_\alpha e^{-gH}(1+n)^u`$ by summing geometric series off the unit circle. On the other hand the average multiplicity is $`Y_n^2/|A_n+\alpha^{n+g}A_n|\ge Y_n^2/Y_{2n+g}`$. For $`g\le n`$ this is $`\gg_\alpha e^{-gH}(1+n)^u`$, and for $`g>n`$ the latter expression stays bounded. Combining both bounds gives, uniformly in all $`g,n`$,

~~~math
 \frac{Y_n^2}{|A_n+\alpha^{n+g}A_n|}
 \ \asymp_\alpha\ \max_z |\{(a,b)\in A_n^2:a+\alpha^{n+g}b=z\}|
 \ \asymp_\alpha\ 1+(1+n)^u e^{-gH}.
~~~

The product bound $`T<1`$ proves injectivity for every $`g>(u/H)\ln(1+n)+C_\alpha`$. The lower bound on the average proves a collision for every nonnegative $`g<(u/H)\ln(1+n)-C_\alpha`$. The location of the first injective gap is therefore $`(u/H)\ln(1+n)+O_\alpha(1)`$. [Volume bound for the original binary alphabet and the expanding-attractor criterion](../2026-12-12/binary-volume-with-several-expanding-and-neutral-conjugates.md)

At any sufficiently large reducing prime, use $`n=\lceil\log_2p\rceil`$. For fixed $`\eta>0`$ and $`(2+g/n)H\le\ln2-\eta`$, the labeled partition on the two blocks agrees with the native one. A signed difference of length at most $`2n+g`$ has norm bounded in modulus by $`(2n+g)^d e^{(2n+g)H}<p`$, so any difference divisible by the reducing prime has norm zero. This gives the same threshold for ordinary modular sums at the natural prime width when $`2H<\ln2`$. In particular it applies at every sufficiently large prime admitting a root of the degree-ten polynomial and to every such root.

## Consecutive and arbitrary deletions at a fixed total width

Keep the second half at its original position and delete $`t`$ sites at the end of the first. The upper bound for two blocks of length at most $`n`$ shows $`g_n(\alpha)\le (u/H)\ln(1+n)+O_\alpha(1)`$. For $`t\le n/2`$ the average multiplicity is at least $`Y_{n-t}Y_n/Y_{2n}\gg_\alpha e^{-tH}(1+n)^u`$. This gives the matching lower bound, since every $`t`$ below the claimed threshold is eventually at most $`n/2`$. For arbitrary deletions injectivity requires $`2^{e_n(\alpha)}\ge Y_n^2/Y_{2n}\gg_\alpha(1+n)^u`$. Thus

~~~math
 u\log_2(1+n)-O_\alpha(1)\le e_n(\alpha)\le g_n(\alpha)
                    =\frac{u}{H}\ln(1+n)+O_\alpha(1).
~~~

On the class of units of stable degree at most 55, the only minimizing classes at width $`2n\ge6000`$ are $`\tau`$ up to sign, inversion and conjugacy. Negating the radix amounts to complementing alternating digits and translating the sum, which preserves the deletion tests. Inverting reverses the word; the preceding two-block estimates also apply with the halves interchanged. Here $`u=8`$ and $`H=\ln\tau`$. This proves the stated logarithmic deletion bounds at the actual extremizers of this infinite class. [Ordinary minimum through stable degree 55](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md)

The estimate also describes growing degrees. Fix a unit $`\beta`$ satisfying the full-volume hypothesis with invariants $`u,H`$. For every $`k`$ for which $`P_\beta(T^k)`$ is irreducible and every root $`\alpha`$ of this polynomial, splitting positions modulo $`k`$ makes the endpoint map a direct sum of $`k`$ maps at conjugates of $`\beta`$. Put $`q=\lfloor n/k\rfloor`$. In each lane the two halves have lengths $`q`$ or $`q+1`$. The number of deleted sites of a contiguous central interval of length $`t`$ is $`\lfloor t/k\rfloor`$ or $`\lceil t/k\rceil`$ in each lane. Injectivity holds exactly when it holds in every lane. Uniformly in $`n,k`$,

~~~math
 uk\log_2(1+n/k)-O_\beta(k)\le e_n(\alpha)\le g_n(\alpha)
             =\frac{uk}{H}\ln(1+n/k)+O_\beta(k).
~~~

Indeed the individual central gaps exceeding $`(u/H)\ln(1+q)+C_\beta`$ all pass by the norm bound. A lane gap below $`(u/H)\ln(1+q)-C_\beta`$ fails by the lower bound for its average multiplicity, since the remaining first length is $`q-O_\beta(\ln(1+q))`$ or larger. These implications give the formula when $`q`$ is large. Bounded $`q`$ is covered by increasing the constant because $`g_n\le n`$. For arbitrary deletions, at each lane one needs $`u\log_2(1+q)-O_\beta(1)`$ sites by the undeleted average and the factor of two per deleted bit; adding over the lanes proves the first inequality. The implied constants depend only on the fixed starting unit, including when $`k`$ grows with $`n`$.

## An exact deletion count in unbounded degree

Let $`\phi=(1+\sqrt5)/2`$. For every $`k\ge1`$ and every $`n\ge3k`$ there is an exact identity

~~~math
              e_n(\phi^{1/k})=g_n(\phi^{1/k})=2k.
~~~

First consider two blocks of arbitrary finite lengths at $`\phi`$, normalizing the last position of the left block to exponent $`-1`$ and the first position of the right block to exponent $`g`$. A difference shared by their endpoint sets is some $`s=a+b\phi`$ with integers $`a,b`$. Its real absolute value is strictly below $`\sum_{j\ge1}\phi^{-j}=\phi`$. At $`\phi'=-1/\phi`$ its conjugate satisfies $`|s'|<\phi^{2-g}`$ by summing the future powers. For $`g=0`$ these two open bounds allow only $`s=0,\pm1,\pm(\phi-1)`$. Indeed $`|b|< (\phi+\phi^2)/\sqrt5<2`$. For $`b=1`$ the real bound gives $`a<0`$ and the conjugate bound gives $`a>-2`$, so $`a=-1`$. Negation covers $`b=-1`$. The possibilities for $`b=0`$ follow immediately. A gap of one excludes $`\pm(\phi-1)`$ because their conjugate has absolute value $`\phi`$. A gap of two excludes $`\pm1`$ as well. Conversely, with at least two surviving positions in each block, a gap of one admits the nonzero carry $`1=\phi^{-1}+\phi^{-2}=\phi(\phi-1)`$.

At a boundary with at least three sites on each side, two translates of the relation $`1+\phi=\phi^2`$ cross it. Their supports are the final two left sites and first right site, and the final left site and first two right sites. Each equality changes both subtotals. To destroy both by a single deletion one must erase the final left or first right site. This creates a one-site gap with at least two sites still present on each side, and the displayed carry gives another equality. Any successful deletion therefore needs at least two sites, and deleting the final two left sites succeeds.

For $`\alpha=\phi^{1/k}`$, the $`k`$ lanes are independent over $`K=\mathbb Q(\sqrt5)`$. To see this without assuming irreducibility, each unit of $`K`$ is $`\pm\phi^j`$: a unit of positive value strictly between one and $`\phi`$ would have integral trace in $`(2,\sqrt5)`$ in norm one or $`(0,1)`$ in norm minus one. Division by a suitable power of $`\phi`$ gives the assertion. Write $`l=[K(\alpha):K]`$. The norm of $`\alpha`$ to $`K`$ is a unit whose $`k`$th power is $`\phi^l`$. Taking absolute values at the real place gives $`k\mid l`$, and $`l\le k`$, so $`l=k`$. Every lane has at least three sites on both sides. The lower bound of two deletions applies independently in each lane. Deleting the final $`2k`$ consecutive left sites gives each lane a gap of two and makes all endpoint additions injective.

This equality transfers to every prime admitting a root of $`T^{2k}-T^k-1`$ when $`p>(2n)^{2k}\phi^{2n}`$. The resultant bound then preserves the entire binary partition at width $`2n`$. In particular one can take $`2n`$ to be the largest even integer below $`\log_2 p`$ for each fixed $`k`$ and all sufficiently large such primes. For arbitrary $`k`$ and two-block lengths with a two-site gap in every lane, the same norm argument at $`\phi`$ separates the earliest block from all later positions. Consequently any number of independent ordinary packets separated by $`2k`$ blank sites adds injectively at this radix.

## Positive ordinary growth from a relation beyond the word

At **every prime**, put $`n=\lceil\log_2p\rceil`$ and assume $`\mathop{\mathrm{ord}}_p(x)\ge n`$. If there is a nonzero integral relation $`F(x)=0\bmod p`$ with exponent span at most $`32n`$ and sum of absolute coefficients at most four, then

~~~math
                          |A_n(x)|>\exp(n/55).
~~~

The relation can occur well beyond the digits being counted. For example, a nontrivial equality of two pair sums among $`1,x,\ldots,x^{32n}`$ suffices. In particular the estimate holds if $`x^{2k}=x^k+1`$ for any $`1\le k\le16n`$. The previous all-prime short-relation theorem tests the same coefficient cost inside the original word. A density-one theorem also treats sparse collisions at general powered marks. [Short-relation test within the word](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md) · [Density-one theorem at powered marks](../2026-12-11/when-one-sparse-collision-at-an-integer-power-forces-original-binary-growth.md)

Put $`v=\ln|A_n(x)|/n`$. For $`n\le255`$ adding each nonzero direction gains at least one residue until saturation, so $`v>1/55`$. For $`n\ge256`$ assume $`v\le1/55`$. The fixed-scale inverse theorem supplies a monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$, degree $`d\le(\ln p)/12`$ and $`v\ge(1-e^{-2H})/2-10^{-7}`$, where $`H=\ln M(P)`$. The degree bound follows from the codimension of the consecutive relation spaces in that proof. Consequently $`H<3/160`$, since $`1-e^{-3/80}\ge3/80-(3/80)^2/2>2/55+2\cdot10^{-7}`$. [Degree, marked polynomial and native growth estimate](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations)

Remove the initial monomial from $`F`$. If $`P`$ does not divide it, then the absolute integral resultant is a positive multiple of $`p`$ and is at most $`4^d e^{32nH}`$. But $`\ln4/12<7/60`$, $`32H<3/5`$ and $`\ln(p)/n>(1-1/n)\ln2>11/16`$ for $`n\ge256`$. These give $`d\ln4+32nH<\ln p`$. Therefore $`P`$ divides $`F`$. Such a $`P`$ is reciprocal by Smyth's bound. No reciprocal nontorsion root supports a relation of this cost. For cost four with four distinct signed terms, split it into two binomials and multiply the equalities at the root and its inverse. This equates the sums of opposite powers at the two gaps, up to sign, forcing equal gaps and giving only cyclotomic factors. The cases of three or fewer distinct terms, including coefficient magnitudes $`2,1,1`$, satisfy the same exclusion. [Proof for every coefficient pattern of cost at most four](a-short-relation-test-for-exponential-subset-growth-at-every-prime.md)

There is also a width-and-height criterion allowing arbitrary coefficient patterns. Fix an integer $`s\ge1`$. Along any sequence of eligible prime marks with $`v\to0`$, the following holds **simultaneously** for every integer $`k\ge1`$ and every integral $`Q`$ of degree $`j`$ with $`1\le j\le s`$ and $`Q(x^k)=0\bmod p`$:

~~~math
 v\max\!\left(\frac{jk}{n},\frac{\ln\|Q\|_1}{\ln(1/v)}\right)
                     \ge\ln2-o(1).
~~~

In particular, for every fixed nonconstant $`Q`$ of degree $`s`$ and every fixed $`C>0`$, some $`c_{Q,C}>0`$ satisfies $`|A_n(x)|\ge e^{c_{Q,C}n}`$ at **all** sufficiently large eligible primes with $`Q(x^k)=0`$ for some $`1\le k\le Cn`$. The same assertion is uniform over fixed bounds on degree and coefficient norm. More quantitatively, at $`v\to0`$ for a fixed polynomial one must have $`kv/n\ge(\ln2)/s-o(1)`$. No exact lift of the full word to a selected $`k`$th root is assumed. The golden example above has the explicit exponent $`1/55`$ up to stride $`16n`$.

For the proof use the all-prime inverse with the simultaneous degree and measure estimate, taking its parameter $`A=3`$. There is a single marked nontorsion unit polynomial $`P`$ with $`d=\deg P`$, $`H=\ln M(P)`$ and

~~~math
             H+(d/n)L\le v+C_0v^3,\qquad
             L=\ln(1/v)-\ln\ln(1/v)-C_0.
~~~

If a root $`\alpha`$ of $`P`$ satisfied $`Q(\alpha^k)=0`$, the field $`K=\mathbb Q(\alpha^k)`$ would have degree at most $`s`$. In $`K`$ the relative norm $`\gamma=N_{\mathbb Q(\alpha)/K}(\alpha)`$ is a nontorsion unit, since $`\gamma^k=(\alpha^k)^{[\mathbb Q(\alpha):K]}`$. Over each embedding of $`K`$ all conjugates of $`\alpha`$ have the same modulus, giving $`M(\gamma)^{[K:\mathbb Q(\gamma)]}=M(\alpha)`$. For $`s=1`$ no such unit exists. For $`s\ge2`$ the nontorsion units through degree $`s`$ have a positive minimum log measure. Either way the divisibility is impossible once $`v`$ is sufficiently small in terms of $`s`$. The resultant of $`P`$ and $`Q(T^k)`$ is therefore a nonzero integer divisible by $`p`$. Its log magnitude is at most $`d\ln\|Q\|_1+jkH`$. Dividing by $`n`$ and using the simultaneous inverse bound shows

~~~math
 \frac{\ln p}{n}\le (v+C_0v^3)
      \max\!\left(\frac{\ln\|Q\|_1}{L},\frac{jk}{n}\right).
~~~

Here $`L/\ln(1/v)\to1`$ and $`(\ln p)/n\to\ln2`$. All errors are independent of the choice of $`Q,k`$ at this mark. This proves the asserted inequality and the positive rates. [All-prime inverse, (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

In the cost-four case the same inverse controls the entire distance to the first collision. Let $`R`$ be the least span of a nonzero integral polynomial of coefficient one-norm at most four that vanishes at $`x`$. This is finite since $`T^{\mathrm{ord}_p(x)}-1`$ qualifies. Along any sequence with $`v\to0`$, the marked polynomial is eventually reciprocal and cannot divide any such return. Its resultant therefore gives $`\ln p\le d\ln4+RH`$. The inverse bound makes $`d/n=o(1)`$ and $`H\le v+O(v^3)`$, hence

~~~math
                     \liminf \frac{vR}{n}\ge\ln2.
~~~

Thus through any exponent $`(\ln2-\epsilon)n/v`$ with fixed $`0<\epsilon<\ln2`$, all unordered pair sums of these powers are distinct eventually, allowing repeated indices within a pair. In particular, for every fixed $`C`$ a nontrivial pair-sum equality through exponent $`Cn`$ forces a uniform positive ordinary growth rate over all eligible primes; the earlier explicit value applies at $`C=32`$.
