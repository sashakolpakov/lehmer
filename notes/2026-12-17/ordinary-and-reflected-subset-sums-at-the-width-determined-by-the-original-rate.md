# Ordinary and reflected subset sums at the width determined by the original rate

Let $`S_j(z)`$ consist of the sums of subsets of $`1,z,\ldots,z^{j-1}`$ and write $`Y_j(z)=|S_j(z)|`$. At a prime $`p`$ put $`n=\lceil\log_2 p\rceil`$ and $`g=(\ln Y_n(x))/n`$ for the original multiplier $`x\in\mathbb F_p^\times`$. In an odd window of width $`2m+1`$, take the middle site and exactly one site from each pair at equal distances from the middle. The set of distinct ordinary sums obtained is

~~~math
 A_m(x)=\left\{x^m+\sum_{i=1}^m
       \big(\epsilon_i x^{m+i}+(1-\epsilon_i)x^{m-i}\big):
                       \epsilon_i\in\{0,1\}\right\}.
~~~

Call an unordered pair from $`A_m(x)`$ unique if its product is represented by exactly one unordered pair of endpoints, allowing equal entries. The count is over distinct endpoints.

**Theorem.** Suppose nontorsion algebraic units have logarithmic Mahler measure arbitrarily close to zero. Fix $`0<\eta<1`$, $`a>0`$ and a proposed original growth exponent $`s>0`$. A positive proportion of primes in every sufficiently large dyad have a square multiplier $`x`$ with $`a\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$ and $`g<s`$ satisfying the following conditions simultaneously. There are integer widths $`2m+1`$ and $`\ell`$ with

~~~math
 \left|\frac{(2m+1)g}{\ln p}-1\right|<\eta,\qquad
 \left|\frac{\ell g}{\ln p}-1\right|<\eta .
~~~

At least a fraction $`1-\eta`$ of the unordered pairs from $`A_m(x)`$ are unique, and

~~~math
 |A_m(x)|\gg_\eta\sqrt{p/\ln p},\qquad
 |A_m(x)A_m(x)|\gg_\eta p/\ln p,\qquad
 Y_\ell(x)\gg_\eta p/\ln p .
~~~

The constants in these three inequalities depend only on $`\eta`$. The proportion of primes and the start of the assertion may depend on the chosen unit. Thus proving any positive lower bound for the **original** $`g`$ on a density-one set of primes, even just for marks with the displayed order and properties, gives a uniform positive Mahler gap. All longer-word tests use the same multiplier as the original count. The asserted uniform lower bound on this restricted class remains open. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

**The whole ordinary support curve.** For the same marks one has $`Y_0(x)=1`$ and, uniformly over all integer widths,

~~~math
 \sup_{j\ge0}\left|\frac{\ln Y_j(x)}{\ln p}-
                  \min\!\left(\frac{jg}{\ln p},1\right)\right|
       \longrightarrow0,\qquad
              Y_{\lceil(1+\eta/2)\ln p/g\rceil}(x)=p .
~~~

The limit is taken through these marks as $`X\to\infty`$ with the source fixed. Thus the rate measured at the original width determines the normalized log support throughout the approach to full coverage.

## Complementary choices over a number field

Choose a nontorsion unit $`\gamma`$ of sufficiently small logarithmic measure and put $`K=\mathbb Q(\gamma)`$, $`\beta=\gamma^2`$, $`E=\mathbb Q(\beta)`$, $`d=[K:\mathbb Q]`$, and $`H=\ln M(\beta)`$. Put $`H_K=[K:E]H=2\ln M(\gamma)`$, so $`H\le H_K\le2H`$. Small measure makes $`\beta`$ reciprocal by Smyth's theorem. Then $`\iota(\beta)=\beta^{-1}`$ defines an involution of $`E`$. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Write $`h=\lim_{j\to\infty}(\ln Y_j(\beta))/j`$. This limit exists by subadditivity, since a word is the sum of its first block and a fixed multiple of its second block. Every native sum is an algebraic integer in a box with embedding radii $`j\max(1,|\sigma\beta|)^{j-1}`$. Counting points of the integer lattice of $`E`$ gives $`Y_j(\beta)\ll_\beta j^{[E:\mathbb Q]}e^{jH}`$. Indeed all radii are at least one, so enlarging this box by a fixed fundamental domain increases its volume by a bounded factor. The finite-word atom estimate gives $`Y_j(\beta)\ge e^{jI(H)}`$, with $`I(H)=H+O(H^2)`$ at zero. Thus $`0<I(H)\le h\le H`$ and $`H/h\to1`$ as $`H\to0`$. [Finite-word atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The cardinality of $`A_m(\beta)`$ is the size of the image of $`\beta S_m(\beta)`$ under $`u\mapsto u-\iota u`$. This follows by dividing the defining words by $`\beta^m`$ and subtracting the common term $`1+\sum_{i=1}^m\beta^{-i}`$. Two values in the same fiber differ by an algebraic integer fixed by $`\iota`$. At each embedding this difference can be written using the signed sites $`\beta,\ldots,\beta^m`$ or, using the same coefficients, $`\beta^{-1},\ldots,\beta^{-m}`$. One of these two bases has modulus at most one. Consequently the differences all lie in a box of radius $`m`$ at each embedding, containing $`O_\beta((1+m)^{[E:\mathbb Q]})`$ algebraic integers. This polynomial fiber bound gives

~~~math
                   \lim_{m\to\infty}\frac{\ln|A_m(\beta)|}{m}=h .
~~~

The successive cardinalities are nondecreasing and increase by a factor at most two, since the sets of differences are subset sums of the first $`m`$ steps $`\beta^i-\beta^{-i}`$. [Related packing for traces of ordinary sums](../../research/lehmer-mahler-measure/binary-subset-sums-of-the-reciprocal-trace-powers.md#how-many-native-sums-have-one-trace)

Each $`z\in\beta^{-m}A_m(\beta)`$ has the same trace $`T=z+\iota z=2+\sum_{i=1}^m(\beta^i+\beta^{-i})`$. This trace is nonzero, since $`\beta^m(\beta-1)T=(\beta^m+1)(\beta^{m+1}-1)`$. If $`z_1z_2=z_3z_4`$, applying the involution gives $`(T-z_1)(T-z_2)=(T-z_3)(T-z_4)`$. Expansion gives equality of the two sums as well as the products. Thus the unordered pairs coincide, being the root multisets of the same quadratic. Scaling back by $`\beta^m`$ preserves this property. It follows that the $`B=|A_m(\beta)|(|A_m(\beta)|+1)/2`$ native products are distinct.

## Two thresholds in one prime dyad

Take $`X`$ large and put $`b=\min(\eta,1/2)/100`$. Take the first $`m`$ with $`|A_m(\beta)|\ge V=b\sqrt{X/\ln X}`$, and the first $`\ell`$ with $`Y_\ell(\beta)\ge U=bX/\ln X`$. Both first crossings exist and overshoot by a factor at most two. Hence $`V\le|A_m(\beta)|\le2V`$ and $`U\le Y_\ell(\beta)\le2U`$. From the logarithmic limits,

~~~math
                    m\sim\frac{\ln X}{2h},\qquad
                    \ell\sim\frac{\ln X}{h}
~~~

as $`X\to\infty`$ for the fixed source.

Count degree-one prime ideals of $`K`$ over $`X<p\le2X`$ with weight $`\ln p`$. Their total weight is $`(1+o_K(1))X`$ by the prime ideal theorem, since prime ideals of residue degree greater than one and prime powers contribute $`o_K(X)`$ at this scale. For a nonzero algebraic integer, the sum of the weights of ideals dividing it is at most the logarithm of its absolute norm. In particular, for a nonzero $`F(\beta)`$ with integral polynomial $`F`$ the cost is at most $`d\ln\|F\|_1+(\deg F)H_K`$. [Degree-one prime ideal count and norm sieve](reversing-local-powers-in-simultaneous-ordinary-subset-sum-tests.md)

The difference of two distinct native pair products is nonzero. It is represented by a polynomial of degree at most $`4m`$ and coefficient norm at most $`2(2m+1)^2`$. Its log norm is therefore at most $`4mH_K+O_K(\ln(2m+1))`$. For sufficiently small $`H`$, this is at most $`5\ln X`$ for all sufficiently large $`X`$, since $`2H_K/h\le4H/h`$. Similarly any difference between distinct ordinary endpoints at width $`\ell`$ has log norm at most $`\ell H_K+d\ln(2\ell)\le3\ln X`$.

If more than $`\eta B`$ native product labels share their modular value with another label, there are more than $`\eta B/2`$ colliding unordered pairs of *labels*. Summing the norm bound over all label pairs and dividing by this incidence threshold gives bad weight at most $`5 B\ln X/\eta`$. For large $`X`$, $`B\le3V^2`$, so this costs at most $`15b^2X/\eta`$. On each remaining ideal, at least $`(1-\eta)B`$ distinct residues each have a unique native product label above them. Each gives a different unordered pair of modular endpoints whose product has no second modular representation. Indeed any second unordered pair of endpoints can be lifted to a second native label. The number of modular pairs is at most $`B`$, so the fraction of unique pairs is at least $`1-\eta`$. The lower bound for $`|A_m(x)|`$ follows from its number of products.

At width $`\ell`$ use the ordinary endpoints themselves as labels. Removing ideals where more than half of them share a modular value costs at most $`6Y_\ell(\beta)\ln X\le12bX`$ by the same argument. The remaining ideals have $`Y_\ell(x)\ge U/2`$. Both exclusions together cost less than $`X/4`$ by the choice of $`b`$.

## The original word and the order restriction

Choose also $`H_K<(\ln2)/2`$. At the original width $`n=\lceil\log_2p\rceil`$, every difference of distinct native sums has norm of absolute value at most $`\exp(d\ln(2n)+nH_K)<p`$ once $`X`$ is sufficiently large in terms of the field. Hence reduction is injective on that entire support, and the original $`g`$ tends to $`h`$ uniformly over these marks. With $`H<s`$, this gives $`g<s`$ eventually. For $`p`$ in the dyad, $`\ln p/\ln X\to1`$ uniformly. The two first-crossing widths therefore meet both claimed relative bounds.

Finally the weight at which the reduction of $`\beta`$ can have order at most $`a\sqrt p`$ is bounded by summing the log norms of $`\beta^i-1`$ through $`a\sqrt{2X}`$. These are nonzero since $`\beta`$ has infinite order. The bound is $`O_a(H_K X)+o_{K,a}(X)`$, using $`d\ln2+iH_K`$ per index. Choose the initial $`H_K`$ sufficiently small in terms of $`a`$ so this costs less than $`X/4`$ for all large $`X`$. At the remaining ideals the image $`x`$ of $`\beta=\gamma^2`$ is a nonzero square, so its order divides $`(p-1)/2`$. A positive proportion of the degree-one ideal weight survives all three exclusions. Each rational prime carries at most $`d\ln(2X)`$ of that weight. Thus a positive proportion of rational primes in each sufficiently large dyad carry a qualifying mark, proving the theorem.

## All widths of the ordinary support

Put $`Q=\ln p`$ and $`f(j)=\ln Y_j(\beta)`$, including $`f(0)=0`$. Since $`f(j)/j\to h`$ and $`\ell\sim Q/h`$, we have $`\max_{0\le j\le\ell}|f(j)-hj|=o(Q)`$. Indeed for each fixed $`\epsilon>0`$ the error is at most $`\epsilon j+C_{\beta,\epsilon}`$ for all $`j`$. On the surviving ideals $`\ln Y_\ell(x)=Q-o(Q)`$ by the estimate at the first crossing. For $`0\le j\le\ell`$, concatenation before or after reduction gives

~~~math
       \ln Y_\ell(x)-f(\ell-j)\ \le\ \ln Y_j(x)\ \le\ f(j).
~~~

Using $`h\ell=Q+o(Q)`$ gives $`\ln Y_j(x)=hj+o(Q)`$ uniformly on this interval. Also $`g=h+o(1)`$ and $`\ell=O_\beta(Q)`$, so replacing $`h`$ by $`g`$ costs $`o(Q)`$ uniformly there. Clipping at $`Q`$ costs at most $`o(Q)`$ since $`\ell g=Q+o(Q)`$. For every $`j\ge\ell`$, monotonicity gives $`Q-o(Q)\le\ln Y_j(x)\le Q`$, while $`\min(jg,Q)`$ also lies between $`Q-o(Q)`$ and $`Q`$. This proves the supremum estimate over unbounded widths.

For exact coverage take $`\epsilon=\eta/8`$ and require the initial $`H`$ to be sufficiently small that $`I(2H)>H`$ and $`(1+\epsilon)2H/I(2H)<1+\eta/3`$. Both inequalities follow from $`I(t)/t\to1`$. Apply the fixed-source pointwise estimate in the field $`E=\mathbb Q(\beta)`$. Outside $`O_{\beta,\eta}(X^{1-c})`$ rational primes for some $`c>0`$, every degree-one reduction there represents every residue at every width at least $`(1+\epsilon)2Q/I(2H)`$. An ideal of $`K`$ of degree one restricts to a degree-one ideal of $`E`$. Removing the exceptional rational primes costs at most $`d\ln(2X)`$ per prime and hence $`o_{K,\eta}(X)`$ in total weight. Finally $`g\to h\le H`$ ensures that $`(1+\eta/2)Q/g`$ exceeds this threshold at all surviving marks for large $`X`$. The positive proportion and all earlier estimates therefore hold simultaneously with full coverage. [Pointwise estimate (3) for the fair ordinary word](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md)

On these same marks the simultaneous estimate for first widths sharpens the logarithmic support error to $`O_{\beta}(\ln\ln p)`$ and locates a zero of the first-width polynomial. Apply the fixed-source estimate with exception exponent three. The discarded rational primes cost at most a constant times $`X/(\ln X)^2`$ in degree-one ideal weight, preserving a positive proportion. [First widths and the critical zero](the-first-width-of-an-ordinary-residue-at-the-measured-support-rate.md#a-zero-near-the-radius-determined-by-the-growth-rate)
