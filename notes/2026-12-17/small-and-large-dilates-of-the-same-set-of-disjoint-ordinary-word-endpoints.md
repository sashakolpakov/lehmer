# Small and large dilates of the same set of disjoint ordinary word endpoints

Write $`S_j(x)=\{\sum_{i=0}^{j-1}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}`$ and, for $`n=\lceil\log_2p\rceil`$, set $`g=n^{-1}\ln|S_n(x)|`$ at $`x\in\mathbb F_p^\times`$. For $`m\ge1`$ use the ordinary words

~~~math
 C=\left\{x^{2m}+\sum_{i=1}^m
   \big(\epsilon_i x^{2(m+i)}+(1-\epsilon_i)x^{2(m-i)}\big):
                           \epsilon_i\in\{0,1\}\right\}.
~~~

These words use only even sites. The words of $`xC`$ use only odd sites. For $`y\ne0`$ call an ordered pair of distinct or equal endpoints $`(u,v)\in C^2`$ unique for $`y`$ if $`u+yv`$ has no other representation in $`C+yC`$.

**Theorem.** Suppose nontorsion algebraic units have arbitrarily small positive logarithmic Mahler measure. Fix $`0<\theta<1`$, $`0<\eta<1/4`$, $`a>0`$ and $`s>0`$. In every sufficiently large dyad, a positive proportion of primes have a square multiplier $`x`$ with $`a\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$ and $`g<s`$ for which one $`m`$ has all of the following properties.

* The width and size satisfy $`|(4m+2)g/\ln p-1|<\eta`$ and $`|C|\gg_\eta\sqrt{p/\ln p}`$. At least a $`1-\eta`$ fraction of ordered pairs are unique for $`y=x`$. In particular $`C+xC\subset S_{4m+2}(x)`$ gives $`\gg_\eta p/\ln p`$ distinct ordinary sums formed from disjoint even and odd sites.
* At least a $`1-\eta`$ fraction of the unordered pairs of endpoints, allowing repetitions, have unique products. Thus $`|CC|\gg_\eta p/\ln p`$. At least a $`1-\eta`$ fraction of the distinct slopes $`y\in S_n(x)`$ have at least a $`1-\eta`$ fraction of unique ordered pairs in $`C+yC`$, and $`|C+yC|\gg_\eta p/\ln p`$.
* Put $`t=\lfloor\theta m\rfloor`$. Among ratios of nonzero palindromic ordinary sums on the even sites through $`4t`$, there are at least $`p^{\theta-o(1)}`$ distinct slopes $`y`$ for which $`|C+yC|\le p^{(1+\theta)/2+\eta}`$. Also $`|C+C|\le p^{1/2+\eta}`$.

The proportion of primes and the onset may depend on the fixed algebraic source. The $`o(1)`$ tends to zero with the prime for this source. Proving a uniform positive lower bound for the original rate $`g`$ on a density-one set of primes, even just for marks with the displayed order and additive and multiplicative properties, would give a uniform positive Mahler gap. The unconditional lower bound on that restricted class remains open. [Earlier result for a single reflected window](ordinary-and-reflected-subset-sums-at-the-width-determined-by-the-original-rate.md)

## Choosing the source and the even stride

Start with a nontorsion unit of small positive log measure. Square it for as long as doing so halves its field degree. Each such squaring preserves log Mahler measure, by the height power formula. An extension on passing from the square to its root has degree at most two, and the halving steps terminate. We obtain a unit $`\beta`$ of the same small log measure $`H`$, such that $`E=\mathbb Q(\beta)=\mathbb Q(\nu)`$ for $`\nu=\beta^2`$. Thus $`\ln M(\nu)=2H`$. Use $`K=E(\sqrt\beta)`$ to make the image of $`\beta`$ a square at every degree-one prime ideal of $`K`$. Writing $`D=[K:\mathbb Q]`$ and $`H_K=[K:E]H`$ gives $`H_K\le2H`$. Small measure makes $`\beta`$ reciprocal by Smyth's theorem. The inversion $`\iota`$ of $`\beta`$ also inverts $`\nu`$. Its fixed field $`F=\mathbb Q(\nu+\nu^{-1})`$ has index two in $`E`$, and $`\beta\notin F`$. [Smyth's bound](https://doi.org/10.1112/blms/3.2.169)

Let $`h`$ and $`h_2`$ be the limits of $`j^{-1}\ln|S_j(\beta)|`$ and $`j^{-1}\ln|S_j(\nu)|`$. The fixed-source box upper bound and finite-word atom estimate give $`I(H)\le h\le H`$ and $`I(2H)\le h_2\le2H`$ with $`I(z)=z+O(z^2)`$ at zero. In particular $`2h/h_2=1+O(H)`$ and $`2H/h_2=1+O(H)`$. [Finite-word atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Let $`C_m`$ be the set defined in the display at $`\beta`$. After dividing by $`\nu^m`$ and subtracting $`1+\sum_{i=1}^m\nu^{-i}`$, it is the image of $`\nu S_m(\nu)`$ under $`z\mapsto z-\iota z`$. Differences in each fiber are fixed by $`\iota`$ and have, at each embedding, a signed expansion in positive powers of $`\nu`$ and another in its negative powers. One of the bases has modulus at most one. Thus a fiber has at most $`O_\beta((m+1)^{[E:\mathbb Q]})`$ values by lattice counting in a fixed-radius-multiple of the box of side $`m+1`$. Consequently $`\ln|C_m|/m\to h_2`$. The successive cardinalities increase by a factor between one and two because the projected endpoints are subset sums of a nested step list.

The set $`C_m`$ lies in a translate of the one-dimensional $`F`$-vector space $`\nu^m(\nu-\nu^{-1})F`$. Hence for every $`y\in E\setminus F`$ all $`|C_m|^2`$ labeled sums $`u+yv`$ are distinct. Indeed a collision with $`v\ne v'`$ would express $`y`$ as a ratio of two differences in that space. This applies to $`y=\beta`$. The unordered products of pairs from $`C_m`$ are also distinct. In $`\nu^{-m}C_m`$ all elements have the same nonzero trace $`T=2+\sum_{i=1}^m(\nu^i+\nu^{-i})`$, since $`\nu^m(\nu-1)T=(\nu^m+1)(\nu^{m+1}-1)`$. Conjugation of a product equality gives equality of the products of $`T`$ minus the corresponding elements. Expansion yields equality of the sums and then equality of the two unordered pairs. [Complementary reflection and the product identity](ordinary-and-reflected-subset-sums-at-the-width-determined-by-the-original-rate.md#complementary-choices-over-a-number-field)

## Transferring the large sumsets and products

Take a dyad $`X=2^j<p\le2X`$, put $`b=\eta^2/1000`$ and choose the first $`m`$ for which $`N=|C_m|\ge b\sqrt{X/\ln X}`$. The twofold increment gives $`N\le2b\sqrt{X/\ln X}`$ and $`m\sim(\ln X)/(2h_2)`$. For degree-one ideals of $`K`$ over these primes, write $`x`$ for the image of $`\beta`$. Their total weight, counting each ideal with $`\ln p`$, is $`(1+o_K(1))X`$ by the prime ideal theorem. When a nonzero $`G(\beta)`$ vanishes on reduction, the total weight of the corresponding ideals is bounded by its log absolute norm in $`K`$, at most $`D\ln\|G\|_1+(\deg G)H_K`$. [Prime ideal weights and order estimates](reversing-local-powers-in-simultaneous-ordinary-subset-sum-tests.md)

The natural width $`n=j+1`$ is fixed throughout this dyad. All distinct native endpoints in $`S_n(\beta)`$ remain distinct at every degree-one mark for large $`X`$ since their nonzero differences cost at most $`D\ln(2n)+nH_K<\ln X`$ when $`H_K<(\ln2)/2`$. Hence $`g\to h`$ uniformly there, and $`g<s`$ on choosing $`H<s`$. The ratio $`(4m+2)g/\ln p`$ tends to $`2h/h_2`$, so sufficiently small initial $`H`$ ensures the claimed width tolerance.

Test the $`N(N+1)/2`$ unordered product labels and, separately, the $`N^2`$ ordered sum labels with slope $`\beta`$. Each native comparison between two different labels in one test has nonzero difference. We also test the $`N^2`$ sum labels separately at each $`y\in S_n(\beta)\setminus F`$. For all these slopes, the difference polynomial has degree at most $`8m+n`$ in $`\beta`$ and coefficient norm $`O((n+1)(m+1)^2)`$. Since $`m\sim(\ln X)/(2h_2)`$, the log norm is bounded by $`6\ln X`$ once $`H`$ is sufficiently small and $`X`$ sufficiently large for the fixed source. Indeed $`4H_K/h_2\le4+O(H)`$ and $`nH_K/\ln X\sim H_K/\ln2`$.

For any one test of $`B\le N^2`$ distinct native labels, the ideal weight where more than $`\eta B`$ labels collide is at most $`6 B\ln X/\eta`$. Each such ideal kills at least $`\eta B/2`$ label differences, and the sum of the weights over all unordered pairs of different labels is at most $`6\binom B2\ln X`$. The two individual tests at the product and at slope $`\beta`$ together cost at most $`12N^2\ln X/\eta`$. For the family indexed by $`y\in S_n(\beta)\setminus F`$, sum the same bound over $`y`$ and remove the ideals failing on more than an $`\eta/2`$ fraction of the tested slopes. Dividing out the number of slopes bounds the removed weight by $`12N^2\ln X/\eta^2`$. The omitted slopes in $`S_n(\beta)\cap F`$ have polynomial cardinality in $`n`$ since they have ordinary binary expansions in both $`\beta`$ and $`\beta^{-1}`$, hence archimedean absolute values at most $`n`$. The ordinary support has exponential size at the fixed source, so these omissions account for less than an $`\eta/2`$ fraction of $`S_n(\beta)`$ eventually.

The three removals together cost less than $`X/4`$ by the choice of $`b`$. On a passing test each unique native label supplies a different modular endpoint with a unique modular representation, since every pair of modular endpoints lifts to some native pair. The number of possible modular labels is at most the number of native ones, giving the stated fraction. In particular there are $`\gg_\eta p/\ln p`$ values in each passing test, and so $`|C|\gg_\eta\sqrt{p/\ln p}`$.

Exclude also the ideals at which $`\beta^i-1`$ vanishes for $`1\le i\le a\sqrt{2X}`$. The cost is at most $`O_a(H_K X)+o_{K,a}(X)`$ by summing $`D\ln2+iH_K`$. Taking the source small enough leaves a positive fraction of the ideal weight and thus a positive proportion of primes, since each prime carries at most $`D\ln(2X)`$ weight. Each surviving $`x`$ is a square of the required order.

## Many small sumsets for the same set of endpoints

Let $`t=\lfloor\theta m\rfloor`$. Write $`B_t`$ for all ordinary subset sums of the symmetric steps $`\nu^i+\nu^{-i}`$ for $`1\le i\le t`$. These are algebraic integers in $`F`$. Multiplication by $`\nu^t`$ puts each of them on the even sites of an ordinary palindromic word in $`\beta`$ of width $`4t+1`$. The projection $`z\mapsto z+\iota z`$ takes $`\nu S_t(\nu)`$ onto $`B_t`$. In every fiber the differences are negated by $`\iota`$ and, as for the minus projection above, have absolute value at most $`t`$ at every embedding. Consequently $`\ln |B_t|=h_2t+o_\beta(t)`$. For each embedding $`\sigma:F\hookrightarrow\mathbb C`$ extend to $`E`$ and write $`R_\sigma=\max(|\sigma\nu|,|\sigma\nu|^{-1})`$. The two extensions give the same $`R_\sigma`$, and $`\prod_\sigma R_\sigma=e^{2H}`$ since each reciprocal pair in $`E`$ contributes $`R_\sigma`$ to the Mahler measure of $`\nu`$. At every $`\sigma`$ each $`z\in B_t`$ has $`|\sigma z|\le2t R_\sigma^t`$. [Projection estimate for reciprocal trace powers](../../research/lehmer-mahler-measure/binary-subset-sums-of-the-reciprocal-trace-powers.md#how-many-native-sums-have-one-trace)

Let $`B=B_t\setminus\{0\}`$. Every nonzero product $`w\in BB`$ has at most $`\exp(o_\beta(t))`$ ordered factorizations in $`B^2`$. To see this, its absolute norm is at most $`(2t)^{2[F:\mathbb Q]}e^{4Ht}`$. The principal ideal of a first factor divides $`(w)`$, which has at most $`\tau(|N_F w|)^{[F:\mathbb Q]}`$ ideal divisors. Indeed each rational prime in the integer norm has at most $`[F:\mathbb Q]`$ primes above it and each individual valuation is at most its exponent in the norm. The elementary integer divisor bound gives $`\exp(o_\beta(t))`$ possibilities uniformly. For example split the primes at fixed $`P`$ and bound the large-prime part of $`\tau(M)`$ by $`M^{\ln2/\ln P}`$, while the small-prime part is polynomial in $`\ln(2M)`$. Take $`P\to\infty`$ following $`t\to\infty`$.

For each ideal, the possible generators in $`B`$ differ by units. Their archimedean log absolute values all lie in $`[-O_\beta(t),O_\beta(t)]`$ since their absolute norms are nonzero integers and all upper embedding bounds are exponential. Divide this box into unit cubes. For two generators in the same cube their quotient is an algebraic integer of modulus at most $`e`$ at every embedding. Only boundedly many such units exist in the fixed field by lattice discreteness. Thus the number of possible generators per ideal is polynomial in $`t`$, as required.

It follows that the number of quadruples in $`B^4`$ with equal products is at most $`|B|^2\exp(o_\beta(t))`$. Rearranging the same equalities counts repeated ratios, so Cauchy–Schwarz gives $`|B/B|\ge\exp(2h_2t-o_\beta(t))`$. All distinct native ratios stay distinct at every large degree-one reduction under consideration. In the field $`F`$ the log absolute norm of any nonzero difference of cross products is at most $`4tH+O_\beta(\ln(2t))`$. This is $`(\theta\,2H/h_2+o_\beta(1))\ln X`$. Since $`\theta<1`$, choose the initial $`H`$ small enough that the coefficient is strictly below one. The same argument for the smaller norm of a single nonzero denominator ensures it stays nonzero. The ratios therefore give at least $`p^{\theta-o(1)}`$ distinct slopes at the original prime.

Only $`O_\beta(n^{[E:\mathbb Q]})`$ original endpoints can occur among these ratios. To see this, take $`z\in S_n(\beta)`$ and $`v,w\in B`$ with $`w\ne0`$. If $`zw-v`$ is nonzero its log absolute norm in $`E`$ is at most

~~~math
                nH+4tH+O_\beta(\ln(2n)+\ln(2t)).
~~~

At an embedding of $`E`$ above $`\sigma`$ the bound for $`v,w`$ is $`2t R_\sigma^t`$, and that for $`z`$ is $`n\max(1,|\sigma\beta|)^n`$. Multiplying across the embeddings counts each $`F`$-radius twice, explaining $`4tH`$. Dividing the norm bound by $`\ln X`$ gives $`H/\ln2+\theta\,2H/h_2+o_\beta(1)<1`$ for sufficiently small $`H`$ depending on $`\theta`$. Hence a modular incidence forces $`zw=v`$ in $`E`$, and $`z\in F`$. The polynomial bound follows from the fixed-field endpoint estimate above. This also shows that for every binary word $`f`$ of the original width whose evaluation lies among the ratios, $`f(x)=f(x^{-1})`$ at each such mark.

Finally subtract the common translate and divide by $`\nu^m(\nu-\nu^{-1})`$ in $`C_m`$. The resulting set consists of algebraic integers of $`F`$, since each $`(\nu^i-\nu^{-i})/(\nu-\nu^{-1})`$ is an integer polynomial in $`\nu+\nu^{-1}`$. At $`\sigma`$ its elements have modulus $`O_\beta(m R_\sigma^m)`$. For any $`v,w\in B`$, the combinations $`wC_m+vC_m`$, after the corresponding affine normalization, therefore belong to a box of $`F`$-integers with radii $`O_\beta(mt R_\sigma^{m+t})`$. Its cardinality is at most $`\exp(2H(m+t)+O_\beta(\ln(2m)))`$ by lattice counting at the distinct real places and pairs of complex places. Reduction cannot increase this count, and $`w(x)`$ is nonzero. Hence at the slope $`y=v(x)/w(x)`$ one has

~~~math
 \frac{\ln|C+yC|}{\ln p}
      \le (1+\theta)\frac{H}{h_2}+o_\beta(1)
      \le \frac{1+\theta}{2}+\eta
~~~

once $`H`$ is sufficiently small in terms of $`\eta`$ and $`p`$ is sufficiently large. With both coefficients one, the same box estimate uses $`m`$ in place of $`m+t`$ and gives $`|C+C|\le p^{1/2+\eta}`$. This establishes all the claims for the same marks and the same $`C`$.

## A single power among palindromic ratios forces original growth

There is a separate implication at each sufficiently large prime, independent of any choice of source. Fix $`0<\delta<1`$ and put $`\mu(g)=\exp(-g^{-\delta/4})`$. Suppose $`\mathrm{ord}_p(x)\ge n`$ and there exist $`1\le j\le n`$ and two ordinary binary polynomials $`U,V`$ on $`[0,W-1]`$ symmetric about the same center $`(W-1)/2`$, with $`V(x)\ne0`$ and $`U(x)/V(x)=x^j`$. A run is a maximal interval of consecutive one coefficients. Write $`R`$ for an upper bound on the number of runs of each word. If

~~~math
       W+j\le (1-\mu(g))\frac{\ln p}{g},\qquad
       \ln R\le (1-\delta)(\ln2)\frac{\ln(1/g)}{g},
~~~

then $`g\ge c_\delta>0`$. Thus one incidence forces exponential growth at the **original** width, even when the allowed witness width is much longer than the original word. Finding such a witness, even at some $`j`$ depending on the multiplier, for every putatively slow mark on a density-one set of high-order square primes would prove the uniform gap. The case $`j=1`$ suffices for this conditional implication.

For the proof suppose instead that $`g\to0`$ along a sequence with the displayed incidence. The all-prime lifting theorem gives a reciprocal nontorsion unit $`\alpha`$ whose monic minimal polynomial vanishes at $`x`$. Put $`d_\alpha=[\mathbb Q(\alpha):\mathbb Q]`$ and $`H_\alpha=\ln M(\alpha)`$. Its estimates give $`H_\alpha=O(g)`$, $`d_\alpha/n=O(g/\ln(1/g))`$, and $`\ln Y_n(\alpha)/n\le g+O(e^{-c/g})`$, where $`Y_n(\alpha)=|S_n(\alpha)|`$. The field degree and height costs can be bounded together. Take $`u=\lceil g^{-1+\delta/2}\rceil`$. For small $`g`$ we have $`ud_\alpha\le n`$ and $`uH_\alpha=O(g^{\delta/2})`$. Hence the native power-row estimate gives an absolute $`C`$ such that

~~~math
       H_\alpha+\frac{d_\alpha}{n}
                   \big((1-\delta/2)\ln(1/g)-C\big)
                   \le g+o_\delta(g\mu(g)).
~~~

Indeed the degree coefficient before rounding down to this expression is $`\ln((u+1)/2)-t_0`$, and the remaining height error is $`O(H_\alpha e^{-c/(uH_\alpha)})`$. This and the lifting error above are both $`o_\delta(g\mu(g))`$. [All-prime lifting and native power-row bounds (4) and (5)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

The reduction map $`\mathbb Z[\alpha]\to\mathbb F_p`$ sends $`V(\alpha)`$ to $`V(x)\ne0`$. The ratio $`U(\alpha)/V(\alpha)`$ is fixed under inversion because the two polynomials have the same center. Since $`\alpha^j`$ is not fixed, $`G(\alpha)\ne0`$ for $`G(T)=(1-T)(U(T)-T^j V(T))`$. But $`G(x)=0`$ so its absolute norm is at least $`p`$. Telescoping each run gives $`\|G\|_1\le4R`$ and $`\deg G\le W+j`$. With $`Q=\ln p`$ and $`L=\ln(1/g)`$ the run bound gives, for all sufficiently late marks,

~~~math
  \frac{ng\ln(4R)}{(1-\mu(g))Q}\le (1-\delta/2)L-C ,
~~~

since $`n/Q\to1/\ln2`$ and $`\delta`$ is fixed. The norm cost satisfies

~~~math
 \ln|N G(\alpha)|\le (W+j)H_\alpha+d_\alpha\ln(4R)
 \le (1-\mu(g))\frac Qg\big(g+o_\delta(g\mu(g))\big) < Q .
~~~

This contradiction proves the assertion. The run budget is a hypothesis on a witness and the theorem does not assert that such witnesses always exist.
