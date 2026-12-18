# Disjoint translates and fair-bit gains for an arbitrary upper mask

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. For a mask $`I\subseteq[0,n)`$ let $`Y_I`$ count the subset sums of $`x^i`$ over $`i\in I`$, and let $`\mu_I`$ be their probability law for independent fair bits. Put $`g=(\ln Y_{[0,n)})/n`$. Suppose that $`I,J`$ are nonempty, $`\max I<\min J`$, and $`|I|+|J|\le e^{24}`$. Write $`k=|J|`$ and $`b_k=2^{-k}\binom{k}{\lfloor k/2\rfloor}`$. If

~~~math
       \sum_{i\in I}\exp\!\left(\frac{22436}{15n}(i-\min J)\right)\le1 ,
                                                                    \tag{1}
~~~

then $`g\le1/55`$ implies all three bounds

~~~math
 Y_{I\cup J}\ge(k+1)Y_I,\qquad
 \|\mu_{I\cup J}\|_\infty\le b_k\|\mu_I\|_\infty,\qquad
 H(\mu_{I\cup J})\ge H(\mu_I)-\ln b_k .                         \tag{2}
~~~

Here $`H`$ is Shannon entropy with natural logarithms. Thus violating any of (2) under (1) forces $`Y_{[0,n)}>\exp(n/55)`$. The $`k`$ upper positions can have arbitrary mutual spacings. [Earlier local doubling and the directional width formula](local-doubling-from-zonotope-containment-at-a-marked-unit.md)

## A planar packing of binary sums

For $`k`$ complex vectors of lengths at least one, their subset sums contain $`k+1`$ points with all mutual distances at least one. The integer $`k+1`$ is optimal when all the vectors equal one.

Consider their unoriented directions on the circle of circumference $`\pi`$. Cut the circle at its largest gap of length $`G`$, put the directions in order in the complementary closed arc, and choose signs of the vectors to realize these angles. Reversing the sign of any vector translates its two-point support. Hence the subset sums of the signed vectors are a translate of the original subset sums.

Use the $`k+1`$ prefix sums in this order. Their pairwise differences, up to sign, are sums on nonempty consecutive sublists. For a sublist spanning angles from $`a`$ to $`b`$, if $`b-a\le\pi/2`$, projection onto the direction $`a`$ is nonnegative on all its vectors and gives the full length of its first vector. Otherwise $`[b-\pi/2,a+\pi/2]`$ lies in $`[a,b]`$ and has length $`\pi-(b-a)\ge G`$. This closed interval contains a direction from the sublist because the gaps between successive directions are at most $`G`$. Projection onto that direction again gives the length of one vector and nonnegative contributions from the rest. This proves the separation, including parallel or repeated vectors.

## Applying the packing at a conjugate

More generally, suppose every signed relation supported on the disjoint masks $`I,J`$ that vanishes at $`x`$ also vanishes at a nontorsion algebraic unit $`\alpha`$. At any conjugate $`z`$ define

~~~math
 D_I(z)=\max_{\theta\in\mathbb R}\sum_{i\in I}
               |\Re(e^{-i\theta}z^i)|,\qquad L_J(z)=\min_{j\in J}|z^j|.
~~~

The first quantity is the exact Euclidean diameter of the binary subset sums at $`z`$. Indeed the maximum projected difference of two such sums in direction $`\theta`$ is the indicated sum of absolute projections, and maximizing over directions gives the diameter.

If $`D_I(z)<L_J(z)`$, scale the packing lemma by $`L_J(z)`$. The resulting $`k+1`$ binary words on $`J`$ give disjoint translates of the lower support at $`x`$. An intersection would lift to an equality at $`z`$ and write a difference of the packed upper sums as a difference of lower sums of distance at most $`D_I(z)`$. This proves the first inequality of (2).

For any fixed modular endpoint $`y`$, consider all upper words admitting a lower word with total $`y`$. Their lifted totals at $`z`$, after making any such choices of lower words, are all equal by the relation hypothesis. The upper sums therefore lie in one translate of the negative lower support, of diameter strictly below $`L_J(z)`$. Kleitman's theorem for binary combinations of vectors of length at least one in a region of diameter strictly below one bounds the number of compatible upper words by $`2^k b_k`$, counting multiplicities. [Kleitman, Theorem I](https://doi.org/10.1016/0001-8708(70)90038-1)

For the atom bound, sum the lower probabilities over the compatible upper words at $`y`$, multiply by $`2^{-k}`$ and maximize over $`y`$. For the entropy bound, the independent upper word and lower endpoint have joint entropy $`k\ln2+H(\mu_I)`$. Given their total, the upper word has at most $`2^kb_k`$ possible values and determines the lower endpoint. This proves the last two inequalities of (2).

In fact the same entropy increment holds for every Rényi order $`q>0`$. For $`q>1`$, at each total use $`(\sum a_j)^q\le(2^kb_k)^{q-1}\sum a_j^q`$ on the compatible nonnegative lower probabilities. For $`0<q<1`$ the inequality reverses. Summing over the total and accounting for the factor $`2^{-k}`$ gives the claimed increment by taking the log and dividing by $`1-q`$.

## The spacing required in the original word

For $`g\le1/55`$ the fixed-scale lift has degree $`d<n/316`$ and log measure $`h<3/160`$. It captures the signed differences of all words on these masks since their Euclidean coefficient norms are at most $`e^{12}`$. At its conjugate of largest modulus $`\rho`$, the house bound gives

~~~math
             \ln\rho\ge\frac{1-6h}{10dh}>\frac{22436}{15n}.
~~~

All differences $`i-\min J`$ are negative. Thus (1) gives $`D_I(z)\le\sum_{i\in I}\rho^i<\rho^{\min J}=L_J(z)`$, which proves the stated prime-field assertion. [Fixed-scale lifting](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#one-algebraic-unit-for-every-mask) · [Degree, house and measure inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

For example, take successive nonempty blocks of sizes $`k_1,\ldots,k_\ell\le K`$ with a gap of at least $`B`$ from the largest site of each block to the smallest site of the next. If $`B\ge(15n/22436)\ln(1+K)`$ and the total number of sites meets the stated bound, the earlier sites in the block $`h`$ steps back each lie at distance at least $`hB`$. The finite sum in (1) is bounded above by $`\sum_{h\ge1}K(1+K)^{-h}=1`$. Applying (2) successively gives at least $`\prod_{a=1}^\ell(k_a+1)`$ subset sums, using the same packing at the first block with empty lower mask. The min-entropy and Shannon entropy are each at least $`-\sum_{a=1}^\ell\ln b_{k_a}`$.

There is a corresponding restriction along sequences with $`g\to0`$. Fix $`K`$ and consider any upper mask of at most $`K`$ sites with lower layers of at most $`K`$ sites each, the $`h`$th layer at distance at least $`hB`$ below the smallest upper site. Here $`B>0`$ may depend on the sequence. Failure of any bound (2) implies

~~~math
           \frac Bn\le\left(\frac52+o(1)\right)\ln(1+K)
                         \frac{g^2}{\ln(1/g)}.                   \tag{3}
~~~

Indeed put $`v=\ln(1/g)`$. If $`B/n<g^2/v^2`$ the inequality follows. Otherwise there are $`O_K(1+v^2/g^2)`$ sites in total, within the moving lift's weight cutoff. It gives $`h\to0`$ and $`dh\le(1/4+o(1))ng^2/v`$. If $`\rho^B\ge1+K`$, the finite geometric layer sum gives $`D_I(z)<L_J(z)`$, proving all three bounds. A failure therefore requires $`B\ln\rho<\ln(1+K)`$. Combining with the house inequality gives (3). Whether a sufficiently separated pair of masks violating (2) always exists remains open. [Moving degree and norm estimates](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)
