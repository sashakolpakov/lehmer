# A positive theta coefficient from sparse ordinary subset sums at the same multiplier

Let $`p`$ be an odd prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Write $`Y`$ for the number of distinct subset sums of $`1,x,\ldots,x^{n-1}`$, $`y=\ln Y`$, and $`g=y/n`$. Two readings of the same sparse binary word give a positive Fourier coefficient for the individual multiplier $`x`$. At the original square-root width there is also a two-sided estimate for the index if a sufficiently low-degree unit polynomial vanishes at $`x`$.

## A width set by the observed support

Choose a multiple $`r\ge8`$ of four and distinct positive integers $`h,k`$ with $`(r-1)\max(h,k)<n`$. For $`a\in\mathbb Z^r`$ put $`A(T)=\sum_{i<r}a_iT^i`$. Let $`W`$ be the kernel modulo $`p`$ of $`a\mapsto(A(x^h),A(x^k))`$, and let $`L`$ be the smallest squared length of a nonzero integer vector reducing into $`W`$. The columns for $`i=0,1`$ give rank two. For $`\Theta_W=\sum_{a\bmod p\in W}q^{\|a\|_2^2}`$, $`\theta=\sum_{j\in\mathbb Z}q^{j^2}`$, and uniform $`u\in O_r(\mathbb F_p)`$, form the individual cusp form

~~~math
             f_{p,x;r,h,k}=\theta^4(\Theta_W-\mathbb E_u\Theta_{uW}).
~~~

The rotated lattices belong to the same genus, so this form has weight $`r/2+2`$ and level dividing $`4p^2`$. [Genus and level calculation](../2026-12-16/a-prime-mean-of-one-modular-fourier-coefficient-for-the-first-drop.md#isolating-the-coefficient-of-a-cusp-form)

**Sparse witness.** For every $`0\le s\le r`$ one has

~~~math
       \sum_{i=0}^s\binom ri>Y^2\quad\Longrightarrow\quad L\le2s.       \tag{1}
~~~

Each coordinate of the two readings on binary words of weight at most $`s`$ belongs to the original set of $`Y`$ sums. Two words with the same ordered pair give a nonzero vector in the kernel with entries in $`\{-1,0,1\}`$ and squared length at most $`2s`$.

The sign records this witness. Uniformly through every window $`1\le j\le J=o(r)`$ along growing $`r`$, the coefficients are strictly negative for $`j<L`$ and strictly positive for $`j\ge L`$. To see this, subtract the zero-vector contribution from both theta series. For each nonzero vector of squared norm at most $`J<p`$, the probability of inclusion in $`uW`$ is comparable to $`p^{-2}`$ with absolute constants. Indeed its orbit is the entire sphere of its nonzero norm. On a space of dimension $`v`$ where the restricted quadratic form has rank $`R`$, character orthogonality and quadratic Gauss sums count any fixed nonzero norm with main term $`p^{v-1}`$ and error at most $`p^{v-R/2}`$. The rank on $`W`$ is at least $`r-4\ge4`$. Apply the count on $`W`$ and on the ambient space. [Sphere calculation and Witt's theorem](../2026-12-16/a-prime-mean-of-one-modular-fourier-coefficient-for-the-first-drop.md#isolating-the-coefficient-of-a-cusp-form)

At squared length at most $`J`$, the sum of the absolute coordinates is at most $`J`$. There are at most $`2^J\binom{r+J}{J}`$ such vectors by counting their absolute values and signs. The four-square multiplicity at any index up to $`J`$ is $`O((J+1)^2)`$, and is positive at every nonnegative index. Thus at each $`j`$ the rotated nonzero contribution $`B_j`$ satisfies

~~~math
    \frac{r}{p^2}\ll B_j\ll
       \frac{(J+1)^2}{p^2}\,2^J\binom{r+J}{J}=p^{-2+o(1)}<1 .          \tag{2}
~~~

The lower bound uses the $`2r`$ signed coordinate vectors. For the upper bound use $`r\le n`$ and $`J\ln(2r/J)=o(r)`$. The unrotated nonzero contribution is an integer, zero before $`L`$ and positive from $`L`$ onward by the four-square theorem. [Four-square formula](https://dlmf.nist.gov/27.13)

For example, on any sequence with $`g\to0`$ choose $`u=\lceil\ln(1/g)\rceil`$, $`h=u-1`$, $`k=u`$, and $`r=4\lfloor n/(4u)\rfloor`$. Then $`r/y\to\infty`$. For $`s=\lceil2y/\ln(r/y)\rceil`$, eventually $`1\le s<y`$ and $`\binom rs\ge(r/s)^s>Y^2`$. Here $`y\to\infty`$ since the powers are distinct. Equations (1) and (2) place the **first positive coefficient** at an index at most

~~~math
       2\left\lceil\frac{2\ln Y}{\ln(r/\ln Y)}\right\rceil
       \le (4+o(1))\frac{\ln Y}{\ln(1/g)}+2 .                          \tag{3}
~~~

Both strides tend to infinity and both progressions fit inside the measured word. The coefficient size also has a lower bound. Subtract a fixed word in the largest joint fiber from every other word in that fiber. Each distinct difference contributes at least one at $`2s`$ after adjoining four squares. Consequently

~~~math
  [q^{2s}] f_{p,x;r,h,k}\ge Y^{-2}\sum_{i=0}^s\binom ri-1-B_{2s}.
~~~

For any fixed $`\gamma>0`$, taking $`s=\lceil(2+\gamma)y/\ln(r/y)\rceil`$ gives a coefficient at least $`Y^\gamma-1-o(1)`$ at an index at most $`(4+2\gamma+o(1))y/\ln(1/g)+2`$. All bounds hold at the given prime. This choice changes the width and strides with $`Y`$.

## Reading the ordinary rate at the original square-root width

Now use the prescribed $`r=4\lfloor\sqrt n/6\rfloor`$ and the two largest distinct primes $`h,k\le(n-1)/r`$. Put $`b=h+k`$, so $`b\asymp r\asymp\sqrt n`$. Suppose $`P`$ is the minimal polynomial of a nontorsion algebraic unit $`\alpha`$, $`P(x)=0\bmod p`$, $`d=\deg P<r/2`$, and $`H=\ln M(P)`$. Write $`m=r-2d`$. Then

~~~math
 \frac{\ln\sqrt L}{b}\le \frac{r-1}{m}H+
              \frac{d\ln r}{mb}+\frac{\ln m}{2b}.                      \tag{4}
~~~

Let $`Q`$ be the product of the minimal polynomials of $`\alpha^h,\alpha^k`$. For large $`n`$ the two primes exceed $`d+1`$, hence powering preserves degree. The powers have different positive absolute heights. Thus $`Q`$ is monic and squarefree of degree $`2d`$, $`M(Q)=\exp(bH)`$, and all its integer multiples of degree below $`r`$ reduce into $`W`$. Their rank-$`m`$ lattice has covolume at most $`r^d M(Q)^{r-1}/\sqrt{|\mathop{\mathrm{disc}}Q|}`$. Indeed the complementary minors of the shifted coefficient matrix give the Gram determinant of the power remainders modulo $`Q`$. Evaluation at its $`2d`$ distinct roots multiplies the covolume of the remainder columns by $`\sqrt{|\mathop{\mathrm{disc}}Q|}`$. Hadamard bounds each evaluation column at a root $`z`$ by $`\sqrt r\max(1,|z|)^{r-1}`$. The discriminant is a nonzero integer. A Euclidean ball in dimension $`m`$ contains the cube of side twice its radius divided by $`\sqrt m`$, so Minkowski bounds the shortest length by $`\sqrt m`$ times the $`m`$th root of this covolume. This proves (4). [Degree preservation](../2026-12-16/a-single-short-polynomial-on-two-prescribed-readings-of-the-prime-word.md#why-a-common-factor-has-degree-at-most-half-the-tested-width) · [Complementary-minor identity](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Minkowski's convex body theorem](https://www.math.ucla.edu/~sharifi/notes/algnum-ch04.html)

Consider a sequence with $`H\to0`$ and $`d\le\eta r`$ for a fixed $`\eta<1/2`$. Then (4) gives $`\ln\sqrt L=o(b)`$. For a shortest vector and either $`j=h,k`$, a nonzero algebraic integer $`A(\alpha^j)`$ has nonzero integer norm divisible by $`p`$ since the resultant vanishes modulo $`p`$. Yet its absolute norm is at most

~~~math
             (\sqrt{rL})^d\exp((r-1)jH)=\exp(o(n))\lt p .
~~~

Hence $`Q\mid A`$, giving $`\sqrt L\ge M(A)\ge M(Q)=e^{bH}`$. Likewise a difference of ordinary binary words has absolute norm at most $`n^d e^{(n-1)H}<p`$, so the ordinary partitions at $`x`$ and $`\alpha`$ agree. The native largest-atom bound and conjugate box count now give

~~~math
       H(1-C e^{-c/H})\le g\le H+O(d\ln(2n)/n).
~~~

Voutier's degree bound gives $`\ln n/\sqrt n=o(H)`$ uniformly here. In particular $`g/H\to1`$. Also $`L=\exp(o(b))`$ lies inside the original sign window at every fixed $`1<t<\sqrt2`$. Its rotated contribution is bounded by the sum of those for all multipliers, so the individual form first has a positive coefficient precisely at $`L`$. Combining these observations gives

~~~math
        1-o(1)\ \le\ \frac{\ln L}{2bg}\ \le\ \frac{r-1}{r-2d}+o_\eta(1).
~~~

In particular $`\ln L/(2b)=(1+o(1))\ln Y/n`$ whenever $`d=o(r)`$ and $`H\to0`$. The width condition matters: generators of the same subgroup can have the same ordinary rate and lie on opposite sides of the prescribed sign window. A uniform lower bound on $`g`$ remains open. [Finite native bounds](../2026-12-16/the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths) · [Voutier's lower bound](https://arxiv.org/abs/1211.3110) · [Original sign window](the-first-positive-fourier-coefficient-of-the-prime-theta-difference.md#the-sign-throughout-the-interval) · [Two generators at the same prime](../2026-12-16/when-a-slow-ordinary-word-supplies-a-short-polynomial-at-both-prescribed-strides.md#two-generators-on-opposite-sides-of-the-degree-cutoff)

## An observable condition on the ordinary word

Suppose $`g\to0`$. The relative formula $`\ln L/(2b)=(1+o(1))g`$ holds at every prime if some mask of $`\ell`$ positions in an interval of width $`w=o(r)`$ has at most $`2^\ell e^{-\delta\ell}`$ ordinary subset sums for a fixed $`\delta>0`$. It also holds if such a mask merely contains a collision and $`\ell e^{-c/g}\to0`$ for a sufficiently small absolute $`c>0`$. For the observed-atom lift the peak entropy per bit is at most $`g`$. The lift gives a marked nontorsion unit of log measure $`O(g)`$ and at most $`\exp(C\ell e^{-c/g})`$ distinct native values above each modular endpoint on the mask. If its degree were at least $`w`$, linear independence of consecutive powers would give $`2^\ell`$ distinct native values. In the first case a modular fiber has size at least $`e^{\delta\ell}`$, and in the second a fiber has size at least two. Both exceed the lifting bound eventually. Thus $`d<w=o(r)`$ and (4) applies. [Observed-atom lift at every prime](../2026-12-16/when-a-slow-ordinary-word-supplies-a-short-polynomial-at-both-prescribed-strides.md#producing-a-short-relation-from-the-observed-deficit) · [Number of native values above one endpoint](../2026-12-16/how-late-a-binary-entropy-deficit-must-start-at-small-totient-orders.md#the-same-polynomial-at-every-mask)

Outside $`X^{o(1)}`$ primes in each dyad $`(X,2X]`$, **any ordinary binary collision** of span $`w=o(r)`$ suffices when $`g\to0`$. Indeed put $`N=\lceil\log_2(2X)\rceil`$. The number of monic irreducible unit polynomials of degree at most $`N`$ and measure at most two is $`\exp(o(N))`$. The number of nonzero signed word differences supported in an interval of width at most $`\sqrt N`$, after translation to start at zero, is also $`\exp(o(N))`$. For each pair $`P,F`$ delete the prime divisors in the dyad of its resultant whenever nonzero. Its log absolute value is at most $`N\ln(2N)+\sqrt N\ln2`$, so the union has the asserted size. The observed-atom polynomial lies in this catalogue for all sufficiently small $`g`$. At a retained prime the collision forces $`P\mid F`$, hence $`d<w`$. [Bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)
