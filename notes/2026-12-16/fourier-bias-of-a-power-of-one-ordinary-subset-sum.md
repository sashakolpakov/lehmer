# Fourier bias of a power of one ordinary subset sum

For an odd prime $`p`$, put $`n=\lceil\log_2p\rceil`$. Let $`Z=\sum_{i=0}^{n-1}e_ix^i`$ in $`\mathbb F_p`$, with independent fair bits and $`x\ne0`$, and write $`e_p(y)=\exp(2\pi i y/p)`$. For a fixed integer $`k\ge1`$ define

~~~math
 L_k(p,x)=1-\max_{s\ne0}|\mathbb E e_p(sZ^k)|,\qquad
 L_k^*(p,x)=1-\max_{\deg f=k}|\mathbb E e_p(f(Z))|,
~~~

where $`f\in\mathbb F_p[T]`$ and $`p>k`$. Both quantities are positive for $`n>k`$ since the ordinary support contains at least $`n+1`$ points by iterating addition of a nonzero step. Define $`T_p=(\log_2p)(\log_2\log_2\log_2p)`$, the order threshold in the published cyclic formulation. Then

~~~math
 \limsup_{p\to\infty}\max_{\mathrm{ord}_p(x)\ge T_p}
       \frac{-\ln L_k(p,x)}{2\ln p}
 =\sup_P\frac{(1-k\log_2 M(P))_+}{\deg P}.                          \tag{1}
~~~

Here $`P`$ runs over the minimal polynomials of nontorsion algebraic units. The same identity holds with $`L_k^*`$, and a positive supremum on the right is attained. Thus a positive uniform measure gap is equivalent to the existence of **one fixed integer $`k`$** for which, for every $`\epsilon>0`$, every sufficiently large prime and every eligible multiplier, $`L_k(p,x)\ge p^{-\epsilon}`$. The same test using every degree-$`k`$ phase has the same answer. Positive right side also forces a positive left-hand exponent on a positive relative density of primes, so a density-one bound suffices. The degree-ten benchmark gives a positive exponent through $`k=4`$; the test at $`k=5`$ asks whether every nontorsion unit has measure at least $`2^{1/5}`$. The existence of a finite $`k`$ at which this exponent vanishes remains open. [Published finite-group equivalence](https://arxiv.org/pdf/1810.13363#page=3) · [Simultaneous approximation and the ordinary support](simultaneous-approximation-of-every-binary-generator-from-its-subset-sums.md#the-width-and-the-exceptional-primes-in-the-cyclic-question)

## Differences in distinct digits give a full interval of powers

Write $`b`$ for the leading coefficient of a degree-$`k`$ phase $`f`$, and $`L=1-|\mathbb E e_p(f(Z))|`$. Choose a unit complex number $`c`$ such that $`\mathbb E|e_p(f(Z))-c|^2=2L`$. Fix $`k`$ distinct positions. On their binary cube the alternating sum of the phase is the residue $`k!b x^j`$, where $`j`$ is the sum of the positions. The terms of lower degree cancel. The corresponding alternating product of the unit complex phases differs from one by at most the sum of their distances to $`c`$. Squaring, applying Cauchy–Schwarz and averaging over the other bits gives

~~~math
            |e_p(k!b x^j)-1|^2\le 2\cdot 4^k L .                     \tag{2}
~~~

Indeed the uniform average over the vertices of this cube and the remaining bits is the original fair law. The sums of $`k`$ distinct positions fill the integer interval from $`j_0=k(k-1)/2`$ to $`k(n-1)-j_0`$. To obtain each intermediate sum, add nondecreasing offsets between $`0`$ and $`n-k`$ to $`0,1,\ldots,k-1`$, taking offsets of two consecutive sizes as needed. Thus (2) gives centered readings of one scalar multiple of **every** power in a window of length $`m=k(n-k)+1`$.

For $`L\le p^{-2e}`$ with fixed $`e>0`$, all these readings in integer units have magnitude at most $`C_k p^{1-e}`$. For large $`p`$, $`m\ge n`$ and the finite-list recovery from complete integer readings gives an algebraic number $`\alpha`$ reducing to $`x`$ from a finite list depending only on $`e,k`$. We use one more consequence. each such marked minimal polynomial $`P`$ is a unit polynomial at all sufficiently large eligible primes. [Finite-list recovery, including erasures](recovering-a-bounded-degree-multiplier-from-integer-readings-with-erasures.md)

To see this, let $`d=\deg P`$. Exclude finitely many primes dividing leading or constant coefficients of the finite list. The sequence $`y_i`$ of integer readings for $`0\le i<m`$ satisfies the recurrence of $`P`$ over $`\mathbb Q`$. Its convolution with the coefficients of $`P`$ is a multiple of $`p`$ of magnitude at most $`C_k\|P\|_1p^{1-e}<p`$. Extend the sequence forward by this recurrence. Its minimal annihilator over $`\mathbb Q`$ is proportional to $`P`$, by irreducibility and $`y_0\ne0`$. Among binary subsets on the first $`w=m-d`$ readings, some pair has the same integer sum: there are $`2^w>2wC_kp^{1-e}+1`$ subsets for all sufficiently large $`p`$. Their nonzero signed difference polynomial $`A`$ vanishes at $`x`$ modulo $`p`$. Its convolution with $`y_i`$ at each of the first $`d`$ shifts also vanishes as an integer, since every shifted integer sum has magnitude at most $w C_k p^{1-e}<p$. The recurrence propagates these $`d`$ zeros, hence $`P\mid A`$. Removing an initial power of $`T`$ from $`A`$ gives extreme coefficients $`\pm1`$, proving the unit assertion by Gauss's lemma. The order cutoff excludes the finitely many roots of unity in the list.

This also proves a direct binary growth result at every large prime. A degree-$`k`$ Fourier coefficient of modulus at least $`1-p^{-2e}`$ forces at least $`\exp(c_{k,e}n)`$ ordinary sums at any eligible multiplier. In fact the finite-list recovery already gives this conclusion. At any sequence of eligible multipliers with subexponential ordinary support, every degree-$`k`$ polynomial phase has deficit at least $`p^{-o(1)}`$ in the sense that $`-\ln L_k^*/\ln p\to0`$.

## The gap for each fixed unit, including neutral conjugates

Let $`P`$ now be a fixed nontorsion unit polynomial, let $`d=\deg P`$, $`H=\ln M(P)`$, and let $`u`$ count the conjugates of modulus one. For $`n=\lceil C\ln p\rceil`$ with fixed $`C>0`$, at every sufficiently large reducing prime and every marked root one has

~~~math
    L_k(p,x)\asymp_{P,k,C} L_k^*(p,x)\asymp_{P,k,C}
       \min\left\{1,\left(\frac{n^{ku/2}\exp(knH)}{p}\right)^{2/d}\right\}.       \tag{3}
~~~

In (3) both Fourier quantities use this value of $`n`$. The estimates are for the full width, with no omitted digits. In particular at $`kCH=1`$ the deficits are bounded away from zero in every signature.

Write $`O=\mathbb Z[\alpha]`$, $`I=\ker(O\to\mathbb F_p)`$ at $`x`$, and let $`I^\vee`$ denote the lattice dual for the field trace. Its index over $`O^\vee`$ is $`p`$; its classes modulo $`O^\vee`$ give exactly the additive characters of the residue field. For nonzero $`\gamma\in I^\vee`$ one has $`|N\gamma|\gg_P 1/p`$. Indeed choose a fixed positive integer $`a`$ with $`aO^\vee\subseteq O`$. Then $`a\gamma I\subseteq O`$ by trace duality and closure of $`I`$ under multiplication by $`O`$. Its index in $`O`$ is $`p|N(a\gamma)|`$, a positive integer. [Trace lattice and prime characters](../../research/lehmer-mahler-measure/the-best-spectral-gap-of-several-dilated-power-lists.md#trace-coordinates-for-the-phases)

Put $`w_\sigma=(\sum_{i<n}|\sigma\alpha|^{2i})^{1/2}`$ over all embeddings, counting complex conjugates separately. Their product is comparable to $`n^{u/2}\exp(nH)`$. A Minkowski box in the real embedding space gives a nonzero $`\gamma\in I^\vee`$ with every $`w_\sigma^k |\sigma\gamma|\ll_P r`$, for $`r=(\prod_\sigma w_\sigma^k/p)^{1/d}`$, by the covolume and the convex body theorem. If $`kCH<1`$ then $`r\to0`$ and this class is nontrivial, since a nonzero member of the fixed lattice $`O^\vee`$ cannot tend to zero. Let $`Z_\alpha=\sum e_i\alpha^i`$. One has $`\mathbb E|\sigma Z_\alpha|^{2k}\ll_{P,k} w_\sigma^{2k}`$. For the centered sum, expand the moment: every occurring index must be repeated at least twice, and summing over the finitely many partitions of $`2k`$ slots gives the bound by the squared-coefficient sum to the power $`k`$. The mean is $`O_P(w_\sigma)`$ by the geometric sum, also at neutral conjugates since none equals one. Cauchy–Schwarz over embeddings gives $`\mathbb E|\mathrm{Tr}(\gamma Z_\alpha^k)|^2\ll_{P,k}r^2`$, proving $`L_k\ll_{P,k} r^2`$ by $`1-\cos t\le t^2/2`$. The trivial upper bound one suffices for $`kCH\ge1`$.

For the lower estimate, centered phases (in turns) from (2) have magnitude at most $`C_k\sqrt L`$. If this is below a sufficiently small constant depending on $`P`$, their recurrence $`P`$ holds exactly on the interval of $`m`$ indices by the integer carry bound. Its initial $`d`$ values determine a unique trace functional on the power basis, hence a $`\gamma\in I^\vee`$ with

~~~math
 v_j=\mathrm{Tr}(\gamma\alpha^j),\qquad
 v_j\equiv k!b x^j/p\pmod1,\qquad |v_j|\le C_k\sqrt L
      \quad (j_0\le j< j_0+m).
~~~

Here powers from $`j_0`$ form a basis of $`O`$ since $`\alpha`$ is a unit. The trace functional agrees modulo one with the indicated residue character on that basis, proving membership in $`I^\vee`$ and nonvanishing. Inverting the fixed Vandermonde matrix on the first and last $`d`$ sites gives $`|\sigma\gamma|\ll_{P,k}\sqrt L/\max(1,|\sigma\alpha|^{m-1})`$. The norm bound therefore gives $`L\gg_{P,k}\min(1,(\exp(mH)/p)^{2/d})`$. For $`kCH\ge1`$ this proves (3).

For $`kCH<1`$, choose a phase achieving $`L=L_k^*`$. The monomial upper bound just proved makes $`n^k\sqrt L\to0`$. Partition the sites among $`k`$ blocks $`I_1,\ldots,I_k`$ by distributing consecutive chunks of $`d`$ sites cyclically, including any final incomplete chunk. In each block take the difference $`D_l`$ of two independent fair sums, lifted to $`O`$. Form the alternating phase over the $`2^k`$ ways of choosing one of the two words per block. Its mixed difference is $`k!b\prod_l D_l`$ after reduction. Each of the $`2^k`$ vertices has the same original marginal law, so the same squared triangle inequality as in (2) gives

~~~math
       \mathbb E\left|\exp\big(2\pi i\,\mathrm{Tr}(\gamma\textstyle\prod_l D_l)\big)-1\right|^2
                        \le 2\cdot4^k L .
~~~

The trace inside the exponential is bounded by $`C_kn^k\sqrt L=o(1)`$ pointwise: expanding the product uses one site per block so every sum of exponents lies in the interval of (2). The square of the trace is therefore bounded by an absolute constant times the square on the left. Independence and the variance $`1/2`$ of a difference digit give

~~~math
     L\gg_k \sum_{i_l\in I_l}
           |\mathrm{Tr}(\gamma\alpha^{i_1+\cdots+i_k})|^2
       \gg_{P,k}\sum_\sigma |\sigma\gamma|^2 w_\sigma^{2k}.
~~~

For the second inequality the matrix $`A_l=( (\sigma\alpha)^i )_{i\in I_l,\sigma}`$ satisfies $`A_l^* A_l\ge c_{P,k}\,\mathrm{diag}(w_\sigma^2)`$ in positive semidefinite order. In each complete $`d`$-site chunk this follows by Vandermonde inversion at its first index. Summing the resulting geometric progressions with step $`kd`$ gives a constant fraction of the full squared weights, including for neutral roots and at both ends of the word. The matrix for the product sum is the tensor product of the $`A_l`$, acting on the coefficient tensor supported on the diagonal embeddings with entries $`\sigma\gamma`$. Positivity under tensor products gives the stated inequality. Arithmetic-geometric mean and $`|N\gamma|\gg_P 1/p`$ now bound the right side below by a constant times $`r^2`$. This proves (3) also for the most biased degree-$`k`$ polynomial with arbitrary coefficients modulo $`p`$.

## Maximizing over multipliers

At $`n=\lceil\log_2 p\rceil`$, (3) gives the fixed-source exponent $`(1-k\log_2 M(P))_+/d`$. Any sequence of eligible multipliers with a positive limiting exponent along a subsequence lies in the finite list from (2) for some fixed $`e>0`$. Passing to a further subsequence selects one unit polynomial, giving the upper bound in (1), including for $`L_k^*`$. Conversely every fixed nontorsion unit has scalar reductions on a positive density of primes by complete splitting. In a dyad $`X<p\le2X`$, the primes for which any such root has order below $`T_p`$ divide the product of the nonzero integers $`N(\alpha^j-1)`$ through $`j\le O((\ln X)^2)`$. The log of that product is $`O_P((\ln X)^4)`$, since $`\ln|N(\alpha^j-1)|\le d\ln2+jH`$. Thus omitting those primes preserves positive density. Applying (3) gives the reverse bound. A positive supremum is attained since the expression is at most $`1/d`$, and bounded-degree monic polynomials with $`M(P)\le2`$ form a finite set by their elementary symmetric coefficient bounds. [Chebotarev density theorem](https://encyclopediaofmath.org/wiki/Chebotarev_density_theorem)

## The first three exponents

Write $`E_k`$ for the common value in (1), $`\rho`$ for the plastic number (the real root of $`T^3-T-1`$), and $`\tau`$ for the degree-ten Lehmer number. The first three exponents are

~~~math
       E_1=\frac{1-\log_2\rho}{3},\qquad
       E_2=\frac{1-2\log_2\rho}{3},\qquad
       E_3=\frac{1-3\log_2\tau}{10}.
~~~

The respective values exceed $`0.1981`$, $`0.06287`$ and $`0.02973`$. The bound $`1/d`$ excludes degrees at least $`6,16,34`$ respectively. Through the remaining degrees, the proved small-measure census gives $`M\ge\tau`$ in degrees 10 through 33. In degrees three through nine, sources of measure at least $`\rho`$ are dominated by the plastic cubic; the only smaller measure to compare there is the degree-eight value between $`1.2806`$ and $`1.281`$. The least quadratic is the golden ratio. Substituting these bounds, with $`1.3247<\rho<1.3248`$ and $`1.17628<\tau<1.17629`$, gives the three maxima. Power substitutions preserve the measure and increase the degree. At $`k=4`$ the benchmark gives $`E_4\ge(1-4\log_2\tau)/10>1/159`$, so deciding the exact fourth exponent requires only degrees through 158. At $`k=5`$ the benchmark gives zero, and that finite cutoff argument no longer applies. [Census and low-degree comparisons](../2026-12-15/the-exact-overlap-of-two-digit-blocks-at-fixed-prime-field-radices.md) · [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872)

## Recovering all the ordinary subset-sum equalities

Fix $`e>0`$. If even one degree-$`k`$ phase has deficit at most $`p^{-2e}`$, then at every sufficiently large eligible prime the entire ordinary binary partition on the first $`n=\lceil\log_2p\rceil`$ positions agrees with that at a marked nontorsion unit $`\alpha`$ satisfying

~~~math
                    k\log_2 M(\alpha)+e\deg\alpha\le1 .                \tag{4}
~~~

Indeed (2) first gives a finite list independent of $`p`$. Formula (3) excludes, for all sufficiently large $`p`$ at once, every member whose fixed-source exponent is smaller than $`e`$. For the remaining members $`M(\alpha)<2`$. If a signed difference $`A`$ of two width-$`n`$ words does not vanish at $`\alpha`$, its nonzero integral norm has magnitude at most $`n^{\deg\alpha}M(\alpha)^{n-1}<p`$ for all sufficiently large $`p`$, uniformly on this finite list. Such a difference cannot vanish at the marked residue. The converse holds by reduction. Thus (4) recovers the full partition, including the multiplicity of each endpoint.

For example, already at $`e\ge1/55`$, (4) bounds the degree by 54. The proved census gives $`M(\alpha)\ge\tau`$ on this range. The ordinary support then has at least $`\tau^{0.44 n}`$ elements for every sufficiently large prime satisfying the test. To see the last bound, the published native binary growth rate is at least $`0.44\ln\min(2,M(\alpha))`$ in natural logarithms, and submultiplicativity makes every finite-width rate at least its limit. [Native binary lower bound, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1) · [Low-degree measure bound](https://doi.org/10.1080/10586458.2008.10128872)

## One coefficient of the subset product, on a single cardinality layer

The exponents in (1) and the sharper fixed-source estimates (3) hold for a statistic defined by the ordinary subset generating polynomial. Choose a random set of positions $J$ and observe

~~~math
        W_k(J)=[T^k]\prod_{i\in J}(1+x^iT)
              =\sum_{\substack{i_1<\cdots< i_k\\ i_1,\ldots,i_k\in J}}x^{i_1+\cdots+i_k}.
~~~

One may use the fair cube law, or draw $`J`$ **uniformly among the subsets of one prescribed size** $`h`$ with $`\theta n\le h\le(1-\theta)n`$ for any fixed $`0<\theta<1/2`$. With either law use $`1-\max_{s\ne0}|\mathbb E e_p(s W_k(J))|`$ in (1) and (3). The same claims hold on this single layer for $`(\sum_{i\in J}x^i)^k`$ and for the minimum deficit over all scalar polynomial phases of exact degree $`k`$ of that sum. The constants can also depend on $`\theta`$, uniformly in the choice of $`h`$. For the subset product, its multilinear part of degree $`k`$ in the indicators agrees with that of the $`k`$th power divided by $`k!`$. Their difference has Boolean degree at most $`k-1`$. Thus their top mixed differences agree after this scalar normalization.

For the pointwise lower bound on the fixed-size layer, choose $`k`$ disjoint adjacent pairs $`(i_l,i_l+1)`$. The event that exactly one site is chosen in each pair has probability $`2^k\binom{n-2k}{h-k}/\binom nh\gg_{k,\theta}1`$. Conditional on that event and on the other sites, the pair orientations are independent fair bits. The mixed difference isolates a common nonzero multiple of $`(1-x)^k x^{\sum_l i_l}`$; for the phase $`sW_k`$ that multiple is $`s`$. Average the squared distances over the outside sites given the exactly-one event. This conditional mean is at most the original mean divided by the probability of that event. The sums of starting indices cover every integer from $`k(k-1)`$ to $`k(n-2)-k(k-1)`$ by adding nondecreasing offsets between $`0`$ and $`n-2k`$ to $`0,2,\ldots,2k-2`$. The resulting window length is $`kn-O_k(1)`$. Even for $`k=1`$ it omits only one of the $`n`$ sites needed in the finite-list theorem. The exponent and unit-recovery proofs therefore apply, using that theorem's allowance for erasures. At a fixed nontorsion source $`x\ne1`$ for all large reducing primes.

For the upper bound at a fixed unit, the power sums $`A_b=\sum_{i\in J}(\sigma\alpha)^{bi}`$ satisfy $`\mathbb E|A_b|^{2k}\ll_{P,k} w_\sigma^{2kb}`$, $`1\le b\le k`$, also on the single layer. Off the unit circle this follows from the deterministic geometric sum of absolute values. At neutral conjugates the mean is bounded since $`(\sigma\alpha)^b\ne1`$. Exposing a sample without replacement gives a martingale with bounded differences for each of the real and imaginary parts: interchanging two labels changes their final sum by at most two. Its Gaussian tail at scale $`\sqrt n`$ gives the stated moment; independent fair sampling has the same bound by the preceding moment argument. Newton's identities express the lift of $`W_k`$ as a fixed linear combination of products $`\prod_b A_b^{r_b}`$ with $`\sum_b b r_b=k`$. Hölder's inequality gives $`\mathbb E|\sigma W_k|^2\ll_{P,k} w_\sigma^{2k}`$, as required in the Minkowski bound.

For the neutral factor in the lower bound on the layer, omit $`O_{P,k}(1)`$ sites at either end and divide the remainder into chunks of length $`2d`$, where $`d=\deg P`$. In each chunk pair its first $`d`$ sites with the corresponding sites $`d`$ steps later. Distribute whole chunks cyclically among $`k`$ blocks. Condition on the number chosen in each pair and all unpaired sites. Each pair containing exactly one choice now has an independent fair orientation. Draw two independent sets of orientations in every block conditional on these counts. Each of the $`2^k`$ resulting vertices has the original layer law after averaging over the counts. The product of the block differences uses one active pair per block. Its phase after lifting is the trace attached to the adjacent-pair test, multiplied inside the trace by the fixed nonzero algebraic integer $`((1-\alpha^d)/(1-\alpha))^k`$. Indeed the $`d`$-step pair contributes $`1-x^d`$ in place of $`1-x`$. Omitting a fixed number of boundary sites ensures all powers in the expansion, including the shifts from $`(1+\alpha+\cdots+\alpha^{d-1})^k`$, remain in the interval controlled by the adjacent-pair test. The mixed trace is then $`O_{P,k,\theta}(n^k\sqrt L)=o(1)`$ in the subcritical regime, as above.

Conditional second moments select the diagonal tuples of active pairs. Averaging over the counts retains each tuple with the same probability $`2^k\binom{n-2k}{h-k}/\binom nh`$. Each block again has full $`d`$-site Vandermonde chunks of starts spaced by $`2kd`$, so its Gram matrix dominates a fixed multiple of the full squared weights. The extra algebraic integer is fixed and nonzero at every embedding. The same tensor lower bound proves (3). For the fair cube and $`W_k`$, the original unrestricted disjoint-block proof applies directly by the common top-degree part.

At any eligible mark with deficit at most $`p^{-2e}`$ in these tests, (4) still recovers the ordinary partition. There are exponentially many distinct ordinary endpoints even on the prescribed layer. Indeed the finite list has a common stride $`s\ge2`$ such that each source has a conjugate $`\beta`$ with $`|\beta|^s\ge2`$. Use a positive fraction of disjoint pairs $`(sj,sj+1)`$, with their number at most $`\min(h,n-h)`$, choosing one element per pair and filling the remaining weight on fixed other sites. Differences of the resulting sums are $`1-\beta`$ times signed differences in the separated powers $`\beta^{sj}`$. The largest differing power dominates the earlier ones, and the exact partition transfers their distinctness to the marked prime.
