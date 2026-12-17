# The rank of the periodicity defect of a candidate's theta series

The degree-ten benchmark has log measure about $`0.16236`$. In the first-drop reduction, an index $`m`$ is retained if $`G_{64m^6}/1024`$ is odd, where $`G_n`$ minimizes the product of $`2^{\deg P}`$ and the coefficient one-norm of the polynomial with roots raised to power $`n`$. If the benchmark persists, the retained indices are exactly the positive nonmultiples of 31. The normalized divisor-sum series is then exactly the weight-two Eisenstein series $`(31E_2(31z)-E_2(z))/24`$. A strict improvement leaves only finitely many retained indices. The test below uses a different series, built from each competing polynomial before taking that minimum. [Score parity, the level-31 series and the effect of a first omission](a-fixed-scattering-pole-for-the-divisor-sums-of-the-score-series.md#the-two-sets-of-indices)

Let $`P`$ be the monic irreducible reciprocal minimal polynomial of a nontorsion algebraic unit, of degree $`d=2D`$ with constant term one. Write $`H=\log M(P)`$. Define the binary sequence by its generating function.

~~~math
 \sum_{r\ge0}b_r X^r=\frac{X^{D-1}(1+X)}{\bar P(X)},\qquad
 \bar P=P\bmod2,\qquad E=\frac{\bar P}{\gcd(1+X,\bar P)}.
~~~

These are the odd-square coefficients of the candidate's theta series $`\Theta_P`$. Its integer coefficients at $`(2r+1)^2`$ include a sign $`(-1)^r`$, which disappears modulo two. The **rank** of a sequence here is the dimension of the span of its forward shifts, or equivalently the order of its shortest linear recurrence. The zero sequence has rank zero. Put $`R_k=\mathop{\mathrm{rank}}(b_{r+k}-b_r)`$ for $`k\ge1`$. [Construction of the candidate's theta series](the-least-unary-theta-level-of-a-reciprocal-candidate.md)

For every $`k\ge1`$ one has

~~~math
 R_k=\deg E-\deg\gcd(E,X^k-1),\qquad
 4kH\ \ge\ \bigl(3(\deg E-R_k)-d\bigr)\log 2.                 \tag{1}
~~~

A degree-six auxiliary polynomial also gives

~~~math
 6kH\ \ge\ 5(\deg E-R_k)\log 2-d\log\frac{16}{3\sqrt3}.       \tag{2}
~~~

If $`d\ge56`$ and $`R_k\le3d/8`$ at **any** $`1\le k\le d`$, this gives $`H\ge ((85/28)\log 2-\log(16/(3\sqrt3)))/6>\log(1.1763)`$. Thus every strict first-drop winner must have $`R_k>3d/8`$ for every $`k\le d`$. The degree cutoff in this application comes from the published low-degree measure census together with the score comparison for dyadic widths at least 64. Those winners have degree at least 56 and measure strictly below the degree-ten benchmark, whose measure is less than $`1.1763`$. Formulas (1) and (2) apply in every degree under the stated hypotheses. [Degree and measure of a strict winner](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) · [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872)

Only finitely many theta coefficients are needed for this test on a given polynomial. The matrix

~~~math
             (b_{i+j+k}-b_{i+j})_{0\le i,j\lt d}
~~~

has rank exactly $`R_k`$ over $`\mathbb F_2`$. The recurrence of order at most $`d`$ makes the first $`d`$ entries determine each sequence in the shift span, and the first $`d`$ shifts of the difference span it. Thus for all $`k\le d`$, readings with $`0\le r\le 3d-2`$ suffice.

## The shift and the norm

The defining rational function is proper and has reduced denominator $`E`$ since $`\bar P(0)=1`$. Thus its least shift annihilator is the reciprocal of $`E`$, equal to $`E`$ since both $`\bar P`$ and $`1+X`$ are reciprocal. In the cyclic shift module $`\mathbb F_2[X]/E`$, the sequence corresponds to the generator $`1`$ and its $`k`$-step difference to $`X^k-1`$. The latter has annihilator $`E/\gcd(E,X^k-1)`$. This proves the rank formula including multiplicities.

Write $`h_s=\deg\gcd(\bar P,X^s-1)`$. Multiplication by $`X^s-1`$ on $`\mathbb Z[X]/P`$ has a nonzero integer determinant divisible by $`2^{h_s}`$, by its nullity modulo two. The same holds for $`X^s+1`$. All determinants are nonzero since no conjugate is a root of unity. Multiply the three determinants for $`X^k-1,X^k+1,X^{2k}+1`$. Their product, the norm of $`\alpha^{4k}-1`$ for a root $`\alpha`$ of $`P`$, has absolute value at most $`2^d M(P)^{4k}`$. Since $`h_{2k}\ge h_k\ge\deg E-R_k`$, this proves (1). [Norm inequalities for every dyadic power](short-period-factors-of-the-unsigned-collision-gcd.md#what-one-short-period-contributes)

For (2) take $`A(Z)=(Z^2-1)^2(Z^2+1)`$. The two squared factors $`(Z-1)^2,(Z+1)^2`$ and the remaining $`Z^2+1`$ give $`v_2(\mathop{\mathrm{Norm}} A(\alpha^k))\ge4h_k+h_{2k}\ge5h_k`$. On the unit circle $`|A(e^{it})|=8\sin^2 t\,|\cos t|`$, whose maximum is $`16/(3\sqrt3)`$ at $`|\cos t|=1/\sqrt3`$. The maximum modulus principle for $`A(Z)`$ and its reciprocal polynomial gives $`|A(z)|\le (16/(3\sqrt3))\max(1,|z|)^6`$. Applying it to every conjugate of $`\alpha^k`$ proves (2). When $`R_k\le3d/8`$, we have $`(\deg E-R_k)/d\ge5/8-1/d\ge17/28`$ for $`d\ge56`$. The benchmark comparison after (2) follows from the integer inequality $`3^{42}10000^{168}>2^{27}11763^{168}`$.

## Best approximation at a fixed modular level

Let $`F`$ range over complex holomorphic forms of weight $`1/2`$ with the standard theta multiplier on $`\Gamma_1(16k^2)`$ and integer Fourier coefficients. Let $`c_r(F)=[q^{(2r+1)^2}]F\bmod2`$. Then

~~~math
 \min_F \mathop{\mathrm{rank}}\bigl(b-c(F)\bigr)
   = \sum_{G^e\parallel E,\ G^e\nmid X^k-1} e\deg G
   \ \ge\ R_k,                                                     \tag{3}
~~~

where the sum runs over the distinct monic irreducible factors $`G`$ of $`E`$ with their full multiplicities $`e`$. Consequently every model at every such level with $`k\le d`$ leaves more than $`3d/8`$ dimensions of error for a first-drop winner.

Indeed, Serre–Stark implies that the positive square-index coefficients of $`F`$ are periodic in the square root with period $`2k`$. A unary theta summand contributing there has dilation $`v^2`$ and primitive character of conductor $`f`$, with $`4v^2 f^2\mid16k^2`$. Its coefficient at $`u^2`$ vanishes unless $`v\mid u`$ and otherwise equals twice the character at $`u/v`$. Thus $`c(F)`$ is $`k`$-periodic. On a primary component $`G^e\parallel E`$ with $`G^e\nmid X^k-1`$, subtracting a $`k`$-periodic sequence preserves the full exponent $`e`$ in the least annihilator. Indeed its $`G`$-component is annihilated by a strictly smaller power of $`G`$. This proves the lower bound by the displayed sum. [Serre–Stark basis, Theorem 7.1 in Borcherds](https://math.berkeley.edu/~reb/papers/reflor/reflor.pdf#page=13)

For equality, keep the sum $`c`$ of the primary components of $`b`$ for which $`G^e\mid X^k-1`$. It is $`k`$-periodic. The bilateral sequence $`b`$ satisfies $`b_{-1-r}=b_r`$ by the reciprocal-pair formula. Reflection exchanges the components for $`G`$ and its reciprocal because it conjugates the shift to its inverse. The retained set is invariant under taking reciprocals, so uniqueness of the primary decomposition gives $`c_{-1-r}=c_r`$. Define $`C(u)=0`$ for even $`u`$, and let $`C(2r+1)`$ be the integer representative in $`\{0,1\}`$ of $`c_r`$. This is an even, $`2k`$-periodic function. The form $`\frac12\sum_{u\in\mathbb Z}C(u)q^{u^2}`$ then has integer coefficients, has $`c(F)=c`$, and belongs to the required space by the even periodic unary-theta construction. The omitted components have precisely the total rank on the right of (3). The inequality there also follows by applying the shift difference to $`b-c(F)`$, since a polynomial in the shift cannot increase rank. [Reflection symmetry and the modular lift of even periodic coefficients](the-least-unary-theta-level-of-a-reciprocal-candidate.md#proof-of-the-least-level)

The open step is to force a small shift rank at some $`k\le d`$ for every hypothetical winner, or to bound the measure in the complementary case.
