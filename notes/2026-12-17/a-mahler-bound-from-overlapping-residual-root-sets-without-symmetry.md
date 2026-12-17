# A Mahler bound from overlapping residual root sets without symmetry

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit, $`d=\deg P`$ and $`H=\ln M(P)`$. Suppose no quotient of distinct conjugates is a root of unity. This hypothesis holds for the powered coefficient-score winners. [Power stability of winners](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

At an auxiliary prime $`\ell`$, replace each residual root by its prime-to-$`\ell`$ root-of-unity lift, with the same multiplicity, and form the monic polynomial $`C_\ell`$ on these lifts. Frobenius invariance gives $`C_\ell\in\mathbb Z_\ell[T]`$. Choose any integer $`s_\ell\ge1`$ such that $`P\equiv C_\ell\pmod{\ell^{s_\ell}}`$. Precision one is always available. For any occupied residual order $`t`$, write $`u_x`$ for the multiplicity of each primitive $`t`$th root $`x`$ in the residue field closure, assigning zero to missing roots. Define

~~~math
 A_j=\{x:u_x\ge j\},\qquad b_j=|A_j|,\qquad
 d_{\ell,t}=\sum_{j\ge1}b_j,\qquad
 \rho_{\ell,t}=\frac{\sum_{j\ge1} b_j^2}{\varphi(t)d_{\ell,t}} .
~~~

All the sets and sizes in this definition depend on $`\ell,t`$. The number $`\rho_{\ell,t}`$ is a degree-weighted average of the fractions of primitive roots present in the successive layers. With squarefree reduction at that order it is simply the occupied fraction.

**Finite theorem.** Choose any finite set of auxiliary primes, and any $`k\ge1`$ distinct test primes $`q`$ with $`q-1\ge2k`$. Using $`v_+=\max(v,0)`$, put

~~~math
 W_k=\sum_\ell s_\ell\ln\ell\sum_t\frac{d_{\ell,t}}d
                \left(\rho_{\ell,t}-\frac1k\right)_+,
~~~

~~~math
 W'_k=\sum_\ell s_\ell\ln\ell\sum_{t,j}\frac{b_j}d
                 \left(\frac{b_j}{\varphi(t)}-\frac1k\right)_+ .
~~~

Then

~~~math
       kW_k\le kW'_k\le \ln(dk)+2\left(1-\frac1{dk}\right)H\sum_q q .       \tag{1}
~~~

No residual stabilizer index enters the inequality. Taking the positive part in each layer allows dense layers to contribute even when sparse layers at the same order carry much of the degree.

### Counting ordered pairs of powered roots

The polynomial $`D(T)=\prod_q P^{[q]}(T)`$ has $`dk`$ distinct complex roots, with $`P^{[q]}`$ defined by raising all roots of $`P`$ to the $`q`$th power. Within one powered polynomial, repetition contradicts the root-quotient hypothesis. Across different powers, equality would give $`q h(\alpha)=q' h(\alpha)`$ for the positive absolute logarithmic height of a root $`\alpha`$ of $`P`$. Hadamard's bound applied to the Vandermonde determinant gives

~~~math
 \ln|\mathop{\mathrm{disc}}(D)|\le dk\ln(dk)+2(dk-1)H\sum_q q .                  \tag{2}
~~~

Fix $`\ell,t`$ and write $`s=s_\ell`$, $`v(\ell)=1`$. Over the unramified ring containing the lifts, Hensel factorization separates the distinct residue values. The monic factor above a value $`x`$ of multiplicity $`u_x>0`$ is congruent to $`(T-\omega_x)^{u_x}`$ modulo $`\ell^s`$, where $`\omega_x`$ is its lift. Hence each of its roots is within valuation distance $`v(\alpha-\omega_x)\ge s/u_x`$. Integer powering preserves this lower bound, including when the test prime is $`\ell`$. Whenever a bucket of $`u_x`$ roots and one of $`u_y`$ roots power to the same lifted value, all $`u_xu_y`$ cross differences have valuation at least $`s/\max(u_x,u_y)`$. For disjoint buckets of powered roots their total contribution is at least $`s\min(u_x,u_y)`$, one copy of $`s`$ for each layer containing both original values. [Hensel precision and the discriminant upper bound](a-mahler-measure-bound-from-congruences-of-the-euler-product-to-modular-products.md#one-discriminant-counts-all-the-congruences)

Let $`a`$ of the $`k`$ test primes be coprime to $`t`$ and fix a nonempty layer $`A_j`$ of size $`b=b_j`$. For those primes the map $`x\mapsto x^q`$ permutes the $`\varphi(t)`$ primitive roots. Write $`A_j^{[q]}=\{x^q:x\in A_j\}`$. The sum of $`|A_j^{[q]}\cap A_j^{[q']}|`$ over ordered distinct primes in this set is nonnegative and at least

~~~math
     \frac{a^2b^2}{\varphi(t)}-ab .
~~~

Indeed Cauchy–Schwarz applied to the sum of their indicators gives the first term before the $`a`$ diagonal sets of size $`b`$ are removed. This counts cross differences between different powered polynomials. An original bucket may be compared with itself across two different test primes since the complex powered roots are distinct.

For each remaining prime $`q\mid t`$, count within the **one** corresponding powered polynomial. The map on the primitive roots surjects onto the $`\varphi(t/q)`$ primitive roots of order $`t/q`$. Each fiber has size $`f=\varphi(t)/\varphi(t/q)\ge q-1`$. Write $`b_F=|A_j\cap F|`$ for these fibers. Use only ordered pairs of **different original residue values** in the same fiber. The number at this layer is nonnegative and at least

~~~math
     \sum_F b_F(b_F-1)\ge \frac{f b^2}{\varphi(t)}-b .
~~~

Discarding every same-bucket pair also discards all actual-root diagonals. The previous valuation estimate pays $`s`$ for each of the retained layer pairs. Distinct orders use disjoint ordered pairs of original roots, even when powered values at different orders coincide. Cross-polynomial and within-polynomial counts use disjoint pairs as well.

Since $`f\ge q-1\ge2k`$ and $`a^2+2k(k-a)\ge k^2`$, the two counts together contribute at least

~~~math
               s\left(\frac{k^2b^2}{\varphi(t)}-kb\right)_+
~~~

at this layer. The charges across layers of a given pair add to at most its available total valuation by the minimum multiplicity formula above. Summing over layers, orders and primes, with weights $`\ln\ell`$, gives $`dk^2 W'_k\le\ln|\mathop{\mathrm{disc}}(D)|`$. Convexity gives $`W_k\le W'_k`$, proving (1).

### A positive gap from residual density

Fix $`D_0\ge1`$ and set

~~~math
 W=\sum_\ell s_\ell\ln\ell\sum_{t:\rho_{\ell,t}\ge1/D_0}
                       \frac{d_{\ell,t}}d\rho_{\ell,t}.
~~~

For $`k>D_0`$, inequality (1) implies $`(k-D_0)W\le\ln(dk)+2H\sum_q q`$. Along a sequence of degrees tending to infinity let $`S_d=\sqrt{\ln d\,\ln\ln d}`$. For every fixed $`\lambda>0`$,

~~~math
       \liminf W/S_d\ge\lambda\quad\Longrightarrow\quad
                      \liminf H\ge\lambda^2/2 .                            \tag{3}
~~~

Take $`X=cS_d`$ and all test primes in $`[4X/\ln X,X]`$. The prime number theorem gives $`k\sim X/\ln X`$, $`\sum_q q\sim kX/2`$, and $`q-1\ge2k`$ eventually. On a subsequence realizing a finite lower limit of $`H`$, division by $`(k-D_0)S_d`$ yields $`W/S_d\le 1/(2c)+cH+o(1)`$. Taking $`c=1/\lambda`$ proves (3). If a residual multiplicity function has stabilizer index $`e`$, every nonempty layer is a union of its orbits of size $`\varphi(t)/e`$. Thus $`\rho_{\ell,t}\ge1/e`$ and the estimate includes the bounded-index criterion. [Prime range and earlier weighted stabilizer bound](a-mahler-measure-bound-from-congruences-of-the-euler-product-to-modular-products.md#optimizing-the-prime-range)

For example, if the reduction at one auxiliary prime is squarefree and contains at least half the primitive roots of every occupied order, (3) gives $`\liminf H\ge\lambda^2/2`$ as soon as $`s_\ell\ln\ell\ge 2\lambda S_d`$. No invariance beyond Frobenius is required. Taking $`\lambda=3/5`$ gives $`\liminf H\ge9/50`$, strictly above the log measure of the degree-ten benchmark. For a reciprocal polynomial the precision in this test can also be read from the Euler products $`\prod_{n\ge1}P^\vee(q^n)`$ and $`\prod_{n\ge1}C_\ell^\vee(q^n)`$, where $`F^\vee(T)=T^{\deg F}F(1/T)`$. Congruence of local factors propagates to all coefficients, and the first coefficient of local disagreement survives in the product. After choosing a complex realization of the roots of unity, the second product consists of Siegel and eta factors up to normalization. [Euler products and the modular comparison](a-mahler-measure-bound-from-congruences-of-the-euler-product-to-modular-products.md#what-the-congruence-measures-in-the-generating-function)

### Residual patterns with unbounded stabilizer index

These dense reductions occur for actual reciprocal, irreducible, power-stable unit polynomials even with fixed $`\ell=3`$. Let $`t`$ be a product of $`h\ge4`$ distinct primes greater than three. In $`G=(\mathbb Z/t)^\times`$ put $`J=\langle3,-1\rangle`$. The quotient of $`G`$ by squares has rank $`h`$, hence $`e=[G:J]\ge 2^{h-2}`$. Choose the primitive roots with exponents in $`G\setminus J`$, each once. This set is Frobenius invariant, is closed under inversion and has stabilizer exactly $`J`$. Its occupied fraction is $`1-1/e`$. The monic polynomial $`C`$ of their order-$`t`$ lifts is reciprocal over $`\mathbb Z_3`$ of even degree $`d=2v`$ and constant term one.

For any prescribed $`s\ge1`$ construct a monic reciprocal $`P\in\mathbb Z[T]`$ congruent to $`C\bmod 3^s`$ and to $`(T+1)^d+2T^v\bmod4`$. For each positive integer $`A`$, take each independent interior coefficient in its CRT class nearest to that of

~~~math
                      \prod_{i=1}^v(T^2-iAT+1),
~~~

and reflect it to the paired coefficient. The leading and constant coefficients are one. The resulting $`P(T+1)`$ is Eisenstein at two, since its reduction is $`T^d`$ and $`P(1)\equiv2\bmod4`$. With $`d,s`$ fixed, as $`A\to\infty`$ the rescaled polynomial $`A^{-d}P(Ay)`$ converges coefficientwise to $`y^v\prod_{i=1}^v(y-i)`$. Its simple positive roots near $`1,\ldots,v`$ give $`v`$ distinct real roots of $`P`$ greater than one. Their reciprocals complete the roots. All are positive and distinct, so no quotient of two distinct roots is torsion. Choosing $`s`$ to satisfy the example's precision threshold yields the claimed positive lower bound with $`e\to\infty`$. The construction demonstrates realizability of the residual condition. Whether unrestricted small-measure candidates accumulate enough overlap for (3) remains open.
