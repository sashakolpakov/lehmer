# A level-sixteen Eisenstein profile on growing windows of score coefficients

For a minimal polynomial $`P`$ of a nontorsion unit, let $`P^{[m]}`$ have the powered conjugates as roots with multiplicity. Write $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$, with the coefficient one-norm, and $`u_m=2g_m-g_{2m}`$. The superscript zero denotes these same quantities for the degree-ten Lehmer polynomial alone. Let

~~~math
 F(q)=\sum_{m\ge1}u_m\frac{q^m}{1-q^{2m}},\qquad b_N=[q^N]F,\qquad
 c_N=\tau(N_{\rm odd}),\qquad
 a_N=(10+8\mathbf1_{8\mid N})(\ln2)c_N.
~~~

Here $`N_{\rm odd}`$ is the odd part and $`\tau`$ counts divisors. The sequence $`a_N`$ consists of the positive Fourier coefficients of an explicit real analytic Eisenstein series on $`\Gamma_0(16)`$ in the Bessel normalization below.

**Theorem.** There is a fixed $`0<\eta<1/16`$ such that in every sufficiently large interval $`[X,2X]`$, at least $`\gg X^{1-8\eta}/\ln X`$ primes $`\ell`$ satisfy, simultaneously at all integers $`1\le Q\le X^\eta`$,

~~~math
 \frac{b^0_{\ell Q}-b^0_Q-a_Q}{c_Q}=O(X^{-\eta}).
 \tag{1}
~~~

One can select these primes using the four benchmark angles alone. If the degree-ten benchmark is optimal, (1) holds with the unrestricted coefficients $`b`$ at all the same primes. If there exists any smaller measure, then uniformly for **all** primes $`\ell\in[X,2X]`$ and all these $`Q`$ once $`X`$ is sufficiently large,

~~~math
 \frac{b_{\ell Q}-b_Q-a_Q}{c_Q}\ge(46-8\mathbf1_{8\mid Q})\ln2 .
 \tag{2}
~~~

Consequently on the primes selected in (1), and for $`8\nmid Q`$, a limit inferior strictly below $`46\ln2`$ for the normalized difference of the unrestricted and benchmark increments would exclude a first drop. This upper estimate remains open. The benchmark in (1) reaches the lowest possible root-squaring defect for a polynomial of degree ten simultaneously throughout the first three two-adic valuation classes.

## The rational phase and its Eisenstein coefficients

Write $`\theta\in(\mathbb R/\mathbb Z)^4`$ for the arguments, in turns, of one root from each neutral conjugate pair of the Lehmer polynomial. They are independent modulo rational relations. For $`z`$ in the four-torus let $`S_z(T)=\prod_{j=1}^4(T^2-2\cos(2\pi z_j)T+1)`$. Factoring out the expanding and contracting roots gives, for some $`0<\rho<1`$,

~~~math
 u^0_m=V(m\theta)+O(\rho^m),\qquad
 V(z)=10\ln2+2\ln\|S_z\|_1-\ln\|S_{2z}\|_1 .
~~~

The function is Lipschitz because the coefficients are smooth and the coefficient norm stays at least two. Root squaring gives $`\|S_{2z}\|_1\le\|S_z\|_1^2`$, hence $`V\ge10\ln2`$. [Benchmark factorization and independence of the four angles](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#the-degree-ten-value)

Take $`z_*=(1,3,5,7)/16`$, so $`S_{z_*}=T^8+1`$. At odd multiples the eight roots are permuted. At multiples of two of valuation one or two the polynomials are respectively $`(T^4+1)^2`$ and $`(T^2+1)^4`$. At valuation three the polynomial is $`(T+1)^8`$, and at larger valuations it is $`(T-1)^8`$. Their coefficient norms in order are $`2,4,16,256,256`$. Therefore $`V(dz_*)=(10+8\mathbf1_{8\mid d})\ln2`$ at every positive integer $`d`$. Three is the maximum possible number of consecutive doubling steps at the floor for any point of this benchmark torus. Four such steps would square the norm four times, making the final norm at least $`2^{16}`$ while every neutral norm is at most $`2^8`$.

Write $`Q=2^v w`$ with $`w`$ odd. For $`\ell\nmid2Q`$ the Lambert series gives exactly

~~~math
 b_{\ell Q}-b_Q=\sum_{d\mid w}u_{2^v d\ell}.
 \tag{3}
~~~

The rational phase makes the corresponding sum of $`V(2^vdz_*)`$ equal to $`a_Q`$. Let $`\mathcal E`$ be the weight-zero level-two Eisenstein series with positive coefficients $`c_n`$ at spectral parameter $`1/2`$, in the basis $`\sqrt y K_0(2\pi n y)e^{2\pi i n x}`$. Then $`(\ln2)(10\mathcal E(z)+\sqrt8\,\mathcal E(8z))`$ has coefficients $`a_Q`$ because the dilation multiplies the coefficients at multiples of eight by $`\sqrt8`$ and $`c_{Q/8}=c_Q`$ there. Its level divides 16. [Construction of the level-two series](the-benchmark-score-on-the-divisors-of-almost-every-odd-integer.md#the-eisenstein-series-giving-the-normalization)

## Prime dilations in shrinking boxes

For some $`A\ge1`$ and every nonzero integer vector $`h`$, one has $`\|h\cdot\theta\|_{\mathbb R/\mathbb Z}\gg(1+\|h\|_\infty)^{-A}`$. This follows from the fixed algebraic phases and the theorem on linear forms in logarithms. Put $`\beta=1/(8A)`$ and take $`0<\|h\|_\infty\le X^\beta`$. Dirichlet approximation gives a reduced fraction $`a/q`$ with $`q\le X^{1/2}`$ and $`|q(h\cdot\theta)-a|\ll X^{-1/2}`$, with the usual stronger bound $`|h\cdot\theta-a/q|\le q^{-2}`$. The lower bound applied to $`qh`$ gives $`q\gg X^{1/(2A)-\beta}`$. The Vinogradov–Vaughan bound for the log-weighted prime sum through $`y`$ is

~~~math
 \ll (yq^{-1/2}+y^{4/5}+\sqrt{yq})(\ln(2y))^4 .
~~~

For $`X\le y\le2X`$ this gives $`O(X^{1-\sigma})`$ for some fixed $`\sigma>0`$, uniformly in $`h`$. Subtraction and partial summation give an average over primes in $`[X,2X]`$ of $`e^{2\pi i\ell h\cdot\theta}`$ of size $`O(X^{-\sigma})`$, using the prime number theorem for the denominator. The four-dimensional Erdős–Turán–Koksma inequality truncated at $`X^\beta`$ now bounds box discrepancy by $`O(X^{-\beta}+X^{-\sigma}(\ln X)^4)=O(X^{-\kappa})`$ for some $`\kappa>0`$. [Linear forms bound for these phases](a-power-saving-at-rational-cusps-for-bounded-winning-degrees.md) · [Prime exponential sum bound](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/plms.12520)

Choose $`0<\eta<\min(1/16,\kappa/8)`$. The box of radius $`X^{-2\eta}`$ about $`z_*`$ has volume $`16X^{-8\eta}`$, exceeding the discrepancy by a factor tending to infinity. This gives the asserted number of primes with $`\|\ell\theta-z_*\|_\infty<X^{-2\eta}`$, using distance modulo one in each coordinate. For each such prime, every $`j\le X^\eta`$ satisfies $`u^0_{j\ell}=V(jz_*)+O(X^{-\eta})`$ by Lipschitz continuity and exponential decay. Equation (3) proves (1). If the benchmark persists, the actual scores agree with its scores at all sufficiently large widths, so (3) gives the same conclusion for the actual increments even when $`Q`$ is small. After a drop every sufficiently late winner has degree at least 56 by the low-degree census. For a winner of degree $`d_m`$, root squaring gives $`u_m\ge d_m\ln2`$. Applying this at the sampled widths proves (2). [Degree comparison after a first drop](testing-the-first-drop-against-one-level-two-eisenstein-series.md#positivity-and-the-exact-limiting-measure)

## A single coefficient increment certifies ordinary binary growth

For any odd prime $`\ell`$ and positive integer $`Q`$ coprime to it, the strict inequality

~~~math
                 b_{\ell Q}-b_Q<56(\ln2)c_Q
                 \tag{4}
~~~

implies more than $`e^{n/55}`$ distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$ at every prime $`p`$ and multiplier of order at least $`n=\lceil\log_2 p\rceil`$ with $`n\le3\ell\,2^{v_2(Q)}/2`$. This implication applies regardless of the benchmark phases. Thus (1) locates growing simultaneous windows where (4) would hold with a margin of at least $`(38\ln2-o(1))c_Q`$ on the benchmark branch.

In fact (4) and (3) give at least one $`m=2^{v_2(Q)} d\ell`$ with a winning degree below 56. Every nontorsion unit of such degree has log measure at least $`\lambda=\ln M(P_0)`$, so $`g_m\ge m\lambda`$. If the claimed subset count failed, then $`n\ge256`$ and the fixed-scale inverse would supply a marked unit of degree $`D\le(\ln p)/12`$ and log measure $`H<3/160`$. Testing it in the score then gives

~~~math
 \frac{g_m}{m}\le H+\frac{2D\ln2}{m}
 <\frac{3}{160}+\frac{(\ln2)^2}{4}<\lambda .
~~~

Here $`n/m\le3/2`$. For an elementary check of the last strict inequality, $`\ln2<7/10`$ gives a bound below $`1/7`$, while the positive benchmark root exceeds $`7/6`$ by substitution in its polynomial and $`\ln(7/6)>1/7`$. This contradiction proves the all-prime assertion. Proving (4) at arbitrarily large odd primes $`\ell`$ with any admissible $`Q`$ would yield the stated exponent without a width cutoff. [Fixed-scale inverse at the natural prime width](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## A level-two profile for every attained infimum

There is an attainment criterion for the unrestricted series. For a fixed positive integer $`L`$, form $`F^{(L)}`$ by replacing $`u_m`$ in $`F`$ by $`u_{Lm}`$, and let $`b^{(L)}_n`$ be its coefficients. These are determined by the original Fourier coefficients since $`u_m=\sum_{d\mid m_{\rm odd}}\mu(d)b_{m/d}`$. The infimum of log measure is attained if and only if for some fixed $`L\ge1`$, $`C<\infty`$ and $`0<\epsilon<1/2`$, every sufficiently large $`[X,2X]`$ contains a prime $`\ell`$ with

~~~math
 \sup_{1\le Q\le X^\epsilon}
 \left|\frac{b^{(L)}_{\ell Q}-b^{(L)}_Q}{c_Q}-C\right|\ll X^{-\epsilon}.
 \tag{5}
~~~

The model in (5) is the single level-two Eisenstein series $`C\mathcal E`$. In the attained case a choice of $`C`$ is $`(\ln2)\min_P(\deg P+t_P)`$, where $`t_P`$ counts the unit-circle conjugates, and the minimum ranges over the finite pool of attaining units of degree at most twice the least attaining degree, identified by their minimal polynomials.

Indeed, writing the attained infimum as $`h`$, all sufficiently late winners come from this pool and $`g_m=mh+f(v^m)+O(\rho^m)`$, with $`0<\rho<1`$. Here $`v`$ collects their neutral conjugates, and $`f`$ is the minimum of the degree penalties plus the log neutral coefficient norms. These functions are Lipschitz, and $`f(1)=C`$ since all neutral factors at the identity are $`T-1`$. Let $`L`$ be the order of the component group of the closed group generated by $`v`$. Then $`v^L`$ generates a dense subgroup of the identity torus. Choose a character basis there consisting of restrictions of ambient monomials. Their values at $`v^L`$ are algebraic, and no nontrivial integer combination of their arguments is rational. The argument with prime sums above, in the fixed torus dimension, gives a power-saving discrepancy. Choose $`\epsilon>0`$ small enough that a box of radius $`X^{-2\epsilon}`$ about the identity contains an orbit point at a prime $`\ell\in[X,2X]`$. In dimension zero every prime works. Then $`f(v^{Lj\ell})=C+O(X^{-\epsilon})`$ uniformly for $`1\le j\le2X^\epsilon`$, giving $`u_{Lj\ell}=C+O(X^{-\epsilon})`$ up to $`j\le X^\epsilon`$. Equation (3) with the shifted weights proves (5). [Finite candidate pool and neutral factorization](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#why-the-limit-exists-at-every-attained-infimum) · [Algebraic coordinates on the connected torus](when-the-unrestricted-scores-admit-a-periodic-divisor-correction.md#component-means-for-the-actual-winners)

Conversely an unattained infimum forces every winning degree to tend to infinity, hence $`u_m\to+\infty`$ by root squaring. At $`Q=1`$ the increment in (5) is $`u_{L\ell}`$. Even a bounded subsequence there would imply attainment. The forward direction supplies simultaneous two-sided coefficient control on a growing interval and identifies its modular profile.
