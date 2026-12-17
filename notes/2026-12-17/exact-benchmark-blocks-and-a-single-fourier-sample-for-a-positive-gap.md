# Exact benchmark blocks and a single Fourier sample for a positive gap

Let $`q>3`$ be an auxiliary prime, $`X=(q-1)/2`$, and $`I=\{X+1,\ldots,2X\}`$. For a monic minimal polynomial $`P`$ of a nontorsion algebraic unit, the score at $`r`$ is $`2^{\deg P}\|P^{[r]}\|_1`$, where all roots are raised to power $`r`$ with multiplicity. Write $`G_r`$ for the minimum score, $`T_r`$ for the score of the degree-ten Lehmer polynomial $`P_0`$, and $`h=\inf_P\ln M(P)`$. At level parameter $`N=3q`$ use the weight-two kernels $`B_r`$ and their CM ratio

~~~math
 C_X=\frac{\sum_{r\in I}(G_r/r)B_r(i)}
            {\sum_{r\in I}(T_r/r)B_r(i)} .
~~~

Let $`f_X`$ be its primitive integer minimal polynomial with positive leading coefficient, and $`U`$ the order-$`q`$ group of principal units represented by $`1+9qsi`$ for $`s\bmod q`$. [Definition of the modular forms](approximating-the-raw-score-series-by-holomorphic-modular-forms.md) · [Action of the principal units](wild-inertia-and-a-cubic-height-bound-for-the-square-torus-ratio.md)

**Exact finite-block test.** At every sufficiently large auxiliary prime, the following are equivalent.

* One nonidentity element of $`U`$ fixes $`C_X`$.
* The image of $`C_X`$ under the single principal unit $`1+9qi`$ is real.
* $`C_X=1`$, or equivalently $`G_r=T_r`$ at every index in $`I`$.
* $`q\nmid\deg f_X`$.
* At least one formal partial derivative of the primitive homogeneous $`f_X`$ is nonzero modulo $`q`$.

Each condition certifies more than $`e^{n/55}`$ distinct ordinary subset sums at every prime $`p`$ and multiplier of order at least $`n=\lceil\log_2p\rceil`$ with $`n\le72X`$. The mod-$`q`$ test thus decides whether there is a strict score decrease anywhere in the tested block.

## The exact common divisor of benchmark scores

There is an absolute integer $`L`$ such that on every interval $`J`$ of at least $`L`$ consecutive positive indices,

~~~math
 \gcd_{r\in J} T_r=2^{10}.
~~~

Write $`c_j(r)`$ for the coefficients of $`P_0^{[r]}`$, and let $`F(r)=\prod_{\sigma\in\{-1,1\}^{11}}\sum_{j=0}^{10}\sigma_j c_j(r)`$, with each factor the indicated signed sum. The coefficient norm $`\|P_0^{[r]}\|_1`$ is one of these signed sums. The sequence $`F(r)`$ satisfies a fixed integral linear recurrence whose trailing coefficient is a unit. Indeed, expand each coefficient into products of roots. Then $`F(r)`$ is a linear combination of $`r`$th powers of products of algebraic units. The finite set of possible bases is Galois stable if all possible products are retained. Its root polynomial is monic integral with constant coefficient $`\pm1`$. It annihilates the sequence under the forward shift. It follows by backward recurrence that any prime dividing the coefficient norms throughout a consecutive interval of at least the recurrence order divides $`F(1)`$. The nine nonzero coefficients of $`P_0`$ are signs. All signed sums at $`r=1`$ are therefore odd nonzero integers of magnitude at most nine. The only primes still possible are $`3,5,7`$.

Let $`A`$ be a companion matrix of $`P_0`$. It is invertible over the integers. Take $`k`$ with $`A^k=1\bmod105`$. There are bounded gaps between multiples $`r`$ of $`k`$ at which every powered root has argument of absolute value less than $`\pi/30`$. Indeed, along multiples of $`k`$ the phases rotate on the compact closure of a cyclic subgroup in a finite torus. Translates of this open neighborhood of its identity by inverse nonnegative powers cover the group and a finite subcover bounds the return gaps. At such indices every product of up to ten powered roots has positive real part. The real elementary symmetric functions are consequently positive and

~~~math
 \|P_0^{[r]}\|_1=\det(1+A^r)\equiv 2^{10}\pmod{105}.
~~~

Thus each sufficiently long interval contains an index at which all three remaining primes are excluded simultaneously. This proves the common-divisor assertion.

## From one modular symmetry to the original subset sums

Linear independence of the projective kernel values over the fixed field of $`U`$ proves that a nonidentity symmetry fixes $`C_X`$ exactly when $`G_r=cT_r`$ throughout $`I`$ with rational $`0<c\le1`$. For $`r\ge4096`$, every $`G_r`$ is divisible by $`2^{10}`$. Indeed the minimum through degree 19 equals $`T_r`$, and higher degrees contribute multiples of $`2^{20}`$. Therefore the common divisor just proved gives $`c=\gcd_{r\in I}G_r/2^{10}\in\mathbb Z`$, forcing $`c=1`$. Conversely if $`G_r=T_r`$ throughout the block then $`f_X(Z)=Z-1`$. [Independence over the fixed field](recovering-every-score-coefficient-from-one-wild-orbit.md) · [Bounded-degree minimum at ordinary widths](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

If a score differs, the group of order $`q`$ acts nontrivially on $`\mathbb Q(i,C_X)`$ over $`\mathbb Q(i)`$. This latter degree equals $`\deg f_X`$ since $`C_X`$ is real. Its degree is divisible by $`q`$ by the abelian ray class action. At least one principal local unit above $`q`$ acts by nontrivial wild inertia, including when the principal unit is a product of two local factors. The projective roots of $`f_X`$ then reduce in cycles of length $`q`$ at a place fixed by an inertia element of order $`q`$. Thus the homogeneous reduction is a $`q`$th power. For $`f_X(Z)=Z-1`$ the derivative is one. Finally $`G_{2X}=T_{2X}\ge M(P_0)^{2X}`$, so the all-prime transfer at a certified width gives the stated range $`n\le36(2X)`$. [Projective reduction in wild inertia](wild-inertia-and-a-cubic-height-bound-for-the-square-torus-ratio.md#a-necessary-congruence-at-the-moving-prime) · [Subset sums through 36 times a certified width](ordinary-subset-growth-far-beyond-one-certified-score-width.md)

The reality condition gives a test directly in the modular kernels. Write $`\sigma`$ for the Artin action of $`1+9qi`$ and $`\iota`$ for complex conjugation. The class field action gives $`\iota\sigma\iota^{-1}=\sigma^{-1}`$, because the product of this unit and its conjugate is one modulo $`9q^2`$. Since $`\iota C_X=C_X`$, reality of $`\sigma C_X`$ is equivalent to $`\sigma C_X=\sigma^{-1} C_X`$, or to $`\sigma^2 C_X=C_X`$. The odd prime order of $`\sigma`$ makes this exactly the first condition in the theorem. Equivalently, use the explicit shear with $`a=s=1`$ and test the single real expression

~~~math
 \mathop{\mathrm{Im}}\!\left(D_G^{1,1}\overline{D_T^{1,1}}\right)
 =\sum_{r\lt j}\frac{G_rT_j-G_jT_r}{rj}
       \mathop{\mathrm{Im}}\!\left(B_r^{1,1}\overline{B_j^{1,1}}\right).
~~~

Here $`D_A^{1,1}=\sum_{r\in I}(A_r/r)B_r^{1,1}`$, both indices in the sum lie in $`I`$, and the denominator $`D_T^{1,1}`$ is nonzero. At every sufficiently large prime width this expression vanishes exactly when the entire block agrees with the benchmark. In particular, representing that conjugate by the eigenvalue of a Hermitian matrix would certify the whole block. An independent reality proof at unbounded prime widths remains open.

## One sample detects an arbitrary positive threshold

Fix a rational $`b>1`$. Clip the score ratios at one, setting $`v_r=\min(1,G_r/b^r)`$. Let $`a\equiv1\bmod3,\ 3a\equiv2\bmod q`$ be the chosen scalar. At the square torus write $`B_r^{a,s}`$ for the transformed kernels under this scalar and $`1+9qsi`$. Choose $`\eta\in\{-1,1\}`$ with $`q\equiv\eta\bmod3`$, and specify one nonzero shear $`s_*`$ by $`27\eta s_*=1\bmod q`$. For $`s\ne0`$ write

~~~math
 S_s(v)=q\sum_{r\in I} v_r B_r^{a,s},\qquad
 \Pi_q(b)=\frac{|S_{s_*}(v)|^2}{\sum_{s\ne0}|S_s(v)|^2}.
~~~

There is an absolute $`c_0>0`$ such that for every fixed $`b>1`$ as above,

~~~math
 \begin{aligned}
  h\ge\ln b &\quad\Longrightarrow\quad \Pi_q(b)\ge c_0
                 \quad\text{for every sufficiently large }q,
  \\ h\lt\ln b &\quad\Longrightarrow\quad \Pi_q(b)\longrightarrow0 .
 \end{aligned}
~~~

Thus for the positive-gap problem one can choose any rational target $`b>1`$ and seek just a positive upper limit for the fraction at this prescribed sample. The numerator always uses the same explicit parameter in terms of the prime. The criterion uses squared magnitudes and permits any fixed positive fraction along any unbounded sequence.

For the lower bound $`v_r=1`$ at every width if $`h\ge\ln b`$, since $`G_r\ge e^{rh}`$. Put $`\rho=e^{-2\pi}<1/500`$, $`e_j(u)=\exp(2\pi i u/j)`$, and $`t=(9s_*)^{-1}`$. In the kernel at $`3\nmid r`$ the leading $`m=k=1`$ coefficient in $`qB_r^{a,s_*}`$ equals

~~~math
 \rho e_q((1-a)t)\, e_q(-\varepsilon B r),\qquad
 B=(q+2\eta)/3,\quad \varepsilon\in\{-1,1\},\quad
 \varepsilon\equiv r\pmod3 .
~~~

Indeed $`B\equiv a(1-a)t\bmod q`$. After removal of the common phase, $`e_q(-\varepsilon B r)=e^{-2\pi i/3}\exp(-4\pi i\varepsilon\eta r/(3q))`$. All these last exponential factors have real part at most $`-1/2`$, because $`1/2<r/q<1`$. For $`3\mid r`$ the term $`m=k=1`$ is absent. Over any one row the absolute sum after discarding $`m=k=1`$ is bounded by $`4\sum_{(m,k)\ne(1,1)}m\rho^{mk}\le16\rho^2`$, by geometric summation. The $`2X/3+O(1)`$ aligned leading terms therefore give $`|S_{s_*}(\mathbf1)|\ge \rho X/4`$ for large $`q`$. The upper frame bound gives $`\sum_{s\ne0}|S_s(\mathbf1)|^2\le9qX\rho^2`$. In particular $`c_0=1/500`$ works. [Explicit kernel and uniform frame bounds](recovering-every-score-coefficient-from-one-wild-orbit.md#choosing-one-scalar-for-all-coefficient-arrays)

For any nonzero nonnegative vector $`v`$, the entrywise bound $`|q B_r^{a,s}|\le4\sum_{m,k}m\rho^{mk}`$ and the lower frame bound, with minimum weight $`3\rho^3`$, give an absolute $`C`$ such that

~~~math
 \frac{\max_{s\ne0}|S_s(v)|^2}{\sum_{s\ne0}|S_s(v)|^2}
 \le \frac{C}{X}\frac{\|v\|_1^2}{\|v\|_2^2}.                 \tag{1}
~~~

If $`h<\ln b`$ then $`\ln v_r=-(\ln b-h)r+o(X)`$ uniformly on $`I`$, by the score root limit. For any fixed $`\epsilon>0`$ the mass beyond the first $`\lceil\epsilon X\rceil`$ indices is $`o(\|v\|_2)`$ in one-norm, by comparison with $`v_{X+1}`$. On those first indices Cauchy–Schwarz bounds the one-norm by $`\sqrt{\lceil\epsilon X\rceil}\,\|v\|_2`$. Substituting in (1) and then taking $`\epsilon\downarrow0`$ gives the second alternative even for the strongest individual sample.

## Quantitative implication for a finite cyclic group

Fix $`K\ge1`$. At a prime $`p`$ and multiplier of order at least $`n=\lceil\log_2p\rceil\le KX`$, put $`g=n^{-1}\ln Y_n`$, where $`Y_n`$ is the number of distinct ordinary subset sums. For sufficiently small $`g`$, the simultaneous inverse estimate supplies a marked unit with degree $`d\ll ng/\ln(1/g)`$ and log measure $`H\ll g`$. Testing this unit gives $`G_r\le4^d e^{2XH}`$ throughout $`I`$. Since $`v_{X+1}\ge b^{-(X+1)}`$, every entry beyond the first

~~~math
 1+\left\lceil\frac{2d\ln2+2XH+3\ln X}{\ln b}\right\rceil
~~~

positions is at most $`X^{-3}v_{X+1}`$. Bound the one-norm on this prefix by Cauchy–Schwarz, allowing the whole block if the prefix is longer, and use (1) again. Uniformly for such prime inputs,

~~~math
 \Pi_q(b)\ll\frac1X+
     \frac{g(1+K/\ln(1/g))+(\ln X)/X}{\ln b}.
~~~

In particular $`\Pi_q(b)\ge\epsilon>0`$ at one sufficiently large width forces $`Y_n\ge\exp(c_{b,K,\epsilon}n)`$ for every eligible prime input through $`KX`$. The bounded small prime inputs can be included by reducing the constant since each has at least two sums. A uniform lower bound for this individual share at arbitrarily large prime widths, for even one rational $`b>1`$, remains open. [Degree and log measure of the marked unit](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)
