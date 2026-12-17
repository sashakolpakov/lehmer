# Ordinary subset growth from the unrestricted product in a short window of heights

At integer width $`m`$, let $`d_m`$ be the least degree of a nontorsion algebraic unit whose minimal polynomial $`P`$ minimizes $`2^{\deg P}\|P^{[m]}\|_1`$. Here $`P^{[m]}`$ raises the roots to the $`m`$th power with multiplicity and the norm sums absolute coefficients. All degrees are allowed. Define

~~~math
 \Pi(q)=\prod_{m\ge1}(1-q^m)^{-d_m},\qquad
 C(X)=\frac{4}{X\zeta(2)}\ln|\Pi(-e^{-1/X})|.
~~~

Fix any $`\epsilon>0`$. With $`s=1+2/\epsilon`$ take the finite weighted mean

~~~math
 Z_\epsilon(X)=(1-2^{-s})
  \sum_{j=0}^{\lceil\epsilon\log_2 X\rceil} 2^{-sj} C(2^j X)
       \qquad (X\ge2).                                                   \tag{1}
~~~

All heights lie between $`X`$ and $`2X^{1+\epsilon}`$.

**Theorem.** If the degree-ten benchmark is optimal then $`Z_\epsilon(X)\to10`$. If a smaller minimum is attained, $`Z_\epsilon(X)`$ converges to a finite value greater than $`28`$. If the infimum of the log Mahler measures is unattained, then $`Z_\epsilon(X)\to+\infty`$ through **all real starting scales** $`X\to\infty`$. This includes an unattained positive infimum.

In particular an upper bound of $`28`$ on (1) along any unbounded sequence of starting scales would establish benchmark optimality. Any finite upper bound on such a sequence would prove attainment of a positive gap. The single-height theorem gives divergence of the upper limit in the unattained case. Averaging allows arbitrarily large gaps between tested windows. An independent upper bound deciding which case occurs remains open. [Unrestricted single-height theorem](the-unrestricted-winning-degree-product-at-the-cusp-minus-one.md) · [Finite values in the attained cases](the-cusp-at-minus-one-for-the-winning-degree-partition-product.md)

## The error on a block of widths

Put $`a=\ln2`$, $`H_P=\ln M(P)`$ and $`F(x)=\min_P(xH_P+a\deg P)`$. Write $`d(x)`$ for the least degree attaining this affine minimum, and $`r(x)=F(x)/x`$. The function $`d(x)`$ is nondecreasing, $`d(x)=O(1+x)`$, and $`r`$ is nonincreasing. Write $`g_m`$ for the log minimum powered score and $`e_m=g_m-F(m)\ge0`$. If the infimum of measures is unattained, $`d(x)\to\infty`$. In this case, on every dyadic block as $`M\to\infty`$,

~~~math
 \sum_{M\le m<2M}|d_m-d(m)|=o\big(Md(4M)\big).                          \tag{2}
~~~

To prove (2), subdivide $`[M,2M]`$ into a fixed number of equal intervals of length at most $`\eta M`$, with $`\eta>0`$ fixed. At each boundary choose a least-degree affine minimizer. Its degree is at most $`d(2M)`$. The slopes $`H_i`$ decrease, and comparing the first and last lines at the first boundary gives $`M(H_0-H_{\rm last})\le a\,d(2M)`$. The left boundary line exceeds $`F`$ on its interval by at most $`\eta M(H_i-H_{i+1})`$ by concavity. Summing this error costs $`O((\eta M+1)\eta d(2M))`$. The average excess $`\ln\|P^{[m]}\|_1-mH_P`$ for each of these polynomials is $`o(\deg P)`$ on its interval by the moving-window theorem. The degrees tend to infinity, the log measures per conjugate tend to zero and the window lengths tend to infinity. Taking the upper limit, then $`\eta\downarrow0`$, proves $`\sum e_m=o(Md(2M))`$ on the block. [Moving-window phase estimate](../2026-12-16/where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-uniform-estimate-for-an-individual-polynomial)

For $`0<\delta\le1/2`$, changing the degree penalty to $`a(1\pm\delta)`$ bounds $`d_m`$ between $`d(m/(1+\delta))-e_m/(a\delta)`$ and $`d(m/(1-\delta))+e_m/(a\delta)`$. Each jump of $`d`$ in the indicated range affects $`O(1+\delta M)`$ sites of the block. The jumps sum to at most $`d(4M)`$. Fix $`\delta`$ in the bound on $`\sum e_m`$, then let $`\delta`$ decrease to zero. This proves (2). [Degree-penalty inequality](the-unrestricted-winning-degree-product-at-the-cusp-minus-one.md#the-mean-difference-between-the-actual-degree-and-the-degree-of-the-affine-minimum)

## Averaging the radial values

Let $`K(u)=-\ln(1-e^{-u})`$ and $`J_0(X)=\tfrac12\int_0^\infty d(Xu)K(2u)\,du`$. Use the infinite average $`\mathcal A_s f(X)=(1-2^{-s})\sum_{j\ge0}2^{-sj} f(2^jX)`$. The crude bound $`d_m=O(m)`$ gives $`|C(Y)|\ll Y`$ for $`Y\ge2`$ by comparison with the integral of $`uK(u)`$ or by dyadic summation. Thus the omitted tail in (1) costs $`O_s(X(2^{\lceil\epsilon\log_2X\rceil})^{1-s})=O_s(1/X)`$.

For fixed $`X`$ the absolute kernel controlling replacement of $`d_m`$ by $`d(m)`$ and the positive kernel in the resulting integral are proportional to $`G(m/X)/X`$ and $`U(m/X)/X`$, where

~~~math
 G(u)=\sum_{j\ge0}2^{-(s+1)j}K(u/2^j),\qquad U(u)=G(2u).
~~~

Indeed the magnitudes of both the even and odd logarithmic weights are bounded by $`K`$. Once $`d(m)`$ replaces $`d_m`$, summing separately on the two parities and comparing with integration gives $`J_0(Y)`$ at height $`Y`$ up to $`O(1)`$ in the normalization $`Y^{-1}\log|\Pi|`$. This uses monotonicity of $`d`$ and the integral test at each jump, with $`K(u)-\ln(1+e^{-u})=K(2u)`$. The absolute error stays $`O(1)`$ under averaging. In particular $`\mathcal A_s J_0(X)=(1-2^{-s})(2X)^{-1}\int_0^\infty d(v)U(v/X)\,dv`$. [Parity summation and integral error](the-unrestricted-winning-degree-product-at-the-cusp-minus-one.md#the-radial-integral-at-the-unrestricted-cusp)

On a block $`[M,2M)`$, inequality (2) bounds the replacement error by a constant times $`\eta_M(M/X)d(4M)G(M/X)`$, with $`\eta_M\to0`$. The part of the positive integral over $`[4M,8M]`$ is at least a constant depending only on $`s`$ times $`(M/X)d(4M)G(M/X)`$. Indeed $`U`$ is decreasing, and shifting the summation index by four gives $`U(8u)=G(16u)\ge2^{-4(s+1)}G(u)`$. The intervals $`[4M,8M]`$ have disjoint interiors for dyadic $`M`$. A fixed initial block costs $`O_{s,M}(\ln(2X)/X)`$, since $`G(u)=O_s(1+|\ln u|)`$ for $`0<u\le1`$. Thus the total replacement error is $`o(\mathcal A_s J_0(X))`$ when the infimum is unattained. Here $`J_0(X)\gg d(X)\to\infty`$ by keeping $`1\le u\le2`$ in its integral. We conclude

~~~math
 Z_\epsilon(X)=\frac4{\zeta(2)}\,\mathcal A_s J_0(X)\,(1+o(1))
       \qquad (X\to\infty,\ \text{infimum unattained}).                  \tag{3}
~~~

In the attained cases the unrestricted product agrees with a fixed degree-cutoff product. The finite cusp limit carries over to the normalized averages by bounded convergence and truncation. This proves the theorem.

## A lower bound for the original word at an individual prime

There is a constant $`K_\epsilon`$ such that at every sufficiently large real $`X`$,

~~~math
 d(X)\le K_\epsilon\max\{1,Z_\epsilon(X)\}.                              \tag{4}
~~~

In the unattained case use (3) and $`\mathcal A_s J_0(X)\gg_s d(X)`$. If the global minimum is attained in least degree $`E`$, then $`d(X)\le E`$ by testing that line, and $`d(X)=E`$ eventually by bounded-degree finiteness. The limiting cusp coefficient is at least $`E-c(E-2)`$ with the absolute $`c=2G_{\rm Cat}/(\pi\ln2)<17/20`$, where $`G_{\rm Cat}`$ is Catalan's constant. This proves (4) in the attained cases. [Cutoff cusp inequality](the-cusp-at-minus-one-for-the-winning-degree-partition-product.md)

For an odd prime $`p`$ put $`n=\lceil\log_2p\rceil`$ and take any $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of its first $`n`$ powers. Set $`T=\lceil K_\epsilon\max\{1,Z_\epsilon(n)\}\rceil`$, increasing $`K_\epsilon`$ so that $`T\ge10`$, and let $`h_T`$ be the least log Mahler measure of a nontorsion unit of degree at most $`T`$. Bounded degree and measure reduce this minimum to a finite set. At all sufficiently large primes, for any sufficiently small $`\lambda>0`$,

~~~math
 h_T\ge\lambda
 \quad\Longrightarrow\quad
 Y_n(x)\ge \exp\!\left[n\big(\lambda-Ce^{-c_1/\lambda}\big)\right]       \tag{5}
~~~

with absolute $`C,c_1>0`$. Indeed (4) gives $`r(n)\ge h_T`$ by the definition of the affine minimum. For $`g=n^{-1}\ln Y_n(x)`$ sufficiently small the full-width lifting and prefix entropy estimate gives $`r(n)\le g+C e^{-c_1/g}`$. If $`g<\lambda`$ this proves (5), and $`g\ge\lambda`$ already suffices. [Every-prime binary comparison](how-far-a-shorter-graeffe-score-controls-an-ordinary-prime-field-subset-sum.md#the-entropy-of-an-initial-segment-of-the-same-word)

A slow multiplier in fact forces a large window statistic at **every later scale**, starting even before its own width. Put $`B(v)=v^{3/2}/\sqrt{\ln v}`$ for $`v\ge3`$. Along any eligible sequence with $`g\to0`$, and uniformly in $`X\ge c_2 n/B(\ln(1/g))`$ for a sufficiently large absolute $`c_2`$,

~~~math
 \liminf \frac{g^{1/3}\ln(2+Z_\epsilon(X))}{\ln(1/g)}
                \ \ge\ \frac13\left(\frac94\right)^{1/3}.                \tag{6}
~~~

Indeed the cited full-width estimate gives **one** source of log measure $`H`$ and degree $`d`$ satisfying $`H+c_3(d/n)B(\ln(1/g))\le g+Ce^{-c_1/g}`$. Testing its affine line gives $`r(X)\le g+Ce^{-c_1/g}`$ simultaneously at the indicated scales. Those scales tend to infinity since $`Y_n(x)\ge2`$ implies $`\ln(1/g)=O(\ln n)`$. By (4) the least log measure through degree $`T_X=\lceil K_\epsilon\max(1,Z_\epsilon(X))\rceil`$ is at most $`r(X)`$. Its least attaining degree tends to infinity by bounded-degree finiteness. Louboutin's asymptotic degree-height inequality and eventual monotonicity therefore give $`g\ge(9/4-o(1))(\ln\ln T_X/\ln T_X)^3`$. Writing $`L=\ln T_X`$, this yields $`g^{1/3}L\ge((9/4)^{1/3}-o(1))\ln L`$ and hence $`\ln L\ge\tfrac13\ln(1/g)+O(1)`$. Replacing $`\ln T_X`$ by $`\ln(2+Z_\epsilon(X))+O_\epsilon(1)`$ proves (6). The same implication holds when $`X`$ is chosen after observing the prime and multiplier. A uniform positive lower exponent for the original subset sums remains open. [Full-width estimate, equation (3)](how-far-a-shorter-graeffe-score-controls-an-ordinary-prime-field-subset-sum.md#the-entropy-of-an-initial-segment-of-the-same-word) · [Louboutin's asymptotic constant, Smyth's survey §2](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)
$`\ln(2+Z_\epsilon(n))\gg g^{-1/3}\ln(1/g)`$ there. In fact $`h_T\le r(n)\le g+C e^{-c_1/g}\to0`$, so the least attaining degree at cutoff $`T`$ tends to infinity by bounded-degree finiteness. Voutier's degree-height bound and monotonicity in large degree give $`g\gg(\ln\ln T/\ln T)^3`$. Inverting this inequality and using the definition of $`T`$ gives the assertion. An unconditional positive lower exponent for all the ordinary words remains open. [Voutier's degree-height bound](https://arxiv.org/abs/1211.3110)

## A finite product and the eta law at other cusps

One can restrict (1) to Euler factors of index $`m\le \lceil X^{1+\epsilon}\rceil`$, with an additive error $`O_\epsilon(1/X)`$ uniform in all the degrees satisfying $`d_m=O(m)`$ with the score bound's absolute constant. Indeed $`G(u)\ll_s u^{-(s+1)}`$ for $`u\ge1`$. To see this, write $`u=2^k v`$ with $`1\le v<2`$ and reindex the defining sum at $`k`$. The rescaled two-sided sum converges uniformly in $`v`$, by exponential decay at infinity and logarithmic growth at zero. In the normalized window the contribution from $`m>N\ge X`$ is therefore $`O_s(X^s\sum_{m>N}m^{-s})=O_s(X^sN^{1-s})`$. The choice $`s=1+2/\epsilon`$ gives the asserted error. Thus the finite Euler product already distinguishes the three limits above.

There is also an eta transformation law for these windows if the infimum is unattained. For any fixed primitive $`b`$th root $`\xi`$ let $`W_\xi(X)`$ be the finite average (1) with $`C(Y)`$ replaced by $`Y^{-1}\ln|\Pi(\xi e^{-1/Y})|`$. Then, through all real $`X\to\infty`$,

~~~math
                  \frac{b^2 W_\xi(bX)}{W_1(X)}\longrightarrow1 .
~~~

For a residue $`r\bmod b`$ the real logarithmic kernel is $`f_r(u)=-\ln|1-\xi^r e^{-u}|`$. Both its magnitude and its variation on $`[u,\infty)`$ are bounded by $`K(u)`$, the latter by integrating $`e^{-v}/(1-e^{-v})`$. The degree replacement on dyadic blocks is therefore controlled by the same $`G`$. For the increasing sequence $`d(m)`$ sum on each progression and compare with its integral by bounded variation, as in the single-height proof. The normalized mesh error is $`O_b(1)`$. Since $`\sum_{r\bmod b} f_r(u)=K(bu)`$, the resulting positive average equals

~~~math
 \frac{1-2^{-s}}{bX}\int_0^\infty d(v)\,G(bv/X)\,dv .
~~~

The block argument proving (3) applies with $`G(bu)`$ in place of $`U(u)`$. In fact $`G(8bu)\ge 2^{-(s+1)\lceil\log_2(8b)\rceil}G(u)`$. Thus the error is little-oh of the displayed positive quantity, at every fixed denominator. Multiplying its value at $`bX`$ by $`b^2`$ gives exactly the integral for the real cusp at $`X`$. The finite truncations of the heights and Euler factors also have absolute error tending to zero. This law retains the dependence of the winning degrees on the width. [Single-height residue-class quadrature](the-unrestricted-winning-degree-product-at-the-cusp-minus-one.md)
