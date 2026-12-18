# Reading local modular forms from membership in prime-field digit boxes

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Let $`Y_b`$ be the number of ordinary binary subset sums on $`1,x,\ldots,x^{b-1}`$ and put $`g=n^{-1}\ln Y_n`$. Choose integers $`j\to\infty`$ with $`j^2=o(n)`$, and assume $`Y_j\le e^{j/4}`$. All assertions hold at every sufficiently large such prime. A digit vector $`u`$ is evaluated as the polynomial $`u(x)=\sum_i u_i x^i`$.

Let $`d`$ be the largest width at most $`j`$ with all sums distinct for digits in $`[0,\lceil e^{3j}\rceil]`$. Put $`W=\lfloor(\ln p)/(32j)\rfloor`$. For every $`1\le m\le W`$ set $`A_m=\lceil e^{4(m+j)}\rceil`$ and $`B_m=\lfloor 2^d e^{3m/5}\rfloor`$. For every prime power $`K=\ell^a\le B_m`$ count the vectors

~~~math
 D_m(K)=\#\{u\in\{0,\ldots,K-1\}^d:
    (x^m-1)u(x)=K z(x)\ \text{in }\mathbb F_p
    \text{ for some } z\in\{-A_m,\ldots,A_m\}^d\}.
~~~

For each prime $`\ell\le B_m`$ take its largest power $`K_\ell\le B_m`$, and define $`R_m^{\rm obs}=\prod_{\ell\le B_m}D_m(K_\ell)`$. These tests count each $`u`$ once.

**Theorem.** The integers $`R_m^{\rm obs}`$ are the exact absolute cyclic resultants through $`W`$ of a single algebraic unit reducing to $`x`$. The individual counts recover the full Smith invariants at each prime. They give the Fourier coefficients of the normalized local modular products up to width $`W`$. In the range below they also determine those products at every width.

Let $`L=\min(d^2,W)`$ and form the observable

~~~math
 C=\frac{2}{L(L+1)}\ln\prod_{m=1}^L R_m^{\rm obs}.
~~~

Along every sequence under the stated assumptions with $`g\to0`$, one has $`C/g\to1`$. On this domain, along any sequence with $`d\to\infty`$ and $`\liminf C\ge c>0`$, the original binary sums satisfy $`\liminf g\ge I(c)>0`$, with $`I`$ defined below. In particular the latter statement is an exponential lower bound on the full prime-field word from finite cyclic observations.

There is also an explicit test at two primes. In the window choose any $`1\le e\le d`$. If $`D_e(2)\ge 2^{d/4}`$ and $`D_{2e}(3)\ge3^{5d/8}`$ then $`Y_n>(6/5)^n`$. A count at a prime exceeding $`B_m`$ is taken as one or may be measured directly with the same test. For large inputs $`2d\le W`$.

## Faithfulness of the cyclic counts

A collision of two binary words at width $`j`$ supplies a signed polynomial with unit endpoints after trimming and a sign change. It has an irreducible monic factor $`P`$ vanishing at $`x`$ modulo $`p`$. A root $`\alpha`$ is an algebraic unit with degree $`d'\lt j`$ and $`H=\ln M(P)\le(\ln j)/2`$ by Jensen and Parseval. It is nontorsion, since a torsion order $`t`$ would have $`t\le2\varphi(t)^2\le2j^2\lt n`$ whereas the order of $`x`$ divides $`t`$. Whenever $`F(x)=0`$ and $`F(\alpha)\ne0`$, the nonzero integral resultant is divisible by $`p`$ and satisfies

~~~math
 \ln p\le\ln|N(F(\alpha))|\le d'\ln\|F\|_1+(\deg F)H .
~~~

This first shows faithfulness for binary words of width $`j`$. The native support estimate $`j^{-1}\ln Y_j(\alpha)\ge0.44\min(\ln2,H)`$ gives $`H\le25/44<3/5`$. Now every binary collision through width $`n`$ lifts, since $`d'\ln n+(n-1)H<\ln p`$. The degree test at digit cap $`\lceil e^{3j}\rceil`$ is also faithful since $`j^2=o(n)`$. The first $`d'`$ powers are rationally independent, while the coefficients of $`P`$ are at most $`2^{d'}e^H`$ in magnitude. Thus $`d=d'`$. [Earlier finite-box degree argument](../2026-12-15/recovering-a-growing-degree-from-a-single-missing-residue.md) · [Native support estimate](https://arxiv.org/abs/1810.13363)

Let $`S_t`$ be the remainder of $`T^t`$ modulo $`P`$. It satisfies $`\|S_t\|_1\le e^{3(t+d)}`$ for every $`t\ge0`$. For $`t\ge d`$ the polynomial quotient has coefficients from the first $`t-d+1`$ complete homogeneous symmetric polynomials in the roots of $`P`$, by expanding the reciprocal of $`T^{-d}P(T)`$ at infinity. At index $`b`$ their modulus is at most $`\binom{d+b-1}{b} e^{bH}`$. The sum through $`b=t-d`$ is at most $`2^t e^{tH}`$ by the hockey-stick identity. Use $`S_t=T^t-P\lfloor T^t/P\rfloor`$ and $`\|P\|_1\le2^d e^H`$. For $`t\lt d`$ the remainder is the monomial itself. In applying this bound one can use its sharper intermediate form

~~~math
 \|S_t\|_1\le 1+2^{d+t}e^{(t+1)H}\qquad(t\ge d).
~~~

Let $`J_m`$ be the integer matrix of multiplication by $`\alpha^m-1`$ in the power basis of $`\mathbb Z[\alpha]`$. For a tested $`u`$ the coordinates of $`J_mu`$ are bounded in magnitude by $`K d(2+2^{m+2d}e^{(m+d)H})\le K A_m`$ for large $`j`$, by the sharper remainder bound. Thus whenever $`J_mu`$ is divisible by $`K`$, the required vector $`z`$ lies in the test box. Conversely every observed equality lifts since its difference polynomial has degree below $`m+d`$ and one-norm at most $`Kd(A_m+2)`$. Indeed its nonzero log norm is at most

~~~math
 d\ln(Kd(A_m+2))+(m+d)H
 \le 7j(m+j)<\ln p ,
~~~

for all sufficiently large inputs, using $`m\le W`$ and $`j^2=o(n)`$. Independence of the power basis then identifies the count with $`|\ker(J_m\bmod K)|`$.

Writing the $`\ell`$-adic Smith exponents as $`v_i`$ gives $`\log_\ell D_m(\ell^a)=\sum_i\min(a,v_i)`$ by diagonalization. Its successive differences give the number with $`v_i\ge a`$. The absolute determinant $`|\det J_m|\le2^d e^{mH}\le 2^d e^{3m/5}`$ puts every occurring prime power within the prescribed range. Consequently $`R_m^{\rm obs}=|\det J_m|`$. At $`K=\ell`$ the nullity equals $`\deg\gcd(P\bmod\ell,T^m-1)`$ by polynomial division. The mixed-prime exclusion gives $`M(P)\ge((2\cdot3^{5/4}+\sqrt2)/4)^{1/4}>79/64`$, using $`3^{1/4}>263/200`$ and $`\sqrt2>141/100`$. Put $`u=1-M(P)^{-2}>2145/6241`$. The native largest-atom bound below and the nonnegative Taylor coefficients of $`I(H)=\sum_{k\ge1}u^k/(2k(2k-1))`$ give $`g\ge u/2+u^2/12+u^3/30>1/5-1/50+1/375>\ln(6/5)`$. The middle inequality is rational and the last follows from the alternating logarithm series. [Two-prime resultant bound](using-modular-products-at-two-primes-to-exclude-a-first-drop.md)

## How far the modular forms are determined

Write $`V_\ell(m)=v_\ell(R_m^{\rm obs})`$ in the observed range. Divisor inversion of the cyclic resultants gives $`a_t=\sum_{s\mid t}\mu(t/s)V_\ell(s)`$. Set $`b_t=a_t-a_{t/\ell}`$ with the last term zero when $`\ell\nmid t`$. The local form is the finite product $`\prod_t\Delta(tz)^{b_t}`$. After its initial power of $`q`$ the Euler exponent at $`m`$ is $`24(V_\ell(m)-\mathbf1_{\ell\mid m}V_\ell(m/\ell))`$, hence the counts give all normalized coefficients through $`W`$. The entire product follows directly from this window whenever

~~~math
 \ell^{B+1}(\ell^d-1)\le W,\qquad B=\min\{b\ge0:\ell^b>d/(\ell-1)\}.
~~~

Indeed its nonzero exponents occur at orders $`r\ell^v`$ with $`r`$ a residue order of $`\alpha`$, $`r\le\ell^d-1`$, and $`v\le B+1`$ by the prime-ideal valuation formula. This suffices even when the least modular level, the least common multiple of the occupied indices, exceeds $`W`$. For example if $`j=o(\ln n)`$, every $`\ell\le n^{1/(4j)}`$ meets this bound for large inputs, since $`\ell^{B+1}\le \ell^2(d+1)`$. The statement identifies the local coefficients by membership tests directly at the given multiplier. The degree-box dependence can alternatively be used to reconstruct $`P`$ and then compute its resultants algebraically. [Local form, its level and exponent support](../2026-12-16/the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md)

## The ordinary growth rate when it is small

Let $`c_t=\ln|\mathrm{Res}(P,\Phi_t)|`$. Then $`\ln\prod_{m\le L} R_m^{\rm obs}=\sum_{t\le L} c_t\lfloor L/t\rfloor`$. As $`d\to\infty`$ we have $`L/d\to\infty`$ and $`L\le d^2`$. For every prefix of orders through $`v\le L`$, the upper bound for the sum of $`c_t-H\varphi(t)`$ is $`O(v\sqrt d\ln(3d))`$. The matching lower bound holds after deleting a single exceptional set of at most $`d/2+2`$ orders. These are the uniform subset estimates applied with totient ceiling $`L`$ and total degree at most $`v^2`$. [Uniform cyclotomic resultant bounds](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders) · [Earlier fixed-ratio window](../2026-12-16/reading-a-square-root-window-of-cyclotomic-resultants-from-the-local-modular-forms.md#a-finite-window-with-one-percent-relative-error)

Partial summation against $`K(t)=\lfloor L/t\rfloor`$ costs $`O(L\sqrt d\ln^2(3d))`$, since $`\sum_{t\le L}K(t)\ll L\ln(2L)`$. Each exceptional order costs at most $`HL`$ on the lower side, since $`c_t\ge0`$ and $`K(t)\varphi(t)\le L`$. The reference sum is $`H L(L+1)/2`$ by $`\sum_{s\mid m}\varphi(s)=m`$. Thus

~~~math
 |C-H|\ll H\,d/L+\sqrt d\ln^2(3d)/L=o(H).
~~~

The relative estimate follows from $`H\gg(\ln\ln d/\ln d)^3`$ for large $`d`$. [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

The native largest-atom bound and box upper bound give

~~~math
 I(H)\le g\le H+d\ln(8n)/n,\qquad
 I(H)=\delta\,\mathrm{arctanh}(\delta)-H,\qquad \delta=\sqrt{1-e^{-2H}} .
~~~

We used exact faithfulness at the full binary width. The upper error is $`o(H)`$ when $`d`$ grows, by the same degree bound. Since $`I`$ is increasing, positive on the positive half-line, and $`I(H)/H\to1`$ as $`H\downarrow0`$, a sequence with $`g\to0`$ must have $`H\to0`$ and hence $`d\to\infty`$ by bounded-degree finiteness. The two assertions about $`C`$ follow. Proving a positive lower bound for $`C`$ over all such slow inputs remains open. [Largest-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Native box bound](the-rate-of-the-ratio-of-two-consecutive-block-subset-counts.md#a-polynomial-error-at-a-fixed-algebraic-source)

## Quantifiers for a positive gap

Fix any one rule $`j=j(p)\to\infty`$ with $`j^2=o(n)`$. A positive uniform measure gap is equivalent to the existence of $`c>0`$ for which all inputs above with sufficiently large $`p`$ and $`d`$ have $`C\ge c`$. A measure gap gives the forward implication by the uniform relative estimate for $`C`$.

For the converse suppose there are nontorsion units of log measures $`H_i\to0`$ and degrees $`d_i\to\infty`$. Fix one such unit with $`H_i<1/4`$, and let $`P_i`$ be its minimal polynomial. Infinitely many primes admit a root of $`P_i`$ by Schur's theorem on prime divisors of integral polynomial values. At every such sufficiently large prime, every root $`x`$ has order at least $`n`$. Otherwise $`p`$ would divide a nonzero norm $`N(\alpha_i^r-1)`$ of size at most $`2^{d_i}e^{nH_i}\lt p`$. The native box upper bound gives $`\ln Y_j\le jH_i+d_i\ln(8j)\lt j/4`$ eventually. The factor $`P`$ constructed from an early collision must equal $`P_i`$, because $`\ln\|P\|_1\le j\ln2+3/5`$ and $`\deg P< j`$ make a nonzero resultant with the fixed $`P_i`$ too small to be divisible by $`p`$. Choose one prime for each $`i`$ beyond these finite thresholds and tending to infinity. Then the observed degrees are $`d_i`$ and $`C/H_i\to1`$, contradicting the uniform positive lower bound. For completeness, Schur's assertion here follows by testing $`P_i`$ on multiples of the product of any putative finite list of its prime divisors. The values are coprime to that list since $`P_i(0)=\pm1`$, and their absolute values are unbounded.
