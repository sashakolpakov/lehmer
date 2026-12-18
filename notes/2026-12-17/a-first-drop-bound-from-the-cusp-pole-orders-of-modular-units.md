# A first-drop bound from the cusp pole orders of modular units

For a monic minimal polynomial $`P`$ of a nontorsion algebraic unit let $`d=\deg P`$ and $`H=\ln M(P)`$. At each auxiliary prime we use two integers, the level of a discriminant quotient and the order of a pole at zero. Their contributions across primes give a lower bound for $`H`$. If it reaches the degree-ten benchmark, it excludes $`P`$ at every width when $`d\ge20`$.

At imaginary part $`1/(2\pi d^2)`$ one can also recover $`H`$ to relative error tending to zero from one modular unit. Its level can vary with $`P`$. The approximation holds uniformly under a fixed ceiling on $`H`$, even after omitting all primes up to $`\sqrt d`$ and any additional $`\lfloor\sqrt d\rfloor`$ primes.

For the generating function of the unrestricted minima $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, the ordinary series $`\sum G_m q^m`$ has an obstruction to meromorphic modularity of fixed integral weight. Its parity product equals $`\Delta(z)/\Delta(31z)`$ if the benchmark persists and has finitely many Euler factors after a first drop. Its log-score Lambert series admits a different test in which three real values measure the defect from a level-two Hecke identity. The bound below uses exact modular functions attached to the arithmetic of each competitor and is valid on both sides of the first-drop question. [Ordinary-series obstruction](../2026-12-16/why-the-integer-score-series-has-no-meromorphic-modular-model.md) · [Level-31 parity formula](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Level-two approximation to the actual log scores](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md)

## The cusp-divisor inequality

Write $`R_m=|\mathrm{Res}(P,T^m-1)|`$ and $`V_\ell(m)=v_\ell(R_m)`$. The local form $`F_\ell(z)`$ of weight $`12d`$ and level $`N_\ell`$ has the following expansion with $`q=e^{2\pi iz}`$ and an integer $`u_\ell`$.

~~~math
 q^{-u_\ell}F_\ell(z)=\prod_{m\ge1}(1-q^m)^{24w_\ell(m)},\qquad
 w_\ell(m)=V_\ell(m)-\mathbf1_{\ell\mid m}V_\ell(m/\ell).
~~~

The subtraction is omitted when $`\ell\nmid m`$. The exponents are nonnegative and periodic with period $`N_\ell`$. Indeed $`F_\ell(z)=\prod_{t\mid N_\ell}\Delta(tz)^{c_{\ell,t}}`$ for integers $`c_{\ell,t}`$, and $`w_\ell(m)=\sum_{t\mid m}c_{\ell,t}`$, where the exponents outside the level divisors are zero. Here $`\Delta=\eta^{24}`$. The quotient $`F_\ell(2z)/F_\ell(z)`$ is a modular unit on $`X_0(2N_\ell)`$. Its pole order at zero is

~~~math
 s_\ell=N_\ell\sum_{t\mid N_\ell}\frac{c_{\ell,t}}{t}
       =\sum_{m=1}^{N_\ell}w_\ell(m).
~~~

Indeed the cusp width is $`2N_\ell`$. At $`z=i/(2\pi X)`$ inversion gives $`\ln(\Delta(2tz)/\Delta(tz))=2\pi^2 X/t-12\ln2+o(1)`$ for fixed $`t`$ as $`X\to\infty`$. The local parameter has log modulus $`-2\pi^2 X/N_\ell`$. [Local forms and Euler exponents](../2026-12-16/the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#the-finite-discriminant-quotient) · [Dedekind eta transformation](https://dlmf.nist.gov/23.18#E5)

For any nonempty finite prime set $`S`$ put $`b_\ell=\lfloor\log_2\ell\rfloor`$ and form the single modular unit

~~~math
 \mathcal U(z)=\prod_{\ell\in S}
       \left(\frac{F_\ell(2z)}{F_\ell(z)}\right)^{b_\ell},
 \qquad a=\sum_{\ell\in S}b_\ell u_\ell,\qquad
 L_P(S,X)=\frac{\ln2}{24}\ln(q^{-a}\mathcal U(z)),\quad z=\frac{i}{2\pi X}.
~~~

Its level divides $`\mathrm{lcm}_{\ell\in S}(2N_\ell)`$. The monomial in the evaluation removes its leading power of $`q`$. For the empty set take the constant unit one. Write $`f(v)=\ln(1+e^{-v})`$, $`f_m=f(m/X)`$ and set

~~~math
 A_X=\sum_{m\ge1}m f_m,\qquad
 E_d(X)=\frac{d\ln2}{2}\ln\!\left(1+\frac{2}{\ln2}\sum_{m\ge1}f_m\right).
~~~

For every $`X>0`$ one has

~~~math
 \boxed{
 X\ln2\sum_{\ell\in S} b_\ell\frac{s_\ell}{N_\ell}
              \int_{N_\ell/X}^{\infty} f(v)\,dv
 \ \le\ L_P(S,X)\ \le\ A_X H+E_d(X).
 }                                                                   \tag{1}
~~~

In fact $`(1-q^{2m})/(1-q^m)=1+q^m`$, so $`L_P(S,X)=(\ln2)\sum_{\ell\in S}b_\ell\sum_{m\ge1}w_\ell(m)f_m`$. Each consecutive block of $`N_\ell`$ exponents has total $`s_\ell`$. Bound the decreasing weight below by its right-endpoint value on each block and bound the resulting series below by its tail integral. This proves the first inequality.

Since $`(\ln2)b_\ell\le\ln\ell`$ and $`w_\ell(m)\le V_\ell(m)`$, prime factorization gives $`L_P(S,X)\le\sum_{m\ge1}f_m\ln R_m`$. The series converges by $`\ln R_m\le d\ln2+mH`$. For $`k\ge1`$ put $`v_k=f_{k-1}-2f_k+f_{k+1}\ge0`$ by convexity. Telescoping gives $`f_m=\sum_{k>m}(k-m)v_k`$ for $`m\ge0`$. The Vandermonde determinant on $`1,z,\ldots,z^{k-1}`$ gives

~~~math
 \sum_{m=1}^{k-1}(k-m)\ln R_m
 \le \frac{k(k^2-1)}{6}H+\frac{dk}{2}\ln k .
~~~

Multiply by $`v_k`$ and sum. The coefficient of $`H`$ is $`A_X`$ since $`\sum_{m=1}^{k-1}m(k-m)=k(k^2-1)/6`$. Also $`\sum_k kv_k=\ln2`$ and $`\sum_k k^2v_k=\ln2+2\sum_{m\ge1}f_m`$. Jensen's inequality for the weights $`kv_k/\ln2`$ bounds the other term by $`E_d(X)`$. [Vandermonde proof](../2026-12-16/reading-a-square-root-window-of-cyclotomic-resultants-from-the-local-modular-forms.md#the-finite-inequality)

Let $`\tau`$ be the degree-ten benchmark measure. If the cusp sum on the left of (1), or $`L_P(S,X)`$ itself, reaches $`A_X\ln\tau+E_d(X)`$, then $`M(P)\ge\tau`$. In degree $`d\ge20`$ this excludes a strict improvement at **every** positive integer width $`m`$. The score $`2^d\|P^{[m]}\|_1`$, obtained by raising the roots to their $`m`$th powers with multiplicity, is at least $`2^d M(P)^m`$. The benchmark score is at most $`2^{20}\tau^m`$. [Score inequalities and first-drop comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For example put $`X=\sqrt{d\ln d}`$. If a family satisfies

~~~math
 \liminf_{d\to\infty}\frac{\ln2}{X}
     \sum_{\substack{\ell\in S\\N_\ell\le X}}b_\ell\frac{s_\ell}{N_\ell}
 \ \ge\ \delta ,
~~~

then $`\liminf H\ge(\delta\int_1^\infty f(v)\,dv-(\ln2)/4)/(3\zeta(3)/4)`$. Indeed $`A_X/X^2\to\int_0^\infty v f(v)\,dv=3\zeta(3)/4`$ by the Riemann sum and the alternating logarithm series. Also $`\sum f_m\asymp X`$, so $`E_d(X)/X^2\to(\ln2)/4`$. A bound strictly above $`\ln\tau`$ excludes all sufficiently large members of that family at every width.

## One height for all polynomials of the same degree

Fix $`B>0`$ and take all of the above polynomials with $`H\le B`$. Put $`X=d^2`$ and $`J=\lceil X\ln(2X)\rceil`$. Choose $`S`$ to consist of the primes $`\ell>\sqrt d`$ dividing $`\prod_{m=1}^J R_m`$, with **any** additional set of at most $`\lfloor\sqrt d\rfloor`$ primes discarded. Uniformly in these choices as $`d\to\infty`$,

~~~math
 \frac{L_P(S,d^2)}{A_{d^2}}=H(1+o_B(1)),\qquad
 \frac{L_P(S,d^2)-E_d(d^2)}{A_{d^2}}=H(1+o_B(1)).                   \tag{2}
~~~

The second expression gives a lower bound in every degree. The leading term survives even if one discards the primes making the largest individual contributions in the stated number.

First, the consecutive resultant estimate, uniformly for integers $`v\ge1`$, gives

~~~math
 \left|\sum_{m\le v}(\ln R_m-mH)\right|
 \ll_B Hdv+v\sqrt d\,\ln(3d(v+1))\ln(2v).
~~~

Indeed the factorization by cyclotomic orders counts $`t\le v`$ with multiplicity $`\lfloor v/t\rfloor`$. Each exceptional order in the uniform estimate over orders costs at most $`vH`$ in the expected main term, and there are $`O(d)`$ such orders. Partial summation on the other orders gives the second error. [Consecutive resultant estimate](one-prime-field-graph-counts-the-product-of-the-short-periods.md#a-quadratic-window-in-the-early-width) · [Uniform bound on subsets of orders](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders)

Partial summation against $`f_m`$ through $`J`$ costs $`O_B(X[Hd+\sqrt d\ln^2(3dJ)])`$ since $`\sum_{m\le J} f_m=O(X)`$. The tail after $`J`$ costs $`o_B(HX^2)`$ by $`f_m\le e^{-m/X}`$, $`\ln R_m\le d\ln2+mH`$ and $`H\gg(\ln(3d))^{-3}`$. Thus $`\sum_{m\le J} f_m\ln R_m=HA_X+o_B(HX^2)`$. [Voutier's degree-height bound](https://arxiv.org/abs/1211.3110)

For a bound independent of the auxiliary prime let $`C_t=|\mathrm{Res}(P,\Phi_t)|`$, using the cyclotomic polynomial of order $`t`$. If $`\ell\mid C_t`$, a root of $`P`$ in the algebraic closure of the residue field has order $`r`$ with $`t=r\ell^j`$ for $`j\ge0`$. This follows by reducing $`\Phi_t`$ modulo $`\ell`$. There are at most $`d`$ distinct such $`r`$ at each prime. Also $`\ln C_t\le\ln R_t\le d\ln2+tH`$. Divisor factorization and $`\sum_{k\ge1}f(kt/X)\le1/(e^{t/X}-1)\le X/t`$ now give

~~~math
 \sum_{m\le J} f_m V_\ell(m)\ln\ell
 \le X\sum_{\substack{t\le J\\ \ell\mid C_t}}\frac{\ln C_t}{t}
 \ll Xd(1+H)\ln(2dJ).
~~~

Here the sum of $`1/t`$ along all the sequences $`r\ell^j`$ is at most $`2\sum_{i=1}^{d}1/i`$, and they contain at most $`d(1+\log_2 J)`$ indices through $`J`$. Summing the error over at most $`2\sqrt d`$ omitted primes costs $`o_B(HX^2)`$ by the degree-height bound.

On the retained primes the loss in passing from $`V_\ell(m)`$ to $`w_\ell(m)`$, with full log-prime weights, is at most

~~~math
 \sum_{k\ge1}e^{-k\sqrt d/X}\ln R_k
 \ll dX/\sqrt d+HX^2/d=o_B(HX^2).
~~~

This follows by writing $`m=k\ell`$, using the exponential upper bound on $`f`$, and then summing prime valuations at each $`k`$. Replacing $`\ln\ell`$ by $`(\ln2)b_\ell`$ costs relative $`O(1/\ln d)`$ since $`\ell>\sqrt d`$. All the Euler contributions are nonnegative. Thus the lower bound through $`J`$ applies to the full modular value. The upper bound follows from (1) since $`E_d(X)=o_B(HX^2)`$. This proves (2).

The normalization in (2) handles growing degrees and varying candidates before the minimum is taken. Proving an absolute positive lower bound for these normalized values on all possible challengers would prove a positive Mahler gap. The pole orders in (1) give a sufficient condition. The contribution of a pole can be small when its level greatly exceeds $`X`$, and a uniform lower bound from the cusp divisors remains open.
