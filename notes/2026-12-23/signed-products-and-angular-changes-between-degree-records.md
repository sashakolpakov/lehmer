# Signed products and angular changes between degree records

Distinct degree records must separate on the circle, even after adding or subtracting arbitrary cyclotomic factors. One can compare a given record with a product of any number of later ones on a fixed budget. The estimates also apply to a quotient of two such products. This gives a lower bound on the angular changes required by the [series of relative drops](reading-degree-minima-and-their-drops-from-three-abel-derivatives.md#a-bounded-test-using-just-two-derivatives).

## A finite Fourier bound for signed multiplicities

Consider a rational function of the form

~~~math
   R(X)=\prod_{i=1}^d(X-z_i)^{a_i},\qquad
     a_i\in\mathbb Z\setminus\{0\},
~~~

where the $`z_i`$ are distinct algebraic units forming a union of complete conjugate sets, and each exponent is constant on its conjugate set. Allow roots of unity. Put

~~~math
      B=\sum_i |a_i|\ln^+|z_i|,\qquad
      L=\max_i\ln|z_i|,\qquad N=\left\lceil\frac{C d\ln(2d)}{L}\right\rceil.
~~~

Assume $`0<B\le b_0`$ for a sufficiently small absolute constant $`b_0`$. In particular $`0<L\le B`$. The integer $d$ counts the roots once each, even in the denominator. Let $e(x)=\exp(2\pi\mathrm i x)$ and take $G$ to be either of the following real functions, in each case after subtraction of its mean on $[0,1]$,

~~~math
          \ln|R(e(x))|,\qquad
          \sum_i a_i(\mathbf1_{\theta_i\le x}-x),
         \qquad z_i=|z_i|e(\theta_i),\quad 0\le\theta_i<1 .
~~~

For an absolute choice of $C$, and every fixed $`0<\epsilon<1`$, we have

~~~math
 \boxed{\begin{aligned}
     \sum_{n=1}^N |\widehat G(n)|^2 &\gg B^{-1},
     \\ \sum_{n=1}^N n|\widehat G(n)|^2
         &\gg_\epsilon B^{-1}\min(L^{-1},B^{-3})^{1-\epsilon}
                       \ \ge\ B^{-2+\epsilon}.
 \end{aligned}}                                                       \tag{1}
~~~

The second line concerns the Dirichlet energy of the first $N$ positive Fourier modes. The truncation matters since individual roots on the unit circle may give infinite energy in the full series. The upper limit in (1) can be chosen independently of the multiplicities, subject to the stated bound on $B$.

## The signed recurrence

We recall the [recurrence with both signs](../2026-12-22/separating-rational-functions-modulo-cyclotomic-factors.md#the-recurrence-with-both-signs). Below we use the distinct roots to bound the required cutoff and control the contribution of the low modes.

For $n\ge1$ let

~~~math
 \sigma_n=\sum_i a_i z_i^n,\qquad f_n=\sigma_n/n,\qquad
 y_n=\frac1n\sum_i a_i w_i^n,\qquad R_n=f_n-y_n ,
~~~

using $`w_i=e^{-|\ln|z_i||}e(\theta_i)`$ for the logarithm and $`w_i=e(\theta_i)`$ for the discrepancy. Thus $`|y_n|=2|\widehat G(n)|`$ or $`2\pi|\widehat G(n)|`$, respectively, by the Fourier expansion of the logarithm and integration of the step functions. Since $`\prod_i(1-z_i Z)^{a_i}`$ has integer coefficients as a formal power series and constant term one, successively removing the leading nonconstant term gives a product of $`(1-Z^k)^{\lambda_k}`$ with $`\lambda_k\in\mathbb Z`$. Its logarithmic derivative shows that

~~~math
            f_n=\sum_{k\mid n}\frac{k}{n}\lambda_k,\qquad
            |f_n|\le\sum_{a\mid n}\frac{|f_{n/a}|^2}{a}.             \tag{2}
~~~

The inequality is the [integer Fourier estimate (2)](../2026-12-22/applying-integer-trace-constraints-before-estimating-the-recurrence.md#an-integer-trace-inequality), which permits either sign of $`\lambda_k`$.

Form the two products $`A_+,A_-`$ by taking, respectively, the positive and negative multiplicities among the exterior roots. In each use the factor

~~~math
             \left(\frac{1-z_i Z}{1-Z/\overline{z_i}}\right)^{|a_i|}.
~~~

They have constant term one, are analytic near the closed disk and have constant boundary modulus at most $e^B$. In the logarithm case $`\sum R_n Z^n=\ln A_- -\ln A_+`$ near zero. Put $`b=A_+A_--1`$ and let $g$ be the primitive vanishing at zero with

~~~math
                         g'=A_+ A_-' - A_- A_+' .
~~~

We have $`\|b\|_\infty\ll1`$ and $`\|b\|_2+\|g\|_2\ll\sqrt B`$ on the circle. For $b$ this follows by subtracting the constant term. For $g$ use the identity, from integrating the monomials,

~~~math
        \|v-v(0)\|_2^2=
          \frac2\pi\int_{|Z|<1}|v'(Z)|^2\ln(1/|Z|)\,d\mathrm{area}(Z).
~~~

Apply this first to $g$ using $`\|A_\pm\|_\infty\le e^B`$, then to $`A_\pm`$, whose squared norms after subtracting one are at most $e^{2B}-1$.

Consequently the Taylor coefficients satisfy

~~~math
          R_n=g_n-\sum_{k=1}^{n-1}\frac kn b_{n-k} R_k+\eta_n,
                   \qquad |\eta_n|\ll B .                            \tag{3}
~~~

For the logarithm $`\eta_n=0`$ by differentiation. For the discrepancy, subtract from the logarithm case the sequence

~~~math
        \rho_n=\frac1n\sum_i a_i(1-e^{-n|\ln|z_i||})e(n\theta_i).
~~~

Its modulus is at most $`\sum_i |a_i|\cdot|\ln|z_i||=2B`$ by the unit norm. The [Fejér estimate after (5)](../2026-12-22/integer-traces-and-displacement-of-the-angles.md#no-large-jump-in-the-error-sequence) applies separately to every term, charging its absolute multiplicity. It bounds $`\left|\sum_{k<n}(k/n)b_{n-k}\rho_k\right|`$ by $`4B\|b\|_\infty`$, proving (3).

## How long one must follow the integer traces

A large prefix of the raw sequence $f$ exists by an explicit index. Take $`|z_*|=e^L`$ and put $`Q(Z)=\prod_i(1-z_i Z)`$. The polynomial

~~~math
              U(Z)=Q(Z)\sum_{n\ge1}\sigma_n Z^{n-1}
                       =\sum_i a_i z_i\prod_{k\ne i}(1-z_k Z)
~~~

has degree less than $d$. At the point $`Z=1/z_*`$ its modulus is at least

~~~math
           |z_*|^{2-d}\prod_{i\ne *}|z_i-z_*|
                    \ge \exp(-C_1d\ln(2d)).                           \tag{4}
~~~

Indeed $`|a_*|\ge1`$ and the full Vandermonde determinant has squared modulus a positive integer by the discriminant. The Vandermonde determinant with $`z_*`$ omitted has modulus at most $(d-1)^{(d-1)/2}e^{(d-2)B}$ by the row norms. Their quotient gives the product in (4).

For any integer $M\ge d$, truncating the series in the definition of $U$ at $n=M$ leaves an error supported on degrees at least $M$. The truncated product vanishes at $`1/z_*`$, so

~~~math
    |U(1/z_*)|
       \le e^{-ML} 2^d e^B \sum_{n\le M} n|f_n|
       \le e^{-ML} 2^d e^B M^{3/2}\|f_{\le M}\|_2 .                  \tag{5}
~~~

Here the coefficient one-norm of $Q$ is at most $2^d e^B$. A nontorsion factor has log measure at most $B$ and at most $dL$. Thus $L\gg 1/(d(\ln(2d))^3)$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness at bounded degree and bounded measure. In particular $`\ln N=O_C(\ln(2d))`$. By (4) and (5), for a sufficiently large absolute $C$ we have $`\|f_{\le N}\|_2\ge B^{-1/2}`$.

## Lower bound on the first Fourier sum

Stop at the first $M\le N$ with $`\|f_{\le M}\|_2\ge r=c/\sqrt B`$, where $c>0$ is sufficiently small. Suppose $`\|y_{\le M}\|_2<r/2`$. Then $`\|R_{<M}\|_2<3r/2`$, so (3) gives $`|R_M|\ll \sqrt B(1+r)+B`$ and $`\|R_{\le M}\|_2\le2r`$ when $B$ is sufficiently small.

For any positive integer $q$ the recurrence gives

~~~math
       \sum_{a\le M/q}\frac{|R_{aq}|}{a}
           \ll\sqrt B(1+\|R_{\le M}\|_2).                            \tag{6}
~~~

Indeed the term $g$ costs $O(\sqrt B)$ by Cauchy–Schwarz. For the convolution use the [bound on multiples (4)](../2026-12-22/applying-integer-trace-constraints-before-estimating-the-recurrence.md#the-recurrence-on-multiples-of-an-index). Pair the indices of $b$ and $R$ in complementary residue classes modulo $q$, apply the bounded Hilbert matrix on each pair, then Cauchy–Schwarz over the classes. The cost is $`O(\|b\|_2\|R_{\le M}\|_2)`$. To handle $\eta$ use (3) only for $a\le 1/B$, so its contribution is $O(B\ln(2/B))$. The remaining terms of the left side are $`O(\sqrt B\|R_{\le M}\|_2)`$ by Cauchy–Schwarz.

Now (2) and (6), with sequence norms on the prefix through $M$, imply

~~~math
      \sum_{n\le M}|f_n R_n|
       \le \sum_{q\le M}|f_q|^2\sum_{a\le M/q}\frac{|R_{aq}|}{a}
       \ll (\sqrt B+c)\|f\|_2^2.
~~~

Take $c$ and then $`b_0`$ sufficiently small that the last expression is at most $`\|f\|_2^2/2`$. Pairing $f=y+R$ with $f$ gives $`\|y\|_2\ge\|f\|_2/2\ge r/2`$, a contradiction. This proves the first line of (1).

## Charging low modes to the Dirichlet energy

We can remove all the first $K$ raw traces by a rational function of cyclotomic factors. The price in higher Fourier modes is controlled by a weighted sum of those same traces.

For an integer $1\le K\le \min(L^{-1},B^{-3})$, divide $R(X)$ by

~~~math
                           \prod_{k\le K}(X^k-1)^{\lambda_k}.
~~~

This does not affect $B$ or $L$. The new degree counting roots once is at most $d+K(K+1)/2\le 2d$ for sufficiently small $`b_0`$, since $B^{-6}\ll(\ln(2d))^{18}$ by the degree bound. Increase the constant $C$ in $N$ once so that the first line of (1) applies to the new function through the original $N$. The modification subtracts from $`y_n`$ the sequence

~~~math
                   v_n=\sum_{\substack{k\mid n\\ k\le K}}
                                        \frac{k}{n}\lambda_k.
~~~

Indeed all the new roots have modulus one. For $n\le K$ we have $`v_n=f_n`$ and

~~~math
             |f_n-y_n|\le 2 B e^{nL}\le 2e B.                         \tag{7}
~~~

This follows by the mean value theorem on every radius, charging the sum of absolute log radii with the absolute multiplicities.

For every $`0<\gamma<1`$ the usual divisor bound $`\tau(n)\ll_\gamma n^\gamma`$ follows by bounding $e+1$ by $p^{\gamma e}$ for each sufficiently large prime $p$ and allowing a fixed factor at each smaller prime. By Cauchy–Schwarz,

~~~math
 \begin{aligned}
       \sum_{n>K}|v_n|^2
         &\le \sum_{k\le K}|\lambda_k|^2
                       \sum_{a>K/k}\frac{\tau(ak)}{a^2}
            \ll_\gamma K^{-1+\gamma}\sum_{k\le K} k|\lambda_k|^2,
       \\ \sum_{k\le K}k|\lambda_k|^2
         &\le\sum_{u\le K}u|f_u|^2\sum_{a\le K/u}\frac{\tau(au)}a
            \ll_\gamma K^\gamma\sum_{u\le K} u|f_u|^2.
 \end{aligned}                                                        \tag{8}
~~~

In the second line use Möbius inversion $`\lambda_k=\sum_{a\mid k}\mu(a)f_{k/a}/a`$. Taking $`D_N=\sum_{n\le N}n|y_n|^2`$, the first line of (1) applied to the modified function, (7) and (8) now give

~~~math
  \frac1B\ll \sum_{n\le N}|y_n-v_n|^2
       \ll_\gamma K B^2+\frac{D_N}{K}
                     +K^{-1+2\gamma}(D_N+K^2B^2).
~~~

Write $X=\min(L^{-1},B^{-3})$, choose $\gamma=\epsilon/8$ and take $K=\lfloor X^{1-\epsilon/2}\rfloor$. We have $K^{1+2\gamma}B^3=o(1)$ as $B\to0$, and $K^{1-2\gamma}\gg X^{1-\epsilon}$. This proves the second line of (1). For $B$ above the small threshold depending on $\epsilon$ use the first line directly, since $X\le B^{-3}$.

## A degree factor for differences of records

For products of records we can put the actual degrees into the energy bound for the logarithm and stop **below** the degree in the two-record case. Write $`H_m`$ for the minimum positive log Mahler measure of an algebraic unit of degree at most $m\ge2$. At each strict record $m$, meaning $`H_m<H_{m-1}`$ for $m>2$, let $`P_m`$ be one attaining minimal polynomial.

Take any finite nonempty set of such record degrees. For each selected $m$ take a positive integer $`q_m`$ and let $`P_{m,q_m}`$ be the polynomial whose roots are the $`q_m`$-th powers of the roots of $`P_m`$. Take

~~~math
        R=C_0\prod_m P_{m,q_m}^{c_m},\qquad
        c_m\in\mathbb Z\setminus\{0\},\qquad
        B=\sum_m |c_m|q_m H_m ,
~~~

where $`C_0`$ is an optional quotient of products of cyclotomic polynomials. Cancel any common factors. Let $`d_*`$ be the sum of the numerator and denominator degrees **including** the cyclotomic factors and all multiplicities. Put

~~~math
         d_2=\sum_m c_m^2m,\qquad
         h=\frac{d_*B}{d_2},\qquad
         K=\left\lceil\frac{d_*^2}{d_2}h^{1/6}\right\rceil .
~~~

In this section use only the centered logarithm $G$ of $R$. Uniformly as $B\to0$, subject to $`d_*\le d_2 B^{-1/4}`$, we have

~~~math
   \boxed{\displaystyle
         \sum_{n=1}^{2K}n|\widehat G(n)|^2
                    \ \gg\ d_2 h^{-1/3}\ln(1/h),}                    \tag{9}
~~~

where the degree condition is automatic without cyclotomic factors. It gives $h\le B^{3/4}$ and $`d_*\le d_2 h^{-1/3}`$. In particular the difference of any two record profiles of total degree $`d_*`$ and log cost $B$ satisfies

~~~math
       \sum_{1\le n\le 2\lceil d_* B^{1/6}\rceil}
                  n|\widehat G(n)|^2\gg d_* B^{-1/3}\ln(1/B).
~~~

The proof combines the [fourth-root method for shift volumes](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) and the [finite cutoff below the degree](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#a-shorter-range-without-the-discriminant-hypothesis). We charge every nontorsion factor in a given half of the quotient at once. To combine the two halves we need a one-sided bound on their cross term.

### Charging all the factors in a product

At a strict record, every positive power has the original degree. Otherwise the relative norm down to the field of the power is a root of unity times a positive power of the original unit. It is nontorsion and has log measure at most that of the original unit, by grouping embeddings. This contradicts strictness. In particular distinct selected degrees remain distinct after powering. At a single degree two different positive powers have different maximum root moduli.

Write $`R=F_+/F_-`$ with coprime monic polynomials. Let $F$ be one of $`F_+,F_-`$ of positive degree $D$, and let $d'$ be its contribution to $`d_2`$. Write $`T_F(k)`$ for the volume of the first $k$ coefficient shifts of $F$, with $`T_F(0)=1`$. Set

~~~math
 \begin{gathered}
        X=\ln(1/h),\quad Q=c h^{-2/3}X,\quad
        s=\#\{p\text{ prime}:Q\le p\le 2Q\},\quad r=\lceil\sqrt s\rceil,
                \\ W=(s+r)D,\qquad J_0=\lceil 2QW\rceil .
 \end{gathered}
~~~

Here $c>0$ is a small fixed absolute constant. The prime number theorem gives $s\asymp c h^{-2/3}$ and $\ln Q\asymp X$, with absolute comparison constants for $h$ sufficiently small depending on $c$.

For each selected prime $p$ let $`V_p`$ be the polynomial on all $p$-th powers of roots of $F$, using the **maximum** original multiplicity in each fiber. Thus $`\deg V_p\le D`$. By the [coordinate restriction bound (6)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#the-polynomials-for-a-single-prime),

~~~math
                   \ln T_{V_p}(W-\deg V_p)\le\ln T_F(J_0).
~~~

Indeed $`pW\le J_0`$, and adding shifts to a monic polynomial never decreases its volume. Start at $A=F^r$ and replace $A$ by $`\mathrm{lcm}(A,V_p)`$ successively over the $s$ primes. The degree always fits in $W$. At each step $`J=\gcd(A,V_p)`$ has only cyclotomic factors, by the powering property above. Therefore

~~~math
                 \ln|\mathrm{Res}(A/J,V_p/J)|\ge r d'\ln p .
~~~

In fact $A/J$ contains at least $`r|c_m|`$ copies of each selected factor on this side, and $`V_p/J`$ contains $`|c_m|`$ copies of its $p$-th power polynomial. The latter polynomial agrees with the former factor modulo $p$ by Frobenius on elementary symmetric functions. Its value at a root of that factor has norm divisible by $p^m$, giving the stated bound by multiplicativity. All other resultant terms are nonzero integers.

Apply the [inequality for the two shift volumes (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at width $W$ to each step. The terms of the successive $A$ telescope and the gcd volumes are at least one. With the [finite Toeplitz bound (4)](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) this gives

~~~math
   rs d'\ln Q
      \le \ln T_{F^r}(W-rD)+s\ln T_F(J_0)
      \le (r^2+s)\ln T_F(J_0)+r^2 D/2 .
~~~

Consequently $`D+\ln T_F(J_0)\gg \sqrt c\, d' h^{-1/3}X`$. For a constant side use $`J_0=0`$ and zero volume logarithm. Summing over both sides and subtracting their linear volume costs yields

~~~math
      \sum_{F=F_+,F_-}\big(\ln T_F(J_0)-J_0\ln M(F)\big)
                      \gg d_2 h^{-1/3} X .                           \tag{10}
~~~

Here $`J_0`$ depends on the side. Indeed the subtracted costs together are $`O(c^2 d_*B h^{-4/3}X)=O(c^2 d_2 h^{-1/3}X)`$, and $`d_*\le d_2 h^{-1/3}`$. First choose $c$ sufficiently small and then let $h$ tend to zero.

### Combining the two Fourier lists

For each nonconstant side take $k=\lceil D h^{-1/12}\rceil$ and let $`s_n(F)`$ denote its folded moments, counting roots with multiplicity. The [finite Fourier cutoff (2)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test) gives

~~~math
       \ln T_F(J_0)-J_0\ln M(F)
               \ll \sum_{n\le K}\frac{|s_n(F)|^2}{n}+D+\frac{kD}{K}.
~~~

Indeed $`J_0\ge k`$ for small $h$, the ratio $`\ln(J_0/D)/\ln(k/D)`$ is bounded, and completing squares bounds the finite quadratic maximum by half the Fourier sum. The last two terms together over both sides cost $`O(d_*+d_2 h^{-1/4})`$, using $`K\ge d_*^2 h^{1/6}/d_2`$. They are negligible in (10).

Use the [finite minorant weights (3)](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients) at cutoff $2K+1$. These weights $`v_n`$ lie in $[0,1]$ and satisfy $`v_n\ge1/8`$ for $n\le K$. By the folded distance and minorant inequalities there,

~~~math
  \mathop{\rm Re}\sum_{n\le 2K}\frac{v_n}{n}
                      s_n(F_+)\overline{s_n(F_-)}
               \le d_*B+\frac{d_*^2\ln 2}{2K+1}
                       -\ln|\mathrm{Res}(F_+,F_-)| .
~~~

In detail, for each pair of roots $z,z'$ with folded points $w,w'$ use
$`|z-z'|\le\max(1,|z|)\max(1,|z'|)|1-w\overline{w'}|`$ and apply the minorant to $`-\ln|1-w\overline{w'}|`$. The resultant is a nonzero integer and $`d_*B+d_*^2/K\ll d_2(h+h^{-1/6})`$. Thus subtracting twice this cross term in the weighted sum of squares loses only a negligible portion of the lower bound. Since $`|s_n(F_+)-s_n(F_-)|=2n|\widehat G(n)|`$, dropping the weights proves (9).

## Energy paid across record drops

For example, take a record $`P_m`$ with $`H_m`$ sufficiently small. Any product of later record polynomials with integer exponents of total absolute log cost at most $`H_m`$ has centered log profile at squared $L^2$ distance $`\gg 1/H_m`$ from that of $`P_m`$. One can insert **any** rational product of cyclotomic factors on either side, with no restriction on its degree or multiplicities. This follows from (1) for their quotient since the original factor cannot cancel. The same statement holds for the centered discrepancy. For later powered records use the powered log costs, since the degrees are unchanged.

For the logarithm we can compare with **every** earlier bounded-measure polynomial on a shorter prefix. Take a new record of degree $d$ and log measure $`v=H_d\to0`$. Write $`K_v=\lceil d v^{1/6}\rceil`$. Take any monic integer polynomial $Q$ with

~~~math
     \gcd(Q,P_d)=1,\qquad \deg Q\le d v^{-1/6},
                       \qquad \ln M(Q)\le v^{-1/3}.
~~~

In particular one can use the preceding record, or a product of earlier ones up to these limits. Write $`G_{d,Q}`$ for the centered logarithm of $`P_d/Q`$ on the circle. Then

~~~math
     \boxed{\displaystyle
     \sum_{n=1}^{2K_v} n|\widehat G_{d,Q}(n)|^2
                          \gg d v^{-1/3}\ln(1/v).}                   \tag{11}
~~~

Indeed apply (10) and the finite cutoff to $`P_d`$ alone. This gives $`\sum_{n\le K_v}|s_n(P_d)|^2/n\gg d v^{-1/3}\ln(1/v)`$, also the [single-polynomial bound (6)](../2026-12-21/an-abel-sum-and-a-cutoff-below-the-degree.md#a-shorter-range-without-the-discriminant-hypothesis). Using the minorant at $`2K_v+1`$, keep this diagonal, discard the nonnegative diagonal from $Q$, and apply the cross term bound above with the individual costs. Its upper bound is

~~~math
          d\ln M(Q)+v\deg Q+\frac{d\,\deg Q\ln 2}{2K_v+1}
                              \ll d v^{-1/3}.
~~~

This proves (11) even if the previous minimum exceeds $v$ by an arbitrarily large factor. In fact the same proof allows **any convex combination** of the centered profiles of admissible polynomials in place of the profile of $Q$. The cross term bound is linear in that profile, and the discarded diagonal is still a squared norm.

Use the [bounded rational two-derivative statistic](reading-degree-minima-and-their-drops-from-three-abel-derivatives.md#a-bounded-test-using-just-two-derivatives) $`W_D`$. At each strict record $d\ge5$ choose any admissible $`Q_d`$ as in (11), or minimize the sum there over all admissible polynomials. This is a finite minimum by the coefficient bounds, with the constant polynomial one available. One can also minimize over the compact convex hull of their profiles, using $`G_{d,Q_d}`$ for the resulting difference. Define

~~~math
     \mathcal E(M)=\sum_{\substack{5\le d\le M\\ H_d\lt H_{d-1}}}
          \frac{W_{d-1}}d\sum_{n=1}^{2K_{H_d}}
                          n |\widehat G_{d,Q_d}(n)|^2 .
~~~

Under failure of uniform exponential growth of ordinary binary sums we have

~~~math
           \boxed{\displaystyle
             \mathcal E(M)\gg H_M^{-1/3}\ln(1/H_M).}                \tag{12}
~~~

Indeed $`H_M\to0`$ in that case by the [equivalence with the unit minima](many-starts-for-one-word-and-a-single-translate-intersection.md#consequence-for-the-uniform-bound). Consider sufficiently late jumps with $`u=H_{d-1}>v=H_d`$ and $\delta=1-v/u$. The clipping in the derivative theorem is then inactive. If $\delta\ge(d-1)^{-2}$ then $`W_{d-1}\gg \delta`$, so (11) contributes at least an absolute multiple of $\delta v^{-1/3}\ln(1/v)$. This controls the whole interval of log measures crossed in that step since

~~~math
       \int_{\ln(1/u)}^{\ln(1/v)} t e^{t/3}\,dt
           \le 3 v^{-1/3}\ln(1/v)\big(1-(v/u)^{1/3}\big)
           \le 3\delta v^{-1/3}\ln(1/v).
~~~

For smaller relative drops the right side is summable in $d$ by $v\gg(\ln d)^{-3}$. The consecutive intervals end at $`\ln(1/H_M)`$. Integrating proves (12).

In particular $`\sum_{4\le D<M}W_D\ll\ln(2+\mathcal E(M))`$. Indeed the derivative theorem bounds the sum by a constant times one plus the sum of the relative drops, which is at most $`\ln(H_2/H_M)`$ before adding one. At positive infimum the sum of the tests is already bounded.

A bounded subsequence of $\mathcal E(M)$ would suffice to prove uniform growth. We have a lower bound on the angular variation required in case of failure. An upper bound excluding this much variation remains open.
