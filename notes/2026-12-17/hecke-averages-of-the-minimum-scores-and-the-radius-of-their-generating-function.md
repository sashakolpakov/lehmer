# Hecke averages of the minimum scores and the radius of their generating function

Let $`P`$ run over minimal polynomials of nontorsion algebraic units. Put $`d=\deg P`$, let $`P^{[m]}`$ have the $`m`$th powers of its roots with multiplicity, and write

~~~math
 G_m=\min_P 2^d\|P^{[m]}\|_1,\qquad g_m=\log G_m,\qquad h=\inf_P\log M(P).
~~~

The norm sums absolute coefficients. We use the scores at all ordinary widths prime to three. For $`q=e^{2\pi iz}`$ define

~~~math
 B(q)=\sum_{3\nmid n}\left(\sum_{d\mid n}g_d\right)q^n,\qquad
 E(q)=\sum_{3\nmid n}\sigma_1(n)q^n
     =\frac{-E_2(z)+4E_2(3z)-3E_2(9z)}{24}.
~~~

All Fourier indices are positive. The divisor sum is invertible by Möbius inversion, so the input scores at all retained widths can be recovered. The function $`E`$ is a holomorphic weight-two modular form on $`\Gamma_0(9)`$. It is the difference of the level-three form $`(3E_2(3z)-E_2(z))/24`$ and its dilation by three. Removing multiples of three gives zero constant term and preserves all the dyadic scores. [Eisenstein series of weight two, Stein](https://wstein.org/books/modform/modform/eisenstein.html)

## Convergence to a modular form

At any prime $`\ell\ne3`$, act on Fourier expansions by the weight-two operator $`T_\ell`$. Its coefficient at $`n`$ is $`b_{\ell n}+\ell b_{n/\ell}`$, with the second coefficient zero for a noninteger index. Put $`P_\ell=T_\ell/(\ell+1)`$ and $`\|A\|_\sigma=\sup_{n\ge1}|[q^n]A|/\sigma_1(n)`$. Then

~~~math
 B\ \ge\ P_\ell B\ \ge\ P_\ell^2 B\ \ge\ \cdots\ \ge\ hE,
 \qquad \lim_{j\to\infty}\|P_\ell^j B-hE\|_\sigma=0.                       \tag{1}
~~~

The inequalities hold at each Fourier coefficient. For every individual competitor of degree $`D`$ and log measure $`H`$ there is an explicit error bound

~~~math
 \|P_\ell^j B-hE\|_\sigma
 \le H-h+2D\log 2
      \left(\frac{2\sqrt\ell}{\ell+1}\right)^j .                             \tag{2}
~~~

In particular a competitor attaining the infimum gives exponential convergence in the norm over **all** Fourier indices. A strict drop below the degree-ten benchmark exists precisely when the first coefficient of the limit is smaller than the log measure of that benchmark. [Dyadic persistence and the degree-ten polynomial](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Hecke operators on Fourier expansions, Stein](https://wstein.org/books/modform/modform/level_one.html)

For the proof, the score of a degree-$`D`$ competitor lies between $`2^D M(P)^m`$ and $`4^D M(P)^m`$. The lower bound is the coefficient norm bound for Mahler measure. The upper bound follows by multiplying the norms of the linear factors. Also, multiplying the $`\ell`$ rotations of a polynomial by $`\ell`$th roots of unity gives $`\|P^{[\ell m]}\|_1\le\|P^{[m]}\|_1^\ell`$. Testing a winner at width $`m`$, of degree $`d_m`$, yields

~~~math
 u_{\ell,m}=\ell g_m-g_{\ell m}\ge (\ell-1)d_m\log2.                       \tag{3}
~~~

If $`n=\ell^v a`$ with $`\ell\nmid a`$ and $`3\nmid n`$, cancellation in the divisor sums gives the exact formula

~~~math
 [q^n]\big((\ell+1)B-T_\ell B\big)=\sum_{e\mid a} u_{\ell,\ell^v e}.       \tag{4}
~~~

All these coefficients are strictly positive. The form $`E`$ satisfies $`T_\ell E=(\ell+1)E`$ by the divisor-sum identity. Both series vanish at multiples of three. Omitting the restriction $`3\nmid n`$ gives (4) at every prime for the unrestricted Lambert series $`\sum_{m\ge1}g_m q^m/(1-q^m)`$.

To prove (2), write $`\tau(n)`$ for the number of positive divisors. The score bounds give $`0\le [q^n](B-hE)\le (H-h)\sigma_1(n)+2D\log2\,\tau(n)`$ at retained indices. On each sequence $`n=a\ell^v`$ use the comparison coefficients

~~~math
 J_{a\ell^v}=\sigma_1(a)(v+1)\ell^{v/2}.
~~~

They satisfy $`\tau(n)\le J_n\le\sigma_1(n)`$, the second inequality by the arithmetic-geometric mean inequality on $`1,\ell,\ldots,\ell^v`$. Direct substitution gives $`T_\ell J=2\sqrt\ell\,J`$, including $`v=0`$. Iterating the positive operator proves (2). Taking first large $`j`$ and then competitors with $`H`$ approaching $`h`$ proves (1).

## The generating function at the prime two

Set $`P=T_2/3`$, $`c_j=[q]P^jB`$, $`k_j=c_j-c_{j+1}`$ and $`K(w)=\sum_{j\ge0}k_jw^j`$. Thus $`k_j>0`$, $`c_j\downarrow h`$, and $`K(1)=g_1-h`$. Write $`t=w/3`$ and $`C(s)=2/(1+\sqrt{1-4s})`$, the Catalan generating function. The following formal identity also holds analytically near zero.

~~~math
 K(w)=C(2t^2)\sum_{v\ge0}
       \frac{2g_{2^v}-g_{2^{v+1}}}{3}
       \big(tC(2t^2)\big)^v.                                              \tag{5}
~~~

Indeed the row at index one of the iterated operator follows walks on the nonnegative integers starting at zero. An upward step has weight $`t`$ and a downward step has weight $`2t`$. The generating function for excursions returning to their starting height without going below it is $`C(2t^2)`$ by first return. A walk ending at height $`v`$ consists of $`v+1`$ excursions separated by $`v`$ unmatched upward steps. Formula (4) at $`n=2^v`$ supplies the remaining factor in (5).

Two possible arithmetic outcomes give different first singularities.

* **If a unit attains $`h`$, the radius of $`K`$ is exactly $`3/(2\sqrt2)`$.** At this positive real point there is a genuine square-root singularity. This includes persistence of the degree-ten benchmark and allows a smaller attaining unit.
* **If $`h=0`$, the radius is exactly one.** Even the weaker condition $`\sum_{j\ge2} j^3 k_j/(\log(j+1))^4<\infty`$ would prove a positive gap. Formula (1) also covers a positive infimum without an attaining unit. The two radius assertions leave that case unclassified.

For the first assertion write $`d_v=(2g_{2^v}-g_{2^{v+1}})/3`$. Attainment in degree $`D`$ gives $`d_v\le4D\log2/3`$ by the score bounds, while (3) gives a fixed positive lower bound. Thus $`A(u)=\sum_v d_v u^v`$ is analytic for $`|u|<1`$. In (5) put $`u=tC(2t^2)`$. Equivalently,

~~~math
 K(w)=(1+2u^2)A(u),\qquad w=\frac{3u}{1+2u^2}.
~~~

The series for $`u(w)`$ has nonnegative coefficients and converges up to $`w=3/(2\sqrt2)`$, where $`u=1/\sqrt2`$. The inverse has a nonzero square-root term there. The derivative of $`(1+2u^2)A(u)`$ at $`1/\sqrt2`$ is strictly positive, so the singularity survives the composition.

For the second assertion put $`s_j=g_{2^j}/2^j`$. These scores decrease by (3). At index one the iteration defining $`c_j`$ only uses indices $`2^v`$ with $`v\le j`$. For each such index the coefficient of $`B`$ is at least $`s_j\sigma_1(2^v)`$. Since $`PE=E`$ and $`[q]E=1`$, one gets $`c_j\ge s_j`$. The degree-height bound gives $`s_j\gg(\log j/j)^3`$. It follows by bounding the winning degree by $`O(2^j)`$ using a fixed competitor and applying the Dobrowolski bound in that degree range. [Degree-height estimate for these scores](../2026-12-16/the-dyadic-local-factor-of-the-unthresholded-score-series.md#why-the-dyadic-coefficients-detect-the-singularity) · [Voutier on the degree-height bound](https://arxiv.org/pdf/1211.3110#page=2)

If $`h=0`$, the tails $`\sum_{i\ge j}k_i=c_j`$ therefore cannot decay exponentially. Since $`K(1)`$ is finite this proves the radius is one. For the stronger criterion, sum the tails against successive differences of $`j^3/(\log(j+1))^4`$. For large $`j`$ these differences are comparable to $`j^2/(\log j)^4`$. Nonnegative summation bounds the proposed moment below by a positive multiple of $`\sum_{j\ \mathrm{large}}1/(j\log j)`$, which diverges.

The missing step is an arithmetic estimate for the actual coefficients $`k_j`$. The comparison with a modular form in (2) leaves its amplitude $`h`$ free. The Catalan identity supplies an analytic test for positivity of that amplitude. A comparison with the benchmark requires identifying its value.
