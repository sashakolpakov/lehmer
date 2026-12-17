# The exact distance of a Hecke translate of the odd score series from level four

Let $`g_m`$ be the minimum of $`\ln(2^{\deg P}\|P^{[m]}\|_1)`$ over the minimal polynomials of nontorsion algebraic units. The roots of $`P^{[m]}`$ are the $`m`$th powers of the roots of $`P`$ with multiplicity. Write $`h=\inf_P\ln M(P)`$. Keep the odd Fourier coefficients of the ordinary score series $`B(q)=\sum_{m\ge1}g_m q^m/(1+q^m)`$, giving

~~~math
 A(q)=\frac{B(q)-B(-q)}2=\sum_{n\ {\rm odd}} b_n q^n,\qquad
 b_n=\sum_{d\mid n}g_d .
~~~

Write $`\sigma(n)=\sum_{d\mid n}d`$. For odd $`N`$ apply the weight-two Hecke operator $`T_N`$ to the Fourier series, and measure the error of the best holomorphic weight-two modular approximation of level four by

~~~math
 {\cal E}_N=\inf_{F\in M_2(\Gamma_0(4))}
       \sup_{n\ge1}\frac{|[q^n](T_NA-F)|}{\sigma(n)} .
~~~

The form can be chosen afresh for every $`N`$. The norm uses all positive Fourier indices. Then

~~~math
                 \boxed{2{\cal E}_N=b_N-h\sigma(N).}                       \tag{1}
~~~

For $`N=1`$ this gives $`h=\ln12-2{\cal E}_1`$. Prime-index errors give a wider separation. Put $`\lambda=\ln M(P_0)`$ for the degree-ten Lehmer polynomial. Absence of a first drop on the dyadic score grid beginning at 64 is equivalent to $`h=\lambda`$. [Dyadic benchmark comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

* If $`h=\lambda`$, the set of limit points of $`{\cal E}_\ell`$ along the odd primes is the closed interval from $`(\ln12-\lambda+11\ln2)/2`$ to $`(\ln12-\lambda+18\ln2)/2`$. Its upper endpoint is less than $`11\ln2`$.
* If a unit beats the benchmark, then $`\liminf_{\ell\ {\rm prime}}{\cal E}_\ell\ge(\ln12-h+56\ln2)/2`$. This strictly exceeds $`(\ln12-\lambda+56\ln2)/2`$, which in turn exceeds $`28\ln2`$.
* A bounded subsequence of prime-index errors exists exactly when a unit attains $`h`$. Such a subsequence already implies a positive gap.

Consequently an upper bound of $`(\ln12-\lambda+56\ln2)/2`$ on the prime lower limit would exclude every drop. A finite Fourier prefix gives only a lower bound on the best error.

For the original $`B`$ the level-two weight-two model has nonconstant part $`E_0(q)=\sum_m m q^m/(1+q^m)`$. Its first and second Fourier coefficients agree. For $`B`$ they are $`g_1`$ and $`g_2-g_1`$, and root squaring gives $`g_2\le2g_1-d_1\ln2<2g_1`$ for a winning degree $`d_1`$. Hence even those two coefficients rule out exact equality with any scalar multiple of the model, up to a constant. The bound $`\sup_{|q|=e^{-1/X}}|B(q)-hE_0(q)|=o(X^2)`$ follows from $`g_m-mh=o(m)`$ and $`\sum_m m/(e^{m/X}-1)=O(X^2)`$. The next result isolates the coefficient error that still distinguishes a drop. [Sharp circle estimate for the ordinary series](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md)

## The endpoints of the coefficient range

Write $`s_m=g_m/m`$. The log score of a fixed polynomial of degree $`d`$ and log measure $`H`$ lies between $`mH+d\ln2`$ and $`mH+2d\ln2`$. Thus $`s_m\to h`$. Multiplying the $`k`$ rotations of a powered polynomial by the $`k`$th roots of unity gives $`\|P^{[km]}\|_1\le\|P^{[m]}\|_1^k`$. Testing a winner at $`m`$ gives $`s_{km}\le s_m`$ for every positive integer $`k`$. [Score bounds and powering](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md#convergence-to-a-modular-form)

The level-four form $`E(q)=\sum_{n\ {\rm odd}}\sigma(n)q^n`$ equals $`(-E_2(z)+3E_2(2z)-2E_2(4z))/24`$ with $`q=e^{2\pi iz}`$ and constant term one for $`E_2`$. All forms in $`M_2(\Gamma_0(4))`$ have odd coefficients equal to a single scalar times those of $`E`$. Indeed the space is spanned by $`2E_2(2z)-E_2(z)`$ and $`4E_2(4z)-E_2(z)`$. [Lelièvre and Royer, level-four Eisenstein basis](https://www.imo.universite-paris-saclay.fr/~samuel.lelievre/papers/LeRo1/2005/LeRo1_2up.pdf#page=5)

The coefficients of $`T_NA`$ vanish at even indices. At odd $`n`$ the coefficient formula gives

~~~math
 [q^n]T_NA=\sum_{c\mid(n,N)}c\sum_{e\mid nN/c^2}e\,s_e .
~~~

The weights $`ce`$ sum to $`\sigma(n)\sigma(N)`$ by the Hecke identity for the divisor sum. After dividing by this total we have an expectation of $`s_e`$. Compare the random $`e`$ with a divisor $`d`$ of $`N`$ drawn with probability $`d/\sigma(N)`$. [Hecke action on Fourier expansions](https://wstein.org/books/modform/modform/level_one.html)

At a prime $`p`$ with exponents $`v=v_p(n)`$ and $`w=v_p(N)`$ the mass of $`j=v_p(e)`$ is

~~~math
 \frac{p^j}{\sigma(p^v)\sigma(p^w)}
 \sum_{\substack{0\le i\le\min(v,w)\\2i+j\le v+w}}p^i .
~~~

For $`0\le j\le w`$ this is at most $`p^j/\sigma(p^w)`$, the mass of $`v_p(d)=j`$. Hence the cumulative probability that $`v_p(e)\le k`$ is at most the probability that $`v_p(d)\le k`$ for every integer $`k`$. Drawing both exponents from their inverse cumulative distributions at the same uniform random point gives $`v_p(e)\ge v_p(d)`$. The weights factor over primes. Independent draws at the different primes therefore couple the two divisors with $`d\mid e`$. It follows from $`h\le s_e\le s_d`$ that

~~~math
 h\sigma(N)\ \le\ \frac{[q^n]T_NA}{\sigma(n)}\ \le\ b_N
 \qquad(n\ {\rm odd}).
~~~

At $`n=1`$ the upper endpoint is attained. Along odd primes $`r`$ tending to infinity and coprime to $`N`$, the middle term is $`\sum_{d\mid N}(g_d+g_{rd})/(r+1)`$ and tends to the lower endpoint. Every modular approximant fits the two endpoints with the same odd coefficient scalar. Its maximum error is at least half their separation. Multiplying $`E`$ by their midpoint attains this lower bound at all indices, proving (1).

The endpoints also give unconditional convergence to a fixed modular form. At odd primes $`\ell`$ the Fourier coefficients of $`T_\ell A/(\ell+1)`$ converge in the stated norm to those of $`hE`$. The distance to this fixed form is exactly $`2{\cal E}_\ell/(\ell+1)`$, which tends to zero since $`g_\ell/\ell\to h`$. The error before division by $`\ell+1`$ distinguishes the arithmetic outcomes.

## The two outcomes along primes

We have $`g_1=\ln12`$. A nontorsion quadratic unit needs coefficient norm at least three, and $`T^2-T-1`$ attains it. Degree at least three costs at least sixteen, using the leading and constant coefficients. For any odd prime $`\ell`$, (1) becomes

~~~math
             2{\cal E}_\ell=\ln12-h+g_\ell-\ell h .                        \tag{2}
~~~

If a degree-$`d`$ unit attains $`h`$, then $`g_\ell-\ell h\le 2d\ln2`$. Conversely, bounded errors along an unbounded prime subsequence bound the winning degrees by $`g_\ell-\ell h\ge d_\ell\ln2`$. Their measures tend to $`e^h`$ on that subsequence. Bounded degree and bounded measure allow only finitely many monic integer polynomials, by the elementary coefficient bounds. Hence a unit attains $`h`$. If $`h<\lambda`$, testing any fixed competitor of measure below $`e^\lambda`$ forces the measures of all sufficiently late winners below the benchmark. Every such winner has degree at least 56 by the reciprocal degree census and Smyth's nonreciprocal bound. [Mossinghoff, Rhin and Wu, minimal Mahler measures](https://www.tandfonline.com/doi/abs/10.1080/10586458.2008.10128872) · [Smyth's survey, nonreciprocal polynomials](https://arxiv.org/abs/math/0701397)

When $`h=\lambda`$, the ordinary-width comparison gives $`g_\ell`$ from $`P_0`$ for every sufficiently large prime. Put $`\tau=e^\lambda`$ and let $`e^{\pm 2\pi i\theta_j}`$, for $`1\le j\le4`$, be its eight neutral conjugates. The quadratic for $`\tau^\ell,\tau^{-\ell}`$ divided by $`\tau^\ell`$ converges in coefficient norm to $`-T`$. Hence

~~~math
 g_\ell-\ell\lambda
 =10\ln2+\ln\left\|
 \prod_{j=1}^4(T^2-2\cos(2\pi\ell\theta_j)T+1)
 \right\|_1+o(1).
~~~

The four angles together with one are rationally independent. An integral multiplicative relation among the four chosen conjugates would, after a suitable Galois automorphism, send any chosen factor to $`\tau`$. Its reciprocal was omitted, so all other factors would still have modulus one. Absolute values force the chosen exponent to be zero. By Weyl's criterion and Vinogradov's equidistribution of primes times an irrational number, $`\ell\theta`$ is equidistributed on the four-dimensional torus along primes. [Ordinary-width comparison](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves) · [Prime equidistribution theorem](https://arxiv.org/abs/1702.07365)

The norm inside the logarithm is at least two by the two end coefficients, and at most $`2^8`$ by the product bound. The four root angles $`\pi/8,3\pi/8,5\pi/8,7\pi/8`$ give $`T^8+1`$, attaining the lower endpoint. Four zero angles give $`(T-1)^8`$, attaining the upper endpoint. The torus is connected, the norm is continuous, and each open neighborhood of a point is visited by arbitrarily large primes. This gives the stated interval of limit points.

## A transformation test on the original dyadic widths

Write $`Y(q)=\sum_{j\ge0}g_{64\cdot2^j}q^{2^j}/(1+q^{2^j})`$ and $`R_Y(r)=\lim_{t\downarrow0}tY(e^{2\pi i r-t})`$. At the two equivalent cusps $`1/4`$ and $`1/8`$ these limits exist and satisfy

~~~math
 2R_Y(1/8)-R_Y(1/4)=64h-K,\qquad K=(g_{256}-g_{128})/2>0.                 \tag{3}
~~~

Indeed $`x/(1+x)=x/(1-x)-2x^2/(1-x^2)`$. The weights of the resulting kernels $`q^{2^j}/(1-q^{2^j})`$ are $`w_0=g_{64}`$ and $`w_j=g_{64\cdot2^j}-2g_{64\cdot2^{j-1}}\le0`$ for $`j\ge1`$. Telescoping gives $`\sum_j w_j/2^j=64h`$ and absolute convergence. Each kernel times $`t`$ has absolute value at most $`2^{-j}`$. At a primitive root of order $`2^k`$ dominated convergence gives $`R_Y(r)=64h-g_{64\cdot2^{k-1}}/2^{k-1}`$ for $`k\ge1`$. This proves (3). The previously certified scores at 128 and 256 both equal the degree-ten scores, and the second is larger. [Certified dyadic scores](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

The matrix with rows $`(1,0)`$ and $`(4,1)`$ belongs to $`\Gamma_1(4)`$ and sends $`1/4`$ to $`1/8`$. Its weight-one transformation law gives $`2R(1/8)=R(1/4)`$ for any holomorphic weight-one modular form on this group. The multiplier at $`1/4`$ is two and the imaginary height is divided by four to first order. The Fourier expansion of a holomorphic form at the cusp gives the same leading coefficient on the image path as on the vertical path.

For the first-drop test let $`C=Y_0-Y`$, where $`Y_0`$ uses the degree-ten polynomial at all widths. Its two residues are both $`64(\lambda-h)`$ because the two scores used in $`K`$ agree. Hence the single equality $`2R_C(1/8)=R_C(1/4)`$ is equivalent to absence of a first drop. For the positive-gap question, an absolute bound $`|2R_Y(1/8)-R_Y(1/4)|<K`$ suffices by (3). An independent bound for the transformation error of the scores at these two cusps remains open.

## What a bound at one prime would certify

Suppose $`\ell\ge4096`$ is prime and $`{\cal E}_\ell\le28\ln2`$. Equation (2) forces every winner at width $`\ell`$ to have degree less than 56. If there is a first dyadic drop at width $`D`$, a winner there has degree $`d\ge56`$ and log measure $`H`$ satisfying $`D(\lambda-H)>(d-20)\ln2`$. At every width $`k\ge17D/6`$ we have $`k(\lambda-H)>(2d-10)\ln2`$ since $`(2d-10)/(d-20)\le17/6`$. Testing this winner costs less than $`k\lambda+10\ln2`$, a lower bound on the benchmark log score. At ordinary widths at least 4096, every strict improvement has winning degree at least 56. Applying this at $`k=\ell`$ yields

~~~math
        {\cal E}_\ell\le28\ln2\quad\Longrightarrow\quad D>6\ell/17
        \qquad(\ell\ge4096).
~~~

The unrestricted upper bound along unbounded primes remains open. The modular approximation problem has an explicit optimizer. The unknown is how far the first normalized Hecke coefficient lies above its limiting value at large prime Fourier indices. [Degree comparison at a strict improvement](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)
