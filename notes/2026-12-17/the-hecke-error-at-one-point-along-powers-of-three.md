# The Hecke error of the log scores at one point along powers of three

Let $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, where $`P`$ ranges over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[m]}`$ are the $`m`$th powers of those of $`P`$, with multiplicities. The norm sums absolute coefficients. Write $`g_m=\ln G_m`$, $`h=\inf_P\ln M(P)`$ and $`P_0=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1`$ for the benchmark polynomial. The score bounds give $`g_m/m\to h`$. [Score bounds and first-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Take the odd Fourier part of the Lambert series of the log scores,

~~~math
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m},\qquad F(q)=\frac{B(q)-B(-q)}2.
~~~

For $`f=\sum a_nq^n`$ write $`U_3f=\sum a_{3n}q^n`$, $`V_3 f=f(q^3)`$ and $`T_3=U_3+3V_3`$. Fix one real $`0<q<1`$, for instance $`e^{-2\pi}`$. Write each odd $`n=3^a w`$ with $`3\nmid w`$. With $`\tau`$ the divisor count and $`\sigma_1`$ the sum of divisors, set

~~~math
 W(q)=\sum_{n\ {\rm odd}}\tau(w)q^n,\qquad C(q)=\sum_{n\ {\rm odd}}3^a\sigma_1(w)q^n,
 \qquad A_k(q)=\frac{[U_3^k(4I-T_3)F](q)}{2W(q)}.
~~~

The nonconstant Eisenstein model for $`B`$ is $`E(q)=\sum m q^m/(1+q^m)`$. Adding $`1/24`$ gives the weight-two modular form $`(2E_2(2z)-E_2(z))/24`$ for $`q=e^{2\pi iz}`$. Its odd part is annihilated by $`4I-T_3`$. Each iteration uses the same operator and interior evaluation. [Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html) · [Hecke limit for the unrestricted scores](summable-hecke-errors-at-arbitrarily-spaced-widths-of-the-score-series.md#the-rate-of-convergence-to-an-eisenstein-series)

**Theorem.** If the benchmark persists, $`0<A_k(q)\le30\ln2`$ for every $`k\ge0`$. A first drop gives $`A_k(q)\ge56\ln2`$ for every sufficiently large $`k`$. Boundedness on an unbounded subsequence is equivalent to attainment of $`h`$ by some unit. For a positive gap alone it suffices that

~~~math
 \sum_{k\ge3}\frac{k^3}{(\ln k)^4}\frac{A_k(q)}{3^k}\lt\infty .            \tag{1}
~~~

In particular $`A_k(q)=O(3^k/k^4)`$ suffices. Every term is defined directly from the unrestricted scores.

## Why applying the operator removes the small widths

Put $`v_j=(3g_j-g_{3j})/2`$. Multiplying $`P^{[j]}`$ at the three cube-root rotations of its argument gives $`P^{[3j]}(T^3)`$ up to sign. Norm submultiplicativity, applied to a degree-$`d_j`$ winner at $`j`$, gives $`v_j\ge d_j\ln2`$. At odd $`n`$ the coefficient of $`F`$ is $`\sum_{m\mid n}g_m`$, since each quotient $`n/m`$ is odd. Successive divisor sums cancel in $`4I-T_3`$, giving

~~~math
 A_k(q)=\frac{1}{W(q)}
       \sum_{\substack{n=3^a w\ {\rm odd}\\3\nmid w}}q^n\sum_{d\mid w}v_{3^{a+k}d}.   \tag{2}
~~~

This is a positive average with every width at least $`3^k`$. If a degree-$`d`$ unit attains $`h`$, the score bounds give $`mh\le g_m\le mh+2d\ln2`$, whence $`v_j\le3d\ln2`$. For the benchmark $`d=10`$. If $`h`$ is unattained, all winning degrees tend to infinity. Otherwise a subsequence with bounded degrees and bounded measures lies in a finite coefficient box, and a recurring winner attains $`h`$. After a first drop, every sufficiently late winner has measure below the benchmark, by $`g_m/m\to h<\ln M(P_0)`$. The established degree bound of 56 below the benchmark gives the claim by (2). [Degree bound for the first drop](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#what-the-cusp-averages)

## A sufficient growth bound at the same interior point

Put $`L_k(q)=3^{-k}[U_3^k(I-V_3)F](q)`$. At odd $`n=3^a w`$ its coefficient is $`3^{-k}\sum_{d\mid w}g_{3^{a+k}d}`$. The limit is $`h3^a\sigma_1(w)`$ and $`g_m=O(m)`$ gives dominated convergence at the fixed $`q`$. From $`U_3 V_3=I`$ we have $`(3I-U_3)(I-V_3)=4I-T_3`$. Telescoping yields

~~~math
 L_K(q)-hC(q)=\frac{2W(q)}3\sum_{k\ge K}\frac{A_k(q)}{3^k}.                \tag{3}
~~~

In particular the series in (1) with its factor $`k^3/(\ln k)^4`$ removed always converges. The additional weight is the arithmetic requirement.

The degree-height bound gives $`g_m/m\ge(9/4-o(1))(\ln\ln m/\ln m)^3`$. Indeed every winning degree is $`O(m)`$ by the benchmark score. For degrees tending to infinity apply Louboutin's bound and eventual monotonicity of the comparison function. Bounded degrees have a fixed positive gap. At each fixed $`n,d`$ in $`L_K`$ take $`m=3^{a+K}d`$. Positivity and Fatou's lemma give

~~~math
 \liminf_{K\to\infty}\frac{K^3L_K(q)}{(\ln K)^3}
             \ge \frac{9C(q)}{4(\ln3)^3}.                                 \tag{4}
~~~

The constant comes from the asymptotic degree-height inequality. [Louboutin's constant recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2)

If $`h=0`$, equations (3) and (4) bound the tail in (3) below by a positive multiple of $`(\ln K)^3/K^3`$. The increments of $`f(k)=k^3/(\ln k)^4`$ are eventually positive and asymptotic to $`3k^2/(\ln k)^4`$. Summing the tails against these increments costs at least a constant times the divergent series $`\sum 1/(k\ln k)`$. Tonelli's theorem contradicts (1). Also $`\sum_{k\ge K}(\ln k)^3/k^4\sim(\ln K)^3/(3K^3)`$ by integral comparison. Thus a zero gap requires

~~~math
 \limsup_{k\to\infty}\frac{k^4A_k(q)}{3^k(\ln k)^3}
             \ge\frac{81C(q)}{8(\ln3)^3W(q)}.
~~~

An arithmetic upper estimate for the positive average (2) strong enough to establish (1) remains open.
