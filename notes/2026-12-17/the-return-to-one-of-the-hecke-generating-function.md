# The return to one of the Hecke generating function

Let $`g_m`$ be the logarithm of the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[m]}`$ are the $`m`$th powers of the roots of $`P`$ with multiplicity, and the norm sums absolute coefficients. Write $`h=\inf_P\log M(P)`$. The degree-ten Lehmer polynomial has measure $`\tau`$. Its first strict loss at a dyadic width starting at 64 exists exactly when $`h\lt\log\tau`$. [Dyadic comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For the score series $`B(q)=\sum_{3\nmid n}(\sum_{d\mid n}g_d)q^n`$ put $`S=T_2/3`$ for the normalized weight-two Hecke operator and $`c_j=[q]S^jB`$. The series $`S^jB`$ converge to the level-nine Eisenstein series $`\sum_{3\nmid n}\sigma_1(n)q^n`$ multiplied by $`h`$. The successive differences have generating function $`K(w)=\sum_{j\ge0}(c_j-c_{j+1})w^j`$. The walk expansion of the Hecke operator gives the following identity of germs at zero. [Hecke limit and Catalan identity](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md#the-generating-function-at-the-prime-two)

~~~math
 w(u)=\frac{3u}{1+2u^2},\qquad
 F(u)=K(w(u))=\frac{1+2u^2}{3}\sum_{v\ge0}e_v u^v,\qquad
 e_v=2g_{2^v}-g_{2^{v+1}} .
~~~

The parameter $`w`$ reaches one at $`u=1/2`$, reaches its maximum at $`u=1/\sqrt2`$, and returns to one at $`u=1`$. At the first visit $`K(1)=g_1-h`$ is always finite. To study the return define $`J(u)=3(w(u)-1)F(u)`$ using continuation of the germ $`F`$ along $`0\le u<1`$ whenever possible.

**Theorem.** The infimum is attained exactly when this continuation exists and $`\liminf_{u\uparrow1}J(u)`$ is finite. If the least attaining degree is $`d_0`$, the lower and upper limits lie in $`[d_0\ln2,2d_0\ln2]`$.

* If the benchmark persists, the continuation exists and the lower and upper limits lie in $`[\tfrac{23}{2}\ln2,18\ln2]`$.
* After a first drop, either the continuation fails along the interval or $`\liminf_{u\uparrow1}J(u)\ge56\ln2`$.

Continuation and an upper bound strictly below $`56\ln2`$ on one sequence approaching the return would therefore exclude a drop. Continuation alone already implies $`h>0`$. If $`h=0`$, the positive series $`K`$ has radius one and a singularity at $`w=1`$. Local inversion at $`u=1/2`$ would continue it through that point. Establishing the continuation for the unrestricted scores remains open. [Radius-one obstruction](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md#the-generating-function-at-the-prime-two)

## The Abel mean on the return

Let $`d_m`$ be the least winning degree at width $`m`$. Root squaring gives $`e_v\ge d_{2^v}\ln2`$. By Pringsheim's theorem, continuation of $`F`$ along the interval puts the radius of the positive series for $`3F(u)/(1+2u^2)`$ at least at one. Hence throughout this interval

~~~math
 J(u)=(2u-1)(1-u)\sum_{v\ge0}e_v u^v .
~~~

The score of a competitor of degree $`d`$ and log measure $`H`$ has logarithm between $`mH+d\ln2`$ and $`mH+2d\ln2`$, so $`g_m/m\to h`$. If winners along an unbounded sequence have bounded degree, their measures are bounded and their integer coefficients lie in a finite box. A recurring winner then attains $`h`$. Without attainment, $`d_{2^v}\to\infty`$, so the Abel mean of $`e_v`$ tends to infinity whenever the continuation exists. [Pringsheim's theorem, Flajolet and Sedgewick](https://algo.inria.fr/flajolet/Publications/book.pdf#page=258)

If $`h`$ is attained in least degree $`d_0`$, put $`b_v=g_{2^v}-2^vh`$. Testing the attaining candidate gives $`0\le b_v\le2d_0\ln2`$ and bounds all winning degrees by $`2d_0`$. The finite-box argument shows every sufficiently late winner attains $`h`$, so eventually $`b_v\ge d_0\ln2`$. Boundedness now gives convergence of the series for $`F`$ in the open unit disk. Since $`e_v=2b_v-b_{v+1}`$, the Abel means of $`e_v`$ and $`b_v`$ differ by $`O(1-u)`$ by shifting the index. This proves the interval for $`d_0`$. After a drop, testing a fixed unit of measure below $`\tau`$ puts every sufficiently late winner below $`\tau`$. Such winners have degree at least 56 by the reciprocal low-degree bound and Smyth's nonreciprocal bound. [Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Smyth](https://doi.org/10.1112/blms/3.2.169)

## A two-width bound for the benchmark

If the benchmark persists, it wins at every sufficiently late dyadic width. Let $`Q_m`$ be the monic reciprocal polynomial of its eight unit-circle roots raised to power $`m`$. Then $`2\le\|Q_m\|_1\le256`$. The remaining roots are $`\tau^m`$ and $`\tau^{-m}`$. Scaling their quadratic factor by $`\tau^{-m}`$ gives $`-T+O(\tau^{-m})`$ in coefficient norm. Thus

~~~math
 b_v=10\ln2+\ln\|Q_{2^v}\|_1+O(\tau^{-2^v}).
~~~

In fact $`\|Q_m\|_1\|Q_{2m}\|_1\ge8`$. Write $`Q_m(T)=\sum_{j=0}^8 a_j T^j`$ and $`z=\|Q_m\|_1-2`$. The coefficient at $`T^8`$ in $`Q_m(T)Q_m(-T)=Q_{2m}(T^2)`$ is $`2+\sum_{j=1}^7(-1)^j a_j^2`$. The odd-index coefficients occur in equal pairs, so their squared sum is at most $`z^2/2`$. Counting both outside coefficients gives $`\|Q_{2m}\|_1\ge\max(2,4-z^2/2)`$. For $`0\le z\le2`$ use

~~~math
 (2+z)(4-z^2/2)-8=z(2-z)(4+z)/2\ge0 .
~~~

For $`z\ge2`$ use $`2(2+z)\ge8`$. Hence $`b_v+b_{v+1}\ge23\ln2-o(1)`$ and $`b_v\le18\ln2+o(1)`$. A bounded sequence and its shift have Abel means differing by $`o(1)`$. Applying these inequalities to the means gives the benchmark interval without any distribution hypothesis on the dyadic powers of the conjugates.
