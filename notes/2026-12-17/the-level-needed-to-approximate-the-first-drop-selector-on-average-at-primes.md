# The level needed to approximate the first-drop selector on average at primes

At prime Fourier indices one can quantify how much changing the modular level buys. If a first drop occurs, spending a fraction $`b`$ of the total prime logarithmic weight on the level leaves best normalized average error $`1-b+o(1)`$. With no drop the error is zero at level 31. The formula below gives finite bounds throughout the transition and extends to any fixed positive measure threshold.

## The finite inequality

For any bits $`c_m\in\{0,1\}`$ with $`c_1=1`$ and integer $`a`$ set

~~~math
 V=q^a\prod_{m\ge1}(1-q^m)^{24c_m},\qquad
 B_j(F)=[q^j]\,q\,\frac{d}{dq}\log F,\qquad q=e^{2\pi iz}.
~~~

Both poles and zeros are allowed at cusps. Use models $`F\in\mathbb Q(X_0(L))`$ which are modular units, have leading term $`q^a`$ and have $`B_1(F)=-24`$. Write $`\theta_N=\sum_{p\le N}\ln p`$, summing over primes, and define the omitted prime weight

~~~math
 w_N=\frac{1}{\theta_N}\sum_{\substack{p\le N\\c_p=0}}\ln p .
~~~

For $`0\le b\le1`$ restrict the level to $`\ln L\le\ln72+b\theta_N`$. Let $`E_N(b)`$ be the infimum over these models of

~~~math
 \frac{1}{\theta_N}\sum_{p\le N}
       \frac{|B_p(F)-B_p(V)|}{24p}\,\ln p .
~~~

For every integer $`N\ge2`$,

~~~math
 \left(w_N-b-\frac{\ln72}{\theta_N}\right)_+
 \ \le\ E_N(b) \ \le\ (w_N-b)_+ + \frac{\ln N}{\theta_N}.             \tag{1}
~~~

Here $`x_+=\max(x,0)`$. The fixed overhead 72 pays for two composite dilations that set the weight and the leading term without changing any prime coefficient. Both bounds are uniform in all bits, in the leading exponent and in $`b`$.

For the lower bound use $`B_p(V)=-24(1+pc_p)`$. Every rational modular unit at level $`L`$ has a positive power of the form $`C\prod_{d\mid L}\Delta(dz)^{u_d}`$ with integer exponents of sum zero. Indeed the cusp divisors of $`\Delta(dz)/\Delta(z)`$ for $`1<d\mid L`$ span the rational degree-zero cusp divisor space, as follows by grouping the cusps by denominator and using the first differing Euler exponent for independence. Logarithmic differentiation gives

~~~math
                 B_p(F)=(p+1)B_1(F) \qquad(p\nmid L).
~~~

Thus an omitted prime outside $`L`$ contributes exactly $`\ln p/\theta_N`$ to the error. The sum of $`\ln p`$ over distinct prime divisors of $`L`$ is at most $`\ln L`$. This proves the left side of (1). [Divisor argument for rational modular units](../2026-12-15/the-least-modular-level-of-a-first-drop-prefix.md#the-divisors-forced-by-a-finite-prefix)

For the upper bound select a set $`T`$ of omitted primes of total log weight at most $`b\theta_N`$ and at least $`\min(b,w_N)\theta_N-\ln N`$. Take all omitted primes if they fit. Otherwise take a prefix of any ordering, stopping before the next prime would exceed the budget. Put $`u_1=1`$, $`u_p=-1`$ for $`p\in T`$, and choose two integers $`u_8,u_9`$ so that

~~~math
             \sum_d u_d=0,\qquad \sum_d d u_d=a .
~~~

All other exponents are zero. The two equations have determinant one in the two unknowns. Then $`F=\prod_d\Delta(dz)^{u_d}`$ is a rational modular unit with the specified leading term and $`B_1=-24`$. Its level divides $`72\prod_{p\in T}p`$. It matches $`B_p(V)`$ at every retained prime and every selected omitted prime. At each remaining prime the normalized discrepancy is exactly one. This proves (1).

## What the bound would prove for the actual minima

For the first-drop selector use $`a=-30`$ and $`c_m=(G_{64m^6}/1024)\bmod 2`$. Here $`G_j`$ is the least score $`2^{\deg P}\|P^{[j]}\|_1`$ over minimal polynomials of nontorsion algebraic units, with $`P^{[j]}`$ raising roots to the $`j`$th power. If the degree-ten benchmark is optimal, $`V=\Delta(z)/\Delta(31z)`$ gives exactly zero error for every $`N,b`$. A smaller measure makes the set of retained indices finite. Then $`w_N\to1`$ and (1) gives, uniformly for $`0\le b\le1`$,

~~~math
                    E_N(b)=1-b+o(1).
~~~

We used $`\ln N/\theta_N\to0`$, for instance by the prime number theorem. At half the level budget, any bound $`E_N(1/2)\le1/2-\epsilon`$ for fixed $`\epsilon>0`$ along an unbounded sequence would exclude a first drop. Exact agreement of all coefficients on a prefix is unnecessary. The same formula shows why this still requires arithmetic input: it requires positive log weight in the actual retained prime indices along that sequence. No lower bound of that kind for the unrestricted minima is proved here. [Arithmetic selector dichotomy](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval) · [Prime number theorem](https://dlmf.nist.gov/27.12)

For a positive gap alone fix $`1<\lambda\le2`$. Put $`c_m=1`$ when $`m`$ is odd and $`G_m\ge\lambda^m`$, and zero otherwise, with $`a=-1`$. The seed $`G_1=12`$ gives $`c_1=1`$. If every measure is at least $`\lambda`$, the product equals $`\Delta(z)/\Delta(2z)`$. If $`M(P)<\lambda`$ for one fixed unit polynomial of degree $`d`$, the upper bound $`G_m\le4^d M(P)^m`$ makes the selector finite. Thus (1) gives the same two outcomes, and a strict improvement at half budget for this selector would prove the gap $`M(P)\ge\lambda`$. [Odd-index threshold construction](an-exact-modular-approximation-threshold-for-the-first-drop-selector.md#improving-one-coefficient)
