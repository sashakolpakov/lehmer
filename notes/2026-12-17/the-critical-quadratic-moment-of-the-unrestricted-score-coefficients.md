# The critical quadratic moment of the unrestricted score coefficients

For each minimal polynomial $`P`$ of a nontorsion algebraic unit write $`H_P=\ln M(P)`$, $`d_P=\deg P`$ and $`h=\inf_P H_P`$. Let $`g_m=\min_P\ln(2^{d_P}\|P^{[m]}\|_1)`$, where the roots are raised to the indicated power with multiplicity and the norm sums the absolute coefficients. The coefficients of the doubling difference of the log-score Lambert series are

~~~math
 u_m=2g_m-g_{2m},\qquad b_n=\sum_{k\mid n,\ k\ {\rm odd}} u_{n/k}.
~~~

Root squaring gives $`u_m\ge d_m\ln 2`$ for every winner of degree $`d_m`$. Let $`\zeta_o(s)=(1-2^{-s})\zeta(s)`$. Define

~~~math
 E(X)=\sum_{16\le n\le X}\frac{b_n^2}{n^3}
                 \left(\frac{\ln n}{\ln\ln n}\right)^7,\qquad
 C=\frac{\zeta_o(3)\zeta_o(2)^2}{\zeta_o(4)},\qquad
 B=9C\left(\frac92\ln 2\right)^2.
~~~

**Theorem.** The unweighted sum $`\sum b_n^2/n^3`$ is finite unconditionally. If $`h=0`$ then

~~~math
 \limsup_{X\to\infty}\frac{E(X)}{\ln\ln\ln X}\ \ge\ B .
 \tag{1}
~~~

If that upper limit is finite and $`h=0`$, the lower limit is also at least $`B`$. Consequently even an upper limit strictly below $`B`$ proves a positive gap. This allows a diverging weighted moment. The needed upper estimate for the genuine coefficients remains open. The lower bound here concerns the positive-gap question and does not require the infimum to be attained.

## Removing the phases in quadratic mean

Let $`F(t)=\min_P(tH_P+d_P\ln2)`$, $`r(t)=F(t)/t`$ and $`V(t)=2F(t)-F(2t)`$. The envelope is concave and increasing. Its slopes decrease, so $`V`$ is nondecreasing, and $`V\ge0`$ by concavity and $`F(0)>0`$. One has $`F(t)=O(t)`$ for $`t\ge1`$ by a fixed competitor and $`r(t)\downarrow h`$ by testing each fixed polynomial. The power-saving estimate for the coefficient excess at the unrestricted switching minima holds on every dyadic interval:

~~~math
 0\le g_m-F(m),\qquad
 \sum_{M\le m\lt2M}(g_m-F(m))\ll M^{8/5}\ln^{4/5}(2M).
~~~

Its proof tests envelope minimizers on consecutive windows, uses decreasing envelope slopes for the error in switching winners, and applies the discriminant sum over widths to each tested polynomial. No bound on the winning degrees beyond $`O(M)`$ is required. [Phase estimate and its hypotheses](a-power-saving-for-the-phase-error-in-the-unrestricted-real-hecke-cusp.md#estimating-all-the-switching-minima-on-a-dyadic-interval)

At $`m`$ and $`2m`$ all log scores are $`O(M)`$ on this interval. The phase estimate gives an $`L^1`$ bound of the same order for $`u_m-V(m)`$, hence a sum of squares $`O(M^{13/5}\ln^{4/5}(2M))`$. Put $`b_n^F=\sum_{k\mid n,\ k\ {\rm odd}}V(n/k)`$. Summing dyadic intervals and using the Euclidean triangle inequality over odd dilations gives

~~~math
 \sum_{n\le X}|b_n-b_n^F|^2\ll X^{13/5}\ln^{4/5}(2X).
 \tag{2}
~~~

Indeed the norm of the $`k`$th dilation costs $`O((X/k)^{13/10}\ln^{2/5}(2X))`$, summable in $`k`$. Thus the difference has finite quadratic norm with weight $`n^{-3}(\ln n/\ln\ln n)^7`$. The square roots of the two truncated moments differ by $`O(1)`$ at every $`X`$. This removes the coefficient phases at the precision of (1).

## The tail on each fixed progression of multiples

For any fixed integer $`l\ge1`$ and $`Y\to\infty`$,

~~~math
 \sum_{m\ge Y,\ l\mid m}\frac{u_m}{m^2}
 =\frac{2}{l}\int_Y^{2Y}(r(t)-h)\frac{dt}{t}
   +O_l\!\left(Y^{-2/5}\ln^{4/5}(2Y)\right).
 \tag{3}
~~~

On replacing $`u_m`$ by $`V(m)`$ the total absolute error over all $`m\ge Y`$ is as stated by dyadic summation. The sum of $`V(m)/m^2`$ on multiples of $`l`$ differs from $`l^{-1}\int_Y^\infty V(t)t^{-2}dt`$ by $`O_l(1/Y)`$. To see this, the counting function of multiples minus $`t/l`$ is bounded, and the variation of $`V(t)/t^2`$ on each dyad $`[T,2T]`$ is $`O(1/T)`$ by monotonicity and $`V=O(T)`$. Finally $`V(t)/t^2=2(r(t)-r(2t))/t`$. Integrating first to a finite upper endpoint and sending it to infinity gives (3).

In particular $`\sum u_m/m^2<\infty`$. Since $`0\le u_m\ll m`$, this also proves $`\sum u_m^2/m^3<\infty`$. The triangle inequality in the latter weighted norm transfers convergence to $`b_n`$, because odd dilation by $`k`$ multiplies the norm by $`k^{-3/2}`$.

Suppose now $`h=0`$. Set $`P_*(Y)=(\ln\ln Y/\ln Y)^3`$ at large arguments. We have $`r(Y)\ge(9/4-o(1))P_*(Y)`$. Indeed a minimizing degree for $`F(Y)`$ is $`O(Y)`$ by its degree penalty. The Louboutin lower bound for a nontorsion unit of sufficiently large degree $`d`$ is $`H_P\ge(9/4-o(1))P_*(d)`$. The function $`P_*`$ eventually decreases, and polynomials in bounded degree have a positive measure gap. Together these imply the bound on $`r`$. Since $`P_*(aY)/P_*(Y)\to1`$ for fixed $`a>0`$, (3) gives

~~~math
 \liminf_{Y\to\infty}\frac1{P_*(Y)}
          \sum_{m\ge Y,\ l\mid m}\frac{u_m}{m^2}
 \ge\frac{A_0}{l},\qquad A_0=\frac92\ln2 .
 \tag{4}
~~~

[Louboutin's constant and hypotheses, Smyth §4.2](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## The arithmetic factor and the seventh power

For fixed $`J`$ let $`S_J(n)=\sum_{j\mid n,\ j\le J,\ j\ {\rm odd}}1/j`$. It is a nonnegative periodic function. Its mean square is
$`C_J=\sum_{i,j\le J,\ i,j\ {\rm odd}}\gcd(i,j)/(i^2j^2)`$, by counting multiples of the least common multiple. Write

~~~math
 A_J=A_0\!\sum_{\substack{k\ge1,\ j\le J\\ k,j\ {\rm odd}}}
                     \frac{\gcd(k,j)}{k^2j^2}.
~~~

Expanding $`b_nS_J(n)`$, putting $`n=km`$ for each odd $`k`$ in its divisor sum, and applying (4) at $`Y/k`$ with $`l=j/\gcd(k,j)`$ gives

~~~math
 \liminf_{Y\to\infty}
 \frac{\sum_{n\ge Y}b_nS_J(n)/n^2}{P_*(Y)}\ge A_J .
 \tag{5}
~~~

Truncate $`k`$ first and then use positivity. The sum defining $`C`$ is obtained without either cutoff. On writing $`k=ga`$, $`j=gb`$ with coprime $`a,b`$, the sum factors as $`\zeta_o(3)\zeta_o(2)^2/\zeta_o(4)`$. Hence $`C_J\to C`$ and $`A_J\to A_0C`$.

Fix $`J`$, put $`a_k=\sum_{e^k\le n<e^{k+1}}b_nS_J(n)/n^2`$ and $`T_K=\sum_{k\ge K}a_k`$. These tails are finite by $`\sum b_n/n^2=\zeta_o(2)\sum u_n/n^2`$. Equation (5) states $`T_K\ge(A_J-o(1))(\ln K/K)^3`$. Put $`w_k=(k/\ln k)^7`$ for $`k\ge3`$. Periodicity gives $`\sum_{e^k\le n<e^{k+1}}S_J(n)^2/n=C_J+o_J(1)`$. The logarithmic weight in $`E`$ on that interval is $`(1+o(1))w_k`$ uniformly. Cauchy–Schwarz on each interval gives, for every $`\eta>0`$,

~~~math
 \sum_{3\le k\le K}a_k^2w_k
 \le (C_J+\eta)E(e^{K+1})+O_{J,\eta}(1).
 \tag{6}
~~~

If the upper limit in (1) is infinite, the assertion about it already follows. Otherwise $`E(e^{K+1})=O(\ln\ln K)`$. By (6) and Cauchy–Schwarz on the blocks $`[2^jK,2^{j+1}K)`$,
$`T_K\ll_J K^{-3}(\ln K)^{7/2}\sqrt{\ln\ln K}`$. Indeed the squared norm up to the upper endpoint $`2D`$ of a block costs $`O_J(\ln\ln(2D))`$, and the sum of $`1/w_k`$ on that block is $`O(D^{-6}(\ln(2D))^7)`$. The block bounds sum geometrically up to powers of logarithms.

Use $`\phi(k)=k^3/(\ln k)^4`$, increasing at large $`k`$. Summing $`(T_k-T_{k+1})\phi(k)`$ by parts, the final boundary term is $`o(1)`$ since $`\phi(K)T_{K+1}\ll_J\sqrt{\ln\ln K/\ln K}`$. The lower bound (5) and $`\phi(k)-\phi(k-1)\sim3k^2/(\ln k)^4`$ yield

~~~math
 \sum_{3\le k\le K}a_k\phi(k)\ge(3A_J-o(1))\ln\ln K .
~~~

Another Cauchy–Schwarz inequality uses $`\sum_{3\le k\le K}\phi(k)^2/w_k\sim\ln\ln K`$. By (6) the lower limit of $`E(e^{K+1})/\ln\ln K`$ is at least $`9A_J^2/(C_J+\eta)`$. Monotonicity extends this from integer $`K`$ to every real cutoff $`X`$. Letting $`\eta`$ vanish and $`J`$ increase proves (1) and its lower-limit assertion.

## What one finite reading proves for ordinary binary words

For every $`0<\epsilon<B`$ there is a constant $`C_\epsilon`$ such that for every $`X\ge16`$, every prime $`p`$ with $`n=\lceil\log_2p\rceil\le X`$, and every multiplier $`x`$ in its prime field of order at least $`n`$, the number $`Y_n(x)`$ of distinct subset sums of $`1,x,\ldots,x^{n-1}`$ satisfies

~~~math
 \frac{\ln Y_n(x)}{n}\ \ge
 \exp\!\left[-C_\epsilon\exp\!\left(\frac{E(X)}{B-\epsilon}\right)\right].
 \tag{7}
~~~

Only coefficients through $`X`$ enter this bound. First we prove
$`\ln\ln(e^e+1/r(X))\le O_\epsilon(1)+E(X)/(B-\epsilon)`$.
Take $`K=\lfloor\ln X\rfloor-1`$, keep $`J`$ fixed and large, and let $`T_k^X=\sum_{v=k}^K a_v`$. In expanding $`b_nS_J(n)`$ keep only outer odd divisors up to $`J`$, as well as the inner indices up to $`J`$. Apply (3) on the finite interval by subtracting its formulas at $`e^k/i`$ and $`e^{K+1}/i`$ for each outer divisor $`i`$. The terms in $`h`$ cancel. The bottom integral is at least $`(A_0/l-o_J(1))P_*(e^k)`$ because $`r(t)\ge(9/4-o(1))P_*(t)`$ unconditionally. The upper integral costs $`O_J(r(X))`$, since $`r(tX)\le\max(1,t^{-1})r(X)`$ for $`t>0`$. The errors are $`o_J(P_*(e^k))`$ uniformly for $`K\ge k\to\infty`$. Including the divisor weights gives

~~~math
 T_k^X\ge(A_0C_J-o_J(1))(\ln k/k)^3-O_J(r(X)).
~~~

Put $`S=\lfloor r(X)^{-1/3}\rfloor`$. For $`S`$ large the degree-height bound gives $`S\le K`$. Bounded $`S`$ costs only an additive constant in the claimed inequality for $`\ln\ln(e^e+1/r(X))`$. Sum by parts with test weights $`\phi(\min(v,S))`$, constant from $`S`$ through $`K`$. The endpoint $`K+1`$ has zero finite tail. The subtracted $`O_J(r(X))`$ costs at most $`O_J(r(X)\phi(S))=O_J(1)`$. Hence

~~~math
 \sum_{3\le v\le K}a_v\phi(\min(v,S))
 \ge(3A_0 C_J-o_J(1))\ln\ln S .
~~~

The squared dual norm is $`\sum_{v=3}^K\phi(\min(v,S))^2/w_v\sim\ln\ln S`$ uniformly for $`K\ge S\to\infty`$. Its portion beyond $`S`$ is $`O(1/\ln S)`$ by the integral bound for $`\sum_{v>S}1/w_v`$. Apply Cauchy–Schwarz and (6) with $`e^{K+1}\le X`$. Since $`\ln\ln S=\ln\ln(1/r(X))+O(1)`$ for $`S`$ large, choosing $`J`$ sufficiently large and $`\eta`$ sufficiently small gives the announced estimate for $`r(X)`$.

Finally put $`g=\ln Y_n(x)/n`$. The varying-scale inverse at every sufficiently large eligible prime with $`g`$ small supplies a nontorsion unit of degree $`d\ll ng`$ and log measure $`H\ll g`$. Testing it gives $`r(X)\le H+d\ln2/X\ll g`$ for $`n\le X`$. When $`g`$ is bounded below, testing a fixed polynomial in the envelope gives the same inequality. The finitely many remaining small primes have positive rates. Absorbing their constants proves (7). [All-prime inverse at the measured binary rate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)
