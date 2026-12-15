# A uniform degree cutoff for the generalized Boyd family

Let $m$ denote logarithmic Mahler measure, with each circle in its defining integral given probability measure. Put

~~~math
 B(X,Y)=X(X+1)Y^2+(X^2+X+1)Y+(X+1).
~~~

For positive coprime integers $a,b$ and signs $`s,t\in\{-1,1\}`$, set $A=a+b$. Then

~~~math
 \left|m\big(B(sT^a,tT^b)\big)-m(B)\right|
                  \le \frac{9.7}{A^{3/2}}+\frac{1}{A^3}.
~~~

In particular, **every primitive section with $a+b\ge80$ has Mahler measure greater than $49/40$**. Already $a+b\ge43$ gives measure greater than $6/5$. Its irreducible quotient by cyclotomic factors, whenever the quotient is irreducible, has the same measure. For the $49/40$ threshold it suffices to check sections of degree at most 158. For $6/5$ the largest degree to check is 84. Both cutoffs cover all slopes and all four signs.

These are the unshifted sections in the generalized Boyd search. The authors report that they give 991 of the 995 best-known entries they compare in even degrees 12 through 2000. The theorem concerns any section of the stated form, regardless of whether it was found in that search. [Chervonyi, Gukov and Luong, sections 4.2 and 6](https://arxiv.org/html/2610.30277v1#S4.SS2) · [Earlier asymptotics on a fixed first-coordinate stride](../2026-12-13/oscillation-at-the-seven-term-mahler-limit.md)

## The completed finite search

Let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ for a degree-$`d`$ irreducible reciprocal noncyclotomic quotient $P$ whose cofactor is a product of cyclotomic polynomials. Impose the original condition that no two distinct roots of $P$ have a root-of-unity quotient. Counting each distinct polynomial once, the degree generating function of the quotients in the entire five-parameter family with $R(P)\le(49/40)^2$ is

~~~math
                              2z^{10}+2z^{18}.
~~~

The smallest ratio is $1.479652613337731\ldots$. It is attained precisely by $S$ and $S(-X)$, where

~~~math
 S= X^{18}-X^{17}+X^{16}-X^{15}-X^{12}+X^{11}-X^{10}+X^9
       -X^8+X^7-X^6-X^3+X^2-X+1.
~~~

In particular $B(-X,-X^{10})=\Phi_{12}(X)S(X)$. The ratio is exactly

~~~math
 \frac{177026737615310940484504729769169044814119421796043357066828864602516865}
      {119640742711887146656047441868708241099343595414825080930777214564429589}.
~~~

The other two quotients are Lehmer's degree-ten polynomial $L=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ and $L(-X)$. Their Gram ratio is $29968795561458211947615/20148679502331732000352=1.4873826\ldots$. They give the **least nontrivial Mahler measure** of all the unshifted sections, $1.1762808182599175\ldots$. Both pairs have a unique root of greatest modulus, as certified by root enclosures. If two conjugates had a torsion quotient, sending one to this root by a field automorphism would produce a second root of the same modulus. [Reproducible census and exact determinant checks](verify_boyd_two_parameter_cutoff.py)

Here is how to discard most finite inputs without computing roots. By symmetry take $1\le a\le b$ and $a+b<80$, with $\gcd(a,b)=1$. This gives 3,868 signed parameter choices. For a monic polynomial $G$ of degree $D$ and an odd positive integer $n$, the resultant identity gives

~~~math
 \prod_{j=0}^{n-1}|G(e^{2\pi i j/n})|
     =\prod_{G(\alpha)=0}|1-\alpha^n|
     \le 2^D M(G)^n .
~~~

For the Boyd section the modulus on the grid is the absolute value of $1+2s\cos(2\pi a j/n)+2t\cos(2\pi b j/n)+2st\cos(2\pi(a+b)j/n)$. A certified lower bound on the product greater than $2^D(49/40)^n$ excludes the section. Round each doubled cosine down in units of $2^{-40}$ using Arb intervals and subtract three such units from the absolute value of the resulting sum. If any bound is nonpositive, retain this section on that grid. Otherwise round the positive lower bounds down in binary mantissa, use a table of lower bounds on $1024\log_2$ of each mantissa, and sum with the exact exponents. The test uses $49^{1024}<40^{1024}2^{300}$. All integers converted to floating point to extract the binary exponent and mantissa are below $2^{44}$ and therefore exactly representable.

| Grid size | Parameter choices still to check |
| ---: | ---: |
| 257 | 3,834 |
| 1,021 | 3,640 |
| 4,093 | 929 |
| 8,191 | 61 |
| 16,381 | 52 |

Exact factorization of the 52 remaining hosts gives eight cyclotomic products. Each of the other 44 has one simple noncyclotomic factor, giving 40 distinct polynomials. For each compute both Gram determinants as complementary minors of multiplication by $X^k$ modulo $P^2$. The verifier also computes the two claimed ratios independently as determinants of the Gram matrices of the power-basis remainders modulo $P$. For the measure minimum, certified root enclosures put $M(L)<1.18$ and give $M(P)>1.18$ on the other 38 factors after removing $L$ and $L(-X)$. Every discarded host has measure above $49/40$. Dividing the two strides by their gcd preserves the measure, so the value result for the unshifted host includes arbitrary positive strides. [Complementary-minor formula](../2026-12-14/what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)

Run the check from the repository root with NumPy and python-flint installed.

~~~sh
python3 notes/2026-12-15/verify_boyd_two_parameter_cutoff.py
~~~

## The complete series at the larger threshold

At $R(P)\le(123/100)^2$ the degree generating function for the same admissible quotients is

~~~math
                    2z^{10}+4z^{18}+2z^{22}+2z^{28}.
~~~

For $A\ge100$ the lower bound on $m(B)$ and the specialization error give $m(B(sT^a,tT^b))>0.2175-0.0097-10^{-6}>\log(123/100)$. This excludes the entire tail. For $A<100$ the sieve starts with 6,008 primitive signed inputs, with $a\le b$ by symmetry. Use the same certified logarithm table with $123^{1024}<100^{1024}2^{306}$. On grids of sizes 257, 1021, 4093, 8191, 16381, 32749 and 65521, the successive survivor counts are 5978, 5836, 3963, 142, 68, 65 and 64. Eight surviving hosts are cyclotomic. Each of the other 56 has a single simple noncyclotomic factor, giving 52 distinct candidates. For each candidate the verifier either certifies $M(P)>123/100$ by root enclosures or evaluates $R(P)$ exactly. Ten pass and all ten are reciprocal.

To check the distinct-root condition even when several complex roots tie for the largest modulus, put $D=d(d-1)$. If a quotient of two distinct roots has order $m$, then $\varphi(m)\le D$ since its conjugates are quotients of ordered pairs of distinct roots. Let $E$ be the product over primes $p\le D+1$ of the largest power $p^v$ with $\varphi(p^v)\le D$. Then $m$ divides $E$. In that case two roots of $P$ have the same $`E`$th power, so $1,X^E,\ldots,X^{(d-1)E}$ are linearly dependent modulo $P$ over the rationals, as one sees by evaluation at its $d$ distinct roots. For each of the ten polynomials the integer determinant of these power-basis remainders is nonzero modulo $1{,}000{,}000{,}007$. This excludes every torsion quotient in one modular calculation per polynomial. [Exact enumeration and modular determinants](verify_boyd_two_parameter_cutoff.py)

## Comparing a grid with a full circle

On the torus write $X=e^{ix}$ and $Y=e^{iy}$. The centered symbol is

~~~math
 f(X,Y)=\frac{B(X,Y)}{XY}
       =1+2\cos x+2\cos y+2\cos(x+y).
~~~

It satisfies $f(X,Y)=f(XY,Y^{-1})$. Thus the original section has the same logarithmic integral as a section with signed strides $A=a+b$ and $v=-b$ and new sign choices. More generally take any $A\ge2$, $v\in\mathbb Z$ with $\gcd(A,v)=1$. In the section $(X,Y)=(sT^A,tT^v)$, conditional on a fixed $X$, the $A$ values of $Y$ are exactly the roots of $Y^A=cX^v$, where $c=t^As^{-v}$. These roots carry equal weights.

For $-\pi<x<\pi$, put $u=2\cos(x/2)>0$ and $h=(1-u^2)/(2u)$. Then $f=u^2-1+2u\cos(y+x/2)$. There are two unit-modulus roots of the quadratic in $Y$ when $-\theta_0<x<\theta_0$, where $\theta_0=2\arccos((\sqrt2-1)/2)$. Their arguments are the smooth functions

~~~math
 y_\pm(x)=-x/2\ \pm\arccos h.
~~~

Indeed $h$ increases from $-3/4$ to 1 as $|x|$ increases from zero to $\theta_0$. On the two outer intervals $h>1$ and the root moduli are $`\exp(\pm\mathop{\mathrm{arcosh}}h)`$.

For a fiber root $\beta$, let $r=\min(|\beta|,|\beta|^{-1})$. By taking the product over $Y^A=cX^v$, the difference between the grid average of $\log|Y-\beta|$ and its full circle average $\log^+|\beta|$ is

~~~math
 \frac1A\log\left|1-r^A
                  e^{i(A\arg\beta-vx-\arg c)}\right|.
~~~

The logarithm of the leading coefficient $X(X+1)$ cancels in this difference. The finitely many exceptional values where a leading coefficient or discriminant vanishes do not affect the integral.

## Curvature and the integrated Fourier coefficients

Put $z=u^2$, $z_0=3-2\sqrt2$ and $D=-z^2+6z-1$. Then $z_0<z\le4$ on the unit-root graphs. Differentiating $\arccos h$ gives first derivative $-(1+u^2)\sin(x/2)/(u\sqrt D)$. Differentiating once more gives

~~~math
 |y_\pm''(x)|=\frac{z^3-5z^2+13z-1}{zD^{3/2}}>\frac14.
~~~

Indeed $D=8-(z-3)^2\le8$. Subtracting $6z$ from the numerator leaves $g=z^3-5z^2+7z-1$. Its critical points are 1 and $7/3$, and its minimum on $[z_0,4]$ occurs at $z_0$ or $7/3$. The endpoint value is $12z_0-2>0$ and $g(7/3)=22/27>0$. Thus $|y_\pm''|\ge6/8^{3/2}>1/4$, with constant sign on each branch.

If a real phase $\psi$ has $|\psi''|\ge\lambda>0$ on an interval, its exponential integral has absolute value at most $4\sqrt{2/\lambda}$. The part where $|\psi'|\le h_0$ has length at most $2h_0/\lambda$. On each of the remaining at most two intervals integrate by parts. The boundary terms and the integral of $|(1/\psi')'|$ sum to at most $2/h_0$ because $\psi'$ is monotone and has constant sign there. Taking $h_0=\sqrt{2\lambda}$ gives the bound. Truncation at either end gives the same estimate on an open interval.

Apply this bound at phase $j(Ay_\pm(x)-vx-\arg c)$, with $\lambda=jA/4$. Expanding the two grid logarithms on the central interval and then integrating gives an absolute contribution at most

~~~math
 \frac{8\sqrt2\,\zeta(3/2)}{\pi}\,A^{-3/2}<9.7 A^{-3/2}.
~~~

Here $\zeta(3/2)\le\sum_{j=1}^5j^{-3/2}+2/\sqrt5<8/3$ by integral comparison. To justify the expansion, first insert a factor $0<\rho<1$ in front of the phase exponential in each logarithm. The integrated series is absolutely summable uniformly in $\rho$ by the bound just proved. At $\rho\uparrow1$ use $|1-\rho e^{it}|^2\ge\rho |1-e^{it}|^2$. The boundary logarithm is integrable. In the open interval, the phase is strictly convex or strictly concave, takes bounded values and has zeros modulo $2\pi$ of order at most two. At $\pm\theta_0$ the two branches have convergent expansions in the square root of the distance to the endpoint, with nonzero square-root term. Thus a zero there gives an integrable logarithm as well.

On the two outer intervals the $`j`$th Fourier term has modulus at most $`e^{-jA\mathop{\mathrm{arcosh}}h}/j`$ before the grid factor $1/A$. Here

~~~math
 \frac{dh}{d|x|}=\tfrac12(1+u^{-2})\sin(|x|/2)>3,
 \qquad 0\lt u\le\sqrt2-1<5/12.
~~~

In fact the sine exceeds $9/10$ in this range. With $q=jA>1$, substituting $h=\cosh z$ gives $`\int_1^\infty e^{-q\mathop{\mathrm{arcosh}}h}\,dh=1/(q^2-1)`$. Summing over both intervals and both roots bounds their total by

~~~math
 \frac{2}{3\pi A}\sum_{j\ge1}\frac{1}{j((jA)^2-1)}\lt A^{-3}.
~~~

Indeed $(jA)^2-1\ge3(jA)^2/4$ and $\zeta(3)<3/2$. The same finite bound justifies termwise integration. Combining the two parts proves the claimed asymptotic uniformly in the signed stride $v$.

## A smaller degree cutoff at the limiting measure

Put $L=M(B)$ and let $C$ be the entire noncyclotomic part of a primitive signed section, with $d=\deg C>0$. For all $A\ge1250$,

~~~math
                     R(C)>L^2\exp\big(1/(500A)\big).
~~~

Thus the critical comparison $R(C)\le L^2$ requires at most degree **2498**. There are 949,612 signed inputs with $a\le b$ and $A<1250$. Their critical-threshold enumeration remains outstanding. The result also applies to the admissible irreducible quotient of every section whose cofactor is cyclotomic. [Earlier critical cutoff and circle-root count](the-critical-degree-cutoff-for-all-signed-boyd-slopes.md)

First sharpen the curvature bound for $z_0\le z\le4$ by factoring

~~~math
 z^3-5z^2+13z-1-(12-4\sqrt2)z
       =(z-z_0)(z-1-\sqrt2)^2 .
~~~

Since $D\le8$, this gives $|y_\pm''|\ge(3\sqrt2-2)/8>7/25$. We also need a sharper bound for a real phase with second derivative of one sign and magnitude at least $\lambda$. After a possible change of sign take the phase $\psi$ convex and split the interval at its minimum. On each resulting side orient the variable away from the minimum, denoting distance from it by $t$. Write $u=\psi(t)-\psi(0)$ and $w(u)=dt/du$. Then $w$ is nonnegative and decreasing, and $w(u)\le(2\lambda u)^{-1/2}$ because $(du/dt)^2\ge2\lambda u$. This also holds when the minimum is an endpoint with nonzero derivative. Extend $w$ by zero past its interval. Each of its superlevel sets is an initial interval of length $h$ on which the integral of $e^{iu}$ has magnitude at most $\min(h,2)$. Integrating in the level gives

~~~math
 \left|\int e^{iu}w(u)\,du\right|\le\int_0^2w(u)\,du\le2/\sqrt\lambda .
~~~

Adding the two sides gives $4/\sqrt\lambda$ for the phase integral. Apply this to the central Fourier integral above with $\lambda=7jA/25$. The two branches contribute a total absolute error at most $`4\zeta(3/2)/(\pi\sqrt{7/25})\,A^{-3/2}<6.33 A^{-3/2}`$. Here $\zeta(3/2)\le1+2^{-3/2}+2\sqrt{2/5}<21/8$ by convexity and midpoint integration from $5/2$ onward. The existing outer-interval argument adds less than $A^{-3}$.

At most 14 cyclotomic roots are removed in a primitive signed section. Hence the separated circle-root count in the critical estimate is at least $2\lfloor3A/4\rfloor-14\ge3A/2-16$. Substituting this into its Gram projection bound gives

~~~math
 A\log\frac{\sqrt{R(C)}}{L}
 \ \ge\ \frac{3/2-16/A}{8+288/A}-\frac{6.33}{\sqrt A}-\frac1{A^2}.
~~~

The right-hand side increases for $A\ge1250$ and exceeds $1/1000$ at $A=1250$. This proves the strict inequality and the degree cutoff, since $d\le2A$. [Circle-root separation and Gram projection bound](the-critical-degree-cutoff-for-all-signed-boyd-slopes.md#the-contribution-to-the-determinant) · [Certified constants and input count](verify_boyd_two_parameter_cutoff.py)

## An elementary lower bound on the limiting integral

The leading coefficient has $m(X(X+1))=0$. Jensen's formula in $Y$ therefore expresses $m(B)$ as the integral of the log of the exterior root modulus on the two outer intervals. For $0<w=\pi-|x|\le1/3$ one has $u=2\sin(w/2)\le w$, and the exterior modulus is

~~~math
 \frac{1-u^2+\sqrt{1-6u^2+u^4}}{2u}
       \ge \frac{1-5u^2/2}{u}.
~~~

The square root is at least $1-4u^2$ since $u^2\le1/9<2/15$, as follows by squaring. Using $\log(1-z)\ge-z/(1-z)$ for $0\le z<1$ gives a lower bound $-\log w-(45/13)w^2$ for the logarithm. On $1/3\le w\le3/8$ one has $h\ge55/48$ since $u\le w$. Thus the logarithm exceeds $1/2$. On $3/8\le w\le2/5$ it exceeds $3/10$ since $h\ge21/20$. Both comparisons follow from $\cosh t\le1/(1-t^2/2)$ for these two positive values of $t$. Consequently

~~~math
 m(B)\ge\frac{(1+\log3)/3-(45/13)/81+1/48+3/400}{\pi}>0.2175.
~~~

The last comparison follows from $\pi<22/7$ and $\log3>1+1/12+1/80$, using the first three terms of $`2\mathop{\mathrm{arctanh}}(1/2)`$. For $A\ge80$ the error is less than $0.014$ and $\log(49/40)<0.203$. For $A\ge43$ the error is less than $0.0345$ and $\log(6/5)<0.183$. These rational logarithmic bounds follow by keeping five and three terms, respectively, in the alternating series for $\log(1+t)$.

## Other parameters and the determinant test

For arbitrary positive $a,b$, dividing both strides by their gcd preserves the measure because the circle power map preserves Haar measure. If $g=\gcd(a,b)>1$ and the entire noncyclotomic part of the section is one irreducible $P$, every noncyclotomic root occurs along with all its $`g`$th-root-of-unity multiples. Thus that $P$ fails the condition excluding torsion quotients between distinct roots.

The shifted family in equation (19) of Chervonyi, Gukov and Luong uses $0\le k<a$ and

~~~math
 Q(T)=T^{a+k}(T^a+s)T^{2b}+t(T^{2a}+sT^a+1)T^b+s(T^a+s).
~~~

Writing $`Q^*(T)=T^{2a+2b+k}Q(1/T)`$ gives

~~~math
 Q(T)-Q^*(T)=tT^b(1-T^k)(1+sT^a+T^{2a}).
~~~

When $k>0$, every nonzero root of this difference is a root of unity. Any reciprocal irreducible factor of $Q$ divides $`Q^*`$ as well. Thus every reciprocal nontorsion factor in the five-parameter family occurs at $k=0$. [Definition and parameter range, equation (19)](https://arxiv.org/html/2610.30277v1#S4.SS2)

If the complementary factor is cyclotomic, the section has the same measure as the remaining irreducible polynomial $P$. Writing $d=\deg P$, its coefficient-shift Gram ratio $\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ is at least $M(P)^2$. Hence this ratio exceeds $(49/40)^2$ for $A\ge80$, and exceeds $36/25$ for $A\ge43$. For a section with several noncyclotomic irreducible factors the measure bound controls their product. A uniform gap over the complete admissible polynomial list remains open. [Gram bound and full reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## The remaining degree series

There is a smaller absolute margin for every individual noncyclotomic factor of an unshifted section, even if the section has other noncyclotomic factors. Each such factor has $R(P)\ge(19/7)^{1/1330}>1+1/1600$ and degree $d\ge\max(a,b)/35$. Thus membership in this larger class is decidable at each degree. Test the four signs and the positive exponents $a,b\le35d$ by polynomial remainder. [Individual factors, including nonprimitive exponents](individual-factors-of-signed-boyd-sections.md)

For the unrestricted determinant problem fix $s=1+1/2000$ and $q=1+1/1600$. The existing degree estimate gives $R(P)>1+1/1000$ for all admissible inputs of degree at most $10^{19}$. For the inputs of higher degree passing none of the Boyd divisibility tests, form the positive series

~~~math
 W(q)=\sum_{d>10^{19}}\ \sum_{\substack{P\text{ admissible},\ \deg P=d
                      \\ P\text{ divides no signed Boyd section}}}
                      (q/R(P))^{d^2}.
~~~

If $W(q)\le K$ for a known $K\ge1$, every exception to $R(P)>s$ has $d^2\le\log K/\log(q/s)$. Indeed the preceding bounds put every exception into this sum, where its single term is at least $(q/s)^{d^2}$. The estimate on $W(q)$ remains unproved. For the qualitative conjecture it suffices to obtain a bound at any fixed $q>1$ below the two established margins and then take any $s$ strictly between one and $q$. [Initial degree range](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md) · [Radius and known unconditional coefficient bounds](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)
