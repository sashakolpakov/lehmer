# The level-one Hecke trace and a convergent correlation at the first drop

Let $`G_n`$ be the minimum of $`2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units, with $`P^{[n]}`$ raising roots to their $`n`$th powers with multiplicity. Let $`T_n`$ be this score for the degree-ten Lehmer polynomial. The first drop is the least $`D\in\{64,128,256,\ldots\}`$ with $`G_D<T_D`$, if it exists. Put $`w(2^v u)=64\cdot2^v u^4`$ for odd $`u`$, and $`\eta_m=(G_{w(m)}/1024)\bmod 2`$ in $`\{0,1\}`$.

Write $`\Delta(z)=\sum_{n\ge1}\tau(n)q^n`$ for the modular discriminant, and $`H(z)=\sum_m(\eta_m-\eta_{2m})\Delta(mz)=\sum_{n\ge1}a_nq^n`$. Define

~~~math
 R_s=\frac{\sum_{n\ge1}a_n\tau(n)n^{-s}}
           {\sum_{n\ge1}\tau(n)^2n^{-s}}\quad(s>12),
 \qquad R_{12}=\lim_{s\downarrow12}R_s .
~~~

**Theorem.** The boundary value exists, and both $`R_{12}`$ and $`R_{13}`$ are rational. The normalized modular trace of $`H`$ to level one is $`R_{12}\Delta`$. Without a drop both numbers vanish. After a first drop, put $`a=\log_2(D/128)`$. Then

~~~math
                   v_2(R_{12})=1-9a,\qquad v_2(R_{13})=2-10a.        \tag{1}
~~~

The series for $`R_{13}`$ converge absolutely. For either number its positive reduced denominator $`Q`$ satisfies $`\ln Q\asymp D^{1/4}`$ as the possible first width grows, with absolute constants. An independent bound $`Q\le B`$ would reduce the question to checking dyadic widths through $`O((1+\ln B)^4)`$. Already $`2^{17}R_{13}\in\mathbb Z_2`$ would exclude every drop since $`a\ge2`$. An independent bound of this kind remains open.

## Computing the correlations

The set $`I=\{m:\eta_m-\eta_{2m}=1\}`$ is finite and is empty without a drop. After a drop it contains $`A=D/128=2^a`$, its only pure power of two. Every other $`m=2^v u\in I`$ has odd $`u\ge3`$, $`2^v\le A/16`$ and $`2^v u^4<17A/3`$. [Score comparison and dyadic support](the-critical-period-at-the-original-dyadic-first-drop.md#isolating-the-first-dyadic-loss-in-the-period)

Since $`a_n=\sum_{m\in I,\,m\mid n}\tau(n/m)`$, one has $`R_s=\sum_{m\in I}b_m(s)`$ with $`b_1(s)=1`$ and $`m\mapsto b_m(s)`$ multiplicative. For a prime $`q`$, set $`t_j=\tau(q^j)`$, $`t_{-1}=0`$. Then

~~~math
 b_{q^e}(s)=q^{-es}\frac{t_e-q^{22-s}t_{e-2}}{1+q^{11-s}}\qquad(e\ge1). \tag{2}
~~~

Indeed each dilation contributes $`m^{-s}\sum_n\tau(mn)\tau(n)n^{-s}/\sum_n\tau(n)^2n^{-s}`$. Multiplicativity cancels the Euler factors away from $`m`$. The divisor bound $`|\tau(n)|\le d(n)n^{11/2}`$ gives absolute convergence for $`s>12`$. At $`q`$ put $`y=q^{-s}`$ and $`F_e=\sum_{j\ge0}t_jt_{j+e}y^j`$. The Hecke recurrence gives $`(1+q^{11}y)F_1=t_1F_0`$ and $`F_{e+1}=t_1F_e-q^{11}F_{e-1}`$ for $`e\ge1`$. Induction proves (2). Its finite products are continuous at 12. [Hecke operators and the discriminant](https://jmilne.org/math/CourseNotes/MFc.pdf#page=69)

To trace $`\Delta(mz)`$ to level one, average the weight-twelve slash action over the cosets of $`\Gamma_0(m)`$ in the full modular group. Starting at any multiple of $`m`$ gives the same average. In triangular representatives with $`ad=m`$, $`0\le b<d`$, the summands are $`d^{-12}\Delta((az+b)/d)`$. The cyclic representatives have $`\gcd(a,b,d)=1`$ and number $`\psi(m)=m\prod_{q\mid m}(1+1/q)`$. Without primitivity the sum is $`m^{-11}T_m\Delta=m^{-11}\tau(m)\Delta`$. A common factor $`h`$ in the matrix entries contributes $`h^{-12}`$ times the summand for the smaller matrix. Möbius inversion gives the normalized trace coefficient

~~~math
 \frac{1}{m^{11}\psi(m)}\sum_{h^2\mid m}\mu(h)h^{10}\tau(m/h^2)=b_m(12),
~~~

where the equality follows prime by prime from (2). [Triangular representatives for Hecke operators](https://jmilne.org/math/CourseNotes/MFc.pdf)

## Denominators at two and at odd primes

For $`s=12,13`$ and $`j=s-11`$, (2) becomes

~~~math
 b_{q^e}(s)=\frac{t_e-q^{11-j}t_{e-2}}{q^{se-j}(q^j+1)} .          \tag{3}
~~~

At two the recurrence $`t_e=-24t_{e-1}-2^{11}t_{e-2}`$ gives $`v_2(t_e)=3e`$. The correction in (3) has larger valuation for both $`j=1,2`$, giving $`v_2(b_{2^e}(s))=j-(s-3)e`$ for $`e\ge1`$. For odd $`u`$, (3) gives $`v_2(b_u(s))\ge-2\log_2 u`$. For $`j=1`$ use $`q+1\le q^2`$ for each odd prime divisor, and for $`j=2`$ use $`v_2(q^2+1)=1`$. A vanishing factor has infinite valuation.

If $`m=2^v u\in I`$ with $`u>1`$, write $`h=a-v\ge4`$. Since $`u^4<(17/3)2^h`$, one has $`2\log_2u<(h+3)/2`$. Even allowing the missing additive $`j`$ at $`v=0`$, the valuation at $`m`$ exceeds that at $`A`$ by at least $`(s-3)h-j-2\log_2u>0`$. The unique minimum gives (1).

Put $`U=(17D/384)^{1/4}`$. Every active odd part is less than $`U`$. If $`U/3<p<49U/100`$ is prime and $`p\ne31`$, the starting width $`64p^4<3D/17`$ attains the benchmark. A loss there would propagate to $`D/2`$. Thus exactly one active index is divisible by $`p`$, namely $`2^vp`$ with $`0\le v\le6`$. Indeed $`2^v<(U/p)^4<81`$ and there is no larger odd multiple of $`p`$ below $`U`$. [Odd indices forced by the first drop](the-odd-ramification-and-height-of-the-original-first-drop-cm-value.md#locating-one-summand-at-each-large-odd-prime)

Take primes in this interval with $`p\equiv11\pmod{12}`$ and $`p\equiv1\pmod{691}`$. For $`j=2`$ such a prime divides no $`q^2+1`$. For $`j=1`$ it cannot divide $`q+1`$ for any prime $`q<U<3p`$ when $`p>3`$. The only odd candidate is $`q=2p-1`$, a multiple of three. Thus every other summand is integral at $`p`$. For all sufficiently large $`p`$ the finitely many nonzero factors $`b_{2^v}(s)`$, $`0\le v\le6`$, are units there. Ramanujan's congruence gives $`\tau(p)\equiv1+p^{11}\equiv2\pmod{691}`$, and Deligne's bound gives $`0<|\tau(p)|\le2p^{11/2}<p^6`$. Formula (3) yields for both correlations

~~~math
                  v_p(R_s)=v_p(\tau(p))-11\le-6 .
~~~

The prime number theorem in this fixed reduced residue class gives a sum of $`\ln p`$ of order $`U`$ over the interval. This proves the lower denominator bound. For the upper bound put $`L=\mathrm{lcm}_{m\in I}m`$. One has $`\ln L\le\ln A+\sum_{q^k\le U}\ln q=O(U)`$, with the sum over prime powers. By (3) the denominator divides $`L^s\prod_{q\mid L}(q^j+1)`$, with the product over primes, and its logarithm is $`O(U)`$. [Ramanujan's congruence modulo 691](https://www.math.uchicago.edu/~emerton/pdffiles/padic.pdf#page=8) · [The discriminant eigenform and Deligne's bound](https://jmilne.org/math/CourseNotes/MFc.pdf#page=69)

The real sizes can be small at the same time. From (2) and $`|t_e|\le(e+1)q^{11e/2}`$ one gets $`|b_m(s)|\le d(m)m^{11/2-s}`$ for $`s=12,13`$. Every active $`m`$ satisfies $`w(m)>3D/34`$ because a loss at $`2w(m)`$ would propagate to $`D/2`$ if $`w(m)\le3D/34`$. As $`w(m)\le64m^4`$, summing from $`m\gg D^{1/4}`$ gives, for every $`\delta>0`$,

~~~math
             |R_{12}|\ll_\delta D^{-11/8+\delta},\qquad
             |R_{13}|\ll_\delta D^{-13/8+\delta}.
~~~

Thus smallness in the real absolute value is compatible with a late drop. The exact test (1) concerns the denominator at two.

## How often an odd prime detects the drop

For $`R_{13}`$ the same valuation holds on a larger interval even when several active indices are divisible by $`p`$. Put $`c_*=(18/289)^{1/4}`$. For each fixed $`0<\varepsilon<c_*`$ and all sufficiently large possible $`D`$, every prime $`p\equiv3\pmod4`$ with $`\varepsilon U<p<c_* U`$ and $`\tau(p)\ne0`$ satisfies

~~~math
                        v_p(R_{13})=v_p(\tau(p))-11 .                \tag{4}
~~~

Indeed $`p^2>U`$, and $`64p^4<3D/17`$ guarantees one active index $`2^v p`$ on its doubling chain. Factor the contribution from all $`p`$-multiples as $`b_p(13)C_p`$, with $`C_p=\sum_{m\in I,\,p\mid m}b_{m/p}(13)`$. Any other cofactor is $`2^j k`$ with $`k\ge3`$ odd. Comparing $`w(2^vp)>3D/34`$ with $`w(2^jkp)<17D/6`$ gives $`2^{v-j}>(9/289)k^4`$. Thus $`h=v-j\ge2`$ and $`\log_2 k<(h+6)/4`$. Each distinct odd prime of $`k`$ contributes at worst one to the exponent of two in the denominator of $`b_k(13)`$. If a competing term exists, its valuation consequently exceeds that of $`b_{2^v}(13)`$ by at least $`10h-2-\log_2k>0`$. The pure dyadic cofactor prevents cancellation, so $`C_p\ne0`$.

All cofactors lie in a finite set depending only on $`\varepsilon`$, since $`2^j k^4<(U/p)^4<\varepsilon^{-4}`$. Hence all possible $`C_p`$ belong to a finite set of nonzero rationals and are units at all sufficiently large $`p`$. Formula (3) makes every term with $`p\nmid m`$ integral at this inert prime. This proves (4).

As $`\gcd(11,690)=1`$, Ramanujan's congruence implies $`\tau(p)\ne0`$ for every $`p\ne691`$ outside the class $`-1\bmod691`$. Summing (4) over the eligible residue classes and then sending $`\varepsilon`$ to zero gives the explicit inequality

~~~math
           \ln\mathop{\mathrm{den}}(R_{13})
             \ge \left(3\frac{689}{690}c_*-o(1)\right)U .
~~~

## Poles of the continued correlation

Formula (2) continues $`R_s`$ meromorphically over the complex plane. Its only possible poles are simple and lie at the points

~~~math
        11+\frac{(2k+1)\pi i}{\ln q},\qquad k\in\mathbb Z,\quad q\mid L
~~~

for primes $`q`$. Different primes have disjoint lists by unique factorization.

**Analytic criterion.** A first drop forces poles at all but finitely many of the points $`s_k=11+(2k+1)\pi i/\ln2`$ for $`k\ge0`$. Proving holomorphy at infinitely many members of this one prescribed sequence would therefore exclude every drop.

To see this, use independent variables $`y_q=q^{-s}`$ in (2), so a local factor has numerator $`y_q^e(t_e-q^{22}y_qt_{e-2})`$ and denominator $`1+q^{11}y_q`$. Multiply the sum for $`R_s`$ by $`\prod_{q\mid L}(1+q^{11}y_q)`$ and specialize $`y_2=-2^{-11}`$. The resulting polynomial in the odd variables has a nonzero constant coefficient. Only $`m=A=2^a`$ contributes to it, giving

~~~math
       (-2^{-11})^a\big(\tau(2^a)+2^{11}\tau(2^{a-2})\big)
                     =(-2^{-11})^a(-24)\tau(2^{a-1})\ne0 .
~~~

At $`s=s_k`$, evaluation of this polynomial gives a finite sum $`\sum_n c_n\exp(-2\pi i k\ln n/\ln2)`$ indexed by odd integers $`n`$, after collecting monomials. Each nonzero polynomial coefficient acquires a nonzero constant factor. The term at $`n=1`$ survives. The quotient of two distinct characteristic roots cannot be a root of unity, since that would force a nonzero rational power of the ratio of two distinct odd integers to equal a power of two. Equivalently, unique factorization gives $`\log_2(n/n')\notin\mathbb Q`$ whenever $`n\ne n'`$ are odd. Thus this is a nonzero nondegenerate linear recurrence over the complex numbers. It has only finitely many zero terms by the Skolem–Mahler–Lech theorem. Every remaining $`s_k`$ is a simple pole. [Skolem–Mahler–Lech over fields of characteristic zero](https://ora.ox.ac.uk/objects/uuid%3A3c2f55d5-2aa5-402e-a86b-77ef926a4e45/files/rhm50tt284#page=5)

There is also a quantitative statement at a single real center. Let $`\rho`$ be the radius of the Taylor series of $`R_s`$ at $`s=11`$. Without a drop $`\rho=\infty`$. As a possible first drop tends to infinity,

~~~math
                \rho=\frac{\pi}{\ln U+O(1)}
                     =\frac{4\pi}{\ln D+O(1)} .
~~~

Indeed all prime divisors of $`L`$ are at most $`\max(2,U)`$, giving the lower bound for the radius. For large $`D`$ take a prime $`p`$ in the interval and progression used to prove the lower denominator bound. Only $`2^vp`$ contributes a possible pole at $`s=11+i\pi/\ln p`$. Its prime factor $`b_p(s)`$ has a pole since $`\tau(p)\ne0`$. If $`v>0`$ the remaining factor $`b_{2^v}(s)`$ is nonzero there. For $`v=1`$ its numerator involves only $`\tau(2)`$ and a nonvanishing exponential. For $`v\ge2`$, $`2^{22-s}`$ is nonreal whereas both dyadic coefficients in (2) are nonzero real integers. All other factors are regular there. Thus $`\rho\le\pi/\ln p`$ with $`p>U/3`$, proving the formula.

These statements distinguish two sufficient analytic estimates. A specified lower bound for $`\rho`$ gives a finite cutoff. Holomorphy at infinitely many dyadic points excludes a drop without a cutoff. Holomorphy there needs an input about the score coefficients: the single cusp form $`\Delta(2z)`$ already gives $`R_s=2^{-s}\tau(2)/(1+2^{11-s})`$, which has poles at every dyadic point.

The Taylor coefficients give a sign test as well. If they were eventually nonnegative, or eventually nonpositive, Pringsheim's theorem applied after removing a polynomial and choosing the sign would force a singularity at the real point $`11+\rho`$ whenever $`\rho<\infty`$. Formula (2) is regular at every real point. A drop gives $`\rho<\infty`$ by the dyadic pole theorem, including at small $`D`$. Thus every drop forces infinitely many strictly positive and infinitely many strictly negative Taylor coefficients. Establishing an eventual sign directly from the scores would exclude every drop.

## An Abel mean that gives the residue without crossing the poles

For real $`\sigma>11`$ take the continued $`R_s`$ when necessary and put

~~~math
 B(\sigma)=\lim_{r\uparrow1}(1-r)\sum_{k\ge0}r^k
 R_{\sigma+(2k+1)\pi i/\ln 2},\qquad
 C=(\ln2)\lim_{\sigma\downarrow11}(\sigma-11)B(\sigma).
~~~

These ordered limits exist. Without a drop $`C=0`$. After a first drop they give the nonzero dyadic rational

~~~math
          C=(-2^{-11})^a(-24)\tau(2^{a-1}),\qquad v_2(C)=-8a.       \tag{5}
~~~

In particular the reduced denominator of $`C`$ is exactly $`(D/128)^8`$. Proving $`B(\sigma)=o((\sigma-11)^{-1})`$ from the scores would exclude every drop.

Indeed for each fixed $`\sigma>11`$ the denominator $`1+q^{11}y_q`$ of every odd Euler factor has a uniformly absolutely convergent geometric expansion on $`|y_q|=q^{-\sigma}`$. The dyadic factor is constant in $`k`$. A mixed term has no constant monomial in the odd variables. Its monomials have odd indices $`n>1`$, and their dependence on $`k`$ is proportional to $`z_n^k`$ with $`z_n=\exp(-2\pi i\ln n/\ln2)\ne1`$. Their Abel means vanish since $`(1-r)/(1-rz_n)\to0`$. Absolute convergence permits this averaging term by term. The sole surviving index is $`2^a`$, so (2) gives

~~~math
           B(\sigma)=
              \frac{(-2^{-\sigma})^a
                      (\tau(2^a)+2^{22-\sigma}\tau(2^{a-2}))}
                   {1-2^{11-\sigma}} .
~~~

Taking the one-sided residue and using the Hecke recurrence proves (5). Its two-adic valuation follows from $`v_2(\tau(2^{a-1}))=3(a-1)`$. In the ordinary absolute value this also gives $`|C|\ge3(128/D)^8`$ because $`24/2^3=3`$. Thus an independent real upper bound $`|C|\le b`$ with $`b>0`$ certifies the subset-sum bound below through $`n\le2048(3/b)^{1/8}`$. Indeed a drop forces $`D\ge128(3/b)^{1/8}`$ and the benchmark at $`D/2`$ certifies $`n\le16D`$. With no drop every dyadic benchmark is available.

## A finite growth consequence of one denominator prime

Let $`\ell\equiv3\pmod4`$ be prime and suppose $`\ell^k`$ divides the reduced denominator of $`R_{13}`$ for $`k\ge1`$. No factor $`q^2+1`$ is divisible by $`\ell`$. By (3) some active $`m`$ has $`\ell^b\mid m`$ with $`b=\lceil(k+2)/13\rceil`$. Its width satisfies $`64\ell^{4b}\le w(m)<17D/6`$. Since the benchmark holds at $`D/2`$, the score-to-support estimate implies, for every prime $`p`$ and every $`x\in\mathbb F_p^\times`$ of order at least $`n=\lceil\log_2 p\rceil`$,

~~~math
 n\le(6144/17)\ell^{4b}\quad\Longrightarrow\quad
 \left|\left\{\sum_{i=0}^{n-1}\epsilon_i x^i:
                         \epsilon_i\in\{0,1\}\right\}\right|>e^{n/55}.
~~~

This implication uses a prime divisor of a rational denominator and applies to every eligible multiplier in the stated range. [Growth through thirty-two times a certified score width](ordinary-subset-growth-far-beyond-one-certified-score-width.md)
