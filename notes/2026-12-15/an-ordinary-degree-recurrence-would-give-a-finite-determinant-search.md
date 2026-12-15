# An ordinary degree recurrence would give a finite determinant search

There is a single sequence of nonnegative **integers** for which any proved ordinary linear recurrence with polynomial coefficients would give an effective last degree to check. The recurrence may have singularities, including at the point where the degree series is evaluated. The input to the stopping rule is a recurrence valid at all degrees beyond a specified index. Finding such a recurrence for this sequence remains open.

## The integer count

At even degree $`d\ge8`$ use the monic irreducible reciprocal noncyclotomic integer polynomials $`P`$ of degree $`d`$ with coefficient magnitudes at most $`2^{d+1}`$ and no root-of-unity quotient between distinct roots. Let $`\Delta_k`$ be the Gram determinant of the coefficient vectors of $`P,XP,\ldots,X^{k-1}P`$ and put $`R(P)=\Delta_{d^2}/\Delta_{d^2-1}`$. Each $`R(P)>1`$ and $`R(P)\ge M(P)^2`$, where $`M(P)`$ is the Mahler measure. The unrestricted target is a common factor strictly above one in every sufficiently large degree. [List, Gram bounds and equivalence](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Count the pairs $`(P,j)`$ with $`j`$ a positive integer and

~~~math
             j\,\Delta_{d^2}^{d}\le (2\Delta_{d^2-1})^{d}.
~~~

Write $`A_d`$ for this count and use zero at all other degrees. Equivalently,

~~~math
 A_d=\sum_{\deg P=d}\left\lfloor(2/R(P))^d\right\rfloor,\qquad
 a_d=2^{-d}A_d,\qquad U(z)=\sum_{d\ge0}a_dz^d .
~~~

Every summand is computed by integer arithmetic. The power $`d`$ keeps the count on an ordinary exponential scale. For any $`P`$ with $`R(P)\le2`$ its contribution to $`a_d`$ lies between $`R(P)^{-d}/2`$ and $`R(P)^{-d}`$, by the elementary bounds for the floor on $`[1,\infty)`$.

The first three nonzero coefficients of the integer series are

~~~math
             A_8=8,\qquad A_{10}=112,\qquad A_{12}=134 .
~~~

For a positive weight one needs $`M(P)\le\sqrt2`$. Pairing each conjugate with its inverse bounds the absolute value of its $`j`$th Newton sum by $`d-2+2^{j/2}+2^{-j/2}`$. Indeed $`\cosh x+\cosh y\le1+\cosh(x+y)`$ for $`x,y\ge0`$, and the sum of the outer log radii over all pairs is $`\log M(P)`$. Enumerating the first $`d/2`$ integer traces with Newton's identities and reciprocity recovers all candidates. Further trace bounds discard impossible candidates. In degrees 8, 10 and 12 the exact irreducibility, torsion and Gram tests leave 6, 24 and 26 polynomials with positive weight respectively. The verifier checks the determinant weights by both the coefficient Gram matrix and its complementary minors. [Reproduce the degree counts](verify_integer_determinant_degree_coefficients.py)

## The unconditional tail and its limitation

Let $`h_d=2/(\log(3d))^3`$. Voutier's bound gives $`\log M(P)>h_d`$ for every input. For all sufficiently large $`d`$, Dubickas and Konyagin's inequality (5) bounds the number of degree-$`d`$ integer polynomials with positive leading coefficient, nonzero constant coefficient and $`\log M\le t`$ by $`\exp(4\sqrt d+3dt/2)`$, uniformly for $`t\ge0`$. It includes the admissible polynomials. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Dubickas and Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

Write $`H(P)=\log M(P)`$. Majorize each positive term by $`e^{-2dH(P)}`$ and express this exponential as the integral of $`2d e^{-2dt}`$ from $`H(P)`$ to infinity. Summing first over the polynomials gives

~~~math
 a_d\le 2de^{4\sqrt d}\int_{h_d}^{\infty} e^{-dt/2}\,dt
     =4\exp\!\left(4\sqrt d-\frac{d}{(\log(3d))^3}\right).             \tag{1}
~~~

Thus for each $`0<\beta<1`$ there is a constant $`C_\beta`$ with $`a_d\le C_\beta e^{-d^\beta}`$ in every degree. This proves convergence at $`z=1`$ after any finite number of differentiations. It permits radius of convergence exactly one. For instance, the integer sequence $`\lfloor 2^d e^{-2d/(\log(3d))^3}\rfloor`$ satisfies (1) after normalization and its normalized series has radius exactly one by the root test.

In fact the radius of $`U`$ exceeds one precisely when the target holds. If the gap fails, there are degrees tending to infinity with $`R(P)\to1`$. The single-term lower bound above and (1) give radius one. Conversely if eventually $`R(P)\ge e^g`$ with $`g>0`$, then $`R(P)^{-d}\le e^{-gd/8}e^{-7dH(P)/4}`$. Integrating the latter exponential against the same counting estimate bounds $`a_d`$ by $`7e^{4\sqrt d-gd/8}`$ in large degrees. Hence the radius is at least $`e^{g/8}`$.

## What an ordinary recurrence would certify

Suppose a nonzero recurrence $`\sum_{j=0}^r p_j(d)A_{d+j}=0`$ with rational polynomial coefficients has been proved for $`d\ge d_0`$. Multiplication by $`2^{-d}`$ gives one for $`a_d`$. Multiplication by powers of $`z`$ and summation gives a polynomial-coefficient differential equation for $`U`$, with the finite starting terms on the right. Differentiating more times than the degree of that polynomial gives a homogeneous equation. All these operations use the supplied recurrence and finite data.

Set

~~~math
 b_k=\frac{U^{(k)}(1)}{k!}=\sum_{d\ge k}\binom{d}{k}a_d .
~~~

For every $`\eta>0`$ one has $`b_k=o((k!)^\eta)`$. To see this choose $`\beta<1`$ so close to one that $`1/\beta-1<\eta`$. In the defining sum use $`\binom{d}{k}\le d^k/k!`$, retain the summable factor $`e^{-d^\beta/2}`$ and maximize $`x^k e^{-x^\beta/2}`$ over $`x\ge0`$. Its maximum for $`k>0`$ is $`(2k/(e\beta))^{k/\beta}`$. Stirling's bounds give the claim.

Expand the differential equation formally at $`z=1`$ using the $`b_k`$. Each coefficient identity is valid by differentiating inside the unit interval and taking the limit at one using (1). Equating coefficients yields an explicit recurrence

~~~math
                  \sum_{j=0}^m q_j(n)b_{n+j}=0
~~~

for all sufficiently large $`n`$, with polynomial coefficients, not all zero. Equivalently each term $`(z-1)^l U^{(i)}`$ contributes a shifted $`b`$ multiplied by a falling factorial. Terms with the same shift but distinct $`i`$ have different factorial degrees, so a nonzero operator gives a nonzero recurrence.

Let $`J`$ be the largest index of maximal degree among the nonzero $`q_j`$. Beyond an effectively determined $`n_1`$, the ratios $`|q_j(n)/q_J(n)|`$ are at most some $`C\ge1`$ for $`j<J`$ and at most $`C/n`$ for $`j>J`$. This follows by comparing degrees and leading coefficients. In the order-zero case the $`b_n`$ vanish eventually, and positivity of the binomial sum implies the same for $`a_n`$. Assume $`m\ge1`$. Choose an integer $`K>4mC+1`$. For $`0<\eta\le1/(2m)`$ use the weights $`W_n=K^n(n!)^\eta`$. For $`n\ge n_1`$ the sum of the off-diagonal ratios relative to the $`J`$ term, including the weights, is bounded by

~~~math
 \sum_{j\ne J}\left|\frac{q_j(n)}{q_J(n)}\right|
       \frac{W_{n+j}}{W_{n+J}}
 \le \frac{mC}{K}+\frac{mCK^m\sqrt{n+m}}{n}.
~~~

Choose $`N\ge n_1`$ for which this is strictly less than one for all $`n\ge N`$. The choice works simultaneously at every indicated $`\eta`$. For fixed $`\eta`$ the sequence $`b_n/W_n`$ tends to zero. If its positive maximum were attained at an index $`n+J\ge N+J`$, taking absolute values in the recurrence would give a strict contradiction. Hence, with $`L`$ any upper bound at least one for the finitely many $`b_k/K^k`$ with $`k<N+J`$, one has $`b_k\le LK^k(k!)^\eta`$ for all $`k`$. Taking $`\eta\downarrow0`$ yields $`b_k\le LK^k`$. This argument covers a singular leading coefficient in the differential equation at one.

Positivity allows the two binomial sums to be interchanged even before convergence is known. With $`q=1+1/(2K)`$ this gives

~~~math
                U(q)=\sum_{k\ge0}b_k(q-1)^k\le 2L.
~~~

Choose the rational $`s=1+1/(4K)`$, so $`1<s<q<2`$. A single $`R(P)\le s`$ in degree $`d`$ gives $`U(q)\ge(q/s)^d/2`$. Thus **every such polynomial occurs before the first integer $`D`$ satisfying**

~~~math
                              (q/s)^D>4L .                              \tag{2}
~~~

The constants in the recurrence comparison are effective. Upper bounds for its finite list of $`b_k`$ can be obtained by truncating their defining sums with (1), using an effective onset for the cited counting bound. There is also a way to compute a bound for $`U(q)`$ directly from the recurrence, described below. After (2), taking the minimum of $`s`$ and the finitely many exact ratios at degrees below $`D`$ gives a positive uniform margin.

### Computing a bound without the onset in the counting theorem

The proof gives convergence of $`U`$ on $`|z|<1+1/K`$ before a numerical value for $`L`$ is needed. At the origin, apply the same recurrence comparison directly to $`a_n`$ and its known recurrence. These coefficients satisfy $`a_n=o((n!)^\eta)`$ for every $`\eta>0`$ by (1). The comparison therefore gives $`a_n\le L_0 K_0^n`$ with $`L_0,K_0`$ obtained from the polynomial coefficients and finitely many **exact** $`a_n`$. This supplies convergent series with explicit tail bounds for $`U`$ and its derivatives at a small positive ordinary point.

From there take a polygonal path inside $`|z|<1+1/K`$ avoiding the finitely many zeros of the leading differential coefficient. If necessary replace $`q`$ by a rational ordinary point in $`(s,1+1/(2K))`$. Such a path can be found with rational vertices and a positive rational lower bound on the distance to the zeros. Along it the vector of derivatives through one below the order satisfies a first-order linear system with rational-function entries. An upper bound $`B`$ for its matrix norm on each segment and a length upper bound $`l`$ multiply the initial norm bound by at most $`e^{Bl}`$ there. Polynomial root isolation and rational enclosures suffice for all of these bounds. The resulting upper bound $`V\ge U(q)`$ replaces $`2L`$ in the calculation, so the stopping test is $`(q/s)^D>2V`$.

The input still missing for (2) is an all-degree recurrence for $`A_d`$, or independent control of $`U(q)`$ at some $`q>1`$. The rational generating function for the shift index of any one polynomial has coefficients $`\Delta_k(P)`$; it supplies neither input for this degree count. [Fixed-polynomial recurrence](../2026-12-14/what-is-finite-in-the-determinant-gap.md#an-exact-generating-function-at-fixed-degree)
