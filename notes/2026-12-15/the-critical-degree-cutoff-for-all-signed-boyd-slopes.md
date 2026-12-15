# The critical degree cutoff for all signed Boyd slopes

Let $B(X,Y)=(1+X)(1+XY^2)+(1+X+X^2)Y$ and let $L=M(B)=1.255433866\ldots$ be its two-variable Mahler measure. For coprime positive integers $a,b$ and signs $s,t$, put $A=a+b$. Remove every cyclotomic factor, with multiplicity, from $B(sT^a,tT^b)$ and call the resulting monic polynomial $C$. For $d=\deg C>0$ write $R(C)=\Delta_{d^2}(C)/\Delta_{d^2-1}(C)$, where $\Delta_k$ is the Gram determinant of the coefficient vectors of the first $k$ consecutive shifts of $C$.

**For every slope and every choice of signs,**

~~~math
             A\ge3000\quad\Longrightarrow\quad
             R(C)>L^2\exp\!\left(\frac1{100A}\right).
~~~

The generating function that counts distinct such $C$ with $R(C)\le L^2$ by degree is therefore a polynomial of degree at most **5998**. Its support is contained in the outputs from exactly 5,470,776 signed inputs with $a\le b$ and $A<3000$. The result applies directly to an individual irreducible polynomial when its cofactor in the section is cyclotomic. Reducible $C$ is allowed, in which case the estimate is for its own ratio. The lower threshold $(49/40)^2$ already has a completed enumeration for the admissible irreducible quotients. The coefficients at the critical threshold have yet to be enumerated. [Earlier enumeration and the uniform asymptotic](a-uniform-degree-cutoff-for-the-generalized-boyd-family.md) · [Critical threshold with first exponent one](../2026-12-14/when-reducibility-decides-the-critical-gram-test-for-seven-term-words.md) · [Boyd and Mossinghoff](https://doi.org/10.1080/10586458.2005.10128936)

## How many circle roots survive

On setting $X=s e^{ia\theta}$ and $Y=t e^{ib\theta}$, the centered section $B(X,Y)/(XY)$ is the real function

~~~math
                 F(\theta)=1+2\mathop{\rm Re}(X+Y+XY).
~~~

At the $A$ nodes $XY=-1$ its value is $-1$. At the alternating $A$ nodes $XY=1$ its value is $3+4\mathop{\rm Re}X$, and the values of $X$ form a rotated full grid of order $A$, since $\gcd(a,A)=1$. At least $\lfloor3A/4\rfloor$ of these nodes have $|\arg X|\le3\pi/4$ with the principal argument. Their values of $F$ exceed $1/6$, since $3-2\sqrt2>1/6$. Select one zero between each such node and each of its two neighboring negative nodes. The selected intervals have disjoint interiors. The derivative satisfies $|F'|\le2(a+b+A)=4A$, so each selected zero lies at least $1/(24A)$ radians from either endpoint of its interval. Thus the $2\lfloor3A/4\rfloor$ selected roots are distinct and separated on the circle by at least $1/(12A)$ radians.

A root of unity in the section gives a pair of roots of unity on $B=0$. There are exactly 48 such pairs in the whole curve. In fact at most 14 belong to one primitive signed section, and each is a simple zero there. Here is a finite calculation proving these statements. For any unit-circle zero of $B$, write $u=|1+X|$. The terms involving $Y$ and $XY$ in $F$ give $|u^2-1|\le2u$, hence $u\ge\sqrt2-1$. By symmetry the same holds for $Y$. An element of order $m\ge31$ has a conjugate whose angle lies within $4\pi/m$ of $\pi$. Primitive residue exponents realizing this are $(m-1)/2$ for odd $m$, $m/2-1$ for $4\mid m$, and $m/2-2$ otherwise. This conjugate has $u\le4\pi/m<\sqrt2-1$. Galois conjugation preserves the torsion pair and the curve equation, so both coordinate orders are at most 30.

For $m,n\le30$, exact cyclotomic resultants give the following counts. All of the surviving orders divide 420.

| Ordered pair of coordinate orders | (3,12) | (5,30) | (7,7) | (12,3) | (12,12) | (30,5) | (30,30) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Number of points | 4 | 8 | 12 | 4 | 4 | 8 | 8 |

The parametrization $T\mapsto(sT^a,tT^b)$ is injective by coprimality. For a primitive $`420`$th root $\zeta$, write the signed target as $(X/s,Y/t)=(\zeta^i,\zeta^j)$. It lies on the parametrization exactly when $bi-aj=0\bmod420$, by Bézout's identity. Testing $a,b$ modulo 420 with $\gcd(a,b,420)=1$ gives only $0,4,6,8,10,14$ possible point counts. At each of the 48 points the logarithmic derivatives in $X$ and $Y$ of the centered polynomial are linearly independent over the rationals, verified in the cyclotomic field. Thus the derivative along any positive integer slope is nonzero there. In particular $2A-14\le d\le2A$. For the estimate below even the bound of 48 removed roots suffices. A subset of the circle roots of $C$ remains separated by $1/(12A)$ and its size $r$ satisfies

~~~math
                         r\ge 2\lfloor3A/4\rfloor-48
                             \ge \tfrac32 A-50 .
~~~

The verifier derives the possible orders before restricting to the field of $`420`$th roots. It also verifies the threshold constants and the number of finite inputs. [Exact certificate](verify_boyd_circle_root_cutoff.py)

## The contribution to the determinant

Set $N=d^2+d-1$. Reflect each exterior root $z$ of $C$ to $1/\bar z$ and denote the monic resulting polynomial by $C_0$. Then $|C|=M(C)|C_0|$ on the unit circle. By projection of the last shift and Parseval, $R(C)/M(C)^2$ is the minimum squared coefficient norm of a monic degree-$`N`$ multiple of $C_0$. Its leading coefficient is one. Evaluating the lower $N$ coefficients at the selected $r$ circle roots must give a vector of norm $\sqrt r$, to cancel the leading monomial. Let $D$ be the matrix of these evaluations.

We have $`\|DD^*\|\le N+140A`$. To see this, majorize the indicator of the integer interval $[0,N-1]$ by the convolution of the indicator of $[-36A,N-1+36A]$ with the uniform probability on the integers in $[-36A,36A]$. The weighted Gram matrix dominates $`DD^*`$ by positivity. Its diagonal is $N+72A$. At an angular difference whose circular distance is $\theta\in(0,\pi]$, the product of the two interval sums has magnitude at most $\pi^2/((72A+1)\theta^2)$ after normalization. On either semicircle about a chosen root the $`j`$th other root has distance at least $j/(12A)$. Thus the off-diagonal row sum is bounded by

~~~math
             \frac{2(12\pi A)^2}{72A+1}\sum_{j\ge1}\frac1{j^2}
                         <67A .
~~~

Here $\pi^2<10$ and $\sum j^{-2}=\pi^2/6$. The absolute row-sum bound gives the claimed operator norm. Consequently

~~~math
 \log\frac{\sqrt{R(C)}}{M(C)}
 \ge \tfrac12\log\left(1+\frac{r}{N+140A}\right)
 \ge \frac{r}{2(N+140A+r)}
 \ge \frac1A\,\frac{3/2-50/A}{8+288/A},
~~~

using $d,r\le2A$. [Variational formula and reflection](../2026-12-14/the-critical-determinant-degree-cutoff-for-pisot-shifts.md#the-contribution-of-one-root-on-the-circle)

Removing cyclotomic factors preserves the measure. The uniform specialization estimate bounds $|\log M(C)-\log L|$ by $9.7A^{-3/2}+A^{-3}$. For $A\ge3000$ the determinant gain is greater than $0.183/A$ and this error is less than $0.178/A$. Subtraction and exponentiation give the theorem. The same proof gives $\liminf A\log(\sqrt{R(C)}/L)\ge3/16$ as $A$ tends to infinity through all primitive signed slopes. [Uniform integration of the Fourier coefficients](a-uniform-degree-cutoff-for-the-generalized-boyd-family.md#curvature-and-the-integrated-fourier-coefficients)

For any fixed rational threshold below $L^2$, the remaining comparisons are between rational numbers. One can even use a rational upper approximation $u_A$ with $L^2<u_A<L^2(1+1/(200A))$ at each input. Compute successively finer certified enclosures of $L^2$ and increase the upper endpoint by a sufficiently small positive rational after the interval is narrow enough. Such enclosures follow by ordinary quadrature of the continuous integral in the linked formula, with its value at zero filled in by continuity and interval arithmetic on progressively finer subintervals. Equivalently, in that integral write the integrand as $(\arcsin v/v)/D(t)$ with $v=t/D(t)$, using the convergent Taylor series for $\arcsin v/v$ at zero. The same cutoff then applies to $R(C)\le u_A$ and all comparisons in this slightly larger census terminate by rational arithmetic. At $L^2$ itself the proof gives finite support without requiring an arithmetic decision about equality between $L^2$ and one of the finitely many rational ratios. [Integral for the limiting value](../2026-12-14/when-reducibility-decides-the-critical-gram-test-for-seven-term-words.md#a-rational-check-of-the-thresholds)

For the full conjecture, the polynomials outside this family still require a uniform margin. The limiting measure here is strictly greater than one. For every admissible polynomial of degree $d$ and bounded measure the general Gram estimate gives

~~~math
 0\le\log\sqrt{R(P)}-\log M(P)
 \le\frac{(d-1)\log M(P)+(d/2)\log(d^2+d)}{d^2}.
~~~

Thus along any hypothetical sequence with $d\to\infty$ and $M(P)\to1$, even the full determinant correction tends to zero. An unrestricted tail proof has to exclude such sequences. [Finite-index error estimate](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## What would finish the unrestricted finite reduction

For the original admissible polynomials let $E_s(z)=\sum_{d\ge1}e_d z^d$, where $e_d=1$ if at least one polynomial of degree $d$ satisfies $R(P)\le s$, and $e_d=0$ otherwise. For each fixed rational $s>1$ these coefficients have finite exact tests. An explicit bound $E_s(r)\le K$ at a single real $r>1$ would give the last possible degree $\lfloor\log K/\log r\rfloor$ (taking $K\ge1$). Indeed one exception already contributes $r^d$. Every remaining determinant could then be compared in exact arithmetic. Such a bound for any one $s>1$, on the full list, would suffice. The 5998 cutoff proves the corresponding bound for the Boyd quotients described here at rational thresholds below the critical value. Outside this family no such full-list estimate has been established. [Full list and equivalence to the uniform gap](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Weighted series after the established exclusions](a-uniform-degree-cutoff-for-the-generalized-boyd-family.md#the-remaining-degree-series)
