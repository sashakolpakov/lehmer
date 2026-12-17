# The first nonzero signed partition count at multiples of powers of three

Fix $`0<\theta\le\ln 2`$. For every positive integer $`m`$, minimize $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials $`P`$ of nontorsion algebraic units, obtaining $`G_m`$. The transform $`P^{[m]}`$ raises its roots to the $`m`$th power with multiplicity. Let $`S=\{m\ge1:3\nmid m,\ G_m\ge e^{\theta m}\}`$. Form the integral signed partition series and write its coefficients modulo three as follows.

~~~math
 F(q)=\prod_{m\in S}\prod_{j\ge0}(1-q^{m3^j}),
 \qquad a_n=[q^n]F(q)\pmod3,\qquad
 J_e=\min\{k\ge1:a_{3^e k}\ne0\}.
~~~

Each coefficient counts partitions into distinct parts $`m3^j`$, signed by the parity of the number of parts. Only finitely many scores enter any one coefficient.

**Theorem.** Each $`J_e`$ is finite. If all nontorsion units have logarithmic Mahler measure at least $`\theta`$, then

~~~math
                 J_e=(3^{e+1}-1)/2\qquad(e\ge0).                 \tag{1}
~~~

If any such unit has logarithmic measure below the threshold, let $`M`$ be the first positive nonmultiple of three omitted from $`S`$. Then

~~~math
                 \sqrt M\ll\sup_{e\ge0}J_e
                     \le\sum_{m\in S}m\lt2M^2.                    \tag{2}
~~~

Thus to prove a positive gap it suffices, at one fixed $`\theta>0`$, to show that on infinitely many integers $`e\ge1`$ all of $`a_{3^e},a_{2\cdot3^e},\ldots,a_{e\,3^e}`$ vanish. In the full branch this holds for every such $`e`$. In the finite branch every sufficiently large $`e`$ has a nonzero entry in that list. The same conclusion holds with $`e`$ replaced as a list length by any prescribed unboundedly increasing integer function $`u(e)=o(3^e)`$. The needed vanishing for the unrestricted scores remains open.

## The full selector and the first missing part

With $`H(P)=\ln M(P)`$ and $`d=\deg P`$, the one-norm inequalities give

~~~math
       2^d e^{mH(P)}\le 2^d\|P^{[m]}\|_1\le 4^d e^{mH(P)}.
~~~

If all measures meet the threshold, every positive index prime to three is selected. If some fixed source has $`H(P)<\theta`$, its upper bound eventually falls below $`e^{\theta m}`$, so $`S`$ is finite. It contains one since $`G_1=12`$. At the first omitted $`M`$, any winner satisfies $`d\ln2+MH(P)<M\theta`$. For $`m\ge2M`$ we then have $`2d\ln2+mH(P)<m\theta`$. Hence every survivor lies below $`2M`$. [Ordinary score bounds and level-three threshold](../2026-12-16/the-first-drop-euler-and-lambert-series-in-every-characteristic.md#a-cubic-differential-equation-for-an-ordinary-positive-threshold)

With full selection there is one factor $`1-q^k`$ for each positive integer $`k`$, and Euler's pentagonal theorem gives

~~~math
                   F(q)=\sum_{s\in\mathbb Z}(-1)^s q^{s(3s-1)/2}.
~~~

The exponents are distinct. The exponent is divisible by $`3^e`$ exactly when $`3^e\mid s`$. Among those nonzero $`s`$, the least positive exponent occurs at $`s=3^e`$, with coefficient $`(-1)^{3^e}=-1`$. This proves (1). Up to the factor $`q^{1/24}`$ this is the Dedekind eta series. [Euler's pentagonal theorem](https://dlmf.nist.gov/27.14.E4) · [Signed partitions for the score selector](../2026-12-16/signed-partition-cancellation-at-odd-primes-for-the-first-drop.md)

## One coefficient section in characteristic three

In the finite branch put $`U(q)=\prod_{m\in S}(1-q^m)\in\mathbb F_3[q]`$, and $`D=\deg U=\sum_{m\in S}m`$. Reduction and Frobenius give

~~~math
           F(q)=U(q)F(q^3)=U(q)F(q)^3,\qquad F(q)^2=1/U(q).     \tag{3}
~~~

The polynomial $`U`$ has a simple zero at each primitive root of order $`\max S`$. This order is prime to three, and only the last factor vanishes there. Thus $`U`$ is not a square, even over the algebraic closure.

For a series $`B(q)=\sum_n b_nq^n`$ use the Cartier section $`\Lambda B=\sum_n b_{3n}q^n`$. Coefficient extraction gives $`\Lambda(B(q)C(q^3))=(\Lambda B)C(q)`$. Consequently

~~~math
 \Lambda^e F=P_e(q)F(q),\qquad P_0=1,\qquad P_{e+1}=\Lambda(P_eU).
~~~

Every $`P_e`$ has constant term one and degree at most $`\lfloor D/2\rfloor`$, by induction from $`\deg P_{e+1}\le\lfloor(\deg P_e+D)/3\rfloor`$. Since $`P_eF+1`$ has nonzero constant term in characteristic three, (3) gives the exact location

~~~math
 J_e=\mathop{\mathrm{ord}}_{q=0}(P_eF-1)
     =\mathop{\mathrm{ord}}_{q=0}(P_e^2-U)\le D .                \tag{4}
~~~

The last difference is a nonzero polynomial of degree at most $`D`$ since $`U`$ is not a square. This proves the upper bound in (2). The iteration for the polynomials is linear on the finite space of degree at most $`\lfloor D/2\rfloor`$ over the field of three elements. The polynomials, and hence the first locations, are eventually periodic in $e$.

The selected partition coefficients first differ from Euler's at $`q^M`$, since removing the factor $`1-q^M`$ changes that coefficient by one and all earlier parts agree. Thus (1) still holds at every $`e`$ with $`3^e(3^{e+1}-1)/2<M`$. Taking the largest such $`e`$ gives $`3^e\gg\sqrt M`$ and proves the lower bound in (2). The argument uses just the sections at zero residue for this completed series. The earlier criterion for the uncompleted Euler product allowed arbitrary successive residue classes and arbitrary section length. [Earlier Cartier-orbit criterion](../2026-12-16/the-first-drop-euler-and-lambert-series-in-every-characteristic.md)

## The genus of the finite branch

Equation (3) defines a quadratic function field over $`\mathbb F_3(q)`$. Let $`U_0`$ be the product of the distinct monic irreducible factors of $`U`$ with odd multiplicity. Up to a constant square class the smooth projective curve has the equation $`y^2=U_0(q)`$, and its genus is $`g=\lfloor(\deg U_0-1)/2\rfloor`$. Indeed over the algebraic closure each simple finite root is one branch point, with one additional branch point at infinity precisely when the degree is odd. The quadratic Riemann–Hurwitz formula gives the displayed genus. [Odd-characteristic double covers](https://www.math.auckland.ac.nz/~sgal018/crypto-book/ch10.pdf#page=6)

As $`M`$ increases along finite selectors, $`g\asymp M^2`$. For the lower bound, take every $`m`$ prime to three in $`2M/3<m<M`$. The part $`m`$ survives, and its only other possible surviving multiple is $`2m`$. If $`2m`$ is absent, all primitive $`m`$th roots give simple zeros of $`U`$. If $`2m`$ is present, all primitive $`2m`$th roots give simple zeros. The selected orders are distinct as $`m`$ varies and supply at least $`\varphi(m)`$ roots each. Their total is $`\gg M^2`$. Indeed Möbius inversion on $`\varphi(n)`$ and summation over $`3\nmid n`$ give

~~~math
 \sum_{\substack{n\le z\\3\nmid n}}\varphi(n)
  =\frac{z^2}3\prod_{p\ne3}\left(1-\frac1{p^2}\right)+O(z\ln(2z)).
~~~

Subtract the values at $`M`$ and $`2M/3`$, allowing the two endpoints. The upper bound follows from $`\deg U_0\le D<2M^2`$. Thus a bound on the genus independent of the first omission would give a finite cutoff on that omission. No such bound is supplied by the quadratic degree of (3).
