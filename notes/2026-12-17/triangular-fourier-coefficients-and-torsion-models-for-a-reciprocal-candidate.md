# Triangular Fourier coefficients and torsion models for a reciprocal candidate

The parity selector of the unrestricted powered coefficient minimum has a level-31 benchmark. There is also a modular approximation before taking the minimum. For every reciprocal candidate its normalized Euler product agrees modulo any prescribed integer, at every Fourier coefficient, with a weight-zero modular function. The order of the roots of unity used for each reciprocal pair has an arithmetic consequence. Modulo two, a model using the grid of order $`2h`$ below forces a degree-$`d`$ candidate to satisfy

~~~math
                         M(P)\ge 5^{d/(8h)}.
~~~

In particular $`h\le d`$ excludes a first-drop candidate in every degree. [Level-31 selector and arithmetic first drop](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## A finite test for all the coefficients of one pair

Let $`\alpha`$ be a nontorsion algebraic unit, $`s=\alpha+\alpha^{-1}`$ and $`K=\mathbb Q(s)`$. For $`q=e^{2\pi iz}`$ define

~~~math
 B(X;q)=\prod_{n\ge1}\frac{1-Xq^n+q^{2n}}{(1+q^n)^2}
       \ \in\mathbb Z[X][[q]].
~~~

Fix integers $`m,h\ge2`$ and set $`N=2h`$. The models are linear combinations with algebraic scalar coefficients of the $`h-1`$ functions $`B(x_j;q)`$, where $`x_j=2\cos(\pi j/h)`$ for $`1\le j<h`$. Congruence modulo $`m`$ means that the coefficient differences belong to $`m\mathcal O_E`$ in a common number field $`E`$ containing the data. This requires divisibility at every prime above $`m`$ with its full multiplicity.

**Theorem.** The following conditions are equivalent.

1. A single model agrees with $`B(s;q)`$ modulo $`m`$ at the $`h`$ indices $`t_r=r(r+1)/2`$ for $`0\le r<h`$, including the constant coefficient.
2. A single model agrees with $`B(s;q)`$ modulo $`m`$ at every index.
3. The algebraic integer $`C_h(s)`$ belongs to $`m\mathcal O_K`$, where $`C_1(X)=1`$, $`C_2(X)=X`$ and $`C_{j+1}(X)=XC_j(X)-C_{j-1}(X)`$.

Each $`B(x_j;q)`$ is a modular unit, and each linear combination is a weight-zero modular function with possible poles only at cusps. A common group is $`\Gamma(2N^2)`$. In fact, up to a nonzero scalar the Euler product at $`x_j`$ is the ratio of Siegel functions with parameters $`(0,j/N)`$ and $`(0,1/2)`$. For $`L=2N^2`$ the exponents of the ratio sum to zero, and the square of each second coordinate multiplied by $`L^2`$ is divisible by $`2L`$. The first coordinates vanish. These are the quadratic and weight congruences in the Siegel product criterion. [Koo and Shin, product formula and Proposition 2.3](https://www.impan.pl/shop/en/publication/transaction/download/product/83037#page=4)

To prove the equivalence, write $`b_r(X)=[q^{t_r}]B(X;q)`$. A term containing $`X^r`$ must use $`r`$ distinct positive indices from the numerator. Their smallest possible sum is $`t_r`$, attained only by $`1,\ldots,r`$. The denominator has constant coefficient one and contains no $`X`$. Thus $`b_r`$ has degree $`r`$ and leading coefficient $`(-1)^r`$. The polynomials $`b_0,\ldots,b_{h-1}`$ are an integral basis of the polynomials of degree at most $`h-1`$.

The monic polynomial $`C_h(X)=U_{h-1}(X/2)`$ has precisely the roots $`x_1,\ldots,x_{h-1}`$. Express it in the integral basis above. The resulting linear combination of the sampled coefficients of every model vanishes. Agreement at these indices gives $`C_h(s)\in m\mathcal O_E\cap K=m\mathcal O_K`$.

Conversely take the monic remainder modulo $`C_h(X)`$ of every coefficient of $`B(X;q)`$. The resulting series $`R_h(X;q)`$ has coefficients in $`\mathbb Z[X]`$ of degree at most $`h-2`$. Lagrange interpolation gives

~~~math
 R_h(s;q)=\sum_{j=1}^{h-1}
       \frac{C_h(s)}{(s-x_j)C_h'(x_j)} B(x_j;q),
~~~

where the quotient denotes evaluation of the Lagrange polynomial. Each coefficient of $`B(s;q)-R_h(s;q)`$ belongs to $`C_h(s)\mathcal O_K`$. This gives one model for all indices, including at primes dividing the interpolation denominators. The integrality comes from monic remainders.

There is a theta-series expression for the obstruction. Put $`J(q)=\prod_{n\ge1}(1-q^n)(1+q^n)^2`$. Jacobi's triple product, with indices $`r`$ and $`-r-1`$ paired, gives

~~~math
 J(q) B(s;q)=\sum_{r\ge0}(-1)^r
          \left(\sum_{i=-r}^r\alpha^i\right)q^{t_r},\qquad
 C_h(s)=(-1)^{h-1}\sum_{r=0}^{h-1}[q^{t_r}]\,J(q)B(s;q).
~~~

For the second identity the alternating inner sums retain exactly the powers $`\alpha^{h-1},\alpha^{h-3},\ldots,\alpha^{1-h}`$, which sum to $`C_h(s)`$ by the recurrence. [Jacobi triple product, DLMF 17.8.1](https://dlmf.nist.gov/17.8.E1)

## A modular approximation at every precision and every power

Let $`P`$ be monic, irreducible and reciprocal of even degree $`d`$, with $`\alpha`$ a nontorsion root and constant term one. Fix any integer $`m\ge2`$. Write $`u`$ for the order of $`\alpha`$ in the finite group $`(\mathcal O_{\mathbb Q(\alpha)}/m)^\times`$ and take $`h=mu`$. For every positive integer $`k`$, with $`y=\alpha^k`$, the identity

~~~math
 C_h(y+y^{-1})=y^{1-h}\sum_{j=0}^{h-1}y^{2j}
~~~

shows that this value is divisible by $`m`$. The sum consists modulo $`m`$ of $`m`$ identical blocks of length $`u`$. The same holds for every conjugate, and divisibility descends to the trace field. The same torsion grid therefore works for every powered polynomial at this precision.

For $`P^{[k]}`$ formed with all powered roots and their multiplicities, the normalized Euler product

~~~math
 \mathcal E_{P,k}(q)=
 \prod_{n\ge1}\frac{P^{[k]}(q^n)}{(1+q^n)^d}
 =\prod_{\{\beta,\beta^{-1}\}}B(\beta^k+\beta^{-k};q)
~~~

uses the original inverse pairs of roots of $`P`$. In the last product replace $`B`$ by $`R_h`$. The result is a modular function on the common group and its coefficients are rational integers. Indeed each coefficient is an algebraic integer, and Galois permutes the pairs and preserves the integer remainder polynomials. Every coefficient agrees with the original one modulo $`m`$. The bound $`u\le m^d`$ follows by counting the residue ring. It allows the torsion order to grow much faster than the degree.

## When the approximation excludes a drop

Assume the finite coefficient test at $`k=1`$ holds modulo two. The identity

~~~math
 \alpha^{2h}-1=\alpha^h(\alpha-\alpha^{-1}) C_h(s)
~~~

gives $`\alpha^{2h}\equiv1\bmod 2\mathcal O_{\mathbb Q(\alpha)}`$. More generally, whenever $`\beta=\alpha^v\equiv1\bmod2`$, squaring successively gives $`\beta^2-1\in4\mathcal O_{\mathbb Q(\alpha)}`$ and $`\beta^4-1\in8\mathcal O_{\mathbb Q(\alpha)}`$. The degree-ten polynomial $`A(Z)=(Z^2-1)^3(Z^4-1)`$ therefore gives a nonzero $`A(\beta)\in2^9\mathcal O_{\mathbb Q(\alpha)}`$. On the unit circle its maximum absolute value is

~~~math
 32\max_\theta |\sin^4\theta\cos\theta|=\frac{512}{25\sqrt5}.
~~~

Indeed $`(1-t^2)^2t`$ on $`[0,1]`$ is maximal at $`t=1/\sqrt5`$. The maximum principle applied inside the disk and to the reversed polynomial outside gives $`|A(z)|\le[512/(25\sqrt5)]\max(1,|z|)^{10}`$. Taking the norm in the degree-$`d`$ field now gives

~~~math
 (2^9)^d\le\left|\mathop{\mathrm{Norm}}(A(\beta))\right|
       \le \left(\frac{512}{25\sqrt5}\right)^d M(P)^{10v},
 \qquad M(P)\ge5^{d/(4v)}.
~~~

Taking $`v=2h`$ proves the asserted estimate. In particular $`h\le d`$ gives $`M(P)\ge5^{1/8}>1.22`$. Any absolute upper bound on $`h/d`$ gives a uniform positive gap for that class. The same inequality with $`v`$ the actual order of $`\alpha`$ modulo $`2\mathcal O_{\mathbb Q(\alpha)}`$ can be stronger.

The published auxiliary polynomial $`F_3(Z)=(Z^2-1)^{16}(Z^2+1)^4(5Z^4+6Z^2+5)`$ increases the exclusion to $`h\le 5d/4`$. Its degree is 44. The authors give $`(\ln(2^{40})-\ln\|F_3\|_\infty)/44>0.416`$, where the supremum is on the unit circle. At $`\beta\equiv1\bmod 2`$ the first two factors contribute at least 32 and four powers of two, and the quartic contributes four more by its expansion at one. The quartic has no algebraic-integer root since $`5Y^2+6Y+5`$ is irreducible and primitive with leading coefficient five. Applying the same norm argument gives $`v\ln M(P)>0.416d`$, so $`h\le5d/4`$ gives $`\ln M(P)>0.1664>\ln(1.1763)`$. The contribution of the interpolation theorem is to deduce the needed global divisibility from a finite list of Fourier coefficients. [Dubickas and Mossinghoff, Section 2.1](https://www.impan.pl/shop/en/publication/transaction/download/product/83734#page=6) · [Earlier norm bound for a common residue period](../2026-12-16/the-graeffe-minimum-on-one-elliptic-curve.md#a-torsion-specialization-at-every-binary-precision)

A bound on this ratio would have to use information about the candidates. For example, in $`\mathbb F_{2^{2r}}^\times`$ take an element of order $`2^r+1`$. Its degree over $`\mathbb F_2`$ is $`2r`$ because the order of 2 modulo $`2^r+1`$ is $`2r`$. Indeed $`2^r\equiv-1`$, and no $`2^j`$ with $`0<j<r`$ equals $`1`$ or $`-1`$ modulo $`2^r+1`$. Inversion is Frobenius to the power $`r`$, so the minimal polynomial is reciprocal. Lift it to a monic reciprocal integer polynomial and vary its middle coefficient by an even integer. All such lifts are irreducible by reduction, and a sufficiently large middle coefficient ensures a nontorsion root since a polynomial with all roots of modulus one has coefficients bounded by $`2^{2r}`$. At any prime above two the reduced root has order $`2^r+1`$. The divisibility of $`\alpha^{2h}-1`$ forces $`2^r+1\mid h`$. Thus even reciprocal integer polynomials can require exponentially large torsion orders in the pair model.

For the actual first drop the outstanding question is whether the arithmetic of a winning polynomial supplies a sufficiently small torsion model or a different lower bound when its torsion orders are large. The weight-zero approximations proved here concern the individual reciprocal candidates. The level-31 parity selector uses the minimum across them. [Arithmetic of the minimum](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)
