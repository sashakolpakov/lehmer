# Root powering in the Euler product and an eta factor that excludes a first drop

Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit $`\alpha`$, of degree $`d`$, and put $`H=\ln M(P)`$. For a reciprocal candidate of constant term one set $`F_P(q)=\prod_{n\ge1}P(q^n)`$, with $`q=e^{2\pi iz}`$ and $`\Im z>0`$.

**Theorem.** Write $`r=\deg\gcd(P\bmod3,(T^e-\sigma)^m)`$ for integers $`e,m\ge1`$ and $`\sigma=\pm1`$. If $`r\ge3d/10`$ and $`r\ge99em/100`$, then $`H>1/6`$ and $`M(P)>59/50`$. In particular a signed binomial power dividing the reduction and accounting for three tenths of the degree suffices. The other roots are unrestricted. This excludes the entire class from improving the degree-ten benchmark $`1.1762808\ldots`$. [Benchmark and first-drop criterion](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## The transformation before taking the minimum

Write $`P^{[\ell]}`$ for the monic polynomial with roots $`\alpha_i^\ell`$, counted with multiplicity. For every prime $`\ell`$ and $`\zeta_\ell=e^{2\pi i/\ell}`$,

~~~math
 F_{P^{[\ell]}}(q^\ell)\prod_{a=0}^{\ell-1} F_P(\zeta_\ell^a q^{1/\ell})
                      = F_P(q)^\ell F_{P^{[\ell]}}(q).
~~~

Indeed $`P(T)=\prod_i(1-\alpha_iT)`$ by reciprocity. Indices divisible by $`\ell`$ in the product of rotations give $`F_P(q)^\ell`$. At each other index $`n`$ the rotations give $`\prod_i(1-\alpha_i^\ell q^n)`$. Restoring the missing indices proves the identity even at zeros. The products converge locally uniformly. At $`\ell=2`$ the new polynomial is exactly the one used in the next dyadic score. [Jacobi product before specializing the root parameters](../2026-12-16/the-graeffe-score-and-two-annular-means-of-one-jacobi-product.md)

For the same candidate there is an obstruction to scalar modularity. Reciprocity and Kronecker's theorem give a root $`\beta`$ strictly inside the unit disk. Choose $`z_0`$ with $`e^{2\pi i z_0}=\beta`$. The product vanishes at $`z_0/n`$ for every $`n`$, through its factor of index $`n`$. In the coordinate at the cusp zero these points have imaginary height $`n\Im(-1/z_0)`$, tending to infinity. A nonzero modular form meromorphic at that cusp has a first nonzero Fourier term and is zero-free at all sufficiently large heights there. This rules out scalar modularity of $`F_P`$ on any finite-index subgroup, even after multiplication by a nowhere-zero holomorphic factor on the upper half-plane. For cyclotomic polynomials, factoring into powers of $`1-T^k`$ gives finite eta quotients after a leading power of $`q`$. [Kronecker's theorem](https://arxiv.org/abs/math/0701397) · [Eta product](https://dlmf.nist.gov/27.14)

## How much of an eta factor is present modulo three

Set $`R=T^e-\sigma`$, $`\bar P=P\bmod3`$, $`\eta=r/d`$ and $`\rho=r/(em)`$. For $`\rho=1`$ the normalized factor $`(1-\sigma T^e)^m`$ divides $`\bar P`$. Each copy contributes $`\prod_{n\ge1}(1-\sigma q^{en})`$ to the reduced Euler product. For the positive and negative signs these lift respectively to $`q^{-e/24}\eta_{\rm D}(ez)`$ and $`q^{-e/24}\eta_{\rm D}(2ez)/\eta_{\rm D}(ez)`$, where $`\eta_{\rm D}`$ is Dedekind's eta function. For partial overlap the gcd is taken in the defining polynomials. The first $`d`$ positive-degree coefficients of $`F_P\bmod3`$ determine $`\bar P`$ successively. At degree $`j`$ the factor $`\bar P(q)`$ contributes its $`j`$th coefficient, while the remaining factors use only earlier coefficients. [Dedekind eta function](https://dlmf.nist.gov/27.14)

For $`r>0`$ put $`A=\ln3`$, $`B=(\ln6)/(4\eta)-A/4>0`$, $`j=\lfloor B/A\rfloor`$ and $`b=B-jA`$. Then

~~~math
                    H\ \ge\ \frac{4\rho}{7}\,
                             \frac{A^2}{3^j(A+2b)}.                     \tag{1}
~~~

In particular fixed positive lower bounds on both fractions give a uniform positive gap at arbitrarily large strides and multiplicities. The proof extends the estimate for a repeated linear factor to arbitrary signed binomials, allowing incomplete coverage. Congruence divisors and cyclotomic auxiliary polynomials also enter earlier height bounds. [Earlier one-sign estimate](../2026-12-16/a-sparse-residue-polynomial-of-bounded-span-forces-ordinary-binary-growth.md#the-legendre-elliptic-period-in-its-modular-parameter) · [Silverman](https://www.numdam.org/item/JTNB_2012__24_3_751_0/) · [Samuels](https://www.impan.pl/shop/en/publication/transaction/download/product/83140)

## Proof of the lower bound

For an integer polynomial $`D`$ with $`D(\alpha)\ne0`$, multiplication by $`D`$ on $`\mathbb Z[T]/(P)`$ has determinant of absolute value $`|N(D(\alpha))|`$, where $`N`$ is the norm to $`\mathbb Q`$. Its nullity modulo three is $`\deg\gcd(\bar P,\bar D)`$, a lower bound on the three-adic valuation of the determinant by Smith normal form. For each integer $`h\ge1`$ we have

~~~math
                    \deg\gcd(\bar P,R^h)\ge r\min(1,h/m).
~~~

This follows for each irreducible factor from $`\min(v,hu)\ge\min(v,mu)\min(1,h/m)`$ for multiplicities $`u,v`$. Repeated roots of $`R`$ are allowed.

Let $`C`$ be the least power of three with nonnegative exponent such that $`C\ge m/2`$. Write $`t=C/m`$, so $`1/2\le t<3/2`$. Factor $`1-(\sigma\alpha^e)^C`$ into cyclotomic factors up to sign. Their reductions as polynomials in $`\alpha`$ are scalar multiples of $`R^h`$, with $`h=1`$ and $`h=2\cdot3^{k-1}`$ for $`1\le k\le\log_3 C`$. Each $`h\le m`$, and their sum is $`C`$. They contribute at least $`rt`$ in total to the valuation of the norm. Increasing the exponent to $`3^i C`$ adds $`i`$ factors with $`h\ge2C\ge m`$, each contributing at least $`r`$. Thus, for $`Y_i=(\sigma\alpha^e)^{3^i C}`$,

~~~math
                        v_3(N(1-Y_i))\ \ge\ r(t+i).
~~~


Use the single auxiliary polynomial $`Q(Y)=(1-Y)^3(1+Y)(1-Y^3)`$ of degree seven. Its maximum modulus on the unit circle is less than six. In fact with $`u=\sin^2(\theta/2)`$ its modulus there equals $`32u^2\sqrt{1-u}\,|3-4u|`$. At an interior nonzero maximum, differentiation gives $`28u^2-39u+12=0`$. The two roots $`(39\pm\sqrt{177})/56`$ are respectively in $`(0.457,0.460)`$ and $`(0.93,0.94)`$. On the first interval the expression is less than $`32(0.460)^2(0.74)(3-4\cdot0.457)<6`$. On the second it is less than $`32(0.94)^2(0.265)(4\cdot0.94-3)<6`$. The endpoints and $`u=3/4`$ give zero. These are rational inequalities.

The maximum principle applied to $`Q`$ and its reversed polynomial gives $`|Q(y)|\le6\max(1,|y|)^7`$. The norm of $`1+Y_i`$ is a nonzero integer, since $`\alpha`$ is nontorsion. The factors $`1-Y_i`$ and $`1-Y_i^3`$ give the following bounds on the same integer.

~~~math
             3^{r(4(t+i)+1)}
             \ \le\ |N(Q(Y_i))|\ \le\ 6^d\exp(7 e C3^i H).
~~~

Taking logarithms and using $`i=j,j+1`$ gives

~~~math
 H\ \ge\ \frac{4\rho}{7\cdot3^j}
       \max\left\{A-\frac b t,\ \frac{A+(A-b)/t}{3}\right\}.
~~~

The first term in braces is nondecreasing in $`t`$ and the second decreases. At their crossing $`t=(A+2b)/(2A)`$ they equal $`A^2/(A+2b)`$, proving (1). The bound is continuous and decreasing in $`B`$, including at multiples of $`A`$.

For $`\eta\ge3/10`$ we can therefore use $`B=(5/6)\ln6-A/4`$. Here $`j=1`$ and $`b=(5/12)\ln(4/3)`$. Substitution in (1) gives

~~~math
                 H\ \ge\ \rho\,\frac{8(\ln3)^2}{7(10\ln2+\ln3)} .
~~~

At $`\rho\ge99/100`$ this is greater than $`1/6`$, using $`1.098<\ln3<1.10`$ and $`\ln2<0.694`$. Finally $`e^{1/6}>1+1/6+1/72>59/50`$.

## A consequence for the possible residual orders

For a reciprocal polynomial, multiplicities of roots modulo three are invariant under inversion and cubing. These operations act transitively on primitive roots of any order $`2^a`$. For $`a\ge3`$, $`-3`$ generates the residues congruent to one modulo four since $`v_2((-3)^{2^k}-1)=k+2`$ for every $`k\ge0`$, by repeated squaring. Together with $`-1`$ this generates all odd residues. The smaller orders follow directly. Thus all primitive roots of one such order occur with a common multiplicity. Their polynomial is $`T^{2^{a-1}}+1`$ for $`a\ge1`$ and $`T-1`$ for $`a=0`$.

Consequently, if two such exact orders account for at least $`3d/5`$ roots between them, or three account for at least $`9d/10`$, one entire signed binomial power has degree at least $`3d/10`$ and the theorem applies. The orders can be arbitrarily far apart. More generally, if a proportion $`\delta>0`$ lies in at most $`K`$ such orders, (1) gives a positive bound depending only on $`\delta/K`$, by taking $`\rho=1`$ and $`\eta\ge\delta/K`$.

For the unrestricted problem, a candidate could spread its residual degree among other orders or among many small factors. The level-31 law for the benchmark does not impose either of the two proportions in the theorem on an arbitrary competitor. [Level-31 generating function of the minimum](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)
