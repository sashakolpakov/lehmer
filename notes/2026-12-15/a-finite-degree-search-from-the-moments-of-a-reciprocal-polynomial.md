# A finite degree search from the moments of a reciprocal polynomial

Fix a bound $`K\ge3`$ on the number of nonzero coefficients. For every $`N\ge1`$, a finite calculation gives an interval containing the infimum of the positive log Mahler measures of **all** monic reciprocal integer polynomials of even degree with at most $`K`$ terms. Its width is at most

~~~math
 E_K(N)=24K(K-1)(N+1)^{-1/(K-1)}.
~~~

The input degrees are unbounded. Every univariate moment used in the calculation can be evaluated on a polynomial of degree at most $`2s(2N)^{s-1}`$, where $`s=\lfloor K/2\rfloor`$. A test for cyclotomic products on a torus specifies which moment values enter the minimum. The gap at fixed term count is classical. The calculation here approximates the **size** of that gap from both sides at a prescribed accuracy. For the determinant problem, any lower bound for this larger polynomial class applies to its irreducible members since $`R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)\ge\exp(2m(P))`$. [Dobrowolski and Smyth on bounded term count](https://arxiv.org/abs/1606.04376) · [Gram determinant reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## A uniform remainder from the moment generating function

For a polynomial $`P`$ with $`k\ge2`$ nonzero coefficients, let $`L`$ be the sum of their absolute values and put $`X=|P(e^{it})|^2/L^2`$. Write $`\mathbb E`$ for normalized integration over the circle. The first $`N`$ moments are the coefficients through order $`N`$ of $`\mathbb E(1-zX)^{-1}`$. For integer coefficients these are rational constant terms.

Set $`\beta=1/(2(k-1))`$. The one-variable sublevel estimate of Brunault, Guilloux, Mehrabdollahei and Pengo, Theorem 4.6 with its parameter tending to zero, gives

~~~math
 \Pr(X\le u)\le 6k(L/\|P\|_\infty)^{1/(k-1)}u^\beta
             \le 12k u^\beta .
~~~

Here $`\|P\|_\infty`$ denotes the largest coefficient magnitude. The last bound uses $`k\le2^{k-1}`$. [Theorem 4.6](https://arxiv.org/pdf/2203.12259#page=9)

Let $`B=N+1`$ and let $`T_B`$ be the Chebyshev polynomial of the first kind. Define

~~~math
 K_N(u)=\frac{1-T_B(1-2u)}{2B^2u},\qquad
 L_N(x)=-\int_x^1\frac{1-K_N(u)}{u}\,du,\qquad
 J_N(P)=\log L+\tfrac12\mathbb E L_N(X).
~~~

The sine formula gives $`K_N(0)=1`$ and $`0\le K_N(u)\le\min(1,1/(B^2u))`$ on $`0<u\le1`$. Thus $`L_N`$ is a rational-coefficient polynomial of degree at most $`N`$ and $`L_N(x)-\log x=\int_x^1 K_N(u)\,du/u`$ for $`x>0`$. Integration in the opposite order and splitting at $`B^{-2}`$ give the one-sided error

~~~math
 0\le J_N(P)-m(P)
 \le 6k\int_0^1 K_N(u)u^{\beta-1}\,du
 \le \frac{6k}{\beta(1-\beta)}(N+1)^{-1/(k-1)}
 \le E_K(N)\qquad(k\le K).                                      \tag{1}
~~~

This estimate is independent of the degree and the coefficient heights. It also holds on a higher-dimensional torus with the same number of terms. Indeed, specialize along integral directions that eventually avoid every fixed nonzero relation. Each fixed moment eventually agrees exactly with its torus moment, and the log Mahler measures converge by the Boyd–Lawton theorem. [Boyd–Lawton specialization and its hypotheses](https://arxiv.org/abs/2203.12259)

## How to compute the interval

Write the centered polynomial as $`c_0+\sum_{i=1}^l c_i(T^{v_i}+T^{-v_i})`$, where $`0<v_1<\cdots<v_l`$, $`c_l=1`$, and the central term may be absent. The original degree is $`2v_l`$. It suffices to enumerate coefficient lists of height at most $`3\cdot2^{K-2}`$. Indeed the polynomial $`T^2-3T+1`$ has measure strictly between one and three, and the coefficient height of any $`k`$-term polynomial is at most $`2^{k-2}\exp(m(P))`$. [Dobrowolski and Smyth, Corollary 2](https://arxiv.org/pdf/1606.04376#page=2)

For each list, partition the ordered positive vectors $`v`$ by the signs of $`h\cdot v`$ for all $`h\in\mathbb Z^l`$ with $`\|h\|_1\le2N`$. Enumerate the finitely many feasible sign patterns by rational linear inequalities. All vectors of a given pattern give exactly the same first $`N`$ moments, because every term in a constant-term expansion tests one of those equalities.

Each pattern has an integral representative $`w`$ with $`w_l\le l(2N)^{l-1}`$. Orient the nonzero inequalities as $`h\cdot w\ge1`$ and retain the zero equalities. The strict feasible system can be scaled to meet these inequalities. Its polyhedron is pointed since the coordinate forms are among the tests. It has a vertex, for example by minimizing the sum of its positive coordinates and taking a vertex of the compact minimizing face. Use $`l`$ independent tight rows there. Scaling by the absolute determinant gives integral coordinates. In each Cramer numerator the replaced column has entries zero or one. Expansion in that column and Hadamard's inequality bound its magnitude by $`l(2N)^{l-1}`$. Scaling preserves order and the prescribed signs.

To decide whether a pattern contains a polynomial of positive log measure, let $`H`$ be the saturation in $`\mathbb Z^l`$ of the subgroup generated by its zero forms. Form the Laurent polynomial $`F`$ on the free lattice $`\mathbb Z^l/H`$ with exponents the images of $`0,\pm e_i`$ and the listed coefficients, omitting the central term when absent. The strict order of the frequencies prevents identification of its displayed monomials. Factor $`F`$ to test whether it is a Laurent monomial, up to sign, times a product of cyclotomic polynomials evaluated at monomials. For instance, an irreducible factor of this kind has exponents on an affine line, and along its primitive direction it reduces to the ordinary univariate cyclotomic test. The multivariate Kronecker theorem says that this product condition is equivalent to $`m(F)=0`$. [Multivariate Kronecker theorem](https://dms.umontreal.ca/~mlalin/multizeta-Mahlermeasureapplications.pdf#page=7)

If $`m(F)=0`$, every specialization in the pattern is a product of cyclotomic factors, a monomial and integer constants. Its leading coefficient is one, so its log measure is zero. If $`m(F)>0`$, there are integral vectors **in the same pattern** whose measures tend to $`m(F)`$. Indeed the pattern is relatively open in $`H^\perp`$. For each $`j`$ choose a rational direction there avoiding the finitely many hyperplanes with normals outside $`H`$ of norm at most $`j`$, and scale to an integral vector. The resulting specializations satisfy Boyd–Lawton on the quotient lattice. In particular the pattern contains a positive-measure polynomial. The bounded representative need only reproduce the moments. Irreducibility can change under specialization.

Let $`A_{K,N}`$ be the least $`J_N`$ among the patterns with $`m(F)>0`$, using their bounded representatives. The class contains the quadratic example above. If $`h_K`$ is the infimum in the first paragraph, (1) and the characterization of these patterns give

~~~math
                  A_{K,N}-E_K(N)\le h_K\le A_{K,N}.                  \tag{2}
~~~

Each entry of the minimum is the logarithm of a positive integer plus a rational number, so certified rational enclosures can be computed to arbitrary additional precision. For any fixed $`K`$, the known positive gap for bounded term count ensures that increasing $`N`$ eventually certifies a strictly positive lower endpoint. The relation test prevents an all-cyclotomic pattern from setting the computed minimum.

## An explicit cutoff for every reciprocal polynomial with four terms

Such a monic polynomial of even degree has the form $`P=1+aT^{u-v}+aT^{u+v}+T^{2u}`$, with $`u>v>0`$ and $`a`$ a nonzero integer. For $`a=\pm1`$ it factors as $`(1+aT^{u-v})(1+aT^{u+v})`$. Suppose $`|a|\ge2`$ and $`\gcd(u,v)=1`$. This coprimality holds for every admissible polynomial in the determinant problem since a common divisor would give a power substitution and a torsion quotient of roots.

On the independent two-torus the centered polynomial has log measure $`\log|a|`$. Multiplication by a monomial writes it as $`1+a(U+V)+UV`$ with $`U,V`$ independent Haar coordinates, via the full-rank monomial change with exponents $`(1,-1)`$ and $`(1,1)`$. At each $`|V|=1`$ the two coefficients $`1+aV`$ and $`a+V`$ have equal modulus. Two applications of Jensen's formula give $`\int\log|a+V|=\log|a|`$.

The shortest nonzero relation on $`(u,v)`$ has norm $`u+v`$. If $`d=2u\ge4N`$, all moments through $`N`$ therefore agree with the two-torus moments. The two log measures lie below the same approximation in (1), hence differ by at most $`\tfrac{864}{5}(N+1)^{-1/3}`$, using $`k=4`$. At $`N=512^3`$ this is less than $`27/80<\tfrac12\log2`$ (use $`\log2>2(1/3+1/81)`$). Consequently

~~~math
           d\ge 536870912,\quad |a|\ge2,\quad \gcd(u,v)=1
           \quad\Longrightarrow\quad m(P)>\tfrac12\log2 .
~~~

This is a literal degree cutoff for the threshold two. The remaining degrees can all be settled together for admissible polynomials, including those below the analytic cutoff. In fact, suppose a monic irreducible noncyclotomic $`P`$ with constant term one has a prime $`p`$ dividing every interior coefficient. For a root $`\alpha`$ one has $`\alpha^d+1\in p\mathbb Z[\alpha]`$. If $`p\ge3`$, its nonzero norm has absolute value at least $`p^d`$, whereas the root product gives $`|\mathop{\mathrm{Norm}}(\alpha^d+1)|\le2^d\exp(dm(P))`$. Hence $`\exp(m(P))\ge3/2`$.

If $`p=2`$, put $`y=\alpha^{2d}`$. Then $`1-y\in4\mathbb Z[\alpha]`$ and $`1+y\in2\mathbb Z[\alpha]`$. The auxiliary polynomial $`G(Y)=(1-Y)^4(1+Y)`$ gives $`G(y)\in2^9\mathbb Z[\alpha]`$ with nonzero norm. On the unit circle its maximum modulus is $`2^9/5^{5/2}`$, obtained by maximizing $`32\sin^4 t\,|\cos t|`$ at $`\cos^2 t=1/5`$. The maximum principle on the disk and the reversed polynomial outside it give $`|G(z)|\le(2^9/5^{5/2})\max(1,|z|)^5`$. Taking the product over the conjugates of $`y`$, counted over the $`d`$ embeddings of $`\mathbb Q(\alpha)`$, gives

~~~math
 2^{9d}\le (2^9/5^{5/2})^d\exp(10d\,m(P)),
 \qquad \exp(m(P))\ge5^{1/4}.
~~~

This uses the auxiliary polynomial of Borwein, Dobrowolski and Mossinghoff. Here the coefficient congruence supplies the norm divisibility directly. For every four-term member with $`|a|\ge2`$ we can choose $`p\mid a`$. Thus **every admissible four-term member has $`R(P)\ge\sqrt5>2`$**, and the exceptional list at threshold two is empty. The same interior-coefficient test applies to arbitrarily many terms. [Auxiliary polynomial, Corollary 3.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n2-p02.pdf#page=9)

### Completing the finite search for reducible four-term polynomials

The same threshold can be settled for the whole four-term family. Dividing both frequencies by their gcd preserves measure by the substitution $`T\mapsto T^g`$. For coprime $`u,v`$ and $`|a|\ge2`$, the total degree of the cyclotomic factors, counted with multiplicity, is at most ten.

To see this, let $`\zeta`$ be a root of unity of the polynomial. Its equation on the circle gives $`|2\cos(\arg\zeta^v)|\le1`$ and the same inequality for all conjugates. If $`q`$ is the order of $`\zeta^v`$, the primitive angles exclude $`q=1,2`$, all $`q\ge7`$ (use the first angle), and $`q=5`$ (use the second). If $`q=3`$ or $`6`$, then $`|a|=2`$ and $`\zeta^u=\pm1`$. These roots are simple since in the angular derivative the sine of the $`u`$ angle vanishes and the sine of the $`v`$ angle is nonzero. If $`q=4`$, then $`\zeta^u`$ also has order four. Its multiplicity is at most three, since the first four logarithmic derivatives of any four distinct monomials give an invertible Vandermonde matrix at a nonzero point, including derivative order zero. Coprimality gives $`\mathop{\mathrm{ord}}\zeta=\mathop{\mathrm{lcm}}(\mathop{\mathrm{ord}}\zeta^u,\mathop{\mathrm{ord}}\zeta^v)`$. Thus only $`\Phi_3,\Phi_6`$ and $`\Phi_4`$ occur, with multiplicities at most one, one and three respectively.

For a noncyclotomic irreducible factor of degree $`f`$, the same congruences at its root involve the **host** degree $`d`$. In the norm argument the divisor contributes $`f`$ conjugates, while the exponent of its Mahler measure is still $`d`$ or $`10d`$. The resulting bound for its log measure is at least $`(f/d)(\log5)/4`$. Summing over the noncyclotomic factors with multiplicity gives

~~~math
              m(P)\ge\left(1-\frac{10}{d}\right)\frac{\log5}{4}.
~~~

For $`d\ge74`$ this exceeds $`(\log2)/2`$, since $`5^{64}>4^{74}`$. Also $`|a|\ge6`$ gives $`\exp(m(P))\ge |a|/4>\sqrt2`$ by the coefficient-height bound. This leaves exactly 3,160 polynomials with reduced degree at most 72, coprime $`u,v`$ and $`2\le|a|\le5`$.

An exact Graeffe calculation gives just two entries of measure at most $`\sqrt2`$. They are $`(u,v,a)=(3,1,2)`$ with factorization $`\Phi_4\Phi_3\Phi_6`$, and $`(3,1,3)`$ with factorization $`\Phi_4^3`$. The other 3,158 exceed the threshold. Together with the factorization for $`a=\pm1`$, this proves that **every monic reciprocal four-term polynomial of even degree and positive log measure has measure greater than $`\sqrt2`$**, including reducible polynomials and power substitutions. [Exact finite census](verify_four_term_moment_cutoff.py)

## Why the term bound matters

For $`l`$ frequency pairs with positive coefficients, the power $`N^{l-1}`$ in the moment degree bound is necessary in general. Take $`v_i=(2N+1)^{i-1}`$. Two different formal endpoints of $`N`$ signed steps cannot then have the same integer value, since their difference has norm at most $`2N`$. The moment of order $`N`$ of the squared modulus is the sum of the squared endpoint weights of the $`N`$-fold product. Any new identification strictly increases this sum because the weights are positive. At least $`\binom{\lfloor N/2\rfloor+l}{l}`$ nonnegative formal endpoints occur, by taking $`2b+(N\bmod 2)e_1`$ with $`b\ge0`$ integral and $`\|b\|_1\le\lfloor N/2\rfloor`$, and padding with cancelling step pairs. A representative reproducing that moment must fit their distinct images in $`[0,Nw_l]`$. Hence $`Nw_l+1`$ is at least that binomial coefficient. This lower bound concerns exact matching of moments on the positive reciprocal class.

The unrestricted determinant list allows $`K`$ to grow with $`d`$. Neither the error in (1) at fixed $`N`$ nor the size of the finite search in (2) is uniform in $`K`$. Thus any sequence of admissible polynomials with determinant ratios tending to one would need term counts tending to infinity. The norm argument also forces the gcd of the interior coefficients to equal one eventually. An absolute last degree for the remaining list is open.
