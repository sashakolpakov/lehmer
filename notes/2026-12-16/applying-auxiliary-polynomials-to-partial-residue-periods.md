# Applying auxiliary polynomials to partial residue periods

Let $P$ be the monic irreducible polynomial of a nontorsion algebraic unit, of degree $d$ and Mahler measure $M(P)$. If, for some $1\le k\le2d$,

~~~math
       \deg\gcd(P\bmod2,T^k-1)\ \ge\ 6d/7,
~~~

then $M(P)>11763/10000$. This excludes a measure below the degree-ten benchmark $\tau=1.176280818\ldots$ even if some residual factors or some of their multiplicities miss the period. It applies in particular at fractions $19/22$ and $7/8$. The proof uses a published Dubickas–Mossinghoff auxiliary polynomial and counts the part of the degree detected by the gcd. [Dubickas and Mossinghoff, §2.1](https://www.impan.pl/shop/en/publication/transaction/download/product/83734#page=6) · [Two-resultant period estimate](../2026-12-14/two-cyclic-resultants-bound-the-real-salem-pair.md)

## A bound at any auxiliary prime

Fix $k\ge1$ and an integer polynomial $F$ of positive degree $s$, with $F(\alpha^k)\ne0$ for a root $\alpha$ of $P$. Define

~~~math
 U_\ell=\deg\gcd(P\bmod\ell,T^k-1),\qquad
 c_\ell(F)=\min_j\bigl(j+v_\ell([X^j]F(1+X))\bigr)
~~~

for each prime $\ell$, with $v_\ell(0)=+\infty$. Thus $c_\ell(F)$ is the valuation of the content of $F(1+\ell X)$. Write $\|F\|_\infty=\max_{|z|=1}|F(z)|$. For every finite set $\mathcal L$ of primes,

~~~math
        \frac{ks}{d}\log M(P)
         \ \ge\ \sum_{\ell\in\mathcal L}
              \frac{U_\ell}{d}\,c_\ell(F)\log\ell-\log\|F\|_\infty .      \tag{1}
~~~

For a single prime with $U_\ell=d$ the local term is the full content bound. To verify the fractional weight, embed the roots $\alpha_i$ in $\overline{\mathbb Q}_\ell$ and put $b_i=\alpha_i^k-1$. Multiplication by $T^k-1$ on $\mathbb Z[T]/P$ has an integral matrix $B$ with eigenvalues $b_i$, counted with multiplicities. Its kernel modulo $\ell$ has dimension $U_\ell$ by polynomial division. An invertible row operation over $\mathbb Z_\ell$ makes $U_\ell$ rows of $\ell ZI-B$ divisible by $\ell$ coefficientwise. Hence the minimum coefficient valuation of $\det(\ell ZI-B)$ is at least $U_\ell$. This minimum is additive on products by reduction of normalized polynomials over the residue field. Factoring the determinant gives

~~~math
             \sum_i\min(1,v_\ell(b_i))\ge U_\ell .
~~~

Every $b_i$ is integral. Expanding $F(1+b_i)$ about one shows that every term has valuation at least $c_\ell(F)\min(1,v_\ell(b_i))$. Indeed for $v_\ell(b_i)\le1$, the term of index $j$ has valuation at least $v_\ell(b_i)(j+v_\ell([X^j]F(1+X)))$. For $v_\ell(b_i)\ge1$ its valuation is at least $c_\ell(F)$. Thus $\ell^{c_\ell(F)U_\ell}$ divides the nonzero integer norm of $F(\alpha^k)$. Multiply over $\mathcal L$. At the complex places the maximum modulus principle on the disk, applied also to the reversed polynomial, gives $|F(z)|\le\|F\|_\infty\max(1,|z|)^s$. The product over $z=\alpha_i^k$ proves (1). [Valuations and multiplication kernels](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md#from-modular-nullity-to-divisibility-of-a-norm)

## The dyadic constant

Use the degree-$44$ auxiliary $F_3$ of Dubickas and Mossinghoff,

~~~math
       F(T)=(T^2-1)^{16}(T^2+1)^4(5T^4+6T^2+5).
~~~

The last factor has $T^2=(-3\pm4i)/5$ at its roots, so all roots of $F$ have modulus one. If $\alpha^k$ were a root, it would be an algebraic unit all of whose conjugates have modulus one. Kronecker's theorem would make $\alpha^k$, and hence $\alpha$, torsion. Thus (1) applies. The factors have respective $c_2$ values $2,1,4$. For the quartic the expansion at $T=1+X$ is $16+32X+36X^2+20X^3+5X^4$. Content valuations add, giving $c_2(F)=40$. [Published auxiliary and content](https://www.impan.pl/shop/en/publication/transaction/download/product/83734#page=6)

For an exact upper bound on the circle put $u=\sin^2\theta$. Then

~~~math
 |F(e^{i\theta})|=2^{22}u^8(1-u)^2|4-5u|.
~~~

The positive maxima on the two parts of $[0,1]$ occur at $u=(85\pm\sqrt{185})/110$, by differentiation. The smaller root is between $649/1000$ and $650/1000$, the larger between $896/1000$ and $897/1000$. Bounding each factor on its respective interval gives

~~~math
 \|F\|_\infty
 \le 2^{22}\max\left\{
 (650/1000)^8(351/1000)^2(755/1000),\
 (897/1000)^8(104/1000)^2(485/1000)\right\} <12500 .
~~~

For $\mathcal L=\{2\}$, $U_2/d\ge6/7$ and $k\le2d$, formula (1) now gives

~~~math
     M(P)>\left(2^{240/7}/12500\right)^{1/88}
                >11763/10000 .
~~~

The last comparison is the integer inequality $2^{240}10000^{616}>12500^7\,11763^{616}$. The benchmark polynomial has just one real root above one, and its values at $1$ and $11763/10000$ have opposite signs. This also verifies the comparison with $\tau$ using rational arithmetic.

For the score $C_m(P)=2^d\|P^{[m]}\|_1$, the powered roots retain multiplicity. At every $m\ge1$ one has $2^d M(P)^m\le C_m(P)\le4^d M(P)^m$. Thus in degree $d\ge20$ every polynomial passing the test has $C_m(P)>2^{20}\tau^m\ge C_m(P_0)$ at every width, where $P_0$ is the degree-ten benchmark. The minimum over $P_0$ and all these competitors is therefore exactly its benchmark score. The associated level-$31$ product in the width variable is $(\eta(z)/\eta(31z))^4$. The unrestricted minimum still includes competitors outside this partial-period class. [Score bounds and the benchmark](the-graeffe-minimum-on-one-elliptic-curve.md) · [Width-variable product](a-symmetric-modular-equation-for-the-first-drop-product-and-its-square-argument.md)
