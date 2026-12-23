# A Mahler bound in one variable with unrestricted coefficients

Put $`T=(T_1,\ldots,T_r)`$, $`R=\mathbb Z[T_1^{\pm1},\ldots,T_r^{\pm1}]`$ and $K=\mathbb Q(T)$. Let $F\in R[U]$ be primitive over $R$, irreducible over $K$, of degree $d\ge1$ in $U$ with nonzero constant coefficient. Write $m$ for logarithmic Mahler measure over **all** the variables. There is no restriction on the number, sizes or degrees of the coefficient polynomials.

**Theorem.** Either $F$ is a Laurent monomial unit times a cyclotomic polynomial in a primitive Laurent monomial, or

~~~math
  m(F)\ge \frac{\ln 2}{18d},\qquad
  m(F)\gg\left(\frac{\ln\ln(3d)}{\ln(3d)}\right)^3.              \tag{1}
~~~

The implicit constant is absolute. In the exceptional case $m(F)=0$ and there are $e\in\mathbb Z^r$ and $1\le M\le 2d^2$ such that **every** root satisfies $U^M=T^e$. In particular this is a bound in the degree of an algebraic function over the rational function field. It gives no absolute positive gap as this degree grows.

## Powers and products

For $`F=a\prod_{i=1}^d(U-u_i)`$ over an algebraic closure of $K$ define

~~~math
   F^{[b]}=a^b\prod_i(U-u_i^b)
     =\mathop{\mathrm{Res}}_Z(F(T,Z),U-Z^b),\qquad b\ge1 .
~~~

This is integral, homogeneous of degree $b$ in the coefficients of $F$. In each base variable its lowest and highest exponents lie between $b$ times the corresponding extremes of $F$, so every exponent span grows by at most a factor $b$. It stays primitive. Indeed the resultant, after reversing the order of its arguments up to sign, is the product of $F(T,Z)$ over the $b$ roots of $Z^b=U$ with multiplicity. Modulo any irreducible of $R$, the reduced $F$ is nonzero and each such root is transcendental over the fraction field of the residue ring. Thus the reduced product is nonzero even if the leading coefficient drops. The conjugates of any $`u_i`$ map onto the conjugates of $`u_i^b`$ with equal fiber sizes. By Gauss's lemma $F^{[b]}$ is a power of the primitive minimal polynomial of $`u_i^b`$ up to a unit of $R$. Normalizing all lowest base exponents to zero leaves only a possible sign, since the lowest exponent of the product over the roots of $Z^b=U$ is exactly $b$ times that of $F$ in each variable.

For $`G=c\prod_{j=1}^h(U-v_j)`$ with the same hypotheses set

~~~math
   F\odot G=a^h c^d\prod_{i,j}(U-u_i v_j)
        =\mathop{\mathrm{Res}}_Z(F(T,Z),Z^hG(T,U/Z)).
~~~

Jensen's formula in $U$ and integration on the base torus give

~~~math
   m(F^{[b]})=b m(F),\qquad
   m(F\odot G)\le h m(F)+d m(G).                                  \tag{2}
~~~

Indeed the terms at a base point are the log modulus of the leading coefficient and the sum of the positive parts of the root log moduli. The product inequality follows from subadditivity of the positive part. The primitive minimal polynomial of any $`u_i v_j`$ divides the integral resultant over $R$, so it too satisfies this upper bound. Here we used additivity of $m$ and nonnegativity on nonzero integral Laurent polynomials, the latter following by successive applications of Jensen's formula. Substituting $T^b$ for $T$ coordinatewise preserves $m$ by invariance of Haar measure under the power map.

## When two power images agree

Write $X=(T,U)$ and $[b]$ for coordinatewise powering on the complex torus. Let $Z$ be the torus zero set of $F$. We first show that

~~~math
          [b]Z=[c]Z,\qquad b\ne c,\quad b,c\ge1                  \tag{3}
~~~

implies the exceptional case in the theorem.

Here are details of the power images. Take an absolutely irreducible factor $A$ of $F$, with each lowest coordinate exponent zero and a chosen coefficient scaled to one. For rotations $X\mapsto\zeta X$ with $`\zeta\in\mu_b^{r+1}`$ normalize the same coefficient back to one. The product of the distinct normalized rotations is invariant under all these rotations of the variables. Indeed the product transforms by a scalar, which is one because its lowest exponent in each variable is zero. Write this product as $B(X^b)$. The polynomial $B$ is absolutely irreducible. A factorization pulled back to $X$ would partition the orbit into invariant sublists, impossible by transitivity. Its zero set on the torus is exactly the image of that of $A$. In ordinary total degrees we have

~~~math
            b\deg B=(\#\text{ distinct normalized rotations})\deg A .
~~~

All absolute factors of $F$ are Galois conjugate with the stated normalizations by rational irreducibility and Gauss's lemma. The distinct $B$ obtained from them are likewise conjugate and their product is a rationally irreducible equation of $[b]Z$. Each has positive $U$-degree because the absolute factors do.

Let $l$ be the rank of the lattice of exponent differences of $A$. The number of rotations is $`\asymp_A b^l`$. Indeed the stabilizer is given by $\zeta^w=1$ for every difference $w$, so in Smith normal form the orbit size is $`\prod_{i=1}^l b/\gcd(b,h_i)`$ for the nonzero invariant factors $`h_i`$. By (3) the images at $b^j$ and $c^j$ also agree for every $j\ge1$, by commutation. Their component degrees are respectively comparable to $b^{j(l-1)}$ and $c^{j(l-1)}$. Hence $l=1$.

After a Laurent monomial factor, $A$ is now univariate in a primitive character $X^w$, so it is $X^w-\lambda$ up to a unit. Choose the sign of $w$ to make $`w_U>0`$. All components use this same direction and their constants form a finite set $E$ of conjugates. The image at $b$ replaces $E$ by $`\{\lambda^b:\lambda\in E\}`$. This follows by completing $w$ to an integral basis. Under (3), for a fixed $\lambda\in E$ we have $`\lambda^{b^j}=\eta_j^{c^j}`$ for some $`\eta_j\in E`$ at each $j$. A repetition of $`\eta_j`$ makes $\lambda$ torsion. Thus $F$ is a unit times $`\Phi_f(X^w)`$ for some $f$, of measure zero. We have $`d=w_U\varphi(f)`$ and may take $`M=w_U f`$ since $f\le 2\varphi(f)^2$. The last inequality follows by multiplication over prime powers, with only $2^1$ giving a factor below one in $\varphi(f)^2/f$.

## A common base for the resultants

Suppose henceforth that $F$ is outside the exceptional case. Let $N$ be a common multiple of a finite list of primes. Use the following polynomials over the same base.

~~~math
       F_1=F(T^N,U),\qquad F_p=F^{[p]}(T^{N/p},U).
~~~

They have degree $d$ in $U$ and measures $m(F)$ and $p m(F)$. They are pairwise coprime over $K$. In fact a root of $`F_b`$ at the generic $T$ gives a point $(T^N,U)$ of $[b]Z$, also for $b=1$. A shared root therefore makes the two rationally irreducible image equations have zero $U$-resultant after substitution $T\mapsto T^N$. This substitution is injective, so the original resultant is zero and the two image equations are associates by Gauss's lemma. This contradicts (3) and its consequence.

Moreover $`F_p\equiv F_1\pmod p`$ by Frobenius applied to the power polynomial. Thus

~~~math
       p^d\mid \mathop{\mathrm{Res}}_U(F_1,F_p)\quad\text{in }R .   \tag{4}
~~~

Subtract the first $d$ rows from the corresponding last $d$ rows of the Sylvester determinant.

We use only primes for which the roots of $F^{[p]}$ are distinct. There are $O(\ln(2d))$ excluded primes and none above $d+1$. To see this, a collision partitions the roots of $F$ over $K$ into fibers of a common size $2\le e\le p$ by transitivity. If $e=p$ then $p\mid d$. Otherwise for any fixed root $u$ the value

~~~math
              u^e\bigg/\prod_{v^p=u^p}v
~~~

with product over the roots of $F$ is a $`p`$th root of unity lying in $K(u)$ since the stabilizer of $u$ fixes it. These values are distinct within each fiber since $e\lt p$, and none is one by transitivity. Thus the **same** field $K(u)$ contains the $`p`$th roots of unity for all primes of this second type. For any finite sublist, the product of their $p-1$ divides $d$ by the cyclotomic degree formula, unchanged on adjoining independent indeterminates. This proves the exclusions. Substitution on the base preserves nonzero discriminants.

## The two estimates

Give $`F_1`$ multiplicity $k\ge1$ and the $j$ selected good prime polynomials multiplicity one. Put $D=(k+j)d$. The confluent Vandermonde bound is

~~~math
    dk\sum_p\ln p
     \le \tfrac d2(k^2+j)\ln D+
             (D-1)\left(k+\sum_p p\right)m(F).                    \tag{5}
~~~

For completeness, at each generic base point take the rows of $1,U,\ldots,U^{D-1}$ evaluated at the roots of these polynomials, using the derivatives of orders $0\le h\lt k$ divided by $h!$ at the roots of $`F_1`$. Multiply the determinant by $`\prod_b a_b^{k_b(D-1)}`$ for leading coefficients $`a_b`$ and indicated multiplicities $`k_b`$. Its square equals, up to sign,

~~~math
     \prod_b a_b^{2k_b(k_b-1)}\mathop{\mathrm{disc}}(F_b)^{k_b^2}
       \prod_{b\lt c}\mathop{\mathrm{Res}}(F_b,F_c)^{2k_b k_c}.
~~~

Indeed coalescing each cluster of $`k_b`$ nodes in the usual Vandermonde after dividing by the internal Vandermonde gives the divided derivatives by Taylor expansion. The remaining pair differences have exponents given by the products of the multiplicities, yielding this identity. The product is a nonzero integral Laurent polynomial divisible by $`\prod_p p^{2dk}`$ by (4). Half its logarithmic measure is therefore at least the left side of (5). Each derivative row at $u$ has norm at most $`D^{h+1/2}\max(1,|u|)^{D-1}`$. Hadamard, integration and (2) give the right side.

First take $k=j=1$ and a prime $4d\lt p\lt8d$ by Bertrand's postulate. The difference $d\ln p-d\ln(2d)$ exceeds $d\ln2$, while $(2d-1)(1+p)\le18d^2$. This proves the explicit bound.

For sufficiently large $d$ take $k=\lceil2\ln d/\ln\ln d\rceil$, $j=k^2$ and choose $j$ good primes in $[\ln d,100k\ln d]$. There are enough by the elementary bound $\pi(x)\ge(\ln2-o(1))x/\ln x$, obtained from $4^a/(2a+1)\le\binom{2a}a\le(2a)^{\pi(2a)}$ since each prime power contributes at most one to the factorial valuation difference. Discarding $O(\ln d)$ primes is harmless. The left side of (5) is at least $2dj\ln d$, the first term on the right is $(1+o(1))dj\ln d$, and the coefficient of $m(F)$ is $O(dj^2 k\ln d)$. Hence $m(F)\gg k^{-3}$. The explicit bound covers the remaining bounded degrees, giving (1).
