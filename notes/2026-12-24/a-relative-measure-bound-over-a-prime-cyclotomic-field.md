# A relative measure bound over a prime cyclotomic field

## The bound in one degree

Take a prime $p$, $`K=\mathbb Q(\mu_p)`$, $n=[K:\mathbb Q]$, and an arbitrary tuple $`Z=(Z_1,\ldots,Z_r)`$ of independent variables, possibly empty. For a nonzero Laurent polynomial $A$ over $K$ use the projective logarithmic measure

~~~math
   m_K(A)=\frac1n\left(
        \sum_{\sigma:K\hookrightarrow\mathbb C} m(\sigma A)
          -\sum_{\mathfrak l} c_{\mathfrak l}(A)\ln N\mathfrak l
                   \right),\qquad
    c_{\mathfrak l}(A)=\min_{a\ne0}\mathop{\mathrm{ord}}_{\mathfrak l}(a),
~~~

where $a$ runs over the nonzero coefficients of $A$, $\mathfrak l$ over nonzero prime ideals of $`\mathcal O_K`$, and orders have value one on a local uniformizer. The complex measure $m$ integrates the logarithm of the modulus on the unit circles of **all** variables. In particular, for a monic polynomial in $U$ with coefficients in $`\mathcal O_K[Z^{\pm1}]`$, $`m_K`$ is the average over embeddings of the usual logarithmic measures.

Let $F\in K[Z^{\pm1}][U]$ have degree $d\ge1$ in $U$, nonzero constant coefficient, and be irreducible over $K(Z)$. Divide by the greatest common divisor of its $U$-coefficients in the Laurent ring over $K$, obtaining $`F_0`$. The product of the distinct conjugates of $`F_0`$, normalized up to Laurent monomials and scalars, gives a rationally irreducible equation $G$ of the norm hypersurface. Indeed the conjugates are irreducible in the Laurent ring by Gauss's lemma. Their distinct normalized forms are permuted transitively by the Galois group. One can normalize by making the lowest exponent in each variable zero and a chosen coefficient one. Thus the norm of $`F_0`$ is a power of $G$ up to scalar and monomial.

**Theorem.** Suppose $G$ is not a cyclotomic polynomial in a primitive Laurent monomial, up to a scalar and a Laurent monomial. Then

~~~math
       \boxed{\displaystyle
             m_K(F)\ge\frac{\ln2}{34d},\qquad
             m_K(F)\gg
                \left(\frac{\ln\ln(3d)}{\ln(3d)}\right)^3
                 \gg\frac1{\ln^3(3d)}.}                              \tag{1}
~~~

The constants are absolute, independent of $p$, the number of base variables, the degrees in them and the coefficients. In particular (1) applies to monic integral $F$ with unit monomial constant coefficient whenever its norm is outside the cyclotomic case, with repetitions ignored.

The content orders add under products, by scaling locally to minimum order zero and reducing over the residue field. The product formula now gives scalar invariance of $`m_K`$, and additivity follows from that of $m$. Also $`m_K(A)\ge0`$. For a fixed lexicographic leading coefficient $a$ use successive Jensen inequalities to get $`m(\sigma A)\ge\ln|\sigma a|`$, then use $`c_{\mathfrak l}(A)\le\mathop{\mathrm{ord}}_{\mathfrak l}(a)`$ and the product formula. Thus we may replace $F$ by $`F_0`$ and assume it primitive over $K[Z^{\pm1}]$.

## The power polynomials on one base

Write $`F=a\prod_i(U-u_i)`$ over an algebraic closure of $K(Z)$. For every positive integer $b$ put

~~~math
      F^{[b]}(Z,U)=a^b\prod_i(U-u_i^b)
                  =\mathop{\mathrm{Res}}_V(F(Z,V),U-V^b).
~~~

We have

~~~math
        c_{\mathfrak l}(F^{[b]})=b\,c_{\mathfrak l}(F),\qquad
                        m_K(F^{[b]})=b\,m_K(F).                       \tag{2}
~~~

Indeed the resultant is homogeneous of degree $b$ in the coefficients of $F$. After scaling $F$ to content order zero locally, its reduction is a nonzero polynomial. Over the residue field with $Z,U$ independent, evaluating this reduced polynomial in $V$ at any root of $V^b=U$ gives a nonzero value, since the root is transcendental over the field of the $Z$ variables. The product formula for the resultant using this monic equation in $V$ still works with repeated roots or a degree drop in $F$. This proves the first assertion. For each embedding, Jensen in $U$ multiplies the log leading coefficient and the sum of positive root logarithms by $b$ at a generic circle point of the base. Integrating proves (2).

For each prime $\ell\ne p$ use the automorphism $`\tau_\ell`$ sending $`\zeta_p`$ to $`\zeta_p^\ell`$. It fixes each prime ideal $\mathfrak l$ over $\ell$ and acts on its residue field by $\ell$-th powering, with $`\mathop{\mathrm{ord}}_{\mathfrak l}(\ell)=1`$. Indeed $`\mathcal O_K=\mathbb Z[\zeta_p]`$ and the cyclotomic polynomial has squarefree reduction at $\ell$, as it divides $X^p-1$. This also gives the asserted Frobenius action on the local ring modulo $\mathfrak l$.

For a finite set of such primes take a common multiple $N$ and form

~~~math
       A_1=F(Z^N,U),\qquad
       A_\ell=\tau_\ell^{-1}F^{[\ell]}(Z^{N/\ell},U),
~~~

where $`\tau_\ell^{-1}`$ acts on coefficients and tuple powers are coordinatewise. Each has degree $d$ in $U$, and $`m_K(A_b)=b\,m_K(F)`$ for these indices $b$, by (2), Haar invariance under the base power substitution and invariance of the average under Galois automorphisms.

These polynomials are pairwise coprime over $K(Z)$. To see this, write $\mathcal V$ for the torus zero set of $G$ and $[b]$ for coordinatewise powering in all variables. A root $u$ of $`A_b`$ over the generic base gives a point $(Z^N,u)$ of $[b]\mathcal V$, since the twist uses a conjugate whose zero set is contained in $\mathcal V$. As shown in the [power image argument over the rationals](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#when-two-power-images-agree), these images have rationally irreducible equations of positive $U$-degree and are distinct for distinct positive indices outside the cyclotomic case. A common root would make the $U$-resultant of two such equations zero after substituting $Z^N$ for $Z$. The substitution is injective, contradicting distinctness and irreducibility.

## The local gain after scalar normalization

At a place $\mathfrak l$ over a selected prime $\ell$, choose $c\in K^\times$ with $`\mathop{\mathrm{ord}}_{\mathfrak l}(c)=-c_{\mathfrak l}(F)`$. The two polynomials

~~~math
              cA_1,\qquad (\tau_\ell^{-1}c)^\ell A_\ell
~~~

have content order zero there by (2). They are congruent modulo $\mathfrak l$. Indeed over characteristic $\ell$ the power polynomial of $`\sum a_{ij}Z^iU^j`$ is $`\sum a_{ij}^\ell Z^{\ell i}U^j`$, by the product over the roots of $V^\ell=U$ with multiplicity. The inverse Frobenius twist restores the coefficients, and the base power $N/\ell$ restores the exponents.

Subtracting one set of $d$ rows from the other in their Sylvester determinant yields

~~~math
    \mathop{\mathrm{ord}}_{\mathfrak l}
       \mathop{\mathrm{Res}}_U\big(cA_1,(\tau_\ell^{-1}c)^\ell A_\ell\big)
                                    \ \ge d                           \tag{3}
~~~

in the sense that every Laurent coefficient has at least this order. Both leading coefficients can drop in the reduction without affecting the row subtraction.

## Which primes preserve distinct roots

Use only primes $\ell\ne p$ for which the $`u_i^\ell`$ are pairwise distinct. There are $O(\ln(2d))$ excluded primes besides $p$, all at most $d+1$. Indeed by transitivity of the roots of $F$ the fibers of the power map on them have a common size $e$ dividing $d$. In a collision we have $2\le e\le\ell$. If $e=\ell$ then $\ell\mid d$. Otherwise fix one root $u$ of $F$ for all these primes. The number

~~~math
                  \frac{u^e}{\prod_{i:\ u_i^\ell=u^\ell}u_i}
~~~

belongs to $K(Z,u)$ by invariance under the stabilizer of $u$, and is an $\ell$-th root of unity. Its values on a single fiber are distinct since $`e<\ell`$. None is one by transitivity, so $`\mu_\ell\subset K(Z,u)`$.

For any finite list of primes of this latter type, the degree of their cyclotomic compositum over $K(Z)$ equals the product of $\ell-1$. This follows from the cyclotomic degree formula for the product of these primes and $p$, and pure transcendence of $Z$. Thus this product divides $d$, proving the exclusion bound. Nonzero discriminants remain nonzero under the automorphism and base substitution.

## The determinant estimate

Take $j$ selected good primes, give $`A_1`$ multiplicity $k\ge1$ and each $`A_\ell`$ multiplicity one. Write $`k_b`$ for the multiplicities, $`a_b`$ for the leading coefficients and $D=(k+j)d$. Then

~~~math
         dk\sum_\ell\ln\ell\le
              \tfrac d2(k^2+j)\ln D+
                    (D-1)\left(k+\sum_\ell\ell\right)m_K(F).           \tag{4}
~~~

For clarity, use the nonzero Laurent polynomial

~~~math
      W=\prod_b a_b^{2k_b(k_b-1)}
                     \mathop{\mathrm{disc}}_U(A_b)^{k_b^2}
            \prod_{b\lt c}\mathop{\mathrm{Res}}_U(A_b,A_c)^{2k_b k_c}.
~~~

It is homogeneous of degree $`2k_b(D-1)`$ in the coefficients of each $`A_b`$. At every finite place $\mathfrak l$ scale each $`A_b`$ separately to content order zero, using the choices of (3) at a selected prime. The scaled expression is integral there, with an extra order $2dk$ if the residue characteristic is selected. Undoing the scalings gives

~~~math
       c_{\mathfrak l}(W)\ge
           \sum_b 2k_b(D-1)c_{\mathfrak l}(A_b)
             +2dk\,\mathbf1_{\{\mathfrak l\ \text{above a selected prime}\}} .
~~~

For each selected prime $\ell$, the sum of $\ln N\mathfrak l$ over its places is $n\ln\ell$ by unramifiedness. Thus $`m_K(W)\ge0`$ gives

~~~math
 \frac1{2n}\sum_\sigma m(\sigma W)\ge
       \frac{D-1}{n}\sum_b k_b\sum_{\mathfrak l}
                       c_{\mathfrak l}(A_b)\ln N\mathfrak l
                         +dk\sum_\ell\ln\ell .
~~~

For the upper bound the [confluent Vandermonde calculation](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#the-two-estimates) gives, for each embedding,

~~~math
       \tfrac12 m(\sigma W)\le
             \tfrac d2(k^2+j)\ln D+
                     (D-1)\sum_b k_b m(\sigma A_b).
~~~

Indeed, at a generic circle point of the base, up to sign $W$ is the square of the confluent Vandermonde determinant on the roots, weighted before squaring by $`\prod_b a_b^{k_b(D-1)}`$. The order-$`h`$ derivative row divided by $h!$ on $1,U,\ldots,U^{D-1}$ at a root $u$ has norm at most $`D^{h+1/2}\max(1,|u|)^{D-1}`$. Hadamard and Jensen give the inequality. Averaging and combining the two bounds replaces every complex measure by its projective average, giving (4).

For the explicit estimate take $k=j=1$ and choose a prime in each of $(4d,8d)$ and $(8d,16d)$ by Bertrand's postulate. At least one is different from $p$, and both exceed $d+1$. With that prime the left side exceeds $d\ln(2d)$ by at least $d\ln2$, while $(2d-1)(1+\ell)\le34d^2$. This gives the first bound of (1).

For sufficiently large $d$ take $k=\lceil2\ln d/\ln\ln d\rceil$, $j=k^2$ and select $j$ good primes in $[\ln d,100k\ln d]$. The elementary count $\pi(x)\ge(\ln2-o(1))x/\ln x$ follows from $4^a/(2a+1)\le\binom{2a}a\le(2a)^{\pi(2a)}$ by counting prime powers in the factorial valuations. It leaves enough primes after discarding those below $\ln d$, the prime $p$ and the $O(\ln(2d))$ others excluded above. In (4) the left side is at least $2dj\ln d$, the first term on the right is $(1+o(1))dj\ln d$, and the coefficient of $`m_K(F)`$ is $O(dj^2 k\ln d)$. This gives $`m_K(F)\gg k^{-3}`$. The explicit bound handles the remaining bounded degrees, completing (1).
