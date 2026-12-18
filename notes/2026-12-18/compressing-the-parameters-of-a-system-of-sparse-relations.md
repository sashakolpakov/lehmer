# Compressing the parameters of a system of sparse relations

Let $v_1,\ldots,v_m\in[-K,K]^\ell\cap\mathbb Z^\ell$ with $K,\ell\ge1$. Suppose $s\in\mathbb Z^\ell$ gives distinct integers $e_i=v_i\cdot s$. Let $A$ be a nonzero integer matrix with $m$ columns, and write $B$ for the largest sum of absolute values in a row. Assume that for some nonzero algebraic number $\alpha$ of infinite multiplicative order,
~~~math
                  A(\alpha^{e_i})_{i=1}^m=0.
~~~

**Compression theorem.** There are $b\in\mathbb Z^\ell$ and a nonzero algebraic number $\beta$ of infinite multiplicative order with
~~~math
   f_i=v_i\cdot b\ \text{all distinct},\qquad
   A(\beta^{f_i})_{i=1}^m=0,\qquad
   \ln(2+\max_i |f_i|)\ll \ell\ln(2\ell K+\ln B).                 \tag{1}
~~~
In particular $\ln(2\deg\beta)$ satisfies the same bound. Neither the diameter of the input nor the number of rows enters the estimate. The matrix is unchanged. New relations at the output are allowed.

For example, if $K=1$, any lattice $M$ of integer relations on these powers, of rank $h>0$, satisfies
~~~math
                         \ln\det M\gg h/\ell^3.                      \tag{2}
~~~
Here $\det$ means covolume in the real span. The same bound holds on any such set of positions from the first $\lceil\log_2p\rceil$ powers of an element of order at least $\lceil\log_2p\rceil$ modulo $p$. See the [consequences below](#a-determinant-bound-with-no-loss-in-the-number-of-sites).

The proof passes first to a common divisor on a torus. This is related to the study of common factors under monomial substitutions by [Amoroso, Sombra and Zannier](https://arxiv.org/abs/1412.8059). We use a maximal torus carrying a divisor through the given point. One elimination in the next dimension bounds its lattice determinant. A separate specialization keeps the exponents distinct and guarantees a root of infinite order.

## A common divisor and one extra direction

Write $P_j(X)=\sum_i A_{ji} X^{v_i}$ in $\ell$ Laurent variables, discarding zero rows. Use $H(P)=\ln M(P)$ for log Mahler measure with normalized Haar measure. We use its additivity on products and invariance under invertible integral changes of character basis. It is nonnegative on nonzero integral Laurent polynomials, by iterating Jensen's inequality.

For a rational subspace $W\subseteq\mathbb R^\ell$ containing $s$, set $L=W\cap\mathbb Z^\ell$. A basis $a_1,\ldots,a_q$ of $L$ gives a subtorus $T_W$ by the monomial substitution
~~~math
            X^v\longmapsto \prod_{i=1}^q Z_i^{v\cdot a_i}.
~~~
The inclusion is an embedding since $L$ is saturated. The point $y=(\alpha^{s_i})_{i=1}^\ell$ lies on this torus. The restricted monomials are distinct, as seen by restricting further along $s$.

Choose $W$ of **maximum dimension** for which the restricted polynomials have a common irreducible Laurent factor over $\mathbb Q$ vanishing at $y$. The line through $s$ works, using the minimal polynomial of a power of $\alpha$. Denote the factor by $F$, normalized to be primitive integral up to a monomial. It cannot be a cyclotomic polynomial in a monomial. Indeed it is nonzero upon substitution along $s$, since the original nonzero equations remain nonzero there. A cyclotomic factor after this substitution could not vanish at $\alpha$. Write
~~~math
                    q=\dim W,\qquad \Delta=\det L .
~~~

Suppose $q<\ell$. Orthogonal projection of $\mathbb Z^\ell$ off $W$ has determinant $1/\Delta$ by basis completion. Adjoin to $W$ a lift of a shortest nonzero vector in this projection, forming $W'$ with lattice $L'=W'\cap\mathbb Z^\ell$. Minkowski's theorem gives
~~~math
           \delta=\frac{\det L'}{\Delta}
                       \le 2\sqrt\ell\,\Delta^{-1/(\ell-q)} .
~~~
Indeed the shortest projected vector is primitive, and $\delta$ is its length.

Let $c$ be a primitive integral generator of the rational line $W'\cap W^\perp$. Complete it to a basis of $L'$ and call the variable in this direction $Y$, with $X$ now denoting the other $q$ variables. Forgetting $Y$ restricts to an isogeny $\pi$ from $T_W$ to the $X$-torus of degree
~~~math
           a=[L':L+\mathbb Zc]=\|c\|_2/\delta .                       \tag{3}
~~~
This follows either by diagonalizing the induced integral matrix or by taking the ratio of covolumes. The restrictions of the $P_j$ to $T_{W'}$, cleared separately of their lowest $Y$-powers, are polynomials $R_j(X,Y)$ of maximum $Y$-degree
~~~math
             D\le 2K\sqrt\ell\,\|c\|_2 .
~~~
Their coefficient one-norms are at most $B$.

### The norm counts all the points above the projected divisor

Write $Q$ for a primitive integral irreducible equation of the image under $\pi$ of $F=0$, and $a_0$ for the degree of the resulting extension of function fields over $\mathbb Q$. We claim
~~~math
                         a H(F)=a_0 H(Q).                              \tag{4}
~~~
In fact the norm of $F$ along $\pi$ is $Q^{a_0}$ up to sign and a monomial. To see this, the integral Laurent ring of $T_W$ is free of rank $a$ over that of the $X$-torus, using representatives of the character cosets. The determinant of multiplication by $F$ is primitive, since modulo every prime the multiplication is still injective in a Laurent polynomial domain. Over $\mathbb Q$ the cokernel is the ring of $F=0$, finite over the ring of $Q=0$. Localizing at the prime $(Q)$ gives a vector space of dimension $a_0$ over the residue field, killed by $Q$. At any other height-one prime the cokernel is zero. Diagonal reduction over the local discrete valuation rings now gives the claimed norm. On the compact torus it is the product over the $a$ preimages. Averaging its log absolute value gives (4).

No common divisor of the $R_j$ on $T_{W'}$ can vanish identically along $F=0$ in $T_W$. If one did, some irreducible factor over $\mathbb Q$ would vanish there, in particular at $y$, contrary to maximality. Thus $Q$ does not divide every $R_j$. Take the gcd in $\mathbb Q(X)[Y]$ with primitive Laurent coefficient normalization in $X$, and denote it by $G$ of $Y$-degree $g$. By Gauss's lemma $R_j=G S_j$ with $S_j$ polynomial in $Y$ over $\mathbb Q[X^{\pm1}]$. No power of $Y$ divides $G$. The $S_j$ all vanish along $F=0$ and at least one is nonzero modulo $Q$.

In the function field of $F=0$ the coordinate $Y$ generates the extension of the function field of $Q=0$, since together $X,Y$ are coordinates on the larger torus. Therefore after reducing modulo $Q$ and passing to the residue field, the $S_j$ share a polynomial factor of degree $a_0$, the minimal polynomial of $Y$. In particular $D-g\ge a_0\ge1$.

Form the matrix with rows the coefficients in $Y$ of
~~~math
                   Y^i R_j,\qquad 0\le i\lt D.
~~~
Its rank over $\mathbb Q(X)$ is $2D-g$. Indeed after dividing the rows by $G$ the polynomials have degrees below $2D-g$. Choose an $S_j$ of degree $D-g$ and a linear combination of the $S_j$ coprime to it, possible by avoiding finitely many proper subspaces. The shifts of these two alone have rank $2D-g$, since for coprime $U,V$ with $\deg U=D-g$ and $\deg V\le D-g$, the pairs of multipliers of degrees below $D$ giving zero are exactly $(TV,-TU)$ with $\deg T<g$.

Modulo $Q$ the rank is at most $2D-g-a_0$, by the common factor of the reduced $S_j$, even if the degree of $G$ drops. Every nonzero maximal-rank minor $U$ is thus divisible by $Q^{a_0}$ in the integral Laurent ring, by row reduction over the local ring at $Q$ and primitivity. On the compact $X$-torus each row has norm at most $B$, so Hadamard gives
~~~math
       a H(F)=a_0 H(Q)\le H(U)\le 2D\ln B .
~~~
Using (3), we have proved
~~~math
           H(F)\le 4K\sqrt\ell\,\delta\ln B
                  \le 8K\ell\,\Delta^{-1/(\ell-q)}\ln B .             \tag{5}
~~~
Keeping the full multiplicity $a_0$ is what permits cancellation of the length of $c$.

## Bounding the torus

Choose a basis of $L$ with
~~~math
                    \prod_i\|a_i\|_2\le (2q)^{2q}\Delta .
~~~
Indeed take independent vectors at the successive minima, of product at most $(2\sqrt q)^q\Delta$ by Minkowski's second theorem. In their successive real spans choose generators modulo the previous saturated lattice. Reduce each generator's earlier coefficients modulo one using the earlier independent vectors. The newest coefficient has magnitude at most one since the corresponding minimum vector already lies in that lattice. The length of the resulting $i$-th basis vector is at most $i$ times the $i$-th minimum.

In this basis let $w_j=(v_j\cdot a_i)_{i=1}^q$. All their coordinate magnitudes, and the partial degrees of $F$ after removing monomial factors, are bounded respectively by
~~~math
       D_i=\lceil 2K\sqrt\ell\,\|a_i\|_2\rceil,\qquad
       V=\prod_i(1+D_i),\qquad
       \ln V\ll \ell\ln(2\ell K)+\ln\Delta .                            \tag{6}
~~~
The degree bound uses additivity of the width in each variable under multiplication.

Discard variables absent from $F$ and apply [Amoroso and Zannier, Corollary 1.2](https://iris.unito.it/retrieve/59b71c62-2bb0-4fd7-898a-605880f49e90/Relativo%28corr%2Babstract%29.pdf#page=4) to the primitive irreducible polynomial remaining. Its least partial degree is positive, and it is not extended cyclotomic. The dimension-independent lower bound gives $H(F)\gg(\ln(2V))^{-13}$. For $q<\ell$, combining (5) and (6) with $z=(\ln\Delta)/\ell$ gives
~~~math
        e^z\ll K\ell\ln B\,[\ell(\ln(2\ell K)+z)]^{13}.
~~~
Taking logs and absorbing $13\ln(1+z)$ yields
~~~math
            \ln V\ll\ell\ln(2\ell K+\ln B).                           \tag{7}
~~~
This holds also for $q=\ell$, since then $\Delta=1$. Only a polynomial loss in $\ln V$ was needed at this step.

## A small specialization with a nontorsion root

We give the details since distinct monomials alone do not ensure that a specialization retains a nontorsion root. In this section all bounds of the form $V^{O(1)}$ have an absolute exponent, independent of $q$.

Remove a monomial and write $F(Z)=F_0(Z^{2^r})$, extracting the largest common power of two from the exponent vectors after setting each minimum exponent to zero. The polynomial $F_0$ is irreducible over $\mathbb Q$ and is still not extended cyclotomic. Some sign vector $`\sigma\in\{1,-1\}^q`$ makes $F_0(\sigma Z)$ nonassociate to $F_0(Z)$, by the parity of a difference of exponents. Here and below vector powers and signs act coordinatewise.

The three polynomials
~~~math
           F_0(\sigma Z),\qquad F_0(Z^2),\qquad F_0(\sigma Z^2)          \tag{8}
~~~
are each coprime to $F_0$. For the last two, suppose $F_0$ divides $F_0(\tau Z^2)$ for $\tau=1$ or $\sigma$. Then its zero set in the complex torus is stable under forward iteration of $Z\mapsto\tau Z^2$. For any point on it the largest modulus among the distinct monomials in $F_0$ must be attained twice, since a unique largest term would dominate along iteration. On a smooth connected open piece of one irreducible component, one fixed pair must tie on an open subset, by the finite closed cover. The quotient character is constant there by the open mapping principle, hence on that component. Taking a primitive character in this direction, the component is a translate $Z^u=\xi$ by equality of dimensions. Its iterates give only finitely many such components, so $\xi$ is a root of unity. Taking conjugates over $\mathbb Q$ now contradicts irreducibility and the exclusion of extended cyclotomic factors.

Choose a variable $Z_j$ of least positive degree $d$ in $F_0$, and let $I$ be the set of active variables of $F_0$. Compute the three resultants in $Z_j$ with (8). Each is nonzero by coprimality and has degree at most $4dD_i$ in every other active variable, by the determinant formula. Each has at most
~~~math
           \prod_{i\in I\setminus\{j\}} (1+4dD_i)\le 5^q V^2
~~~
monomials, since $d^{|I|-1}\le V$. This is why we chose the least positive degree.

Choose positive integers $u_i$ for $i\ne j$, bounded by $V^{O(1)}$, of prescribed parity $(-1)^{u_i}=\sigma_i$, such that the following dot products with the remaining coordinates are distinct within each list.

* Take the supports of the three resultants separately.
* Take the support of $F_0$ within each level of the $j$-th exponent.
* Take the vectors $w_i$ within each level of their $j$-th coordinate.

Indeed each forbidden equality is a proper linear hyperplane, and their number is at most $V^{O(1)}$ since $m\le\prod_i(2D_i+1)\le V^2$. A grid with more than that many choices per coordinate in the prescribed parity works by counting. In one variable the lists give no restrictions. The substituted resultants, under $Z_i=T^{u_i}$ for $i\ne j$, are now nonzero polynomials of total degree sum $R\le V^{O(1)}$.

Finally choose $u_j$ of the prescribed parity larger than
~~~math
                    2\sum_{i\ne j} D_i u_i + V(R+1)
~~~
and still bounded by $V^{O(1)}$. All $w_i\cdot u$ are distinct. The specialized polynomial $F_0(T^u)$ has exponent width greater than $VR$, since the outer levels in $Z_j$ survive. It has at most $V$ terms, so any nonzero root has multiplicity at most $V-1$ by the Vandermonde matrix of successive logarithmic derivatives. It therefore has more than $R$ distinct nonzero roots.

Every torsion root $\zeta$ forces one of the three substituted resultants to vanish. Indeed if the order is odd, $\zeta^2$ is conjugate to $\zeta$. If the order is divisible by four, $-\zeta$ is conjugate to $\zeta$. If it is twice an odd number, $-\zeta^2$ is conjugate to $\zeta$. These yield precisely the three tests (8) because of the prescribed parities. At least one root $\rho$ must therefore have infinite order.

Take $\beta^{2^r}=\rho$ and $b=\sum_i u_i a_i$. Then $F(\beta^u)=0$, so all the original relations hold with exponents $w_i\cdot u=v_i\cdot b$. Their magnitudes are at most $V^{O(1)}$ by (6), proving (1) via (7). Any one nonzero row bounds the degree of $\beta$ by twice the largest magnitude, after translating exponents.

## A determinant bound with no loss in the number of sites

Suppose $K=1$. To prove (2) for arbitrary $M$, take a nonzero sublattice of minimum slope $`(\ln\det)/\mathop{\mathrm{rank}}`$ among its sublattices. The minimum exists by integrality of squared covolumes and bounded rank. It suffices to bound that slope $t$ from below. Relabel the chosen lattice $M$ and its rank $h$. Assume $t\le1$, as larger values already suffice.

Every orthogonal quotient by a primitive sublattice has determinant at most $e^{rt}$ in quotient rank $r$, by subtracting the slope lower bound on the kernel. Consequently $M$ has a basis of vectors of norm at most $2he^t$. Indeed at each step take a shortest vector in the orthogonal quotient by the preceding basis vectors, and lift it. It is primitive there and has length at most $`2\sqrt h\,e^t`$ by Minkowski. Reduce each lift in reverse order along preceding basis vectors so that all its earlier Gram–Schmidt coefficients have magnitude at most $1/2$. Orthogonality gives the asserted bound.

Apply (1) to this basis. Now $`B\le2\sqrt m\,h e^t`$ and $h\le m\le3^\ell$, so
~~~math
                   \ln(2\deg\beta)\ll\ell\ln(2\ell).
~~~
The log Mahler measure of the primitive minimal polynomial of $\beta$ is at most $t$. To see this, arrange columns in increasing order of the new exponents, translate the lowest exponent to zero and take an integer echelon basis with increasing highest positions. Each polynomial is divisible integrally by the minimal polynomial, by Gauss's lemma. Gram–Schmidt retains divisibility over the reals and leaves each leading coefficient unchanged. Each quotient therefore has leading coefficient of absolute value at least one. Jensen and Parseval lower bound each orthogonalized length by the Mahler measure. Multiply over the basis to get the claim.

[Dobrowolski's bound](https://arxiv.org/pdf/1211.3110#page=2) now gives $t\gg\ell^{-3}$. Indeed at large degree $D$ the lower bound is a constant times $(\ln\ln D/\ln D)^3$, decreasing eventually, and the factor $\ln(2\ell)$ cancels. Bounded degrees have an absolute gap by finiteness at bounded measure and Kronecker's theorem. This proves (2).

A common translation of the positions is harmless. At a prime, if a relation lattice has sufficiently small slope, its minimum-slope sublattice as above also vanishes at a nontorsion unit. In detail, put $n=\lceil\log_2p\rceil$, take $x$ of order at least $n$, and pad by zeros to width $n$. The minimum slope at width $n$ is small, so the [transfer argument for every eligible order](lower-bounds-in-the-number-of-retained-positions-at-every-eligible-multiplier.md#a-single-unit-for-all-choices-of-positions) gives a common minimizing lattice $N$ at parameter $u=\ln\sqrt2$ for the prime and the unit. The projection of the chosen sublattice off the span of $N$ in rank $r$ has determinant at most $e^{rt}$ by the quotient bound and contraction. Adjoining it to $N$ before projection shows the projected determinant is at least $e^{ru}$ by optimality. Thus $r=0$ for $t<u$, and the rows vanish at the unit. Finitely many small primes can be absorbed by discreteness and the impossibility of a coordinate vector in the kernel.

For $m$ retained positions let $S$ be the sum of the corresponding powers with independent fair binary coefficients. At either a nontorsion unit or the stated prime-field multiplier, (2) and the [comparison for arbitrary abelian groups](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) give
~~~math
              \ln|\mathop{\mathrm{supp}} S|\ \ge
              \ -\ln\max_y\Pr(S=y)\ \gg\ m/\ell^3 .                    \tag{9}
~~~
Indeed the comparison lower bounds the negative log atom by $1/48$ times the minimum of $(m-h)u+\ln\det M$ over relation lattices, including zero. This removes the square root cap in the [earlier structured estimate (2)](lower-bounds-in-the-number-of-retained-positions-at-every-eligible-multiplier.md).

## What becomes finite

For any $0<t\le\ln\sqrt2$, suppose a lattice of rank at most $r$ on arbitrary integer positions at a nontorsion algebraic number has slope at most $t$. Pass to a minimum-slope sublattice and drop all unused columns. In rank $h\le r$ there are at most $2h$ remaining columns. In fact the projection of each active coordinate vector onto the row span has length at least $e^{-t}$ by the rank-one quotient bound and the nonzero integral coordinate on a generator. The sum of the squared lengths is $h$.

Use one parameter per remaining column, so that the $v_i$ are distinct coordinate vectors. The short basis above and (1) show that the same slope violation occurs on positions in
~~~math
                          [0,(2r)^{Cr}]
~~~
for an absolute constant $C$, after translation. The new number is a unit because the log measure bound $t<\ln 2$ forces both extreme coefficients of its primitive minimal polynomial to have magnitude one. Thus for any fixed rank cutoff the test may be confined to bounded entries and positions, with a common noncyclotomic factor of the row polynomials as the witness. The constants in this proof have not been optimized or evaluated numerically.

This gives no uniform cutoff on the rank. In particular the factor $\ell^{-3}$ in (9) still tends to zero for the binary representation of long intervals.
