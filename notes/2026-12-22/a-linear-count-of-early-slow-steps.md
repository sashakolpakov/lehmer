# A linear count of early slow steps

## The ordinary subset sums

Use the [progression experiment](an-abel-bound-for-the-first-slow-progression-of-rows.md#two-counting-polynomials-in-the-prime-cycle). For a prime $p$ put $`n=\lceil\log_2p\rceil`$ and take $x$ of order at least $n$ modulo $p$. Write $S(I)$ for the natural logarithm of the number of distinct ordinary binary sums of the $x^i$ with $i\in I$. Choose between the first primes strictly above $\sqrt n$ and $2\sqrt n$ by maximizing $S(q[0,L))/L$ where $L=\lfloor n/q\rfloor$ for each candidate, breaking ties toward the smaller prime. For a nonzero step $a\bmod q$ put

~~~math
 \begin{aligned}
 I_j(a)&=\{r+q\ell: r\in a[0,j)\bmod q,\ 0\le r\lt q,\ 0\le\ell\lt L\},
 \\ N(t)&=\#\{a\ne0:\ S(I_j(a))\le\lambda jL
                        \text{ for some }1\le j\le t\}.
 \end{aligned}
~~~

**Theorem.** There are absolute $`c,\lambda_0>0`$ such that for sufficiently large $n$, $`0<\lambda\le\lambda_0`$ and integers $1\le t\le q$,

~~~math
 \boxed{\displaystyle
       t\le \frac{c\sqrt q}{\lambda^2 L_*(n)+\lambda\sqrt{L_*(n)}}
           \quad\Longrightarrow\quad N(t)\ll \lambda^2 t,\qquad
       L_*(n)=\left(\frac{\ln(3+n)}{\ln\ln(3+n)}\right)^3 .}          \tag{1}
~~~

The implicit constant is absolute. In fact, all the steps counted in (1) are equal up to sign to rational multiples of one of them with numerator and denominator $O(\lambda^2 t)$. For fixed small $\lambda$ this proves the desired linear estimate in the early range. The [Abel criterion](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test) still needs control for larger $t$ as $q$ varies.

## A small polynomial at each slow step

Suppose $N(t)>0$. Use $u=\ln\sqrt 2$ and take $`48\lambda_0<u`$. The [covering estimate (2)](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test) gives $S([0,n))/n\le192\lambda$. By the [choice of the prime](an-abel-bound-for-the-first-slow-progression-of-rows.md#progressions-of-rows) and the [common lift](arithmetic-progressions-of-residue-classes-at-every-slow-multiplier.md#one-lift-and-the-two-cases), for small enough absolute $`\lambda_0`$ we have one nontorsion unit $\alpha$ reducing to $x$ with

~~~math
                      b=\ln M(\alpha^q)\gg q/L_*(n).                 \tag{2}
~~~

At each step counted by $N(t)$ choose a witnessing $j$. Write $`I=I_j(a)`$ and minimize $(jL-\mathop{\mathrm{rank}}\Gamma)u+\ln\det\Gamma$ over integer sublattices of relations on $I$ at $\alpha$. Here determinants are covolumes in the span. The minimum agrees with the modular minimum by the lift, so [the comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives a lattice $\Gamma$ of positive rank $r$ with

~~~math
              (jL-r)u+\ln\det\Gamma\le48\lambda jL .                  \tag{3}
~~~

Let $m$ be logarithmic Mahler measure on the full unit torus and take $K=\mathbb Q(T)$. We will prove that if $b>96\lambda t$, each such step has a primitive irreducible integral polynomial $`P_a(T,Z)`$, possibly Laurent in $T$, with

~~~math
 \begin{aligned}
      P_a(\alpha^q,\alpha^a)&=0,\qquad
      1\le d_a=\deg_Z P_a\le 48\lambda t/u,
             \\ 0\lt m_a&=m(P_a)\le48\lambda .
 \end{aligned}                                                       \tag{4}
~~~

The least $Z$-exponent is zero. To obtain (4), write a coefficient at $i=ea+q\ell$ in the position $T^\ell Z^e$ with $`0\le e<j`$ and $a$ represented in $[1,q)$. Each row has an interval of $L$ consecutive $T$-exponents. Divide all polynomials in $\Gamma$ by the same power of $Z$ so the lowest occupied row is zero, and let $w\le j$ be the actual width in $Z$. These operations preserve the Euclidean lattice and vanishing at $(\alpha^q,\alpha^a)$.

Take $P$ to be the gcd of a lattice basis in $K[Z]$, normalized to be primitive over $\mathbb Z[T^{\pm1}]$. Every lattice vector is divisible by $P$ integrally by Gauss's lemma. Put $`d=\deg_Z P`$ and $`m_0=w-1-d`$. The quotients by $P$ have gcd one over $K$, with maximum degree $`m_0`$.

**Claim.** If $b>96\lambda t$, then $P(\alpha^q,\alpha^a)=0$.

To prove this, form the lattice

~~~math
             \Lambda_J=\sum_{i=0}^{w}\sum_{h=0}^{J-1} Z^i T^h\Gamma .
~~~

It lies in $2w$ rows. Its span over $K$ is the space of all $P$-multiples of degree less than $2w$ and has dimension $R=2w-d$. Indeed, modulo one quotient of maximum degree $`m_0`$, the other quotients generate the unit ideal. Every residue therefore has an expression with multipliers of degrees below $`m_0`$, by reducing the multipliers. For a target of degree at most $`w+m_0`$, the remaining multiple of the maximum-degree quotient needs a multiplier of degree at most $w$. If $`m_0=0`$, a nonzero constant quotient suffices.

The rank of $`\Lambda_J`$ over the integers is at least $RJ$ by shifting $R$ independent row vectors from the $Z$-shifts of $\Gamma$. The rank is at most $2w(J+O(1))$ since the total $T$-width is $J+O(1)$. Here and below the bounded terms can depend on the fixed data before taking $J$ to infinity.

By minimality at $u$, every orthogonal quotient of $\Gamma$ by a primitive sublattice has log covolume at most $u$ times its rank. Thus adjoining any shift to the sum costs at most $u$ times the rank increase, by [orthogonal projection](near-full-entropy-on-a-fixed-number-of-random-residue-classes.md#from-a-relation-lattice-to-one-polynomial). Start with disjoint copies at row shifts $0,w$ and time shifts $0,L,2L,\ldots$ below $J$. Their supports are disjoint by the row lengths, so each saves exactly $ur-\ln\det\Gamma$ compared to that cost. It follows from (3) that

~~~math
  \ln\det\Lambda_J
       \le 2wuJ-2(J/L)(u-48\lambda)jL+O(1)
       \le 96\lambda jJ+O(1).                                       \tag{5}
~~~

Suppose $P(\alpha^q,\alpha^a)\ne0$. At $T=\alpha^q$ all the quotients by $P$ in this shifted lattice vanish at $Z=\alpha^a$. They have degree less than $R$, so the specialized vectors span a space of dimension at most $R-1$ over $\overline{\mathbb Q}$.

Project onto $R$ rows giving an injection on the $K$-span before specialization. This preserves integer rank and cannot increase covolume. Some coordinate line in these $R$ rows is outside the specialized span. Intersect the projected lattice with that line, meaning that all other row polynomials are identically zero. This leaves rank at least $RJ-(R-1)(J+O(1))=J-O(1)$, with covolume at most $`\det\Lambda_J`$ since the projection to the omitted rows is integral. Every polynomial on the line vanishes at $\alpha^q$ by the choice of the line. Echelon an integral basis by increasing degree. Gram–Schmidt residuals retain a nonzero integral leading coefficient and divisibility over the reals by the minimal polynomial of $\alpha^q$. By Parseval and Jensen each residual has norm at least $e^b$. Thus $b(J-O(1))\le96\lambda jJ+O(1)$, a contradiction. This proves the claim.

Choose an irreducible factor $`P_a`$ of $P$ vanishing at the specified point. Primitivity rules out factors depending only on $T$, and the gcd has nonzero constant coefficient in $Z$ by the choice of occupied rows. Projection of $\Gamma$ onto its highest $`w-d_a`$ rows is injective by divisibility, so $`r\le (w-d_a)L`$. This gives the degree bound in (4) by (3). Also $`\ln\det\Gamma\ge r m_a`$. Indeed echelon the integral multipliers of $`P_a`$ in increasing lexicographic order of their leading monomials. After orthogonalization of the products each multiplier still has a nonzero integral leading coefficient. Parseval and iterated Jensen give log norm at least $`m_a`$. Substitution in (3) gives $`m_a\le48\lambda`$.

Since $`d_a<q`$, substitution $(T,Z)=(X^q,X^a)$ cannot cancel all terms, as the distinct rows have distinct residues. A cyclotomic polynomial in a monomial could therefore only vanish at this point if a nonzero power of $\alpha$ were torsion. Thus $`m_a>0`$ by the [one-variable theorem (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md).

## Pairing two steps by a resultant

Write $D=48\lambda t/u$ and $V=48\lambda$. Suppose that

~~~math
                  b> 2\sqrt q\, D V + D^2\ln 2.                     \tag{6}
~~~

For any two counted steps $a,a'$ there are nonzero integers $s,s'$ with magnitudes at most $\sqrt q$ such that $sa-s'a'=q e$ for some integer $e$. Take a difference of pairs in $[0,\lfloor\sqrt q\rfloor]^2$ with equal readings modulo $q$. Neither difference can vanish alone.

Over $\overline K$ there are roots $U,U'$ of $`P_a,P_{a'}`$ satisfying

~~~math
                       U^s/(U')^{s'}=T^e.                            \tag{7}
~~~

Indeed, power the respective roots by $s,-s'$ using reversal for negative exponents. Use the [integral product resultant (2)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#powers-and-products) of the powered polynomials, and evaluate its root variable at $T^e$ to get a Laurent polynomial $A(T)$. Then $A(\alpha^q)=0$ since the specified powered roots multiply to $\alpha^{qe}$. Specialization of the resultants preserves this vanishing even if leading coefficients drop, by the Bézout identity at the specified nonzero roots. If $A\ne0$, then

~~~math
             b\le m(A)\le |s|d_{a'} m_a+|s'|d_a m_{a'}
                                   +d_a d_{a'}\ln2 .
~~~

Here the last term comes from evaluation on the unit circle, using $`|z-y|\le2\max(1,|y|)`$ at $`|z|=1`$. This contradicts (6), proving (7).

## Counting heights on one rational line

For $U\in\overline K^\times$ let $h(U)$ be the log measure of its primitive minimal polynomial divided by $[K(U):K]$. Then $`h(U^l)=|l|h(U)`$ for nonzero integers $l$ by the power formula and equal fiber sizes of conjugates. Also $h(T^e U)=h(U)$ by invariance under monomial substitution on the torus. In particular multiplication by any element of

~~~math
            \mathcal M=\{Y\in\overline K^\times:
                         Y^l=T^e\text{ for some }l>0,\ e\in\mathbb Z\}
~~~

preserves $h$, by raising to a common power. The quotient $\overline K^\times/\mathcal M$ is a rational vector space in additive notation since roots exist and the subgroup is closed under taking roots. Write $[U]$ for a class, and $`h_a=m_a/d_a`$ for the common height of the roots above $a$.

Equation (7) implies $`|s|h_a=|s'|h_{a'}`$. In particular two steps with the same height are equal up to sign modulo $q$. Fix one reference step and a root above it. For every other step use (7) with the reference and apply a Galois automorphism taking the reference root in (7) to the fixed root. We can therefore choose roots $`U_a`$ such that all the nonzero classes $`[U_a]`$ lie on a single rational line. Their stabilizers as vectors are the same.

Take a common finite Galois splitting field over $K$ for the polynomials, and let $G$ be the stabilizer of one such vector in its Galois group. This action on the classes in the splitting field is well-defined by the defining equations of $\mathcal M$. Let $f$ be the degree of the fixed field of $G$ over $K$. For each step the $G$-orbit of $`U_a`$ has size $`e_a=d_a/f`$, since the stabilizer of the root is contained in $G$. The product $`V_a`$ of that orbit belongs to the fixed field and has class $`e_a[U_a]`$. In particular

~~~math
                    h(V_a)=e_a h_a=m_a/f\le V/f .
~~~

The subgroup generated by these finitely many classes $`[V_a]`$ is a nonzero cyclic subgroup of a rational line. An integral combination giving a generator lifts to a product of powers $W$ of the $`V_a`$ in the fixed field. Its height is positive since $[W]\ne0$, and the [explicit one-variable lower bound (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives

~~~math
                 h(W)\ge \frac{\ln2}{18 f^2}.
~~~

Thus $`h(V_a)=l_a h(W)`$ for positive integers $`l_a\le 18Vf/\ln2`$. There are at most $D/f$ possible positive integers $`e_a`$. Since $`h_a=l_a h(W)/e_a`$, the number of steps is at most

~~~math
                       2(18Vf/\ln2)(D/f)=36VD/\ln2 .                 \tag{8}
~~~

Moreover $`h_a/h_{a'}=l_a e_{a'}/(l_{a'} e_a)`$ has numerator and denominator at most $18VD/\ln 2$ before reduction. The congruence giving (7) and the height equality show that $a/a'$ modulo $q$ equals this ratio up to sign, using the reduced fraction whose denominator divides $`|s|`$.

## Range of the count

The argument proves (8) whenever $b>96\lambda t$ and (6) hold. Under (1), (2) ensures both inequalities for sufficiently small absolute $c$. Indeed $`\lambda^2 t\sqrt q\le cq/L_*(n)`$ and $`\lambda^2 t^2\le c^2 q/L_*(n)`$, while $`\lambda t\le c\sqrt{q/L_*(n)}`$. This proves (1). For every fixed positive $`\lambda\le\lambda_0`$ the first term in the denominator in (1) eventually dominates.
