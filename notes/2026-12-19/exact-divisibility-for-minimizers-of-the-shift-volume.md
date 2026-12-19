# Exact divisibility for minimizers of the shift volume

There is a choice of determinant score for which one shared nontorsion root forces exact divisibility, at any two sufficiently large widths. It allows reducible polynomials and uses a constant degree penalty. Descent over cyclotomic fields then excludes every complete rotation orbit of a nontorsion root, without any restriction on the order of rotation.

## The score

Use monic integral polynomials $A$ of degree $d_A\le n$ with unit constant coefficient and at least one root which is not a root of unity. Let $D_n(A)$ be log volume of the coefficient rows of $A,TA,\ldots,T^{n-d_A-1}A$ in width $n$, with zero log volume for the empty list. Write

~~~math
       V_{n,t}(A)=D_n(A)+t d_A,\qquad
       F(n,t)=\min_A V_{n,t}(A),\qquad t\ge\ln 4.
~~~

Use a minimizer of **least degree** unless otherwise specified. At $t=\ln 4$ the comparison uses only the integer $16^{d_A}$ times the Gram determinant. This is a different selection rule from [the ordinary count with a price for the relation length](a-binary-count-at-the-first-doubling-of-the-relation-length.md).

For all sufficiently large $n$ and all such $t$, the degree-ten trial gives $F(n,t)\le 0.17n+10t<nt$. Indeed the [Vandermonde bound](../2026-12-18/the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima) bounds its log volume by $(n-1)H+5\ln n$ with $H<0.163$. Thus every contender beating or tying this trial has degree below $n/4$. Its coefficient norm is at most $\exp(D_n(A))$, since each orthogonalized monic shift has leading coefficient one. This proves finiteness.

For each fixed $t$,

~~~math
           \lim_{n\to\infty}F(n,t)/n
                   =\inf_\alpha\ln M(\alpha)                           \tag{1}
~~~

over nontorsion algebraic units. Jensen and Parseval on the orthogonalized shifts give $D_n(A)\ge(n-d_A)\ln M(A)$. Since $t$ exceeds the infimum, this proves the lower bound. Use any fixed minimal polynomial and the same Vandermonde estimate for the reverse bound. Thus the uniform lower bound on this rate is again the [ordinary subset problem](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums).

## Exact comparison at two widths

**Theorem 1.** Suppose $m\le n$ are sufficiently large and $\ln 4\le t\le u$. Let $A$ be any minimizer at $(m,t)$ and $B$ a least-degree minimizer at $(n,u)$. If $A,B$ have even one common nontorsion root, then

~~~math
                              B\mid A.                                 \tag{2}
~~~

If $t<u$, the later minimizer can be arbitrary as well. The same assertions hold with $A$ replaced by its monic sign change $(-1)^{d_A}A(-T)$, since this preserves the score.

Write $C=\gcd(A,B)$ and $R=\mathop{\mathrm{lcm}}(A,B)$, monic. Both are admissible as soon as they fit. For $w\ge d_P$ define

~~~math
                 r_w(P)=D_{w+1}(P)-D_w(P).
~~~

Its exponential is the minimum coefficient two-norm of a monic multiple of $P$ of degree $w$ over the reals. Thus $r_w(P)$ decreases weakly with $w$ by shifting, and $r_w(B)\ge r_w(C)$ by inclusion. In particular $V_{w,t}(B)-V_{w,t}(C)$ is nondecreasing in both $w$ and $t$ for $w\ge d_B$.

At any $w\ge d_R$ the [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives

~~~math
       V_{w,t}(B)-V_{w,t}(C)
          \ge V_{w,t}(R)-V_{w,t}(A)
                           +\ln|\mathop{\mathrm{Res}}(A/C,B/C)| .      \tag{3}
~~~

The resultant is a nonzero integer. If $d_R\le m$, the right side at $m$ is nonnegative by optimality. The left side at $(n,u)$ is nonpositive, so $C$ also minimizes there. Least degree forces $B=C$. If $u>t$ then $d_B>d_C$ would give a strict increase, also impossible.

If $d_R>m$, use $w=d_R$, which fits since $d_R\le d_A+d_B<n$. The average of the first $m-d_A$ increments for $A$ is below $t$, by $V_{m,t}(A)<tm$. The average of the longer initial segment is therefore below $t$ as well. Hence

~~~math
              V_{w,t}(A)\lt tw=V_{w,t}(R).
~~~

Equation (3) now gives a strict contradiction at $(n,u)$. This covers widths arbitrarily far apart.

## Descent for a prescribed rational divisor

Fix a monic integral polynomial $P$ with a nontorsion root, dividing some rational minimizer at $(n,t)$. Let $L$ be a finite Galois number field. Among monic multiples $U$ of $P$ with coefficients in its ring of integers, unit constant term and degree at most $n$, minimize

~~~math
       \overline V(U)=\frac1{[L:\mathbb Q]}
                    \sum_{\sigma\in\mathop{\mathrm{Gal}}(L/\mathbb Q)}
                                   V_{n,t}(\sigma U)
~~~

using Hermitian volumes. Then the minimum equals $F(n,t)$ and **every least-degree minimizer of the averaged problem is rational**.

Indeed the rational trial gives the same degree cutoff $n/4$. Bounded average log volume bounds the coefficient norms in all embeddings separately, by nonnegativity and the first shift. Only finitely many algebraic integers in this field have such a bound, as their monic minimal polynomials have bounded degree and coefficients. Choose a least-degree minimizer $U$. For any conjugate $U'$ apply (3) in each embedding to $U,U'$ with the same width. Their monic gcd and lcm fit, are divisible by $P$, and have integral coefficients over the field and unit constant terms, by the root description. The average log resultant is nonnegative by its nonzero integral norm. Thus their gcd and lcm both minimize. Least degree gives $U=U'$, proving descent. Rational algebraic integer coefficients are integers, and the rational constant unit is $\pm1$. This proves the assertion.

## Excluding complete rotations

A minimizer cannot have the form $A(T)=B(T^q)$ for $q\ge2$. In fact $B$ is an admissible trial. Put $d=d_B$, $k=n-qd>0$ and let $L(a)=D_{a+d}(B)$ be log volume at $a$ shifts. The residue classes of the $k$ shifts modulo $q$ use mutually orthogonal coordinates. Thus $D_n(A)=\sum_{i=0}^{q-1}L(k_i)$ where $\sum k_i=k$. By decreasing increments and $L(0)=0$,

~~~math
           L(k)\le D_n(A)\lt tk,\qquad
           D_n(B)=L(k+(q-1)d)\lt D_n(A)+t(q-1)d .
~~~

This makes $V_{n,t}(B)<V_{n,t}(A)$, as asserted.

**Theorem 2.** Let $A$ be a least-degree minimizer. For a root of unity $\zeta$ of order greater than two the monic rotation with roots $\zeta\alpha$ for $A(\alpha)=0$ contains **no** rational polynomial factor with a nontorsion root.

To prove it, suppose a monic irreducible rational $P$ with a nontorsion root divides $U(T)=\zeta^{d_A} A(T/\zeta)$. We must first justify descent when $P$ is not known to divide a rational minimizer. The proof in the preceding section uses the rational trial only to bound the minimum by $F(n,t)$. Here $U$ itself supplies exactly that bound over $L=\mathbb Q(\zeta)$ since all rotations preserve volume. The same descent produces a rational minimizer divisible by $P$, with degree at most $d_A$. A smaller degree is impossible. Thus $U$ itself has least degree in the averaged problem and is rational. Complex conjugation now gives the same root multiset for rotations by $\zeta$ and $\zeta^{-1}$. Hence the roots of $A$ are invariant with multiplicities under $\zeta^2$. Since $A(0)\ne0$, comparing coefficients forces a substitution with exponent the order of $\zeta^2$, already excluded.

For order two, $A$ and its monic sign change have no shared nontorsion root by (2), since equality would give the forbidden substitution by a square. In particular the nontorsion roots of $A$ never contain a complete orbit of length $q\ge2$ under rotation by a primitive $q$-th root. Indeed the union of the Galois conjugates of such a complete orbit would supply a rational factor present in both $A$ and its rotation.

## A field restriction on every torsion ratio

Suppose $\alpha,\beta$ are distinct nontorsion roots of this same $A$ and $\beta=\zeta\alpha$ with $\zeta$ of order $q$. Then $q>2$. Write $K=\mathbb Q(\zeta)$ and for $z=\alpha,\beta$ set

~~~math
     c_z=[\mathbb Q(z)\cap K:\mathbb Q],\qquad
     e_z=[\mathbb Q(z):\mathbb Q(z^q)].
~~~

We have simultaneously

~~~math
 \boxed{\displaystyle
     c_z>1,\qquad e_z\mid c_z,\qquad
     2^{\max(0,v_2(q)-2)}
     \prod_{\substack{p^a\parallel q\\p\ {\rm odd}}}p^{a-1}
                  \ \mid\ c_z .}                                      \tag{4}
~~~

In particular a nontorsion root whose field has no nontrivial abelian subfield is isolated modulo roots of unity even from every other irreducible factor of the minimizer.

Indeed if $c_\alpha=1$, the conjugates of $\alpha$ over $K$ are all its rational conjugates since $K/\mathbb Q$ is Galois. Applying the automorphisms fixing $K$ to $\beta$ shows that $\zeta$ times every one of these conjugates occurs in $A$. The rotation by $\zeta^{-1}$ would contain the minimal polynomial of $\alpha$, contradicting Theorem 2. Interchange the two roots for $c_\beta$.

Next put $E=\mathbb Q(z^q)$. Every automorphism over $EK$ sends $z$ to $\zeta^b z$ and fixes $\zeta$. If $b$ is nonzero modulo $q$, iteration gives a forbidden complete orbit of length equal to the order of $\zeta^b$. Thus $z\in EK$. The extension $EK/E$ is abelian and the index of the subgroup fixing $z$ is $e_z$. By restriction to $K$, this subgroup is $\mathop{\mathrm{Gal}}(K/(\mathbb Q(z)\cap K))$, of index $c_z$ in $\mathop{\mathrm{Gal}}(K/\mathbb Q)$. The tower of subgroups gives $e_z\mid c_z$.

Finally let $S$ be the image in $(\mathbb Z/q\mathbb Z)^\times$ of the automorphisms fixing $\alpha$. This subgroup has index $c_\alpha$. Every $s\in S$ gives a root $\zeta^s\alpha$ of $A$. For odd $p^a\parallel q$ take the subgroup of units congruent to one modulo $p$ in that component and one in all other components. For $2^a\parallel q$ take units congruent to one modulo four in that component when $a\ge3$, and the trivial subgroup otherwise. Their product $U$ has the order on the left of the last divisibility in (4).

If $S\cap U$ were nontrivial it would contain an element of prime order $p$, supported in the $p$-component. There it generates exactly the residues $1+k p^{a-1}$ with $k\bmod p$. Indeed for an element $1+b p^r$ with $p\nmid b$, $r\ge1$ for odd $p$ and $r\ge2$ for $p=2$, taking the $p$-th power raises the valuation of the difference from one by exactly one, by the binomial theorem. This subgroup would give a complete $p$-orbit of $\beta$ in $A$. Thus $U$ injects into the quotient by $S$, proving the divisibility. The argument with $\zeta^{-1}$ gives the other case.

These conditions hold for the score in this note. Transferring the exact divisibilities to an unpenalized ordinary minimum, or obtaining a uniform positive lower bound in (1), remains open.
