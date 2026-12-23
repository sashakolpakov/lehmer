# Inverse structure for two exceptional tuples

## Affine congruences for the exceptional steps

Let $\alpha$ be a nontorsion algebraic unit and $q\ge2$ an integer. Write $H(\beta)$ for the log Mahler measure of an algebraic number and $m(P)$ for that of a nonzero integral Laurent polynomial on the full unit torus. Put $b=H(\alpha^q)$. Fix $k\ge1$ and $D,V\ge1$, and set $B=2+D+V$.

Call $a\in(\mathbb Z/q)^k$ exceptional if, using representatives in $[0,q)$, some nonzero integral Laurent polynomial satisfies

~~~math
     P(\alpha^q,\alpha^{a_1},\ldots,\alpha^{a_k})=0,\qquad
     m(P)\le V,\qquad \deg_{Z_i}P(T,Z)\le D .
~~~

Degrees are exponent spans. There is no bound on the degree in $T$. Changing representatives amounts to multiplying the $`Z_i`$ by powers of $T$, preserving all bounds.

**Theorem.** There is a constant $C=C(k)$ such that if

~~~math
                 K=B^C,\qquad b\ge K q^{1-1/(2k)},                    \tag{1}
~~~

then any two exceptional tuples $a,a'$ satisfy

~~~math
         u\cdot a\equiv u'\cdot a'\pmod q,\qquad
         0<\max(\|u\|_\infty,\|u'\|_\infty)\le K                      \tag{2}
~~~

for integral $u,u'$. In particular, either every exceptional tuple satisfies a nonzero homogeneous congruence of this size, or we can fix **one** exceptional $a'$ in (2) and always take $u\ne0$. This confines the exceptions to a union of $`B^{O_k(1)}`$ affine congruences whose coefficients are bounded independently of $q$. For $k=1$ and prime $q>K$, all nonzero exceptions are bounded rational multiples of any one of them modulo $q$.

There is a sharper version. Exclude tuples with a nonzero homogeneous congruence of size at most $K$. For any remaining exceptional tuple choose any rationally irreducible witness, made primitive integral. Such a factor exists by taking one vanishing at the point. Its log measure and degrees satisfy the same bounds by additivity and nonnegativity. Let $j$ be the dimension of the rational span of differences of its $Z$-exponents. Then $j\ge1$ is common to all these tuples and choices, and we may take $j$ equations (2) with the $u$ independent and the $u'$ independent. Consequently there are at most $`B^{O_k(1)}q^{k-j}`$ remaining exceptions. This refines the [count of exceptions](a-bounded-number-of-exceptions-at-polynomial-powered-measure.md) in the range (1) for irreducible lifts.

## A common factor on a torus of bounded determinant

Take two irreducible witnesses $P(T,Z)$ and $P'(T,Z')$ in disjoint sets of $k$ variables apart from $T$. Neither can depend on $T$ alone since $b>V$. If either polynomial vanishes identically on substituting $(T,Z,Z')=(X^q,X^a,X^{a'})$, two distinct $Z$- or $Z'$-exponents have the same residue upon evaluation against their tuple. This gives a homogeneous congruence of size at most $D$. We henceforth assume both substituted polynomials are nonzero.

Write $r=2k$ and $s=(q,a,a')$. For a rational subspace $W\subseteq\mathbb R^{1+r}$ containing $s$, use any basis of $L=W\cap\mathbb Z^{1+r}$ as the columns of a matrix defining the monomial map onto the subtorus $`T_W`$. Thus each exponent vector is paired with the columns to obtain its new exponents. Choose $W$ of maximum dimension on which the two restrictions have a common rationally irreducible factor $F$ vanishing at the point with coordinates $\alpha^s$. Normalize $F$ to be primitive integral. The line spanned by $s$ works, while the ambient space cannot work since a common factor there could depend only on $T$. The polynomial $F$ cannot be cyclotomic in a monomial up to a Laurent unit. Its restriction along $s$ is nonzero and vanishes at the nontorsion $\alpha$.

Let $`l=\mathop{\mathrm{codim}} W`$, $\Delta=\det L$ (Euclidean covolume), and $`J=L\cap\{v_0=0\}`$, with coordinate zero corresponding to $T$. Let $h$ be the least positive first coordinate of a vector in $L$. In particular $h\mid q$. Use determinant one in rank zero. Orthogonal projection off the span of $J$ gives

~~~math
       h\det J\le\Delta
           =h\det J\,\frac{\mathop{\mathrm{dist}}(s,\mathop{\mathrm{span}}J)}q
           \le\sqrt{1+r}\,h\det J .                                   \tag{3}
~~~

We claim that

~~~math
                  m(F)\ll_k D(V+D)\Delta^{-1/l}.                     \tag{4}
~~~

The point of the estimate is the absence of any cost for the $T$-degree. We give the changes in the [torus and norm argument (3)–(5)](../2026-12-18/compressing-the-parameters-of-a-system-of-sparse-relations.md#a-common-divisor-and-one-extra-direction).

Adjoin to $W$ a lift of a shortest nonzero vector in the projection of $\mathbb Z^{1+r}$ off $W$. Write $`W_+`$ for the larger space and $`L_+`$ for its saturated lattice. The projection has determinant $1/\Delta$ by basis completion, so the new length is $`\delta\ll_k\Delta^{-1/l}`$ by Minkowski. It equals $`\det L_+/\Delta`$ by primitivity.

Take a primitive integral generator $c$ of the rational line

~~~math
            W_+\cap\{v_0=0\}\cap(\mathop{\mathrm{span}}J)^\perp .
~~~

The direction added inside $W$ to the span of $J$ has first coordinate at least $1/\sqrt{1+r}$ after normalization, by (3). Therefore $`\mathop{\mathrm{dist}}(c,W)\ge\|c\|_2/\sqrt{1+r}`$. Complete $c$ to a lattice basis of $`L_+`$, use the variable $Y$ for $c$, and denote the other variables by $X$. Forgetting $Y$ on $`T_W`$ gives an isogeny of degree

~~~math
          f=[L_+:L+\mathbb Zc]=\mathop{\mathrm{dist}}(c,W)/\delta .
~~~

In these coordinates $T$ is a **nonconstant monomial of $X$ alone** since $`c_0=0`$ and $s\in W$. Clear the least $Y$-powers separately from the two restrictions to $`T_{W_+}`$ to obtain $`R_1,R_2`$ of maximum $Y$-degree $`E\ll_k D\|c\|_2`$.

For clarity, let $Q$ be the primitive integral equation of the image of $F=0$ under the isogeny and $`f_0`$ the corresponding degree of function fields. The [norm identity and rank drop](../2026-12-18/compressing-the-parameters-of-a-system-of-sparse-relations.md#the-norm-counts-all-the-points-above-the-projected-divisor) give $`fm(F)=f_0m(Q)`$ and a nonzero minor divisible by $`Q^{f_0}`$ in the matrix of $Y$-coefficients of $`Y^i R_j`$, $`0\le i<E`$, $j=1,2$. Indeed the norm of $F$ is $`Q^{f_0}`$ up to a Laurent unit. No common factor on $`T_{W_+}`$ vanishes identically along $F=0$ by maximality. Dividing out the common $Y$-gcd over $\mathbb Q(X)$ in primitive form thus leaves rows with a common root of degree $`f_0`$ modulo $Q$, and at least one polynomial stays nonzero there. In particular $E\ge1$. This lowers the rank by at least $`f_0`$ as in the cited argument, which uses only the isogeny and its degree.

At a generic point on the $X$-torus the norm of a row from $P$ is at most the sum of the absolute values of the coefficients of $P(T(X),Z)$ as a polynomial in $Z$. Its logarithm is at most

~~~math
                  kD\ln 2+m_Z(P(T(X),Z))
~~~

by the univariate coefficient bounds integrated successively in the other variables. The analogous bound holds for $P'$. Integrating gives at most $kD\ln 2+V$ per row since $T(X)$ is Haar uniform. Hadamard on the minor now gives $fm(F)\le2E(kD\ln2+V)$, proving (4).

Complete a basis of $J$ by a vector of first coordinate $h$ to obtain a basis of $L$. If, up to a Laurent monomial, $F$ depends only on the variable for that last vector, it is the minimal polynomial of $\alpha^{q/h}$ up to a unit. Thus $m(F)\ge b/h$ by the power formula. Equations (3) and (4) would give

~~~math
          b\ll_k D(V+D)h^{1-1/l}
                 \ll D(V+D)q^{1-1/r}
~~~

contrary to (1) for large enough $C$.

Choose the basis of $J$ with lengths $`O_k(\det J)`$ by [the successive minima construction](../2026-12-18/compressing-the-parameters-of-a-system-of-sparse-relations.md#bounding-the-torus). Some variable from this basis occurs in $F$ with positive exponent span at most $`O_k(D\det J)`$, since widths add on multiplication and these basis vectors have first coordinate zero. After removing Laurent monomial factors, the [one-variable bound (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives $`m(F)\gg_k(\ln(2+D\Delta))^{-3}`$. Together with (4) this implies

~~~math
                              \Delta\le B^{O_k(1)}.                   \tag{5}
~~~

Indeed $l\le r$ and a fixed power of the logarithm of $\Delta$ can be absorbed by $\Delta^{1/(2r)}$.

## Extracting the congruences

Identify $J$ with its last $r$ coordinates and let $A$ be a matrix with the chosen basis vectors as rows. All entries and $h$ are bounded by $`B^{O_k(1)}`$. Whenever $A(u,-u')=0$, pairing $(u,-u')$ with the last coordinates of $hs-qw$ for a vector $w\in L$ of first coordinate $h$ gives

~~~math
                 h u\cdot a\equiv h u'\cdot a'\pmod q .              \tag{6}
~~~

Here $hs-qw\in J$. Since $A$ has fewer than $r$ rows, it has a nonzero integer kernel vector of size $`B^{O_k(1)}`$ by minors. Absorbing $h$ into the coefficients proves (2).

For the sharper assertion write $`A=(A_1,A_2)`$ in two blocks. If either block has rank below $k$, a kernel vector by minors and (6) give a bounded homogeneous congruence on the respective tuple. Otherwise each projection from $`T_W`$ to the variables of one witness is surjective, since the vertical block has full column rank and the first coordinate $h$ is nonzero.

Under a surjective monomial map the rational irreducible factors of the pullback of an irreducible Laurent polynomial have the same span of exponent differences as the whole pullback. To see this, Smith normal form reduces the substitution to powers in separate variables with possibly some unused variables. Over a field containing the corresponding roots of unity, coordinate rotations permute the factors. Together with Galois conjugation they act transitively on the absolute factors. Indeed after clearing lowest exponents and normalizing a fixed leading coefficient to one, a proper orbit product would be rational and invariant under the rotations. The scalar from normalization is trivial under each rotation by comparing terms of least exponent zero in that coordinate. The product would therefore descend to a proper factor of the initial polynomial. Separability in characteristic zero, or the same descent for repeated factors, excludes multiplicities. All these factors have identical supports up to translation. Newton polytopes add under multiplication, proving the span assertion.

Project this assertion for the common factor $F$ onto its $J$-coordinates. If $U,U'$ are the rational spans of exponent differences in the two sets of $Z$-variables, then

~~~math
                          A_1U=A_2U'.
~~~

Thus $\dim U=\dim U'=j\ge1$. Choose bases of differences, of size at most $D$ in each coordinate. Solve for the first projected basis in terms of the second by minors, and clear denominators. This gives $j$ vectors $(u,-u')$ in the kernel of $A$ with entries $`B^{O_k(1)}`$ and with each list independent. Use (6). All polynomial bounds in this proof depend only on $k$, so one choice of $C$ suffices.

Finally fix one remaining exceptional tuple as reference. There are at most $`B^{O_k(1)}`$ systems of the resulting size. Each system of rank $j$ has at most $`B^{O_k(1)}q^{k-j}`$ solutions even for composite $q$. Fix the other $k-j$ coordinates and apply the adjugate of a nonsingular $j$-column minor. Its nonzero determinant has magnitude $`B^{O_k(1)}`$, bounding the number of choices for each remaining coordinate. This proves the count.

## One tuple and a common divisor of all its short relations

For a single tuple there is a stronger threshold. With $K=B^{C(k)}$ as above, increasing $C(k)$ if needed, suppose

~~~math
        b\ge K q^{1-1/k},\qquad
        u\cdot a\not\equiv0\pmod q
                 \quad(0<\|u\|_\infty\le K,\ u\in\mathbb Z^k).         \tag{7}
~~~

All witnesses on $a$ have a common rationally irreducible divisor $`P_0`$ vanishing at the given point, if witnesses exist. This divisor is unique up to associates. Indeed take any two irreducible witnesses in the **same** variables. If they are nonassociate, the ambient space again has no common factor. The proof of (3)–(6) applies with $r=k$, $s=(q,a)$ and just one block of columns in $A$. It gives a nonzero homogeneous congruence of size at most $K$, a contradiction. The exponent in (7) comes from $l\le k$. If $\alpha^{-1}$ is conjugate to $\alpha$, simultaneous inversion of all variables preserves the witness condition, so $`P_0`$ is reciprocal up to a Laurent unit.

There is a consequence for **every** nonempty finite mask $I$ in a translate of the rows $e\cdot a\bmod q$, $`e\in\{0,\ldots,D\}^k`$, where $D$ is integral. Set $m=(D+1)^k$ and take $v\ge1$, $V=mv$ in (7). Write positions uniquely as $i=u+e\cdot a+qj$ with common translation $u$ and integral $j$. Identify a coefficient vector with the Laurent polynomial having these coefficients at $T^j Z^e$. Take a sublattice $\Gamma$ of the integral relations at $\alpha$ on $I$ minimizing

~~~math
                      \ln\det\Gamma-v\mathop{\mathrm{rank}}\Gamma .
~~~

If $\Gamma$ is nonzero, **every** vector of $\Gamma$ is divisible by the same $`P_0`$ in the integral Laurent ring.

To see this, let $`W_0`$ be the span of $\Gamma$ over $\mathbb Q(T)$ in the $m$ row coordinates, of dimension $`r_0`$. Every minimal nonempty support in $`W_0`$ spans a line. Apply the [determinant argument for (3)](near-full-entropy-on-a-fixed-number-of-random-residue-classes.md#from-a-relation-lattice-to-one-polynomial) to each such support. Indeed the only required upper bound on the shifted lattice $`\sum_{i=0}^{J-1} T^i\Gamma`$ is log covolume at most $v$ times its rank. This holds since every orthogonal quotient of $\Gamma$ by a primitive sublattice satisfies that bound by minimality. The rank is at most $`r_0J+O(1)`$, and the part on each chosen support has rank at least $J-O(1)$ by projection onto the complement. The cited argument therefore gives on each line an integral relation with log measure at most $`r_0 v\le V`$. These are witnesses, all divisible by $`P_0`$. The lines span $`W_0`$, by eliminating a coordinate with a vector of minimal support inside the current support. Thus $`P_0`$ divides every vector over $\mathbb Q(T)$, and divisibility holds integrally by Gauss's lemma since $`P_0`$ is primitive and involves a $Z$-variable.

In particular, put $`d_i=\deg_{Z_i}P_0`$. Normalize the least $`Z_i`$-exponents of $`P_0`$ to zero, and let $`e_0`$ be its lexicographically largest $Z$-exponent. The leading row of each nonzero multiple in the box lies in

~~~math
                    e_0+\prod_{i=1}^k\{0,\ldots,D-d_i\}.
~~~

This follows by additivity of coordinate extremes and of lexicographic maxima under products. Projection to these rows is injective on $\Gamma$. On masks avoiding these rows, every positive-rank lattice of relations consequently has slope at least $v$.

On all the masks, including those meeting these rows, any positive-rank relation lattice has slope at least

~~~math
            \min\{v,m(P_0)\}\gg
                   \left(\frac{\ln\ln(3D)}{\ln(3D)}\right)^3 .         \tag{8}
~~~

Indeed, if the least slope $\lambda$ on a given mask is below $v$, use a lattice attaining it. This lattice minimizes the displayed objective at threshold $\lambda$ with value zero, so the same divisibility proof applies with the smaller threshold and unchanged $V$. Echelon its integral multipliers of $`P_0`$ by lexicographically increasing leading monomial, using integral basis changes. Each orthogonal residual is $`P_0`$ times a real polynomial with a nonzero integer leading coefficient. By Parseval and iterated Jensen its log norm is at least $`m(P_0)`$. This gives $`\lambda\ge m(P_0)`$. If there is no witness every slope is at least $v$. Otherwise $`P_0`$ cannot be cyclotomic in a monomial, since it has a nonzero restriction along $(q,a)$ vanishing at $\alpha$. After removing Laurent monomial factors, the [one-variable bound (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) in any active $`Z_i`$ gives (8), with an absolute constant after adjusting for bounded $D$.

## A positive rate also on the exceptional tuples

Write $`H_0=\min(1,H(\alpha))`$. The arguments above allow the respective replacements

~~~math
       bH_0^{2k-1}\ge B^{C(k)} \quad\text{in (1)},\qquad
       bH_0^{k-1}\ge B^{C(k)} \quad\text{in (7)}.                      \tag{9}
~~~

Only the case of a factor supported in the last variable used the measure hypothesis. In that case $`m(F)=H(\alpha^{q/h})\ge H_0`$, since the degree loss on raising to a power is at most the exponent. Write $`A=C_kD(V+D)`$ with $`C_k`$ large so that (4) gives $m(F)\le Ah^{-1/l}$. Then $`h\le (A/H_0)^l`$ and $`b\le h m(F)\le A^l/H_0^{l-1}`$. Increasing $C(k)$ in (9) excludes this at $l\le 2k$ or $l\le k$, respectively.

In fact there is a constant $`A_k`$ such that **every** tuple of steps, without any congruence restriction, has the following property whenever

~~~math
                  bH_0^{k-1}\ge(2+D)^{A_k}.
~~~

On any translate of the image of the box $`\{0,\ldots,D\}^k`$ modulo $q$, every positive-rank lattice of relations at $\alpha$ on any finite nonempty subset of positions has log determinant per rank at least

~~~math
                 c_k\left(\frac{\ln\ln(3D)}{\ln(3D)}\right)^3.         \tag{10}
~~~

Here $D$ is integral. In particular a fixed number of arbitrary rows gives a uniform positive bound by taking $D=1$ and using their offsets as steps.

Take $v=1,V=(D+1)^k$ in (7). In the absence of a small homogeneous congruence, (8) and (9) give (10). Otherwise let $`\sum_i u_i a_i=q l`$ with $`0<\max_i|u_i|\le K`$, and change the sign to make $`t=u_j>0`$ for some $j$. Take $\beta^t=\alpha$. Replacing each position by $t$ times that position leaves its reading unchanged at $\beta$. The identity

~~~math
         t\sum_i e_i a_i= ql e_j+\sum_{i\ne j}(t e_i-u_i e_j)a_i
~~~

puts the scaled positions in a translate of a box of dimension $k-1$ and width at most $2KD$ at the same stride. For $k>1$ apply induction, since $H(\beta^q)\ge b/t$ and $`\min(1,H(\beta))\ge H_0/t`$. These losses and the width increase are polynomial in $2+D$ with exponents depending only on $k$. Choose $`A_k`$ after the constant in dimension $k-1$. The function on the right of (10) at a polynomially increased width is comparable from below up to a constant depending only on $k$. For $k=1$ there is just one class after scaling. Its slope is at least $H(\beta^q)\ge b/t\ge1$ by echelon reduction, Parseval and Jensen. This proves (10) in all cases.

For example, take the [minimizer at a fixed prime](whole-blocks-at-every-stride-on-one-prime-cycle.md#single-positions-at-every-minimizing-multiplier) with sufficiently small cost per bit. In the notation there, $`H_0\gg(\ln\ln n/\ln n)^3`$ and $`b\gg\sqrt q\,(\ln\ln n/\ln n)^3`$. Hence for all integers $(\ln n)^{6k+1}\le q\le n$ and $`1\le D\le q^{\eta_k}`$, with $`\eta_k>0`$ sufficiently small, (10) holds for the common lift. The simultaneous transfer at a threshold equal to the smaller of $\ln\sqrt2$ and the right side of (10) gives the same lower bound for the modular cost per position at that threshold. By monotonicity and [the binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), the log number of ordinary subset sums per position is at least the right side of (10) after decreasing $`c_k`$. This includes every exceptional step of the random estimate. The lower bound decays with $D$.
