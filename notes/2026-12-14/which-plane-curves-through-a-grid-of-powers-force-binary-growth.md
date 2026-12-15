# Which plane curves through a grid of powers force binary growth?

At an odd prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $`W=\{1,x,\ldots,x^{a-1}\}`$ for a multiplier of order at least $n$. Let $Y_a(x)$ count the distinct binary subset sums of $W$. The following criterion tests points of the Cartesian square $W^2$. All curve coefficients may be chosen after seeing $p$ and $x$.

Take a geometrically irreducible Laurent polynomial $F(U,V)$ over $\mathbb F_p$ with exponent support $E$ and two-dimensional Newton polygon $\Delta=\mathop{\rm conv}(E)$. Assume $E$ fits in a translate of $[0,a^2]^2$. Use the ordinary Euclidean area with the unit lattice square of area one and define

~~~math
 m(\Delta)=\mathop{\rm area}(\Delta-\Delta)-2\mathop{\rm area}(\Delta).
~~~

If $E$ is not a translate of $-E$, then at every sufficiently large prime

~~~math
 \#\{(u,v)\in W^2:F(u,v)=0\}>m(\Delta)
 \quad\Longrightarrow\quad Y_a(x)>2^{0.40361289a}.
~~~

This allows an asymmetric pattern of interior terms even in a centrally symmetric polygon. Thus, for the existence of a uniform positive exponent, it suffices to test rows on which every such curve obeys the mixed-area bound. This restriction also preserves each prescribed binary exponent up to $0.40361289$ bits per site. For example a triangle of area $A$ gives threshold $4A$, since its difference polygon has area $6A$. Thus a nondegenerate affine line with all three coefficients nonzero needs three points, and the graph of a polynomial with nonzero constant term and degree $D\ge1$ needs $2D+1$. This extends the interpolation test for polynomial graphs to implicit curves and the full natural short row at every prime. [Previous polynomial-graph and three-point tests](../2026-12-09/how-long-ratios-of-power-differences-identify-their-exponents-at-a-slow-multiplier.md)

## Which minors survive inversion

If the binary words all have distinct values the conclusion follows immediately. Otherwise the original word has a nontorsion algebraic unit lift $\alpha$ with the same binary equality partition. Its minimal polynomial $P$ vanishes at $x$ modulo $p$, its degree satisfies $d<a$, and $H=\log M(P)\le (\log a)/2$. For a nonreciprocal $P$, the established native fair-word collision probability bound and Cauchy–Schwarz already give $Y_a(x)>2^{0.40361289a}$. For a reciprocal $P$, the field $\mathbb Q(\alpha)$ has an automorphism $\iota$ sending $\alpha$ to $\alpha^{-1}$. [Short-width transfer and norm bounds](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint) · [Native nonreciprocal estimate at every width](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md)

Let $Z$ be any subset of pairs of grid indices $(i,j)$ and translate $E$ into $[0,D]^2$. Its matrix $M_Z(T)$ has rows indexed by $Z$, columns indexed by $(u,v)\in E$, and entries $T^{iu+jv}$. The translation only scales the rows by units at $x$ and at $\alpha$. Each $r$-rowed square minor is a polynomial in $T$ of degree at most $2Dr(a-1)$ and coefficient one-norm at most $r!$. If it is nonzero at $\alpha$, its algebraic norm there has logarithmic absolute value at most

~~~math
                       d\log(r!)+2Dr(a-1)H .
~~~

The same estimate applies to the reversed minor after clearing a monomial. For $D\le a^2$ and $r\le(D+1)^2$ the bound is polynomial in $a$, whereas $\log p$ grows exponentially in $a$. Thus a minor vanishes at $x$ exactly when it vanishes at $\alpha$. By $\iota$ and reduction, its vanishing is equivalent to vanishing at $x^{-1}$. This holds uniformly over all row and column choices without any count of possible matrices. The argument also applies on the longer power grid of length $L$ in place of $a$ whenever the displayed norm bound with $L-1$ in place of $a-1$ is strictly below $\log p$ for all needed minors.

Use for $Z$ all visits to $F=0$. Its nonzero coefficient vector lies in the kernel of $M_Z(x)$. Equality of the ranks gives a nonzero kernel vector for $M_Z(x^{-1})$. Equivalently some Laurent polynomial $G$ supported in $-E$ vanishes at the same points of $W^2$. If $F$ does not divide $G$, absolute irreducibility makes all their common torus points isolated. The Bernstein–Kushnirenko upper bound and monotonicity under polygon inclusion limit their number to $m(\Delta)$, in every characteristic. [Trung and Verma, Theorem 3.1](https://arxiv.org/pdf/math/0504178#page=16)

If $F$ divides $G$, the Newton polygon of $G$ is the Minkowski sum of $\Delta$ and the polygon of its cofactor. Any nontrivial segment summand would strictly increase area: summing a plane polygon with a nonzero segment adds the segment length times its positive transverse width. Since the polygon of $G$ lies in $-\Delta$ of the same area, the cofactor is a single monomial up to scalar. Consequently a translate of $E$ is contained in $-E$ and has the same cardinality, so they coincide. This proves the criterion.

## What the coefficients of a symmetric support must satisfy

Suppose now $E=h-E$ for a lattice vector $h$, and write $c_e$ for the nonzero coefficients. On this support the threshold is $m(\Delta)=2\mathop{\rm area}(\Delta)$. Assume there are strictly more grid visits than this. Write $`c^{\rm rev}_e=c_{h-e}`$. Fix $B>0$ and let $Q$ be any homogeneous integral polynomial in the coefficient coordinates of degree at most $a^2$ and coefficient one-norm at most $p^{B/a}$. For all sufficiently large primes the following test, including coefficients of $F$ with no size restriction, is sufficient:

~~~math
 Q(c)=0 \pmod p,\quad Q(c^{\rm rev})\ne0\pmod p
 \quad\Longrightarrow\quad
 \frac{\log_2Y_a(x)}{a}\ge
 \min\!\left(0.40361289,\frac1{2B}\right).
~~~

Indeed, the evaluation matrix over the prime field has kernel dimension exactly one. Any second independent kernel vector gives a polynomial supported in $E$ vanishing at all visits. Bernstein's bound with $\Delta$ twice forces divisibility by $F$; the equal-area argument then forces a scalar multiple, since a nonzero translation cannot carry $\Delta$ into itself. Put $s=|E|$. Take $s-1$ independent rows and their signed maximal minors $D_e(T)$, which give homogeneous coordinates of $c$ at $T=x$. At $T=x^{-1}$ the same rows are independent, and column reflection with row rescaling shows that the cofactors give the coordinates of $c^{\rm rev}$. This last fact holds even if the observed coefficients have no small integer representatives.

For a reciprocal lift with $d<a/(2B)$, the polynomial $Q((D_e(T))_e)$ has degree at most $2a^2 D s(a-1)$; its logarithmic one-norm is at most $(B/a)\log p+a^2\log(s!)$. The logarithmic norm of a nonzero evaluation at $\alpha$ is at most $(Bd/a)\log p+o(\log p)<\log p$. Thus the first equality lifts, and applying $\iota$ and reducing gives the reversed equality, a contradiction. Homogeneity makes the test independent of the chosen scale of the coefficient vector. For $d\ge a/(2B)$ the first $d$ powers have distinct binary sums in the power basis, giving the second lower bound through the native transfer. The nonreciprocal and collision-free cases give the first bound as above. For relations with coefficient one-norm bounded by $p^{1/a}$, the full exponent $0.40361289$ therefore applies.

For example a bilinear curve $A+BU+CV+DUV=0$ with $ABCD\ne0$ and $AD\ne BC$ has centrally symmetric support and threshold two. Three visits force the stated exponent whenever $A=B$ and $D\ne C$. In fact irreducibility already excludes $A=B$ and $D=C$ together. The same conclusion follows if $A/D$ has a rational representative $u/v$ modulo $p$ with $|u|+|v|\le p^{1/a}$ and $u/v\not\equiv\pm1\bmod p$. Reversal would force $D/A=u/v$ as well. Other coefficients can have arbitrary size. For a genuine reciprocal lift, the theorem tests every low-height homogeneous relation amongst the coefficients against its reflection simultaneously.

## A test on the ordinary binary endpoints themselves

For each polynomial $w$ with binary coefficients on the original $a$ sites, form the pair $(w(x),w(x^{-1}))$. Both coordinates are ordinary endpoints, the second divided by $x^{a-1}$ after reversing the word. Let $\mathcal B$ be the set of these ordered pairs. A single nonconstant polynomial of degree $2\le t\le a^2$ that agrees with the second coordinate on more than $t^2$ distinct first coordinates from $\mathcal B$ implies $Y_a(x)>2^{0.40361289a}$ at every sufficiently large eligible prime. A rational function of degree $t$ has the same implication above $t^2+1$ matches where it is defined. The maps may be chosen over the prime field after inspecting all the words.

Here the automorphism of a reciprocal lift swaps the two coordinates of every word. More generally put $`\Delta^{\top}=\{(v,u):(u,v)\in\Delta\}`$ and write $E^{\top}$ for the transposed support. For a geometrically irreducible curve with $E$ fitting in a translate of $[0,a^2]^2$ and no translate of $E$ equal to $E^{\top}$, the new threshold for distinct pairs in $\mathcal B$ with both coordinates nonzero is

~~~math
      \mathop{\rm area}(\Delta+\Delta^{\top})-2\mathop{\rm area}(\Delta).
~~~

Indeed, use the same evaluation matrices on the chosen word pairs. After translating $E$ into the positive box and multiplying each row at $T$ by $T^{D(a-1)}$, its entries are integral polynomials of degree at most $2D(a-1)$ and coefficient one-norm at most $a^{2D}$. A minor of size $r$ has degree at most $2Dr(a-1)$ and length at most $r!a^{2Dr}$. The logarithmic norm bound is still polynomial in $a$, simultaneously over all word choices. Thus every minor has the same vanishing at $x$ and at $x^{-1}$ for a reciprocal lift. Substitution of $T^{-1}$ now swaps the coordinates. The kernel over the prime field gives a second curve supported in $E^{\top}$ through the matched points. The equal-area and mixed-area arguments apply as before. This also transfers the low-height homogeneous coefficient tests, with the permutation now given by transposition up to the translating monomial when the support has that symmetry. A rational graph defined by numerator and denominator of coprime degree at most $t$, with rational-map degree $t\ge2$, has horizontal width $t$ and vertical width one after clearing its denominator. The mixed area of the two enclosing rectangles is $t^2+1$. In fact the rational-graph bound includes zero coordinates: interpolation gives $vQ(u)-P(u)$ and $uS(v)-R(v)$ vanishing on the same matches on the affine plane, with coprime $P,Q$ and polynomial degrees at most $t$ in either numerator and denominator of the prospective map.

For detail on these last graph bounds, use the columns of all monomials $U^i$ and $U^i V$ for $0\le i\le t$ for the rational case. The kernel after swapping coordinates gives some nonzero pair $(S,R)$ of degrees at most $t$ with $uS(v)-R(v)=0$ on all matches. Substitute $v=P(u)/Q(u)$ and clear $Q(u)^t$. This gives a polynomial of degree at most $t^2+1$. It is nonzero: if $S=0$ then $R(P/Q)$ is nonzero, and if $S\ne0$ a rational identity would give $(R/S)\circ(P/Q)=U$, impossible by multiplicativity of the degrees of nonconstant maps of the projective line. This reasoning permits $R,S$ to have common factors. For a polynomial map $v=f(u)$ use just the columns $1,U,\ldots,U^t,V$. The swapped kernel gives $cu-g(v)=0$ with $\deg g\le t$. Substituting $f$ gives a nonzero polynomial of degree at most $t^2$: if $c=0$ then $g(f)$ is nonzero, and if $c\ne0$ its identical vanishing would force $`\deg g\,\deg f=1`$. These affine arguments include points at zero.

The exponent for either the asymmetric-support test or the symmetric bilinear test cannot be increased above $\log_2\vartheta=0.40568523\ldots$ uniformly, where $\vartheta$ is the real root of $T^3-T-1$. The three grid points $(1,\vartheta^3),(\vartheta,\vartheta^2),(\vartheta^2,1)$ lie on $V=-\vartheta^2 U+\vartheta^5$, and their reductions remain distinct at all sufficiently large eligible prime roots. The same unit gives a genuinely bilinear example with $A=B=1$, $C=\vartheta^2-2\vartheta-1$ and $D=2\vartheta-\vartheta^2-1$. Its three visits are $(1,1),(\vartheta^2,\vartheta),(\vartheta^7,\vartheta^4)$. Substitution modulo $T^3-T-1$ verifies all three, and $D-C=2\vartheta(2-\vartheta)\ne0$ verifies geometric irreducibility. These properties persist outside the finitely many prime divisors of the relevant nonzero norms. There are arbitrarily large such prime roots by the fixed-field splitting and order sieve. Their native binary support is at most a constant times $\vartheta^a$ by separation using the two contracting conjugates. A uniform exponential bound for rows that meet none of the criteria above remains open. [Plastic example, native count and prime reductions](../2026-12-09/how-long-ratios-of-power-differences-identify-their-exponents-at-a-slow-multiplier.md#a-numerical-binary-growth-exponent-from-one-three-point-match)
