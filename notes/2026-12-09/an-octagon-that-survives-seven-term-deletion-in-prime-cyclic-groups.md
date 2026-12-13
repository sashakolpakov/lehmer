# An octagon with minimum signed arity ten in prime cyclic groups

Let
\[
 F(X,Y)=1+X+(1+X-X^3)Y+(-X+X^3+X^4)Y^3+(X^3+X^4)Y^4 .
\]
Write \(H=\ln M(F)\) for its logarithmic two-variable Mahler measure. This is entry 39 in Mossinghoff's small bivariate table, with \(M(F)=1.36598505336679\ldots\). For every fixed \(\delta>H/\ln2=0.4499416977\ldots\), at all sufficiently large widths \(m\) the designated split prime has at least \(c_\delta m^3\) high-order multipliers with all of the following properties.

* Their binary support has at most \(2^{\delta m}\) points.
* There is no signed return on nine or fewer sites.
* One indecomposable ten-site return has spacing one.

In characteristic zero the exclusion holds at these same native roots at **every** width. Their minimum signed arity is exactly ten. In particular the list \(\mathcal C_m\) defined using nine-term deletion and spacing one contains \(\gg_\delta m^2\) different irreducible polynomials. For \(H/\ln2<\delta<1/2\), the natural-width prime mean at a single prescribed stride consequently grows at least quadratically in the shorter width. [Mossinghoff, Small Two-Variable Mahler Measures](https://github.com/mossinghoff/Mahler-Measure-Database/blob/main/SmallBivariate.txt) · [Natural-width prime mean](the-prime-mean-at-one-prescribed-binary-splitting-stride.md)

## The torus curve and its pullbacks

The Newton polygon has the eight vertices
\[
 (0,0),(1,0),(3,1),(4,3),(4,4),(3,4),(1,3),(0,1).
\]
The polynomial \(F\) is primitive in \(\mathbb Q[X][Y]\), since the only possible common factor from its constant coefficient is \(1+X\) and \(F(-1,Y)=Y+Y^3\). It is irreducible over \(\mathbb Q\): at \(X=1\) it has full \(Y\)-degree and its monic reduction modulo five is \(Y^4-2Y^3-2Y+1\), coprime to \(Y^{25}-Y\). A reducible quartic must have a factor of degree one or two. The rational smooth point \((0,-1)\) forces absolute irreducibility: if the rationally irreducible curve had multiple geometric components, the rational point would lie on all Galois translates and be singular. At this point \(F(0,Y)=1+Y\) gives local parameter \(X\); likewise \(F(X,0)=1+X\) at \((-1,0)\) gives parameter \(Y\). The valuations of the two coordinate functions there are \((1,0),(0,1)\).

These valuations imply that \(F(\mathbf T^A,\mathbf T^B)\) remains absolutely irreducible on any torus for any two independent integral characters \(A,B\). Over the complex function field of \(F\), a relation \(X^iY^j\in(\mathbb C(F)^\times)^e\) requires \(e\mid i,j\). Kummer theory gives the full degree \(e^2\) for simultaneous \(e\)-th roots. This proves irreducibility under simultaneous powering (the Laurent extension is finite free), and any isogeny of the rank-two torus is dominated by such a powering. Independent extra torus variables preserve irreducibility. [Isogeny argument in the seven-term example](which-squares-of-the-boyd-mossinghoff-roots-survive-deleting-sparse-returns.md#the-lower-bound-for-every-native-arity)

For all but finitely many primitive positive pairs \((k,D)\), no nontorsion root \(z\) of \(F(T^k,T^D)\) has a signed return with at most nine terms. To see this, for each fixed sign pattern of length \(a\le9\) consider \(F(X,Y)\) and \(\sum_{i=1}^a c_i U_i\), on the exponent curve \((T^k,T^D,T^{j_1},\ldots,T^{j_a})\) with distinct \(j_i\). At a component of codimension at least two the rank-one torus theorem puts the exponent curve inside a connected character kernel drawn from a fixed finite list. Recurse there, decreasing dimension. If \(X,Y\) become dependent at a node, there is at most one primitive slope at that node. Otherwise their independent restriction \(F_A\) is irreducible and cannot divide the second form. Indeed, split the Laurent ring into monomial cosets of the subgroup \(\mathbb ZA+\mathbb ZB\). Multiplication by \(F_A\) preserves each coset. After translation each nonempty component of a divisible signed form therefore gives a signed Laurent multiple of \(F(X,Y)\) in two independent variables. Distinct monomials of the second form remain distinct on this subtorus since their exponents on the test curve are distinct. The calculation below gives a lower bound of ten terms in every such component. Thus no common hypersurface occurs at an independent node. The finite recursion proves the assertion, including tests of unrestricted span. [Amoroso, Leroux and Sombra, Theorem 3.1](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

The ten-term relation given by \(F\) itself is indecomposable outside another finite list of slopes. A proper nonempty subsum has Newton polygon inside that of \(F\); divisibility by \(F\) would force the quotient to be constant. By absolute irreducibility and Bézout there are only finitely many common torus points. A nontorsion point \((u,v)=(z^k,z^D)\) of this kind determines the primitive slope uniquely since \(u^D=v^k\). Exclude also the finitely many slopes at which two host exponents coincide. Since the exponents include \(0,k,D\), the signed return has spacing one.

## Why a signed multiple needs ten terms

Write \(G=FQ\) for a nonzero Laurent polynomial with each nonzero coefficient equal to \(1\) or \(-1\). The quotient belongs to \(\mathbb Z[X^{\pm1},Y^{\pm1}]\) whenever divisibility holds over \(\mathbb C\). Indeed division descends to \(\mathbb Q\) by scalar extension, and the primitive polynomial \(F\) satisfies Gauss's lemma. Since \(F(1,1)=6\), the number of terms of \(G\) is even. The Newton polygon of \(G\) is the Minkowski sum of those of \(F\) and \(Q\). It has at least the eight oriented edge directions of \(F\). Thus a multiple with fewer than ten terms must have exactly eight vertices, one signed term at each vertex, and no other terms.

The directions in cyclic order are
\[
 (1,0),(2,1),(1,2),(0,1),(-1,0),(-2,-1),(-1,-2),(0,-1).
\]
Let \(d\) be one of these primitive directions and use integral monomial coordinates \((x,t)\) with tangent exponent along \(d\) and inward height \(\det(d,\cdot)\). Translate the starting vertex of each polynomial's edge to zero. Locally the edge part of \(F\) is a binomial with coefficients of modulus one, having a simple root \(x=\xi\) at \(t=0\). Its branch satisfies
\[
                   x(t)=\xi+ct+O(t^2),\qquad |c|=1.
\]
For the bottom edge this follows from \(F(x,0)=1+x\) and \(F_Y(-1,0)=1\). For the edge from \((1,0)\) to \((3,1)\), choose transverse lattice vector \((-1,0)\). The edge terms become \(1-x\), and the first inward layer consists solely of the original constant term with coefficient one. Interchanging the coordinates and applying reciprocal symmetry about \((2,2)\) cover the other six directions. Changes of tangent orientation or of the transverse basis preserve the modulus of the first correction.

If the corresponding edge of \(G\) has integral length \(l\), its edge part has the form \(u+v x^l\), with \(u,v\in\{1,-1\}\). Evaluation along the same branch gives a constant term of zero. The coefficient of \(t\) coming from the edge then has magnitude \(l\). Only vertices of inward height one can cancel it, contributing at most one each. A convex polygon has at most two vertices on a line. Hence \(l\le2\). For each of the four oblique edges, one adjacent direction has determinant of magnitude three with the current direction. On that side the first adjacent vertex off the edge already has height at least three. Inward heights strictly increase along each boundary chain until its opposite supporting edge, so at most one vertex can occur at height one. The oblique edges all have length one.

Closure of the polygon now forces its horizontal edges to have one common length \(h\), and its vertical edges one common length \(v\), both in \(\{1,2\}\). The edge roots of \(F\), read in the displayed order, are \((-1,1,1,-1,-1,1,1,-1)\). After the first vertex coefficient is normalized to one, every subsequent coefficient is forced by \(u_{i+1}=-u_i\xi_i^{-l_i}\). Translate its first vertex to \((0,0)\). The following check excludes the four candidates in one prime field. At \((X,Y)=(2,2)\) in \(\mathbb F_7\), \(F(2,2)=0\).

| \((h,v)\) | \((1,1)\) | \((1,2)\) | \((2,1)\) | \((2,2)\) |
|---|---:|---:|---:|---:|
| \(G(2,2)\bmod 7\) | 2 | 5 | 5 | 2 |

All four evaluations are nonzero. This proves the lower bound of ten. The polynomial \(F\) itself attains it.

## The binary support upper bound

For each \(\delta\ln2>H\) take \(U=K^2\) with \(K\) sufficiently large and then fixed. The number of distinct binary endpoints on \([0,U)\times[0,K)\) in the Laurent quotient by \(F\) has logarithm at most \((H+o(1))UK\) as \(K\to\infty\).

Here are the details for this quartic. Its \(Y\)-leading coefficient is \(A=X^3(1+X)\). Put \(V=AY\), which satisfies a monic quartic over \(\mathbb Z[X]\). Multiply the tape by \(A^{K-1}\); after reducing the powers of \(V\), its four coefficients in \(1,V,V^2,V^3\) have \(X\)-support in \([0,U+CK)\), with absolute \(C\), by iterating the fixed quartic recurrence. At a primitive odd prime-order root of unity \(\xi\) of order \(M\), choose \(M-1\ge U+CK\) with \(M/U\to1\) by the prime number theorem. Equality of the specialized tapes forces equality of the four coefficients, since each has degree below \(\deg\Phi_M\). This preserves all differences of the original rectangle: \(A(\xi)\) is a unit, and \(F\) is primitive so the equality over \(\mathbb Q(X)\) descends to the Laurent quotient.

The four \(Y\)-roots at each conjugate of \(\xi\) are distinct for all large \(M\) by the fixed nonzero discriminant. In the integral basis of the free order given by \(X^iY^j\), \(0\le i<M-1,\ 0\le j<4\), the evaluation determinant has modulus at least \(|\operatorname{disc}\Phi_M|^2=M^{2(M-2)}\). The four cyclotomic evaluation matrices give this factor and the remaining block Vandermondes have squared product the absolute norm of a nonzero algebraic integer (the specialized quartic is monic after division by \(A(\xi)\)). Add the unit basis cube to the zonotope generated by the rectangle. Its volume bounds the count of endpoints. With \(l=4(M-1)\), each \(l\)-column minor in the power basis has absolute value at most
\[
 \frac{l^{l/2}}{M^{2(M-2)}}
 \prod_{\Phi_M(\xi')=0}\prod_{F(\xi',y)=0}\max(1,|y|)^{K-1}
\]
by rowwise Hadamard after evaluation, including the basis columns. There are at most \(\binom{UK+l}{l}\) such minors. Their combined overhead in the logarithm is \(O(M\ln(2K))\). In the logarithm of the displayed product, the leading coefficient corrections \(\ln|A(\xi')|\) sum to zero by the unit norm. The normalized sum of \(\ln M_Y(F(\xi',Y))\) tends to \(H\) by continuity of Mahler measure in the coefficients, including at \(-1\) where the fiber is nonzero. This gives the rectangle bound.

Take coprime \(k,D\) odd with \(D/4\le k\le D/3\), \(c m\le D\le2c m\), where \(c=c_\delta>0\) is sufficiently small. The columns with bases \(T^k,T^D\) in the first \(m\) sites contain a disjoint packing by translates of the \(U\)-by-\(K\) rectangle, with uncovered fraction \(O(U/D+(U+K)D/m)\). To verify this, label each residue mod \(D\) by \(ik\bmod D\), \(0\le i<D\). Group the \(i\)'s into complete consecutive groups of \(U\). In a group starting at \(a\), use the lifts \((ak\bmod D)+jk\), \(0\le j<U\). They differ from the least residue representatives by at most \(U\) vertical steps. Consecutive common blocks of \(K\) vertical steps cover all but \(O(U+K)\) entries per column. The ungrouped residues cost \(O(U/D)\) of the sites. Multiplying the rectangle bounds and allowing a free bit at every uncovered site proves \(\ln|S_m(z)|\le\delta m\ln2\) at every root of the specialized host.

## Counting roots and labels

For these odd parameters the specialization has value \(F(-1,-1)=-2\) at \(T=-1\) and its largest exponent \(4D+4k\) is even with coefficient one. It has a real root less than \(-1\). Every exterior root satisfies \(|z|^k\le9\) since its highest term is separated by at least \(k\) from the other nine terms. The host is monic with constant one. By Dimitrov's house bound the irreducible factor of the selected root has degree \(\gg k\gg_\delta m\). Take \(c\) small enough that \(4D+4k+1\le m\), so its indecomposable witness fits the observed width. [Dimitrov's theorem](https://arxiv.org/abs/1912.12545)

There are \(\gg_\delta m^2\) admissible pairs, by Möbius inversion for coprime odd integers in a fixed proportional subrectangle of this region. The finitely many exclusions above do not affect the estimate. For any selected algebraic root \(z\), normalizing the host relation by moving the constant to the other side gives a nondegenerate nine-variable unit equation in \(\langle z\rangle^9\). Its number of solutions is absolutely bounded by the unit-equation theorem, and the labeled coordinates include \(z^k,z^D\), which determine \(k,D\). Each irreducible factor can therefore be selected by at most an absolute number of pairs. This gives \(\gg_\delta m^2\) distinct irreducible labels, all of degree \(\gg_\delta m\), with the required support, arity and spacing. Their roots reduce distinctly with the entire binary partition at the designated prime. [Quantitative unit-equation theorem, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

For \(H/\ln2<\delta<1/2\), (1) of the prescribed-stride theorem now gives mean at least \(c_\delta m^2\) at natural width \(n=bm\) with \(m\ln(2m)=o(\ln n)\), also for the unweighted count on primes where \(b\) is invertible modulo \(p-1\). At least \(c'_\delta/m\) of all primes in each such dyad carry that many surviving multipliers there, after decreasing the constant. Indeed choose a sublist of \(\asymp_\delta m^2\) selected polynomials. The same pointwise transfer and prime-ideal mean apply to this sublist; their total prime-field root count is always \(O_\delta(m^3)\). Splitting the mean according to whether it reaches half its lower bound proves the assertion. This supplies a lower obstruction to a uniform prime-field upper bound after nine-term deletion; the boundedness criterion at a smaller positive threshold remains open.

## How often the family occurs at ordinary primes

In the preceding first-moment range the fraction of primes with at least \(c_\delta m^2\) surviving marks is in fact \(\gg_\delta 1/L(m)\). Here and below one can restrict to \(p\not\equiv1\bmod b\) and use a unique physical multiplier \(y\) per \(z=y^b\). Here \(L(t)=(\ln(3t))^{26}/(\ln\ln(9t))^{22}\). We prove the bound for a sublist \(\mathcal O_m\) of \(L_m\asymp_\delta m^2\) of the constructed irreducibles.

Fix one polynomial \(P\) in the sublist with degree \(d\). Its Mahler measure is at most \(\sqrt{10}\) by the circle \(L^2\) bound on its ten-term host. The selected root \(z\) is real, and every power generates the same number field. For any \(j\ge1\) let \(E=\mathbb Q(z^j)\) and \(a=[\mathbb Q(z):E]\). The relative norm of \(z\) is \(z^a\) times a root of unity because the \(E\)-conjugates have common \(j\)-th power. This root of unity is real, so \(z^a\in E\). The minimal polynomial of \(z\) over \(E\) is therefore \(T^a-z^a\) by its degree. The \(a\) residue lanes are linearly independent over \(E\). Its indecomposable spacing-one host forces \(a=1\). In particular distinct conjugates cannot have a torsion ratio. If two conjugates are multiplicatively dependent, equality of their positive heights puts the second in one of the torsion classes of the first or its inverse. Each of these classes contains at most one conjugate. There are \(O(d)\) such ordered pairs, and each of their Galois orbits has size at least \(d\).

For independent conjugates \(z,w\), let \(D=[\mathbb Q(z,w):\mathbb Q]\le d^2\). There is a rational plane curve of degree at most \(2\sqrt D\) through \((z,w)\), by linear dependence of its monomials over \(\mathbb Q\). Select a \(\mathbb Q\)-irreducible component containing the point, of degree \(\omega\). Multiplicative independence rules out a torsion curve. Pontreau's Theorem 2 gives
\[
 \frac{\ln 10}{d}\ \ge\ h(1:z:w)\
 \gg\frac{(\ln\ln\omega')^{11}}{\omega(\ln\omega')^{13}},
 \qquad \omega'=\max(16,\omega).
\]
The upper bound follows from \(h(z)+h(w)=2\ln M(P)/d\). For large \(d\) the lower bound first gives \(\omega>d^{1/2}\), using \(\omega\le2d\). Thus \(\ln\ln\omega'\asymp\ln\ln(9d)\). Using \(\omega\le2\sqrt D\) once more gives \(D\gg d^2/L(d)\). Counting disjoint orbits among the \(d^2\) ordered pairs yields \(O(L(d))\) orbits altogether. [Pontreau, Theorem 2 and inequality (1)](https://arxiv.org/pdf/math/0509190#page=3)

For any two polynomials in the sublist the number of orbits on their root pairs is likewise \(O(L(m))\). Average their product of fixed-point counts over the common finite Galois group and apply Cauchy–Schwarz to the two individual orbit estimates. The prime-mean moment proof therefore gives \(\mathbb E R_p^2\ll L_m^2 L(m)\) for the total root count \(R_p\). Only an upper bound is needed here. In the full first-moment range the tuple fields have degrees at most \(m^2\) and log discriminants \(O(m^2\ln(2m))\). The prime-ideal estimate of Thorner–Zaman applies with uniform error \(O(n^{-2})\) per orbit because \(m^2(\ln(2m))^2=o(n)\). For the trivial extension the exceptional term, when present, is minus an increasing function at the two dyad endpoints and can only decrease the interval's main term. Since the observed count is bounded by \(R_p\) at each prime and has mean \(L_m+o(1)\), its second-moment inequality proves the asserted frequency.

## Positive scattering mass from individually vanishing contributions

Take \(H/\ln2<\delta<1/2\), let \(m\to\infty\) in the prime-mean range and keep this same sublist. For a native root of \(P\), let \(u_m(P)\) be the probability that two independent, uniform binary words of length \(m\) have the same sum. Put \(E_m(P)=-\ln u_m(P)\). At every label
\[
            \kappa_\delta m\ln2\ \le\ E_m(P)\ \le\ \delta m\ln2 .
\]
Indeed the first \(d\ge\kappa_\delta m\) powers are rationally independent. Conditioning on the remaining bits shows that every endpoint has probability at most \(2^{-d}\). The support bound gives the other inequality by Cauchy–Schwarz.

At a prime of the dyad with \(p\not\equiv1\bmod b\), keep each multiplier \(y\) counted by the exact stride theorem with \(P(y^b)=0\) for a label in the sublist. At other primes set the sum below to zero. In the punctured transition matrix of \(v\mapsto yv+B-B'\) for independent fair bits, omit the Perron eigenvalue and take the remaining eigenvalues of modulus above \(1/2\), including their algebraic multiplicities. The signed signal at the Abel boundary is
\[
 A_n(y)=-\tfrac12\sum_\lambda\ln\left|\frac{1+\lambda^n}{1-\lambda^n}\right|.
\]
It is equivalently a weighted integral of the difference between the eigenvalue counts in two opposite angular sectors, taken over all radii above the cutoff. The Abel estimate gives \(\ln A_n(y)=\ln u_n(y)+O(\ln n)\) uniformly at these marks. Indeed \(u_n(y)\ge 2^{-\delta n}\), and their order exceeds \(\sqrt p\). Lane splitting and exact reduction at \(m\) give \(u_n(y)=u_m(P)^b\), so \(0<A_n(y)<1\) for all sufficiently large widths. [Annular counting formula and Abel boundary estimate, (4) and (6)](opposite-angular-sectors-in-the-abel-determinant-of-the-punctured-affine-walk.md)

The following integral is over a real spectral exponent \(s\) after taking the Abel boundary:
\[
 W_{p,m}(y)=\int_0^\infty s\, A_n(y)^{s/b}\,ds
           =\frac{b^2}{(\ln A_n(y))^2}
           =\frac{1+O_\delta(\ln n/n)}{E_m(P)^2}.
\]
In particular each weight is \(O_\delta(m^{-2})\), uniformly in the prime, the multiplier and the sublist. The sublist version of the prescribed-stride prime mean, with its uniform exceptional-set bound, now gives
\[
              \mathbb E_n\sum_y W_{p,m}(y)
                  =\sum_{P\in\mathcal O_m} E_m(P)^{-2}+o(1).
\]
For example one can first take the uniform relative approximation above, and then compare the count at each root with its prime-field occurrence. The exceptional frequency is \(O(n^{-c})\) and the deterministic total weight there is \(O_\delta(m)\). Each degree-one prime-ideal mean is \(1+O(n^{-2})\), and the displayed native sum is bounded. Its lower and upper limits lie between positive finite constants because \(L_m\asymp_\delta m^2\).

This gives the same phenomenon at individual primes. At least a fraction \(\gg_\delta 1/L(m)\) carry at least \(c_\delta m^2\) eligible multipliers. Keeping any \(\lfloor c_\delta m^2\rfloor\) of them there gives a positive upper and lower bound independent of \(m\). If a limit is desired, fix a sufficiently small \(\tau>0\), order the available labels deterministically, and truncate the **native** sublist as soon as its total weight reaches \(\tau\). The overshoot is \(O_\delta(m^{-2})\), so the corresponding prime mean tends to \(\tau\) along the full sequence. The untrimmed calculation gives a two-sided mass bound without choosing a target. This result concerns the specified family at \(\delta>H/\ln2\). The conjecture requires control of all eligible multipliers at some positive threshold that may be smaller.

At the smaller thresholds the whole octagon family satisfies a positive exponential binary bound at every width. The height and the distribution of conjugates give an asymptotic lower exponent of at least 0.04318 for every nontorsion factor in the indicated wedge. [Uniform gap for the entire family](a-mahler-gap-from-the-end-spacing-of-a-binary-return.md)
