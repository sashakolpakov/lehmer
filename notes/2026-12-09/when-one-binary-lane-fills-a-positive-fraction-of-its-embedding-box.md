# When one binary lane fills a positive fraction of its embedding box

Let \(g\) be a nontorsion algebraic unit, \(K=\mathbb Q(g)\), \(s=\ln M(g)\), and \(u\) the number of its conjugates of modulus one, counting a complex pair twice. Write \(A_m=S_m(g)\) for the ordinary binary words of width \(m\), and put \(V_m=e^{ms}(1+m)^u\). For any fixed nonzero algebraic integer \(a\in K\), set \(K_m=|A_m+aA_m|/|A_m|\). There is an integer \(L\) depending only on the minimal polynomial of \(g\) for which, at every width,
\[
 c_g (V_m/|A_m|)^{1/L}\le K_m\le C_{a,g} V_m/|A_m|.                       \tag{1}
\]
In particular, along any chosen sequence of widths the ratios are bounded if and only if \(|A_m|\) occupies a positive fraction of \(V_m\) there. This criterion concerns just one binary lane and applies to all signatures.

If \(h=\lim_m m^{-1}\ln|A_m|\), the exponential rate \(f=\lim_m m^{-1}\ln K_m\) also exists and satisfies
\[
                           (s-h)/L\le f\le s-h .                         \tag{2}
\]
When \(h=s\), one has \(K_m\le C_{a,g}(1+m)^u\) for every \(m\). When \(h<s\), the ratio grows exponentially. For a hyperbolic unit, meaning \(u=0\), the two alternatives are a bounded ratio at every width or exponential growth at every sufficiently large width.

## A bounded-digit box on the same consecutive positions

Let \(O=\mathbb Z[g]\), let \(D\) be the monic minimal polynomial of degree \(d\), and put \(J=\lceil 1+\lVert D\rVert_1/2\rceil\), \(L=2J\). Using the real Minkowski embedding \(\iota\) with real and imaginary parts at the complex places, let \(Z_m\) consist of \(\sum_{j<m} t_j\iota(g^j)\) for \(0\le t_j\le1\). Write \(B_m\) for the matrix with those columns. Its real \(d\)-dimensional volume is
\[
              \operatorname{vol}Z_m=\sum_{|I|=d}|\det B_{m,I}|.
\]
This identity follows by adding one segment at a time: the volume increment equals its length times the volume of the orthogonal projection onto its perpendicular hyperplane, followed by induction on dimension and segment count. By Cauchy–Binet the sum of the squared minors is \(\det(B_m B_m^{\mathsf T})\asymp_g e^{2ms}(1+m)^u\) for \(m\ge d\). For this estimate normalize the expanding embedding rows by \(z^{-(m-1)}\) and the neutral ones by \(m^{-1/2}\). The normalized Gram matrix converges to a positive definite matrix, from the distinct geometric progressions on either end and orthogonality of the distinct neutral phases. Passing to real and imaginary parts just changes a fixed determinant factor. Every absolute minor is \(O_g(e^{ms})\) by bounding the Leibniz expansion in full complex embeddings row by row. Consequently \(\operatorname{vol} Z_m\gg_g V_m\). [Full Gram determinant and proof of positive definiteness](the-slopes-of-two-binary-lane-relations-at-small-measure.md#the-full-covolume-including-neutral-conjugates)

For \(m\ge d\) the first \(d\) columns give a lattice basis of \(\iota O\). Subtracting the fractional parts of these basis coordinates from any point of \(Z_m\) puts it in \(\iota O\cap (Z_m-Z_m)\). Partition into fundamental cells. Since each has fixed volume, there are \(\gg_g V_m\) such lattice points. For each point \(y\) in this intersection take a real coefficient polynomial \(X\) of width \(m\) and coefficient absolute values at most one giving \(y\), and an integral polynomial \(P\) of width \(d\) representing it. Then \(X-P=DQ\) over the reals, since it vanishes at all embeddings. Round the coefficients of \(Q\) to nearest integers to obtain \(Q'\). The word \(P+DQ'\) has width at most \(m\), represents the same point, and differs from \(X\) coefficientwise by at most \(\lVert D\rVert_1/2\). Thus its digits are in \([-J,J]\). Translating the whole word alphabet by \(J\) proves
\[
                              |L A_m|\gg_g V_m.                          \tag{3}
\]
Here \(L A_m\) is the sum of \(L\) copies of the binary support, equivalently the alphabet \(0,\ldots,L\) on the original positions. No enlarged digit is assumed available in \(A_m\). All these bounded-digit points, and all elements of \(A_m+aA_m\), lie in a box whose radii at expanding, contracting and neutral conjugates are respectively \(O_{a,g}(|\sigma(g)|^m)\), \(O_{a,g}(1)\) and \(O_{a,g}(1+m)\). Thickening by a fundamental cell of the integer lattice bounds their cardinalities above by \(O_{a,g}(V_m)\). Decreasing the lower constant covers \(m<d\).

Plünnecke's inequality with base \(aA_m\) and summand \(A_m\) gives \(|L A_m|\le K_m^L |A_m|\). Together with (3) and the mixed box bound this proves (1). Both the single and mixed cardinalities are submultiplicative under concatenation. Their log rates exist, and in particular \(|A_m|\ge e^{mh}\) at each width. Taking rates in (1) proves (2) and the polynomial alternative.

## What the prime-field ratios measure

Under reduction at a degree-one prime of residue characteristic \(p\), take \(a\) with nonzero reduction and denote images by a bar. Formula (1) holds with \(V_m\) replaced by \(\min(p,V_m)\), and with the prime support and ratio on both sides, uniformly in \(p,m\) at this fixed source. Indeed, native elements of \(L A_m\) in one reduction fiber differ by elements of absolute norm at least \(p\). After dividing each real or complex embedding coordinate by its corresponding box radius, the normalized distance of two such points is \(\gg_g(p/V_m)^{1/d}\), using the norm product and counting the complex moduli twice. Packing in this fixed-dimensional bounded box bounds every fiber by \(O_g(1+V_m/p)\). Therefore \(|\overline{L A_m}|\gg_g\min(p,V_m)\); apply Plünnecke and the evident upper bounds on the mixed set.

For the fixed-stride test \(L_r\) with \(r\ge5\) and prime order threshold \(>p^{1/3}\), the individual-prime inverse and (1) give the following exact criterion:
\[
 L_r<\infty\quad\Longleftrightarrow\quad
 \exists\alpha\in\mathcal U_r:\ 
 \limsup_{m\to\infty}
 \frac{|S_m(\alpha^r)|}{M(\alpha)^{rm}(1+m)^{u(\alpha)}}>0 ,
\]
where \(\mathcal U_r\) consists of nontorsion units \(\alpha\) satisfying \(M(\alpha)\le2^{1/r}\) and \(\mathbb Q(\alpha^r)=\mathbb Q(\alpha)\). That field equality preserves the list of conjugates under powering, including the neutral count. This characterization implies that finite \(L_r\) forces finite \(L_q\) for every divisor \(q\mid r\) with \(q\ge5\). Indeed the same unit belongs to \(\mathcal U_q\). At width \((r/q)m\), the \(q\)-stride lane contains the \(r\)-stride lane at width \(m\), and the two volume terms differ by bounded factors. Thus any single fixed stride giving divergent ratios forces divergence at all its multiples. In the hyperbolic case every source satisfying the displayed positive limsup satisfies the positive lower bound at all widths, by (2). [Fixed-source attainment at the prime-field minimum, (6)](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md#an-unconditional-expansion-factor)

There is a criterion using only expanding coordinates, with a factor of six in the stride. Write \(P_r\) for the existence of a unit in \(\mathcal U_r\) whose binary inverse-power attractor on the expanding embeddings of \(\alpha^r\) has positive Lebesgue measure. Then
\[
                    P_{6r}\ \Longrightarrow\ L_r<\infty\
                                \Longrightarrow\ P_r .                    \tag{4}
\]
For the second implication, at the widths given by the preceding criterion there are \(\gg_g V_m\) native words with distinct endpoints at \(g=\alpha^r\). Any unit ball of expanding coordinates contains only \(O_g((1+m)^u)\) such points, by packing in the full lattice with bounded contracting coordinates and the neutral coordinates of size \(O_g(m)\). Select \(\gg_g e^{ms}\) points separated by more than two in the expanding space. Applying the inverse expanding map to the \(m\)-th power to their disjoint unit balls forces positive volume of its compact binary attractor, as detailed below.

Conversely take a witness for \(P_{6r}\) and write \(T\) for multiplication by \(g=\alpha^r\) on the expanding coordinates. All intermediate power fields agree. On the expanding coordinates the binary inverse-power attractor for \(T^3\) is \(U_6+T^3 U_6\), where \(U_6\) is the attractor for \(T^6\); split its digits into the even and odd positions. Both terms have positive Lebesgue measure, so their sum has interior: the convolution of their indicators is continuous, has positive integral and vanishes off the sum. A signed-digit attractor differs by an invertible affine change. Each of the three residues of powers of \(g\) modulo three therefore has a signed inverse-power attractor containing a ball. The three-residue control construction now gives \(|S_m(g)|\gg_g V_m\), while allowing arbitrary neutral angles and any number of expanding conjugates. The small-measure hypothesis in that construction was used only to produce these three interior balls. This proves the first implication. Consequently divergence at some fixed stride \(r\ge5\) is equivalent to failure of \(P_j\) at some fixed stride \(j\ge5\). [Three-residue construction and its interior hypothesis](when-even-a-diverging-two-lane-factor-would-force-a-mahler-gap.md#covering-the-expanding-and-unit-circle-coordinates-at-once)

## Hyperbolic units and periodic binary words

Assume now \(u=0\). Put \(E=K\otimes_{\mathbb Q}\mathbb R=E_+\oplus E_-\), separating expanding and contracting embeddings, and let \(T\) denote multiplication by \(g\). Write \(v_+,v_-\) for the projections of \(\iota(1)\). Define the compact inverse and forward binary attractors on these spaces by
\[
 U=\Big\{\sum_{j\ge1} e_j T^{-j}v_+\Big\},\qquad
 W=\Big\{\sum_{j\ge0} e_j T^j v_-\Big\},\qquad e_j\in\{0,1\}.
\]
The following conditions are equivalent.

1. The binary support has \(h=s\).
2. The expanding attractor \(U\) has positive Lebesgue measure on \(E_+\).
3. The image of \(U\times(-W)\) is the full torus \(E/\iota O\).
4. Some fixed finite \(F\subset O\) satisfies \(O=A_m+F+(g^m-1)O\) for every \(m\ge1\).
5. The ordinary binary words hit a fixed positive fraction of \(O/(g^m-1)O\) for infinitely many \(m\).

For \(1\Rightarrow2\), any unit box in the expanding coordinates contains at most \(C_g\) projections of native width-\(m\) endpoints: all their contracting coordinates are uniformly bounded, and packing in the full lattice is uniform over translates. One can therefore select \(\gg_g |A_m|\) endpoints whose expanding projections are separated by distance greater than two. Their radius-one balls are disjoint. Applying \(T^{-m}\) gives disjoint ellipsoids with centers in \(U\), total volume \(\gg_g |A_m|e^{-ms}\gg_g1\) and maximum diameter tending to zero. Continuity from above for volumes of neighborhoods of the compact set \(U\) proves positive measure. In reverse, \(U\) is covered by \(|A_m|\) translates of \(T^{-m}U\); positive volume gives \(|A_m|\ge e^{ms}\). The upper embedding bound gives \(h=s\).

Reversing words gives \(S_m(g^{-1})=g^{-(m-1)}S_m(g)\). The inverse unit has the same \(s,h\), so in case 1 the attractor \(W\) also has positive measure, by case 2 for the inverse and a fixed linear rescaling. Thus the compact torus image of \(U\times(-W)\) has positive Haar measure. This image is invariant under \(T\) in both directions: shifting the bi-infinite digits transfers the crossing digit between the two coordinates, changing their pair by an integral multiple of \(v_++v_-=\iota(1)\). More explicitly, if \(u=e T^{-1}v_++T^{-1}u'\), then \(T(u,-w)\equiv (u',-(e v_-+Tw))\) on the torus, and every shifted tape has a predecessor. The toral automorphism is Haar-ergodic: a finite orbit of a nonzero dual character would give an eigenvalue of some power equal to one, which hyperbolicity excludes. Invariance and closedness now give case 3.

To prove \(3\Rightarrow4\), for \(y\in O\) take the torus point \((T^m-I)^{-1}\iota(y)\). Represent it modulo \(\iota O\) by \((u,-w)\in U\times(-W)\). Truncating \(u\) at \(m\) digits gives \(u=T^{-m}(P_++u')\) with \(P\in A_m\), \(u'\in U\) and \(P_+\) its expanding projection. Thus \((T^m-I)u-P_+=u'-u\) is bounded. The contracting part \(-(T^m-I)w-P_-\) is likewise bounded, since all forward contracting sums and \(W\) are bounded. The resulting vector is in \(\iota O\) and represents \(y-P\) modulo \((g^m-1)O\), so all such corrections lie in one fixed finite \(F\). Case 4 immediately gives case 5. The quotient cardinality \(|N(g^m-1)|\asymp_g e^{ms}\) by its conjugate product. Thus case 5 forces \(h=s\) by (2) and existence of the binary support rate.

The same cyclic argument gives a finite decision for each specified hyperbolic source. A pair of width-\(m\) digit tapes over any fixed integral alphabet \(D_0\subset O_K\) has equal output precisely when the recursion \(c\mapsto gc+(d-d')\), read from most significant to least significant, starts and ends at zero. All intermediate states of a successful path have uniformly bounded embeddings: bound contracting coordinates by the geometric sum of past digits, and expanding ones by solving backward from the terminal zero. The carries lie in the lattice \(O_K\), so a finite, effectively enumerable box of states suffices. To count distinct endpoints, order the alphabet and let an automaton guess a lexicographically smaller tape of the same length; track the comparison and the carry. Determinize and complement to accept the least tape of each endpoint. This counts \(|A_m|\) for \(D_0=\{0,1\}\), or the mixed support for \(D_0=\{0,1,a,1+a\}\) after removing duplicate digits. The exponential growth factor is the spectral radius of the accessible and coaccessible adjacency matrix: its limsup gives the rate by finite matrix growth, and the ordinary rate exists by submultiplicativity. This algebraic number can therefore be compared exactly with \(M(g)\), also real algebraic. The architecture is the standard bounded-carry construction for hyperbolic bases. [Fixed-source carry automaton](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-density-of-dissociated-powers-from-a-finite-carry-graph.md)

The implications above offer criteria for full binary growth for one given unit. A proof that all units of sufficiently small positive measure meet the needed fixed-stride criterion, or a uniform exclusion of such units, remains open.
