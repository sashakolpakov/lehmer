# How many primitive signed sums a fixed algebraic unit can have

Let \(\alpha\) be a nontorsion algebraic unit of degree \(d\) and logarithmic Mahler measure \(H>0\). For **every prescribed nonzero target** \(y\), the number of representations
\[
              y=\sum_{j=1}^s \epsilon_j\alpha^{e_j},\qquad
       e_1<\cdots< e_s,\quad e_j\in\mathbb Z,\quad \epsilon_j=\pm1
\]
with no nonempty zero subsum using the displayed signs is at most
\[
               C_\alpha^s,\qquad
     C_\alpha\le [C d(1+H)(1+H^{-1})]^C                         \tag{1}
\]
for an absolute \(C\). The estimate is uniform in the span and in \(y\). In particular the number of primitive signed zero returns of size \(s\) on \(n\) consecutive powers, counted up to overall sign with their positions retained, is at most \(n C_\alpha^{s-1}\). Fix the first occupied site, normalize its coefficient to \(+1\) and divide by that power. The remaining \(s-1\) terms give one of the prescribed representations of \(-1\).

The earlier gap bound gives exponential growth without unit-circle conjugates and an extra factor \((\ln s)^{s-1}\) in the general case. The estimate here includes Salem units. It bounds unordered exponent sets with prescribed coefficients as above; ordering the summands would introduce an additional factorial. [Gap and template estimates, (3)](when-distinct-fixed-weight-flips-first-collide-at-a-native-algebraic-unit.md#the-first-scale-and-its-limiting-law-at-a-fixed-source) and [the collision criterion using normalized primitive counts](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md).

## Separating small clusters and counting boundary values

Let \(u\) be the number of unit-circle conjugates, with a complex pair counted twice. Put
\[
 A=\sum_{|\sigma\alpha|\ne1}\ln\!\left(\frac2{1-e^{-|\ln|\sigma\alpha||}}\right),
 \qquad
 G(K)=1+\left\lceil\frac{A+u\ln(8K)}H\right\rceil .
\]
For two words with the same target, partition the union of their supports at every gap greater than \(G=G(K)\). If every resulting cluster has at most \(4K\) sites, the two sums agree **on every cluster**. Otherwise consider the highest cluster where their difference is nonzero. Divide its difference by the power at its first site. At a conjugate of modulus \(\rho>1\), the lower terms have absolute sum at most \(2\rho^{-G}/(1-\rho^{-1})\), because they use distinct sites and each coefficient has magnitude at most two. All higher clusters cancel. At \(\rho<1\) the cluster itself has absolute sum at most \(2/(1-\rho)\), and at \(\rho=1\) it has absolute sum at most \(8K\). The nonzero normalized value is an algebraic integer. Its absolute norm would be at most \(\exp(A-GH)(8K)^u<1\). This proves the assertion.

For a boundary at an integer \(j\), let \(b_j=\alpha^{-j}\sum_{i<j}\epsilon_i\alpha^i\) be the normalized sum strictly to its left. It belongs to \(\mathbb Z[\alpha]\) since \(\alpha\) is a unit. Among possible words at one target, the spread of this coordinate at a conjugate of modulus \(\rho\ne1\) is at most \(2/(1-e^{-|\ln\rho|})\). At an expanding embedding use the left sums. At a contracting embedding use the negatives of the right differences, since the totals agree. At every unit-circle embedding, conditional on a known preceding boundary value and on there being \(r\) occupied sites until the new boundary, its possible values are in a disk of radius \(r\) about the rotated preceding value. A boundary preceding the entire finite ambient set starts with value zero.

Distinct values in \(\mathbb Z[\alpha]\) differ by at least one in some embedding in absolute value, by their integral norm. Subdivide each real coordinate and the two real coordinates of each complex embedding into intervals of length \(1/3\). Two values in the same product cell would differ in every embedding by less than one. Thus the logarithm of the number of choices at a new boundary is at most
\[
                           C(d+A)+u\ln(1+r).                          \tag{2}
\]
The hyperbolic bounds here are bounds on the differences between candidates. The center of any box may depend on the target. This permits (2) to be used again on arbitrary sublists that have their own known targets.

## Reducing the number of allowed positions per term

First restrict to a finite set \(U\subset\mathbb Z\) of allowed exponents. Consider words of a fixed size \(s\ge1\) on \(U\), equal to the target and containing no nonempty conformal zero subsum. Let \(D\ge |U|/s\) be a real upper bound. For an integer \(K\ge2\) put \(L=5KG(K)\). Split the sorted list \(U\) into consecutive bins of \(L\) allowed positions, with the final bin possibly shorter. Call a bin heavy if the word occupies at least \(K\) of its sites. Record the indices of its \(q\le s/K\) heavy bins. These bin choices together cost at most
\[
                  C(s/K)\ln(2+D)
\]
nats, meaning that their number is at most the exponential of the displayed bound. For \(s<K\) there is just the empty choice. Otherwise apply \(\sum_{j\le v}\binom Bj\le[e(1+B/v)]^v\) with \(v=\lfloor s/K\rfloor\) and \(B=\lceil |U|/L\rceil\), or use \(2^B\) when \(v>B\).

Record next the occupied counts in the at most \(2q+1\) successive segments cut out by the two boundaries of each heavy bin. Empty segments are allowed. The weak composition bound costs \(O((s/K)\ln(2K))\), using \(q\ln(1+s/q)\le (s/K)\ln(1+K)\). Record the normalized values at these at most \(2q\) boundaries from left to right. By (2) and concavity of the logarithm, including the segment counts and bin locations the entire record costs at most
\[
                   \frac{Cs}{K}
                \bigl(\ln(2+D)+A+d+ (u+1)\ln(2K)\bigr).              \tag{3}
\]
All estimates with no heavy bin use a single empty record. Known boundary positions and values specify the actual sum contributed by each heavy bin, by subtracting the two unnormalized left sums.

Fix the record. Let \(s_H,s_L\) be the sizes of the heavy and light parts. Their respective targets are known, and neither part contains a nonempty zero subsum. Omit empty parts. The heavy part uses at most \(qL\le5G(K)s_H\) possible positions. For the light part choose any one representative from this record, with light support \(J\). In the union of the light supports of this and any competing representative, every \(G(K)\)-cluster has at most \(4K\) sites. Indeed \(4K+1\) successive sites of such a cluster would lie in an interval of length \(4KG(K)<L\) measured by the difference of the end indices. The allowed positions in that interval can meet at most two bins, since any full intermediate bin would contribute \(L\) distinct integer positions strictly between the two endpoints. Each of the two words uses fewer than \(K\) light sites per bin. This is a contradiction.

By cluster separation and equality of the light targets, the light sums agree separately in every cluster. Any occupied cluster lacking a site of \(J\) would be a nonempty zero subsum of the competing representation. Thus every possible light site lies within \(4KG(K)\) of a site of \(J\). There is a **single** allowed set for all light words in this record, of size at most \((8KG(K)+1)s_L\). When there are no heavy bins this conclusion alone reduces the allowed set without recording any digits.

We can therefore bound the number of words for this record by the product of two counts of the same kind, of total size \(s_H+s_L=s\), each with new density parameter
\[
                              D'=8K G(K)+1.                            \tag{4}
\]
We have retained upper bounds throughout, so allowing independently chosen heavy and light words in the product causes no difficulty.

## Summing the cost over scales

Put \(B=C_0(2+d+A)(1+H^{-1})\) with \(C_0\) sufficiently large and absolute. Then \(G(K)\le B\ln(2K)\). Take \(D_0=(100B)^{16}\). Whenever \(D>D_0\), use \(K=\lceil\sqrt D\rceil\). By (4) the two children have density parameter at most \(D^{2/3}\). Formula (3) costs at most \(CsB\ln(2D)/\sqrt D\) at that node. Run all branches with the same deterministic upper scales \(D,D^{2/3},D^{(2/3)^2},\ldots\), stopping at the first scale \(\le D_0\). The sum of their sizes at each level is at most \(s\). Moreover
\[
                 \sum_{\text{nonterminal scales }z}
                   B\,\frac{\ln(2z)}{\sqrt z}\le C.
\]
Indeed the smallest nonterminal scale exceeds \(D_0\), and proceeding backwards raises each value to the power \(3/2\). Even the bound \(\ln(2z)\le C z^{1/4}\) leaves a summable series bounded by \(C B D_0^{-1/4}\). At any terminal node of size \(a\) the crude count is at most \(2^a\binom{\lfloor D_0a\rfloor}a\le(2e D_0)^a\). Multiplying and summing the costs in (3) over the tree proves an upper bound \((2e^{C+1}D_0)^s\). It is independent of the initial finite ambient set. Increasing finite ambient sets to \(\mathbb Z\) gives the same bound with arbitrary integer exponents.

For an elementary bound on \(A\), each \(\xi=|\sigma\alpha|^2\) is an algebraic unit of degree at most \(d^2\) and absolute logarithmic height at most \(2H/d\). If \(\xi\ne1\), the product formula for \(\xi-1\) gives \(-\ln|\xi-1|\le d^2\ln2+2dH\). When \(1/2\le|\sigma\alpha|\le2\), this bounds the corresponding term of \(A\) by \(O(1+d^2+dH)\); the remaining terms are absolutely bounded. Hence \(A\le C(d^3+d^2H)\). This and the choice of \(D_0\) yield (1).

At sufficiently large degree-one reductions of a fixed unit with \(H<\ln2\), the same primitive counts hold on the original \(n=\lceil\log_2p\rceil\) sites. Every nonzero native signed polynomial value has absolute norm at most \(n^d e^{(n-1)H}<p\), so both the full return and every possible proper subsum are preserved. For any prescribed nonzero modular target on these sites, two signed representatives with the same reduction differ by a polynomial with coefficients of magnitude at most two. Its norm when nonzero is at most \((2n)^d e^{(n-1)H}<p\) eventually. Thus all representatives of that target share a single nonzero native value, and (1) bounds their nondegenerate representations as well. If only equality of the binary endpoint partitions is available, it suffices for the assertion about primitive zero returns. The dependence of (1) on the source allows the primitive counts of a varying sequence of small-measure units to grow faster than any one fixed exponential rate.

## The optimal exponential constant and full-degree radicals

Write \(R_s(y)\) for the count on all integer exponents in (1), and put \(M_s=\sup_{y\ne0}R_s(y)\). Let \(T_s\) count the primitive signed zero templates of size \(s\), with least exponent zero and sign there fixed to \(+1\). Define
\[
   \mathcal C(\alpha)=\lim_{s\to\infty} M_s^{1/s}
      =\sup_{s\ge1}M_s^{1/s},\qquad
   Q(\alpha)=\max\{1,\sup_{s\ge2}T_s^{1/(s-1)}\}.
\]
Both satisfy a uniform comparison and each target satisfies a sum over all lengths:
\[
 Q(\alpha)\le\mathcal C(\alpha)\le64 Q(\alpha)^2,\qquad
              \sum_{s\ge1}R_s(y)\mathcal C(\alpha)^{-s}\le1
              \quad(y\ne0).                                           \tag{5}
\]

To see the existence of the limit, \(M_s\) is a finite positive integer by (1) and by taking separated sites. Choose two finite collections of representations realizing \(M_s\) and \(M_t\) at their respective targets. Shift the exponents of the second collection by one sufficiently large common integer. Its supports are disjoint from the first collection, and every combined word has no nonempty zero subsum. Indeed, at an expanding embedding the finitely many nonzero subsums of the second collection, after shifting, dominate every partial sum of the first. The combined words are distinct and have a common nonzero target. Thus \(M_{s+t}\ge M_sM_t\), proving the limit formula by superadditivity.

For \(0<z<1/\mathcal C(\alpha)\) every target generating sum \(G_y(z)=\sum_s R_s(y)z^s\) is bounded uniformly by \(\sum_s(z\mathcal C(\alpha))^s\). If any \(G_y(z)>1\), a finite collection already has weight \(w>1\). Use \(k\) copies in separated blocks with all shifts multiples of a single integer \(b\). At one expanding embedding of modulus \(\rho\), take \(b\) with \(\rho^b-1\) greater than the ratio of the largest absolute partial sum in the collection to the smallest nonzero one, and with disjoint translated supports. The highest nonempty block of any partial choice then dominates the earlier ones. Every resulting word counts at the shared target \(y(1+\alpha^b+\cdots+\alpha^{(k-1)b})\). Its generating sum is at least \(w^k\), a contradiction. Let \(z\uparrow1/\mathcal C(\alpha)\) to get (5) at the endpoint.

Anchoring a primitive gives \(T_s\le R_{s-1}(-1)\), so \(Q\le\mathcal C\). Conversely fix a family realizing \(M_s\), and choose a signing of its ambient sites compatible with at least \(2^{-s}M_s\) of its members by averaging. Within this subfamily the support determines the signs. Fix one support \(J\) as reference. For any competitor \(J'\), specify \(J\cap J'\) in at most \(2^s\) ways and decompose the signed difference on their symmetric difference into primitive returns. Every part contains a reference site as both original representations have no conformal zero subsum. Select the part containing the least remaining reference site successively, using one deterministic choice of decomposition for each competitor. At size \(r\) there are at most \(rT_r\le 2^rQ^{r-1}\) possible supports through that site. The list of sizes is a composition of \(2(s-|J\cap J'|)\), costing at most \(2^{2s}\) possibilities including the empty case. The selected supports recover the competitor's sites outside \(J\). Including the initial random signing loss gives \(M_s\le(64Q^2)^s\), as claimed. In particular, if the list has no signed zero return at any width, the compatible subfamily consists of a single member, giving \(\mathcal C\le2\).

Suppose now \(\gamma^b=\alpha\) and \([\mathbb Q(\gamma):\mathbb Q(\alpha)]=b\). Each target in \(\mathbb Q(\gamma)\) has a unique expression \(y=\sum_{i=0}^{b-1}\gamma^iy_i\) with \(y_i\in\mathbb Q(\alpha)\). A nondegenerate representation must omit every lane with \(y_i=0\), and in the other lanes it is an arbitrary nondegenerate representation at the prescribed \(y_i\). Conversely those independent choices give nondegeneracy by the same basis. Therefore for \(y\ne0\)
\[
 G_y^{(\gamma)}(z)=\prod_{i:y_i\ne0}G_{y_i}^{(\alpha)}(z),\qquad
 \mathcal C(\gamma)=\mathcal C(\alpha),\qquad T_s(\gamma)=T_s(\alpha).
                                                                         \tag{6}
\]
Indeed the product is at most one at \(1/\mathcal C(\alpha)\) by (5). Restriction to the zero residue lane gives the converse capacity inequality. A primitive zero word uses exactly one nonempty lane, and the normalized template therefore has every exponent divisible by \(b\). Both conclusions allow negative exponents. For example the positive \(b\)-th roots of the golden ratio have degrees \(2b\), house tending to one and exactly the same \(\mathcal C\) and every \(T_s\) as the golden ratio. A relative norm in \(\mathbb Q(\sqrt5)\), where the golden ratio generates the units modulo torsion, gives the stated relative degree. [Golden radical degree](the-least-period-of-a-proper-palette-at-high-order-golden-radicals.md). Pure radical extension can make the degree dependence in (1) arbitrarily inefficient.

There is also a bound in terms of the reduced degree \(d_0=\min_m [\mathbb Q(\alpha^m):\mathbb Q]\), where the minimum is over \(m\ge1\) such that \([\mathbb Q(\alpha):\mathbb Q(\alpha^m)]=m\). Namely \(\mathcal C(\alpha)\le (2d_0)^C\) with an absolute exponent. Apply (6) at a minimizing power. If its house is at least 2, its largest power strictly dominates all lower signed terms, so it has no primitive zero and \(\mathcal C\le2\). Otherwise its logarithmic measure is at most \(d_0\ln2\); its reciprocal is \(O((1+\ln(2d_0))^3)\) by the degree-dependent Mahler lower bound, absorbing bounded degrees separately. Equation (1) now gives the assertion. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401).

## What a small measure forces in these constants

For any sequence of nontorsion units with \(H\to0\), one necessarily has
\[
                    H\mathcal C(\alpha)\ \ge\ H Q(\alpha)\ \ge\ 2-o(1).
                                                                         \tag{7}
\]
To prove this, at width \(n\) apply the [pointwise primitive-spectrum bound (1)](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md) with uniform \(0<t\le1/2\) to the fair binary collision exponent \(E_n\). There are at most \(nT_s\) positions and orientations up to reversal. Thus
\[
 \frac{E_n}n\ge \ln(1+2t)-2\sum_{s\ge2}T_st^s .
\]
At each fixed source \(\limsup_n E_n/n\le H\). Indeed lattice packing bounds the binary support by \(e^{nH} n^{O_\alpha(1)}\): the conjugate coordinates lie in geometric-series boxes, and an order lattice has boundedly many points per fixed unit box. Taking a fixed small \(t\) shows that \(Q\) must tend to infinity, since a uniform bound on \(Q\) gives \(\sum T_st^s=O(t^2)\) uniformly. At bounded arity the characteristic-zero unit equation, with its first term fixed, gives \(T_s\le\exp(Cs^5\ln(2s))\) uniformly over the units. [Prescribed nondegenerate sums](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers).

Put \(a=\lfloor c(\ln Q/\ln\ln Q)^{1/4}\rfloor\), \(\varepsilon=a^{-1/3}\) and \(t=(1-\varepsilon)/Q\). At sufficiently small absolute \(c\), the sum below \(a\) is \(O(t^{3/2})\) by \(T_s\le t^{-(s-1)/2}\). From \(a\) on, \(T_s\le Q^{s-1}\) gives at most \(t(1-\varepsilon)^{a-1}/\varepsilon=o(t)\). Hence \(H\ge(2-o(1))/Q\). This proves (7). In particular \(\mathcal C\) diverges even as the limiting growth factor over all sufficiently large arities at each selected source, with the maximizing target allowed to depend on the arity. For normalized primitive **zero** returns, the conclusion concerns the supremum \(Q\) over arities; a single source's limsup over arities is a different quantity. Neither ordinary degree nor small house alone forces (7), as (6) illustrates.

Finally the [fixed-weight flip formula (2) and dilute asymptotic (5)](when-distinct-fixed-weight-flips-first-collide-at-a-native-algebraic-unit.md) have a short proof of their required upper estimate for every \(r=o(n)\) at fixed source, including Salem sources. In that notation \(w=\sqrt{r/n}/(1-2r/n)\to0\), the initial arity is \(\ell\), and the number of signed templates is \(P_s=2T_s\). Equation (1) here gives \(\sum_{s>\ell} P_sw^s=O_\alpha(w^{\ell+1})\), uniformly in \(n\). Substitution in the earlier product bound proves its sharp upper coefficient, and the separated placements there give the matching lower one above the critical scale. The cited note already obtains this full range by a different local approximation.
