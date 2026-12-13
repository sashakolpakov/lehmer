# The normalized Mahler measure of each growing-degree section factor

Fix a primitive irreducible G∈ℤ[T,Y] with a=deg_T G≥1, b=deg_Y G≥1, and put S=m(G), the logarithmic Mahler measure on the two-torus. For every D>a and irreducible factor P of G(T,T^D), take the primitive integral normalization and write d=deg P. Uniformly as d→∞,

    D m(P)/d = S/b + O_G(ln(2d)/√d).                                       (1)

The error is independent of the factor’s degree share. There is no assumption that P is monic, reciprocal, or a unit polynomial. For a fixed G the earlier fixed-curve gap proof already bounds d/D below on nontorsion factors. Formula (1) identifies the limiting proportionality constant and supplies its error without using that degree bound. If the input curves vary with bounded a,b,S, the constants remain uniform. [Prior fixed-curve factor and degree bounds](../../solved-conjectures/research/lehmer-mahler-measure/a-factorwise-mahler-gap-for-every-fixed-curve-section.md)

The underlying fiber statement applies to any α of degree d with H=m(P) bounded. For every root β of G(α,Y),

    h(β) = S/b + O_{a,b,S,H}(ln(2d)/√d),                                 (2)

where h is absolute logarithmic Weil height. The constants are uniform when a,b,S,H are bounded. For d>a the leading and constant Y-coefficients are nonzero at α because they are nonzero polynomials of T-degree at most a.

## Counting at one point of relative degree t

Write K=ℚ(α,β), t=[K:ℚ(α)] and e=dt, so d≤e≤bd. Use a rectangle of w by k monomials T^iY^j, 0≤i<w and 0≤j<k. If

    b(w−1)+a(k−1)<e,                                                       (3)

the integral relations on evaluation at (α,β) in this rectangle consist exactly of the multiples of G. Indeed, if W(α,β)=0, the two specialized polynomials share the degree-t minimal polynomial of β over ℚ(α). The Sylvester matrix at α has corank at least t. To see this even if W drops degree, use homogeneous Y-polynomials of the fixed input degrees. Every output of the Sylvester map is divisible by this common homogeneous factor, imposing t independent linear conditions. If W specializes identically to zero, every output is a multiple of the specialized G. The determinant vanishes to order at least t there, by constant row operations making t rows vanish at α. For a Y-degree-zero W the resultant is W(T)^b and gives the same divisibility. Thus P^t divides the resultant over ℚ[T]. Its T-degree is at most the left hand side of (3), so it must vanish identically. Irreducibility and Gauss's lemma then give G|W over ℤ[T,Y]. The converse follows at the point.

For 0<ε≤1/2 take r=ceil(C exp(2S)/ε²) with a sufficiently large absolute C. At the wk sites independently choose Bin(r,1/2) digits. Their number V of distinct evaluations satisfies ln V≥wk(S−ε). Indeed the integral kernel has as a basis all monomial translates of G fitting in the rectangle, and every lexicographic Gram–Schmidt length is at least exp(S) by iterated Jensen and Parseval. The binomial difference estimate and Gaussian sum on this basis give the support bound. These sites refer to a two-dimensional exponent rectangle and require no restriction on a univariate stride. [Binomial estimate and lattice proof](the-full-mahler-measure-of-moving-intermediate-packets.md#gramschmidt-lengths-and-a-finite-alphabet)

For the opposite inequality let D_α and D_β be the integral denominator ideals in the ring of integers of K. All values lie in the inverse of I=D_α^(w−1) D_β^(k−1). The group I⁻¹ modulo the ring of integers has cardinality Norm(I). Separate the values by these cosets. At each embedding σ their modulus is at most r wk max(1,|σα|)^(w−1) max(1,|σβ|)^(k−1). Use real intervals of side 1/4 and complex squares of side 1/4, taking one of each pair of complex embeddings. Values in the same box and coset are equal because their difference is integral and has modulus <1 at every embedding. The logarithm of Norm(I) supplies exactly the finite-place contributions to the heights, giving

    ln V ≤ e [ln(C(r+1)wk)+(w−1)h(α)+(k−1)h(β)].                         (4)

Take k=ceil(√(d ln(2d))), w=1+floor((e−1−a(k−1))/b) and ε=d^(−1/2). For sufficiently large d, (3) holds with w≥1, w/e=1/b+O_{a,b}(k/d), w≤d+1, and ln(C(r+1)wk)=O_{b,S}(ln(2d)). Since h(α)=H/d, the two bounds give every root in the fiber the lower bound

    h(β) ≥ S/b − O_{a,b,S,H}(√(ln(2d)/d)).                               (5)

The degree t in (3) cancels the field-degree multiplier in (4) even for a companion root outside ℚ(α).

## Summing the other heights in the same fiber

The integral nonzero resultant R(Y)=Res_T(P(T),G(T,Y)) has degree bd for d>a. Its roots, with multiplicities, are all the fiber roots above all conjugates of α. The sum of their absolute logarithmic heights is m(R) minus the log of its positive content. Indeed this is true factor by factor using primitive integral minimal polynomials, including nonmonic ones. The opposite product for the resultant gives

    m(R) ≤ dS + a K_P,            K_P=ln max_{|z|=1}|P(z)|.

For almost every |y|=1 write G(T,y)=c∏(T−z_j). Apply |P(z)|≤exp(K_P)max(1,|z|)^d to these roots and integrate the resultant bound in y, using Jensen in T. The disk maximum principle and reversal prove this pointwise bound also for nonmonic P. For bounded H one has K_P=O_H(√d ln(2d)). The folded-discriminant proof works as written for a primitive nonmonic P after tracking its leading coefficient A: the ordered differences contribute ln|disc(P)|−2(d−1)ln|A|, and the folding cost is 2(d−1)(H−ln|A|), so the leading-coefficient terms cancel. [Resultant and folded-discriminant estimates (4)–(5)](the-least-torus-measure-of-a-second-section-through-a-marked-power.md)

A Galois orbit of pairs above the conjugates has at least d members, all with the same h(β). Subtract the lower bound (5) on all remaining pairs, counted with multiplicity, from the upper bound on the sum. This bounds the height in the chosen orbit by S/b+O_{a,b,S,H}(ln(2d)/√d). Together with (5) this proves (2).

Finally for P dividing G(T,T^D), H≤m(G(T,T^D))≤S+a(ln2)/D. The first inequality is multiplicativity for integral factors. For the second, condition on y=T^D on the circle; each T-root z of G(T,y) contributes D⁻¹ ln|y−z^D|≤ln⁺|z|+(ln2)/D. Use β=α^D, of height D H/d, in (2) to get (1). If S>0 the ratio of m(P) to (d/D)S/b tends to one. Neither this inference nor the proof imposes any degree-share condition.

The finite-energy resultant estimate sharpens the error in (1) to O_G(√(ln(2d)/d)). The underlying qualitative small-height convergence on the normalized fixed curve also follows from adelic equidistribution applied to the pullbacks of the two projective coordinate heights. The estimates here quantify the convergence by counting integral arrays. [Sharpened estimate (5)](the-resultant-of-a-section-against-all-conjugate-fibers.md) · [Ballaÿ and Sombra, Section 6](https://arxiv.org/pdf/2407.14978#page=32)
