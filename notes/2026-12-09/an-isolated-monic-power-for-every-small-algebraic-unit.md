# An isolated monic power for every small algebraic unit

Let α be a nontorsion algebraic unit, P its monic minimal polynomial of degree d, Δ=|disc P|, and H=ln M(P)>0. Write g_P=max(0,ln d−(ln Δ)/d). For absolute C₀ sufficiently large and H sufficiently small, put

    N=⌈(C₀d/H)[1+ln(1/H)+g_P]⌉.

There are N/3≤t≤N/2 and a monic integral multiple D of P with unit constant coefficient, both independent of the gap g, such that the following holds. Write R_D for the largest root modulus of D. For every integer g≥1, an integer polynomial B of degree <t satisfies D | T^{t−1+g}−B and

    ||B||₁ ≤ C N + C√(NH) R_D^{g−1} exp[C(gH)^{2/3}],      ln R_D≤CH.       (1)

In particular α^{t−1+g}=B(α). For each fixed C₁ this gives polynomial coefficient cost in d/H for every g≤C₁ ln(2d/H)/H, since g_P≤ln d. The elementary lower bound for the marked unit itself is ||B||₁≥house(α)^g. The use of the full multiple D in the upper estimate is explicit. All coefficients on the intervening g−1 sites vanish. No prime reduction is required, and the lower coefficients may use a site repeatedly.

## The native lattice and its determinant budget

Let A_j be the ordinary power-basis matrix of the first j powers of α and L_j=ker A_j∩ℤ^j. For j≥d the map A_j is integrally surjective and G_j=A_j A_jᵀ≥I. In particular det L_j=√det G_j by complementary primitive minors. Write V_j'=(α_i^k)_{i,0≤k<j} in all embeddings. Since V_j'=V_d' A_j and |det V_d'|²=Δ, row Hadamard gives

    ln det L_j ≤ (j−1)H + (d/2)ln j − (1/2)ln Δ.                           (2)

For the ordinary fair binary word X_j in this power basis, add independent uniform noise on [−1/2,1/2)^d. Its differential entropy equals the discrete Shannon entropy of X_j by disjoint translates of the cube. Its covariance G_j/4+I/12≤G_j/3, so Gaussian maximal entropy gives H_Sh(X_j)≤ln det L_j+C d. Collision entropy is no larger. Thus a single determinant budget controls both the lattice and the input distribution. For j≤N, j≥d, their respective upper bounds are O(NH): indeed ln(N/d)≤C[1+ln(1/H)+g_P], and (2) contains only (d/2)[ln(j/d)+g_P] in excess of (j−1)H. All constants are absolute.

## A multiple with uniformly controlled integral representatives

Choose the same fixed large absolute w as in the [finite-prime proof](the-integral-cost-of-isolating-one-power-across-a-gap.md#a-fixed-determinant-threshold-for-integral-rounding). Minimize ln det M−w rank M over primitive sublattices of L_j, taking one of greatest rank, and let V_j denote its rational span. Every nonzero sublattice of the projected native kernel off V_j has determinant strictly greater than exp(w times its rank), while every orthogonal quotient of M has determinant at most that threshold. The index argument simplifies in this native setting: L_j is primitive in ℤ^j, so M=V_j∩ℤ^j outright.

Let k_j=codim V_j in ℚ^j. The projected kernel has rank k_j−d and determinant det L_j/det M, where det M≥1. Thus k_j≤d+(ln det L_j)/w=O(NH) on [N/3,N/2]. Each V_j is proper since it lies in ker A_j. Zero padding and multiplication by T carry V_j into V_{j+1} by the same determinant comparison as in the finite-prime proof. For sufficiently small H, the codimensions are consequently positive, nonincreasing and less than N/12 on this interval. At some consecutive widths t,t+1 they agree. The plateau lemma and same-width forward-shift argument give V_t=D ℚ[T]_{<t−deg D} with deg D=k_t for primitive integral D. The backward shift on a lattice having all constant coefficients zero also preserves L_t, since α≠0, so D(0)≠0. Because V_t lies in the true α-kernel, P divides D.

The shifted-atom and projected theta estimate used in the finite-prime proof gives E_D(t)≤E_P(t)+(k_t−d)ε(w)=O(NH), with ε(w) absolute. This uses the orthogonal projection of L_t, precisely the lattice of the surplus collisions between the P-word and equality modulo D. For small H this is less than t ln 2, so a nonzero signed difference of fair words is divisible by D. Its first and last nonzero coefficients have modulus one, and Gauss's lemma permits D to be normalized monic with unit constant term. The degree and collision bounds are precisely the two inputs to the [finite power and affine rounding estimates](the-integral-cost-of-isolating-one-power-across-a-gap.md#finite-powers-of-the-native-shift), with h there replaced by H. Their proofs apply in the space of the current native minimizer without any modular assumption. They give (1).

The width and coefficient cost depend on the source degree. Consequently the construction is compatible with a large minimum integer relation length at small positive heights. It gives no uniform binary growth rate.
