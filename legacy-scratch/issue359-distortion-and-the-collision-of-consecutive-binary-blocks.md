# Singular directions of an integral recurrence contribute to the collision entropy of original binary digits

Let A be multiplication by a unit in a power basis of degree d. More generally take any A in GL_d(Z), use independent fair bits on the columns of the consecutive blocks I,T,T²,…,T^{2q−1}, and put T=A^d in the power-basis application. Let E be the negative natural logarithm of the probability that two independent endpoints agree. Write c_j=4^(−j) binom(2j,j), let y_i=ln σ_i(T), and set φ_q(y)=min(y²,|y|,ln q). For absolute constants c,C>0 and all integers q≥q₀ (absolute),
    
    E ≥ −d ln c_{2q} + c Σ_i φ_q(y_i) − Cd/q.                         (1)

The first term is the exact entropy when every block repeats I. In every case E is also at least this first term, by Hölder applied directly to the 2q blocks. All the samples in (1) use independent bits on the original sites 0,…,2qd−1 for multiplication in a power basis. The entropy of the initial d sites is exactly d ln 2, so subtracting this gives an actual extension estimate as well.

## A theta bound uniform in the singular directions

Write θ(t)=Σ_{n∈Z} exp(−πtn²), and Θ(M)=Σ_{z∈Z^d} exp(−πzᵀMz) for positive definite real M. With λ_i its eigenvalues,

    Θ(M) ≤ ∏_i θ(λ_i).                                                 (2)

Indeed, write M=RᵀR with R upper triangular and strictly positive diagonal. Given the later integer coordinates, the sum over the first coordinate is a translated Gaussian sum bounded by θ(R₁₁²), by Poisson summation. Successive elimination gives the bound by ∏_i θ(R_ii²). The decreasing rearrangement of ln R_ii² is majorized by that of ln λ_i: the product of any j diagonal entries of R is an order-j principal minor, bounded by the product of its j largest singular values. Equality of the sums follows on taking the determinant. It remains that x↦ln θ(exp x) is convex. Put t=exp x and weight Z by the normalized exp(−πtn²) law. With X=n² the second derivative equals (πt)² Var(X)−πt EX. If t≥1, EX≤2Σ_{n≥1}n²e^(−πn)<0.12 and EX²≥EX, so this derivative is nonnegative. The functional equation θ(t)=t^(−1/2)θ(1/t) gives convexity on the other half-line, with matching derivatives at one. Convex majorization now proves (2).

## Two orientations of the same experiment

On the d-dimensional unit torus write F(z)=∏_i cos²(πz_i), S=Tᵀ, and I_q(S)=∫ F(z)^q F(Sz)^q dz, using Haar probability. The collision Fourier integral is the integral of the q translates, by the automorphisms S^{2j}, of the paired function F(z)F(Sz). Hölder gives exp(−E)≤I_q(S). The substitution z↦S^(−1)z gives I_q(S)=I_q(S^(−1)).

For any real u, cos²(πu)≤exp(−π² dist(u,Z)²), by integrating tan v≥v. Bound each factor by the corresponding periodized Gaussian, and unfold the first copy on R^d, using integrality of S. Completion of the square yields, with G=I+SSᵀ,

    I_q(S) ≤ (πq)^(−d/2) (det G)^(−1/2) Θ(πq G^(−1)).                (3)

Specifically the summand for z∈Z^d is the integral of exp(−π²q (||v||²+||Sv−z||²)), with residual quadratic form zᵀG^(−1)z. The eigenvalues of G are 1+exp(2y_i). Apply (2), take logarithms, and then average the upper bounds on ln I_q for S and S^(−1). Stirling gives ln c_{2q}=−(1/2)ln(2πq)+O(1/q). As ln((1+exp(2y))/2)=y+ln cosh y, the entropy in excess of −d ln c_{2q} is at least Σ_i L_q(y_i)−Cd/q, where

    L_q(y)=(1/2)ln cosh y − (1/2)ln θ(πq/(1+exp(2y)))
                              − (1/2)ln θ(πq/(1+exp(−2y))).             (4)

If |y|≤(ln q)/4, the two theta arguments are ≥c₁√q, so their logarithms are O(exp(−c₂√q)). In this range ln cosh y ≥ c₃ min(y²,|y|). For |y|≥(ln q)/4 the larger theta argument is ≥πq/2. For the other, θ(t)≤1+t^(−1/2) gives log θ ≤ (|y|−(1/2)ln q)_+ +O(1). Thus L_q(y)≥(1/2)min(|y|,(1/2)ln q)−O(1) here. Increase q₀ so the absolute O(1) is absorbed into a fixed fraction of that minimum. This proves (1).

## Original prime-field sites and two consequences

At an eligible slow cyclic multiplier x take the single full plateau relation D in (3) of ‘How much an added block reduces collision at a slow prime multiplier’. Let d_D=deg D, n=ceil(log₂ p), h=E_n(x)/n and ε(h)=exp(−c exp(c′/h)). Let α be a root of any irreducible factor of D, take an integer stride e≥1, and let β=α^e have degree d and multiplication matrix A in its own power basis. If e(2qd−1)<n, the physical mask J={0,e,…,(2qd−1)e} satisfies

    E_n(x) ≥ E_J(x) ≥ −d ln c_{2q}+ c Σ_i φ_q(ln σ_i(A^d))
                                  −Cd/q − C min(d_D,2qd) ε(h).        (5)

Indeed the cited every-mask estimate gives E_J(x)≥E_J(D)−C min(d_D,|J|)ε(h), and projecting D-values to α-values can only raise collision probability. These particular α-values are exactly the ordinary consecutive β-values from (1). At any reduction of a prescribed algebraic unit α for which the mask partition is faithful, (5) holds without the last error. The norm condition p>(2qd)^[Q(α):Q] exp(e(2qd−1) ln M(α)) suffices at every degree-one reduction. This assertion uses a single word and a single mask.

For example, suppose r of the singular directions for T or T^(−1) expand lengths by at least sqrt(G), with G≥e². Then the gain above the repeated-basis reference is ≥c r ln min(G,q)−Cd/q natively. For the selected powers of any hypothetical power-stable Salem family of log measures H₀→0, the undamped neutral subspace following (6) of ‘How many channels carry the finite scattering determinant’ has precisely the required sample-block meaning: neutral sequences satisfy (z_d,…,z_{2d−1})=Tᵀ(z_0,…,z_{d−1}). That subspace and its reciprocal supply r≫_{h*,κ} √d ln(1/H₀)/ln(2d) directions, after the harmless loss of two, at G=H₀^(−κ)−1 with fixed band height h*>0 and 0<κ<1/2. We may use both sets or just the expanding one. At q=d, Dobrowolski gives ln G≪ln ln(3d), so the additional native fair-word entropy is ≫_{h*,κ} √d (ln(1/H₀))²/ln(2d) for large d. Real singular values have the same multiplicities over C. If this selected power is read as a stride of the original source, its stride e and all 2qd physical positions must satisfy the width condition in (5).

More generally, for any power-stable unit family as above, the original two-basis identity is det(I+TTᵀ)=D_d(P), where P is the minimal polynomial of the selected power. The published dyadic-power lower bound gives Σ_i ln cosh y_i=ln D_d(P)−d ln2≫d ln(1/H₀). At fixed band height ln M(P)≤C₀ one has max_i |y_i|≤C₁(C₀)d. In fact ||P||₁≤2^d exp(C₀). To divide T^j, d≤j<2d, by the monic P, the coefficients of its polynomial quotient are among the first d Taylor coefficients of ∏_i(1−α_i z)^(−1). Their absolute values are at most binom(2d,d)exp(d C₀) by the complete homogeneous expansion and |α_i|≤exp(C₀). The resulting remainder matrix therefore has log norm O_{C₀}(d). For the inverse use multiplication by α^(−d) in the basis 1,α^(−1),…,α^(1−d); this basis is obtained from the original one by reversing the order and multiplying the entire basis by α^(1−d), which commutes with multiplication. Thus the inverse matrix has the same operator norm as that in the reversed reciprocal power basis, to which the same estimate applies. For q=d², φ_q(y)≥c_{C₀}(ln d/d) ln cosh y throughout that range, so (1) gives a gain ≫_{C₀} ln d ln(1/H₀) above the repeated-basis entropy, at native width 2d³. These corrections are finite original-bit entropy gains. Their proven sizes divided by the required original widths can tend to zero.
