# An outer polynomial controls singular gains of the original recurrence in every signature

Let P be real and monic of degree d≥1, with c=P(0)=±1 and roots α_i counted with multiplicity. Put H=Σ_i ln⁺|α_i|. Let T take the first d scalar samples of a solution of P(S)v=0 to its next d samples. Samples carry the Euclidean norm. Folding each exterior root to its inverse conjugate gives b_i=α_i for |α_i|≤1 and b_i=1/conj(α_i) otherwise. Set O(z)=∏(1−b_i z). For an analytic germ a at zero let L_a denote its d-by-d lower triangular Taylor convolution matrix, (L_a)_{ij}=[z^{i−j}]a for 0≤j≤i<d. Define the balanced outer matrix M=L_O^(−1)L_Oᵀ. Its signature of expansion and contraction is exactly reciprocal. It is an auxiliary matrix constructed from O; the two-window continuation on the folded roots has a different determinant in general.

## The ordered spectra

Write y_i=ln σ_i(T) and u_i=ln σ_i(M), both in decreasing order. Then

    Σ_i (y_i−u_i)_+ ≤ dH,     Σ_i (u_i−y_i)_+ ≤ dH.                   (1)

In particular the ordered lists have ℓ¹ distance at most 2dH, every sum over the same subset of indices differs by at most dH, and u_{d+1−i}=−u_i. One also has |ln det(I+T*T)−ln det(I+M*M)|≤2dH.

Put f(z)=z^d P(1/z)=∏(1−α_i z) and g(z)=P(z)/c, both normalized at zero. For x=(v_0,…,v_{d−1}), y=(v_d,…,v_{2d−1}), the recurrence gives L_f y=−c L_gᵀ x. Thus T=−c L_f^(−1)L_gᵀ and |det T|=1. In the power basis modulo P, T is the transpose of multiplication by X^d: the remainder coefficients express v_{d+j} as a linear combination of the initial v_i. This also covers repeated roots and their generalized solutions.

On the circle |f|=|g|=exp(H)|O|. The ratios B=f/(exp(H)O), B'=g/(exp(H)O) are finite Blaschke products up to a constant of modulus one. Indeed the exterior roots in f give the usual reflected factors; in g, reversal interchanges the inside and outside zeros and produces the same normalized outer factor. Real coefficients ensure conjugation respects each multiset. All unit-circle zeros cancel with their full multiplicities. Both products have constant coefficient exp(−H). Hardy-space multiplication by either product is an isometry, so its compression to the first d Taylor coefficients is a contraction. The exact identity L_a L_b=L_{ab} and the triangular determinant give

    T=−c L_B^(−1) M L_{B'}ᵀ,           |det L_B|=|det L_{B'}|=exp(−dH).

Every singular value of M L_{B'}ᵀ is at most the corresponding one of M; multiplying on the left by L_B^(−1) raises each singular value. Relative to this same intermediate matrix, the two lists each have a nonnegative ordered logarithmic increment totalling dH by the determinant identity. This proves (1); applying the same argument to the increasing function t↦ln(1+exp(2t)), of Lipschitz constant two, proves the determinant comparison. Coordinate reversal J satisfies JL_OJ=L_Oᵀ and hence JMJ=M^(−1). This proves reciprocity.

## An upper bound from angular tails

Let V(t)=ln|O(exp(2πit))| on the probability circle; its integral is zero. For 0≤r≤d put K_r(V)=inf_{a∈R}[ra+d∫(V−a)_+]. Then

    Σ_{i≤r} y_i ≤ dH+K_r(V)+K_r(−V),
    Σ_i ln⁺ σ_i(T) ≤ dH+d inf_{a∈R} ∫|V−a|.                           (2)

The same bounds hold for the inverse by (1) and reciprocity. In the first inequality the two K terms give the integral over the highest r/d fraction of V minus the integral over its lowest r/d fraction, multiplied by d. This description uses fractional level sets at atoms, or follows directly by choosing a quantile in the infimum. The second inequality follows without choosing quantiles: use thresholds a and −a and then maximize over r.

For g=O or 1/O let v=ln|g| and fix a∈R. The function v is integrable even at unit-circle zeros. In the open disk ln|g| is its Poisson integral, directly by the expansion for each ln|1−b_i z| (the boundary case follows by radial approximation in L¹). Take the zero-free analytic outer function F whose logarithmic modulus is the Poisson integral of (v−a)_+, normalized by F(0)>0. It exists by taking a harmonic conjugate in the disk and exponentiating. Positivity gives ||1/F||∞≤1, while v−(v−a)_+≤a gives ||g/F||∞≤exp(a). Therefore all singular values of L_F are at least one, and their logarithmic sum is ln|det L_F|=d∫(v−a)_+. From L_g=L_{g/F}L_F we obtain ln||∧^r L_g||≤ra+d∫(v−a)_+. Apply the bound to both factors of M and then use (1). A uniform upper bound for the mean absolute angular oscillation in the prescribed height band remains unproved.

## A common angular cutoff and the actual two-window subspaces

Assume further P is squarefree and integral. Put ρ=exp(−1/d), L=−ln(1−ρ), U=dL+2(d−1)H+(d−1)/2, and C_d=3/2+2√(LU). Then in both signs

    Σ_i (±y_i−C_d)_+ ≤ dH.                                              (3)

For completeness, the folded discriminant bound is Σ_{j≥1}ρ^j|Σ_i b_i^j|²/j≤U. The left side equals −Σ_{i,l}ln|1−ρb_i conj(b_l)|. Each diagonal costs at most L. For i≠l one has |1−ρw|≥√ρ|1−w| on |w|≤1, and |1−b_i conj(b_l)|≥|α_i−α_l|/[max(1,|α_i|)max(1,|α_l|)]. Multiplication over the ordered off-diagonal pairs and |disc P|≥1 prove the claim. Thus sup_{|z|=1}|ln|O(ρz)||≤√(LU) by Cauchy–Schwarz on the logarithmic series. The same pointwise inequality gives ||O||∞≤exp(1/2+√(LU)). With D=diag(1,ρ,…,ρ^{d−1}), L_{1/O(ρ·)}=D L_{1/O}D^(−1), hence ||L_{1/O}||≤exp(1+√(LU)). Consequently all u_i lie in [−C_d,C_d], giving (3) by (1). In any fixed band H≤B one has C_d≪_B √d ln(2d).

Set J_P=ln det(I+T*T)=ln D_d(P), where D_d(P) is the Gram determinant of the d consecutive shifts of the coefficient vector of P. To see the identity directly, the d equations on the first and second sample blocks form the matrix [c L_gᵀ | L_f]. Its rows are exactly these consecutive shifts with their coefficients in chronological order. Its Gram determinant is det(L_f)² det(I+TTᵀ), and det L_f=1. Because |det T|=1,

    J_P=d ln 2+Σ_i ln cosh y_i,    Σ_i y_i⁺=Σ_i y_i⁻≥(J_P−d ln 2)/2.

For any v>0, let r_± count ±y_i≥v/2. Their corresponding positive log sum is at most dv/2+r_± C_d+dH by (3), so

    r_± ≥ (J_P−d ln 2−dv−2dH)_+/(2C_d).                                (4)

The expanding and contracting right singular subspaces consist of initial sample blocks on which every solution gains an energy factor at least exp(v), respectively at most exp(−v), in its next d samples. These are the original recurrence and original time coordinates in all signatures.

Consider now nontorsion units all of whose positive powers preserve degree, with log Mahler measures H₀→0 and degrees d. Fix h>0. Choose 2^s asymptotic up to fixed factors to 1/[H₀ ln(1/H₀)] and a=ceil(h/(2^{s−1}H₀)). The minimal polynomial P of the power a2^{s−1} has H→h. The proved power-congruence and even-column estimate gives J_P≥sd ln(2)/2; see (2)–(4) of “How binary occupancy in one interval controls Mahler measure”. With ℓ=ln(1/H₀), any fixed 0<κ<1/2 and v=κℓ, (4) gives, for each sign,

    r_± ≫_{h,κ} √d ℓ/ln(2d).                                           (5)

This diverges because d→∞ by Northcott. Neither the number of exterior roots nor the number of neutral roots is restricted. The earlier Salem result on exclusively neutral subspaces uses additional reciprocal structure. The selected-power obstruction (5) is necessary for a near-counterexample; it gives no upper bound excluding one.
