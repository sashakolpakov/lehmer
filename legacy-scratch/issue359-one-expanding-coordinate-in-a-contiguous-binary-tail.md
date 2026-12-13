# A contiguous binary tail distinguished by one expanding coordinate

Let m=ceil(log₂ p), ord_p(x)>√p, and let E=−ln Pr[W_m(x)=W'_m(x)] for independent fair original words. Put h=E/m. For the full plateau polynomial D of the doubled-width comparison, write d=deg D, and V=G^(−1/2)A for the original whitened power-basis matrix, with VV*=I. All native words lie in Λ=G^(−1/2)ℤ^d. The lattice Γ=V ker_Z(ev_x) has all rank-j subdeterminants ≥e^{wj}, w≥a₀/h for absolute a₀>0. These are the hypotheses of “Biased packets inside the support of one original binary word”. Let β be any root of D with b=ln|β|>0. Then b≤Ch by the singular value bound of the all-site geometric leverage argument. Assume h is sufficiently small and E≥2.

For absolute c,C>0, if d≤exp(exp(c/h)) then at every such prime and multiplier,

    ln |S_m(x)| ≥ E + ln⁺[√b/(h+b)] − C.                             (1)

The dimension restriction can be omitted when the original binary partition lifts faithfully to D or to the indicated root, using its own native power-basis matrix and assuming h+b≤1/4. The gain diverges if b/h²→∞ and h→0 with b≤Ch. Writing g=ln|S_m(x)|−E, every expanding root satisfies b≤C e^{2g}h² under these conditions. For reciprocal D this gives the inner annulus as well. If g is bounded then Σ(log⁺|β|)²≤Ch³, since Σ log⁺|β|≤ln||B||≤Ch for the whitened companion B with just one singular value above one.

## A menu of actual tail words

Take q=floor(1/(h+b)), so 1/[2(h+b)]≤q≤m/2, qb≤1 and qh≤1. Write H_j for Shannon entropy of the fair j-site endpoint in the actual group. Its increments decrease: H_{j+1}−H_j is the mutual information between the last bit and the sum. Dropping the first summand can only increase that information by data processing and independence, and shifting indices is multiplication by a unit. Thus the fair prefix X on the first m−q sites has H(X)≥(1−q/m)H_m≥(1−q/m)E≥E−1.

Evaluate native coordinates at β and take Re(e^{iφ}⋅). With t_j=Re(e^{iφ}β^j), the average over φ of Σ_{m−q≤j<m}|t_j| is (2/π)Σ_{m−q≤j<m}|β|^j≥(2/πe)q|β|^m. Fix φ giving at least this much. In whitened coordinates the functional has norm (Σ_{j<m}t_j²)^(1/2), since VV*=I. This norm is at most S=C|β|^m/√b by the geometric series. Traverse a path from the smallest projected tail word to the largest by flipping all sites once in the increasing direction. The path spans at least (2/πe)q|β|^m in steps at most |β|^m≤S. Starting with its first point, choose the first subsequent point at distance at least S from the previous choice. Each selected jump costs at most 2S and the remaining span is less than S. There are M≥c₁ max(1,q√b) selected binary tail words z_i in whitened coordinates. Their indices in increasing order satisfy

    |i−j| ≤ ||z_i−z_j|| ≤ √q.                                        (2)

The upper bound follows by contraction of V. Choose I uniformly among the M indices, independently of the fair prefix. Append its word to the last q sites.

## Distinguishing the index in the field

For the centered native prefix law μ, independent fair digits and VV*=I give E exp〈θ,X_native−EX_native〉≤exp(||θ||²/8). The affinity Σ_y √(μ(y)μ(y−z)) is at most exp(−||z||²/2). Apply Cauchy–Schwarz after multiplying the two probabilities in the product by exp〈θ,y〉 and exp(−〈θ,y−z〉), then minimize exp(−〈θ,z〉/2+||θ||²/8). Empty intersections contribute zero.

Upon pushing forward to the field, expand the product of two fiber sums and bound the square root of a sum by the sum of square roots. The affinity between menu i and j is then at most

    Σ_{γ∈Γ} exp(−||z_i−z_j+γ||²/2) ≤ exp(−|i−j|²/2)+R.               (3)

Since e^w≤λ₁(Γ) and e^w≥2√q for all sufficiently small h, the nonzero sum is at most R=exp(−e^{2w}/16) Σ_{γ∈Γ}exp(−||γ||²/16). The weakly stable Gaussian estimate used in the packet theorem gives

    ln R ≤ −e^{2w}/16 − d ln[1−exp(−e^{2w}/(32πe))].

Thus (q+1)R≤1 for small enough h if d≤exp(exp(c/h)), for any fixed 0<c<2a₀. Outside this range (3) and the explicit R hold as written. When the original partition lifts faithfully, the endpoint partition of all the chosen prefix-tail words is exactly the native one. Work in the native group and take R=0.

For Y the resulting endpoint, write p_i(y)=Pr[I=i|Y=y]. Shannon entropy is at most order-1/2 Rényi entropy, so Jensen gives H(I|Y)≤ln E[(Σ_i√p_i(Y))²]. The expectation is (1/M)Σ_{ij} aff(law(Y|I=i),law(Y|I=j)). By (2)–(3) this is at most Σ_{k∈ℤ}exp(−k²/2)+MR, bounded absolutely in the stated regime. Given any index the output has entropy H(X), hence ln |S_m(x)|≥H(Y)=H(X)+ln M−H(I|Y). Substitution gives (1); in arbitrary dimension one can retain an extra subtractive error ln(1+(q+1)R). The auxiliary law uses a contiguous part of the original binary word and leaves the uniform positive-rate question open.
