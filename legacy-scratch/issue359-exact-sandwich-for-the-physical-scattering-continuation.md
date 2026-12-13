## A contraction from the original samples to the finite scattering model

Write O*(z)=z^d O(1/z). On the unit circle f(z)g(z)=z^d|f(z)|²/c and O(z)O*(z)=z^d|O(z)|². Consequently O*=cBB'O as analytic functions. The monic folded polynomial O* gives the ordinary undamped folded continuation T_f=−L_O^(−1)L_{O*}ᵀ, including confluent nodes. The factor identity and commutativity of lower triangular Taylor multipliers give the exact sandwich

    T_f=L_B T L_Bᵀ.                                                       (6)

For 0<ρ<1 the actual damped folded matrix T_ρ in the finite scattering model maps d samples on the roots ρb_i to the next d. Multiplying the entire folded solution by ρ^j at time j also works at repeated roots. With D_ρ=diag(1,ρ,…,ρ^{d−1}) one gets T_ρ=ρ^d D_ρ T_f D_ρ^(−1)=ρ D_ρ T_f diag(ρ^{d−1−j})_{0≤j<d}. Both diagonal matrices in this last product are contractions, as are L_B and its transpose. Apply the same proof to the monic reciprocal polynomial f/c: the reciprocal roots have exactly the same folded multiset, since real coefficients give conjugation invariance. Reversing the 2d physical samples interchanges the two windows, so the reciprocal continuation is JT^(−1)J. At each ordered index one obtains

    σ_i(T_ρ) ≤ ρ σ_i(T_f) ≤ ρ min{σ_i(T),σ_i(T^(−1))}.                 (7)

The intermediate inequality σ_i(T_f)≤σ_i(T) costs exactly 2dH summed in logarithms, since |det T_f|=exp(−2dH). This does not identify the singular vectors of the different matrices. It controls their ordered dimensions at every threshold.

In particular if the damped model has r directions with second-window energy at least G times the first, the original recurrence has an expanding subspace of dimension at least r with energy ratio at least G/ρ², and a contracting subspace of dimension at least r with ratio at most ρ²/G. This holds without restrictions on the number of exterior roots. In the notation of (3)–(5) of “How many channels carry the finite scattering determinant”, at ρ=exp(−1/d) this applies with r at least (I−dv)_+/(4√(LU)) and G=exp(v)−1 for each v>0. The implication is strongest at thresholds G>1. The singular comparisons concern the actual damped model on the folded multisets, while the exactly reciprocal intermediate matrix M in (1) is the balanced outer model.
