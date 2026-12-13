# Scattering delay at the nth roots of unity and binary collisions

Let D be the difference walk v↦xv+B−B′ on ℤ/pℤ with independent fair bits. Delete the row and column of 0 to get K and put n=⌈log₂p⌉. Write Uₙ(x)=Dⁿ(0,0), the probability that two independent binary words have the same endpoint. Suppose the order of x exceeds √p. Remove the Perron root and retain the eigenvalues of K in the annulus |λ|>1/2, with multiplicity, in a multiset ℛ.

For |λ|<1 put P_λ(θ)=(1−|λ|²)/|e^(iθ)−λ|². The sum of these Poisson kernels over the spectrum is the derivative of the physical scattering determinant phase. Write τ_ℛ=∑_{λ∈ℛ} P_λ for the part of this delay contributed by the annulus. Its mean on the circle is |ℛ|. The deficit from this mean at just n equally spaced sample angles is

    L₀ = ½ [ |ℛ| − (1/n) ∑_{s=0}^{n−1} τ_ℛ(2πs/n) ]
       = ∑_{λ∈ℛ} (|λ|^(2n)−Re λⁿ)/|1−λⁿ|².                             (1)

Uniformly over these multipliers,

    −ln(p⁻¹+|L₀|) = −ln Uₙ(x) + o(ln p).                               (2)

The same conclusion holds when the experiment averages over neighborhoods of these angles of any radii η/n, for 0<η≤π, with triangular weights. Equivalently these neighborhoods form one window centered at zero in the folded angle nθ modulo 2π. Its width may decrease arbitrarily fast with p. At any sequence with Uₙ=p^(−o(1)), the deficit is positive for every such width, including point sampling. [Physical determinant phase and Poisson kernels](../../solved-conjectures/research/lehmer-mahler-measure/the-total-physical-scattering-phase-determines-the-binary-collision-count.md#the-determinant-and-the-original-time)

## The angular average

On −π≤φ≤π let k_η(φ)=(2π/η)(1−|φ|/η)_+, extended periodically. It has normalized integral one and Fourier coefficients c_j=(sin(jη/2)/(jη/2))², with c₀=1. Define

    L_η = ½ [ |ℛ| − ∫ k_η(nθ) τ_ℛ(θ) dθ/(2π) ].

The point-sampling limit at each p has c_j=1 for all j. The absolutely convergent Fourier series of P_λ gives, including this limit,

    L_η = −∑_{j≥1} c_j Re ∑_{λ∈ℛ} λ^(jn).

Summing the geometric series when η=0 gives (1). The choice of window gives 0≤c_j≤1 for all j and c₁≥4/π². These inequalities are enough for (2). The same formula results from replacing P_λ by P_{aλ} and taking the Abel limit a↑1 at fixed p.

## How multiple returns control the signs

First include all non-Perron eigenvalues in the calculation and put b_m=Tr(K^m)−ρ^m. There is J bounded by a fixed power of ln p such that J<ordₚ(x) and ∑_{m≥J}|b_m|≤p⁻⁸ uniformly over the indicated multipliers. Also 1−ρ≤1/p. Through 1≤m<J, the full trace is exactly 1 because each length-m difference word fixes exactly one starting point. Its trace defect d_m=1−Tr(K^m) lies in [U_m,mU_m] by counting closed paths which visit the deleted vertex. The probabilities U_m decrease by convolution. These give

    −b_n ≥ Uₙ−n/p,
    −m/p ≤ −b_m ≤ m Uₙ       (n≤m<J).

The sums b_m are real. For the angular average with every non-Perron eigenvalue retained, sum these inequalities at m=jn with weights c_j. The resulting deficit lies between (4/π²)Uₙ−O(J²/p) and O(J²)Uₙ+p⁻⁸. These estimates hold for every stated bandwidth. [Uniform trace tail, Perron estimate and path bounds](../../solved-conjectures/research/lehmer-mahler-measure/the-total-physical-scattering-phase-determines-the-binary-collision-count.md#uniform-control-of-the-non-perron-harmonics)

The discarded eigenvalues satisfy ∑_{|λ|≤1/2}|λ|ⁿ≤p^(−1+o(1)). The geometric series bounds their total contribution in absolute value by twice that amount at every bandwidth. It follows for the retained annulus that

    (4/π²)Uₙ−p^(−1+o(1)) ≤ L_η ≤ p^{o(1)}Uₙ+p^(−1+o(1)).              (3)

Since Uₙ≥1/p, splitting according to whether the lower-bound error exceeds half the main term proves (2). In particular slow decay of the return probability forces a detectable deficit on the specified grid after subtracting the mean. [Uniform estimate for the discarded annulus](../../solved-conjectures/research/lehmer-mahler-measure/which-annulus-of-punctured-resonances-determines-binary-collision-entropy.md#a-finite-bound-for-the-discarded-spectrum)

At the pairs in the [two-prime estimate](when-two-prime-powers-can-both-have-large-scattering-intensity.md), provided both powered orders exceed √p, one of the two multipliers obeys |L_η|≤p^(−1/1000+o(1)) simultaneously at every bandwidth and at the point samples. For the original conjecture one still needs a fixed power saving uniformly in the test at unbounded common word widths.
