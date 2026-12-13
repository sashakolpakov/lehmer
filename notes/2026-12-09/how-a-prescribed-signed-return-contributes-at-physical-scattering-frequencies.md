# How a prescribed signed return contributes at physical scattering frequencies

For an odd prime p and nonzero x, let D be the affine walk taking z to xz+B−B′ with independent fair bits. Write uₘ=Dᵐ(0,0). The full delayed diagonal resolvent Uₙ(w) is the generating function with coefficient uₙ₊ⱼ at wʲ. On the unit circle away from one use its radial Abel limit.

Take a signed return F of degree <n, F(x)=0. Freeze its nonzero coefficients at their specified signs, and optionally freeze other sites among the n at zero. Write M for the indices left free and a for the probability of the frozen configuration. Each sign costs 1/4 and a frozen zero costs 1/2. At length n+j shift the n original sites up by j and leave all j new low sites free. A prescribed leading pattern remains at the leading end for every delay. Let vⱼ be the joint probability of the frozen event and a return. Let V(w) have coefficients vⱼ and the same boundary convention as Uₙ.

For 0<δ≤2 and all |w|≤1 with |1−w|≥δ one has

    cδ a uₙ ≤ Re[(1−w)V(w)] ≤ |(1−w)V(w)| ≤ 2uₙ,                    (1)

where cδ=min(1/2,δ³/8). At w=−1 the bounds become

    a Uₙ(−1) ≤ V(−1) ≤ uₙ ≤ 2 Uₙ(−1).                               (2)

Thus when −ln a=o(Eₙ) and Eₙ=−ln uₙ → ∞, one has −ln|V(w)|=Eₙ+o(Eₙ) uniformly away from the pole.

## Fourier proof and Abel boundary values

Write cᵢ(l)=cos²(πlxⁱ/p), i integral, and average uniformly over l in the prime field. Set P_M=∏ᵢ∈M cᵢ and Bⱼ(l)=∏ᵢ₌₋ⱼ,…,₋₁ cᵢ(l). The frozen contribution evaluates to zero after every shift. Rescaling the Fourier variable by xʲ gives

    vⱼ = a Eₗ[P_M(l) Bⱼ(l)],                 uₙ₊ⱼ = Eₗ[P_full(l) Bⱼ(l)].

Here full denotes [0,n). At l≠0 the backward products decay geometrically at each fixed prime, and at l=0 they equal one. For A(l,w)=Σ Bⱼ(l)wʲ, summation by parts gives

    (1−w)A(l,w) = 1−Σⱼ≥₁ [Bⱼ₋₁(l)−Bⱼ(l)]wʲ.

The coefficients subtracted here are nonnegative and have total at most one. Thus Re[(1−w)A]≥0 and |(1−w)A|≤2 up to the Abel boundary away from one. Since P_M≥P_full, the rotated real part of V dominates a times that of Uₙ. Its modulus is at most 2a EₗP_M=2v₀≤2uₙ by event inclusion.

For the full channel write uₙ₊ⱼ−1/p as a nonnegative mixture of the triangular sequences max(1−j/q,0), q≥1, of total mass uₙ−1/p. This follows by twice summing second differences, which are nonnegative by the identity Δ²uₘ=Eₗ[(1−c₀)(1−cₘ₊₁)∏ᵢ₌₁,…,ₘ cᵢ]. The convergence to 1/p at each prime is exponential. Multiplying the generating function of a triangular sequence by 1−w gives 1−q⁻¹Σⱼ₌₁,…,q wʲ. For q≥4/δ the geometric sum has modulus at most 2/δ, giving real part at least 1/2 after subtraction. For q<4/δ the first summand of q⁻¹Σ(1−Re wʲ) contributes at least δ²/(2q)>δ³/8. The stationary term contributes exactly 1/p. This proves (1). At w=−1 the alternating decreasing products give 0≤A(l,−1)≤1 and A(0,−1)=1/2. With the full-channel bound Uₙ(−1)≥uₙ/2 one obtains (2). [Physical resolvent and triangular decomposition](../../solved-conjectures/research/lehmer-mahler-measure/the-fair-binary-collision-at-one-physical-scattering-frequency.md)

## Disjoint prescribed endings with the same scattering exponent

Assume Eₙ → ∞ and Eₙ/n → 0. Choose L → ∞ with L=o(min(Eₙ,n/Eₙ)) and k → ∞ with k ln(2k)=o(L). On the top L sites use the two endings below. The sparse stride relation gives a frozen signed return for each ending at cost −ln a=o(Eₙ). Keep the same frozen sites and digits, shifted as above, at every longer delay. [Finite weighted construction](prescribing-exterior-roots-at-the-actual-binary-return-probability.md)

1. The first ending is +1,−1,−1 at offsets 0,k,2k from the highest site and zero elsewhere in the top L. At every delay in the restricted series, the digit polynomial has k simple roots of modulus exp[(ln φ+O(1/k))/k], one at angle 2πj/k+O(1/k²) for each j, where φ=(1+√5)/2. Their total logarithmic mass tends to ln φ.
2. The second ending is +1 at the top and zero throughout the next L−1 sites. At every delay its digit polynomial has no zero of modulus at least exp[2 ln(L)/L]. Its reversal has constant term one and the rest is bounded by |z|ᴸ/(1−|z|). The indicated first-ending roots all lie outside this disk for large L.

The two restricted series therefore have the same leading logarithmic rate as the full physical channel throughout any fixed closed arc away from one, even though the first ending supplies positive annular mass and the second excludes every root there. For the specific original-width pair sharing an anchor, all k roots can be assigned exactly to the factor T²ᵏ−Tᵏ−1 of the first difference. Each restricted series counts a subset of paths of the original graph. Only the full Uₙ is the delayed diagonal resolvent used in the criterion for the graph eigenvalues. A uniform positive lower bound on Eₙ/n at the relevant high-order multipliers is still needed. [Root localization](an-annulus-for-returns-with-three-prescribed-leading-digits.md) · [Graph sector criterion](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md#a-test-using-one-angular-sector)

With the row convention for D, write C_F for the n-step substochastic kernel with the chosen digits frozen, incorporating their probability. In the recurrence the highest power corresponds to the earliest step. Adding j unrestricted low digits after the constrained steps gives vⱼ=[C_F Dʲ]₀₀ and V(w)=[C_F(I−wD)⁻¹]₀₀. This identifies a matrix element of the physical resolvent; the polynomial of an individual path uses a different variable.

## Diverging logarithmic mass in a single thin annulus

The first ending can force arbitrarily large total logarithmic mass in a shrinking annulus at the same leading scattering exponent. Put N=floor(n/L) and assume Eₙ → ∞ and L → ∞ with L=o(min(Eₙ,n/Eₙ)). Choose integers r,k → ∞ sufficiently slowly that

    3ʳ=o(k),       3ʳ=o(ln(N/Eₙ)),       kr ln k=o(L).

For example take r to infinity sufficiently slowly and k=9ʳ. Put Kᵢ=k+3ⁱ, 0≤i<r, and prescribe the reversed terminal word whose factor i is 1−z^(Kᵢ)−z^(2Kᵢ), taking the product over all i. Its degree is O(rk)<L. Choosing digits dᵢ in {0,1,2} gives exponent kΣdᵢ+Σdᵢ3ⁱ, with the second sum strictly below k. The residue modulo k and its unique base-three expansion recover all digits. Thus the product A has exactly 3ʳ signed coefficients, all of modulus one. The finite weighted construction gives a frozen configuration with −ln a=o(Eₙ). The physical-frequency bounds (1)–(2) apply.

Write m=ln φ. For each i there are Kᵢ model reciprocal roots of modulus exp(−m/Kᵢ), at angles 2πj/Kᵢ. In the logarithmic plane their real coordinates differ by at least c/k² between levels. Within a level the angular separation is at least c/k. Use a disk of radius 1/k³ about each model log root modulo 2πi. On its boundary the chosen factor has modulus at least c/k² by the simple zero after multiplication of the log coordinate by Kᵢ. For any other level h, the log modulus of z^(Kₕ) is at distance at least c/k from −m since Kₕ and Kᵢ differ by at least one. Its modulus is below one there, separated from the modulus of the other root −φ of 1−v−v². The h-th factor is consequently bounded below by c/k. The product is bounded below by (c/k)ʳ(c/k²) on every boundary, allowing an extra factor in this lower bound. The unknown tail of any eligible digit polynomial has modulus at most Ck exp(−cL/k) there, strictly smaller by the assumption on kr ln k. Each disk contains exactly one simple zero by Rouché.

Upon reversing again the sum of the log moduli of these distinct roots is

    Σᵢ Kᵢ (m/Kᵢ + O(1/k³)) = r m + O(r/k²) → ∞.

All lie in the single annulus where log radius = (m/k)(1+O(3ʳ/k+1/k²)), so every summand tends to zero. This holds for every path counted at every delay. The one-sign ending excludes the entire annulus since k ln L=o(L), which follows from k ln k=o(L) by putting u=L/k.

For an exact common-anchor example use the stride return Q from the finite weighted construction. Multiply Q(Tᴸ) by the ordinary reversal of A for the first difference and by its leading monomial for the second, shifting both to reach degree n−1. The signs agree on common sites, so the two differences are realized from one binary anchor. Up to a monomial their gcd is Q(Tᴸ), since the ordinary reversal has nonzero constant coefficient. All the displayed rings in this example belong to the auxiliary product and lie outside the disk of radius 2^(1/L) containing the common nonzero roots.

At n=ceil(log₂ p) and order greater than √p, write h=Eₙ/n and suppose h → 0. The full-width counting estimate gives h ≫ ln(n)/√n, so 1/h=o(Eₙ). One may take L=floor(h^(−1/2)), k=floor(h^(−1/4)) and r=floor(log₃(ln(1/h)/ln ln(1/h))). These meet all the stated conditions, including 3ʳ=o(ln(N/Eₙ)). The log radius is ∼(ln φ)h^(1/4), and the selected logarithmic mass is at least ((ln φ)/ln 3−o(1)) ln ln(1/h). At such a prime the marked minimal polynomial can be imposed on the exact common-anchor pair by using its native stride relation. [Full-width estimate](counting-subset-sums-by-the-number-of-sites-and-distinct-residues.md) · [Transfer to the common algebraic factor](prescribing-exterior-roots-at-the-actual-binary-return-probability.md)

For this exact pair the radial count also has an explicit integral. After canceling common factors, W₀(T)/V₀(T) is the product of 1−T^(−Kᵢ)−T^(−2Kᵢ) over i. For t≥0 put T=exp(t+iθ). Jensen's formula gives

    (1/2π) ∫₀²π ln|W₀(T)/V₀(T)| dθ = Σᵢ max(m−Kᵢ t,0).

Indeed each ordinary factor has Kᵢ exterior roots of log radius m/Kᵢ and Kᵢ interior roots. The monomial in the denominator cancels its degree term. One-sided derivatives in t recover the exterior root counts, with the choice of side specifying the convention at a root circle. The entire radial integral here comes from the explicitly removable factor.
