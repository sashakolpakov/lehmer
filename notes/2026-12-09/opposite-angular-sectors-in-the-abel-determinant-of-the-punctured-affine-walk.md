# Opposite angular sectors in the Abel determinant of the punctured affine walk

Let p be an odd prime and x∈𝔽ₚ×. Write D for the transition matrix of v↦xv+B−B′ with independent fair bits, and K for the principal submatrix obtained by deleting the physical state zero. The return uₙ=(Dⁿ)₀₀ is the probability that two fair binary words of length n have the same endpoint. Put Eₙ=−ln uₙ. All eigenvalues have algebraic multiplicities.

## A finite determinant at every prime

For n≥1 and 0<a<1 form

    Cₙ(a)=(1/(2a)) ln [det(I+aDⁿ)det(I−aKⁿ)/(det(I−aDⁿ)det(I+aKⁿ))].

The logarithm is real. Each determinant is strictly positive since both matrices have spectral radius at most one, real eigenvalues give positive factors and conjugate factors pair to positive products. If dⱼ=Tr(Dʲ)−Tr(Kʲ), then

    Cₙ(a)=Σ_{k≥1 odd} (a^{k−1}/k)d_{kn},      uₙ≤Cₙ(a)≤n uₙ/(1−a²).       (1)

Indeed the absolutely convergent log-determinant series cancel all even multiples of n. The trace difference is the weight of closed j-step paths visiting zero. Paths starting at zero give dⱼ≥uⱼ. Summing over the j possible cyclic positions of such a visit gives dⱼ≤j uⱼ. Also uⱼ decreases since convolution with the law of one independent digit contracts the squared ℓ² norm of the forward endpoint law. These observations prove (1) without an order hypothesis. At a=0 use Cₙ(0)=dₙ. At a=1 the stationary eigenvalue in the uncentered determinant requires separate treatment.

## The outer annulus, including the Abel boundary

From now on let n=⌈log₂p⌉, Q=ln p and q=ordₚ(x)>√p. At sufficiently large primes remove the simple real Perron eigenvalue ρ of K. Retain the multiset R of its other eigenvalues satisfying |λ|>1/2. Define

    fₐ(z)=(1/(2a)) ln |(1+az)/(1−az)|,       f₀(z)=Re z,
    Aₙ(a)=−Σ_{λ∈R} fₐ(λⁿ).                                                  (2)

The weight is finite for |z|<1 and 0≤a≤1, including a=1. Only a real logarithm of a ratio of moduli occurs. Uniformly over the eligible x and the whole closed Abel interval,

    −ln [p⁻¹+max(Aₙ(a),0)]=Eₙ+o(Q).                                         (3)

The same holds with |Aₙ(a)|. On any marks with Eₙ≤(1−η)Q for fixed η>0, the signal is positive for all sufficiently large p, and

    (1−o(1))uₙ≤Aₙ(a)≤2J uₙ+o(uₙ),      |−ln Aₙ(a)−Eₙ|=O(ln(2n)),            (4)

where J is bounded by a fixed polynomial in n. This includes Eₙ=o(Q). Thus a fixed power saving for the positive part of (2), at any prescribed a=a(p,x)∈[0,1], is equivalent to a fixed power saving on the fair collision probability over the same high-order marks.

The [physical-boundary trace estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-delayed-scattering-intensity-in-an-angular-window.md#removing-the-abel-regulator-at-the-physical-boundary) gives absolute constants C,c,B and a time Q≤T≤C Q(ln(2Q))ᴮ such that 1−ρ≤1/p, ‖D₀ᵀ‖≤1/2 on the nonconstant Fourier subspace, and, for j≥n,

    dⱼ°=dⱼ−1+ρʲ,       |dⱼ°|≤2j uₙ,       |dⱼ°|≤Cj exp(−cj/T).

Take J=⌈C₀TQ⌉ with C₀ sufficiently large. Uniformly in a≤1 the tail of Σ_{k odd} (a^{k−1}/k)d°_{kn} for kn>J is O(p⁻³), since its absolute sum is at most C′(n+T)exp(−cJ/T). Up to J the absolute upper bound sums to 2J uₙ. For the lower bound use d°ₙ≥uₙ−n/p and d°_{kn}≥−kn/p at every other term. Thus the centered series lies between uₙ−J/p−O(p⁻³) and 2J uₙ+O(p⁻³).

At each finite prime this centered series equals Σ_{μ∈Spec D₀} fₐ(μⁿ)−Σ_{λ∈Spec K, λ≠ρ} fₐ(λⁿ), including at a=1 by absolute convergence. These eigenvalues lie strictly inside the unit disk by the cited spectral estimates. In Fourier coordinates D₀ is a contraction and a weighted permutation on cycles of length q, so its j-th trace vanishes unless q divides j. Summing only the contributing times bounds the full D₀ term by p Σ_{h≥1}2^{−⌊hq/T⌋}=O(p⁻³) since q>√p. This also covers q sharing factors with n.

Put r₀=exp(1/n)/4 and M=#{λ∈Spec K: |λ|>r₀}. The [radial bulk estimate](../../solved-conjectures/research/lehmer-mahler-measure/which-annulus-of-punctured-resonances-determines-binary-collision-entropy.md#a-finite-bound-for-the-discarded-spectrum) gives M=p^{o(1)} uniformly. For |λ|≤1/2 one has |fₐ(λⁿ)|≤2|λ|ⁿ for every a≤1. The part up to r₀ therefore costs at most 2p r₀ⁿ≤2exp(1)/p, and the remainder up to 1/2 costs at most 2M/p. An absolute constant C₁ gives

    uₙ−C₁(J+1+M)/p ≤ Aₙ(a) ≤ 2J uₙ+C₁(1+M)/p.                             (5)

Since uₙ≥1/p by Cauchy–Schwarz, (5) proves (3) with absolute logarithmic error O(ln(2+J+M)). In (4), (J+1+M)/(p uₙ)≤p^{−η+o(1)}, proving both its relative lower bound and the sharper logarithmic error.

## An exact formula in radial and angular counts

The angle in (2) is n arg λ modulo 2π. For 0≤s,y≤1 let N₋(s,y) and N₊(s,y) count λ∈R with |λ|ⁿ>s and respectively −cos(n arg λ)>y or cos(n arg λ)>y. Then

    Aₙ(a)=∫₀¹∫₀¹ Wₐ(s,y)[N₋(s,y)−N₊(s,y)] dy ds,
    Wₐ(s,y)=(1−a²s²)[(1+a²s²)²+4a²s²y²]/[(1+a²s²)²−4a²s²y²]².             (6)

Indeed for z=t exp(iφ) the weight fₐ(z) is odd in c=cos φ and equals

    (1/(4a)) ln [(1+2atc+a²t²)/(1−2atc+a²t²)].

On c≥0 this vanishes on both coordinate axes in (t,c). Its mixed derivative is Wₐ(t,c), which is nonnegative. Integrate over [0,t]×[0,|c|], restore the sign and sum over R. At a=0 the kernel W₀ is one. At a=1 the two counts vanish once s exceeds the largest |λ|ⁿ in the finite multiset R, strictly below one. If R is empty both counts vanish identically. Hence the boundary singularity at (1,1) has no effect. Splitting the radial integral gives an exact sum across annuli. The two sector families alternate in the original eigenangle; their count differences retain cancellations even though the weight Wₐ is nonnegative.

## An unsigned annular limit at the doubling multiplier

At x=2 the original binary sums before reduction are uniform on the integers 0,…,2ⁿ−1. If r is the least nonnegative residue of 2ⁿ modulo p, dividing this interval into residue classes gives

    uₙ=1/p+r(p−r)/(p4ⁿ),      1/p≤uₙ≤5/(4p)   at n=⌈log₂p⌉.

Thus Eₙ=ln p+O(1) at every odd prime. Yet for the same K, let L=⌊log₂p⌋ and d(λ)=|1−λ|−1/2. For tⱼ=4^{−j}, j₀→∞, L2^{−j₁}→∞ and J′=j₁−j₀+1→∞, the [doubling annulus count, (1)–(2)](../../solved-conjectures/research/lehmer-mahler-measure/a-nonzero-sum-over-shrinking-annuli-for-the-punctured-doubling-walk.md) gives

    Σ_{j=j₀}^{j₁} #{λ: tⱼ<d(λ)≤4tⱼ}/(J′ L√tⱼ) → √2/π.

The same source's critical Abel sum (6) has logarithmic residue 1/(√2 π). Both limits coexist with the maximal normalized collision entropy Eₙ/ln p→1, including along [unbounded sequences with ordₚ(2)>√p](../../solved-conjectures/research/lehmer-mahler-measure/the-centered-gaussian-and-the-fair-binary-collision-near-a-power-of-two.md#obtaining-high-multiplicative-order-in-the-short-interval). These unsigned shells are centered at one and approach distance 1/2. Formula (3) measures the different, explicitly signed angular observable (6). A uniform power saving for it remains open.
