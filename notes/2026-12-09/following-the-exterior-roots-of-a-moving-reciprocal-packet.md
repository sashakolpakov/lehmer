# Following the exterior roots of a moving reciprocal packet

Let A be a monic integral polynomial of degree a≥1 with A(0)≠0, let A*(T)=T^a A(1/T), and initially assume gcd(A,A*)=1. Write s=ln M(A) and F(T)=T^D A(T)±A*(T), D>a. The logarithmic measures always count multiplicities. There are positive absolute constants C,c such that

    D≥C a   implies   ln M(F) ≥ c min(1,s).                              (1)

No irreducibility of F or bound on the coefficients is assumed. In particular every such F has an absolute measure gap under this spacing condition, by Smyth's bound on a nonreciprocal irreducible factor of A. More precisely, along a sequence with a/D→0,

    ln M(F)−ln M(A) → 0   if either sequence of measures is bounded.     (2)

The same convergence holds after allowing common reciprocal factors. It concerns the whole polynomial. The proof estimates the zeros inside the unit disk; its only arithmetic input beyond integrality is a nonzero integer resultant. For the upper side of (2) we recall the elementary circle comparison at the end.

## A bound for the folded roots

There are no unit-circle zeros of A, since such a zero would also be a zero of A*. Fold every root λ of A to b=λ for |λ|<1 and b=1/conj(λ) otherwise. All the folded points are in the open unit disk. Let E be the sublist from exterior roots, so s=Σ_{b∈E}(−ln|b|). With multiplicity, set

    K(w)=Σ_i (1−|w b_i|²)/|1−conj(b_i)w|²,             |w|<1.

Then

    ∫₀¹ ∫₀^{2π} |K(r exp(iθ))−a|² dθ/(2π) dr/r
      = Σ_{j≥1} |Σ_i b_i^j|²/j ≤ 2as−ln|Res(A,A*)| ≤ 2as.             (3)

Indeed use reality of A to write the absolute resultant as ∏_{i,l}|1−λ_i conj(λ_l)|. Divide each factor by max(1,|λ_i|)max(1,|λ_l|). If both roots lie on the same side of the unit circle the result has modulus |1−b_i conj(b_l)|. Otherwise it is |b_i−b_l|, at most |1−b_i conj(b_l)|. The product of removed denominators is exp(2as), and the logarithm of the product of the latter upper factors is −Σ_j |Σ_i b_i^j|²/j by the convergent disk series. The resultant is a nonzero integer. Parseval's identity for the Poisson kernel gives the integral, including the factor from the two nonzero Fourier modes at each order.

Write t_w=1−|w|. For any fixed constant L, if |w−z|≤L t_z and t_w/t_z lies between two fixed positive constants, then K(w) and K(z) are within a fixed multiplicative factor. This follows term by term: 1−|w b_i|² is comparable to t_w+1−|b_i|, and the two denominators before squaring differ in modulus by at most L t_z while each is at least its own radial depth. Absolute constants suffice whenever |w−z|≤2t_z and 1/2≤t_w/t_z≤2.

For a threshold U≥C₀a with sufficiently large absolute C₀,

    Σ_{i: K(b_i)>U} (1−|b_i|) ≤ C₁ as/U.                                (4)

Points of modulus ≤1/2 cannot be exceptional, since there K≤3a. For the other nodes divide the annulus into annular sectors with t≤t_w<2t, t=2^(−j), j≥2; endpoints of the half-open partition can be assigned to either adjacent strip. Partition each strip into angular intervals of length comparable to t, for example using ceil(2π/t) equal intervals. On one sector K is comparable to a common value K_Q. The number of nodes in it is ≤C t K_Q, because the contribution of every node there to K at the center is at least c/t. A sector meeting the exceptional set has K_Q≥cU, so K−a≥c′K_Q everywhere for a large choice of C₀. The total depth of its nodes is at most C t² K_Q≤C t² K_Q²/U. Its measure in dθ dr/r is comparable to t²; hence the latter quantity is at most C/U times its integral in (3), with probability angular normalization absorbed into C. Sum the disjoint sectors. No estimate on the discriminant of A or F is involved.

## A circle on which the last monomial dominates the perturbation

Let B_out denote the finite Blaschke product with zeros in E and B_in the one with the other folded zeros. Each factor has modulus |z−b|/|1−conj(b)z|. Inside the unit disk the zeros of F are those of B_out(z)+ξ z^D B_in(z) for a fixed constant |ξ|=1. Indeed factor A as its inner factor B_in times a polynomial with no zero in the disk. The same outer polynomial times B_out gives A* up to a constant of modulus one, since |A|=|A*| on the circle. This identity retains multiplicities.

Fix 0<η≤1/8. There is λ_η>0, with 1/λ_η≤C[1+ln(1/η)], such that every w satisfying K(w)≤λ_η D has

    # zeros of F in B(w,η t_w) ≥ # E in B(w,(1−η)η t_w).                (5)

Here B is a Euclidean disk and zeros are counted with multiplicity. To prove this, choose ρ in [(1−η)η t,η t], t=t_w. For a zero b with |b−w|>t/2 and a point z on the circle |z−w|=ρ, the distances |z−b| and |1−conj(b)w| are comparable: |z−b|≥3t/8 and |1−conj(b)w|≤2t+|b−w|. Using log(1+x)≤x and the disk identity gives

    ln |(1−conj(b)z)/(z−b)| ≤ C t (1−|w b|²)/|1−conj(b)w|².

There are at most C t K(w) other zeros counted with multiplicity. For each of these, the circle supremum of the same logarithm is bounded by ln⁺[C t/|ρ−|b−w||]. Its average over the ρ-interval of length η²t is at most C+2 ln(1/η), by integrating the logarithmic singularity; this estimate is uniform in b. Thus one radius away from all poles has the supremum of −ln|B_out| bounded by C₂[1+ln(1/η)] t K(w). Meanwhile |z|^D≤exp[−(1−η)Dt] and |B_in(z)|≤1. Choosing λ_η=(2C₂[1+ln(1/η)])⁻¹, enlarged C₂ if necessary, gives the strict Rouché inequality on this circle. The zero counts agree inside it. Its radius can be chosen in the open interval, proving (5) for open disks.

## Integrating the local counts

There is an absolute constant C₃ such that K(b)≤λ_η D/C₃ implies K(w)≤λ_η D whenever |w−b|<η t_w; use the kernel comparability already proved. Multiply (5) by (−ln|w|)/(π η² t_w²) and integrate in planar area over the good centers K(w)≤λ_ηD. For each fixed zero z of F, centers in its left-hand contribution have |w−z|<η t_w, so t_z/(1+η)<t_w<t_z/(1−η). They are contained in the disk of radius η t_z/(1−η) centered at z. This disk is inside the unit disk. Because −ln|w| is positive and superharmonic there, its area average on this disk is at most −ln|z|, including when it meets zero. The total contribution of z is therefore at most [(1+η)/(1−η)]²(−ln|z|). Its sum is bounded by this factor times ln M(F), since F is monic with unit constant term.

On the right take b∈E with K(b)≤λ_η D/C₃ and |b|≥2η. All centers in the disk |w−b|<r₀=(1−η)η t_b/(1+η) are good and satisfy |w−b|<(1−η)η t_w: indeed t_w≥t_b−r₀≥t_b/(1+η). They also have t_w≤(1+η)t_b. The small disk avoids zero, so the area mean of −ln|w| is exactly −ln|b|. Hence its contribution is at least [(1−η)/(1+η)²]²(−ln|b|). We have proved, for an explicit factor c(η)→1,

    ln M(F) ≥ c(η) Σ_{b∈E: |b|≥2η, K(b)≤λ_ηD/C₃} (−ln|b|),
    c(η)=(1−η)^4/(1+η)^6.                                              (6)

If some b∈E has |b|≤1/2, then K(b)≤3a. Once D≥3a/λ_η, (5) with center b also guarantees a zero of F of modulus at most |b|+η. Thus if a sequence has bounded ln M(F)≤B and a/D→0, its exterior folded seed roots have |b|≥δ_B eventually for some δ_B>0: otherwise apply (5) with a fixed η<e^(−B)/4 to a root |b|<min(1/2,e^(−B)/4), forcing an interior F zero of modulus less than e^(−B). The same uniform lower bound for |b| is immediate if s≤B.

If all b∈E have |b|≥δ>0, their log depths are at most C_δ(1−|b|). For fixed η<δ/2 and λ_ηD/C₃≥C₀a, (4) and (6) therefore give

    ln M(F) ≥ c(η) [1−C_δ a/(λ_η D)] s.                                 (7)

If either measure stays bounded and a/D→0, first keep a single such η fixed: (7) ensures s stays bounded as well. Let the ratio tend to zero and then let η tend to zero. This proves ln M(F)≥s−o(1). For its reverse, on the circle ln M(F)−s is the mean of ln|1−exp(i(Dθ−ψ(θ)))| with ψ a continuous lifted argument of ∓A*/A of total variation at most 2πa. Truncate the logarithm from below at −K. Its mean is ≤C exp(−K), and a periodic primitive of the mean-subtracted truncation, integrated along Dθ−ψ(θ), bounds its mean on this section by C(a/D)(1+K). Taking K→∞ slowly gives the reverse bound. [Details of the circle comparison](reading-consecutive-blocks-through-a-polynomial-relation.md#comparison-with-the-full-measure-of-a-moving-seed).

For (1), fix η=1/16. If any exterior folded node has modulus below 1/2, (5) gives a fixed positive ln M(F) for D≥C a. Otherwise (7) with δ=1/2 gives ln M(F)≥c s for D≥C a. Every irreducible factor of the nonconstant coprime A is nonreciprocal and a nonunit factor has measure at least two. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169). If A,A* have a common factor, their monic gcd G satisfies G*=±G since its roots are algebraic units with multiplicities closed under inversion. Dividing by G and adjusting the sign subtracts the same ln M(G) from both measures, as in the linked folding argument. Constant residual seeds give zero difference. This proves the claimed general measure comparison, with (1) applied only to a nonconstant coprime seed.

## A scale at the origin and a uniform relative estimate

In fact there is an absolute C such that for every monic integral A with A(0)≠0, 1≤a<D, including unbounded coefficients, and either sign,

    |ln M(T^D A±A*)−ln M(A)| ≤ C (a/D) ln(2D/a) ln M(A).                (8)

If A has measure one, equality of the measures is exact. In particular the multiplicative comparison of the logarithmic measures holds whenever a/D→0, with no restriction on their sizes.

For the coprime case write v=a/D and take 0<η≤1/8. In (5) replace t_w in both radii by l_w=min(1−|w|,|w|); w=0 can be omitted. For |w|≥1/2 the proof is unchanged. At 0<|w|<1/2 use the same interval of radii with t replaced by |w|. For each exterior pole b the numerator |1−conj(b)z|≤2 on all candidate circles, and |z−b|≥||w−b|−ρ|. Averaging the positive part of the logarithm as before bounds the sum of all circle suprema by a[C+2 ln(1/η)+ln(1/|w|)] at some strictly interior radius. On these circles, −D ln|z|≥D[ln(1/|w|)−ln(1+η)]≥cD ln(1/|w|). Consequently every center of modulus below 1/2 obeys the modified count inequality once D≥C a ln(2/η), independently of how small |w| is.

Integrate (5) over those deep centers and the previously good shallow centers with planar density (−ln|w|)/(π η² l_w²). The function l is 1-Lipschitz. Therefore each radius and each area sandwich in the proof of (6) remains valid with l in place of t. All the small disks about a seed b avoid zero, since l_b≤|b|. Centers near b satisfy the original K comparison whenever needed since l_w≤t_w. If λ_ηD/C₃≥C₀a and C₀≥3, all deep seeds have K(b) below that threshold. The excluded seed log mass is now bounded by C as/(λ_ηD) with an absolute constant: all its nodes are shallow, so −ln|b|≤2(1−|b|), and (4) applies. With c(η)=1−O(η), we obtain

    ln M(F) ≥ [1−C η−C(a/D)ln(2/η)]s   whenever D≥C a ln(2/η).

Choose η=v when v is sufficiently small; the displayed condition holds for all such v. The earlier phase upper bound is O(v ln(2/v)) in absolute terms after taking K=ln(1/v). For coprime nonconstant integral seeds Smyth gives s≥ln(1.3247...), so the same bound is O(s v ln(2/v)). For v bounded below the trivial inequalities 0≤ln M(F)≤s+ln2 suffice on increasing C. Finally restore the common reciprocal factor: it adds the same nonnegative log measure to the two sides of the comparison. The residual degree is at most a and v ln(2/v) is increasing for small v; for v bounded below use the preceding trivial bound when the residual seed is nonconstant. A constant residual seed gives the claimed exact equality even if the common factor has very small positive measure.
