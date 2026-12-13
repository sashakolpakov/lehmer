# How narrow an angular sector resolves the punctured affine resonances

On `Fₚ` consider the actual difference walk `v↦xv+B−B′` for independent fair bits. Write `Dₓ` for its transition matrix and `Kₓ` for the principal submatrix obtained by deleting zero. We count the eigenvalues of `Kₓ` with algebraic multiplicity.

Use the common dyadic good-prime set of the [scaled spectral theorem, equations (3)–(5)](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md). More explicitly, put `Q=ln X` on `X<p≤2X`. Prescribe `D=o(Q/ln(2Q))`, and take any marked nontorsion irreducible factor `P` of a nonzero signed polynomial of degree below `D` with nonzero constant coefficient and `P(x)=0 mod p`. Let `H=ln M(P)`, and write

    b = max((ln(2Q))^(−1/4), sqrt(D ln(2Q)/Q)),       e = H^(1/4)+b.

All the following estimates are uniform on that prime set, for fixed bounded coordinate ranges, once `X` is large and `H` is sufficiently small in terms of the range. At eigenvalues near one use `w=−Log(λ)/H`, with the logarithm real on the positive axis. For each fixed `A≥2`,

    (1/Q) Σ_{|Re w−1|≤A, |Im w|≤A} |Re w−1| ≤ C_A e.                  (1)

For any interval `I⊂[−A,A]`, any `0<r≤A`, and `0<t≤min(1/4,r/2)`, one has

    | (1/Q) #{|Re w−1|<r, Im w∈I} − |I|/(2π) | ≤ C_A(t+e/t).         (2)

The interval and its endpoints may vary with the prime. For instance `r≥2√e` gives an error `O_A(Q√e)` in the count, so it resolves intervals whose length divided by `√e` tends to infinity. For narrower radial windows the normalized error is `O_A(√e+e/r)`. In particular every point of the bounded segment `Re w=1` lies within `O_A(√e)` of an actual eigenvalue in this coordinate. The bound in (1) allows individual outliers.

## A finite cofactor bound from the return estimates

Let `v_j=Dₓʲ(0,0)−1/p≥0`, `V(z)=Σ_{j≥0}v_j zʲ` and `J(z)=1/p+(1−z)V(z)`. In the disk of convergence the determinant identity is

    det(I−zKₓ) = J(z) det(I−zD₀),

where `D₀` is the restriction to the nonconstant Fourier modes. Put `f(w)=Q⁻¹ ln|J(exp(Hw))|` and `u(w)=(Re w−1)₊`. On any prescribed fixed box, for all sufficiently small `e`,

    f ≤ u + C e,              f(L) ≥ u(L)−C e,   f(−L) ≥ −C e,        (3)

where the real witnesses `L>1` and `−L` may be chosen in advance. All constants in (3) may depend on the box and the witnesses.

Here are the quantitative details. The cited dyadic theorem uses `m=⌊(1−b)Q/H⌋`, `T=⌈(1+10e)Q/H⌉`, `s=H^(3/4)`, and a native collision rate `h/H=1+O(exp(−c/H))`. Through time `m` one has `v_j≤exp(−hj)`, and up to time `T−1` the remaining terms are at most `exp(−hm)`. For later blocks, `v_{kT+j}≤exp(−ksT)v_j` for `0≤j<T`. For `a=Re w` on a fixed box, the prefix terms of `V(exp(Hw))` are bounded by `exp(Q((a−1)₊+O(e)))` using `Hm/Q=1−b+O(H/Q)`; the same holds through `T−1` using `HT/Q=1+O(e)`. The remaining geometric ratio is at most `exp(−(s−Ha)T)`. Since `H⁻¹≪ln³(2+D)` by Dobrowolski and `ln T=O(ln(2Q))`, sum and prefactor costs fit in `O(eQ)`. This gives the upper bound in (3). The contraction `‖D₀ᵀ‖≤exp(−sT)` places the full box inside the pole-free region `|exp(Hw)|<exp(s)`. Thus all local zeros used below, with their orders, give exactly the reciprocals of eigenvalues of `Kₓ`. The exponential map is injective on this box for small `H`.

At the right witness (5) of the cited source gives `ln v_m≥−Hm−O(D ln(2Q)+1)` from the native support box and equality of partitions. The subtraction of `1/p` in that estimate costs at most a factor two since `D ln(2Q)≤b²Q` and `Hm≤(1−b)Q`. Use the positive term `exp(LHm)v_m` in `V(exp(LH))`. The factor `exp(LH)−1` costs `O(1+|ln H|)` in its logarithm, and the stationary correction `1/p` is negligible. At the left witness `J(exp(−LH))=(1−exp(−LH))Σ_j Dₓʲ(0,0)exp(−LHj)≥1−exp(−LH)`. This completes (3).

## Localizing the logarithmic error on vertical slices

Choose the real witnesses in (3) well beyond the target rectangle, for example `L=A+5`, and a larger fixed box on which (3) holds. In each half-plane bounded by `Re w=1` the function `u` is affine. Consequently

    h₊₋(w) = u(w)+C e−f(w)

is nonnegative superharmonic there on the box and has value at most `2Ce` at the corresponding witness.

For `1≤t₀≤1+A+1` take a right half-disk whose straight boundary is `Re w=t₀`, centered at `t₀`, of fixed radius `R=10(A+6)`. The right witness lies at real distance `a=L−t₀` from that boundary, bounded above and away from zero. On `t₀+iy` the density of harmonic measure from the witness is

    (1/π)[ a/(a²+y²) − (R²/a)/((R²/a)²+y²) ].

This follows by subtracting the disk Green functions at the pole and its reflected pole. The density is bounded below by a positive constant depending on `A` for `|y|≤A+1`. The superharmonic mean inequality applied to `h₊` gives `∫_{−A−1}^{A+1} h₊(t₀+iy)dy≤C_A e`. The reflected construction with the left witness gives the same on the left. Zeros on a slice have locally integrable logarithms; alternatively take generic slices, which suffice for integration. It follows that

    ∫_{−A−1}^{A+1} |f(t₀+iy)−u(t₀+iy)|dy ≤ C_A e
                  whenever |t₀−1|≤A+1, for almost every t₀.            (4)

For the radial first moment use the same half-disks based at `t₀=1`. On the right half of the target rectangle their Green function from `L` is at least `c_A(Re w−1)`. Indeed it is strictly positive inside, its inward normal derivative on the central straight boundary is the positive harmonic-measure density above times `2π`, and the witness is outside the target rectangle. Compactness gives the uniform lower bound up to the boundary. The analogous bound holds on the left. Poisson–Jensen for `h₊₋` at the witnesses gives (1), since each zero of the cofactor contributes its multiplicity times the Green function divided by `Q`. Boundary zeros on the crease have zero weight.

## A bound for individual angular intervals

Let `μ` be the local zero counting measure divided by `Q` and `μ₀` be length measure on `Re w=1` divided by `2π`. Then `μ−μ₀=Δ(f−u)/(2π)` in distributions. Take a smooth cutoff `χ` on the real coordinate which is one for `|Re w−1|≤t`, vanishes outside `|Re w−1|<2t`, and lies in `[0,1]`. Bound the interval indicator from above and below by cutoffs `φ⁺,φ⁻` in `[0,1]`, supported in the `t`-enlargement of the interval and in the interval itself respectively. Their integrals differ from `|I|` by `O(t)` and all second derivatives cost `O(t⁻²)`. These cutoffs follow by convolving enlarged and shortened intervals; use zero for the lower cutoff if the interval is shorter than `2t`. They also treat open or closed endpoints by approximation.

Since the support of each product `χ φ` has real-coordinate width `4t`, integration by parts and (4) give

    |∫χφ d(μ−μ₀)| ≤ (1/(2π)) ∫ |Δ(χφ)| |f−u| ≤ C_A e/t.

The lower cutoff is supported in the claimed radial window. For the upper bound, all missing zeros in that window outside `|Re w−1|≤t` cost at most `C_A e/t` by (1). This proves (2).

At the original eigenvalues this gives a quantitative count in a physical sector. The region

    |1−λ|<3H,        1−Re λ < Im λ < 2(1−Re λ)

contains `Q/(2π)+O(Q√e)` punctured eigenvalues along the small-`H` regimes above. Indeed `(1−λ)/H=w+O(H)` on the relevant compact set, and its sector corresponds near `Re w=1` to `−2<Im w<−1`. The circle of radius three contains that entire segment with positive margin. Discarding `|Re w−1|>√e` costs `O(Q√e)` by (1), and the two angular endpoints move by at most `O(√e+H)` on the remaining tube. Apply (2) to the enlarged and shortened intervals, taking its smoothing parameter proportional to `√e`. All eigenvalues in the physical disk admit the indicated local logarithm. This gives an error estimate on the sector counts that witness failure if units with `H→0` exist. Establishing the fixed-radius universal upper bound of `ln p/(4π)` in the [Lehmer sector criterion](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md#a-test-using-one-angular-sector) remains open.

## The rate on a prescribed bounded sector

For each fixed `A` there is a common set of good primes for which (1), (2) and the physical-sector count hold with the sharper error parameter

    η = (D+1) ln(2Q)/Q,               e₀ = H ln(2/H) + η.                 (5)

The exceptional set has size `O_A(X/Q³)` on each sufficiently large dyad, uniformly in the allowed hosts with `0<H≤H₀(A)`. The improvement uses the Fourier packing inequality in the cited proof with a contraction slope chosen for the region under observation. It makes no assumption about decay on unbounded coordinate ranges.

Take a fixed number `S` two units above the largest real coordinate of every half-disk, witness and target used for (1)–(2). The Fourier packing estimate in the cited proof, with phase tolerance `δ=H`, integer `r` nearest to `1/(2H)`, and positive exponential tilt `τ`, counts all triples `(p,x,l)`, `l≠0`, for a given host with

    π² Σ_{0≤i<T} ‖l xⁱ/p‖² ≤ sT,          s=SH.

The upper bound for the count is

    (d/H)^d exp(max(2Q,HT)−ΓT),           Γ=γ−τ(s+π²H),
    γ=r⁻¹ ln(D_σ/D_{σ exp(−rH)}),         σ²=τr/2,

where `D_v=Σ_{k∈Z} exp(−k²/(2v²))`. Indeed the same disjoint trace-coordinate boxes of normalized volume at least `(H/d)^d exp(−max(2Q,HT))` change each phase by at most `H`. The function `‖·‖²` on the circle is 1-Lipschitz. The displayed upper count follows by integrating `exp(−τA_T)` over those boxes and applying the source's finite Gaussian bound (3); neither the boxes nor that bound require its earlier choice of tilt.

Choose `τ=C H ln(2/H)` with a sufficiently large absolute `C`. Then `σ² exp(−2rH)≥cC ln(2/H)` and `rH` is bounded above and below by absolute positive constants. The Poisson formula gives `ln D_v=ln(√(2π)v)+O(H²)` at both variances. Consequently `γ=H+O(H³)` and `Γ≥H(1−C_A H ln(2/H))`. Put

    T=⌈(1+C₁ e₀)Q/H⌉,                 m=⌊(1−C₂η)Q/H⌋.

Choose `C₂` large and then `C₁` sufficiently large in terms of `A`. For sufficiently small `H₀(A)` and all large `X` one has `HT<2Q` and `ΓT≥Q+C₃(D+1)ln(2Q)`, where `C₃` may be made any prescribed fixed constant. Dobrowolski's bound above implies `ln(d/H)=O(ln(2Q))` uniformly. The number of hosts is at most `D3^D`. Choosing `C₃` to pay for both factors leaves `O_A(X/Q³)` exceptional primes, even though `T` depends on the host. At every remaining pair the Fourier products satisfy the required block bound `F_T(l)≤exp(−sT)`. Moreover `(s−H Re w)T≥2HT` throughout the chosen region, which puts its cofactor inside the same pole-free disk and controls the entire geometric tail.

For the prefix, `d ln(Cm)≤C₄D ln(2Q)` with an absolute constant, and the choice of `C₂` gives both `j^d exp(Hj)<X` for `1≤j≤m` and `p u_m≥(Cm)^{-d}exp(Q−Hm)≥2`. Thus `v_j=u_j−1/p` through `m` and `ln v_m≥−Hm−C₄D ln(2Q)−ln 2`. The prefactors satisfy `ln T+|ln H|=O(ln(2Q))`, and `h/H=1+O(exp(−c/H))` as before. Substituting these estimates and `Hm/Q=1+O(η)`, `HT/Q=1+O_A(e₀)` in the proof of (3) gives the two real witnesses and the uniform upper majorant there with `e₀`. The half-disk and test-function estimates now give (1)–(2) with (5), including an angular count error `O_A(Q√e₀)` for radial width at least `2√e₀`.

## Angular windows wider than the Mahler scale

Keep the same hypotheses, with `0<H≤H₀` for a sufficiently small absolute constant `H₀`, and write `h₀=H ln(2/H)`, `E_Y=η+(1+Y)h₀`. There are absolute positive constants `C,c` such that, outside `O(X/Q³)` primes for all sufficiently large dyads, the following estimates hold simultaneously for every allowed host and every `Y≥1` with `E_Y≤c`. For every interval `I⊂[−Y,Y]` and `0<t≤1/4`,

    | Q⁻¹ #{|Re w−1|<1, Im w∈I} − |I|/(2π) |
                      ≤ C [t+(1+Y²)E_Y/t].                              (6)

The radial error satisfies

    Q⁻¹ Σ_{|Re w−1|≤1, |Im w|≤Y} |Re w−1|/(1+(Im w)²) ≤ C E_Y.          (7)

In particular, for `Y→∞` with `ηY+Y²H ln(2/H)→0`, the number of eigenvalues in this slab with `|Im w|≤Y` is asymptotic to `QY/π`. More explicitly, on a marked small-measure sequence choose a sufficiently small absolute `c₁>0` and set

    Y = c₁ min(1/η, 1/√(H ln(2/H))).

The slab then contains at least `QY/(2π)` actual eigenvalues for all sufficiently large indices. It has `e^(−2H)<|λ|<1` and `|arg λ|≤HY`, hence lies in `|1−λ|≤H(Y+2)`. This gives a superlogarithmic population in a shrinking physical disk along the small-measure sequence. The bounded-slope Lehmer criterion samples a fixed interval of ratios `Im λ/(1−Re λ)`. The growing population here includes slopes outside that interval, so its size gives no universal upper bound in the criterion.

To prove (6)–(7), first take dyadic `Y`. Set `R=100(Y+5)`, `S=4R`, `s=SH`, and keep the tilt and integer stride from (5). We still have `γ=H+O(H³)` independently of `S`, so `Γ≥H(1−C₂ E_Y)` with an absolute constant. For `T=⌈(1+C₃ E_Y)Q/H⌉`, sufficiently large absolute `C₃`, and small absolute `c`, we have `HT<2Q` and `ΓT≥Q+C₄(D+1)ln(2Q)` with any prescribed `C₄` after increasing `C₃`. The same disjoint-box count bounds bad triples per host by `(d/H)^d exp(2Q−ΓT)`. Summing over the at most `D3^D` hosts and all dyadic choices still leaves only `O(X/Q³)` exceptional primes. Indeed `Y≤C/H` and `1/H≪ln³(2+D)`, so the number of dyadic choices per host is `O(1+ln(2+D))`. Rounding `Y` upward to the next dyadic value changes `E_Y` by at most a factor two. Reducing the final threshold `c` gives the common set for arbitrary `Y`.

At each remaining mark the spectral contraction gives exactly the same pole-free cofactor in `|z|<exp(s)`. Every angular half-disk below has imaginary diameter `O(R)` with `HR≪1` on decreasing `c`, so exponentiation cannot count an eigenvalue twice there. The same `m=⌊(1−C₅η)Q/H⌋` and native rate `h` from (5) give `Hm/Q=1+O(η)`, `HT/Q=1+O(E_Y)`, and `h/H=1+O(exp(−c₂/H))`. On `|a|≤S/2`, where `a=Re w`, the later block ratio is at most `exp(−SHT/2)`, and `|1−exp(Hw)|≤1+exp(HS/2)=O(1)` uniformly in the imaginary coordinate. The prefix contributes at most `T exp(m(Ha−h)₊)` to `|V|` and the subsequent terms before `T` at most `T exp(HT max(a,0)−hm)`. Since `ln T=O(ηQ)`, the resulting upper bound for the potential is

    f(w) ≤ u(w)+C₆ E_Y[1+u(w)],           |Re w|≤S/2,                   (8)

with absolute `C₆`. Indeed for `a≤1` both exponents are at most `O(Q E_Y)`; for `a≥1` they are at most `Q(a−1)+O(Q E_Y(1+a−1))`. At the fixed real witnesses `±4`, the nonnegative return series on the left and its centered term `exp(4Hm)v_m` on the right still give `f(±4)≥u(±4)−C₇E_Y`. Thus the real witness costs are independent of the size of the half-disks.

Subtract `f` from the right side of (8). The difference is nonnegative superharmonic on each side of `Re w=1` and is `O(E_Y)` at its real witness. For a vertical slice at real distance at most one from the crease, use the half-disk of radius `R` with its straight edge on that slice and interior on the same side of the crease. In coordinates pointing inward, the real witness is at distance `a₀∈[2,5]` from the straight edge. The reflected-disk formula used for (4) gives harmonic-measure density at least `c₃/(1+y²)` for `|y|≤Y+1`, now with an absolute constant since `R=100(Y+5)`. Consequently `∫_{−Y−1}^{Y+1}|f−u|(1+y²)⁻¹dy≤C₈ E_Y` on almost every such slice. The term in (8) added to `u` costs only `O(E_Y)` after integrating against that weight.

For a half-disk based at the crease its Green function from the witness is at least `c₄ x/(1+y²)` at `z=x+iy` with `0≤x≤1` and `|y|≤Y`, again in coordinates pointing inward. Explicitly this Green function equals

    ln |(z+a₀)/(z−a₀)| − ln |(z+R²/a₀)/(z−R²/a₀)|.

The first term is `½ln(1+4a₀x/|z−a₀|²)≥2a₀x/|z+a₀|²`. The second is at most `2(R²/a₀)x/|z−R²/a₀|²≤8a₀x/R²`. The chosen `R` gives the asserted lower bound. Applying Poisson–Jensen at the two witnesses proves (7).

Use the same cutoffs as for (2). Their product has second derivatives `O(t⁻²)` and real support of width `4t`. The weighted slice estimate, with its weight removed at cost `1+(Y+1)²`, bounds the integration-by-parts error by `C(1+Y²)E_Y/t`. The same quantity pays by (7) for all zeros in the slab at radial distance above `t`, and angular smoothing of the line measure costs `O(t)`. This proves (6). Taking `t=1/4` and `I=[−Y,Y]` gives normalized count error `O(1+Y²E_Y)`. Both population conclusions follow since `Y E_Y=O(ηY+h₀Y²)` for `Y≥1`.
