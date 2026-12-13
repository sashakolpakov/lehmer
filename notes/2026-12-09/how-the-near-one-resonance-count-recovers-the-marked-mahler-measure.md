# How the near-one resonance count recovers the marked Mahler measure

Let Dₓ be the transition matrix of v↦xv+B−B′ in the prime field, with independent fair bits, and let Kₓ delete the physical state zero. Count eigenvalues with algebraic multiplicity. Write Nₓ(r) for the number of non-Perron eigenvalues in the physical disk |1−λ|<r. On X<p≤2X put Q=ln X and prescribe an integer degree bound D=o(Q/ln(2Q)). A host P is a monic irreducible nontorsion factor of a nonzero signed polynomial of degree below D with nonzero constant coefficient, with P(x)=0 modulo p. Put H=ln M(P)>0 and η=(D+1)ln(2Q)/Q.

There are absolute constants C,r₀>0 and a common exceptional set of O(X/Q³) primes per sufficiently large dyad such that every remaining host and every H≤r≤r₀ satisfy, with ε=η+r ln(2/r),

    | H Nₓ(r)/(Qr) − √(1−(H/r)²)/π | ≤ C ε^{1/3}.                        (1)

If H/r≤1/2 the right side improves to C√ε. In particular for every sequence with H=o(r) and r=o(1), Nₓ(r)∼Qr/(πH). The disk count thus recovers H with relative error tending to zero at every such scale. At a sufficiently small fixed r the second bound gives comparability with rQ/H uniformly for H≤r/2. These statements allow the host to vary with the prime. Previous results give a fixed-source lower count and a growing-prefix upper count at fixed radius, and a limiting line at the scale H. [Fixed-source and prefix bounds](../../solved-conjectures/research/lehmer-mahler-measure/when-a-fixed-algebraic-unit-forces-logarithmically-many-punctured-eigenvalues.md#one-common-prime-set-for-growing-prefixes) · [Line at the Mahler scale](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md) · [Quantitative cofactor and moving angular windows](how-narrow-an-angular-sector-resolves-the-punctured-affine-resonances.md)

## One exceptional set for the physical observation scales

Fix a large absolute constant A, say 100, and S=2A. For any dyadic bin with r≤b<2r take the contraction slope s=Sb, phase tolerance H, an integer k nearest to 1/(2H), and Gaussian tilt τ=C₀H ln(2/b) with C₀ a sufficiently large absolute constant. Write d=deg P. The [finite Gaussian packing proof, (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md#fourier-contraction-just-after-the-native-saturation-time) bounds the bad triples (p,x,l) at this host, l≠0, by

    (d/H)^d exp(max(2Q,HT)−ΓT),
    Γ=k⁻¹ ln(D_σ/D_{σ exp(−kH)})−τ(s+π²H),     σ²=τk/2,
    D_v=Σ_{a∈ℤ} exp(−a²/(2v²)).

Here a bad triple has π²Σ_{i<T}‖lxⁱ/p‖²≤sT. The disjoint trace-coordinate boxes used in the packing have normalized volume at least (H/d)^d exp(−max(2Q,HT)); translating each original phase by at most H increases the average squared phase times π² by at most π²H. These inputs and the finite Gaussian integral permit the displayed tilt. Poisson summation at both variances gives ln D_v=ln(√(2π)v)+O(b²): kH is bounded above and below by positive constants, so σ²exp(−2kH)≥c C₀ ln(2/b). Hence Γ≥H(1−C₁ b ln(2/b)) using H≤b. With

    T=⌈(1+C₂[η+b ln(2/b)])Q/H⌉

one has HT<2Q by decreasing r₀ and increasing X. Taking C₂ large gives ΓT≥Q+C₃(D+1)ln(2Q) for any prescribed absolute C₃. There are at most D3ᴰ hosts. Dobrowolski gives H⁻¹≪ln³(2+D), so ln(d/H)=O(ln(2Q)) and there are O(1+ln(2+D)) bins with H≤b≤2r₀ for each host. Summing the triple counts with large enough C₃ gives the claimed common exceptional set. Outside it the nonconstant Fourier action satisfies ‖D₀ᵀ‖≤exp(−sT), by its weighted permutation formula. This T may depend on the host and bin. The coordinates in the next step use the actual r.

## The cofactor on a disk whose scale can vary with the mark

Put v_j=(Dₓʲ)₀₀−1/p and V(z)=Σ_{j≥0} v_j zʲ. The diagonal cofactor is J(z)=1/p+(1−z)V(z)=det(I−zKₓ)/det(I−zD₀), where D₀ denotes the restriction to nonconstant modes. In |z|<exp(s) the block estimate makes the denominator zero-free. Put σ₀=H/r, B=Qr/H, and for |Re w|≤A set

    f(w)=B⁻¹ ln|J(exp(rw))|,     u(w)=(Re w−σ₀)₊.

On this strip f≤u+Cε, uniformly in the imaginary part. At the real witnesses w=±5, f(w)≥u(w)−Cε. Here are the details. Take m=⌊(1−C₄η)Q/H⌋. By the native support box and collision partition comparison at times through m, one has v_j≤exp(−hj) there and ln v_m≥−Hm−C d ln(2Q)−C, where h/H=1+O(exp(−c/H)) is the native collision rate. Indeed j^d exp(Hj)<X and p exp(−Hm)/(Cm)^d≥2 for a large fixed C₄, so reduction retains all equalities and subtracting 1/p costs at most ln 2 at m. The rate is the finite Gaussian estimate in the linked source with tilt one; see its [native comparison](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md#return-probabilities-on-the-two-sides-of-saturation).

Write a=Re w. The prefix contributes at most (T+1)exp[m(ra−h)₊] to |V|. The rest of the first T terms costs at most T exp[rT max(a,0)−hm]. Subsequent blocks have geometric ratio at most exp[−(s−ra)T]. All v_j are nonnegative and nonincreasing, as is immediate from the Fourier products. Now Hm/Q=1+O(η), HT/Q=1+O(ε), and (ln T+|ln r|)/B=O(η). Dividing the two displayed exponents by B gives at most u(w)+Cε for |a|≤A. Also |1−exp(rw)|≤1+exp(rA), proving the upper bound. At +5, positivity gives |J(exp(5r))|≥(exp(5r)−1)exp(5rm)v_m−p⁻¹; the surviving main term has logarithm at least B(5−σ₀−Cε). At −5 use J(exp(−5r))=(1−exp(−5r))Σ_{j≥0}(Dₓʲ)₀₀ exp(−5rj)≥1−exp(−5r). These estimates prove the claims. The exponential coordinate is injective on all the fixed boxes below after decreasing r₀. Every zero counts precisely one reciprocal punctured eigenvalue with its multiplicity.

## From the vertical line to the physical disk

Write μ for the local counting measure of these zeros divided by B and μ₀ for vertical length on Re w=σ₀ divided by 2π. Uniformly for |Im w|≤3 and |Re w−σ₀|≤3, the following two estimates hold:

    ∫ |Re w−σ₀| dμ ≤ Cε  on this box;
    |μ({|Re w−σ₀|<2, Im w∈I})−|I|/(2π)| ≤ C√ε  for every I⊂[−3,3].   (2)

For completeness, on either side of the vertical line u+Cε−f is nonnegative superharmonic and costs O(ε) at the real witness on that side. Take half-disks of radius 25 based on the line; their Green functions from the witnesses dominate c|Re w−σ₀| on the respective half-boxes. This follows from positivity, the strictly positive inward derivative on the central straight boundary, and compactness; constants are uniform in 0≤σ₀≤1. Poisson–Jensen proves the first estimate. In half-disks with straight boundary shifted parallel a distance ≤1 outward on either side, harmonic measure from the same witnesses has density bounded below on |Im w|≤4. This gives ∫_{−4}⁴ |f(a+iy)−u(a+iy)|dy≤Cε for almost every such a. These are the half-disk estimates of the [bounded-window proof](how-narrow-an-angular-sector-resolves-the-punctured-affine-resonances.md#localizing-the-logarithmic-error-on-vertical-slices), with the crease shifted to σ₀. For the second estimate test Δ(f−u)/(2π)=μ−μ₀ against a product of smooth cutoffs: in the real direction the cutoff equals one on the t-tube and vanishes outside its 2t-tube; in the angular direction use upper/lower t-approximations to I. Integration by parts costs O(ε/t), since second derivatives cost O(t⁻²) on real width 4t. The line-measure smoothing costs O(t), and the first bound pays O(ε/t) for all omitted zeros outside the t-tube. Take t=√ε. One may enlarge each target box by a fixed margin, with the same proof and suitably distant real witnesses if necessary.

In the physical disk |1−λ|<r the coordinate w=−Log λ/r has |w|≤1+Cr, while |w|<1−Cr implies the disk condition. This follows from the analytic logarithm near one; Kₓ is substochastic, so Re w≥0. Conversely all w in the bounded target box map via λ=exp(−rw) with |(1−λ)/r−w|≤Cr. Put κ=√(1−σ₀²). Discard all zeros with |Re w−σ₀|>δ in the bounded disk comparison; their normalized cost is O(ε/δ) by (2). On the remaining tube, the conditions |w|<1±Cr squeeze the angular interval between the strict interior and the closure of intervals with half-widths κ±C√(r+δ), clipped at zero. This uses |√(a₊)−√(b₊)|≤√|a−b|; when the inner interval is empty its length is zero. Estimate the extended intervals over the full fixed slab via (2), again paying O(ε/δ) for the excluded tube complement. This proves (1) with δ=ε^{2/3}. When σ₀≤1/2 the square root is bounded away from zero and the displacement is O(r+δ), so δ=√ε gives the sharper estimate. Removing the Perron root costs at most 1/B≤Cη. This proves the disk law including the tangential endpoint H=r; the error there is absolute in the normalized count.

## An all-prime inverse from multiplicative Fourier segments

There is a separate finite estimate requiring no marked polynomial or prime exceptional set. For any sufficiently large prime and q=ordₚ(x)>√p put

    M_T(x)=max_{l≠0} ∏_{i=0}^{T−1} cos²(πl xⁱ/p).

Let N(R,θ) count non-Perron λ with 0≤−ln|λ|≤R and |arg λ|≤θ. For 0<θ≤R≤r₀ and every positive integer T,

    M_T(x)≤exp(−10RT)  implies  N(R,θ)≤C θ(T+1/R).                       (3)

Thus at every prescribed T for which the latter upper bound is violated there is a nonzero l whose actual consecutive Fourier product exceeds exp(−10RT). In particular T⁻¹Σ_{i<T}cos(2πl xⁱ/p)>1−20R, by w−1≥ln w applied to each squared cosine w. This inference concerns one Fourier frequency; its coefficient in the full return probability has weight 1/p.

To prove (3) write u_j=(Dₓʲ)₀₀, v_j=u_j−1/p and z₀=1/ρ. The [all-prime Fourier cycle estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-angular-resonance-count-for-a-single-deleted-affine-state.md#fourier-cycles-and-both-sides-of-the-annulus) places the spectrum of D₀ within |λ|<1/2 for large p. The [Perron estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-delayed-scattering-intensity-in-an-angular-window.md#removing-the-abel-regulator-at-the-physical-boundary) gives 1−1/p≤ρ<1 and a simple reciprocal zero of J. Thus V and J are analytic on |z|<2; decrease r₀ so that exp(10r₀)<2. Put a_j=u_{j−1}−u_j≥0. From J=(1−z)Σu_jzʲ initially on |z|<1 one gets J=1−Σ_{j≥1}a_j zʲ throughout |z|<2, and Σ a_j z₀ʲ=1. Write F(z)=J(z)/(1−ρz)=Σ c_jzʲ. The constant coefficient is one and all coefficients are nonnegative, with the exact formulas

    c_k=ρᵏ Σ_{j>k} a_jρ^(−j)
       =ρ⁻¹v_k+(ρ⁻¹−1)Σ_{j≥1}ρ^(−j)v_{k+j}.                              (4)

The last identity is telescoping. All series converge at z₀. In the Fourier average for v_{k+T} the last T factors contribute at most M_T at every nonzero frequency, so v_{k+T}≤M_T v_k. Formula (4) gives c_{k+T}≤M_T c_k.

Set L(y)=ln F(exp(y)) for |y|≤8R. Its first derivative is the mean index under weights c_j exp(yj)/F(exp y); its second derivative is the index variance. In particular L is increasing and convex. Under the hypothesis in (3), at y≤6R in this domain successive weights in each residue class j modulo T have ratio at most exp(−4RT). The conditional tail of the block number ⌊j/T⌋ at k+1 is at most exp(−4RT) times its tail at k, by summing the termwise comparisons. Therefore

    0≤L′(y)≤T−1+T/(exp(4RT)−1)≤T+1/(4R).

Cover 0≤Re w≤R, |Im w|≤θ by disks of radius 2θ at the real centers a=jθ, 0≤j≤⌈R/θ⌉. Zeros of F(exp w) there correspond to precisely the relevant non-Perron reciprocal eigenvalues when restricted to the rectangle. At each center F(exp a)>0. On the circle of radius 4θ, ln|F(exp w)|≤L(Re w) by positivity of the coefficients. Subtract the affine tangent to L at a, whose mean on this circle is L(a). For |u|≤4θ, convexity gives

    L(a+u)−L(a)−uL′(a)≤4θ [L′(a+4θ)−L′(a−4θ)].

Jensen's formula now bounds the number of zeros in the closed 2θ-disk by this expression divided by ln 2. The intervals [a−4θ,a+4θ] have bounded overlap, so integrating L″ and summing gives N(R,θ)≤C θ[L′(6R)−L′(−4R)]. The derivative bound proves (3). It gives an upper bound even at angular scales where the right side is less than one.

For example, on the good marked set of (1) with small H, the fixed-box contraction provides a time T≍Q/H with M_T≤exp(−20HT). With R=2H and θ=tH, (3) gives at most CQt non-Perron eigenvalues for every 0<t≤1. This persists down to a genuine empty interval about the real axis of angular half-width cH/Q. The archive's [forest-polynomial discussion of the classical sector inequality](../../solved-conjectures/research/lehmer-mahler-measure/what-classical-sector-bounds-see-in-the-punctured-affine-graph.md#what-the-classical-theorems-control) concerns a different polynomial and degree bound. Here the cofactor coefficient identity (4) ties the zero count to the actual binary return law and the length of an individual Fourier segment. Neither (1) nor (3) establishes a uniform positive lower bound on H or on binary entropy.
