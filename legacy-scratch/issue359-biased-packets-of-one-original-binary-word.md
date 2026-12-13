# Biased packets inside the support of one original binary word

Let p be prime, m=ceil(log₂p) and ord_p(x)>√p. Let Y=|S_m(x)| count the modular endpoints of one binary word. Write u for its fair collision probability, E=−ln u and h=E/m. Use the full monic unit plateau polynomial D for the comparison started at width 2m as in (8)–(9) of `scattering-through-a-free-dilation-between-two-binary-words.md`. Write d=deg D, A for its d-by-m original power-basis remainder matrix, G=AAᵀ and V=G^(−1/2)A, with columns v_i. Set
```
 T = Σ_{I⊂[0,m), |I|=d} |det V_I|.
```
For all sufficiently large p and sufficiently small h (absolute thresholds), with absolute constants,
```
 ln Y ≥ E + ln T − (d/2)ln(E/d) − C d,                              (1)
 ln Y ≥ E + (d/2)ln[d/(hE)] − C' d.                                (2)
```
The sets counted in these two bounds come from single binary words of exactly the given width. In particular along a slow sequence where hE/d→0 the extra log cardinality above E, divided by d, tends to infinity. The estimate need not improve the elementary ln Y≥E if E/d is large compared with 1/h; it gives no positive uniform growth rate. The argument uses a mixture of laws on the original cube. It does not prescribe the repeated-difference labels of a sampled determinant basis.

## Lower collision cost at every chosen mean

Give the bits independent probabilities (1+b_i)/2, with |b_i|≤δ<1. Write u_b for their modular collision probability. Pointwise on field characters the squared Fourier transform is the product of cos²θ_i+b_i² sin²θ_i, where θ_i=π t x^i/p. Replacing b_i² by s=δ² can only increase this product. Its character average at common s is the probability that two s-correlated fair words have equal endpoints: at each site their bits agree with probability (1+s)/2, and each sign of disagreement has probability (1−s)/4.

For f_y the indicator of the fair Boolean fiber of y and T_s the Boolean noise operator, the last probability is Σ_y||T_{√s} f_y||₂². Bonami–Beckner hypercontractivity bounds it by Σ_y||f_y||_{1+s}² = Σ_y μ(y)^{2/(1+s)}, with μ the fair endpoint law. Hölder interpolation between exponents 1 and 2 gives at most (Σ_y μ(y)²)^{(1−s)/(1+s)}. In particular
```
                  −ln u_b ≥ (1−s)E/(1+s) ≥ E−2sE.                    (3)
```
This is the same noise estimate as the erasure-averaged formula (6) of `what-random-thinning-retains-at-one-slow-prime-multiplier.md`, now used for a separate choice of biases at each desired mean.

Work with the centered row vector V(B−1/2) of such a binary word. It has covariance at most I_d/4, by VVᵀ=I_d. Thus at least 3/4 of its mass is within Euclidean distance √d of its mean c. The means fill the entire dilate δZ of the zonotope Z=Σ_i[−v_i/2,v_i/2]. In particular each c admits a product law realizing it. Let S(c) be the set of actual modular endpoints of words in the indicated ball in the centered native coordinates. Cauchy–Schwarz and (3) give |S(c)|≥(9/16) exp(E−2sE).

## Packing centers without identifying modular residues

Let L_m={a∈ℤ^m:Σa_ix^i=0 mod p} and Γ=V L_m. Under the plateau's padded orthogonal projection Π, shift and pad the original word by the isometric site injection J. The map ΠJ has exactly the rational kernel of A, and ΠJ L_m lies in the full projected modular lattice, because the shift multiplies evaluation by a unit at x. Thus ΠJ=U V with U=ΠJ Vᵀ a contraction and injective on ℝ^d (its rank is d). Since UΓ is a sublattice of the padded modular lattice and contractions can only decrease volumes, every rank-j sublattice of Γ has determinant ≥exp(wj), where w≥a₀/h for an absolute a₀>0. Indeed the full width-2m filtration has w=(ln2)(ln p)/(8E_{2m}) and E_{2m}≤2E. Discreteness follows either from this injection or from the integral coordinates G^(−1/2)A L_m. This is the padding in (3) of `how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md`, applied at starting width 2m and then restricted to the original m positions as in the free-dilation estimate. The plateau supplies d≪E/ln(2+1/h), so shrink the absolute threshold on h to have d/E≤1/8.

Take s=δ²=d/E. Every center has norm ≤δ√m/2 since V is a contraction. Two centers separated by more than 2√d in the quotient metric modulo Γ give disjoint S(c): a shared residue would give two coefficient words differing by an element of L_m, hence projected difference in Γ. A maximal such separated family of centers covers δZ by the radius-2√d balls around their Γ-translates. For each center only γ with ||γ||≤δ√m+2√d≤3√(d/h) are needed. The weakly stable lattice Gaussian estimate of `when-a-modular-binary-collision-is-already-an-algebraic-collision.md` bounds their number, for s₀²=9π/h, by
```
 exp(d) Σ_{γ∈Γ} exp(−π||γ||²/s₀²)
 ≤ exp(d) [1−exp{−e^{2w}/(2e s₀²)}]^{−d} ≤ (2e)^d .
```
The last inequality holds for all sufficiently small h. The volume of a Euclidean ball of radius 2√d is at most (2√(2πe))^d. The zonotope volume formula gives vol_d(δZ)=δ^d T: decomposing a zonotope into full-dimensional basis parallelotopes yields their absolute determinants (equivalently use the usual projection recursion for adding one segment). The packing therefore has ≥δ^d T/(4e√(2πe))^d centers. Multiply by the per-center bound for S(c); this proves (1), including a constant multiple of d for the additive 9/16 factor. A fractional lower bound on the packing count causes no problem.

## Keeping the interior minors of the geometric word

For j≥d write G_j=Σ_{i<j}a_i a_iᵀ in the fixed power basis. The shift matrix M of D is integral unimodular and a_i=M^i a_0. Set 1+s_j=det G_{j+1}/det G_j. The determinant lemma applied after removing the *first* column gives s_j=a_0ᵀ(MG_jMᵀ)⁻¹ a_0. Hence s_j decreases. Put f(t)=−ln[(1+e^{−t/2})/2]. The native fair collision entropy E_D(j) has E_D(j+1)−E_D(j)≥f(s_j): the shifted j-site signed atom at a_0 is ≤e^{−s_j/2} times its zero atom by the tilted atom bound, and adjoining the first independent signed bit averages those two atoms. These are (4) and the following determinant calculation of `how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md`. Its (3) on the full original mask gives E_D(m)≤E+Cdε(h)≤2E at sufficiently small h. For j≥m/2, j<m, summing the increments from d through j gives (j−d+1)f(s_j)≤E_D(m). Since d≤m/4 and f(t)≥c min(t,1) for t≥0, s_j≤Ch at each such j for sufficiently small h.

Take ℓ=floor(d/h), so ℓ≤m/8 and ℓ+1≥d. For an interior site ℓ≤i<m−ℓ compare its full leverage ||v_i||²=sup_{g≠0}|g(a_i)|²/Σ_{j<m}|g(a_j)|² with that on an (ℓ+1)-site window containing i. The shorter denominator gives an upper bound. By invertibility of M the possible evaluation rows on any such window are the same translated row space. The site can occupy each relative position 0,…,ℓ. The (ℓ+1) shorter-window leverages sum to d, so every full interior leverage is ≤d/(ℓ+1)≤h.

Write V_int for these central columns. Their unwhitened Gram matrix is M^ℓ G_{m−2ℓ}(M^ℓ)ᵀ. Consequently
```
 det(V_int V_intᵀ) = det G_{m−2ℓ}/det G_m
  ≥ exp(−Chℓ) ≥ exp(−Cd),
```
by the late determinant ratios. Each interior d-minor of V has absolute value ≤h^{d/2} by Hadamard. Since their squares sum to det(V_int V_intᵀ) by Cauchy–Binet, T≥h^{−d/2}exp(−Cd). Substitution in (1) proves (2). This uses the shift structure of the original powers at both the leverage and determinant steps.
