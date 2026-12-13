# The neutral two-window determinant at unrestricted Salem powers

For a Salem unit of even degree d≥4, put r=d−2=2s and choose one angle θ_l from each of the s conjugate pairs on the unit circle. For a positive integer a, put V_m(a)_{j,i}=ζ_i^{aj} (0≤j<m, all r neutral conjugates). Let R(a)=ln det(V_{2d}*V_{2d})−ln det(V_d*V_d), the logarithmic determinant gain for the two actual d-sample windows. With absolute constants, for all large d the lower natural density of a for which

    |R(a)−r ln d| ≤ C d ln ln(3d)                                      (1)

is at least 1−C/[ln ln(3d)]². The constants are independent of the Salem unit. This concerns all powers without a bound on their Mahler measures. In a prescribed positive height band the powers are restricted to a finite initial range, and (1) places no constraint on their conditional distribution. It shows that the Galois origin and power congruences alone allow large neutral gain at almost all exponents in this precise large-degree sense.

The chosen unit-circle roots are multiplicatively independent even modulo roots of unity. In a relation, move the lth root to the real expanding root by a Galois automorphism. None of the other selected roots can go to either real root, since they are distinct and the inverse of the lth root was not selected. Absolute values kill the lth exponent. Thus equidistribution of (aθ_1,…,aθ_s) modulo 2π reduces the estimate to independent Haar angles. At configurations with distinct roots put Q(T)=∏_{l=1}^s(T²−2cos(θ_l)T+1). The degree-r evaluation matrix on the first r sites has squared determinant |disc Q|. It takes the power-coordinate matrix of width m to the evaluation matrix on that width. The complementary minors of a monic recurrence therefore give R=ln D_{d+2}(Q)−ln D_2(Q), where D_k is the Gram determinant of k coefficient shifts of Q. The right side is a continuous function of the entire angle tuple even when roots merge. Also 0≤ln D₂(Q)≤4r ln 2 since Q is monic and ||Q||₁≤2^r.

Write p_j=2Σ_l cos(jθ_l). Then E p_j²=r, Var p_j²≤C r², and Cov(p_j²,p_k²)=0 when j≠k. To see the last assertion expand the four factors by independent angle labels. A singleton has zero mean; the two cross pairings vanish by orthogonality of cos j and cos k, and the term with all four labels equal has E cos²(jθ) cos²(kθ)=1/4. Thus for nonnegative weights w_j with Σw_j²≤2 the variance of Σw_j p_j² is O(r²), including infinite summable weights by truncation.

Set J=floor(d/[ln d]²), k=d+2, ρ=e^(−1/d). With failure probability O([ln ln(3d)]⁻²) both

    Σ_{j≤J} |p_j|²/j ≥ r ln J−C d ln ln(3d),
    Σ_{j≥1} ρ^{2j}|p_j|²/j ≤ r ln d+C d ln ln(3d)                     (2)

hold by Chebyshev and the two respective expectations. In the lower transport bound for D_k(Q) choose the density

    g(t)=1−k⁻¹ Σ_{j≤J} p_j(e^{ijt}+e^{−ijt}).

It lies in [1/2,3/2] except on an event of probability o(1/ln² d). Indeed at each fixed t the sum is a sum of s independent mean-zero variables, each of absolute value ≤4J and variance ≤8J by cosine orthogonality. Bernstein’s inequality gives probability ≤2exp(−c d/J) for a deviation larger than k/4. A grid of at most C J equally spaced arguments controls the supremum of any degree-J trigonometric polynomial to within a factor of two, by the trigonometric Bernstein derivative inequality and a sufficiently fine absolute spacing. A union bound gives the assertion. This use of the supremum, as opposed to the triangle bound by Σ|p_j|, allows ln J=ln d−O(ln ln d).

With g in this interval, the circle-transport proof of (14) in “How binary occupancy in one interval controls Mahler measure” gives ln D_k(Q)≥Σ_{j≤J}|p_j|²/j−k ln3. The proof only uses the interval bound for g: pushing the k Haar-unitary eigenangles forward in each coordinate costs at most Σ|p_j|²/j+k ln3 in relative entropy and changes the potential expectation to 2Σ|p_j|²/j. It applies to this monic real polynomial without integrality. For the reverse bound use (8), or the raw Szegő upper bound after radial damping together with (12): ln D_k(Q)≤Σ_{j≥1}ρ^{2j}|p_j|²/j−kr lnρ. Here all nodes have modulus one. Combine with (2) and the bound on D₂. To transfer to powers without a boundary regularity assumption, take a slightly wider open strict interval than the closed interval proved in the Haar experiment and apply the lower bound for open sets under equidistribution. This proves (1).

The neutral forms at every such power come from a single real Salem field with the same Galois orbit of reciprocal pairs. Their normalized determinant is typically of order ln d. Any degree-independent upper bound on this determinant in a prescribed positive measure band would have to use the restriction on a, or equivalent additional arithmetic information.
