# The height outside a marked factor and its polynomial discriminant

Let p be sufficiently large, ord_p(x)>√p, N=ceil(log₂ p), E the fair binary collision entropy at x on its first N powers, and h=E/N sufficiently small. Take the full plateau polynomial D, put d_D=deg D and H_D=ln M(D), and let P be any irreducible factor with P(x)=0 modulo p. Write d=deg P, H=ln M(P), L=ln(N/d), g=ln(d/|disc P|^{1/d}), and ε=exp[−c exp(c′/h)]. The plateau estimates give d_D≪E/ln(2+1/h), H_D≪h. Such a P is nontorsion: if P=Φ_q then the order of its residue divides q, while φ(q)≥√(q/2) would exceed d_D. Projection from the coefficient lattice modulo D to that modulo P and then to F_p gives E_J(x)≤E_J(P)≤E_J(D)≤E_J(x)+C min(d_D,|J|)ε for every mask J. All constants below are absolute.

At the full physical width the marked factor and the factor left over satisfy

    h − H ≤ (d/(2N))g + O(h/ln L),
    0 ≤ ln M(D/P) ≤ (d/(2N))g + O(h/ln L+h³+d_D ε/N).                (1)

In particular, when max(g,0)=o(E/d) along a slow sequence, H/h→1 and ln M(D/P)=o(h). Conversely either H≤(1−θ)h or ln M(D/P)≥θh, for any fixed θ>0, requires g≥(2θ−o(1))E/d, and E/d≥(1/(4 ln2)−o(1))ln(1/h) ln ln(1/h). All assertions apply to each marked P individually. The second inequality bounds the logarithmic Mahler measure of the complete remaining factor, with all multiplicities. Torsion factors carry zero in this accounting.

## The upper estimate at the factor

Let A_N consist of the first N power columns in the integral power basis modulo P and G=A_N A_Nᵀ. The collision entropy is bounded above by the Shannon entropy. Adding independent uniform noise on the centered unit cube preserves the discrete entropy as differential entropy, since distinct integer translates have disjoint interiors. The smoothed covariance is G/4+I/12≤G/3 since the first d columns are the identity. Gaussian maximal entropy gives E_N(P)≤½ ln det G+O(d). In all d complex embeddings the Vandermonde change of basis multiplies the determinant of G by |disc P|. At a root z the squared row norm is at most N max(1,|z|)^{2(N−1)}. Hadamard then gives

    E≤E_N(P)≤N H+(d/2)(L+g)+O(d).

The merged-power estimate (1) on P gives E_N(P)/d≥L[ln L−ln ln L−O(1)]/(4 ln 2), while E_N(P)≤E+C d_D ε. We have L≥ln(1/h)+ln ln(1/h)−O(1)→∞. Therefore dL≪E/ln L, which proves the first inequality of (1), including the displayed lower bound on E/d.

## A full-word lower estimate at the entire polynomial

For any monic integral unit polynomial F of sufficiently small logarithmic Mahler measure u>0, the archived seven-site density estimate gives, at every width n,

    E_n(F) ≥ n[u−(113/2940)u³−O(u⁴)].                                (2)

Here are the endpoint details, which avoid a dimension error at the unconditioned full word. Form the companion A of the real polynomial of all strictly contracting roots of F with their algebraic multiplicities. Normalize the cyclic vector z by the convergent controllability Gramian, so AAᵀ=I−zzᵀ, |det A|=e^{-u}. The cyclic companion and its Gramian remain available for repeated roots. For s=e^{2u}−1, the symmetric seven-site integer law U_s has nonnegative characteristic function dominating that of the fair signed difference. Integrate on the character torus of Z[T]/F. The original return probability is at most that with independent U_s digits. For Z_n=√2 Σ_{i<n} A^i z U_{s,i}, a full return of the new word implies Z_n=0. For the scale b_s of the density estimate its probability is consequently at most E exp(−b_s²||A^{-n}Z_n||²/2), with coefficient one. In the evolution Y↦AY+b_s√2 zU_s from a standard Gaussian, the ratio of its n-step density at zero to the standard density there is exactly e^{nu} times this expectation, by conditioning on the digits. The seven-site input bounds the ratio by K_s^n with ln K_s=(113/2940)u³+O(u⁴). This proves (2) in every signature and at every multiplicity. For u=0 nonnegativity suffices.

Apply (2) to D and the full-mask plateau comparison: H_D≤h+O(h³+d_D ε/N). Subtract H, use ln M(D/P)=H_D−H, and insert the first inequality of (1). Since ε d_D/E→0 and 1/ln L→0, both dichotomy statements follow. This provides a necessary lower bound on polynomial discriminant deficiency when height is lost at the marked factor. An upper bound on g at this scale has not been established.

Archive inputs: “How much an added block reduces collision at a slow prime multiplier”, full-mask (3) and the Gaussian evolution in “A block at almost the full Mahler rate”; “Biased binary differences and the largest polynomial residue class”, the seven-site characteristic-function and density estimates; “What random thinning retains at one slow prime multiplier”, the Vandermonde Gram bound (4); “Merging congruent power relations on one original binary word”, (1)–(4).
