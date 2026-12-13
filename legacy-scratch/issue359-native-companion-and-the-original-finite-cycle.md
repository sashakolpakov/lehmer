# Comparing the native shift with the original finite cycle

Let a₀,…,a_m be successive power-basis columns of a monic integral unit polynomial D of degree d, with unimodular shift M. Assume m>d. Set G=Σ_{j<m}a_j a_jᵀ, V=G^(−1/2)[a₀ … a_{m−1}], v_j=G^(−1/2)a_j including v_m, and B=G^(−1/2)MG^(1/2). Then VV*=I and Bv_j=v_{j+1}. Suppose all ||v_j||²≤η≤1/4 for 0≤j≤m. At the slow high-order marks of “Biased packets inside the support of one original binary word”, the all-site leverage section supplies η=Ch for j<m; its proof supplies the same bound at j=m from 1+||v_m||²=det G_{m+1}/det G_m (sum the preceding decreasing increments for m−1). All conclusions apply at the original width. At a marked root x modulo p, B acts on Λ=G^(−1/2)ℤ^d and its index-p kernel sublattice Γ by automorphisms, acting as x on Λ/Γ.

## Trace and signed frequency tests

Let T e_j=e_{(j+1) mod m}, P=V*V, C=VTV*, and ω_l=exp(2πil/m). Take orthonormal Fourier eigenvectors f_l of T with eigenvalues ω_l. Set w_l=||V f_l||². Then 0≤w_l≤1, Σw_l=d. The same weights work for all integers k:

    |Tr M^k − Σ_{l<m} w_l ω_l^k| ≤ C |k|η exp(C|k|η).                  (1)

If an integral Laurent polynomial Q is real and nonnegative on the full grid and the sum over k of |Q_k| times the right side of (1) is strictly less than one, then 0≤Tr Q(M)≤Σ_l Q(ω_l). Both endpoints used in rounding are integers, since the grid sum is m times the sum of coefficients with index divisible by m. The projection P=A*(AA*)^(−1)A is rational for A=[a₀ … a_{m−1}]. Thus σ(w_l)=w_{rl} under σ(ω₁)=ω₁^r.

Indeed BB*=I−v₀v₀*+v_m v_m*. All singular values off one consist of at most one reciprocal pair σ,σ^(−1), since |det B|=1. Also σ²≤1+η. Write u=v_m−v₀. The identities BV−VT=u e_{m−1}* and B−C=u v_{m−1}* give, for k>0,

    B^k−VT^kV*= Σ_{a=0}^{k−1} B^a u v_{(m−k+a) mod m}*.

Each trace is at most 2η σ^a in modulus. For negative powers B^(−1)V−VT^(−1)=−B^(−1)u e₀*, with exceptional column norm ≤2σ√η. The same telescoping with ||B^(−1)||=σ proves (1).

## Distinct grid points for all roots

Counting each root α_i of D with multiplicity, some d distinct indices l_i satisfy

    Σ_i |α_i−ω_{l_i}|² ≤ Cη.                                             (2)

There is also a possibly different injection with

    Σ_i |α_i−ω_{l_i}| ≤ C(√η+η ln(2d)).                                 (3)

Identify the cycle space with ran P ⊕ (ran P)^⊥, identifying ran P with ℂ^d by V. Its top-left block is C. The top-right block has squared Hilbert–Schmidt norm δ=(1−||v_{m−1}||²)||u||²≤4η, by multiplying BV−VT=u e_{m−1}* on the right by I−P. Both off-diagonal blocks have this same squared norm, equal to d−Tr CC*. Both have rank at most one, since I−CC* and I−C*C have the same eigenvalues. For the bottom-right block W, I−W*W is positive of rank at most one and trace δ. Its unitary polar completion W₀ has ||W−W₀||²_HS≤δ and ||W−W₀||₁≤δ, using 1−s≤1−s² at the exceptional singular value s∈[0,1].

In a unitary Schur basis of B, let N retain only the diagonal α_i. Then N is normal and ||B−N||²_HS=Tr BB*−Σ|α_i|²≤σ²+σ^(−2)−2≤Cη², since ∏|α_i|=1. Also ||C−B||_HS=||C−B||₁≤2η. Thus T and the normal N⊕W₀ have squared Hilbert–Schmidt distance ≤Cη. The squared distance between two normal matrices equals the sum of squared eigenvalue differences weighted by the doubly stochastic matrix of squared eigenbasis overlaps. Decomposing this matrix into permutations gives a permutation of no greater cost. Restrict to the top d eigenvalues to obtain (2).

For (3), B−N is the strict upper part of B−(B*)^(−1) in Schur coordinates, since the second term is lower triangular. The latter difference has trace norm ≤2(σ−σ^(−1))≤Cη by singular value decomposition. Strict upper projection has trace-class operator norm ≤C ln(2d): conjugate by diag(1,e^{it},…,e^{i(d−1)t}) and integrate against the appropriate one-sided sum of d−1 characters. The kernel has normalized L¹ norm O(ln(2d)) by integrating min(d,1/|sin(t/2)|). Put N₀=diag_Schur(α_i/|α_i|). The sum of positive log root moduli is ≤ln σ by taking the exterior power corresponding to the expanding eigenvalues, of operator norm ≤σ. Contracting moduli have the same total negative log. Since all moduli lie between σ^(−1) and σ, ||N−N₀||₁≤Cη. Thus T and N₀⊕W₀ are unitaries at trace-norm distance O(√η+η ln(2d)).

Two unitaries at trace-norm distance L have an eigenangle pairing of total circular arc length ≤πL/2. Write U₁=exp(iK)U₀ with K Hermitian with spectrum in [−π,π], so ||K||₁≤πL/2. Follow the eigenangles of exp(itK)U₀. At simple eigenvalues the derivatives are diagonal entries of K in an orthonormal eigenbasis, of summed absolute value ≤||K||₁. One may perturb U₀ to have simple spectrum at t=0, keeping K fixed: the analytic discriminant has only finitely many zeros on [0,1], and branches join continuously. Pass to a fixed permutation as the perturbation tends to zero. Chord length is at most arc length. Adding the total radial cost proves (3).

For an angular arc J, let n_D(J) count actual root arguments with multiplicity and n_m(J) count all original m-grid points in J. An enlargement by r at each end adds at most O(1+mr) grid points. Roots matched outside this enlargement cost Ω(r²) individually in (2) for 0<r≤1 since |α_i|≥σ^(−1). Optimizing gives n_D(J)≤n_m(J)+C[1+(m²η)^(1/3)]. From (3) the error can also be bounded by C[1+√(m(√η+η ln(2d)))], using trivial counting when the optimal enlargement exceeds one. These errors compare with the m-grid count. The matching supplies no Galois-invariance of its subset and no unconditional exponential growth of binary support.
