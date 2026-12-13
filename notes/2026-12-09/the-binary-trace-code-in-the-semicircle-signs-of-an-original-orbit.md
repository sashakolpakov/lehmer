# The binary trace code in the semicircle signs of an original orbit

Let p be a sufficiently large prime, n=⌈log₂p⌉, and x∈𝔽ₚ of multiplicative order greater than √p. Let b be the maximum size of a subset of the first n powers on which all binary sums are distinct, and write β=b/n. Fix 0<κ<1/2. Choose a≠0 and a consecutive exponent interval I with p^κ<|I|≤ordₚ(x). At site j<n choose any fixed half-open semicircle J_j in the circle of turns ℝ/ℤ. For S uniform on I, the observed word is X_j=1_{J_j}(a x^{S+j}/p), with residues interpreted modulo p.

When β is sufficiently small in terms of κ, there is a marked irreducible nontorsion unit polynomial P, with d=deg P≤3b and H=ln M(P)≤Cβ. For a root α write O=ℤ[α]. Choose a Haar-random additive character λ:O→ℝ/ℤ and put Y_j=1_{J_j}(λ(α^j)). There is a coupling of the two full words such that

    Pr(X_j≠Y_j) ≤ ε = Cκ exp(−cκ/β)     for every j<n.                   (1)

The same P works for every choice of a, I and the semicircles. The coupling may depend on those choices. We take β sufficiently small that ε<1/2.

For any nonempty mask A of s sites, let C_A be the linear code of words (u(α^j))_{j∈A} as u varies over all additive maps O→𝔽₂. Its rank r_A is the dimension spanned by these powers in O/2O. Write X_A mod C_A for the coset containing the observed subword, and h₂ for the binary entropy in nats. Then

    0 ≤ r_A ln 2 − H(X_A | X_A mod C_A) ≤ s h₂(ε).                      (2)

Equivalently this deficit is the relative entropy of the observed law with respect to the law uniformized separately on each of its cosets, preserving their original probabilities. The statement averages over these cosets. In particular, if J⊂[0,n) is nonempty, then

    |𝔼 (−1)^{Σ_{j∈J} X_j}| ≤ 2|J|ε
    unless P mod 2 divides Σ_{j∈J} T^j in 𝔽₂[T].                          (3)

Thus every significant parity bias at one marked multiplier, including biases observed on different cosets and different exponent intervals, constrains the same mod-two polynomial.

## Coupling the uniform field and the native character

The rank-sensitive source theorem supplies the stated P with P(x)=0 mod p. Its proof provides a width t≥n and a rational subspace V⊂ℝ^t spanned by coefficient vectors vanishing at α. In V⊥ the projected lattice Γ=proj_{V⊥}L has every rank-i sublattice of covolume at least exp(wi), with w≥c/β. Here L is the full modular relation lattice of the t sites at x. Put k=dim V⊥≥1. Its dual lattice Γ* equals L*∩V⊥. Every element of L* reduces modulo ℤ^t to the vector (l x^j/p)_{j<t} for one l∈𝔽ₚ, because these are all the characters of ℤ^t/L. [Rank-sensitive prime source and lattice](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Character lift on the same source](one-sign-sequence-measures-dissociation-on-every-original-prime-word.md#how-accurately-prime-characters-sample-a-native-source)

Fix arbitrary weights v_j≥0 with sum one. Lift the Haar character to real arguments on the integral power basis of O. The resulting phase vector z over the first t powers lies in V⊥. On V⊥ use the norm whose square is Σ_{j<n}v_j h_j²+||h||₂²/k. For a standard Gaussian in this subspace each coordinate has variance at most one, so the expectation of the squared norm is at most two. The norm covering theorem applied to exp(w)Γ* gives y∈Γ* with Σ v_j(z_j−y_j)²≤C exp(−2w). Its hypothesis holds since the dual exp(−w)Γ has all sublattice determinants at least one. Real lifts on the basis may be selected in [0,1), and the first eligible y in an enumeration gives a measurable choice. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

Let l₀ be the field frequency represented by y. Add an independent uniform frequency u∈𝔽ₚ to l₀, and add its native character to λ by composition with reduction O→𝔽ₚ. The two resulting marginals are uniform on the field and Haar on the native torus, respectively. Conditional on z,y, the common random shift of coordinate j is uniform on the p-grid. The symmetric difference of the two offset semicircles consists of at most two arcs with total length at most 2||z_j−y_j||_{ℝ/ℤ}. Its grid fraction is at most this plus 4/p. Weighted Cauchy–Schwarz bounds the expected weighted sign discrepancy by C(exp(−w)+1/p). No independence between coordinates is needed.

## Coupling the orbit to the uniform field

Bourgain's incomplete geometric sum theorem gives Δ=max_{l≠0}|𝔼 exp(2πil a x^S/p)|≤C p^(−γ), with γ>0 depending only on κ, uniformly in I and a. Each nonzero site on the orbit therefore lands in any arc of length u with probability at most u+C[Δ ln(2p)+1/p]. Indeed its indicator on the p-grid has Fourier coefficient one-norm O(ln(2p)) by summing a geometric progression, and the grid mean differs from u by at most 2/p. [Bourgain, Theorem 3.2 with one term](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

For Q=⌊exp(c/β)⌋ with c>0 small in terms of κ, set q_j=1+⌈Q n v_j⌉. Let B count the endpoints with site j allowed the digits 0,…,q_j. The anisotropic digit-box inequality bounds ln B by ln|S_n(x)| plus the maximum of Σ_{j∈D}ln q_j over binary dissociated masks D, where S_n(x) is the binary subset-sum set. The binary Sauer bound and concavity give

    ln B ≤ b ln(e n/b)+b ln(2+Qn/b) ≤ (γ/2) ln p.                         (4)

Here m ln(2+Qn/m) increases with m, and first c and then β are taken sufficiently small. [Anisotropic digit-box inequality (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-the-dissociated-rank-changes-with-the-digit-width.md) · [Finite-orbit smoothing for maxima](detecting-binary-growth-by-a-fixed-sign-sequence-on-one-multiplicative-orbit.md#every-frequency-is-approximated-on-every-long-orbit-interval)

On the additive field let G(z)=∏_j cos^{2q_j}(π z x^j/p) and g₀=𝔼_uniform G. The Fourier coefficients of G are nonnegative and sum to one. Its uniform mean is the collision probability for independent fair binomial digits with the stated site widths, hence g₀≥1/B. Give Z density G/g₀ relative to the uniform field, independently of Y₀=a x^S. The density of Y₀+Z relative to the uniform law differs from one pointwise by at most Δ/g₀. This follows by convolution and the Fourier coefficient one-norm of G. In particular its total variation distance from uniform is ≤C p^(−γ/2).

Let D_v(z)²=Σ v_j ||zx^j/p||_{ℝ/ℤ}². Since G(z)≤exp(−c₁Qn D_v(z)²), the noise law satisfies Pr(D_v(Z)²>t)≤min(1,B exp(−c₁Qnt)). Integration and (4) give 𝔼 D_v(Z)²≤(ln B+1)/(c₁Qn)≤C/Q. Conditional on Z, the signs of Y₀ and Y₀+Z at site j can differ only on two arcs of total length at most 2||Zx^j/p||_{ℝ/ℤ}. The orbit arc discrepancy and Cauchy–Schwarz yield expected weighted mismatch at most C[Q^(−1/2)+Δ ln(2p)+1/p]. Couple Y₀+Z to the uniform field at an additional expected cost ≤C p^(−γ/2), and join with the native coupling already established. This is ≤ε since ln p≥c₂n≥c₂/β.

For each v we now have a coupling with weighted mismatch at most ε. The polytope of joint laws of the two binary words with the specified marginals is compact and convex. Minimax against the simplex of weights gives one coupling with maximum coordinate mismatch at most ε, proving (1).

## What the two-torsion translations detect

Adding the character u/2 to a native Haar character preserves Haar probability and flips precisely the bits of the codeword belonging to u. Thus Y_A is uniform within each coset that it occupies. Put F=X_A⊕Y_A under (1). Subadditivity and (1) give H(F)≤s h₂(ε). Once F is given the translation bijects both words and their cosets, whence

    H(X_A | X_A mod C_A) ≥ H(Y_A | Y_A mod C_A,F) ≥ r_A ln 2−H(F).

This proves (2). The native expectation of the Walsh parity on J vanishes whenever some translated codeword flips this parity. All translated codewords fix it precisely when Σ_{j∈J} α^j=0 in O/2O. Since O/2O=𝔽₂[T]/(P mod 2), the latter condition is the polynomial divisibility in (3). A coupling error on any site of J changes a signed expectation by at most two, giving (3).

For example, suppose several masks of size at most s have observed absolute Walsh bias ≥τ>0, and g is the degree of the greatest common divisor of their mask polynomials over 𝔽₂. Either β≥cκ/ln(Cκ s/τ), or the same P mod 2 divides their gcd and hence d≤g. In the second case H≤Cβ and Dobrowolski give β≥c[ln ln(5+g)/ln(2+g)]³, with an absolute constant adjusted on bounded degrees. If the gcd is one, the first alternative is forced. If that gcd divides T^r−1 for some r≥1, the second alternative also gives α^r−1∈2O and α^{2r}−1∈4O. The last value is nonzero. Its absolute norm is at least 4^d and at most 2^d exp(2rH). Consequently d ln 2≤2rH in this case. Binary support is always at least 2^b. A general lower bound from this test still requires producing suitable observed biases on the eligible orbits. [Dobrowolski's estimate](https://doi.org/10.4064/aa-34-4-391-401)
