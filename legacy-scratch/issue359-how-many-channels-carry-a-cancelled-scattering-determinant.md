# How many channels carry the finite scattering determinant?

Let P be a squarefree monic integer unit polynomial of degree d, with roots α_i and H=log M(P). Write b_i=α_i if |α_i|≤1, and b_i=1/conj(α_i) otherwise. Fix 0<ρ<1, put a_i=ρ b_i, and let f(z)=∏(1−conj(a_i)z). The folded multiset can have repetitions. For s=conj(f)/f on the circle, H_s=(ŝ(u+v+1))_{u,v≥0}, W=H_s H_s*, and W_k=Q_k W Q_k, where Q_k retains coordinates k,k+1,…. Write Δ(t)=N_W(t)−N_{W_k}(t), counting eigenvalues strictly above t. The archived Borodin–Okounkov–Geronimo–Case identity gives I=∫₀¹Δ(t)dt/(1−t)=log det(I−W_k)−log det(I−W). At ρ=e^(−1/d), k=d it differs from log D_d(P)−2dH by a quantity in [−d,0], where D_d is the Gram determinant of d consecutive coefficient shifts of P. [Finite scattering identity, (11)–(12)](../research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md).

## Two exact weights on the same spectral shift

Work in the Hardy space of square-summable Taylor coefficients, with unilateral shift S. Set B(z)=∏(z−a_i)/(1−conj(a_i)z), K=H²⊖BH², and A=S* restricted to K. Denote the isometric inclusion by J. Multiplication by B is an isometry and satisfies S(BH²)⊆BH². Thus K is invariant under S*. The identity H_B H_B*=I−T_B T_B*=JJ* follows by splitting the Fourier convolution for |B|²=1 into nonnegative and negative input indices. On the circle s=z^(−d)B, hence H_s=S*^d H_B. Consequently, under the unitary identification S*^k:Q_kH²→H² for the second operator, the nonzero parts come from

    W = J A^d A*^d J*,       S*^k W_k S^k = J A^(d+k) A*^(d+k) J*.   (1)

In fact K consists of the functions v(z)=p(z)/f(z) with deg p<d. To see inclusion, multiplying by conj(B) on the circle gives p(z)/∏(z−a_i), whose Laurent series at infinity has only strictly negative terms. To see equality, K has dimension d: B_a H² is the codimension-one subspace of functions vanishing at a for each simple Blaschke factor, and K_{UV}=K_U⊕UK_V for inner factors. Taking Taylor coefficients identifies K with the full d-dimensional recurrence space for denominator f; its first d samples can be prescribed freely because f(0)=1. In these coordinates A acts by left shift on samples, with characteristic polynomial z^d f(1/z)=∏(z−conj(a_i)). Thus it is invertible even at confluent folded roots. Both lists in (1) have d positive eigenvalues. They are all strictly below 1, since no nonzero v∈K has all its first d samples zero.

In decreasing order let λ_i and μ_i be the two lists. Compression interlacing gives λ_i≥μ_i>0. Integrating the indicator of each interval [μ_i,λ_i) against the two weights gives the identities

    ∫₀¹ Δ(t)dt/t = Σ log(λ_i/μ_i) = −2k log|det A| = 2k(2H−d logρ),
    ∫₀¹ Δ(t)dt/(1−t) = Σ l_i,             l_i=log[(1−μ_i)/(1−λ_i)]≥0.  (2)

Here ∑|log|α_i||=2H because |P(0)|=1. At ρ=e^(−1/d), k=d the first integral is 2d(1+2H). It controls shifts close to zero. The ratio of the second integrand to the first is t/(1−t), unbounded at 1. The first identity alone gives no dimension-uniform upper bound for I/d on a bounded height band.

## A single channel cannot carry the whole lower bound

At ρ=e^(−1/d) put L=−log(1−ρ) and U=dL+2(d−1)H+(d−1)/2. The folded integer discriminant gives Σ_{j≥1}ρ^j |p_j|²/j≤U, p_j=∑ b_i^j. Indeed expand the sum as −Σ_{i,l}log|1−ρ b_i conj(b_l)|. Each diagonal costs at most L. Off the diagonal use |1−ρw|≥√ρ |1−w| (|w|≤1) and |1−b_i conj(b_l)|≥|α_i−α_l|/[max(1,|α_i|)max(1,|α_l|)]. Multiplying over ordered pairs pays at most the last two terms of U, using |disc P|≥1. Cauchy–Schwarz on the logarithm series for f yields sup_{|z|=1}|log|f(z)||≤√(LU).

The Toeplitz product T(s)=T(conj(f))T(1/f) has an inverse of norm at most ||f||∞ ||1/f||∞≤exp(2√(LU)). The Fourier convolution identity I−W=T(s)T(s)* therefore bounds every ordered channel and every first-window deficit by

    0≤l_i≤−log(1−λ_i)≤C_d:=4√(LU).                                   (3)

In particular C_d≪_B √d log(2d) for H≤B. For any k≥1 and threshold v>0 this gives

    #{i:l_i≥v} ≥ (I−dv)_+/C_d.                                        (4)

Each counted pair has λ_i≥1−e^(−v) AND (1−μ_i)≥e^v(1−λ_i). The latter keeps the finite section's cancellation. The comparison pairs are ordered singular values; it does not identify their eigenvectors.

There is a simultaneous subspace version at k=d. Let E_m v give the first m samples in K and let T=E_d A^d E_d^(−1) send the first d samples to the next d. Since E_m*E_m=I−A*^m A^m, (1) gives I=log det(E_{2d}*E_{2d})−log det(E_d*E_d)=log det(I+T*T). The last equality is simply E_{2d}v=(E_d v,T E_d v). From (3), E_d*E_d≥exp(−C_d)I, and E_{2d}*E_{2d}≤I. Hence every log(1+σ_i(T)²) lies in [0,C_d], and their sum is I. At least (I−dv)_+/C_d singular directions jointly satisfy

    Σ_{j=d}^{2d−1}|v_j|² ≥ (e^v−1) Σ_{j=0}^{d−1}|v_j|².               (5)

This holds for every sequence from the corresponding linear subspace. In particular one can take initial d-sample vectors orthonormal in ordinary Euclidean norm. This is a statement about the damped, folded recurrence, which can differ from P.

## Consequence for an arithmetic near-counterexample

Suppose power-stable nontorsion units have log measures H₀→0 and respective degrees d. Fix any h>0. For each source take 2^s comparable to 1/[H₀ log(1/H₀)] and a=ceil(h/(2^(s−1)H₀)); the minimal polynomial P of its power a2^(s−1) has the same degree and H→h. The integral Sylvester lower bound for consecutive dyadic powers, together with the even-column embedding, gives log D_d(P)≥sd log(2)/2. Consequently I/d≥(1/2−o(1))log(1/H₀). For any fixed 0<κ<1/2 and all sufficiently small H₀ the bounds (4) and (5) each give at least

    c_(κ,h) √d log(1/H₀)/log(2d)                                      (6)

channels at v=κ log(1/H₀). This number tends to infinity (bounded-degree Northcott already forces d→∞). In (4) those true ordered pairs improve the deficiency by a factor ≥H₀^(−κ). In (5) an entire subspace of this dimension gains the factor H₀^(−κ)−1 in its next sample window. Every hypothetical sequence of non-torsion units of log measure tending to zero has a power-stable normalization of the same log measure by the norm to its stable power field. [Dyadic power and stable-field arguments, (3)–(4)](../research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md).

The arithmetic lower bound applies to these selected powers. An estimate excluding (6) for them is missing. Neither (2) nor the integer discriminant excludes (6).

## Scope of recent fractal uncertainty estimates

Cohen–Dyatlov's Theorem 1.4 assumes two sets Ahlfors–David regular on the indicated scale interval and a phase with ∂x∂y log|∂x∂yΘ|≠0. This expression is zero for Θ=−xy. Badalucco–Franchi's finite Theorem 1.4 assumes porosity of both cutoffs in the digit tree of Z/p^n, with constants depending on p and the porosity parameter; the original prime field has n=1 with varying p. Jin–Zhang–Zhang's discrete anisotropic theorem has iterated two-dimensional alphabets and conditions on their rows and columns. The exact observation E_d above uses consecutive times and no two-fractal cutoff has been established for this spectrum. [Cohen–Dyatlov, (1.9) and Theorem 1.4](https://arxiv.org/pdf/2609.30261), [Badalucco–Franchi, Theorem 1.4](https://arxiv.org/pdf/2607.11534), [Jin–Zhang–Zhang, Theorem 1.2](https://arxiv.org/pdf/2606.23160).
