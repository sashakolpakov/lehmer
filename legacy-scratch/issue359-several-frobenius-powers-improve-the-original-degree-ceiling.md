# Several congruent power polynomials improve the degree ceiling at the original prime

For a nontorsion algebraic unit α let d=[Q(α):Q] and let E_n(α) be minus the logarithm of the collision probability of a fair binary word on its first n powers. There is an absolute constant C such that, in every degree and signature,

    E_n(α) / d ≥ ln(1+n/d) − C sqrt(ln(2+n/d)).                          (1)

At a high-order multiplier of a prime field, (1) improves the leading constant two in the known upper bound on the degree of each nontorsion factor of the lifted relation. The proof uses several tests on prefixes of the same physical word and bounds their average by their maximum.

## A simultaneous lattice estimate

Let k≥2 and let F_0,…,F_{k−1} be pairwise coprime monic integral polynomials of the same degree d with unit constant terms. Suppose they coincide coefficientwise modulo q=2r, where r≥1 is an integer. Set t_i=2^i r, σ_i²=(t_i+1/2)/2, m=(k−1)d, and let L_i be the integral coefficient vectors of multiples of F_i below degree kd. Write Θ_i=Σ_{v∈L_i} exp(−||v||²/(2σ_i²)). Then, with an absolute C,

    Σ_i ln Θ_i ≤ (m/2) Σ_{1≤i<k} ln t_i + C d k².                     (2)

Draw independent centered lattice Gaussians V_i of these parameters. Let B be the event that coordinates 0 through m−1 are identical for all samples. Each multiple V_i=F_i A_i has deg A_i<m. On B, reduce in (Z/q)[T]/T^m and divide by the common unit F_i to see that all A_i agree coefficientwise modulo q. Each V_i−V_0, i≥1, has zero first m coordinates and has its remaining d coordinates in qZ. These k−1 differences jointly determine the tuple of vectors: an element of the kernel would be one polynomial of degree below kd divisible by all pairwise coprime F_i, hence zero.

Since Σ_{i≥1}σ_0²/σ_i² is absolutely bounded by comparison with Σ2^{−i}, we have

    Σ_{i≥1} ||V_i−V_0||²/σ_i² ≤ C Σ_{i≥0} ||V_i||²/σ_i².

Thus the unnormalized weight on B is bounded by the product over i≥1 of [Σ_{a∈Z} exp(−q²a²/(Cσ_i²))]^d. Its logarithm is O(dk²) uniformly for r≥1: comparison with the Gaussian integral bounds each one-dimensional factor by 1+Cσ_i/q ≤1+C2^{i/2}.

For any lattice L in its span V and parameter σ, Poisson summation gives the characteristic function φ_L(t) as the quotient of the dual Gaussian sums with centers proj_V(t) and 0 and exponent −2π²σ²||⋅||². Pairing each z∈L* with −z gives φ_L(t)≥exp(−2π²σ²||proj_V(t)||²)≥exp(−2π²σ²||t||²), with real, positive values everywhere. Character orthogonality for the k−1 equalities expresses Pr(B) as the integral over k−1 independent m-dimensional unit tori of

    φ_{L_0}(−Σ_{i≥1} u_i,0) Π_{i≥1} φ_{L_i}(u_i,0).

Restrict the centered representatives coordinatewise to |u_{i,j}|≤1/[4(1+σ_i)]. Here Σ_{i≥1}σ_i²||u_i||²≤Ckm. Also σ_0 Σ_{i≥1}(1+σ_i)^{-1}≤C by geometric growth, so σ_0²||Σ_{i≥1}u_i||²≤Cm. The integrand is at least exp(−Ckm) and is nonnegative outside. The box volume is Π_{i≥1}[2(1+σ_i)]^{-m}. Hence −ln Pr(B)≤m Σ_{i≥1} ln(1+σ_i)+Ckm. Combining with the upper weight and using ln(1+σ_i)≤(1/2)ln t_i+C proves (2).

## Taking powers without losing the original dimension

Let β_j=α^{2^j}, e_j=[Q(α):Q(β_j)], P_j its minimal polynomial, and s_j=2^j/e_j. The effective stride s_j takes every dyadic value. It stays put at a degree drop, when e_{j+1}=2e_j, and doubles at a stay of the degree, when e_{j+1}=e_j. Form the degree-d polynomial G_j(T)=P_j(T^{e_j}).

At a drop P_j(T)=P_{j+1}(T²) by comparing degrees and evaluating at β_j, so G_j is exactly unchanged. At a stay P_j≡P_{j+1} modulo 2s_j. Indeed their e_j-th powers are full characteristic polynomials congruent modulo 2^{j+1}: each signed coefficient is a trace of a power of an integral exterior-power matrix. In the trace expansion group cyclic index words by their least period 2^a. The longest orbits have size 2^{j+1}. The shorter contributions compare by u^{2^b}≡u^{2^{b−1}} mod 2^b for their integer primitive weights u. Modulo two, Frobenius injectivity implies P_j≡P_{j+1}; all intermediate factors P_j^{2^a}+P_{j+1}^{2^a} of their e_j-th-power difference have even coefficients and leading coefficient two. Minimum coefficient valuations at 2 add under products, which removes precisely the factor e_j from the modulus. Substitution gives the same congruence for G_j,G_{j+1}.

Now choose r dyadic. At each stride t_i=2^i r take the last j with s_j=t_i, and put F_i=G_j. They all agree modulo 2r by the preceding identities. Each root z of F_i has absolute logarithmic Weil height h_W(z)=h_W(β_j)/e_j=t_i h_W(α), by conjugation invariance and h_W(v^a)=a h_W(v). This is strictly increasing since α is nontorsion. Thus no two F_i share a root. We use their integral coefficient kernels even when some F_i is reducible.

For a monic polynomial F let U_{t,w}(F) denote the probability that F divides a polynomial of w independent signed digits of law p_t(a)=4^{−t} binom(2t,t+a). For F_i=P_j(T^{e_j}), splitting the kd sites into e_j residue classes shows that U_{t_i,kd}(F_i) is U_{t_i,kd/e_j}(P_j)^{e_j}. Indeed the integral algebra Z[T]/F_i is a free module over Z[Y]/P_j(Y), Y=T^{e_j}, with basis the first e_j powers of T, and the input digits in different classes are independent.

Furthermore E_{kd t_i}(α)≥−ln U_{t_i,kd}(F_i). To see this with the original binary sites, put e=e_j and t=t_i. Index the original physical prefix by a+te b, 0≤a<te, 0≤b<kd/e. Group a by a=le+c, 0≤l<t, 0≤c<e. On the character torus of the native order, Hölder across l bounds the original fair collision integral by the geometric mean of the integrals in which a single group's squared cosines are raised to the t-th power. For each l the e lattices α^{le+c}Z[β_j] are in direct sum since 1,α,…,α^{e−1} are independent over Q(β_j). Restriction of Haar characters gives independent Haar characters of these e summands. Thus each of the powered integrals is exactly U_{t,kd/e}(P_j)^e, as required.

Finally the exact binomial ratios give p_t(a)/p_t(0)≤exp(−a²/(t+1/2)), by summing 2 atanh((v−1/2)/(t+1/2)) for 1≤v≤|a|≤t. For b(t)=−ln p_t(0) we have b(t)=(1/2)ln t+O(1). Consequently U_{t_i,kd}(F_i)≤exp(−kd b(t_i)) Θ_i. If n≥kd 2^{k−1}r, the monotonicity of collision entropy under independent convolution shows k E_n≥Σ_i E_{kd t_i}(α). Applying (2) yields

    k E_n/d ≥ (k/2) Σ_{i≥0}ln t_i − ((k−1)/2) Σ_{i≥1}ln t_i − C k²
            ≥ (k−1/2) ln r − C k².                                    (3)

Both sums only run through i=k−1. Set L=ln(n/d). For L≥4, choose k=max(2,floor(sqrt L)) and the largest dyadic r≤e^L/(k 2^{k−1}). This choice has ln r≥L−Ck. Thus (3) proves (1); bounded or negative L are covered by nonnegativity after enlarging the absolute constant.

At sufficiently large prime p and multiplier x of order greater than √p, let N=ceil(log₂p), E=E_N(x), h=E/N. For sufficiently small h the original full plateau polynomial D has degree d_D≪E/ln(2+1/h) and gives E*=E+C d_D ε(h)≥E_N(α) for each nontorsion irreducible factor with root α. Here ε(h)=exp(−c exp(c′/h)). In particular N/d≫ln(2+1/h)/h and E*/E=1+O(ε(h)/ln(2+1/h)). Writing L_0=ln(1/h) and applying (1) to L≥L_0+ln L_0−O(1), using monotonicity of L−C sqrt(L) for large L, gives

    d ≤ [1+O(L_0^{−1/2})] E / ln(1/h).                                (4)

This applies separately to every nontorsion irreducible factor. It supplies an additional term of the order of the balanced-basis lower bound for the original word. It does not give a positive rate uniform in n/d, or bound the full plateau degree by (4) when D is reducible.

Archive inputs: “Which power relations can approach the degree ceiling at a slow prime?”, (1) and the independent original lanes; “How much an added block reduces collision at a slow prime multiplier”, (3) for the transfer comparison.
