# Testing a wider digit alphabet on the original binary word

Let G be a discrete abelian group, T an automorphism of G, and v an element of G. At position i the input vector is T^i v. Write X_s for the sum of independent fair binary digits at positions 0 through s−1, with X_0=0. For any finite law W write E₂(W)=−ln Pr(W=W′) for an independent copy W′. The argument applies to every multiplier in a prime field and to a nonzero algebraic unit in its native power order.

Fix 1≤m≤N and a nonempty set D⊂{0,…,m−1}. Write L=N−m+1. For each j∈D choose an integer q_j≥2. Let U_j be independent and uniform on {0,…,q_j−1}, independent of all binary digits, and set Z=Σ_{j∈D} U_j T^j v and S=Σ_{j∈D}q_j. For every integer t≥0 one has

    E₂(X_{t+N}) ≥ (1/L) Σ_{a=0}^{L−1} E₂(X_t+T^{t+a}Z) − S²/(3L).        (1)

The sum within each entropy on the right uses independent inputs. The reserve for the wider digits consists of the N original binary positions following the first t bits. Each comparison in the average uses the same prefix law. In particular t=0 gives E₂(X_N)≥E₂(Z)−S²/(3L). If q_j=q and the q-ary sums on D are all distinct, this yields |D|ln q−|D|²q²/(3L). In that particular bound q of order √(L/|D|) gives a gain of order ln(L/|D|) per independent direction when that ratio grows. General (1) uses the actual collision law and permits any number of digit collisions.

## Distributing the Fourier cost over translated masks

For j∈D choose z_j>0, put r_j=exp(−z_j), and on the same digit interval give k probability proportional to r_j^k. Denote the resulting independent-digit endpoint by Z_g. The normalized transform of one such digit satisfies, at angle θ,

    |φ_j(θ)|² ≥ (1−r_j)²/|1−r_j exp(iθ)|²
              = [1+b_j(1−cos θ)/2]⁻¹ ≥ |cos(θ/2)|^{2b_j},
    b_j = 1/sinh²(z_j/2).

The first inequality uses |1−r_j^{q_j}exp(iq_jθ)|≥1−r_j^{q_j}. For the last, if y=(1−cos θ)/2 then (1−y)^{b_j}≤exp(−b_j y)≤1/(1+b_j y). Suppose Σ_j b_j≤L. Write θ_i for the phase of any dual character at position i and put F=|φ_{X_t}|². At each physical reserve position i, the sum of b_j over the pairs (a,j) with i=t+a+j is at most Σ_j b_j. Thus pointwise on the dual group

    F ∏_{t≤i<t+N} |cos(θ_i/2)|²
       ≤ ∏_{0≤a<L} [ F ∏_{j∈D} |φ_j(θ_{t+a+j})|² ]^{1/L}.

Integration against probability Haar measure and Hölder's inequality give (1) with Z_g in place of Z and with zero subtracted error. Fourier orthogonality identifies each integral with the collision probability of the displayed law.

## Comparing the actual collision laws

For two independent digits in one alphabet, the ratio of the signed-difference mass at k for the geometric law to that for the uniform law is proportional to sinh[(q−|k|)z]/(q−|k|) on |k|<q. This follows by summing a finite geometric series from the two input weights. Since sinh y/y increases for y>0, the maximum is attained at k=0 and equals

    q tanh(z/2)coth(qz/2) ≤ (qz/2)coth(qz/2) ≤ 1+q²z²/12.

For the final inequality multiply x coth x≤1+x²/3 by sinh x and compare power series: the coefficient of x^{2l+1} in 3(x cosh x−sinh x) is 3(2l)/(2l+1)!, at most 1/(2l−1)! for l≥1. Pointwise domination of every signed difference carries over to their joint product. Summing it on the collision event, also over the independent signed prefix, bounds each geometric collision probability by the corresponding uniform collision probability times exp(Σ_j q_j² z_j²/12). Take z_j=2√(S/(L q_j)). Then b_j≤4/z_j², their sum is at most L, and the logarithmic cost is S²/(3L). This proves (1).

## Near-one correlations

The same kernels also give a direct bound in terms of observed shifts. On the dual of G let f be any probability density, let D(f) be its relative entropy to Haar measure, and put d_j=∫(1−cos θ_j)f. If the q_j-ary sums on the chosen sites are all different, the product of the kernels |φ_j(θ_j)|² divided by their respective constant coefficients has Haar integral one. Use the entropy variational inequality for this product, the displayed lower bound on |φ_j|², and Jensen's inequality. With z_j=1/q_j the result is

    D(f) ≥ Σ_{j∈D} [ln(c q_j)−ln(1+2q_j² d_j)]

for an absolute c>0: the constant coefficient of |φ_j|² is at most e²/q_j. For the fair binary law take f=|φ_{X_N}|²/Pr(X_N=X_N′), so d_j=1−Pr(X_N−X_N′=T^j v)/Pr(X_N=X_N′). The exact identity E₂(X_N)=D(f)+∫ f Σ_{i<N}(−ln cos²(θ_i/2)) gives Σ_{i<N}d_i≤2E₂(X_N). Averaging translates of D inside the initial N positions therefore tests these logarithmic costs directly. Digit-box properness is an additional arithmetic input for this last inequality; (1) quantifies the fully aliased case.

## Retaining a Shannon entropy increment

Let H denote Shannon entropy in nats, and let Y be any independent finitely supported starting law. Use the original N positions for X_N and the same D, L, q_j, Z as above. Define B=Σ_{j∈D}q_j² and A=L⁻¹Σ_{a=0}^{L−1}[H(Y+T^a Z)−H(Y)]. Then, for every choice of digit collisions,

    H(Y+X_N)−H(Y) ≥ [1−exp(−L/(24 B))] A.                             (2)

In particular one can retain a contiguous earlier prefix by rotating the N-site reserve and every test by the same fixed power. The bound makes a relative comparison with the gain over this prefix, including when that gain is small.

To prove (2), write I_q(μ,g)=H(W+Ug)−H(W) for a base law μ of W and an independent digit uniform on 0,…,q−1. The quantity is I(U;W+Ug), so independent convolution of μ only decreases it. For q=2 it is the Jensen–Shannon divergence of μ and its translate by g. For any two probability masses μ,ν that divergence lies between one quarter and one times ||√μ−√ν||₂². Indeed relative to their pointwise average write the masses as 1±v. The two pointwise quantities become K(v)=[(1+v)ln(1+v)+(1−v)ln(1−v)]/2 and 2(1−√(1−v²)). The bounds v²/2≤K(v)≤v² follow by integration of K″(v)=1/(1−v²) for the lower bound and ln(1+t)≤t for the upper. The second quantity is between v² and 2v². Hence I₂(μ,bg)≤4 b²I₂(μ,g) for positive integers b, by the triangle inequality along b successive translates.

For Q=2^l, write its uniform digit as the sum of l independent weighted fair bits. Summing their marginal gains and using independent convolution gives I_Q(μ,g)≤4(Q²−1)I₂(μ,g)/3. For arbitrary q≥2 take the smallest such Q≥q and condition its digit on membership in the first q positions. The mutual-information chain rule gives I_Q≥(q/Q)I_q, even if different digit values yield the same group element. Since Q<2q this proves I_q≤(32/3)q² I₂, in particular I_q≤24q² I₂.

For a fixed physical mask J⊂{0,…,N−1} let W_J=Y+Σ_{i∈J}B_i T^i v with independent fair bits, and put F_J=H(W_J)−H(Y). Let F(s)=E F_J when each position is retained independently with probability s, taking this entropy with the mask revealed. For every J and a,

    H(Y+T^a Z)−H(Y) ≤ F_J + 24 Σ_{j∈D} q_j² I₂(law W_J,T^{a+j}v).

Adding the true digits in J on the left can only increase its entropy. On the right, break the wider menu into independent digits and apply the scalar estimate and data processing to their successive gains. For each i, convolution gives I₂(law W_J,T^i v)≤I₂(law W_{J without i},T^iv). The sum over i of the expectations of the rightmost quantities equals F′(s), by differentiating the multilinear expectation of F_J. After summing over all L translates, each fixed physical site receives total coefficient at most B. Consequently A≤F(s)+(24B/L)F′(s) throughout [0,1]. Integration with F(0)=0 gives (2). This proof never adds information from separate readings of the same input bits.
