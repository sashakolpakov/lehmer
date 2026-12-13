# Dyadic collision losses add above the terminal prediction bound

Let α be an algebraic integer unit, d=[Q(α):Q]. For β_j=α^{2^j} put O_j=Z[β_j], δ_j=deg β_j, e_j=d/δ_j and r_j=2^j/e_j. Call j a same-degree step if δ_{j+1}=δ_j. Otherwise δ_{j+1}=δ_j/2. The e_j double at the latter steps; the r_j double precisely at the same-degree steps. Fix J, let R=r_J and use physical width M=2dR=2^{J+1}δ_J. Write E_M(α) for minus the log of the original fair binary collision probability, and b(t)=−ln[4^{−t}binom(2t,t)] for positive integers. Let U_{r,w}(β) be the probability of zero for a sum on 1,β,…,β^{w−1} with independent signed stacked digits Bin(2r,1/2)−r.

At a same-degree step the finite additive quotient Q_j=O_j/O_{j+1} has invariant factors m_{1,j}|…|m_{δ_j,j}, including ones. Put t_j=dim_F₂(Q_j/2Q_j). With an absolute constant C put c_R=min(1,C/√R), φ_R(t)=t−ln[1+c_R(exp(t)−1)] for t≥0. In particular φ_R(0)=0; for sufficiently large R one has φ_R(ln m)≫min(ln m,ln R) uniformly for integers m≥2. Then

    E_M(α) ≥ e_J[−ln U_{R,2δ_J}(β_J)] + Σ_{j<J, same} e_j A_j,
    A_j=max{Σ_i φ_R(ln m_{i,j}),   t_j ln[2/(1+2^{−R})]}.             (1)

The terminal term, with its factor e_J, is at least d b(2R), the exact balanced repeated-basis benchmark at this physical width. It may also retain the full previous binomial prediction estimate and its positive excess. All summands in (1) occur together on the same original digits.

## The exact split and an estimate for the common endpoint

To split at β with current width 2w, let L=Z[β²] and let ν be the native even-lane distribution for w independent signed stacked digits of parameter r. Extend measures by zero to the containing order. At a degree drop L and βL are independent over Q, so U_{r,2w}(β)=U_{r,w}(β²)^2. At a same-degree step put π(z)=ν(z)^2/Σ_yν(y)^2. Symmetry and binomial convolution give Σν²=U_{2r,w}(β²). Splitting the original sum then gives the exact identity

    U_{r,2w}(β)=U_{2r,w}(β²) · a,    a=Σ_z √[π(z)π(β^{-1}z)].          (2)

Thus a is a Hellinger affinity. Put S=L∩βL. Since β²L=L, multiplication by β permutes S. Cauchy–Schwarz gives a≤π(S), and multiplication by β gives L/S≅Q_j since Z[β]=L+βL and β^{-1}L=βL.

For any additive character χ:L→R/Z put t_i=χ(β^{2i}) for 0≤i<w. With g_r(t)=cos^{4r}(πt/2)+sin^{4r}(πt/2) we have

    0≤π̂(χ)≤∏_{i=0}^{w−1}g_r(t_i).                                    (3)

Indeed ν̂(θ)=∏ cos^{2r}(πθ(β^{2i})) is nonnegative. The Fourier transform of ν² at χ integrates ν̂(θ−χ/2)ν̂(θ+χ/2) over the character torus, with any choice of half-character. The denominator for π is ∫ν̂². Put a=πθ(β^{2i}) and B=π(χ/2)(β^{2i}) using any real lifts. The individual product is

    |cos²B cos²a−sin²B sin²a|^{2r}
       ≤cos^{4r}B cos^{4r}a+sin^{4r}B sin^{4r}a.

Upon expanding the products on the right, each integral of the a-factors is ≤∫ν̂². Each factor is cos^{4r} at a sitewise shift zero or 1/2. The unshifted functions have nonnegative Fourier coefficients: expand the product and integrate on the native torus, so terms indexed by integral relations acquire only phases under the shift. The triangle inequality gives the claim without any compatibility condition on the separate shifts. Summing the coefficients gives (3), independently of the chosen lifts because g_r is 1-periodic. Also g_r(t)≤(1−sin²(πt)/2)^r≤exp(−2r dist(t,Z)^2), and g_r(1/2)=2^{1−2r}.

## Charging the finite quotients at the same precision

At a same-degree j use (2) with r=r_j, w=M/2^{j+1}. In L=O_{j+1} every block of δ_j consecutive even-lane powers is a lattice basis, since β² is an algebraic unit of degree δ_j=δ_{j+1}. There are exactly b=w/δ_j=R/r such blocks. By Fourier inversion and (3), π(S) is at most the average of ∏g_r(t_i) over uniform characters of L/S. Hölder across the b blocks raises each basis product to the power b. Each such integral has the same bounds below; the product of their 1/b powers then does also. In particular the smoothing parameter r b=R does not deteriorate at earlier scales.

First use the quotient (L/S)/2(L/S). Choose t_j basis sites which map to an F₂-basis of this quotient in each block. The remaining factors can be discarded. A uniform character has independent uniform 0 or 1/2 at the chosen sites. The return bound through this quotient is at most [(1+2^{(1−2r)b})/2]^{t_j}≤[(1+2^{−R})/2]^{t_j}. This bounds π(S) since vanishing in L/S requires vanishing in its quotient.

For the full quotient Q=L/S, the vector of phases on a basis identifies its character group with a finite subgroup of (R/Z)^{δ_j}. Expose these coordinates in order. Given the preceding coordinates, the next is uniform on a coset of a cyclic group of size a_i independent of the fibre. The product of all a_i is |Q|. A coordinate of order a≥2 costs in conditional expectation at most 1/a+C₁/√R, since the test is ≤exp(−2R dist(t,Z)^2) and a uniform shifted a-grid puts at most 1/a+2s mass within distance s of zero. Integrate that bound over the Gaussian level sets. Taking also the bound one, this is at most [1+c_R(a−1)]/a for C≥2C₁. A trivial coordinate costs at most one, exactly the same envelope for a=1. Successive conditioning from the last coordinate now gives the upper bound exp(−Σ_i φ_R(ln a_i)) on the basis expectation.

The decreasing log invariant factors ln m_{i,j} majorize the decreasing rearrangement of ln a_i. Let H_i be the subgroup of dual elements with first i coordinates zero. Each H_{i−1}/H_i is cyclic of order a_i. For any k selected indices, choose in H_{i−1} a lift of a generator of that quotient. These k elements generate a subgroup of order at least the product of the k selected a_i: successively project onto the earliest selected coordinate and retain the subgroup generated by the later lifts in its kernel. Every k-generated subgroup of the dual has order at most the product of its k largest invariant factors. Indeed prime by prime the number of subgroup factors of order at least p^t is at most k and at most the ambient number: the order-p torsion of p^{t−1} times the subgroup embeds in that of p^{t−1} times the ambient group. Multiply over primes; equality for all coordinates follows from the total order. Concavity of φ_R gives Σ_i φ_R(ln a_i)≥Σ_i φ_R(ln m_{i,j}). Its clipping bound follows from the formula. For m≤R^{1/4} the loss from ln m is ≤C m/√R=o(1), and for m≥R^{1/4} use monotonicity and its value there. This proves both alternatives in A_j.

At each level multiply the negative logarithm of (2) by e_j. At a degree drop e_{j+1}=2e_j and r_{j+1}=r_j, so exact factorization cancels the entropy terms between levels. At a same-degree step e_{j+1}=e_j and r_{j+1}=2r_j, so precisely e_j[−ln a] is earned, at least e_j A_j. The terminal width is 2δ_J and the initial stacking parameter is one, proving (1). The two terminal consecutive δ_J-site bases differ by a lattice automorphism, so Hölder gives U_{R,2δ_J}≤[4^{−2R}binom(4R,2R)]^{δ_J}. This gives the claimed d b(2R) comparison. If s_i are the QR lengths of the first δ_J shifts of min(β_J), the terminal entropy e_J[−ln U_{R,2δ_J}] also has lower bound

    e_J [2δ_J b(R)−Σ_{i=1}^{δ_J} ln D_G(τ_R/s_i)],
    τ_R²=(R+1/2)/2,    D_G(s)=Σ_{z∈Z} exp(−z²/(2s²)).

This follows by expanding its actual binomial digits, bounding their ratios to the zero coefficient, and summing the cofactor lattice. One may take the maximum of this bound and d b(2R), in addition to every same-degree cost. [QR estimate](../research/lehmer-mahler-measure/how-prediction-lengths-add-fair-binary-entropy-on-the-original-power-sites.md#original-bits-binomial-ratios-and-prediction-lengths).

## A necessary joint condition at the original prime

At an eligible slow mark x let N=ceil(log₂ p), E=E_N(x), h=E/N and E*=E+C d_D ε(h) with the full plateau polynomial D and notation of the degree-ceiling theorem. Take α a root of any marked nontorsion irreducible factor, d=deg α, u=N/d. For small h the largest dyadic R≤u/2 satisfies u/4<R≤u/2, and there is J with r_J=R since the r_j increase by factors one or two and tend to infinity. Use its last occurrence if the terminal QR determinant comparison is desired. All preceding observations then use M=2dR≤N. The plateau projection gives E*≥E_M(α); all costs and all scales in (1) pay this single transfer error. In particular put s=log₂ R, equal to the number of same-degree steps j<J, and let Θ=s^{-1}Σ_{j<J, same}t_j/δ_j. Then

    E*/d ≥ b(2R)+Θ log₂(R) ln[2/(1+2^{−R})].                         (4)

This adds a rank contribution from the original-site cyclic order quotients to the exact repeated-basis benchmark. In particular if the average Θ stays ≥θ>0, then as h→0

    d ≤ [1/2+θ−o(1)]^{−1} E/ln(1/h).

Indeed u≫ln(2+1/h)/h, E*/E=1+O(ε/ln(2+1/h)), and b(2R)=(1/2)ln R+O(1). This is a conclusion for the selected factor degree. In the degree-preserving case the mod-two quotient rank for every j is the same codimension of the Frobenius image in O_0/2O_0, by preservation of the reduced characteristic polynomial; the estimate applies with its fixed fraction of d. If O_0/2O_0 is reduced this particular extra bit rank vanishes, but the full finite quotients in (1) may still contribute.

In the opposite, near-ceiling regime d∼2E/ln(1/h), one has ln u∼ln(1/h), E*/d=(1/2+o(1))ln u, and b(2R)=(1/2+o(1))ln u. Consequently

    (1/s) Σ_{j<J, same} δ_j^{−1} Σ_i min(ln m_{i,j},ln R) → 0.        (5)

The analogous average of the exact normalized deficits (−ln a_j)/δ_j also tends to zero, by (2) and the terminal lower bound. No surplus from one scale has been reused at another scale: (2) gives the additive identity before any estimates. Equations (1) and (5) restrict how the concentrated terminal prediction profiles can coexist with arithmetic changes of the order along the entire original chain. A uniform lower bound for the quotient costs or the exact affinities for all nontorsion sources remains open. [Every-mask transfer and the original degree ceiling](../research/lehmer-mahler-measure/which-power-relations-can-approach-the-degree-ceiling-at-a-slow-prime.md).
