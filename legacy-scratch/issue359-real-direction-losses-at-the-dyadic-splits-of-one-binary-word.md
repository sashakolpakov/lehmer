# Real directional losses at the dyadic splits of one binary word

Let W have independent entries of law p_q(t)=4^(−q)binom(2q,q+t) for an integer q≥1. For any full-row-rank real matrix A with finitely many columns, write ν for the discrete law of AW and π(z)=ν(z)²/Σν². For G=AAᵀ and an invertible real map M on the target set B=G^(−1/2) M G^(1/2). There are absolute K>1 and c>0 such that, if n_+,n_- count the singular values of B respectively ≥K and ≤1/K, then

    −ln Aff(π,M_*π) ≥ c(n_+ + n_-).                                        (1)

The Hellinger affinity Aff sums the square roots of the products of the two point masses over their combined supports. All constants are independent of dimensions, q and the integer relations between the sites.

## Projections of the squared endpoint law

Take independent copies W,W′ and condition on A(W−W′)=0. Their common endpoint has law π. Write D=W−W′. Before conditioning the entries of D are independent with law p_(2q). Given D, the variables W_i+q are independent hypergeometrics obtained by choosing 2q items from 4q with 2q+D_i marked: the two independent initial binomial counts are W_i+q and q−W′_i. In particular E(W_i|D)=D_i/2 and Var(W_i|D)=(q²−D_i²/4)/(4q−1). The conditional mean of the endpoint is exactly zero since AD=0. Each variance is ≤q/3, and for good positions |D_i|≤q it is ≥3q/16. The conditional centered variables X_i=W_i−D_i/2 obey E exp(tX_i)≤exp(qt²/4). Indeed the sample mean of products of 2q distinct weights from the 4q positive weights 1 or exp(t) is at most the 2q-th power of their arithmetic mean, by the elementary symmetric mean inequality. The centered Bernoulli bound exp(t²/8) for sampling with replacement finishes the estimate, so the conditional subgaussian norms are ≤C√q.

For any subset I the return conditioning gives

    Pr(|D_i|>q for all i∈I | AD=0) ≤ (2/3)^|I|.                             (2)

For the numerator bound the complementary sum by its zero atom, which is its peak since it is an autocorrelation. For the denominator force all selected D_i=0, using the same zero atom. The resulting per-site ratio is Pr(|D_i|>q)/p_(2q)(0). For j≥q the successive ratios of p_(2q) are ≤q/(3q+1)<1/3. Hence both tails together cost at most p_(2q)(q), and p_(2q)(q)/p_(2q)(0)≤(q+1)/(3q)≤2/3 by the last factor alone.

Write V=G^(−1/2)A and Y=G^(−1/2) times the endpoint under π. Given D, Y=VX. For a rank-r≥1 orthogonal projection H and the columns v_i of V let l_i=||Hv_i||². Since VVᵀ=I these are in [0,1] and sum to r. The probability that bad positions carry more than 9r/10 of their sum is ≤exp(−c₀r), c₀=(9/10)ln2−ln(5/3)>0. Expand the exponential moment at ln 2 into subset contributions and apply (2). Each resulting product factor is bounded by 1+(2/3)(2^{l_i}−1)≤(5/3)^{l_i} by convexity of the Bernoulli log moment.

The conditional mean of ||HY||² never exceeds qr/3. Off the exceptional event it is at least 3qr/160. Apply Hanson–Wright conditional on D to the independent centered X_i, with matrix VᵀHV of operator norm one and squared Hilbert–Schmidt norm r. At level t either centered tail costs at most 2exp[−c min(t²/(q²r),t/q)]. Discard exceptional D only for the lower tail. With a₀=3/320 this gives

    Pr(||HY||²≤a₀qr) + Pr(||HY||²≥2qr) ≤ C₁exp(−c₁r).                     (3)

[Rudelson and Vershynin, Hanson–Wright inequality, Theorem 1.1](https://arxiv.org/abs/1306.2872).

There is also an absolute b₀>0 such that Pr(||HY||²>a₀qr)≥b₀ at every rank r≥1. Each position is good with conditional-on-return probability at least 1/3 by (2), giving E||HY||²≥qr/16. Each unit linear form of Y has fourth moment ≤Cq² from the centered conditional exponential bound and VVᵀ=I. In an orthonormal basis of the projected space, Cauchy–Schwarz gives E||HY||⁴≤Cq²r². Since a₀<1/16, Paley–Zygmund gives the uniform b₀.

## Comparing the two projected laws

Choose K with a₀K²>2 and 1/(3a₀K²)<b₀/2. Take r=n_+>0 and let H_L,H_R project onto the corresponding left and right singular spaces. Then ||H_L B y||≥K||H_R y|| for every y. For the event F={||H_L y||²>a₀K²qr}, (3) bounds both Pr(Y∈F) and Pr(BY∉F) by C₁exp(−c₁r). Cauchy–Schwarz on F and its complement gives affinity ≤2√C₁exp(−c₁r/2). At every rank Pr(BY∈F)≥b₀ whereas Markov gives Pr(Y∈F)≤1/(3a₀K²)<b₀/2. Hence TV≥b₀/2 and TV²≤1−Aff² by Cauchy–Schwarz. This supplies a fixed positive loss also on the finitely many small positive ranks left by the exponential estimate. Thus −ln Aff≥c₂ n_+. Affinity is invariant under an invertible common transformation and under swapping its arguments. Applying the result to B⁻¹ as well proves (1) with c=c₂/2.

## The same original sites

In the notation of “Dyadic collision losses add above the terminal prediction bound,” at each same-degree step j take A to have all w=M₀/2^{j+1} columns 1,β_j²,…,β_j^{2(w−1)} in the power basis of Z[β_j²]. Use M multiplication by β_j, q=r_j and physical width M₀=2dR. The child distribution in that proof's identity (2) has exactly the ν and π above. If A_j denotes its clipped finite-index bound and k_j=n_{+,j}+n_{-,j}, one earns the larger of A_j and c k_j at that level. Consequently

    E_(M₀)(α) ≥ e_J[−ln U_(R,2δ_J)(β_J)] + Σ_(j<J,same) e_j max(A_j,c k_j).

Degree drops split into independent summands before these comparisons. For a slow prime mark and M₀≤N, the full-word native bound transfers once with error C min(M₀,deg D) ε(h). In the near-ceiling regime of (5) of the dyadic proof the mean over same-degree steps of (−ln a_j)/δ_j tends to zero, so the mean of k_j/δ_j also tends to zero. The two tests bound the same affinity; they have not been added as independent events. A positive lower bound on the density of strained directions for all nontorsion inputs has not been obtained.
