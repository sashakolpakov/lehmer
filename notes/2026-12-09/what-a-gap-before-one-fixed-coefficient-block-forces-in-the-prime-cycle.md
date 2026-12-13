# What a gap before one fixed coefficient block forces in the prime cycle

Fix a nonzero integral polynomial A. Write F(T)=T^(s+g)A(T)+B(T), with s≥max(0,deg B), g≥1 and integral B. Set K=max(1,‖B‖₁). There exist constants C_A,η_A>0 such that every nontorsion root with primitive minimal polynomial P of degree d and logarithmic Mahler measure 0<H=m(P)≤η_A satisfies

    g ≤ C_A d H ln(2K/H).                                                   (1)

The lower exponents, their number, the coefficient magnitudes and the total degree of F are free. The dependence on B is through its coefficient one-norm. The fixed upper polynomial may have zeros on either side of the unit circle and on the circle itself. An earlier estimate allowed the upper block to vary over sparse cyclotomic products. [Earlier sparse leading-block estimate](../../solved-conjectures/research/lehmer-mahler-measure/a-jensen-bound-for-small-factors-and-separated-leading-terms.md)

## The exterior radial second moment

Take η_A<min(1/6,ln2). The factor P must be a monic unit polynomial up to sign because its leading and constant coefficients have modulus at most exp H. Write z_i for its conjugates, u_i=d ln⁺|z_i| and λ=g/d. Counting conjugates with uniform probability gives

    E u = H,             E u² ≥ (1−3H)²/10 ≥ 1/40.

The second inequality is the disk and radial slit capacity estimate for nontorsion units. A sequence with H→0 has d→∞ by bounded-degree finiteness. [One-sided quadratic capacity estimate and proof](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

For each exterior conjugate the root equation gives exp(λu_i)|A(z_i)|≤K. All exterior radii are in [1,exp H], so by decreasing η_A they stay a fixed positive distance from every zero of A off the unit circle. Let Z be the multiset of its unit-circle zeros, of size l. If l>0, then |A(z)|≥c_A min(1,dist(z,Z))^l on this annulus. If l=0 use a fixed positive lower bound. Only exterior z with u_i≥t_0=1/(200H) need consideration, since E[u²;u<t_0]≤t_0 H=1/200. Take H small enough that t_0≥1. On that event |z_i−ζ|≥|z_i|−1≥1/d at each ζ∈Z. Therefore

    u_i≤T_max=[ln K+C_A ln(2d)]/λ.                                        (2)

Let δ_d be the maximum angular discrepancy of the d conjugates, normalized by d, over all arcs. Uniformly for H≤1 it is O(d^(−1/4)√ln(2d)). Indeed the folded-discriminant bound gives ln max_{|z|=1}|P(z)|=O(√d ln(2d)), and the Erdős–Turán angular discrepancy inequality applies with both extreme coefficients of modulus one. The coefficient length version gives the same bound, by Parseval and Cauchy–Schwarz. [Folded-discriminant estimate (5)](the-least-torus-measure-of-a-second-section-through-a-marked-power.md) · [Soundararajan, Equidistribution of zeros of polynomials](https://arxiv.org/abs/1802.06506)

If λt≥2ln K+C_A and t≥t_0, the root equation and the bound on A place the directions of all z_i with u_i≥t in at most l arcs of length O_A(exp(−c'_A λt)). Indeed a point z of radius ≥1 within distance ε of a unit ζ has its direction within 2ε of ζ. Thus Pr(u≥t)≤C_A(exp(−c'_A λt)+δ_d). For l=0 the event is empty above that threshold. Suppose λ≥L H ln(2K/H) for a sufficiently large constant L depending only on A. The tail bound holds throughout t≥t_0. Integrating with weight 2t through (2), and including the boundary term t_0² Pr(u≥t_0), gives

    E[u²;u≥t_0] ≤ C_A H^(−2) exp(−c''_A λ/H) + C_A δ_d (ln(2d))²/H².

If T_max<t_0 the contribution is zero. Here (2) is at most C_A ln(2d)/H by the hypothesis on λ. The first term tends uniformly to zero as H→0 by choosing L sufficiently large. The second does too because Dobrowolski's bound gives H≥c/(ln(2d))³. This contradicts E u²≥1/40 since the lower part contributes at most 1/200. Reducing η_A gives (1). [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## Back in the prime cycle

Fix κ>0. Put n=ceil(log₂ p), take x of order at least κn, and let v be minus the logarithm of the probability that two independent fair binary sums agree, divided by n. Suppose F(x)=0 mod p and deg F<n. For sufficiently large p and sufficiently small v, if v ln(2K)≤c_(A,κ) with a sufficiently small positive constant, then

    g/n ≤ C_(A,κ) v² ln(2K/v),        g/deg F ≤ C_(A,κ) v ln(2K/v).      (3)

Indeed the native lift gives a marked nontorsion monic unit of degree d≪_κ vn and logarithmic measure H≪_κ v. For the degree, the first min(d,n) powers are binary independent at that unit, and the all-mask transfer gives collision exponent at least (ln2−o(1))min(d,n) at the prime. If F(α)≠0 its integral norm is a nonzero multiple of p, since P and F have the common reduction root x. But its log absolute norm is at most d ln(‖A‖₁+K)+nH<ln p under the constants above. Thus P|F and d≤deg F. Substitute these two degree upper bounds in (1) and use the monotonicity of H ln(2K/H) at small H. [The single marked unit and transfer on every mask](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md)

In particular fix A as above and positive K₀,κ,η, and suppose K≤K₀. One such relation at x with g≥η deg F already implies exp(c n) distinct binary subset sums in the original window, with c>0 depending only on these fixed data. Use (3) if v is small, and use ln(support)≥nv in all cases. The finitely many small primes are covered by reducing c. For a binary collision its signed coefficient polynomial has coefficients in {0,±1}. The lower exponents of the relation may vary arbitrarily with the prime. No argument here forces such a relation to exist at every eligible multiplier.
