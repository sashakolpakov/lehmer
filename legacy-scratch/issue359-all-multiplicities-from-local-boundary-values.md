# All algebraic multiplicities from local boundary values

Let P be any nonconstant complex polynomial of degree d with |leading coefficient|=|constant coefficient|>0 and put K=Σ_z m_z² for its distinct roots of multiplicity m_z. If B is a complex polynomial of degree ≤t, B(0)=1 and P divides B, then

    Σ_{j=1}^t |B_j|² ≥ cK/t                                            (1)

with an absolute c>0. The attained minimum on the left, for monic real unit P with t≥d, is exactly the native one-bit prediction quantity s_t. Consequently for any monic integer unit P the fair binary collision entropy in the original n-site word satisfies E_n(P)≥c′K ln(1+n/K).

## Counting zeros against the local error

Use radian angles with normalized Haar measure and circular distance in [0,π]. Put F(w)=B(exp(iw)), G=F−1, ε=∫|G|². Write M for the Hardy–Littlewood maximal function on the real circle. For any positive integer k and complex w with |Im w|≤k/t, dist(Re w,θ)≤k/t,

    |F^{(k)}(w)|/k! ≤ (t/k)^k C(1+2k)² exp(4k) M|G|(θ).              (2)

Indeed the kernel V_t=2Fej_{2t}−Fej_t has Fourier multipliers one through |j|≤t for Fej_l(z)=l^{-1}[sin(lz/2)/sin(z/2)]², extended across removable singularities. The sine quotient finite-exponential formula and |sin((x+iy)/2)|≥|sin(x/2)| give |V_t(x+iy)|≤C t exp(2t|y|)/(1+t dist(x,0))². This reconstructs G at complex w from its real boundary values, by analytic continuation of the exact finite Fourier reproducer. If dist(x,θ)≤2k/t, the translated circular kernel is bounded by (1+2k)² times the kernel centered at θ. Integration against |G| there costs at most a constant times M|G|(θ), by dyadic annuli. Cauchy's derivative estimate for G on the circle of radius k/t about w now proves (2), since F and G have identical positive derivatives.

Fix a sufficiently large absolute A. For root z let ξ_z=arg z−i ln|z| modulo 2π. Call it near if |ln|z||≤m_z/(At), and at θ take all near roots with dist(θ,arg z)≤m_z/(At), using for each the real lift closest to θ. Let k=k(θ) be their total multiplicity. If k>0 the convex hull of θ and these lifts is covered by (2); each distance to θ is ≤2k/(At). By the confluent Genocchi–Hermite divided-difference formula, |F(θ)| is bounded by the product of the k distances times sup of |F^{(k)}|/k! on the hull. If any distance is zero F(θ)=0. Consequently

    |F(θ)| ≤ (2/A)^k C(1+2k)² exp(4k) M|G|(θ) ≤ exp(−2k) M|G|(θ).

Here A is fixed once for all k≥1. The divided-difference formula integrates over the simplex also for these complex nodes and repeated roots. [de Boor, formula (52)](https://pages.cs.wisc.edu/~deboor/sat/papers/2/2.pdf#page=19).

For u∈C put D(u)=|u|²−1−ln|u|²≥0, with +∞ at zero. If M|G|(θ)≥exp(k), its square is at least k. Otherwise |F(θ)|≤exp(−k), giving D(F(θ))≥2k−1≥k. Thus always k≤(M|G|)²+D(F). Jensen's formula at B(0)=1 gives ∫ln|F|≥0. As G has zero constant, ∫D(F)≤ε. Maximal L² boundedness now gives ∫k≪ε. On the other hand ∫k=Σ_near m_z²/(πAt). For far roots m_z²/t< A m_z |ln|z||. Since P has equal endpoint moduli, Σ_{z:P(z)=0} m_z |ln|z|| is twice its inside-root log sum. As B contains all these zeros, Jensen gives this total ≤2∫ln|F|≤∫(|F|²−1)=ε. Combining the near and far estimates proves (1).

## Fair one-bit increments

Use the real power basis of Z[T]/P, v_j=T^j. For t≥d the v_1,…,v_t span by the unit property. The minimum squared coefficient norm solving v_0=Σ_{j=1}^t b_j v_j equals the maximum of |y(v_0)|²/Σ_{j=1}^t|y(v_j)|² by the usual Gram inverse, hence equals the archived s_t. Such a representation gives a B as above by subtracting the right side. For t≥d the archived one-bit bound is E_{t+1}−E_t≥ln[2/(1+exp(−s_t/2))]≳min(1,s_t); for t<d the increment is ln2. Thus each increment is ≥c K/(K+t), and summation proves the announced lower bound. [Native one-bit estimate, equation (4)](../research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#one-bit-after-an-arbitrary-prefix).
