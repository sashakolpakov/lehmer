# Every root multiplicity contributes quadratically to fair binary collision entropy

Let P be any nonconstant monic integer polynomial of degree d with constant term ±1. Use every complex root with its multiplicity k(z) and put K=Σ_z k(z)² over the distinct roots. Let E_n(P) be minus the log collision probability for a fair binary word on the first n powers in Z[T]/P, with E₀=0. With an absolute c>0 one has

    E_{t+1}(P)−E_t(P) ≥ c K/(K+t),     t≥0,
    E_{m+n}(P)−E_m(P) ≥ c K ln(1+n/(K+m)),     m,n≥0.                (1)

The result applies at the original sites without a root-separation, period or coefficient-size restriction.

## Retaining each round of a repeated zero

For any complex polynomial f of degree ≤t, t≥1, use its Euclidean coefficient norm, equivalently its Hardy norm on the unit circle. Suppose its zeros include distinct nonzero z in the closed unit disk, with specified multiplicities k(z). Then

    |f(0)|² ≤ ||f||² exp[−(1/t) Σ_z l_z(l_z+1)],
                   l_z=floor(k(z)/2).                                (2)

Define Tf(Z)=f(exp(1/t) Z)−(exp(1/t)Z/t)f′(exp(1/t)Z). It leaves the constant unchanged, preserves the degree cap and contracts the norm, since coefficient i is multiplied by (1−i/t)exp(i/t) in [0,1]. A zero of order m≥1 at z moves to exp(−1/t)z with order at least m−1. At each round j=1,…,max l_z, first apply T. For each z with k(z)≥2j, the new polynomial has a zero at a=exp(−j/t)z of order at least k(z)−2(j−1)−1≥1. Divide out one Blaschke factor (Z−a)/(1−conj(a)Z). The result remains a polynomial of degree ≤t, its norm on the unit circle is unchanged and the modulus of its constant term increases by a factor |a|⁻¹≥exp(j/t). Distinct designated zeros remain distinct at each round, and the new polynomial factor 1−conj(a)Z cannot remove a designated zero. This proves the induction on remaining orders. At the end the norm is at most the initial norm and at least the modulus of the final constant. Multiplying the gains proves (2), trivially also if f(0)=0.

## Prediction on either orientation of the same physical word

For t≥d let V be the real row space of the remainder map on sites 0,…,t in R[T]/P and λ the squared length of the orthogonal projection of the first coordinate unit vector onto V. Then 1−λ is the maximum of |f(0)|²/||f||² over nonzero real polynomials f of degree ≤t divisible by P. By (2) it is at most exp(−Σ_{|z|≤1} l_z(l_z+1)/t). The optimal reciprocal denominator in the one-bit tilted-atom estimate is s_t=λ/(1−λ): the vector in V with first component one and least total squared norm has squared norm 1/λ. The first component is not identically zero on V, and powers at sites 1,…,t span the native real algebra because T is a unit. Thus 0<λ<1.

Alternatively apply this estimate to the monic reciprocal P*. Reversing each finite word exchanges divisibility by P and by P*, so the entropies coincide at every width. Since l_z(l_z+1)≥(k(z)²−1)/4, one of the two orientations, fixed once for P, has ln(1+s_t)≥(K−v)/(8t) for every t≥d, where v is the number of distinct roots. This counts inside roots in that orientation; circle roots are eligible in both.

The dimension term gives ln(1+s_t)≥d ln2/t in that same orientation. To check, take A=multiplication by T in its power basis, let u represent one, and put G_t=Σ_{i=0}^{t−1} A^i uuᵀ (A^i)ᵀ. It is positive definite for t≥d. The variational formula gives s_t=uᵀ(A G_t Aᵀ)⁻¹u, nonincreasing in t. The determinant lemma and |det A|=1 give det G_{t+1}/det G_t=1+s_t. Concavity of log determinant on G_{2t}=G_t+A^t G_t (A^t)ᵀ gives det G_{2t}≥2^d det G_t. Multiplying the t nonincreasing ratios gives the claim. Since v≤d, we obtain the single fixed-orientation bound

    ln(1+s_t) ≥ K/[(8+1/ln2)t] ≥ K/(10t),          t≥d.               (3)

For independent fair signed differences on sites 1,…,t let ν be their endpoint law in this native algebra. The unit T gives ν(0)=exp(−E_t), and adding site zero gives exp(−E_{t+1})=[ν(0)+ν(1)]/2. For a real functional y with y(1)=1 and parameter u'>0, the tilted-atom bound gives ν(1)/ν(0)≤exp(−u')∏_{i=1}^t cosh(u'y(T^i)). Apply cosh x≤exp(x²/2), minimize in u' and optimize y to obtain ν(1)/ν(0)≤exp(−s_t/2). This is (4) of “How much an added block reduces collision at a slow prime multiplier,” section “One bit after an arbitrary prefix.” Hence the one-bit increment is at least ln[2/(1+exp(−(exp(K/(10t))−1)/2))] for all t≥d. This is at least an absolute multiple of min(1,K/t). For t<d the word up to t+1 sites is injective and the increment is ln2. Summing the resulting cK/(K+t), bounded below by its integral, gives (1).

In particular if E=E_n(P) and E/n is sufficiently small then K≪E/ln(2+n/E). Indeed if K≥n the bound is ≫n. Otherwise it first gives K≪E and then ln(1+n/K)≳ln(2+n/E). For an original slow prime mark with full native plateau D, the all-mask comparison bounds E_J(x) between E_J(D)−C deg(D) ε(h) and E_J(D). Applying the lower comparison at the larger endpoint and the upper one at the smaller endpoint transfers (1)'s contiguous block inequality to the original prime observation with that single additive error, for m+n at most the original width. Here K is computed from the full characteristic-zero D. Squarefree D can still have growing degree, and these estimates alone do not imply a uniform positive entropy rate.
