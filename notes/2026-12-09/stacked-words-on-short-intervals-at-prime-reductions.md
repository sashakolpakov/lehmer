# Stacked words on short intervals at prime reductions

Let P be a monic irreducible integer polynomial with unit constant term, degree d, root α, and log Mahler measure s. For a finite set I of nonnegative sites, let Q_{r,z}(I) be the collision probability of a sum of r independent fair binary words on the powers z^j, j∈I. Write Q_z=Q_{1,z}. The primes lie in [X,2X], X≥2, and each x denotes a distinct root of P in the prime field.

For every fixed δ>0 and

    0 < c < δ ln 2 / ln(1+exp δ),

all sufficiently small fixed ε>0 have the following property. At length N=⌈log₂(2X)⌉, all roots outside at most X^ε exceptional prime-root pairs satisfy

    Q_x(J) ≤ exp(−c ε |J|)        for every J ⊂ {0,…,N−1}.              (1)

Here X is sufficiently large and s≥δ. This holds simultaneously for a prescribed moving family when its sum of degrees and log measures is X^{o(1)}, counting exceptional triples with the source polynomial included. Every translate of any such mask obeys the same estimate. The proof gives a finite tradeoff for any stack size.

## Native stacked collisions

At one site the difference of two stacks has mass p_r(h)=4^(−r) binom(2r,r+h) for |h|≤r. Put p₀=p_r(0), σ_r²=(r+1/2)/2 and θ(t)=Σ_{j∈ℤ} exp[−j²/(2t²)]. Then

    b_r(δ) = −ln[p₀ θ(σ_r exp(−δ))],       Q_{r,α}(I) ≤ exp(−b_r(δ)|I|),
    lim_{r→∞} b_r(δ) = δ.                                                  (2)

Indeed, the successive mass ratios give ln[p₀/p_r(h)]≥h²/(r+1/2), since the logarithm of the ratio at the i-th step is at least 2(i−1/2)/(r+1/2) for i=1,…,|h|. The integral relations on I have a triangular lattice basis ordered by increasing last nonzero position, with integral positive pivots. Each Gram–Schmidt residual is a real linear combination of polynomial multiples of P and keeps its pivot as leading coefficient. Its Mahler measure is at least exp(s) by multiplicativity, so Jensen and Parseval give Euclidean norm at least exp(s). Summing the product Gaussian along these basis coordinates bounds the collision probability by p₀^|I| θ(σ_r exp(−δ))^rank. At each summation a shifted one-dimensional Gaussian sum is largest at an integer center by Poisson summation. The rank is at most |I|. Stirling's formula gives p₀√(2π)σ_r→1, and Poisson summation gives θ(t)/(√(2π)t)→1 as t→∞. This proves (2).

## All local masks and roots

Fix integers r,L≥1 and 0≤v≤−ln p₀. Set A=1+exp(v)(1−p₀) and V=r exp(v)/(2A). Summing over all primes in [X,2X] and their distinct roots gives

    Σ_{p,x} max_{I⊂[0,L)} exp(v|I|) [Q_{r,x}(I)−Q_{r,α}(I)]
       ≤ A^L [½ d ln(1+VL) + (L−1)s] / ln X.                            (3)

Native equalities survive at each reduction. For a polynomial difference W=Σ_{j<L} w_j T^j with W(α)≠0, its contribution to any normalized local probability is at most ∏_{w_j≠0} exp(v)p_r(w_j), since the factors for the zero coordinates in the mask are exp(v)p₀≤1. The number of prime-root pairs killing W is at most ln|Norm W(α)|/ln X. Indeed the cokernel of multiplication by W on 𝔽_p[T]/(P) has dimension deg gcd(P,W) computed over 𝔽_p, at least the number of distinct common roots there. Smith normal form gives at least this many factors p in the integral determinant, even at ramified primes.

Normalize the majorizing weights by taking independent coefficients with probability 1/A at zero and exp(v)p_r(h)/A at h≠0. Each is centered with variance V, as the untilted difference of two stacks has variance r/2. The mean log norm, with native zero outcomes assigned log norm zero, is at most

    ½ Σ_{P(λ)=0} ln(1+V Σ_{j<L}|λ|^{2j}).

This follows by bounding each conjugate log by ½ln(1+|W(λ)|²), extending the nonnegative majorant to all outcomes, then applying Jensen. The last expression is at most the quantity in brackets in (3), since each conjugate contributes at most ½ln(1+VL)+(L−1)ln⁺|λ|. Restoring A^L proves (3).

## Combining the intervals on the original word

Partition the N sites into r consecutive intervals of length at most L=⌈N/r⌉, allowing empty intervals. For 0<v<b_r(δ), outside at most

    A^L [½ d ln(1+VL)+(L−1)s] / [(1−exp(v−b_r(δ))) ln X]              (4)

prime-root pairs, every local mask I⊂[0,L) satisfies Q_{r,x}(I)≤exp(−v|I|). A violation on a nonempty mask has normalized excess greater than 1−exp(v−b_r(δ)) by (2), so (3) applies. Translation multiplies the endpoint by a unit and preserves this probability on each interval.

For a global mask J, write I_i for its intersection with interval i. On the additive character group of 𝔽_p let f_i be the squared absolute value of the Fourier transform of the one-word endpoint law on I_i. Independence and Parseval with normalized counting measure give Q_x(J)=∫∏_i f_i. Hölder gives

    Q_x(J) ≤ ∏_i (∫ f_i^r)^{1/r} = ∏_i Q_{r,x}(I_i)^{1/r}
           ≤ exp(−v |J|/r).                                                (5)

In particular, for fixed r,v the exception exponent in (4) is at most ln A/(r ln 2)+o(1) under the stated family budget. To obtain (1), pick 0<v<δ and η>0 with v ln 2/[(1+η)ln(1+exp v)]>c. Set r=⌈(1+η)ln(1+exp v)/(ε ln 2)⌉. For sufficiently small fixed ε, (2) gives b_r(δ)>v and v/r≥cε. Since A≤1+exp v, (4) has exponent strictly below ε. Summing over the prescribed family and then taking X sufficiently large proves the claim. Cauchy–Schwarz also bounds the number of distinct original subset sums below by 1/Q_x(J).

There is an exact all-prime version at these local widths. If d ln(rL)+(L−1)s<ln X, every nonnative local difference has absolute norm below X, as |W(λ)|≤rL max(1,|λ|)^{L−1}. All local stacked collisions then equal their native values, and (5) holds with v=b_r(δ) at every prime-root pair. For example, if δ≤s≤S and d=o(ln X/ln ln X), choose any fixed r>S/ln 2 large enough that b_r(δ)>0. This gives a uniform positive original-word rate at every root for large X.
