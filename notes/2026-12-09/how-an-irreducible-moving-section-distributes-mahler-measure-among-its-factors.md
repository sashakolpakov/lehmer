# How a moving section distributes Mahler measure among its factors

Let G∈ℤ[T,Y] be primitive and irreducible with a=deg_T G≥1 and b=deg_Y G≥1. Take an integer D>a for which f(T)=G(T,Tᴰ) is monic up to sign with unit constant coefficient. Write m for logarithmic Mahler measure on the relevant torus, S=m(G), and

    v=√[a ln(2bD)/D].

There is an absolute constant C such that every monic integral divisor U of f, with repetitions permitted, satisfies

    |m(U)−(deg U)/(bD) · S| ≤ C(1+S)v .                                 (1)

The error is uniform in the number of factors, in their degrees, and in b. In particular it applies to an arbitrary selected collection of irreducible factors, or to its complement, with the same error. When S stays bounded below by a positive constant and v→0, the normalized Mahler mass and degree fractions on the irreducible factors have total variation tending to zero. Thus at bounded b every nontorsion factor occupying a fixed positive fraction of the degree has a uniform positive Mahler gap in this regime. The theorem does not require the other factors to be cyclotomic.

## Testing a chosen collection of roots

First take U squarefree of degree d≥1. For any k,w≥1 with w≤D and

    b(w−1)+a(k−1)<d,

the integral kernel of evaluating the coefficient rectangle [0,w)×[0,k) at Y=Tᴰ modulo U consists exactly of the multiples of G in the rectangle. Indeed, if an integral W in this rectangle vanishes on the section modulo U, then the resultant Res_Y(G,W) vanishes at every root of U. This includes a fiber where the Y-degree drops: specialization of a Sylvester matrix at a common finite root still has zero determinant. Thus U divides the resultant, which has T-degree at most b(w−1)+a(k−1). It vanishes identically, and primitivity and irreducibility give G|W integrally. Conversely divisibility by G implies vanishing modulo U. The argument uses squarefreeness to count the d distinct roots; a degree-d irreducible factor is allowed.

The following finite-alphabet bounds make this rectangle useful. For 0<ε≤1/2 there is an integer r≥1 with ln(r+1)≤C₀[1+S+ln(1/ε)] for which the support of the r-bounded digits on that rectangle has log cardinality at least wk(S−ε). To recall the proof, the monomial translates of G fitting the rectangle form the integral kernel basis. In lexicographic order their Gram–Schmidt residuals are GV where V has leading lexicographic coefficient one. Iterated Jensen and Parseval give each length at least exp S. With Θ(t)=Σ_{j∈ℤ}exp(−j²/(2t²)), Gaussian summation bounds the unnormalized kernel mass at parameter σ by Θ(σe^(−S))^wk, since its rank is at most wk. Use independent Bin(r,½) coefficients on the sites. A single digit difference has mass p_r(j)=4^(−r)binom(2r,r+j)≤p_r(0)exp(−j²/(2σ²)), σ²=(r+½)/2, by the ratio of consecutive binomial coefficients. Hence the collision probability is at most [p_r(0)Θ(σe^(−S))]^wk. Taking r=⌈C₁ exp(2S)/ε²⌉ with a large absolute C₁ yields p_r(0)Θ(σe^(−S))≤exp(−S+ε) by Stirling and Poisson summation. The support bound follows. These r-bounded digits serve to estimate a polynomial's measure; the separate fair-word inequality uses the binary law on the physical sites. [Finite digit estimate with its constants](the-full-mahler-measure-of-moving-intermediate-packets.md#gramschmidt-lengths-and-a-finite-alphabet) · [Fair-word estimate for a marked component](which-short-arrays-of-power-relations-can-survive-at-a-slow-endpoint.md)

The same support modulo U has log size at most kD m(U)+d ln(C₂(r+1)wk). At each root λ of U, every value has modulus at most r wk max(1,|λ|)^(kD). Cover the real coordinates, and the real and imaginary coordinates for one representative of each complex conjugate pair, by boxes of fixed side ¼. Values in the same box differ by less than one in modulus at every conjugate. If a difference fails to vanish modulo U, it is a nonzero algebraic integer at one of its irreducible factors and all conjugates there are smaller than one, contrary to its nonzero absolute norm. Counting boxes gives the stated upper bound, also when U is reducible. Consequently

    m(U) ≥ (w/D)(S−ε) − [d/(kD)] ln(C₂(r+1)wk).                           (2)

## Uniform choice of width and treatment of multiplicities

The complete section has bD≤deg f≤bD+a. Also m(f)≤S+(a/D)ln2. For the latter bound, condition on Tᴰ=y with |y|=1 and factor G(T,y) in T. Each root z contributes D⁻¹ ln|y−zᴰ|≤ln⁺|z|+(ln2)/D to the conditional integral, instead of ln⁺|z| in the independent T-average. Integrating over y proves the claim. If v≥1/4, (1) now follows by enlarging C since 0≤m(U)≤m(f), a<D and deg U/(bD)≤2. Assume v<1/4; put L=ln(2bD), ε=v, and

    k=⌈b √(DL/a)⌉,        w=max(0, 1+⌊[d−1−a(k−1)]/b⌋).

Here k≥2, so d≤bD+a implies w≤D. The choice gives w/D≥d/(bD)−[1+a(k−1)]/(bD)≥d/(bD)−C₃v. Also d/(kD)≤2b/k, ln(kD/ε)≤C₄L, and (b/k)L≤v. If w=0, nonnegativity gives m(U)≥[d/(bD)]S−C₃Sv. If w≥1 use (2), w≤D and the bound on ln(r+1) to get

    m(U) ≥ [d/(bD)] S−C₅(1+S)v.                                          (3)

The constant divisor obeys the same inequality.

The total degree of repeated copies in f is at most 2ab. In fact G and TG_T+DYG_Y are coprime in ℚ(T)[Y]: divisibility would make the latter a constant multiple of G by both partial degree bounds and primitivity. The integer weights i+Dj on distinct monomials of G are distinct since a<D, excluding that identity. The Y-resultant has T-degree at most 2ab, is nonzero, and is a polynomial combination of the two inputs. On specializing Y=Tᴰ it is divisible by gcd(f,Tf′), and f(0)≠0. Thus deg U−deg rad U≤2ab for every divisor. Its log measure only increases when copies are added. Applying (3) to rad U therefore extends (3) to every divisor, with an additional error ≤2(a/D)S≤2vS. Apply the same inequality to the complementary divisor f/U. The bound on m(f) and deg f≥bD give the matching upper bound in (1).

Normalizing degrees by deg f instead of bD changes (1) by O((a/D)S). Taking U=f gives m(f)=S+O((1+S)v), so when S is bounded below and v→0 the mass denominator can also be replaced by m(f). The supremum over subcollections is exactly total variation for the two probability measures on irreducible factors, weighting occurrences with their multiplicities. For bounded b and any nontorsion factor of f one has S bounded below: G cannot be extended cyclotomic, since every nonzero root of its nonzero monomial specialization would then be torsion. The partial-degree lower bound gives S≥c B(b), B(b)=[ln ln(5b)/ln(2b)]³. Hence (1) gives the stated individual-factor gap at any fixed positive degree share. Factors of smaller degree than the error scale may still carry arbitrarily little mass. [Amoroso–Zannier, Corollary 1.2 bis](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=17)
