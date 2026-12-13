# Annular zero counts for the transform of the power Cayley spectrum

Let p be an odd prime, n a positive integer and x a nonzero residue of order greater than 2n. Write b for the largest number of sites in the list 1,x,…,x^(n−1) with distinct binary subset sums, and β=b/n. On the additive frequency group with its uniform probability put

    X(ℓ) = Σ_{0≤j<n} cos(2πℓxʲ/p),       Z(z) = E exp(zX).

The normalized graph Laplacian has eigenvalues 1−X(ℓ)/n. The zeros ρ below belong to the entire Laplace transform Z of this finite spectral measure. They are counted with multiplicity.

There are absolute constants a,A,c,C>0 and B>1, with a<1, such that for every t≥Aβ,

    c n t ≤ #{ρ : a t ≤ |ρ| ≤ B t} ≤ C n t.                                 (1)

Thus the transform of each individual graph has infinitely many zeros. For each fixed 1<s<2, uniformly in the prime and multiplier,

    cₛ β^(1−s) ≤ n⁻¹ Σρ |ρ|^(−s) ≤ Cₛ β^(1−s).                             (2)

In particular s=3/2 gives a two-sided test for the original rank fraction. At n=⌈log₂ p⌉, a fixed bound for this normalized sum, for every x of order at least √(p/log₂ p) outside a density-zero set of primes, is equivalent to the uniform Mahler-measure gap. This uses the [binary support and rank criterion](counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md). The constants in (1) and (2) need no exceptional primes.

## Growth on the real axis

For real t let H(t)=ln Z(t)+ln Z(−t). Orthogonality gives E X=0 and E X²=n/2. The order hypothesis ensures that the n jumps are pairwise distinct up to sign. The [fixed-cutoff inequality](counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md) gives Pr(X≥n/2)≥exp(−C₀b). Jensen's inequality gives ln Z(−t)≥0. Consequently

    H(t) ≥ nt/4                         for t≥4C₀β.                          (3)

The absolute value of Z(z) is at most Z(Re z). For real t,

    ln Z(t) ≤ min(n|t|, C n t²/β).                                          (4)

For the second bound choose a dissociated mask of size b and intersect each of its T=2n−1 translates by −n+1,…,n−1 with the original list of positions. Each site occurs in exactly b of the resulting masks D. Multiplication by a power of x preserves dissociation. For a cosine Yⱼ corresponding to a site in D, the full-frequency mean of ∏_{j∈D}(1+uYⱼ) equals one by character orthogonality and dissociation. For |u|≤1/2 and |y|≤1 we have exp(uy)≤exp(Cu²)(1+uy). For |u|>1/2 use exp(|u|)≤exp(2u²) site by site. This gives ln E exp(uΣ_{j∈D}Yⱼ)≤C u²|D| at every real u. Apply Hölder with exponent T to all the masks, at u=tT/b. Their cardinalities sum to nb, giving ln Z(t)≤C t² Tn/b. The first bound in (4) follows from |X|≤n.

## The annular estimate

Write N(r)=#{ρ : |ρ|≤r}. We have Z(0)=1. Jensen's formula on a disk of radius 2r and (4) give

    N(r) ≤ C n min(r,r²/β).                                                  (5)

This implies Σρ |ρ|^(−2)<∞. Since Z is entire of exponential type, Hadamard factorization pairs its values at t and −t to give, for real t>0,

    H(t) = Σρ ln |1−t²/ρ²|,          −Σρ ρ^(−2) = n/2.                       (6)

Indeed the linear exponential cancels in the product. Each term of the sum is finite because Z has positive real values on the real axis. The second identity follows by taking the second derivative of ln Z at zero. The product and its derivatives have the required local convergence by (5). [Hadamard factorization, chapter 14](https://www.utsc.utoronto.ca/people/kupers/wp-content/uploads/sites/50/2020/12/complex-analysis-2019.pdf#page=95)

For |ρ|<a t, bound each summand of H above by ln(1+t²/|ρ|²). Integration by parts against N(r)≤Cnr bounds this part by Cnt a(1+ln(1/a)). The boundary at zero vanishes and the derivative of the comparison function has absolute value at most 2/r. For |ρ|>Bt, bound the summand above by t²/|ρ|² and integrate using the same estimate on N. The result is at most Cnt/B. Choose a sufficiently small and B sufficiently large that these two upper bounds total at most nt/8. By (3) the middle annulus then contributes at least nt/8. Each of its summands is at most ln(1+a^(−2)). This proves the lower count in (1). Its upper count is (5) at Bt.

The annulus with t=Aβ proves the lower bound in (2). For the upper bound use

    Σρ |ρ|^(−s) = s ∫₀^∞ r^(−s−1) N(r) dr.

Use the quadratic estimate in (5) below β and the linear estimate above it. This gives (2) with convergence at both endpoints.

## An angular integral and an inverse-square cancellation

Write θρ for arg ρ modulo π, chosen in [0,π). For 1<s<2 one has the exact identity

    ∫₀^∞ H(t) t^(−1−s) dt
       = π/[s sin(πs/2)] Σρ |ρ|^(−s) cos(s(θρ−π/2)).                         (7)

For one zero substitute y=(t/|ρ|)² and take the real part of the integral of ln(1+cy), where c=exp(i(π−2θρ)). Integration by parts gives ∫₀^∞ y^(−1−h) ln(1+cy) dy = π c^h/[h sin(πh)] for h=s/2 and the principal logarithm. This follows first for c>0 by the beta integral, then on the slit plane by analytic continuation. For the absolute integral, uniformly in angle, the rescaled logarithm is O(y) near zero and O(1+ln y) at infinity. On [1/2,2] its positive part is bounded and its negative part is bounded by max(0,−ln|1−y|). Thus the absolute integral for each zero is ≤Cₛ|ρ|^(−s), giving the exchange of sum and integral by (2).

By (3) and (4), the integral in (7) divided by n is itself comparable to β^(1−s), with constants depending only on s. An Abel factor exp(−η|ρ|) in the zero sum can be removed as η decreases to zero by absolute convergence.

At the endpoint s=2, cancellation is necessary when β is small. Let V be the vertical cones |Re ρ|≤|Im ρ|/√3. The annulus at t=Aβ has inverse-square mass at least c n/β. On V one has Re(−ρ^(−2))≥|ρ|^(−2)/2, and everywhere it is ≥−|ρ|^(−2). Equation (6) therefore gives

    Σ_{ρ outside V} |ρ|^(−2) ≥ (Σρ |ρ|^(−2)−n)/3.

The contribution from all |ρ|>Dβ is ≤C n/(Dβ) by (5). Taking D large shows that whenever β is sufficiently small,

    Σ_{ρ outside V, |ρ|≤Dβ} |ρ|^(−2) ≥ c n/β.                               (8)

This counts angular mass with its stated weights. A uniform O(n) upper bound for that mass at the required marks would imply the gap.

There is also an exact finite part at s=2. With uρ=θρ−π/2 and q=n/2, it is

    ∫₀^∞ [H(t)−q t² 1_{t≤1}] dt/t³
       = q/2 + Σρ |ρ|^(−2) [ln|ρ| cos(2uρ) + uρ sin(2uρ)].                    (9)

Indeed H(t)=q t²+O(t⁴) at zero by analyticity and evenness. Subtract q/(2−s) from both sides of (7), expand at s=2 and take the limit from below. The signed leading coefficient is q by (6). The differentiated zero series converges absolutely for each graph by (5) and the absence of zeros in a neighborhood of zero. The estimate (8) explains why using just the signed value at s=2 loses the growing mass. Obtaining the arithmetic upper bound for the exceptional multipliers remains open.

## Concentration in any fixed angular sector at each scale

Write M₊=max X=n and M₋=max(−X). Put D₊(t)=M₊t−ln Z(t) and D₋(t)=M₋t−ln Z(−t). At every t≥β both satisfy

    0 ≤ D₊(t), D₋(t) ≤ C b ln(2+t/β).                                       (10)

Indeed let ℓ₀ be a frequency attaining the maximum of Y, where Y=X or −X. The two losses Y(ℓ₀)−Y(ℓ₀±h) are nonnegative and their sum, by the cosine addition formula, is at most 2Σⱼ(1−cos(2πh xʲ/p))=2nλ(h), where λ(h)=1−X(h)/n. The full set {h : λ(h)≤z} has fraction at least exp(−Cb ln(2/z)). Take z=min(1/2,β/t). Translating this set by ℓ₀ and using the exponential moment gives (10). The atom at the extremum also gives D₊(t),D₋(t)≤ln p.

The functions F₊(z)=exp(−M₊z)Z(z) and F₋(z)=exp(−M₋z)Z(−z) have absolute value at most one on the right half-plane. If ρ ranges over any finite subset of the zeros of F₊ there, counted with multiplicities, then at a positive real t,

    Σρ ln |(t+conj ρ)/(t−ρ)| ≤ D₊(t).                                       (11)

To see this, map the right half-plane to the unit disk with t as origin and divide out successively by the disk Blaschke factors for these zeros. Each quotient still has supremum at most one by Schwarz's lemma. The same bound for F₋ controls the left half-plane. For a t≤|ρ|≤Bt and Re ρ>0, a summand in (11) is at least 2t Re ρ/(t²+|ρ|²) by the power series for atanh. Hence for every 0<η<1 at t≥β,

    #{ρ : a t≤|ρ|≤Bt, |Re ρ|≥η|ρ|} ≤ (C/η) min(ln p, b ln(2+t/β)).          (12)

Here the constants a and B are those of (1). At t≥Aβ the proportion outside the vertical sector |Re ρ|<η|ρ| is therefore at most C ln(2+t/β)/(η t/β). This estimate holds at each individual scale.

Fix η>0. Choose a constant L sufficiently large in terms of η and put t=Lβ. Equations (1) and (12) put at least c n Lβ zeros in that annulus inside the chosen sector. Together with (2) this gives, for every fixed 1<s<2,

    n⁻¹ Σ_{|Re ρ|<η|ρ|} |ρ|^(−s) ≍_{s,η} β^(1−s).                           (13)

In particular even a sector of arbitrarily small fixed aperture suffices for the equivalence in (2). A rank fraction tending to zero forces divergent inverse moments inside every such sector, as well as the distinct inverse-square angular cancellation in (8).

## One fixed annulus already suffices

Fix an aperture 0<η<1. Let Kη(r) count the zeros in (a/B)r≤|ρ|≤r and |Re ρ|<η|ρ|, with a and B from (1). There are constants c₀,C>0 absolute and Dη>0 depending only on η such that

    Kη(r)/(nr) ≤ C r/β                       for all r>0,
    Kη(r)/(nr) ≥ c₀                          whenever r≥Dη β.                (19)

The first inequality is (5). For the second put t=r/B in (1) and (12) and choose Dη large enough that at least half the zeros are inside the sector. Thus the transition from fewer than (c₀/2)nr zeros to at least c₀nr zeros occurs at radii comparable to β in the sense of these two inequalities. Monotonicity of this normalized annular count is unnecessary.

In the logarithmic window and with the high-order cutoff in (2), Lehmer is equivalent to the existence of a single fixed radius r>0 such that, outside a density-zero set of primes, every eligible multiplier has Kη(r)<(c₀/2)nr. Indeed a rank fraction ≥δ allows any r<c₀δ/(2C). Conversely, this one count forces β>r/Dη. The aperture may be chosen arbitrarily small before choosing the radius. The measurement involves only finitely many zeros of each graph transform and stays a fixed positive distance from the origin. Along any sequence of eligible marks with β→0, every fixed annulus of this shape eventually shows the excess count.

## What real-frequency measurements see

Let φ(y)=Z(iy). Since F₊ is bounded by one on the right half-plane, subharmonicity gives the Poisson inequality

    (1/π) ∫_ℝ t[−ln|φ(y)|]/(t²+y²) dy ≤ D₊(t).                             (14)

For example map the half-plane to the unit disk with t as origin and apply the mean inequality for log modulus on concentric circles. Fatou's lemma for the nonnegative losses gives (14) at the boundary. The possible boundary point at infinity has measure zero. It follows from (10) that for t≥β

    t⁻¹ ∫_t^{2t} −ln|φ(y)| dy ≤ C min(ln p,b ln(2+t/β)).                    (15)

Thus on a sequence with β→0 the mean logarithmic loss per site tends to zero on every fixed interval [t,2t], t>0. More quantitatively, a loss ≥δn on at least a fraction h of this interval requires hδ≤Cβ ln(2+t/β). In particular, if the mean loss reaches δn then t≥β(exp(δ/(Cβ))−2) for t≥β. An estimate at physical frequencies away from zero can therefore discriminate between rank regimes.

There is an exact unconditional long-time measurement. Under the order condition ordₚ(x)>2n,

    lim_{R→∞} R⁻¹ ∫₀^∞ exp(−y/R) |φ(y)|² dy = (2p−1)/p².                    (16)

Indeed the elements exp(2πik/p), 1≤k<p, are linearly independent over the rationals by the p-th cyclotomic polynomial. Equality X(ℓ)=X(h) for nonzero frequencies says precisely that h/ℓ stabilizes the set {±xʲ : 0≤j<n}. Such a stabilizer lies in the subgroup generated by ±1 and x. Modulo signs the sites form a proper nonempty interval of consecutive residues in a cyclic group of order ord(x modulo signs)>n. Its indicator has a unique transition from zero to one, so only the identity translation preserves it. Thus h=±ℓ, and zero alone has X=n. There are 1+2(p−1) ordered equal pairs. Integrating termwise in the finite sum gives, at every R>0, the exact average of 1/[1+R²(X(ℓ)−X(h))²] over ordered pairs. Sending R to infinity yields (16). Ordinary uniform averages over [T,2T] have the same limit as T→∞ by integrating each frequency difference. Jensen's inequality then gives liminf of the mean logarithmic loss on these intervals at least (1/2)ln(p²/(2p−1)), taking T→∞ separately for each graph. A bound on how soon substantial loss occurs, uniform in the eligible marks, is essential for deducing a gap.

The same independence determines higher long-time moments. Set G=𝔽ₚ×/{±1}, m=ord in G of x, and g=gcd(m,n). The real cyclotomic elements exp(2πia/p)+exp(−2πia/p), a∈G, are linearly independent over ℚ by the same basis argument. Hence an integral relation Σ_{a∈G} cₐX(a)=0 says that the convolution of c with the n consecutive powers on each m-cycle vanishes. Subtracting neighboring window sums shows cᵢ=cᵢ₋ₙ on a cycle, so c is g-periodic there. The window equation is then equivalent to zero sum on one period. Every nonzero integral solution has ℓ¹ norm at least 2m/g, and for g=1 there is no nonzero solution.

Consequently the phases exp(iyX(a)), a∈G, have the same infinite-time mixed moments as independent uniform circle phases through every total degree strictly less than 2m/g. Expanding such a mixed moment integrates to zero unless the frequency sum is zero, which in this range requires each phase to be balanced separately. The time-average law exists for each finite graph, since trigonometric polynomials on the finite phase torus have time averages and approximate continuous functions there. For n=⌈log₂ p⌉ and every ordₚ(x)>p^δ with δ>0 fixed, m/g→∞. The normalized trace √(p/2) φ(y) consequently has the standard circular complex Gaussian as its limiting long-time law as p grows. Indeed the nonzero pairs each give coefficient √(2/p), the zero frequency contributes uniformly O(1/√p), and all fixed mixed moments of the nonzero part eventually agree with those of the corresponding sum of independent phases. The Gaussian is determined by its moments. Here the infinite-time limit is taken separately at each prime before p tends to infinity. In particular its second moment, and even this full limiting distribution, give no separation between ranks at high orders.

## A bounded interval with exponential decay for most multipliers

For each 0<ε<1 there are fixed u,c>0 such that at every sufficiently large prime, with n=⌈log₂ p⌉, all but at most p^ε multipliers have

    |Z(iy)| ≤ exp(−cn) for every u≤y≤2u.                                    (17)

This includes the whole indicated interval for each retained x. Here is a proof with explicit parameters. Fix u=min(1/8, ε ln(2)/4). For y∈[u,2u] write Jₖ(y) for the ordinary Bessel coefficients of exp(iy cos θ), with the coefficient of exp(ikθ) equal to i^k Jₖ(y). Their absolute values are bounded by the modified Bessel coefficients I_|k|(2u), from the exponential series. Their majorants sum over all integral indices to exp(2u). The all-zero coefficient vector contributes J₀(y)^n. In the other terms averaging over ℓ retains precisely the coefficient vectors k satisfying Σkⱼxʲ=0 modulo p. A vector with at least one coordinate nonzero modulo p survives for at most n−1 multipliers, by the polynomial root bound. The remaining nonzero vectors must have at least one coordinate of magnitude ≥p. Their total majorant is ≤n exp(2un) O(u^p/p!) at fixed u, by the Bessel series and a geometric tail. Hence

    Σ_{x≠0} sup_{u≤y≤2u}|Zₓ(iy)−J₀(y)^n| ≤ C n exp(2un).

The supremum can be taken before averaging since the majorants hold throughout the interval. For y≤1/4 the alternating series gives 0<J₀(y)≤exp(−y²/5). Except at Cn exp[(2u+u²/8)n] multipliers the discrepancy above is at most exp(−nu²/8). The exceptional count is ≤p^ε at large primes by the choice of u. Absorbing the factor two yields (17) with c=u²/9 for sufficiently large n. Equations (15) and (17) give a fixed positive rank fraction outside that set. The estimate leaves room for rare multipliers at every prime.

The same argument holds on a complex disk. For |z|≤R the Fourier coefficients of exp(z cos θ) have majorants I_|k|(R) summing to exp(R). For 0<R<π/2, the real part of I₀(z) is the circle average of cosh(Re z cos θ)cos(Im z cos θ), and is at least J₀(R)>0. Thus for any h>0, except at Cn exp[n(R−ln J₀(R)+h)] multipliers,

    sup_{|z|≤R} |Zₓ(z)/I₀(z)^n − 1| ≤ exp(−hn).

The same polynomial root count proves this by applying Markov's inequality to the uniform absolute discrepancy on the disk. Whenever R−ln J₀(R)+h<ln 2 this gives a fixed zero-free disk for almost every multiplier at each prime. Taking R and h small in terms of ε leaves at most p^ε exceptions.

## An exact integral over the real frequencies

Put J=π⁻¹∫_ℝ [−ln|φ(y)|]dy/y². With EX=0 the two exact half-plane identities are

    J + 2 Σ_{Re ρ>0} Re(1/ρ) = M₊,       J + 2 Σ_{Re ρ<0} |Re(1/ρ)| = M₋.    (18)

For a derivation write F(z)=exp(−M₊z)Z(z), U(z)=−ln|F(z)|, and d=M₊−EX. On the right half-disk of radius R, the harmonic function h(z)=Re(1/z−z/R²) vanishes on its boundary away from zero. Green's identity, with small circles removed about zero and the zeros of F, gives

    d = 2 Σ_{Re ρ>0, |ρ|<R} h(ρ)
        + π⁻¹ ∫_{−R}^R U(iy)(1/y²−1/R²) dy
        + 2/(πR) ∫_{−π/2}^{π/2} U(R exp(iθ))cos θ dθ.

Here U(z)=d Re z+O(|z|²) near the origin. Each interior zero contributes its multiplicity, and isolated boundary zeros give integrable logarithms. One can take R away from the moduli of the zeros. The last nonnegative term is at most C U(R/2)/R. Indeed the harmonic measure on the outer semicircle viewed from R/2 has density bounded below by c cos θ in the variable θ, by subtracting the disk Poisson kernels with poles at ±R/2. The nonnegative superharmonic function U dominates its boundary harmonic average. Now U(R/2)≤ln p from the extremal atom. The last term tends to zero, and the other two terms increase to their full limits. Replacing X by −X proves the second formula.

At n=⌈log₂ p⌉ the [central limit theorem for every multiplier of the indicated order](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md) implies J/√n→∞ uniformly as p→∞. Indeed substitute y=v/√(n/2) and apply Fatou's lemma on each fixed interval [−L,L]. Away from v=0 the resulting nonnegative integrand −ln|φ(v/√(n/2))|/v² tends to 1/2. Let L tend to infinity. Equations (18) also imply J≤n. Neither bound supplies the required loss at fixed positive frequencies in (15).

One arithmetic condition forces a count well inside the right half-plane. Suppose n−M₋≥h n for some fixed h>0. Subtraction in (18) shows Σ_{Re ρ>0}Re(1/ρ)≥h n/2. The part at |ρ|<vβ is O(vn) by (5) and integration against 1/r. At |ρ|>Vβ the part is O(n ln(2+V)/V), since the summands of (11) at t=Vβ are at least t Re(1/ρ) there. Choose v small and V large in terms of h. In the remaining annulus there are O(Vnβ) zeros by (5), and those with Re ρ<κ|ρ| contribute at most O(κVn/v). Taking κ small leaves at least cₕnβ zeros, counted with multiplicities, at vβ≤|ρ|≤Vβ with Re ρ≥κ|ρ|.

For example, a single integral relation Σaⱼxʲ=0 with odd Σaⱼ, weight Σ|aⱼ|≤L, and span at most (1−ε)n enforces this hypothesis with h=2ε/L⁴. It has at least εn/L² disjoint translates by the [support packing argument](which-sparse-relations-are-detected-by-the-original-cayley-bands.md). For any frequency, write θⱼ=2πℓxʲ/p and let dⱼ denote its distance to π modulo 2π. The relation implies Σ|aⱼ|dⱼ≥π, since Σaⱼθⱼ is a multiple of 2π while πΣaⱼ is an odd multiple of π. Some supported site therefore has dⱼ≥π/L and 1+cos θⱼ≥2/L². Sum over disjoint supports to get n+X(ℓ)≥2εn/L⁴ for every ℓ. This condition gives a number of zeros between two positive radii comparable to β in addition to the inverse-square weight in (8).
