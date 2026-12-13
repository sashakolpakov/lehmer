# How much of the common Mahler measure survives one power of the sparse-return gcd

Let D be any monic integral polynomial of degree d≥1 and unit constant coefficient. In A=ℚ[T]/D, write D_m for the minimal polynomial of Tᵐ, H=ln M(D), and H_m=ln M(D_m), for positive integers m. The subscript m here refers to a power. The polynomial G below is the gcd of the original modular returns at a specified Hamming cutoff. All logarithms are natural.

## A height budget for power collisions

If H>0 there are numbers C_ℓ∈[0,1], indexed by rational primes, such that for every m≥1

    1−H_m/(mH) ≤ Σ_{ℓ|m} C_ℓ,       Σ_ℓ C_ℓ ln(ℓ−1) ≤ 2 ln d.              (1)

In particular a prime ℓ∈[R,2R], R sufficiently large, satisfies H_ℓ≥ℓH(1−C ln(2d)/R) with an absolute C. Also, for any finite collection of pairwise coprime positive integers m_i,

    ∏_i H_{m_i}/(m_i H) ≥ 1/d.                                            (2)

One can more generally raise the factors in (2) to nonnegative weights w_i whenever Σ_{i:ℓ|m_i} w_i≤1 for each prime ℓ.

At any root α of D of multiplicity j, the derivative of z↦zᵐ is nonzero. The multiplicity of αᵐ in D_m is therefore the maximum of the multiplicities in its power fiber. This follows also by substituting Tᵐ into a candidate annihilator and testing vanishing to each prescribed order. Only roots with modulus greater than one contribute to H. Partition these by torsion ratios, and in each class take the finite sets S of roots of multiplicity at least j for successive j≥1. All members of one S have the same modulus r>1. Weight that set by |S|ln(r)/H; these weights sum to one. Power fibers never cross classes. The identity for maximum multiplicities yields

    H_m/(mH) = weighted mean of |S^m|/|S|,       S^m={zᵐ : z∈S}.

Fix S and a base point γ∈S. All z/γ belong to a finite cyclic group of roots of unity. For X uniform on S and X′ an independent copy, denote by X_ℓ the ℓ-primary component of X/γ. Given Y=Xᵐ, X is uniform on its fiber. Draw a fresh conditionally independent X″ on this fiber. Then Pr(X≠X″)=1−|S^m|/|S|. Distinct X,X″ must differ in some ℓ-primary label with ℓ|m; their ratio has order dividing m. For each ℓ the conditional disagreement probability is at most Pr(X_ℓ≠X′_ℓ), by convexity of the sum of squared label masses under conditioning. Use these latter probabilities averaged over S for C_ℓ. For each fixed X,X′, the two roots of D generate a number field of degree at most d², and it contains the root of unity X/X′ of order q. Thus

    ∏_{ℓ: X_ℓ≠X′_ℓ}(ℓ−1) ≤ φ(q) ≤ d².

Taking logarithms proves (1), including prime-power strides. The prime selection uses Σ_{R≤ℓ≤2R}ln(ℓ−1)≫R for large R.

For (2), Jensen gives |S^m|/|S|=E[1/|fiber(Y)|]≥exp(−H_Sh(X|Y)). This conditional entropy is at most H_Sh((X_ℓ)_{ℓ|m} | (X_ℓ)_{ℓ∤m}), since all primary components outside m are determined by Y. In any fixed prime order, expand the latter entropy by the chain rule. The term of each coordinate ℓ is at most its conditional entropy given all preceding coordinates. The fractional incidence assumption therefore bounds the weighted sum by H_Sh(X)=ln|S|. Finally take the weighted mean over S and apply Jensen once more, using |S|≤d. This proves (2).

## A full-polynomial estimate at the observed prime

Let E be the collision entropy of the original n fair binary sites 1,x,…,xⁿ⁻¹ in a prime field, v=E/n→0, and let G be the nonempty normalized sparse-return gcd at Hamming cutoff s≤n in [the modular gcd theorem](what-the-sparsest-modular-collisions-determine-about-their-common-roots.md). Write d=deg G. A constant gcd or H=ln M(G)=0 already satisfies every upper bound below. Put t=s/(4n), A₀=t/v=s/(4E), and L=ln A₀. There are absolute constants K,c,C>0 such that for A₀≥K and

    v ln(2d) ≤ c L,

the entire G, including repeated factors, satisfies

    ln M(G) ≤ v [1+C v ln(2d)/L + C exp(−c A₀^{9/10})] + (C/n) exp(−c s).     (3)

In particular if s/E→∞ and v ln(2d)=o(ln(s/E)), the upper coefficient is 1+o(1) for the logarithmic measure of the whole gcd. The degree may be replaced by n in the sufficient hypothesis.

Let U_G(t) be the native probability that a word with independent digits of probabilities t/2,1−t,t/2 is zero modulo G. Write G_m for the powered minimal polynomial and H_m=ln M(G_m). For every integer m≥1, every n, and 0<t≤1/2, the discrete Gaussian Z_a=Σ_{j∈ℤ}exp(−j²/(2a²)) gives

    −n⁻¹ ln U_G(t) ≥ m⁻¹ ln[Z_a/Z_{a exp(−H_m)}],        a²=4mt/π².           (4)

Indeed, take the Haar average of the nonnegative factors 1−2t sin²(π y_j), where y_j is evaluation of a character on Tʲ in the additive lattice ℤ[T]/G. Separate the m exponent classes by Hölder with exponent m. Inside one class the powers generate the additive lattice of an ordinary word in Tᵐ times a common unit; restriction of Haar to characters of this sublattice is Haar. Its relations are precisely polynomial multiples of G_m. The mth power of each Fourier factor is at most exp(−2π²a²||y||²), which in turn is at most the centered integer Gaussian's characteristic function, by the paired Poisson formula. For a progression of length b the Gaussian return has denominator Z_a^b. Its numerator is at most Z_{a exp(−H_m)}^b. Reflect the contracting roots of G_m, preserving the coefficient two-norm and giving constant coefficient of modulus exp(H_m). The first nonzero coordinates of its successive monomial multiples serve as triangular pivots on the integral cofactors. Each pivot has this spacing, and its shifted Gaussian sum is at most the centered one. At most b pivots occur, including when b<deg G_m and only the zero relation is possible. Empty classes have factor one. Multiplying all classes with the mth roots from Hölder gives (4). This argument makes no independence assumption on different exponent classes. [Reflected Gaussian pivots](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

At the prime, reducing the digit bias from 1/2 to t increases the Fourier return factors pointwise. The probability of more than s occupied sites is at most (e/4)^s. Every remaining modular return vanishes modulo the entire G, including its multiplicities. Hence

    −n⁻¹ ln U_G(t) ≤ v + C exp(−cs)/n.

Here A₀≥K ensures that (e/4)^s is exponentially smaller than e^(−E). Take R=L/(100v), and by (1) choose a prime m∈[R,2R] with H_m≥mH(1−Δ), where Δ=C ln(2d)/R≤1/4 by reducing the absolute hypothesis constant. Also H_m≤mH. We need no preliminary estimate for H. For any 0≤g≤2mv, Poisson summation gives

    ln[Z_a/Z_{a exp(−g)}] ≥ g−C exp(−c A₀^{9/10}).

Indeed a²≫LA₀ and 2mv≤L/25, so (a exp(−g))²≫LA₀^{23/25}. Apply this first with g=min(H_m,2mv), using monotonicity of the Gaussian ratio. Equations (4) and the modular upper imply g/m≤v+O(v exp(−c A₀^{9/10})+exp(−cs)/n). For large absolute K this is less than 3v/2, since E≥ln 2. Thus g=H_m. Substitution of H_m≥mH(1−Δ) proves (3), in particular establishing H=O(v) directly.

## Composite strides and actual sparse gcds

A choice among smooth or squarefree integers of comparable size does not remove the degree dependence in this power-selection argument. For any monic unit polynomial P with log measure h>0, put J=lcm(1,…,floor(2R)), D=P(Tᴶ). For every m|J the full powered minimal polynomial is P(T^(J/m)). Its root fibers have exactly m elements for each root of the image, with the original multiplicities unchanged. Hence H_m=h and H_m/(mh)=1/m, simultaneously for every 1≤m≤2R. For fixed P, ln deg D is of order R by the prime number theorem. Thus the obstruction occurs at the scale of the degree budget in (1). Also every fractional packing in (2) by integers 2≤m≤2R has total weight at most π(2R), by counting one of the prime divisors of each m.

This happens for an actual sparse gcd at prime reductions. One unconditional seed is P=T²−T−1. Its positive real root φ generates the positive units of ℚ(√5) up to sign: there is no unit strictly between 1 and φ at this real place, since for such a unit u neither u+1/u nor u−1/u is an integer. Division by a suitable power of φ then gives the assertion. If αᴶ=φ, the relative norm of α puts φ^[ℚ(α):ℚ(φ)] in the Jth powers of the unit lattice modulo torsion. Thus this degree is J and P(Tᴶ) is irreducible. For each fixed J and all sufficiently large degree-one reductions, at the natural width n=ceil(log₂p) every modular signed return is native: a nonzero native norm has absolute value at most n^(2J)φ^(n−1)<p. Once n>2J, the signed trinomial P(Tᴶ) itself belongs to the collection at every s≥3. It follows that G=P(Tᴶ) there.

Conditionally on failure of Lehmer's conjecture this obstruction also occurs at genuinely slow original multipliers. Choose seeds P of log measure h→0 for which every P(Tᴶ) is irreducible and is the complete simple noncyclotomic part of the gcd of two signed polynomials. The [simultaneous power substitution theorem](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#simultaneous-power-substitutions-and-units-on-the-same-rational-line) provides these seeds. Choose any desired R, possibly depending on the seed, and then fix J as above. For sufficiently large degree-one reductions the natural-width partitions are native by the same norm bound using the fixed degree and h<ln 2. There are arbitrarily large completely split primes with order above √p after the [fixed-source density-zero deletion](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees). For s at least the weights of both witnesses and n beyond their widths, the nontorsion part of the actual G is exactly P(Tᴶ): all modular returns are native and the two witnesses exclude every additional positive-measure factor or copy. Cyclotomic factors of G have zero measure after every power. The fixed-source native support estimate and the binary atom bound give I(h)≤v≤h+o(1), with I(h)=h+O(h²) as h→0, upon taking primes sufficiently large separately for each seed and J. Thus v/h→1 on a diagonal sequence. For example any fixed positive ratio s/n≤1 eventually includes both witnesses, even when J and R change between sources. All the candidate powers m∈[R,2R] have H_m/(mH)=1/m on these actual slow gcds. This limits the single powered-polynomial estimate (4); full independent residue lanes for a pure substitution still carry information.

