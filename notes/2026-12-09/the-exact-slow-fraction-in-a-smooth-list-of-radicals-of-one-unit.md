# The exact slow fraction in a smooth list of radicals of one unit

Fix a nontorsion algebraic unit α whose class in the units of K=ℚ(α) modulo roots of unity is primitive. Fix a finite set J of positive integers, 0<δ<1/2, 0<θ<1 and η>0. Write n=⌈log₂ p⌉ and Sₙ(x) for the binary subset sums of the first n nonnegative powers of x. For j≥0 let Aⱼ(k)=ln|Sⱼ(αᵏ)|, with A₀(k)=0. Define, for 0<x≤1 and j=⌊1/x⌋,

    Fₖ(x)=((j+1)x−1)Aⱼ(k)+(1−jx)Aⱼ₊₁(k),    Iₖ={x∈(0,1] : Fₖ(x)<δ ln 2}.

Here |Iₖ| denotes length. Outside a density-zero set of primes the following holds simultaneously at every reduction z of α of order q≥p^η. Put y=(θ/8)n^θ, and let B be the least common multiple of all y-smooth integers b≤n coprime to q. In ⟨z⟩ take g=z to the inverse of B modulo q. Consider the distinct positive exponents kB/b with k∈J, b≤n dividing B and gcd(k,b)=1. They are all at most exp(n^θ), and their residues g^(kB/b) are distinct. At these exponents the number of slow multipliers has the following explicit coefficient:

    (1/n) #{(k,b) : |Sₙ(g^(kB/b))|≤p^δ}
        = ρ(1/θ) Σ_{k∈J} |Iₖ| φ(kq)/(kq) + o(1).                         (1)

The error tends to zero uniformly over the indicated reductions. Each multiplier has order q/gcd(k,q). To count only generators of the same order as g, restrict the sum and count to k coprime to q. The density-one set may depend on the fixed input data. Formula (1) counts this specified collection inside the [consecutive-powers test](how-many-slow-multipliers-fit-in-consecutive-powers-of-a-generator.md).

## Exact native counts at the threshold

If βᵇ=αᵏ and gcd(b,k)=1, taking a relative norm over K and using a homomorphism on its free unit group taking α to one yields b | k[K(β):K]. The last degree is at most b, so it equals b. Base change from ℚ(αᵏ) now gives [ℚ(β):ℚ(αᵏ)]=b as well. Writing the n sites in lanes modulo b gives an independent power basis across lanes. There are n−jb lanes with j+1 digits and (j+1)b−n with j digits. Thus ln|Sₙ(β)|=n Fₖ(b/n) exactly, independent of the chosen complex root. This argument applies also when αᵏ generates a proper subfield of K.

Here is the uniform native-to-prime comparison needed for (1). On X<p≤2X include both possible widths n. For each k∈J and b≤n, use the monic irreducible polynomials of the β above all conjugates of α. There are polynomially many labels in n, each of degree O(n) and log Mahler measure O(1): the monic product over the embeddings of K of (Tᵇ−σ(α)ᵏ) has degree b[K:ℚ] and log measure k ln M(α). Every y₀ satisfying y₀ᵇ=zᵏ modulo p is covered by such a label. Any nonzero value W(β) of a signed n-digit word has log absolute norm O(n ln(2n)), from its degree and measure. On this dyad it can therefore vanish after reduction at only O(ln(2n)) rational primes.

For each label choose one binary word for each distinct native sum, and draw two representatives independently and uniformly. If the native support size s exceeds 2(2X)^δ, a reduced support ≤p^δ creates an extra collision probability at least p^(−δ)−1/s ≥ (2X)^(−δ)/2. The sum over dyadic primes of the maximum such extra probability over reduction roots is O(ln(2n)), by averaging the nonzero norm bound on distinct representatives. For s≤2(2X)^δ, test all pairs of distinct representatives separately, discarding every prime adding any collision. In all, outside O(X^(2δ)(ln X)^C) primes, all the labels give the exact native slow-or-fast decision at threshold p^δ and all native supports at most 2(2X)^δ retain their exact partitions. Here C may depend on the fixed data. This error is negligible relative to the dyadic primes because 2δ<1. The word value at g^(kB/b) is covered since its b-th power is zᵏ.

## Smooth denominators and the contribution of each numerator

An integer b≤n divides B exactly when it is y-smooth and coprime to q. Also ln B≤π(y)ln n≤n^θ/2 for large n by the prime number theorem. Thus kB≤exp(n^θ) for every k∈J, and kB<q. Reduced fractions k/b are distinct, proving distinctness both of the exponents and of their residues. The order formula follows since B/b is coprime to q.

For each fixed interval (a,c]⊂(0,1], count denominators in (an,cn] that are y-smooth and coprime to kq. If one tests only the prime divisors ≤L of kq, the normalized count is

    (c−a)ρ(1/θ) ∏_{ℓ|kq, ℓ≤L} (1−1/ℓ) + o_L(1)

uniformly in q. Indeed there are finitely many possible sets of tested primes, and inclusion-exclusion uses Dickman's fixed-parameter asymptotic at the interval endpoints divided by each fixed divisor. Take L larger than every prime dividing any k. The remaining normalized error is bounded by Σ_{ℓ|p−1, L<ℓ≤n}1/ℓ. Its mean on the dyadic primes is O(1/L) by Brun–Titchmarsh. The difference on restoring all Euler factors satisfies the same bound up to o(1), since Σ_{ℓ|p−1, ℓ>n}1/ℓ≤ln p/(n ln n). Letting L grow after X gives convergence in probability uniformly in q|p−1; a diagonal choice yields convergence off one set of prime density zero. The same argument applies to finitely many fixed intervals, then to a countable collection by diagonalization. The [consecutive-powers note](how-many-slow-multipliers-fit-in-consecutive-powers-of-a-generator.md) gives the corresponding fixed-parameter smooth count and the uniform prime mean in its lower construction.

For n=⌈log₂p⌉, the actual cutoff δ ln(p)/n approaches δ ln 2 strictly from below for every odd prime. On any [ε,1], Fₖ is linear on finitely many intervals. Away from finitely many boundary points, the cutoff eventually selects exactly Iₖ, even on any constant segment equal to δ ln 2, which is excluded under both tests. Boundary neighborhoods of total length tending to zero and b<εn contribute at most their length times n plus O(1) per interval. This proves (1) by letting ε decrease to zero.

For example, for the same seed with 2 ln M(α)<δ ln 2, the numerators 1 and 2 each have |Iₖ|>0. Indeed the fixed-unit archimedean support estimate for αᵏ gives limsupⱼ Aⱼ(k)/j≤ln M(αᵏ)≤k ln M(α). Hence Iₖ contains an interval next to zero. Numerator 2 adds a disjoint family, increasing the coefficient in (1) over numerator 1 by ρ(1/θ)|I₂|φ(2q)/(2q). Its order is at least q/2 and is exactly q when q is odd. This increase uses the same g and the same exponent bound. The formula does not determine the optimum over all generators.

## An unconditional example with both numerators at the same order

Take δ=0.49. The [classical degree-ten Lehmer unit](../../solved-conjectures/research/lehmer-mahler-measure/short-geodesics-tested-by-full-mahler-measure.md) λ>1 has Mahler measure λ=1.1762808… and 2 ln λ<δ ln 2. In its field write λ=ξαᵗ with α primitive modulo torsion. Then α remains primitive in ℚ(α), and ln M(α)≤ln λ. The real embedding allows α>0 after changing its sign. Put E=ℚ(α,√α) with the positive square root in that embedding. In the normal closure of E(i) over ℚ, complex conjugation fixes E pointwise and sends i to −i. Chebotarev for its conjugacy class therefore gives a fixed positive lower dyadic proportion of primes p≡3 mod 4 with a degree-one place of E. At that place α reduces to a square, so its order q divides the odd integer (p−1)/2. The primes where some such reduction has order ≤√(2X)/ln X divide the product of the nonzero norms of αʲ−1 through that cutoff, whose absolute logarithm is O_α(X/ln²X); this deletes o(X/ln X) dyadic primes. Thus q>√p/ln p on a positive lower dyadic proportion. Both numerator families retain exactly q, and both I₁ and I₂ have positive length.

For an explicit positive *increment* uniform in p on a positive proportion, the Euler factors in (1) also stay bounded away from zero there. Discard all but a subset of the preceding primes where Σ_{ℓ|p−1, ℓ>L}1/ℓ≤1. With fixed L large enough the prime-mean bound in the proof leaves at least half their lower proportion. The finitely many primes ≤L then cost a fixed positive product, and ∏_{ℓ|p−1, ℓ>L}(1−1/ℓ)≥exp(−2). This example works for each fixed θ and makes no assertion of a seed at arbitrarily small δ.
