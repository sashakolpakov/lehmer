# How large the odd periods of one slow binary multiplier must be

Let α be a nontorsion algebraic unit, P its minimal polynomial, H=ln M(α), and d=deg P. Sample a geometric root Z of P modulo 2 with probability equal to its algebraic multiplicity divided by d. Write D for the eventual degree of α raised to successive powers of two. All logarithms are natural.

For any fixed δ>0 there are c_δ,h_δ>0 such that, if H≤h_δ, then for every odd positive integer t,

    Pr(ord Z divides t) ≥ δ    implies    t ≥ c_δ D/[H(1+ln D)].          (1)

This includes the joint period of any δ proportion of the original primary degree. Also, for an arbitrary finite set S of geometric residues,

    Pr(Z∈S) ≤ C [H + √(|S|(1+ln D)/D)].                                  (2)

Thus orders at most Y together carry at most C[H+Y√((1+ln D)/D)] for Y≥1. Along H→0, almost all the original primary mass has order exceeding exp(c H^(−1/3)ln(1/H)) for some absolute c>0. Both statements allow every degree drop along dyadic powers. A smaller discriminant term can replace 1+ln D throughout.

## Passing through every dyadic degree drop

Let K=ℚ(α) and let K₀ be the eventual field in its descending chain of subfields ℚ(α^(2^j)). The index e=[K:K₀] is a power of two since every consecutive extension has degree one or two. For j on the final plateau all conjugates of α over K₀ are α times roots of unity of 2-power order. Thus β=Norm_(K/K₀)(α)=ζα^e with ζ of 2-power order. All sufficiently large dyadic powers of β are dyadic powers of α generating K₀. Consequently β and every one of its dyadic powers generate that field, of degree D=d/e. Its absolute logarithmic Weil height is e times that of α, so ln M(β)=H exactly. At a place above 2 every conjugate of ζ reduces to 1. Over the d embeddings of K the reductions of the conjugates of α^e form the Frobenius permutation of the original multiset. Each conjugate of β occurs e times. Hence for the minimal polynomial P₀ of β,

    P mod 2 = (P₀ mod 2)^e.                                                (3)

In particular the original law of Z is exactly the multiplicity-weighted law for P₀, including the labels themselves.

Put G=1+max(0,ln D−D⁻¹ ln|disc P₀|). Write m_z for the multiplicity of z for P₀, so Pr(Z=z)=m_z/D. The [power-index inequality (1)](../../solved-conjectures/research/lehmer-mahler-measure/ramified-residue-multiplicities-in-prime-power-order-indices.md) applies to β at every dyadic Q≥2. Using Γ≤2(D−1)H gives

    D⁻¹ Σ_z (m_z−1) min(1,m_z/(Q−1))
       ≤ [2QH+G]/[(Q−1)ln 2].                                             (4)

For m_z>Q the summand is at least m_z/2. Thus Pr(m_Z>Q)≤C₀(H+G/Q) with absolute C₀. On the other roots, S contributes at most Q|S|/D. If |S|G/D<1 and S is nonempty, choose a dyadic Q≥2 within a fixed factor of √(DG/|S|), proving (2) with G in place of 1+ln D. For |S|G/D≥1 use the probability bound 1. There are at most Σ_{j≤Y}j geometric roots of all orders through Y. Finally Dobrowolski on β gives ln D ≥ c H^(−1/3)ln(1/H) as H→0. Indeed H≳(ln ln D/ln D)³ first gives ln ln D ≳ ln(1/H) and then the stated bound. This proves the order quantile. [Dobrowolski's theorem and its application to large powers](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md)

## One common odd period

Assume the hypothesis of (1). Choose H≤δ/(4C₀) and a dyadic Q within a factor of two above max(2,4C₀G/δ). The primary factors of P₀ belonging to roots with z^t=1 and m_z≤Q together have degree at least δD/2. All of these complete factors divide T^(tQ)−1 over 𝔽₂. The kernel of T^(tQ)−1 on 𝔽₂[T]/(P₀) therefore has dimension at least δD/2, by monic division or the primary decomposition.

Here is the integral upper bound needed at that same time j=tQ. If the kernel at time j has dimension k, then 2^k divides |Norm(1−β^(jv))| for every positive integer v. The kernel persists at its multiples, and the integer multiplication matrix on ℤ[β] has at least k even Smith factors. All determinants are nonzero. For any integer a≥2 multiply these divisibilities with exponents a−v for 1≤v<a. The Vandermonde of 1,y,…,y^(a−1) at |y|=1 has modulus at most a^(a/2). The polynomial ∏_{v<a, v≥1}(1−y^v)^(a−v) has that modulus on the circle and degree a(a²−1)/6. The maximum principle, also applied to its reversal, bounds its absolute norm at y=β^j by a^(Da/2) exp(jH a(a²−1)/6). Thus

    (k/D)ln 2 ≤ ln a/(a−1) + (a+1)jH/(3D).                                (5)

This is the [all-multiples determinant bound (9)](what-mixing-in-smaller-prime-rings-forces-on-the-original-binary-sites.md). Choose a depending only on δ so the first term is below δ ln 2/4. As k/D≥δ/2, we obtain tQH/D≥c'_δ. The upper bound Q≪_δ G proves (1) with G as claimed. The [everywhere-return bound (RO3)](../../solved-conjectures/research/lehmer-mahler-measure/ramification-weighted-residue-orders.md) controls the full period with its power of two. Here t sees only the orders of the geometric roots, and any fixed positive proportion of the primary degree suffices.

## Signed returns on the original power sites

Suppose P(x)=0 at an odd prime p. Whenever a nonzero signed polynomial F of span w and weight s vanishes at x and

    d ln s + (w−1)H < ln p,

it vanishes at α. After removing a monomial its nonzero native norm would be divisible by p and at most s^d exp((w−1)H). The [rank-sensitive marked-source theorem](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md#measuring-the-degree-at-the-given-mark) supplies such a P with H≪_C b/n at a mark of binary dissociated rank b=o(n), n=⌈C ln p⌉ and ordₚ(x)>Kb. The norm condition above specifies which observed returns transfer.

For example, if a native signed return, or a prime return satisfying that condition, has an odd coefficient at every site of a consecutive interval of length m and no other sites, every dyadic geometric root has order dividing m. Modulo 2 its polynomial is a monomial times (T^m−1)/(T−1). In particular the odd part of m is at least c D/(HG) for small H, irrespective of the power of two dividing m.

More generally suppose the reduction of a return is, up to a monomial, the product of k geometric sums 1+T^(s_i)+⋯+T^((m_i−1)s_i), with s_i,m_i positive. This includes arbitrary signs on the distinct sites of a proper k-dimensional arithmetic box. Every root of P modulo 2 then has order dividing at least one m_i s_i. For fixed k, one of these periods contains a fraction at least 1/k of the primary mass. Its odd part is at least c_k D/(HG) once H≤h_(1/k). The constraints allow all generator orders in characteristic two to be large. They give a restriction on native or faithfully lifted returns, and leave the uniform linear entropy bound open.
