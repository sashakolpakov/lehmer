# A Pisot check on the finite cancelled determinant

Internal screening result. For each B<2 the minimal polynomial P of any Pisot number β≤B satisfies λ(P)=∫log⁺|P|≤C_B, log D_d(P)≤4C_B d, and I_{exp(−1/d),d}=O_B(d). The integrals use circle probability measure. An absolute constant works on the entire regular Pisot class below 2, including sequences tending to 2. All Pisot numbers below 2 are units by the absolute norm. Every Pisot number is power-stable since a field drop of β^j requires a second conjugate of β with the same j-th power, contrary to its unique expanding place.

## The seven defining hosts

Use Theorem 6 and Table 1, pp. 3–4, in [Panju, Beta Expansions for Regular Pisot Numbers](https://cs.uwaterloo.ca/journals/JIS/VOL14/Panju/panju2.pdf). Let |x|=1 and y=x^r. Every regular number is a base root or a root of x^n f±a. In the two Ψ rows below both f and a have already been multiplied by x−1. Write L(q)=|q|². The three columns give the base, perturbation and exact value of L(f)−L(a).

| f | a | L(f)−L(a) |
|---|---|---|
| xy−2y+x−1 | y−y/x+1 | L(x−1)L(y+1) |
| same | y−x+1 | L(x−1)L(y+1) |
| same | (y+1)(x−1) | L(x−y−1) |
| x²y−2xy+1 (cleared Ψ) | (x−1)(xy−1) | L(y−1) |
| same | y−1 | L(x−1)L(xy−1) |
| x⁴−x³−2x²+1 | x³+x²−x−1 | L(x⁴−x²+1) |
| same | x⁴−x²+1 | L(x−1)L(x+1)² |

Each identity follows by replacing conjugation by (x,y)↦(1/x,1/y) and multiplying. Cancel L(x−1) in the two Ψ rows and use continuity. Hence |a|≤|f| on the whole circle for the original pair. The three unmodified base polynomials are monic Pisot minimal polynomials, with no circle roots. By Rouché the polynomial x^n f±(1−ε)a, 0<ε<1, has exactly one exterior root, with multiplicity: its degree equals deg(x^n f), and it has the same number of interior roots as x^n f. Taking ε↓0 leaves at most one exterior root. The Pisot number realizes it. Kronecker now shows that all other nonzero irreducible factors are cyclotomic. Restoring the factor x−1 on the Ψ rows adds only a cyclotomic factor. The bases obey the same bounds after this clearing. Thus the regular Pisot minimal polynomial P has a monic host F=P C of coefficient ℓ¹ length at most 9, where C is the full cyclotomic cofactor; discard any factor x first. These are the actual defining hosts. The longer beta-expansion companion can have other noncyclotomic factors and is unnecessary.

## The angular and determinant estimates

For a polynomial of at most nine terms its torsion zeros form a union of at most K=9⁹·210⁹ cosets of finite circle subgroups. Partition terms into minimal vanishing sums. By [Mann, Theorem 1](https://doi.org/10.1112/S0025579300005210) the ratios to a chosen monomial within each sum are roots of unity of order dividing 210. There are at most 9⁹ partitions and at most 210⁹ assignments, each compatible one defining one coset by the gcd of the exponent differences. A nonzero root has multiplicity ≤8 by the Euler-derivative Vandermonde on the distinct exponents. For j≤8 the torsion points of multiplicity ≥j thus form a union of at most K⁸ cosets by intersecting the zero sets of F and its first j−1 Euler derivatives, each of which keeps at most nine terms. Ignore any identically zero derivative. Inclusion-exclusion represents the log modulus of each layer's monic root product as a sum of at most 2^(K⁸) functions ±ln|z^N−ξ|, since each intersection is again empty or a coset. Each log has absolute-integral ≤2ln2 by Jensen. Thus λ(P)≤ln9+16(ln2)2^(K⁸) on the regular class, independently of r and n. Only absoluteness of this deliberately coarse bound matters.

[Talmoudi's classification in the effective form of Boyd, Pisot numbers in the neighbourhood of a limit point I](https://www.sciencedirect.com/science/article/pii/0022314X85900101) gives finitely many irregular Pisot numbers in [1,2−ε] for each ε>0. Take C_B to be the larger of the regular constant and the maximum λ over this finite exceptional set for B. The twisted-circulant bound is log D_d(P)≤4dλ(P). The exact radial comparison, with H=ln β, reads 0≤log D_d(P)−2dH−I_{exp(−1/d),d}≤d. This controls the difference of the two Fredholm logarithms, retaining the cancellation. Growth of the first logarithm (the smoothed power-sum energy) alone would not give a counterexample. The relevant archived results are the whole-cyclotomic cofactor lemma in binary-occupancy-for-salem-numbers-from-cyclotomic-interlacing.md and the twisted-circulant and radial identities in how-binary-occupancy-in-one-interval-controls-mahler-measure.md.

This screening gives no uniform conclusion for the irregulars tending to 2 or bounded Pisots above 2. The sufficient one-band criterion for Lehmer can choose an upper endpoint below the plastic number, the smallest Pisot number; a Pisot counterexample in a broader band would not settle that criterion. No new reciprocal small-measure bound is asserted.
