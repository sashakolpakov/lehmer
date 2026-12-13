# Which short power relations lift among slow generators of the same order?

Fix an odd prime p, write Q=ln p, and fix an order q dividing p−1. At each member x of a set A of generators of that order suppose there is a monic reciprocal irreducible polynomial Pₓ in ℤ[T] with a nontorsion unit root, Pₓ(x)=0 modulo p, degree at most D, and log Mahler measure at most h. The polynomials may vary with the generators. Join x to y whenever xᵘ=yᵛ for some integers 1≤|u|,|v|≤T. Retain all possible labels (u,v) on an edge. Suppose

    2T<q,                 D ln(2D)+4DTh<2Q.                              (1)

At one common reduction place above p, choose any root αₓ of each Pₓ above x. Every labeled edge lifts to the exact equality αₓᵘ=αᵧᵛ. The choices work simultaneously on paths of arbitrary length. In particular the signed product of the rational ratios u/v along every oriented closed path is one, where traversing an edge backwards uses v/u. Every connected component has at most

    O_{h₀}(D min(1, [ln(2Δ)]¹⁶/Δ))                                      (2)

members when h≤h₀. Here Δ is the least power degree of any lift in the component. It is the same for all its members. If h→0 with p, the bound in (2) is o(D) uniformly over components. Thus a large family at one order requires many representatives with no short rational-power connection, even through other members of the family.

## The equality at the common place

Reduction at a fixed place of the full algebraic closure sends the complete monic factorization of Pₓ to its factorization over the algebraic closure of the prime field. This supplies each chosen lift. Write F and G for the respective minimal polynomials of αₓᵘ and αᵧᵛ. They are reciprocal, since inversion preserves each original conjugacy orbit. They have degree at most D and log Mahler measure at most Th by the power rule for absolute Weil height. Their reductions both vanish at z=xᵘ=yᵛ and at its inverse. These points are distinct by 2T<q.

For distinct F,G, multiplication by G in ℤ[T]/F has determinant ±Res(F,G) and its rank drops by at least two modulo p. Thus p² divides their resultant and p⁴ divides the discriminant of FG. For any squarefree monic polynomial B of degree m, Hadamard on the rows of its Vandermonde gives ln|disc B|≤m ln m+2(m−1)ln M(B). At FG this is at most 2D ln(2D)+8DTh<4Q, a contradiction. Hence F=G.

If z were a repeated root of F modulo p then so would be z⁻¹. Multiplication by F′ in ℤ[T]/F would lose at least two ranks modulo p, so p² would divide disc F. Its logarithm is at most D ln D+2DTh<2Q. Consequently the reduction has a simple root at z. In the complete factorization of F there is exactly one algebraic root reducing there, which proves equality for the original choices. This extends the two-root discriminant argument for [a mark and its inverse](when-an-inverse-pair-identifies-a-single-small-rank-source.md) to powered labels at distinct marks and to the choice of the actual roots.

In the rational vector space of algebraic numbers under multiplication modulo roots of unity, a labeled edge identifies the vector at y with u/v times the vector at x. These vectors are nonzero, proving the closed-path assertion, including signs. The lifts throughout any component therefore belong to one multiplicative group of rank one modulo torsion. If two nonzero powers of two units coincide, larger common multiples of their exponents generate the same power-stable field. Indeed one can choose a multiple of every torsion quotient order of conjugates of each unit; exactly those conjugates having a torsion quotient coalesce thereafter. This proves the common least degree assertion. Apply the [exact-order count for rank-one lifts at one place, (1)–(3)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md) to get (2). The relative norm down to the stable field is a nontorsion unit of degree Δ and of the original log Mahler measure, by (3) there. Bounded degree and h→0 are incompatible by Northcott finiteness. This makes Δ→∞ uniformly for the stated limit.

## Applicability to small binary support at the original prime

Take n=⌈C ln p⌉ for a fixed C>0 and let b be an upper bound for the largest binary-dissociated mask of the n powers at every mark in A. A support bound |Sₙ(x)|≤Y implies bₙ(x)≤ln Y/ln 2. Suppose q>√p. Put c₀=1/(4√(3 ln 2)). If

    limsup b ln n/(n√ln ln n)<2c₀/C,                                    (3)

the [rank-sensitive source and degree bounds](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md) furnish choices with h≪_C b/n→0 and D≤(1/c₀+o_C(1))b/√ln(n/b). The polynomials are reciprocal for large p by Smyth's nonreciprocal gap. In particular D ln(2D)≤(2−ε)Q for some ε>0 and all large p. One may take any positive integral T<min(q/2,εQ/(4Dh)). The permitted T tends to infinity. The source theorem applies to all marks at that prime because q exceeds its fixed multiple of b. Neither the number of marks nor the path length enters (1). For (3) alone, the count still leaves open how many separate components can occur.

## Counting overlapping dilates without a small-degree threshold

At any prime let A consist of any chosen set of roots of one monic irreducible nontorsion unit polynomial P that have the same exact order q. Put d=deg P and H=ln M(P). For any set U of m distinct positive integers coprime to q, there is the simultaneous bound

    Q Σ_{u≠v in U} |Aᵘ ∩ Aᵛ| ≤ md ln(md)+2md H Σ_{u in U}u.              (4)

For each u take the minimum polynomial Fᵤ of αᵘ at a complex root α of P. Distinct positive u give distinct absolute Weil heights, so these polynomials are pairwise distinct, including when some powered conjugates coalesce. Every member of Aᵘ is a root of Fᵤ modulo p. For each pair the degree of the reduced gcd bounds the number of shared roots, and p to this gcd degree divides the integer resultant by the same rank argument. The squarefree product of all Fᵤ has degree at most md and log measure at most HΣu. Its discriminant contains the square of each pairwise resultant. The preceding Vandermonde bound gives (4).

The power maps in U are bijective on the generators of order q. Thus the left side counts all ordered equalities xᵘ=yᵛ at distinct exponents, with x,y in the specified original family, times Q. In particular the union of all the powered sets has size at least m|A| minus half the right side of (4) divided by Q. If U⊂[1,T], the proportion of the m|A| power evaluations lost to repetitions is at most d[ln(md)+2mTH]/(2Q|A|). This controls the arrangement of a same-source family even if (1) fails. It makes no assumption on the factorization of q, and it does not bound the total count over unrelated native sources.
