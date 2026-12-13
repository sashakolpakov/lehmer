# The large eigenvalues at one order from two consecutive dilations

Put q=ln p, m=⌊√q⌋, t=⌈q/8⌉, and retain z of multiplicative order above √p with at most exp(m/2) binary subset sums at the first m powers. Take B_z to be the first central power interval containing √p frequencies, and C_z(u)=|B_z∩u⁻¹B_z|. Explicitly, B_z uses the least r for which ‖hz^i/p‖≤r for every 0≤i<t holds at √p or more values of h. At each exact order form the symmetric matrix on all its retained generators, defined using just 𝔽_p:

    W_ij = min { C_i(j^t), C_i(j^(t+1)), C_j(i^t), C_j(i^(t+1)) }.       (1)

The letters i,j in this formula are field elements. A matrix of dimension zero has no eigenvalues. Fix A>1. Outside O_A(X/(ln X)^A) prime characteristics on X<p≤2X, the following estimates hold at every order simultaneously. Let α_i reduce to i, using the irreducible unit factor from its signed prefix, write K_i=ℚ(α_i), d_i=[K_i:ℚ], and H_i=ln M(α_i)<ln 2. For two marked fields call them compatible if an isomorphism takes the specified prime to the specified prime. Then

    ln W_ij = q/2−(t+1)max(H_i,H_j)+O_A(m ln(2q))   for compatible fields,
    ln W_ij = O_A(m ln(2q))                          otherwise.              (2)

In particular the purely finite matrix 1[W_ij>p^(2/5)] is exactly the equivalence relation of compatibility for all large good primes. Its blocks of ones are positive semidefinite and its rank is the number of compatible-field classes. For the unthresholded W the following statement is equivalent to Lehmer:

    For some 0<δ<1/2 on a density-one set of primes, the largest number,
    over all tested orders, of eigenvalues of W greater than p^(1/2−δ)
    is o(m).                                                                (3)

One can instead restrict the orders to those above max(√p,p^(1−η)) for any fixed η>0. Under a positive gap that eigenvalue count is zero for suitable δ. Under failure, for each such δ,η it is at least c m at a single eligible order on a positive lower proportion of primes in each large dyad.

## What the mixed observations measure

For u_i(z) the minimum of d_i h(θ) over θ∈K_i reducing to z at the specified prime, the [one-field height formula](the-number-field-height-of-every-rich-dilation-of-a-measured-power-interval.md) gives ln C_i(z)=(q/2−u_i(z))₊+O(m ln(2m)). Here h is absolute logarithmic Weil height.

For each large p fix once a prime of the algebraic closure over p, or equivalently work in an algebraic closure of ℚ_p with a fixed residue map. Realize every α_i as the root of its marked polynomial reducing to i. This is unique at this residue since the polynomial has discriminant of absolute value <p. A compatible embedding can then be read as actual inclusion of the corresponding fields in this realization whenever the image of the chosen generator is prescribed by its residue. For the powers we first exclude primes that could make distinct conjugates coincide on reduction.

More precisely put Q=ln X, m₀=⌈√ln(2X)⌉. The possible P_i have cardinality exp(O(m₀)), since they divide signed polynomials of degree ≤m₀. There are O(1) possible values of k∈{t,t+1} on a dyad. For P_j in the catalogue, the monic minimal polynomial G of α_j^k has degree ≤m₀ and logarithmic measure ≤k H_j=O(Q). Thus ln‖G‖₁=O(Q), and its discriminant has log absolute value O(m₀ Q) by the Vandermonde–Hadamard bound. Discard all prime divisors of those nonzero discriminants in the dyad. This deletes only exp(O(m₀)) primes. In particular in the fixed realization the unique root of G with residue j^k is α_j^k.

The [bounded-height count and norm sieve](when-two-square-root-sized-frequency-sets-detect-the-same-number-field.md#a-sieve-for-the-one-required-shift) apply to each ordered pair (P_i,G). If d_i h(θ)≤w=Q/2−C_A(m₀+1)ln(2Q) and G(θ)≠0, the number of dyadic characteristics at which it vanishes on reduction at some place of K_i is at most (d_i ln‖G‖₁+deg(G)w)/Q=O(m₀+1). There are at most exp(2w+O((m₀+1)ln(2Q))) such θ for each field, permitting the place to vary. Outside O_A(X/Q^A) primes every such vanishing therefore comes from an exact root of G. This applies to all the catalogue pairs and both powers.

If α_j^k belongs to K_i, its intrinsic degree-normalized height in K_i is (d_i/d_j)kH_j. If a minimizing lift has height ≤w it must equal this root, and otherwise all lifts have height >w. If α_j^k is outside K_i the latter alternative is forced. We obtain

    ln C_i(j^k) = (q/2−k H_j d_i/d_j)₊ + O_A(m ln(2q))    if α_j^k∈K_i,
    ln C_i(j^k) = O_A(m ln(2q))                           otherwise.         (4)

If both consecutive powers belong to K_i, their quotient is α_j, proving K_j⊂K_i. If this happens in both directions the two fields are equal in the realization. Conversely a compatible isomorphism must take α_j to the unique root with residue j in this realization. Thus compatible fields are equal there. In that case d_i=d_j and all four exponents in (4) are positive since (t+1)ln 2<q/2. Taking the minimum proves (2). Using just the lag t in this argument would detect only the two powered subfields. A power can generate a proper subfield of the original marked field.

## The eigenvalue count

Under Lehmer put h₀=inf ln M(α)>0 over nontorsion algebraic units. Every row label is nontorsion. Formula (2) bounds each entry by p^(1/2−h₀/8+o(1)), increasing this bound to exp(O_A(m ln(2q))) if that exponent is negative. The whole matrix has at most m3^(m+1) indices: each retained mark is a root modulo p of at least one nonzero signed prefix relation. Thus the absolute row-sum bound gives the asserted spectral saving for sufficiently small δ>0.

Under failure the [same-order family with distinct field degrees](when-two-square-root-sized-frequency-sets-detect-the-same-number-field.md#size-of-one-compatible-family-and-the-diagonal-obstruction) supplies at least c m retained generators at one required order, all of measure H<min(1/4,4δ), with pairwise incompatible fields. The primes have positive lower dyadic proportion, even after the common sieve. On the principal submatrix the diagonal is at least exp(q/2−(t+1)H−O_A(m ln(2q))) and each off-diagonal at most exp(O_A(m ln(2q))). Take any ⌈c′m⌉ of the indices with 0<c′<c. Every eigenvalue of this submatrix exceeds p^(1/2−δ) for large primes by the disk bound for eigenvalues using the absolute row sums of the off-diagonal entries. Interlacing for the full symmetric matrix proves (3) in the stated contrapositive direction. No upper bound of o(m) on its large eigenvalues has been established without the Mahler gap.
