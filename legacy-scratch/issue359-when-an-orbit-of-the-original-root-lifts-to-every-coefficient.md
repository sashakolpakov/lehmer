# A full orbit of the marked root forces the same symmetry in the integral plateau polynomial

Let p be prime, x∈F_p^× and Λ_t the lattice of coefficient vectors of integer polynomials of degree <t vanishing at x modulo p, in the Euclidean coefficient metric. For a real w choose a primitive sublattice M⊂Λ_t minimizing ln det M−w rank M, with largest rank in a tie. Write V=span_Q M. Assume we are at a principal plateau

    V=T^ℓ D(T) Q[T]_{<k},       k≥1,

where D∈Z[T] is the full monic trimmed generator, D(0)=±1 and D(x)=0 mod p, as in the observed-atom inverse at a slow prime. These hypotheses refer to the specific full plateau polynomial.

For any integer s≥1 write D(T)=Σ_{a=0}^{s−1} T^a D_a(T^s), including zero components. The following are equivalent:

    T^s−x^s divides the reduction D̄(T) in F_p[T];
    every D_a(x^s) vanishes modulo p;
    D(T) belongs to Z[T^s].                                                (1)

For p∤s, the first condition means exactly that D̄ vanishes at every xζ in the algebraic closure of F_p with ζ^s=1. For p|s the divisibility condition includes multiplicities. At odd p, −x is another root of D̄ precisely when the full D is even. If D itself is irreducible of positive degree and (1) holds, then [Q(α):Q(α^s)]=s for a root α: write D(T)=B(T^s), so B is irreducible by composition and has degree deg D/s. For reducible D the symmetry may permute distinct irreducible factors.

The remainder of D̄ modulo T^s−x^s is precisely Σ_a T^a D_a(x^s). Also D(T)=B(T^s) and D(x)=0 imply B(x^s)=0. It remains to lift the modular condition. For each a let P_a keep exactly the coefficient sites with exponent congruent to a modulo s. This is an integral orthogonal projection. Every f∈M is divisible by D over Z by monic division. Under the first condition its reduction is divisible by T^s−x^s, so (P_a f)(x)=0 for every a. Thus P_a M⊂Λ_t.

Every rational orthogonal quotient of M of rank i has determinant ≤exp(wi), by comparison with its primitive kernel. Every nonzero rank-i sublattice of Γ, the orthogonal projection of Λ_t off V, has determinant strictly greater than exp(wi), by comparison with its saturated preimage and the largest-rank tie rule. A nonzero projection of P_a M in Γ would be the image of an orthogonal quotient of M under a contraction and violate these inequalities. Hence P_a V⊂V, irrespective of the lengths of the individual relations. [Slope comparison at the observed cutoff](../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom).

Polynomials in V of degree at most ℓ+deg D form the one-dimensional subspace spanned by T^ℓD. Each projection of this generator has degree at most ℓ+deg D and belongs to V. Thus all nonzero projections lie on the same line; their disjoint supports allow only one. Since D(0)≠0, its exponents are all multiples of s. This proves (1). The single condition D(x)=0 does not itself supply the other orbit points.
