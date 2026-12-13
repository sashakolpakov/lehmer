# Both opposite resultants must occur in the actual parity quotient

Let P be the monic minimal polynomial of a unit β such that β² has the same degree. Write P(T)=P₀(T²)+TP₁(T²), and let Q=Z[Y]/(P₀,P₁), with y its distinguished generator. At a coprime split let U be monic integral, with unit constant and gcd(P,U(T²))=1. Put K=Q/U(y)Q. Every cardinality below is for a finite additive group; the zero ring has size one.

For each monic irreducible factor f of U with multiplicity c_f, write K_f=Q/f(y)Q. If f(T²) factors over Q, it has the form A(T)A⁻(T) with distinct monic integral irreducibles and A⁻(T)=(−1)^{deg A}A(−T). Indeed adjoining a square root of a root of f gives a quadratic or trivial extension; in the latter case the two signs give two Galois orbits of size deg f. Then

    |K_f| divides gcd(|Res(P,A)|,|Res(P,A⁻)|).                         (1)

To prove (1), the ring S=K_f[T]/(T²−y) has additive size |K_f|² and carries the involution σ(T)=−T, even in mixed or even characteristic. It is a quotient of Z[β] since P vanishes there and y=T² generates the coefficient ring. Put a=A(T) in S. Since f(y)=0, aσ(a)=0. On every primary additive component σ(a)S lies in the kernel of multiplication by a and has the same size as aS. Hence |aS|²≤|S| prime by prime. Thus |K_f| divides |S/aS|, and this last order divides |Z[β]/A(β)Z[β]|=|Res(P,A)|. Interchanging the two signs proves (1).

For an irreducible lift f(T²) one retains |K_f|² dividing |Res(P,f(T²))|. In all cases the order of K divides ∏_f |K_f|^{c_f}. In fact for two factors V,W the map from Q/(W) onto VQ/(VW) sends b to Vb. The exact quotient by VQ/(VW) is Q/(V). Iterating proves the divisibility, with no pairwise-coprimality assumptions on the modular ideals. Consequently, on split factors the old product of opposite norms can be replaced prime by prime by the minimum of their valuations, independently at each factor and with its multiplicity. No separability of a reduction or odd characteristic is required.

There is also a direct simultaneous-ideal test valid without factoring U. Set B=Z[Y]/U and S₀=B[T]/(T²−Y)=Z[T]/U(T²). Let I=(P₀(Y),P₁(Y))S₀, J=(P(T),P(−T))S₀. The class of T is a unit. Hence 2I⊂J⊂I by adding or subtracting the two conjugate values. Since S₀ is free of rank two over B,

    |K|²=[S₀:I],       |K|² divides [S₀:J],       [S₀:J]/|K|² divides 2^{2 deg U}.     (2)

Here I is full-rank of integral rank 2 deg U, as follows from coprimality with P. The indices in (2) are identical prime by prime outside 2. They can be computed by integer Smith form at the actual U, and detect which opposite evaluations agree within the same local components, not only common rational prime divisors. More directly [B:(P₀,P₁)] equals |K| at every prime.

In the squarefree example P=Φ_N, N odd and squarefree, f=Φ_{N/p} for p|N with N/p>1; the two lifts are Φ_{N/p} and Φ_{2N/p}. The latter has absolute resultant one with Φ_N since neither order is a prime-power multiple of the other. Thus (1) removes the entire extensive one-sided resultant prime by prime. [Cyclotomic resultant formula](https://doi.org/10.5486/pmd.1997.1721). For nontorsion P the two norms can share prime divisors, and this calculation alone gives no uniform upper bound on their common part.
