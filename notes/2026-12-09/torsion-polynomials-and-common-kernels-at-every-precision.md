# What the actual powers exclude at every common precision

Let q=2r with r dyadic. Use any m≥1 of the squarefree, pairwise coprime degree-d power polynomials F_i from “Merging congruent power relations on one original binary word”. All are congruent modulo q to F_0, the polynomial selected at the last occurrence of effective stride r. Write H_* for the largest log Mahler measure of the m polynomials. Set I=(q,F_0) in Z[T], C=Z[T]/I, and R_j=Z[T]/I^j. Their additive sizes are q^d and q^{d j(j+1)/2}. All statements concern the same joint precision J_j as in the multilevel proof.

## Sparse tests on an entire ideal layer

Take nonzero integer polynomials W_1,…,W_l with degrees at most s, coefficient one-norms at most B, and g=deg gcd_Q[T](W_1,…,W_l). Put D_j=j(j+1)/2. The common annihilator K_j in R_j and common quotient Q_j=R_j/Σ_a W_a R_j satisfy

    max(ln|K_j|,ln|Q_j|) ≤ D_j [d ln B+(g/m)ln q+s H_*].                (1)

The corresponding dual common annihilator has cardinal |Q_j|. For the bound at j=1, choose one F_i whose irreducible factors common to all W_a have total degree c≤g/m, by squarefreeness and pairwise coprimality. The ring C admits a filtration with successive modules (Z/q)[T]/P over the irreducible integer factors P of that F_i: for monic U,V the kernel of reduction modulo U from (Z/q)[T]/(UV) is the copy of (Z/q)[T]/V under multiplication by U. This holds over the nonfield Z/q by monic division. For each unshared P choose a test W_a not divisible by P. Multiplication by W_a on its integral power order has determinant Res(P,W_a)≠0. Its kernel and cokernel cardinals modulo q both divide the absolute resultant by Smith normal form. The resultant is at most B^{deg P} exp(s ln M(P)) by the product over roots, with M denoting Mahler measure. The shared factors cost at most q^c. In an extension of finite modules, the simultaneous-kernel cardinal is at most the product of the two corresponding kernel cardinals, by projection and restriction. The same holds for the common quotient: its map onto the upper quotient has a kernel covered by the lower quotient. Multiplication over the factors proves (1) for C.

The I-adic filtration of R_j has successive modules I^u/I^{u+1} free over C on q^{u−a}F_0^a, 0≤a≤u. Spanning follows from the generators of the ideal power. Independence follows by monic F_0-adic expansion: each coefficient polynomial of degree <d must vanish modulo q if the combination belongs to I^{u+1}. Each test therefore acts on u+1 copies of C at this layer. The same kernel and quotient inequalities prove (1).

## The exact torsion polynomial at 2

At the last occurrence of effective stride r, put β=α^{2^b}, e=[Q(α):Q(β)] and P=P_β, so F_0(T)=P(T^e), d=e deg P. The next squaring preserves the degree of P. Let Adams₂ send a monic polynomial with roots z_i, including their multiplicities, to the polynomial with roots z_i². The power congruence gives Adams₂(P)=P_{β²}≡P modulo q. Adams₂ is integral on coefficients by the fundamental theorem of symmetric polynomials. Hence Adams_{2^n}(P)≡P modulo q for every n, irrespective of subsequent field-degree drops.

In a finite 2-adic splitting field, [u] denotes the Teichmüller lift of a nonzero residue u, the unique odd-order root of unity with that reduction. Every root z of P is a unit. Through n tending to infinity in multiples of the residue-field degree of the splitting field, z^{2^n} tends to [z̄]. Its Teichmüller part is fixed along this subsequence and the principal unit part tends to one, since the principal unit group modulo any positive power of the maximal ideal is a finite 2-group. Passing to the limit coefficientwise yields

    F_0(T) ≡ ∏_{u distinct}(T^e−[u])^{m_u}          modulo q,           (2)

where m_u is the multiplicity of the residual root u of P. The product is fixed by the local Galois group and belongs to Z₂[T]. The substitution allows the 2-power torsion twists in the roots of T^e−[u]. Consequently after extension to Z₂ the whole ideal I^j equals the jth power generated from q and this torsion polynomial. Since R_j is killed by q^j, this leaves the original integral coefficient readout exactly unchanged.

For every irreducible residual factor f of P modulo 2 write d_f, o_f and m_f for its degree, odd root order and multiplicity. For any odd M≥1 and integer h≥1, put c=e Σ_{f:o_f divides M} d_f min(m_f,h). Then

    q^c divides Res(F_0,(T^{eM}−1)^h), and
    c ln q ≤ ln|Res(F_0,(T^{eM}−1)^h)| ≤ h d ln2 + h eM ln M(F_0).      (3)

Indeed the torsion polynomial in (2) and the test share a monic 2-adic divisor of degree c: use T^e−[u] to the indicated minimum multiplicity at each eligible root. Distinct u give disjoint underlying roots in characteristic zero and the product over each residue orbit descends to Z₂. After reduction modulo q the quotient by this monic divisor has cardinal q^c. It is a quotient of the cokernel of multiplication by the test on C, whose cardinal divides the absolute integral resultant. No characteristic-zero root of F_0 is torsion. The upper bound follows from |z^{eM}−1|≤2 max(1,|z|)^{eM} at every root.

These estimates exclude large common quotients annihilated by prescribed sparse tests. Dual characters with small real phases on a geometric word need not annihilate such a test. The estimates do not yet give a lower bound on the dense binomial word entropy H(J_j) above the jd independent input coefficients.
