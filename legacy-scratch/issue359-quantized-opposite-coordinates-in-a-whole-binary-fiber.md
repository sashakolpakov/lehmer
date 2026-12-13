# Quantized opposite coordinates of a whole binary fiber

Let α be an algebraic unit, W_m(α)=Σ_{j<m} ξ_j α^j its fair binary endpoint, and W_m(−α) the opposite reading of the same word. The pair recovers its even and odd totals in characteristic zero. If the minimal polynomial P of α is coprime to P(−T), the pair has the same fibers as reduction modulo P(T)P(−T). Shannon entropies below are in nats.

**A conditional decoder for consecutive blocks.** Assume that α has a positive expanding real conjugate β>1, and put Y=W_w(α), Z=W_w(−β). For integers B≥1 and t≥w≥1, use B length-w blocks beginning at 0,t,…,(B−1)t in the first N≥(B−1)t+w sites. Write

    δ=(Σ_{j<w}β^j)/(β^t−1),   Q_u(z)=floor[(z+u)/(Kδ)],   K≥2,

where u is uniform on [0,Kδ]. Then

    H_Sh(W_N(−α) | W_N(α))
       ≥ B [ E_u H_Sh(Q_u(Z) | Y) − (ln2)/K ].                       (1)

Condition on all exterior bits and on the B individual Y labels. The ordinary total is then fixed and the opposite reading determines S=Σ_{i<B}(−β)^{it} Z_i, with the independent block pairs (Y_i,Z_i) having their original joint law. Hence the left side is at least H(S|Y_0,…,Y_{B−1}). To bound the remaining ambiguity of all Z_i given S and all Y_i, use the reverse chain rule, revealing the exact Z_i from latest to earliest. Once the later letters are known, the current letter Z_i lies in an interval of length at most δ: the earlier letters have total diameter at most (Σ_{j<w}β^j)Σ_{a≥1}β^{-at} after rescaling. This enclosure is independent of u. The probability in u that it crosses a bin boundary is at most 1/K, and otherwise its bin is determined. The expected conditional entropy of the bin is thus at most (ln2)/K. Given that bin, any further unresolved entropy is at most the ordinary H(Z_i|Y_i,Q_u(Z_i)). Summing and subtracting from Σ_i H(Z_i|Y_i) gives (1). The argument uses all conditional letters with their ordinary weights. In particular, δ=1/(β−1) for t=w.

One direct finite lower for the bin entropy uses only true binary digits. Put l=ceil[ln2/(2lnβ)], so β^{2l}≥2, and let m be the number of sites of the forms 2lj and 1+2lj in [0,w), j≥0. Once all other bits are fixed, their even and odd contributions U and V range over 2^m ordered pairs with common mass 2^{−m}. In either component the consecutive distinct sums have gaps at least one, by domination of the lower powers in base β^{2l}≥2. Fixing Y fixes U+V after subtracting the known contribution in the β-embedding. Fixing Q_u(Z) also locates U−V in an interval of length Kδ. Therefore U is known to an interval of length Kδ/2, and V is determined by U. A joint fiber has at most 1+floor(Kδ/2) pairs. Removing the exterior conditioning gives

    H_Sh(Q_u(Z)|Y) ≥ m ln2 − ln(1+floor(Kδ/2)) − H_Sh(Y).             (2)

**What fixed precision preserves.** For a fixed α use all its expanding embeddings, counting a complex conjugate pair once and recording real and imaginary parts. There are s expanding real dimensions and v neutral real dimensions. For any signed or unsigned binary word of length w, record the expanding image of the endpoint on a translated rectangular grid of mesh Δ>0. The number of possible distinct exact endpoints in any one grid cell is at most

    [1+CΔ (A w^v)^{1/s}]^s,    A=∏_{|σ(α)|<1}(1−|σ(α)|)^{-1},         (3)

where the product counts all contracting conjugates with multiplicity and C is absolute. This bound applies when the signs are fixed in advance, including alternating signs, and s≥1. For a nonzero difference of two such words, each contracting component is bounded by (1−|σ(α)|)^{-1} and each neutral component by w. The norm is a nonzero integer. At least one expanding modulus is thus ≥(A w^v)^{−1/s}, and at least one real coordinate has modulus ≥(A w^v)^{−1/s}/sqrt(2). Packing cubes in the cell proves (3).

For a Salem number β, s=1, A=(1−β^{-1})^{-1}, v=deg β−2. A single fixed-resolution opposite real observation therefore retains the entire rate of parity uncertainty, including conditional on the original total, since its discarded Shannon information is at most ln[1+CΔ A w^v]=o_β(w). The conditional rate is s_Sh(β²)−s_Sh(β), where s_Sh is the ordinary asymptotic binary Shannon rate, and is H(1+O(exp(−c/H))) for H=ln β small. This uses the reflected native peak bound and the support upper, with squaring preserving the Salem field degree. Quantization uses a second reading of the word.
