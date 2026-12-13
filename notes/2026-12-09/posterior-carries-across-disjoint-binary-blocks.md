# Posterior carries across disjoint binary blocks

Let α be a nontorsion algebraic unit with minimal polynomial P of degree d, logarithmic Mahler measure h and order O=Z[α]. Each complex embedding σ is counted individually. Let u be the number with |σα|=1 and put A₂=½Σ_{|σα|≠1} ln⁺(1/|1−|σα|²|).

Place k independent fair binary power blocks in chronological order, with at least g unused sites between neighbors. Every block except the first has length at most b. Let Y_i be the individual native endpoints with their starting power removed, S the physical sum, and Δ=H((Y_i)_i | S) the loss of Shannon entropy in nats. With absolute positive c,C, put z=exp[(gh−A₂−(u/2)ln b)/d]. Then

    Δ ≤ (k−1)[Cd+d ln⁺(1/z)],
    Δ ≤ C(k−1)d exp(−c z²)                       when z≥1.                  (1)

For a fixed source and fixed k, gh−(u/2)ln b→+∞ suffices for vanishing conditional entropy, however slowly the excess diverges. The error in (1) has no word-length factor. The [spacing theorem](how-much-spacing-separates-actual-consecutive-binary-blocks.md) also supplies a zero-error bound on the full support.

## One posterior difference

When adjoining a block, divide the earlier physical sum by the starting power of the new block. Write U,Y for this independent pair of earlier and current endpoints and take two independent copies of the pair conditional on U+Y. Their difference C₀=Y−Y′=U′−U belongs to O because α is a unit. Conditional independence gives H(Y | U+Y)=H(C₀ | U+Y,Y′)≤H(C₀). Each draw has its original unconditional marginal law.

Let s_σ² be the smaller of the sums of squared moduli of the site weights for U and Y at σ in these normalized coordinates. The real and imaginary parts of each centered endpoint are sums of independent centered fair bits. Hoeffding's inequality and the triangle inequality for the two posterior draws, using whichever marginal has the smaller scale, give E exp(c₁|σC₀|²/s_σ²)≤C₁ with absolute constants. Convexity of the exponential therefore gives

    Pr(Σσ |σC₀|²/s_σ² ≥ d t²) ≤ C₁ exp(−c₁ t²).                           (2)

Put v=(∏σ s_σ)^(−1/d). In the embedding norm of (2), distinct points of O are separated by at least √d v, by the nonzero integral norm and the arithmetic–geometric mean inequality. Balls of radius t√d consequently contain at most (1+2t/v)^d lattice points. For v≥1 split the nonzero lattice into shells of normalized radii [2^jv,2^{j+1}v), j≥0. The jth shell has probability p_j≤C₁exp(−c₁4^jv²) and at most (1+2^{j+2})^d points. Its contribution to H(C₀) is at most −p_j ln p_j+p_j d ln(1+2^{j+2}). Since −p ln p≤C√p, and the entropy contribution from zero is at most Pr(C₀≠0), summing gives H(C₀)≤Cd exp(−c v²). For v<1 use a central ball of normalized radius one and shells [2^j,2^{j+1}). Each log count is at most d ln(1/v)+C(j+1)d; the common d ln(1/v) is averaged with weights summing to one. This gives H(C₀)≤Cd+d ln(1/v).

At each r=|σα|>1 the negative powers preceding the guard give s_σ²≤r^(−2g)/(r²−1). At r<1 the new block gives s_σ²≤1/(1−r²), and at r=1 it gives s_σ²≤b. Thus v≥z. If S_j denotes the physical sum of the first j blocks, the exact chronological entropy loss is Σ_{j=2}^k H(Y_j | S_j): S_{j−1} is determined by S_j,Y_j, and the earlier endpoints are independent of Y_j. This proves (1). A maximum-posterior decoder's error is at most Δ since −ln(max p)≥1−max p.

## A discriminant bound for adjacent blocks

For equal adjacent blocks of length b set

    s_σ(b)² = min(Σ_{i=1}^b |σα|^(−2i), Σ_{i=0}^{b−1} |σα|^(2i)),
    C_b = ½[d ln d−ln |disc P|] + ½ Σσ ln(1+s_σ(b)²/d) + dh + Cd.

For a single n-site word put H_n=H(Y_n) and h_Sh=lim H_n/n, which exists by subadditivity. With an absolute C one has

    H_b−b h_Sh ≤ C_b,          k H_b−H_{kb} ≤ k C_b for every k≥1.         (3)

At one equal-block cut choose the Laurent power basis α^j for −⌊d/2⌋≤j<d−⌊d/2⌋. Add to C₀ an independent uniform point V in its centered fundamental parallelepiped. The interiors of its lattice translates are disjoint. The differential entropy of C₀+V in the usual real and complex embedding coordinates is H(C₀)+ln(2^{−r₂}√|disc P|), where r₂ counts conjugate pairs. Each embedded second moment about the mean is at most a constant times s_σ(b)²+d exp(d |ln|σα||). Indeed C₀'s variance is at most s_σ(b)²/2 by the conditional variance identity for the two draws; the jitter has variance (1/12)Σ_j|σα|^{2j}. Gaussian maximum entropy and Hadamard's inequality give H(C₀)≤C_b because Σσ |ln|σα||=2h, paying absolute constants per real coordinate. Each squared radius grows by at most a factor of two in b→2b: for r≥1 use the negative powers and for r≤1 the nonnegative powers. Thus C_{2^j b}≤C_b+(jd/2)ln2. Sum 2H_{2^j b}−H_{2^{j+1}b}≤C_{2^j b} with weights 2^{−j−1}. The first bound in (3) follows, absorbing d ln2/2 into C. For the second use H_{kb}≥kb h_Sh. At a fixed source, (3) gives H_b−b h_Sh≤(u/2)ln b+O_P(1).

For a reduction x of α, the modular sum is a function of S. The conditional entropy of the modular endpoint tuple given the modular sum is at most Δ+H(S | S mod x). If x marks a factor P of the all-mask prime plateau D, the second term is at most the one comparison error for the full D-total in [the spacing theorem, (4)](how-much-spacing-separates-actual-consecutive-binary-blocks.md). This applies at N=⌈log₂p⌉, ord_p(x)>√p and the stated small-collision threshold there. Faithfulness of the whole native binary partition gives zero comparison error. Both d and the off-circle radial gaps can vary with the source.
