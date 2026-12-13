# Relative collision probabilities of posterior carries

Use the notation of the posterior carry theorem. For an endpoint X put E(X)=−ln Pr(X=X′), with X′ an independent copy. The loss at a join of independent normalized earlier and later endpoints U,Y is E(U)+E(Y)−E(U+Y)≥0. Let s_σ² be the smaller of their two sums of squared site moduli as in the Shannon proof, and v=(∏σ s_σ)^(−1/d). There are absolute constants with

    E(U)+E(Y)−E(U+Y) ≤ C exp(−c v²)          when v²≥C₀d.                (4)

On the k actual blocks the losses add exactly, giving a bound (k−1)C exp(−c z²) with the z from (1) whenever z²≥C₀d. At a fixed source and fixed k, gh−(u/2)ln b→+∞ suffices for collision entropy to approach the sum of the separate entropies. At an original high-order prime a marked native factor transfers this lower bound on the full collision entropy at the cost of the one full-mask error in the spacing theorem, (4)–(5).

For any one binary list, write the coefficient map A, endpoint law μ, difference law ν, and normalized squared endpoint law π=μ²/ν(0). Two independent fair words B,B′ conditioned on AB=AB′ have common endpoint of law π. Condition further on their coordinatewise difference D. On the sites with D_i=0 the two bits agree and are independently fair; elsewhere their midpoint is 1/2. Since AD=0, the common centered endpoint is A((B+B′)/2−1/2). Its conditional law is the sum, over sites with D_i=0, of independent fair signs times their site coefficients divided by two. Hence for any real linear functional ℓ the centered π has moment generating function bounded by exp[λ²Σ_i ℓ(A_i)²/8], uniformly also after mixing over D.

The normalized difference atom ν(c)/ν(0) is the Hellinger affinity between π and its translate by c. Applying Cauchy–Schwarz with opposite linear exponential tilts to that affinity bounds it by exp[−ℓ(c)²/(2 Σ_i ℓ(A_i)²)]. A nonzero numerator with zero denominator means affinity zero. For each complex embedding use its real projection in the direction of σc; the denominator is at most the sum of squared site moduli. The relative collision factor at the join is exactly

    exp[E(U)+E(Y)−E(U+Y)] = Σ_{c∈O} [ν_U(c)/ν_U(0)] [ν_Y(c)/ν_Y(0)].

Each summand is at most exp(−½ maxσ |σc|²/s_σ²), since either of the two affinities is at most one. In the scaled maximum norm, distinct points of O are separated by v by their nonzero integral norm. In the shells [2^j v,2^{j+1}v), the nonzero contribution is bounded by Σ_{j≥0}(1+2^{j+2})^d exp(−4^j v²/2). This proves (4) for v²≥C₀d. For arbitrary v, shell counting with a first ball at radius max(v,√d) gives the general upper bound Cd+d ln⁺(√d/v) on the logarithm of the factor.

In particular at each fixed α, where e₂=lim_n E(Y_n)/n by subadditivity, the adjacent equal-length dyadic telescope also gives

    0 ≤ E(Y_b)−b e₂ ≤ (u/2) ln b+O_P(1).

Indeed at a zero-gap width n the off-circle radii are bounded by source constants, and the u neutral radii are √n. Apply the general join bound at n=2^jb with weights 2^{−j−1}. The conditional common-endpoint identity is the one-stack case of the original hypergeometric bridge; here it controls the *relative* collision factor at any adjacent split without an inverse peak-probability loss.

## The discriminant estimate also controls the collision rate

With C_b from (3) and an absolute C in its definition, one has

    E(Y_b)−b e₂ ≤ C_b,          k E(Y_b)−E(Y_{kb}) ≤ k C_b.              (5)

For b≥d take the two adjacent b-blocks in normalized real embedding coordinates and let G_U,G_Y be the sums of the outer products of their site vectors. Both are positive definite. Optimizing the linear functional bound above over all functionals gives the relative collision factor at most Σ_{c∈Λ} exp(−cᵀK⁻¹c/2), where Λ is the embedding of O and K=(G_U⁻¹+G_Y⁻¹)⁻¹. Let J be the sum of outer products of the centered Laurent basis from (3), so det J=covol(Λ)². Use Q=(K+J)⁻¹≤K⁻¹. For V uniform on the centered fundamental parallelepiped of this basis, Jensen gives

    E exp[−(c+V)ᵀQ(c+V)/2] ≥ exp[−cᵀQc/2−tr(QJ)/24].

The cells c+supp V tile real embedding space up to null sets, and tr(QJ)≤d. Integrating the Gaussian over their union shows that the log of the relative factor is bounded by

    (d/2)ln(2π)+d/24 + ½ ln[det(K+J)/det J].

Since K≤G_U and K≤G_Y, each real-coordinate diagonal of K is at most s_σ(b)². For each real coordinate coming from a complex pair this uses the same squared complex modulus upper bound. The corresponding diagonal of J is at most d exp(d|ln|σα||). Hadamard's inequality and covol(Λ)=2^(−r₂)√|disc P| yield C_b as in (3). The dyadic telescope therefore proves (5) when b≥d. For b<d the trivial E(Y_b)≤d ln2 suffices: Hadamard on the ordinary Vandermonde matrix gives |disc P|≤d^d exp[2(d−1)h], hence C_b≥Cd after choosing the absolute constant. The second assertion again uses E(Y_{kb})≥kb e₂. All covariance and volume calculations here use the original binary sites.
