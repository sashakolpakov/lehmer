# Recovering two binary endpoints from their sum at a geometric shift

Let X be a sum of independent fair bits with arbitrary coefficients in an abelian group. Write μ for its law, F=−ln μ(X) for its information content, and H=EF for its Shannon entropy in nats. Uniformly in the coefficients, group and number of bits,

    ln E exp(λ(F−H)) ≤ H λ²/(1−λ)                     (−1≤λ<1).          (1)

In particular Var F≤2H. For real weighted sums the comparison H≤2 times the collision entropy already follows from Li's stronger comparison with min-entropy. The application here uses (1) near zero. [Li, Theorem 1.4](https://arxiv.org/html/2609.01529v2#S1.SS2)

## Concentration on a binary fiber

For bit i let Y be the sum with that bit omitted, and let F_i be the negative log of the probability mass of Y at its observed value. This depends only on the other bits. Given X=x write p_{ib}=Pr(B_i=b | X=x) and D_i=Σ_b p_{ib} ln(2p_{ib}). At a realized word F−F_i=ln(2p_{i,B_i}). The whole word conditional on x is uniform on a fiber of size 2ⁿ μ(x). Subadditivity of its entropy gives the pointwise inequality Σ_i D_i≤−ln μ(x).

For p₀+p₁=1, D=Σ p_b ln(2p_b) and −1≤λ<1 we have

    Σ_b p_b [(2p_b)^(−λ)+λ ln(2p_b)−1] ≤ λ² D.                        (2)

Omit zero probabilities. To verify this put v=|p₀−p₁| and s=1−λ, so 0<s≤2. The first term before subtraction is ((1+v)^s+(1−v)^s)/2. For 0≤v<1 the coefficient of v^(2j) in D is 1/[2j(2j−1)], j≥1. The corresponding coefficient in the preceding mean is

    binom(s,2j)=s(s−1)/[2j(2j−1)] × ∏_{l=1}^{2j−2}(1+(1−s)/l).

For 1≤s≤2 all factors lie in [0,1]. For 0<s≤1 they are at least one and the prefactor is nonpositive. In both ranges the mean is at most 1+s(s−1)D. This proves (2). Continuity gives v=1.

Tensorize Ent G=E(G ln G)−EG ln EG on the independent bits, with G=exp(λF). For each conditional one-coordinate entropy use a=exp(λF_i), constant upon varying that bit. The inequality Ent G≤E[G ln(G/a)−G+a] for a positive constant gives

    Ent exp(λF) ≤ E [exp(λF) Σ_i {exp(−λ(F−F_i))+λ(F−F_i)−1}].

Condition on X in this expectation and apply (2) and the pointwise fiber bound. For A(λ)=ln E exp(λF), we obtain λA′−A≤λ² A′. Integrate (A/λ)′≤A′ from 0 to λ for λ>0, or from λ to 0 for λ<0, with A(λ)/λ→H at zero. In both cases A(λ)≤λH/(1−λ). This proves (1), which implies

    Pr(|F−H|>a) ≤ 2 exp(−c min(a²/H,a)) for a>0

by choosing |λ| comparable to min(a/H,1), with |λ|≤1/2. A constant endpoint has F=H=0.

## Decoding the two endpoints

Let X,Y be independent fair binary sums in the complex field, x a nonzero scalar of infinite multiplicative order, and g any integer. The coefficients within X and Y may be arbitrary. Let t=(H(X)+H(Y))/2 and fix δ>0. For a uniform shift s=x^(g+j), 0≤j<R, independent of X,Y, observe s and Z=X+sY. The statement also holds over the prime field of size p provided R≤ord_p(x). Write L=1 in characteristic zero and L=1+R/ln p over that field. If

    ln(R/L) ≥ (1+δ)t,

then for t sufficiently large depending only on δ there is a decoder of (X,Y) with

    Pr(error) + H(X,Y | s,Z) ≤ exp(−c_δ t).                              (3)

Here c_δ>0 is independent of the input laws and word lengths. The recovered objects are the endpoints of the two blocks.

It suffices to take δ≤1. Put a=δt/20. Take the two sets A,B on which each input's information content differs from its own entropy by at most a. The probability η that the input lies outside A×B is at most 4 exp(−c_δ t) by (1), since each entropy is at most 2t. Write V=|A||B|≤exp(2t+2a). Each pair in A×B has mass at most exp(−2t+2a).

Apply (1) of [the rank-one orbit bound](rank-one-orbit-masses-and-geometric-block-aliases.md) to the uniform laws on A,B, nonempty for large t. Multiplication by V²/R bounds the mean number of ordered pairs of distinct inputs in A×B with identical projected sum by

    (L/R) V^(3/2) exp(C(1+ln V)^(4/5)(ln(2+ln V))^(1/5)).

For a given direction return the unique pair in A×B with the observed sum when one exists, with an arbitrary output otherwise. A typical pair can fail to decode only if another typical pair gives the same sum. Multiply the count above by the maximum pair mass. The resulting probability, averaged over s, is at most exp(t+5a−ln(R/L)+o(t)), where the o(t) is uniform. The exponent is at most −δt/2 for all sufficiently large t. Adding η proves the error assertion.

For conditional entropy reveal the typical-pair indicator, at cost at most h_bin(η). On its typical event there are at most V possibilities, so Fano's inequality makes this contribution exponentially small. On its complement the weighted entropy before observing the sum is at most E[(−ln μ(X)−ln ν(Y)) 1_bad], where ν is the law of Y. Cauchy–Schwarz and Var(F_X+F_Y)≤4t bound this by √η √(4t²+4t). Shrinking c_δ absorbs polynomial factors and proves (3). Markov's inequality gives exponentially small decoding error and entropy loss for all but an exponentially small fraction of the shifts.

For consecutive power sums of lengths n,m take g=n. These masks are disjoint and fit in the word of length n+m+R−1. Under the threshold in (3) its Shannon entropy is at least H_n+H_m−exp(−c_δ t). At the prime R/L<ln p. At the original width N=⌈log₂ p⌉ the estimate can therefore give near-addition for subblocks with t on the scale of ln ln p or smaller. It does not give a uniform positive lower bound for H_N/N.
