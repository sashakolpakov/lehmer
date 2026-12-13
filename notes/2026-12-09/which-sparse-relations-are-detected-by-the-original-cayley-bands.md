# Which sparse relations are detected by the original Cayley bands?

Let p be prime, n=⌈log₂ p⌉, and x∈𝔽ₚ× have order >p^δ for a fixed δ>0. Write S(l)=n⁻¹∑_{0≤j<n}cos(2πl xʲ/p) and λ(l)=1−S(l), with l uniform on 𝔽ₚ. Let K(t)=ln∫₀¹exp(t cos(2πu))du and I(v)=sup_t(tv−K(t)), the rate for independent uniform phases.

Fix a positive integer A, a real 0<ε<1 and a ceiling 0<v*≤1/2. There are a finite set of rational levels V⊂(0,v*) and c>0, depending only on A, ε and v*, with the following property for all sufficiently large p in terms of these parameters and δ. If every deletion of at most εn sites from {0,…,n−1} leaves a nonzero integral relation ∑aⱼxʲ=0 mod p with ∑|aⱼ|≤A on the remaining sites, then at some v∈V

    Pr(1−v ≤ λ ≤ 1−v+2/n) > exp[−n(I(v)−c)].                            (1)

The same conclusion with constants depending only on A, ε and v* follows from a single such relation on any interval of at most (1−ε)n consecutive sites. In particular a sequence satisfying limsup n⁻¹ln Pr(1−v≤λ≤1−v+2/n)≤−I(v) at each rational level 0<v<v* admits o(n) deletions that kill every relation of ℓ¹ norm ≤A, for each fixed A. Along such a sequence, every interval supporting even one such relation has length n−o(n). The estimates are at the original prime and width, with no bound on the relation's polynomial degree beyond its support interval.

## The exponential moment supplied by disjoint relations

For t>0 let c_j(t) be the Fourier coefficients of exp(t cos(2πu)), so c_j(t)=c_{−j}(t)>0 and K(t)=ln c₀(t). Their absolute sum is exp(t). If M nonzero integral relations of ℓ¹ norm ≤A have pairwise disjoint site supports, the full additive exponential moment satisfies

    n⁻¹ln 𝔼 exp(t n S) ≥ K(t)+(M/n)ln(1+2β_A(t)),
    β_A(t)= min(1,min_{1≤j≤A} c_j(t)/c₀(t))^A >0.                     (2)

Indeed expand the product in Fourier series before averaging over l. Every integral vector of frequencies vanishing at x contributes the product of its site coefficients. On each chosen support keep the three distinct frequency vectors zero, the given relation and its negative. On all unused sites keep zero. Disjointness makes all the combined vectors distinct and the positive Fourier expansion bounds the moment below by their total. The elementary expansion of exp((t/2)exp(±2πiu)) proves positivity. Each chosen support has at most A sites and contributes a relative factor at least 1+2β_A(t).

In the deletion hypothesis, a maximal disjoint family of such supports has union meeting every such relation. Its union therefore contains more than εn sites and M≥εn/A. In the interval hypothesis, translate the polynomial relation after shifting its first site to zero. Its span w is at most (1−ε)n and it has support B with |B|≤A. All n−w+1 translates by 0,…,n−w are actual relations since x is invertible. Choosing one translate rules out at most |B−B|≤A² shifts in total, so a greedy disjoint family has M≥εn/A². Thus (2) gives a pressure excess γ=(ε/A²)ln(1+2β_A(t)) in both hypotheses.

## A finite set of eigenvalue counts

Choose a rational v₁∈(0,v*). Fix 0<t<min(1,ln 2/4,I(v₁)/4,v₁/4). Then K(t)>0 and K(t)≤t. Choose a rational 0<v₀<v₁ with t v₀<K(t)/2. Fix 0<c<min(γ/10,I(v₀)/10,K(t)/10), with γ as in (2). Take a finite rational mesh V from v₀ to v₁ inclusive with maximum gap Δ satisfying tΔ<c.

For each v∈V, every nonzero l with S(l)>v hits [v−2/n,v] within p^{o(1)} steps l↦lx, uniformly over the given orders. For fixed 0<η<δ, Bourgain bounds the absolute average of S(lxʲ) over 0≤j<⌈p^η⌉ by O_η(p^{−c_η}), by applying his geometric sum bound at each of the n nonzero frequencies lxⁱ. A single step changes S by at most 2/n. Counting the first crossing, each hit comes from at most ⌈p^η⌉+1 starts. Letting η tend to zero gives the claimed subexponential multiplicity simultaneously on the fixed mesh. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5) · [First crossings in the original Cayley spectrum](the-doubling-rate-in-original-cayley-bands-at-moving-roots-of-two.md#passing-from-a-cumulative-count-to-a-single-band)

Suppose (1) fails for every mesh point. The preceding count, including the starts at exact equality, gives Pr(l≠0,S(l)≥v)≤exp[n(−I(v)+c+o(1))] for every v∈V. In the exponential moment over nonzero l, the contribution from S≤v₀ is at most exp(ntv₀). On each successive mesh interval starting at v, the logarithm of the contribution divided by n is at most t(v+Δ)−I(v)+c+o(1)≤K(t)+2c+o(1). The remaining contribution from S≥v₁ has exponent at most t−I(v₁)+c+o(1)<0. The zero frequency has exponent t−(ln p)/n<0 for large p. The number of mesh intervals is fixed, so the full moment has exponent at most K(t)+2c+o(1), contradicting (2).

The finite set can depend on the bound A and its largest level can be arbitrarily small. This detects bounded-weight returns from a finite portion of the original spectrum. The conclusion about o(n) deletions holds with A fixed before n grows.
