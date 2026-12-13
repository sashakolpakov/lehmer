# A volume-radius descent for binary supports on adjacent power lanes

For a nonzero algebraic integer α of degree d let Sₙ(α) be the binary subset sums of its first n nonnegative powers (S₀={0}), and geometrically interpolate Zα(n)=|Sₙ(α)|^(1/d) to nonnegative real widths. Let m≥1 be any stride, β=αᵐ, d′=deg β, e=d/d′ and q=⌊m/e⌋. The binomial of degree m over ℚ(β) gives e≤m. For every real x≥md′,

    Zα(x) ≥ Zβ(x/m) + (q−1) Zβ(x/m−d′).                               (1)

In particular deleting d′ initial bits costs a factor at most 2^(d′) on support, whence

    ln Zα(x) ≥ ln Zβ(x/m) + ln((q+1)/2).                                (2)

These comparisons allow every degree drop, including e not dividing m. Formula (2) composes along any chain of integer strides whenever each input width is sufficiently large for its step. In (1) the gain in logarithmic radius is ln(1+(q−1)exp(−D)), where D=ln Zβ(x/m)−ln Zβ(x/m−d′) is the actual growth over the preceding powered basis.

## Using only the original sites

For an independent binary cube C of rank d and arbitrary finite nonempty U,V in the ambient additive group, the discrete cube inequality gives |U+V+C|^(1/d)≥|U|^(1/d)+|V|^(1/d). For a single coset of the cube lattice this is continuous Brunn–Minkowski after thickening both sets by a half-open unit box. For general U,V let u,v be their largest coset sizes. Adding a single largest V-coset to each U-coset gives distinct output cosets, containing in total at least (1+(v/u)^(1/d))^d |U| points after adding C. Reverse the roles to obtain the other bound. One of the two implies the claim, according as v/u is above or below |V|/|U|. [Cube inequality, (4)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md)

For integer x=N, lane i modulo m has kᵢ=⌊N/m⌋ or ⌈N/m⌉ digits, contributing αⁱSₖᵢ(β). From any cyclic start keep qe consecutive lanes and split them into q groups of e consecutive lanes. In each group the e scalars form a basis over ℚ(β) since 1,…,αᵉ⁻¹ do. Wrapping a lane changes its scalar by a power of β. Thus the group sum Bⱼ has size ∏ᵢ|Sₖᵢ(β)| over that group. Split off the first d′ bits from every such lane: their ed′ directions are rationally independent, and Bⱼ=Tⱼ+Cⱼ with Cⱼ a rank-d cube and |Tⱼ|=∏ᵢ|Sₖᵢ₋d′(β)|.

Use one group as the initial set and apply the cube inequality to the remaining groups. Maximizing the choice of the initial group gives

    Zα(N) ≥ Σⱼ |Tⱼ|^(1/d) + maxⱼ (|Bⱼ|^(1/d)−|Tⱼ|^(1/d))
           ≥ (1/q)Σⱼ |Bⱼ|^(1/d) + (1−1/q)Σⱼ |Tⱼ|^(1/d).

Arithmetic–geometric mean bounds the last expression below by exp(b)+(q−1)exp(t), where b and t are the averages over the groups of ln|Bⱼ|/d and ln|Tⱼ|/d. As the start varies, each lane occurs exactly qe times. The mean b is therefore ln Zβ(N/m), and the mean t is ln Zβ(N/m−d′). Average the two exponentials and apply convexity to prove (1). On each interval between consecutive integer N, the log of the right-hand side is the log of a sum of exponentials of affine functions, hence convex. The left log is affine, so the endpoint inequalities extend to every real x≥md′. For q=1 only one exponential occurs.

## An excess over the expanding coordinate

If α>1 is a Salem or Pisot number, H=ln α and mH≤ln 2, then β=αᵐ has degree d because the largest conjugate modulus of α is unique. For 1<β≤2 the interval [0,1/(β−1)] is the union of its two contracted binary images. Iteration covers it by |Sⱼ(β)| intervals scaled by β⁻ʲ, so |Sⱼ(β)|≥βʲ. Apply this bound to both terms of (1). For every N≥md,

    ln|S_N(α)| ≥ NH + d ln(1+(m−1)exp(−mH)).                           (3)

For m=⌊ln(2)/H⌋ and H small this is an additive d ln(1/H)−O(d) above NH. A witness ln|S_N(α)|<Nδ with N≥md must satisfy N(δ−H)>d ln(1+(m−1)exp(−mH)). At fixed source the excess divided by N tends to zero.

## What the descent can detect

Put y=x/d and r=m/e. In the normalized profile zα(y)=Zα(dy), the right-hand arguments in (1) become y/r and y/r−1. These inequalities are compatible at every stride with f(y)=2ʸ on [0,1] and f(y)=1+y on [1,∞). Indeed f(t)≤1+t throughout. For y≥r the right-hand side is at most 1+(q/r)y≤1+y=f(y), with equality when r is integral and y/r−1≥1. This profile also respects the exact independent first d bits. Hence all the comparisons (1), without additional arithmetic input, allow log support of order d ln(1+N/d).

There are actual roots attaining this affine regime simultaneously. Let d be a power of two and α a primitive (2d)-th root of unity. Its minimal polynomial is Tᵈ+1; at width jd, each of the d independent lanes has alternating sign and j+1 distinct integer values. Hence |S_{jd}(α)|=(j+1)^d. Every odd power of α has the same degree and the same formula. Given a finite list of odd strides choose N divisible by d times their product and sufficiently large. Then (1) holds with equality at every one of those strides and along any chain using each listed occurrence at most once. The torsion orders can grow arbitrarily. A uniform exponential rate for nontorsion units needs a gain beyond this geometric comparison.
