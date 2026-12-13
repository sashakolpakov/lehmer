# The fair-word cost of all cyclotomic multiplicities

Let P be any nonconstant monic integer polynomial with constant coefficient ±1. At n sites observe a word of independent fair binary bits in Z[T]/P; write E_n for minus the logarithm of the collision probability of two independent words. For each positive integer b let k_b be the multiplicity of Φ_b in P, and put K=Σ_b φ(b)k_b². There is an absolute c>0 such that, for all n≥1 with K>0,

    E_n ≥ c K ln(1+n/K).                                               (1)

No common period or bound on the number, degrees or orders of the roots of unity is required. In particular the proposed lower bound using Σ_z mult(z)² holds for every product of arbitrary powers of cyclotomic polynomials. For a general P the theorem charges its torsion roots.

## Disjoint arcs with multiplicity weights

Use normalized circle coordinates R/Z, with ζ=exp(2πiθ). Around each primitive b-root with k_b>0 take an arc of radius δ_b=k_b²/(16K). The union has measure at least an absolute constant. To see this, consider any finite set of denominators with assigned arc radii δ(q)≤1/16 satisfying Σ_q φ(q)δ(q)=1/16, and all primitive fractions in each denominator. If no universal bound held, there would be a sequence of such finite systems with union measures at most 2^{-j}. For the j-th system choose a prime p_j exceeding all its denominators and all previously copied denominators. On p_j q define ψ(p_j q)=q δ(q), with ψ zero elsewhere. These denominator blocks are disjoint. The contribution of each block to Σ_m φ(m)ψ(m)/m is (1−1/p_j)/16. Multiplication by p_j on the circle takes every arc in the copied block, of radius δ(q)/p_j about a reduced fraction a/(p_jq), into an arc of the original system at a/q modulo one. The union of that block therefore has measure at most 2^{-j}, since the circle map preserves Haar probability. Borel–Cantelli gives zero measure for the limsup over these blocks. This contradicts the Duffin–Schaeffer theorem for nonnegative ψ when Σ φ(m)ψ(m)/m diverges. Its unrestricted form includes ψ(m)>1/2. This dilation proof uses the raw sum of arc lengths even when arcs for one denominator overlap. [Koukoulopoulos–Maynard, Theorem 1 and Lemma 5.2](https://arxiv.org/pdf/1907.04593). [Li, equivalent union-measure formulation](https://arxiv.org/abs/1401.0035).

Greedily keep an arc of largest remaining radius and remove all meeting it. Every removed arc lies in the threefold dilation of some kept arc, so the selected arcs I_i of radii δ_i are disjoint and Σ_i δ_i≥c₀>0. Their centers θ_i are angles of roots of P having multiplicities k_i and δ_i=k_i²/(16K).

## A polynomial test at the first site

For integers t≥k²≥1 set L=t/k². There exists a real even finitely supported sequence g on Z such that on s=0,…,t it equals a polynomial in s of degree <k, g(0)=1, and its trigonometric polynomial satisfies

    |ĝ(θ)| ≤ C L /(1+L||θ||)².                                        (2)

Here ||θ|| is the distance to the nearest integer. For k≤7 take g(s)=1 for |s|≤t, affine down to zero for t≤|s|≤2t and zero afterwards. Its ℓ¹ norm is O(t) and the ℓ¹ norm of its second differences is O(1/t); since k≤7 these are O(L) and O(1/L).

For k≥8 let q=1+⌊(k−3)/4⌋, so q is comparable to k and 4(q−1)+2≤k−1. On [0,t] define

    U(s)=[sin(qθ/2)/(q sin(θ/2))]^8,     cos θ=1−2s/t.

The continuous value at s=0 is one. U is a nonnegative polynomial of degree 4(q−1), as the squared normalized sine quotient is a cosine polynomial of degree q−1. It is bounded by min(1,[t/(q²s)]⁴) and bounded below by an absolute positive constant when 0≤s≤c t/q² with c sufficiently small. Thus ∫₀ᵗ U≪L, ∫₀ᵗ sU(s)ds≍L², and ∫₀ᵗ s²U(s)ds≪L³. Put

    F(s)=∫_s^t (u−s)U(u)du / ∫₀ᵗ uU(u)du        (0≤s≤t),

and F(s)=0 for s≥t. On [0,t] this is a polynomial of degree ≤4(q−1)+2. It has F(0)=1, is decreasing and convex on [0,∞), and ∫F≪L, |F′(0)|≪1/L by the moment bounds. Sample g(s)=F(|s|) on Z. Its ℓ¹ norm is O(1+L)=O(L); convexity off the origin shows the second-difference ℓ¹ norm is 4[1−F(1)]≪1/L. These two bounds, also proved for k≤7, give |ĝ|≤min(CL,C/(L||θ||²)) by summation by parts twice. They prove (2).

## A legal test on the original contiguous word

For t≥K put A=t/K≥1. For each chosen root take g_i from (2) with its k_i, so L_i=t/k_i²=A/(16δ_i). Define

    f(s)=Σ_i δ_i g_i(s) exp(2πisθ_i).

We have f(0)=Σδ_i≥c₀. Its restriction to 0,…,t is a legal complex linear functional of the power columns in the native quotient, since each polynomial of degree <k_i times ζ_i^s is a linear combination of Euler derivatives of T^s at ζ_i. Take its real part to obtain a real test with the same value at zero and no greater squared norm.

We claim Σ_{s∈Z}|f(s)|²≪A with an absolute constant. By Plancherel and (2) its square root is at most the L² norm on the circle of

    Σ_i δ_i C L_i/(1+L_i||θ−θ_i||)².

Let J_i have center θ_i and radius δ_i/A=1/(16L_i). These are disjoint as subsets of I_i. For every nonnegative test function h, integrating the i-th kernel without δ_i against h is at most C inf_{x∈J_i} Mh(x), where M is the Hardy–Littlewood interval maximal function. Indeed use the arc of radius 1/L_i and its successive twofold enlargements up to the whole circle: the averages cost a summable geometric sequence, and each enlarged arc can be enlarged by another absolute factor to contain x. Thus the integral of the displayed sum against h is bounded by

    C A ∫_{∪J_i} Mh ≤ C A |∪J_i|^{1/2} ||Mh||₂ ≤ C √A ||h||₂.

Here |∪J_i|=2Σδ_i/A≤1/A since the I_i are disjoint. We used the standard circle L² maximal inequality. This proves the asserted bound on f.

For t≥deg P, let s_t be the maximum of 1/Σ_{j=1}^t y(T^j)² over real linear functionals on the native quotient with y(1)=1. The original one-bit estimate gives E_{t+1}−E_t≥ln[2/(1+exp(−s_t/2))]≳min(1,s_t). The slopes s_t are nonincreasing. For t<deg P all outputs are injective and the increment is ln2. [One bit after an arbitrary prefix, equation (4)](../research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#one-bit-after-an-arbitrary-prefix).

For t≥max(K,deg P) the test Re f/f(0) gives s_t≳1/A=K/t. If deg P≤t<K use s_t≥s_K≳1. The remaining earlier sites have the injective bound. Summing gives (1), by comparison with ∫₀ⁿ K/(K+x)dx. Functional estimates for complex roots were applied only on the original contiguous sites. The extension of the sequences outside those sites is used solely in the norm estimate.
