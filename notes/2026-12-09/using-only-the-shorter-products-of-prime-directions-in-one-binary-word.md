# Using only the shorter products of prime directions in one binary word

Let b be the largest number of the first n powers of a nontorsion algebraic unit α whose binary subset sums are distinct. Put d=deg α, L=ln(n/d) and suppose L→∞. There is an absolute bound

    b/d ≥ (1/(4√((5/2)ln 2))−o(1))√L.                                    (1)

If H=ln M(α) stays bounded and exp(√(2L ln 2))/ln ln(5d)→∞, the larger constant 1/(2√(2 ln 2)) holds. This latter constant also applies with unrestricted H if all powers preserve degree after a pure composition is removed. The earlier [all-source cube](dissociated-original-sites-from-several-prime-directions.md) used every subset and gave 1/(4√(3 ln 2)) and 1/(4√ln 2), respectively. Both improvements concern binary sites of the original word.

## What an incomplete family of prime products measures

Use m different odd primes ℓ₁,…,ℓₘ from [r,2r], and a reduction β=αˢ with e=[ℚ(α):ℚ(β)] such that all products t_S of the selected primes preserve the degree of β. For A a nonempty downward-closed family of subsets of [m], let V=|A|, t=max_{S∈A}|S| and μ=V⁻¹Σ_{S∈A}|S|. Write F_S(T)=P_(β^t_S)(Tᵉ). These are pairwise coprime monic degree-d polynomials, distinguished by their roots' positive Weil heights. Terms on the two sides of a new prime satisfy F_S≡F_(S∪{i}) mod ℓᵢ for i∉S, by Frobenius on the equal-degree conjugate sets. For one word W of Vd independent uniform digits from 0,…,r−1,

    V⁻¹ Σ_{S∈A} H_Sh(W mod F_S) ≥ d(1+μ)ln r.                           (2)

To see this, order the coordinates and use the binary decision tree of A. At a node for coordinate i with earlier decisions fixed, every leaf containing i has its mate without i in the other child. Let B be the product of the factors in the i-child and A₀ that in the other child. Modulo ℓᵢ, B divides A₀ by the matching of factors. Thus the two child remainders both determine W mod (ℓᵢ,B). Its entropy is at least deg(B) ln r by conditioning on the digits at sites from deg B onwards. Jointly the children determine the remainder modulo A₀B by rational coprimality and uniqueness of monic division. The entropy sum over the children exceeds the parent entropy by at least deg(B) ln r. A unary node has charge zero. At the top the product degree is Vd, so its word is completely recovered. Summing all charges counts leaf S exactly |S| times at weight d ln r. This proves (2).

The leaf uses the original positions st_S⌊i/e⌋+(i mod e), 0≤i<Vd. Its endpoint partition equals the corresponding remainder partition by power-basis independence over ℚ(β). They are all in the original width when (s/e)(2r)ᵗV≤exp L. The [wider-digit entropy and binary Sauer estimate](dissociated-original-sites-from-several-prime-directions.md#extracting-ordinary-binary-independence) bounds each leaf entropy by b[ln r+ln(e₀ Vd/b)] when b≤Vd, with e₀=exp(1).

## Truncation at the mean number of prime directions

Take A={S: |S|≤⌊m/2⌋}. Then 2^(m−1)≤V≤2ᵐ and μ=m/2−O(√m). Indeed a binomial variable with parameters m,1/2 lies in the retained half with probability at least 1/2 and has mean absolute deviation from m/2 at most √m/2. The longest physical stride thus uses only m/2 primes while the mean entropy charge in (2) still counts m/2−o(m).

In the general case use the [field reduction (3)](dissociated-original-sites-from-several-prime-directions.md#a-field-reduction-for-a-cube-of-distinct-primes) on 2m candidate primes. It supplies m usable primes with s/e≤(2r)^(2m−1). Set a=5/2. In the power-preserving case use s/e=1 and set a=1/2. The same choice is available at bounded H if exp(√(2L ln 2))/ln ln(5d)→∞, by the [cyclotomic degree bound (2)](which-prime-directions-preserve-the-degree-of-a-small-rank-source.md#choosing-primes-outside-the-roots-of-unity-of-the-field). In each regime take z=√(L ln 2/a), r the largest power of two ≤exp z, and m=⌊√(L/(a ln 2))−10⌋. The prime number theorem supplies 2m candidates. For all sufficiently large L the physical cost is at most a m ln(2r)+m ln 2≤L. The fixed subtraction of ten absorbs both rounding terms.

If b>d√L the conclusions follow at once. Otherwise the ratio b/d eventually exceeds one by (2) and compression, since the lower bound divided by d has order L whereas the compression at b=d has order √L. Hence

    b/d ≥ (1+μ)ln r/[ln r+ln V+1] ≥ (1/(4√(a ln 2))−o(1))√L.            (3)

Here ln r=z+O(1) and m ln 2=z+O(1). This proves (1) and the improvement at a=1/2.

At original marks n=⌈C ln p⌉, ordₚ(x)>Kb, b=o(n), take the [marked factor with its projected lattice cutoff](how-small-binary-rank-prevents-any-extra-return-at-the-original-prime.md#measuring-the-degree-at-the-given-mark). The upper bound on each leaf gains only o(d) whenever b≤d√L: the number of sites divided by d and the digit range are each exp(O(√L)), whereas the lattice cutoff is ≫_C n/b≥exp(L)/√L. Thus (1) holds at every mark. The constant in (3) for a=1/2 applies at every mark in the finite-ξ regime, where ξ=limsup b ln n/(n√ln ln n), since L≥(1−o(1))ln ln n. In the scalar and two-coordinate [faithfulness and uniqueness estimates](when-an-inverse-pair-identifies-a-single-small-rank-source.md) the constant is therefore 1/(2√(2 ln 2)). For arbitrary sublinear dyadic budgets B, the [shifted-prime exceptional estimate (4)](which-prime-directions-preserve-the-degree-of-a-small-rank-source.md#the-original-prime-with-and-without-an-exceptional-set) gives the same constant outside its exceptional set, and one can improve its R to ½exp√[2 ln 2 · ln(⌈C ln X⌉/(3B))]. The proof there applies with the new dyad parameter: m=O(ln r) with an absolute implied constant and the largest product used in its sieve is still X^{o(1)}.

There is an elementary limit to this choice of families when s/e=1. The cube edge count gives μ≤ln V/(2 ln 2). Indeed the number of downward edges is Vμ; for a binary split with child sizes V₀≥V₁ the crossing edge count is V₁. Induction uses that binary entropy in bits at q=V₁/V is at least 2q on [0,1/2], by concavity. For any parameters using the sufficient width budget t ln r+ln V≤L, put y=ln V and z=ln r. Then μz≤min(L,yz/(2 ln 2)), and

    μz/(y+z) ≤ √L/(2√(2 ln 2)).

This follows by y+z≥2√(yz), splitting at yz=2L ln 2, with the one-element family immediate. The truncated family attains this leading ratio. Uniform positivity of b/n remains open.
