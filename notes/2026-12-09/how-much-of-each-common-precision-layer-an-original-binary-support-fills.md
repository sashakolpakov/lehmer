# How much of each common precision layer an original binary support fills

Let α be any nontorsion algebraic unit of degree d, and let S_n(α) be the support of the sum of the first n powers with digits 0 or 1. Write L=ln(n/d). With an absolute error constant, uniformly as L→∞,

    ln |S_n(α)| / d ≥ L [ln L − 2 ln ln L − O(1)].                    (1)

The corresponding lower bound for the fair collision entropy has leading coefficient 1/2. The extra support in (1) is witnessed by a probability law chosen on actual binary words. The argument gives no improvement to the collision entropy of fair words. [Common precision layers of congruent power relations](common-precision-layers-of-congruent-power-relations.md)

## Binary blocks filling a finite module

Suppose A,C are finite nonempty subsets of an abelian group and K=|A+C|/|A|. Then |mC|≤K^m|A| for every positive integer m. Here mC denotes the sum of m copies of C. For completeness, choose a nonempty B⊂A minimizing ρ=|B+C|/|B|. Given a finite set of translates T={t₁,…,tᵤ}, let Bᵢ consist of the elements b∈B for which b+tᵢ first appears in the ith translate of B. All of (B∖Bᵢ)+C+tᵢ was already counted in the earlier translates of B+C, so the new portion has size at most |B+C|−|(B∖Bᵢ)+C|≤ρ|Bᵢ|. This includes an empty complement. Summing proves |B+C+T|≤ρ|B+T|. Iteration gives the assertion.

Let F be monic of degree d with constant term ±1, k≥1, R≥2, and G=ℤ[T]/(R,F^k). Its additive group is (ℤ/R)^{kd}. Any kd consecutive power sites give a basis since T acts invertibly. Their binary cube C has (R−1)C=G by coordinatewise digit expansion in that basis. Therefore adding this cube to any reached set A contracts its logarithmic deficit by the factor 1−1/(R−1):

    ln |G| − ln |A+C| ≤ (1−1/(R−1)) [ln |G|−ln |A|].                (2)

After b=ceil(2(R−1)ln(2k)) consecutive kd-site blocks, the reached support in G has logarithmic deficit at most kd ln R/(2k)^2≤(d/k) ln R. Take one representative binary word from each reached class and give the representatives uniform mass. If W is the resulting word, its image in any quotient of G has Shannon entropy at least the logarithm of the quotient order minus (d/k) ln R. This follows by subtracting the logarithm of the common fiber size of the quotient map from H(W mod G).

## Reading the same words at congruent powers

Take k≥2 and a dyadic r≥2. Put q=2r and tᵢ=2ⁱr, 0≤i<k. For every i the [power congruence with field drops](common-precision-layers-of-congruent-power-relations.md#returning-to-the-original-sites) gives a power βᵢ=α^{eᵢtᵢ} with eᵢ=[ℚ(α):ℚ(βᵢ)], eᵢ dividing d. The polynomials Fᵢ=P_{βᵢ}(T^{eᵢ}) are monic of degree d with unit constant term, pairwise coprime and congruent modulo q. Coprimality follows since all roots of Fᵢ have Weil height tᵢ h(α), which varies strictly with i.

Fix an integer 1≤h≤k, set R=q^h, and use F=F₀ in (2). Write ν=bkd for the length of W. If n≥ν2^{k−1}r, each separate observation Yᵢ=W mod Fᵢ has at most |S_n(α)| values. Indeed write W=Σ_{a<eᵢ}TᵃWₐ(T^{eᵢ}); its residue is equivalent to the tuple (Wₐ(βᵢ))ₐ. The elements 1,α,…,α^{eᵢ−1} are independent over ℚ(βᵢ), so this tuple injects into the value of the single binary word on sites eᵢtᵢj+a, where eᵢj+a<ν. These sites lie below n and are distinct. The different i use the same law for the coefficients of W, and each of the resulting bounds applies to an honest word with binary coefficients.

Let I=(q,F₀) in ℤ[T], and Jⱼ=W mod Iʲ, with J₀ constant. Any j of the Yᵢ determine Jⱼ: equal remainders imply divisibility of the difference by the product of those j polynomials by pairwise coprimality and monicity. Their product is in Iʲ. The [conditional entropy inequality for these nested observations](common-precision-layers-of-congruent-power-relations.md#common-variables-of-all-subsets) gives, for any joint input law of any finite width,

    (1/k)Σᵢ H(Yᵢ) ≥ H(Jₖ)/k + Σ_{j<k} H(Jⱼ)/[j(j+1)].              (3)

Indeed average entropies per coordinate over j-element subsets decrease in j even after conditioning. Conditioning on J_{j−1} and then on Jⱼ extracts the known increment H(Jⱼ|J_{j−1})/j at level j. Sum the resulting inequalities and use summation by parts.

For j≥h the ideal Iʲ lies in (R,F₀^{j−h+1}): each generator qᵃF₀^{j−a} with a<h is divisible by F₀^{j−h+1}, and all others are divisible by R. Thus Jⱼ determines the image of W in this quotient of G of order R^{(j−h+1)d}. The single law from (2) proves H(Jⱼ)≥d ln R (j−h+1−1/k). Inserting into (3), the coefficient weights from h through k sum to 1/h, and their weighted sum against (j−h+1) is Σ_{j=h}^k 1/j. We have proved the finite bound

    ln |S_n(α)|/d ≥ ln R [Σ_{j=h}^k 1/j − 1/(hk)]
    if n ≥ ceil(2(R−1)ln(2k)) kd 2^{k−1}r,     R=(2r)^h.            (4)

For L large set k=floor(L/ln L), h=ceil(ln L), and choose q as the largest power of two at most [exp(L)/(4k 2^k ln(2k))]^{1/(h+1)}. Then r=q/2≥2 and the width in (4) fits. Dyadic rounding gives

    ln R ≥ [h/(h+1)][L−k ln 2−ln(4k ln(2k))]−h ln 2
         ≥ L−O(L/ln L).

The harmonic interval has sum ln L−2ln ln L+O(1), proving (1).

## Original prime supports

At n=ceil(log₂p) write B=ln |S_n(x)|, v=B/n. If v→0 and ordₚ(x)>√p, the marked irreducible unit factor P of the original prime plateau satisfies

    deg P ≤ (1+o(1)) B / [ln(1/v) ln ln(1/v)].                        (5)

This also holds for every nontorsion irreducible factor of that same plateau. To see the list-size comparison at moving v, write E for the collision exponent of the original fair word and use the plateau cutoff w=(ln2)ln p/(8E)≥c/v, since E≤B. The proof of the [full original-width inverse](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md#bounding-codimension-from-the-word-itself) bounds the number of projections occupied by each modular fiber in the padded plateau width t=n+O(E) by exp(Ct(1+w)e^(−2w)). Padding by zero carries every physical word into that width. Equality of projections implies divisibility of the difference by the plateau polynomial and hence by each of its factors. Thus for a root α of any such factor, ln |S_n(α)|≤B+o(B). The marked factor is nontorsion since its degree is O(E)≤O(n) and a root of unity of degree O(n) has order O(n²), less than the hypothesized order. The first d powers are independent and the plateau degree is O(E)=o(n), giving d≤(B+o(B))/ln 2. Now L≥ln(1/v)−O(1), and (1) yields (5). For a marked factor reduction also gives the reverse inequality B≤ln |S_n(α)|.

## Retaining the leading constant on any one mask

For any nonempty mask J⊂{0,…,n−1}, any positive m, and any nonzero multiplier y in a field,

    |J| ln |S_m(y)| ≤ (n+m−1) ln |S_J(y)|.                             (6)

Take the lexicographically least binary word for each m-site endpoint and sample the representatives uniformly. Its restriction to any subset of sites is already the lexicographically least representative of its own partial sum there: a smaller word giving that sum would replace the corresponding digits and decrease the full representative. Hence the restriction to the sites of (J+a)∩[0,m) has entropy at most ln |S_J(y)|, by translation of indices and padding with zeros. Each of the m sites is counted |J| times over the n+m−1 shifts 1−n≤a≤m−1. The entropy covering inequality proves (6).

Apply (6) at m=floor(n/L), where L=ln(n/d)→∞, and use (1) on the shorter interval. Its logarithmic scale is L−ln L+o(1), while (n+m−1)/n≤1+1/L. Thus every physical mask on the same n sites satisfies

    ln |S_J(α)| ≥ (|J|/n) d L [ln L − 2 ln ln L − O(1)].               (7)

There is an all-prime consequence when only the support on the supplied mask is small. At the natural width and order of (5) put λ=ln |S_J(x)|/|J|→0. Taking m=n in (6) first gives B≤2nλ, so the original full-window plateau applies with d=O(nλ) and projection error o(nλ). Its padded fiber estimate also holds for each shorter prefix by padding with zeros. Take m=floor(n/L) for the resulting factor degree d. By (6), ln |S_m(α)|≤ln |S_m(x)|+o(nλ)≤(n+m−1)λ+o(nλ). Invoking (1) at m and using L≥ln(1/λ)−O(1) gives

    d ≤ (1+o(1)) nλ / [ln(1/λ) ln ln(1/λ)].                          (8)

This holds for every nontorsion factor on the same full plateau, using whichever original mask was specified.
