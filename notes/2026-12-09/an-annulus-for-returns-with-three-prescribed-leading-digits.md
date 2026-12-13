# An annulus for modular returns with three prescribed leading digits

Take independent fair bits on the first n powers of an invertible residue x in a prime field. Let Sₙ be the set of possible endpoints and h=(ln |Sₙ|)/n. Suppose h → 0 and nh → ∞. Choose integers L → ∞ with L=o(min(1/h,nh)), and k → ∞ with k ln(2k)=o(L). Let W be the signed difference of two independent binary words, written as a polynomial.

At the actual length n there is an event of probability at least

    2^(−L−3) (1−3√(2Lh))² / |Sₙ| = exp(−nh−o(nh))                    (1)

on which W(x)=0 and its top L coefficients read +1 at offset zero, −1 at offsets k and 2k, and zero elsewhere. Here (1) gives the rate of the lower bound in terms of the support exponent h.

Put t=n−L, let μ be the fair law on the first t sites, and let Hⱼ be the Shannon entropy on the first j sites. Its increments decrease. The j-th increment equals the mutual information about the lowest bit in the sum on j sites, since the remaining j−1 sites have the scaled law on the first j−1. Adding the next independent bit decreases this information. Hence Hₙ−Hₜ ≤ LHₙ/n ≤ Lh. For any suffix site j the equal mixture of μ and its translate by xʲ has entropy at most Hₙ by independent convolution. Its entropy gain over μ is their Jensen–Shannon divergence. Pinsker's inequality gives total variation distance at most √(2Lh) between those translates. For a equal to the signed sum at the three prescribed sites, the triangle inequality gives distance at most 3√(2Lh) between μ and its translate by a. The sum of the pointwise minima of these two laws is at least 1−3√(2Lh). Cauchy–Schwarz on their common support, of size at most |Sₙ|, bounds the probability of the required prefix displacement below by (1−3√(2Lh))²/|Sₙ|. Independently the prescribed suffix has probability (1/4)³(1/2)^(L−3). [Isolation of suffix bits](isolating-a-single-highest-site-in-a-fair-prime-word.md)

Write φ=(1+√5)/2 and m=ln φ. Every W with this suffix has k simple exterior roots satisfying

    ρⱼ = exp[(m+2πij+O(1/k))/k],             0 ≤ j < k.

Their total logarithmic mass is m+O(1/k). In each fixed angular interval of length θ in radians the indicated roots contribute mθ/(2π)+O(1/k).

Indeed the reversal zⁿ⁻¹W(1/z) is 1−zᵏ−z²ᵏ plus a tail bounded by |z|ᴸ/(1−|z|) in the disk. Put z=exp[−(m+2πij+u)/k]. On |u|=1/k the leading expression is 1−exp(−m−u)−exp(−2m−2u), of modulus at least c/k for large k, because its zero at u=0 is simple. The tail is at most Ck exp[−(m−1/k)L/k]=o(1/k). Rouché gives exactly one simple zero in each u-disk. These give disjoint sets of z-values as j runs from zero to k−1. Reversing gives the stated roots. This argument works with any lower coefficients allowed by the original binary difference.

For every integral monic factor P of W with logarithmic Mahler measure O(h), all these visible roots belong to W/P once h is small. In fact each has log modulus asymptotic to m/k and kh → 0, whereas every single root of P has log modulus at most its log measure. The assertion also holds for the Salem subclass. To require the same marked P for the whole event, apply the entropy argument directly to the fair native word at that algebraic unit, and reduce its equalities to the prime. In the original high-order, small-support setting the native support rate is at most h+o(h) by the per-fiber comparison, so the exponent in (1) is preserved. [Native support transfer](isolating-a-single-highest-site-in-a-fair-prime-word.md)

A modular return is a path from zero to zero in the original affine difference walk. The exterior roots just located are zeros of its signed digit polynomial. To compare eigenvalue counts of the punctured walk, the archived spectral criterion uses the return generating function in a separate variable. [Punctured affine spectrum](../../solved-conjectures/research/lehmer-mahler-measure/the-scaled-punctured-spectrum-in-the-small-measure-limit.md)

## Removing the annular mass with a second return in the same fiber

In fact three ordinary binary words with a common endpoint suffice to distinguish all the annular mass above from their common factor. Give the anchor word upper digits 1 at the top and zero on the other L−1 sites. Give the second word upper digits 1 only at offsets k and 2k, and the third word all zero upper digits. Write a for the top contribution of the anchor minus the second word and b=xⁿ⁻¹ for that of the anchor minus the third. If the anchor prefix has endpoint v, the other prefixes must attain v+a and v+b. For v drawn from μ, the probability that v+a is outside the support of μ is at most the total variation distance for translation by a. The same holds for b. By the union bound the probability both are attainable is at least 1−4√(2Lh). Choose such a v and one prefix at each required endpoint.

The difference W from anchor to second word has the k roots above. The difference V from anchor to third word has reversal 1 plus a tail starting at L and bounded by the same geometric series. In particular V has no roots of modulus ≥exp(s) whenever

    exp(−sL)/(1−exp(−s)) < 1.

For example s=2 ln(L)/L works for large L. Also k ln(L)/L → 0: writing u=L/k, this is (ln k + ln u)/u → 0 by the choice of k. Thus all k indicated roots of W lie strictly outside every root of V. They cannot belong to the gcd of these two actual signed returns even when the anchor, endpoint and word length are held fixed. Applying this construction to a large-support-overlap native law as above makes both differences vanish at the same marked unit as well. The upper bound on the house of V leaves open the sum of the logarithms over all its exterior roots.

## Explicit scale at high multiplicative order

If h²n → ∞, put L=floor(1/(128h)) and k=floor(m L/(5 ln(2L))). These choices also give (1) and the common anchor. Indeed 4√(2Lh) ≤ 1/2 and L=o(nh), so both overlap bounds suffice. Although L/(k ln k) now only stays above a large constant, mL/k ≥ 5 ln(2L), hence Ck exp[−(m−1/k)L/k]=o(1/k), exactly as needed for Rouché. The k roots have log radius asymptotic to 5 ln(2L)/L, strictly above the bound 2 ln(L)/L for the second return. Thus k is of order 1/[h ln(1/h)] and the radius excess is of order h ln(1/h). In the original high-order logarithmic window the previous full-width binary count gives h ≥ c ln n/√n, so h²n → ∞ on every such hypothetical slow sequence. [Full-width counting estimate](counting-subset-sums-by-the-number-of-sites-and-distinct-residues.md)
