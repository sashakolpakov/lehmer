# Wide-digit independent sites among original prime powers

For a list in an additive group, let b_a be the largest size of a sublist on which all digit sums with digits 0,…,a−1 are distinct. The full list at a prime p consists of the powers of x on [0,n), n=⌈log₂p⌉, with ordₚ(x)>√p. Let h be the negative logarithm of its fair binary collision probability divided by n, and take the marked nontorsion unit α supplied by the original-word lattice lift at width at least n. Write d=[ℚ(α):ℚ] and L=ln(n/d). For sufficiently slow marks d≤C hn, so L→∞ as h→0. Constants below are absolute.

At this same prime, set U=min(L,c/h) for an absolute constant c>0. For each integer a≥2 with U/ln(2a) sufficiently large, there is a family of k≍U/ln(2a) masks, each with precisely kd original sites. If b_{a,(j)} is the j-th smallest a-digit rank among these masks, then

    b_{a,(j)}/d ≥ 1+1/2+⋯+1/j−C,      1≤j≤k.                            (1)

In particular one of the masks has at least d[ln(U/ln(2a))−C] original positions on which all a-digit sums are distinct. For 0<θ<1, alphabets a=⌊exp[(ln(1/h))^θ]⌋ yield at least (1−θ−o(1))d ln ln(1/h) such positions. Earlier wide-digit extraction gave (1−o(1))d sites also for substantially larger alphabets. The present gain concerns the number of independent original positions in the indicated range. [Earlier wide-digit theorem and compression](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md)

For the ordinary binary rank b of the complete original list there is the sharper asymptotic

    b/d ≥ ln L + γ − ln ln 2 − o(1),                                    (2)

where γ is Euler's constant. The same bound holds in characteristic zero for every nontorsion unit of degree d whenever L→∞, without any upper hypothesis on its measure. The estimates do not give a uniform linear lower bound in n.

## Actual masks and common precision

Take a dyadic integer r≥2 and an integer k≥2 satisfying kd 2^{k−1}r≤n. For i=0,…,k−1 use the last effective stride 2^v/e=2^i r, where β=α^{2^v} and e=[ℚ(α):ℚ(β)]. The largest such v exists, including across square degree drops. The [power congruence and common precision inequalities (2)–(3)](common-precision-layers-of-congruent-power-relations.md#common-variables-of-all-subsets) give degree-d monic F_i=P_β(T^e), pairwise coprime over ℚ and all congruent modulo 2r. For w=kd, take W with w independent uniform digits 0,…,r−1. If Y_i=W mod F_i, then for every subset I of j indices,

    (1/j) Σ_{i∈I} H(Y_i) ≥ d ln(r) (1+1/2+⋯+1/j).                     (3)

To apply the cited common-layer theorem with j in place of k, retain the first jd coefficients. Restoring the independently sampled higher coefficients convolves each additive image with an independent law and cannot lower its Shannon entropy. At j=1 the first d coefficients are read without any reduction. Uniform digits have entropy ln r; there is no binomial stack in (3).

Each Y_i is precisely the native endpoint on the original mask
    S_i={2^v floor(l/e)+(l mod e) : 0≤l<w}.
Indeed 1,α,…,α^{e−1} are a basis over ℚ(β), so equality in the original number field holds exactly when each corresponding residue-class polynomial vanishes at β. This is equivalent to divisibility of the coefficient difference by F_i. All these physical sites are distinct and below (2^v/e)w≤n because e divides w, and the last index is (2^v/e)w−2^v+e−1. This construction accounts for every degree drop.

## Comparing the larger digits at the given residue

In the [original low-lattice construction](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities), the threshold W₀≥c₀/h since the peak exponent is no larger than the collision exponent. Pad the chosen mask into that construction and project off its low span. All nonzero rank-s sublattices of the projected modular evaluation kernel have determinant at least exp(W₀s); restriction to a mask preserves this inequality. The rank of the restricted image is at most w. Equal projected points of two integral mask words give equal native endpoints at the marked α.

Within each modular fiber the projected words belong to a single translate of that lattice and to a ball of radius r√w/2 about the projected cube center. The Gaussian sum over a translate is no larger than the centered sum by Poisson summation; if the center is outside the lattice span its perpendicular displacement only decreases the sum. Apply the [weakly stable lattice Gaussian bound, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19) with the Gaussian exp(−π||z||²/e^{W₀}), after dividing the lattice by exp(W₀). The number of distinct native endpoints over one modular endpoint has logarithm at most

    B = C w [r² exp(−W₀) + exp(−c₁ exp(W₀))].                           (4)

This argument counts endpoints, not integral coefficient presentations. Thus H(Y_i)≤ln|S_r(x;S_i)|+B, even for nonuniform endpoint laws. The characteristic-zero proof uses B=0 throughout.

## Extracting the original positions

The [wider-box bound (5)](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-dissociation-controls-the-size-of-every-wider-digit-box.md#starting-with-any-smaller-digit-box) gives |S_r(x;S_i)|≤|S_a(x;S_i)|(r−a+1)^{b_a(S_i)} when 2≤a≤r. In particular its logarithm is ≤w ln a+b_a(S_i)ln r. For (1) choose c≤c₀/8, the largest dyadic r≤exp(U/2), and k=⌊U/[8 ln(2a)]⌋. Then r≥a, kd 2^{k−1}r≤n, k ln a/ln r is absolutely bounded and k[r² exp(−W₀)+exp(−c₁exp W₀)]=o(1) uniformly as U→∞. Apply (3) to the j masks of smallest a-digit rank. Rearranging the upper estimate proves (1).

For (2), take k=⌊(L−2√L)/ln 2⌋ and the largest dyadic r≤exp(√L). The masks fit inside n. If b≥2d ln L the assertion already holds for the full list. Otherwise the [binary Sauer bound](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#testing-a-largest-native-dissociated-set) gives hn≤ln|S₂(x)|≤b ln(en/b), hence h≤C e^{−L} L ln L by monotonicity of b ln(en/b). Thus W₀≫e^L/(L ln L) and (4) gives B=o(d), with no dimension-dependent remainder. On any mask of w=kd sites, the binary Sauer bound and wider-box inequality give

    ln|S_r(x;S_i)| ≤ b ln r + b ln(e kd/b),

using b<w and monotonicity in the rank. Under b≤2d ln L, the second term divided by d ln r is O((ln L)²/√L)=o(1). The k-mask inequality (3) yields b/d≥Σ_{j≤k}1/j−o(1)=ln L+γ−ln ln 2−o(1). The native proof uses the same comparison without the projected lattice or the prime entropy. The wide coefficients in the proof count the dimensions of actual dissociated sublists: the conclusion (2) concerns distinct ordinary binary sums.
