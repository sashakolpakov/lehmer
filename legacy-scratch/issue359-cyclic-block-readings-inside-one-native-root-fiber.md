# What cyclic block readings retain inside one native root fiber

Use Shannon entropy in nats. Let α be a nontorsion algebraic unit with irreducible minimal polynomial P of degree d and logarithmic Mahler measure H. Write H_n(α) for the entropy of the ordinary fair n-site value S of the binary word at α. All the following readings permute sites of this same fair input. Given a common label Z of k random variables, let TC(S_i|Z)=Σ_i H(S_i|Z)−H(S_0,…,S_{k−1}|Z), which is nonnegative.

## One comparison that survives D=P

Partition the first 2Bd sites of an N-site word into B=⌊N/(2d)⌋ pairs of adjacent d-site blocks. For each i, let S_i be the endpoint obtained by swapping only the two blocks of pair i. Let C_i be the d-vector of second-minus-first binary coordinates in that pair. The C_i are independent over i, with entropy (3d/2)ln 2 each. Given S, the difference (S_i−S)/[α^{2di}(1−α^d)] is the evaluation of C_i's degree-<d polynomial at α. The divisor is nonzero and those first d powers are a Q-basis. Thus H(S_i|S)=H(C_i|S). Independence of the C_i gives Σ_i I(C_i;S)≤H(S), by conditional subadditivity. In particular
    Σ_i H(S_i|S) ≥ (3Bd/2)ln 2−H(S).                                  (1)
This detects many ordinary native-fiber contrasts even when P is the entire plateau. It gives separate single-permutation readings; their conditional entropies cannot be added as gains in S itself.

## The exact periodic contribution to one word

For N=kt, k≥2,t≥1, read its k consecutive t-site block values A_j at α, and let S_i be the α-reading after moving its last block to the first position i times. Set β=α^t and O=Z[α]. The first reading is S_0=Σ_{j<k}β^j A_j, and the next obeys
    S_{i+1}=β S_i+(1−β^k)A_{k−1−i},                i=0,…,k−1, S_k=S_0.
Thus the tuple of readings recovers every A_j because β^k≠1, and conversely is a function of them. The joint entropy is exactly kH_t(α), and every individual entropy equals H_N(α). In the whole period ring Q_N=O/(α^N−1)O each rotation equals β^i S_0, so Z=S_0 mod Q_N is a function of each S_i, since β is a unit. Splitting off this common reading gives the exact original-width identity
    H_N(α)−H_t(α)=(1−1/k)H(Z)+(1/k)TC(S_i|Z).                         (2)
In particular the quotient is an additive term beyond the actual t-site entropy, with coefficient 1−1/k, on one ordinary word. No independence between the S_i and no mixing in Q_N are required. At the source every quotient appearing here may also be replaced by its own quotient, adjusting the conditional term accordingly.

The determinant of multiplication by α^N−1 gives ln|Q_N|≤NH+d ln2, by |z^N−1|≤2 max(1,|z|)^N at each conjugate z. At t=d, H_t=d ln2, whereas the merged-power lower bound on the native fair collision entropy also bounds H_N below by
    d L[ln L−ln ln L−O(1)]/(4 ln2),                 L=ln(N/d)=ln k.
Along hypothetical near-one sources take k=ceil(1/H). Then kH≤1+H, and (2) gives
    TC(S_i|Z)/k ≥ d L[ln L−ln ln L−O(1)]/(4 ln2).                     (3)
The loss from subtracting the two O(d) terms has been absorbed in the absolute term. Thus the actual joint dependence left after conditioning on even the complete period ring is necessarily superlogarithmic in k on the degree scale. A positive lower bound on H_N/N uniformly in these sources would require TC/k on the larger scale kd, or a separate arithmetic argument excluding the sources. Formula (3) by itself leaves that gap.

At a high-order reducing mark x for such a P in its observed slow plateau and N≤ceil(log₂ p), take the same physical rotations S_i(x). The linear recovery of the blocks holds also in F_p provided x^N≠1. Write τ=C d_D ε(h) for the full-width ordinary native decoding error: H(S_i|S_i(x))≤τ by deterministic reduction from D to P and the rank-d_D decoder; S_i(x) is a function of S_i. For the same joint Z built from the common word, entropy monotonicity and the chain rule give
    TC(S_i(x)|Z) ≥ TC(S_i|Z)−kτ .                                     (4)
Indeed H(S_i(x)|Z)≥H(S_i|Z)−τ and H(all S_i(x)|Z)≤H(all S_i|Z). Hence (3) transfers with one τ after division by k whenever that physical width is available at the mark. Z is side information in this comparison, not an exactly recovered function of the prime readings in general.

Sources: “Merging congruent power relations on one original binary word”, (4); “When a modular binary collision is already an algebraic collision”, ordinary decoder (5); “How much an added block reduces collision at a slow prime multiplier”, padded rank refinement. The closed-start representation of the cyclically rotated word also appears in “Closed binary walks and the spectral radius on small sets”.
