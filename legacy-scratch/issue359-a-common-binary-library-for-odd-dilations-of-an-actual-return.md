# A common library of binary endpoints for several odd dilations

Fix a degree-preserving square of a nontorsion algebraic unit β, let y=β², O=Z[y] and S=O∩βO. Both β and y act bijectively on S. At width w let μ be the law of the sum of r≥1 independent fair binary words on 1,y,…,y^{w−1}. Write ν=μ*μ̃, N=Σ_{z∈S}ν(z)², and p(z)=1_S(z)ν(z)²/N. Thus ν has exactly the independent Bin(2r,1/2)−r digits used in the conditional parity split. Write B_w for the support of a single fair binary lane.

Suppose A⊂S excludes zero, p(A)≥1−ε, and A∩β^t A=∅ for every t in a finite set T of positive odd integers. For 0<ε<1/8 there exist a label with probability at least N/4, a probability λ on its actual original endpoint fiber, and one subset B of that same fiber with

    |B|≥1/(8ε),      (B−B)\{0}⊂ A∩(−A),
    (b,b′) ↦ b+β^t b′ is injective on B×B for EVERY t∈T.                (1)

The library and its fiber are fixed across all t. In that fiber some c∈O and s∈O/S are fixed: each b has b,b−c∈rB_w and b mod S=s, where rB_w denotes the r-fold sumset. In addition if X,Y are independent with law λ, then uniformly in t∈T the collision probability of X+β^tY is at most 32 ε².

## Conditioning on the original words

Start with two independent μ endpoints X,Y, recording the label l=(X−Y,X mod S). Write m_l=Pr(l), and λ_l for the law of X given this label. For two independent copies condition on their labels agreeing. This occurs with probability N: it asks X−X′=Y−Y′=z∈S, with probability ν(z)² at each z. Given agreement the label weights are m_l²/N, and conditional on the common label, X and X′ are independent with law λ_l. In particular p is exactly the mixture of λ_l*λ̃_l with these label weights.

The symmetric set A₀=A∩(−A) has p-mass at least 1−2ε. Put D_l=Pr[X−X′∉A₀ | common label l] and note that its weighted mean is at most 2ε. The probability under the squared label weights of m_l<N/4 is at most 1/4 because Σm_l=1. The probability of D_l>4ε is at most 1/2. Fix a surviving label, write λ=λ_l and D=λ*λ̃. Then D(A₀ᶜ)≤4ε. In particular, D(z)≤D(0)≤4ε by Cauchy–Schwarz and 0∉A₀.

Join two distinct points of the finite support of λ when their difference belongs to A₀. Its total probability of an ordered edge is at least 1−4ε. If two nonadjacent points have positive weight, move their total weight to whichever has the greater total weight of neighbors. The ordered edge probability cannot decrease: the two old contributions were linear in their separate weights and there is no edge between them. Repeating leaves weight on a clique B, where the ordered edge probability is 1−Σ_{b∈B}w_b²≤1−1/|B|. Thus |B|≥1/(4ε), proving (1) with room. Equality of b₁+β^t b₂ and b₃+β^t b₄ would give either both corresponding entries equal or a nonzero difference in both A₀ and β^t A₀. This proves joint use of B for all tested two-menu sums.

For the λ-law the parent collision probability equals Σ_zD(z)D(β^{-t}z) with D zero off its support. Terms for z outside A₀ have sum at most D(0)D(A₀ᶜ). At the other sites β^{-t}z is outside A₀ and the same bound applies. This gives at most 2(4ε)². This is a statement about the actual conditional sampler λ; its law need not be the original unconditioned fair word.

## The physical sites and what the count provides

For r=1 fix a binary representative for each b∈B. For t=2k+1 the b in the first slot use the even original sites 0,2,…,2w−2 and the second uses the odd sites 2k+1,2k+3,…,2k+2w−1. They are disjoint, all within the first 2(w+k) sites, with zeros elsewhere. Taking T={1,3,…,2K−1} and using the conditional-support estimate with input width w+K makes all pairs fit the same 2(w+K)-site word. Its ε can be taken as (K+1)exp(2Kb(r))a₁(w+K). A single fixed width and a single binary library therefore work even when K grows proportionally to w. For r>1 the same construction uses r independent copies of that word, choosing a fixed r-tuple representative for each b; the labels of a given sum are injective in their stacked output. In particular its number of original single-word outputs is at least |B|^{2/r} by the sumset cardinality bound. Physical realizability in a single copy with the same library is asserted only at r=1.

At a prime reduction, any of these finite native library conclusions holds if reduction preserves the endpoint equalities in the corresponding actual words, with no probability qualification. For a fixed source β and fixed r this is ensured, for instance, if (2rW)^{deg β} exp[(W−1)H(β)]<p, where W is the full physical width. Indeed a nonzero difference of stacked words has coefficient norm ℓ¹ at most 2rW, and the displayed expression bounds its nonzero integer absolute norm at β. The native statement needs no prime or faithfulness hypothesis.

Pairwise injectivity across the tested dilations does not ensure injectivity of a sum using three or more lanes. For a prescribed list of multipliers v_i, full joint injectivity requires that Σ_i v_i(b_i−b′_i)=0 with all b_i,b′_i in B force each difference zero. The conditional pair bound only tests tuples with two nonzero differences. Even at a single split the numerical inequality a₁≥|rB_{2w}(β)|^{-1/2} alone already follows without a library: the numerator of a₁ is at least ν(0)²≥N², since ν≤ν(0) and N≤ν(0); the numerator is also the parent collision probability, and B_{2w}(β) here denotes the single-word support at β. The new conclusion concerns the same actual fiber and binary choices across every odd shift.
