# Isolating a single highest site in a fair prime word

Let x be an invertible element of a field. Use fair independent bits on the n sites 1,x,…,x^(n−1), write H_j for the Shannon entropy in nats of the first j sites and put h=H_n/n. The same bounds hold on replacing h by (ln|S_n|)/n, where S_n is the ordinary binary support.

Let g≥0, s≥1 and t=n−g−s≥0. Write X for the fair prefix endpoint on the first t sites, and U for the independent uniform last s bits. Let b(U) be their ordinary scalar sum. Freeze the g intervening bits at any one known word; its contribution is a fixed shift. Without that shift the observed endpoint is Z=X+b(U). Then

    I(U;Z) ≤ (g+s)h = ε.                                                (1)

Indeed I(U;Z)=H(Z)−H_t. Adding the independent omitted block can only increase entropy, so H(Z)≤H_n. The increments H_j−H_{j−1} decrease: by rescaling the increment is the information about the lowest bit from the total of j sites, and adding the next independent bit decreases that information. Therefore H_n−H_t≤(g+s)H_n/n. [Original Shannon increments](../../solved-conjectures/research/lehmer-mahler-measure/frobenius-reserves-and-a-contiguous-menu-on-the-surviving-power-lane.md)

For each individual j in the suffix, the fair prefix law and its translate by x^j have total variation at most √(2ε). Indeed the information in the two equally likely translates is at most H(Z)−H_t by adding the other independent suffix bits. This information equals the average of their relative entropies to the equal mixture, so Pinsker gives the bound. If ε<ln 2, the two translates cannot have disjoint supports. Thus every suffix power is individually a signed sum on the remote prefix. Its highest coefficient can be taken to be +1 on the original sites, with all other coefficients below t.

There is a simultaneous conclusion about one original word in one endpoint fiber. Write W_z for the set of suffix patterns attainable in the fiber at z with the chosen gap bits. For any τ>0, a set of endpoints of probability at least 1−ε/τ under the observed fair law satisfies

    |W_z| ≥ 2^s exp(−τ).                                                 (2)

At least one endpoint has the same bound with τ=ε. To prove this, the nonnegative posterior deficiency s ln 2−H(U|Z=z) has mean at most ε by (1), and bounds ln(2^s/|W_z|) from above. Fix any such z with τ<ln 2. For every prescribed nonzero binary mask a, at least (2 exp(−τ)−1)2^s suffixes u satisfy u,u⊕a∈W_z, by intersecting two translates in the binary cube. In particular there exists a single u∈W_z with

    #{j : u⊕e_j∈W_z} ≥ (2−exp(τ))s.                                   (3)

In fact for every j at most 2^s−|W_z| starts in W_z fail, and averaging these failures gives (3). Choose any full original word representing this one u at z. For each of the indicated j, a second original word in the same fiber agrees throughout the guard and at every other suffix site, with the j-th bit flipped. Subtracting these words yields signed return polynomials with the *same anchor* and respective suffix vectors ±e_j. They are linearly independent over the rationals. Any immutable contribution from the guard is the same for all words. In particular when h→0, nh→∞, choosing s=g=⌊1/(20h)⌋ gives both a guard and a rank of order 1/h in a single fiber. This addresses actual near-full posterior ambiguity without treating different singleton returns as independent binary choices.

At the original slow primes n=⌈log₂p⌉ and ord_p(x)>√p the same witnesses can be taken divisible by one marked minimal polynomial P when the original *log support* per site h₀=(ln|S_n|)/n tends to zero. The [full-width observed-atom lift](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities) gives a nontorsion unit α reducing to x. With u equal to the normalized fair peak exponent at x, its proof bounds the number of native endpoints in each modular fiber by exp[nK(1+w)e^(−2w)], w=(ln 2)ln p/(8nu), with an absolute K. Since 0<u≤h₀ and ln p/n is bounded below, the native full support has logarithm at most n(h₀+o(h₀)). Apply (1)–(3) in this native algebra with the same actual bits. Every resulting native fiber belongs to one modular fiber and all its differences vanish at α and x. In this application nh₀→∞ since the distinct powers and zero belong to the support.

Finally a code whose every collision candidate already has a singleton at the top has an exact size limit. If every two distinct binary words in a code of length n agree at the g positions immediately below their highest disagreement, or at every such position present, then

    |code| ≤ 2^⌈n/(g+1)⌉.                                                (4)

Read from highest to lowest. At every branching of the binary trie, all words through either child have identical next g bits: compare each word with any one through the other child. Each path has at most ⌈n/(g+1)⌉ branchings, giving (4) on suppressing single-child vertices. A code varying only at multiples of g+1 attains equality. Consequently the scale g≈1/h₀ cannot be improved by pigeonholing a code with this pairwise guarantee using only its size and |S_n|. This bound makes no assertion about what further field arithmetic can force. Allowing two occupied sites in an extreme interval gives a different conclusion at a logarithmically larger gap. [Two common extreme packets](sparse-returns-with-two-common-ends-in-the-original-binary-word.md)
