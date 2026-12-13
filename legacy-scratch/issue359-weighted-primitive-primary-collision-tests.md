# Primitive primary mass as an entropy test with a modulus budget

Use the native unit α of degree d and log measure 0<H≤1, period scale X=⌈C(AQ+d/H)⌉, and absolute constants of “Many primitive residues of controlled size and their local ring lifts.” Let m≥1, beyond the point where relevant Q and X are positive, and set B_m=(m−1)H+d ln m. For each t∈[X,2X] with φ(t)>AQ discard every additive primary component of O/Φ_t(α)O in residue characteristic dividing t. Denote the remaining product by V_t, its log size by w_t, and omit factors of log size zero. The preceding theorem's proof, already after discarding the critical orders, gives

    W=Σ_t w_t≥c H X²,            0<w_t≤M=2XH+d ln2.                   (1)

Indeed the remaining characteristics give precisely the primitive mass of the rational norm |NΦ_t(α)|, since a residue root of Φ_t has multiplicative order equal to the prime-to-characteristic part of t. This interpretation holds in the power order: its finite quotient has cardinality |NΦ_t(α)| and the additive primary decomposition is a product decomposition as rings. All residue fields in V_t have order of the marked unit exactly t. The kernels of the maps O→V_t for distinct periods are pairwise comaximal.

Start with any deterministic observation of the native width-m word, with collision probability u. Let u_* denote native collision and let Δu=u−u_* be the probability of currently indistinguishable, natively different pairs. Write a_t for the probability that such a pair still agrees in V_t, conditional on this event when it is nonempty. If its signed difference has exactly s nonzero terms, the total w_t of its agreeing components is at most (m−1)H+d ln s by comaximality, multiplicativity of the index, and the archimedean norm estimate. In particular, with no assumptions about the conditional pair law,

    Σ_t w_t a_t ≤ B_m .                                                (2)

This also permits replacing B_m by the conditional mean of (m−1)H+d ln s. One new test pays for its actual modulus cost: at any λ≥0 for which Σ_t w_t exp(−λw_t)>B_m, some test with positive w_t has a_t<exp(−λw_t). Previously retained tests have a_t=1, hence any strict contracting test is new. This gives (2) a direct cost interpretation without a common upper estimate for all w_t.

There is also a simple worst-cost result. If the fields or rings already selected have total log size V, survivors have already spent V of their B_m agreement budget and only W−V total weight remains. When V<B_m<W, the weighted average over the unused tests is at most (B_m−V)/(W−V)≤B_m/W. If V=B_m, the next positive test is faithful; if V>B_m, the existing observation already has native collision. Thus for any integer r≥1 with rM<Q, a single CRT observation of log size ≤rM strictly below Q has

    u_r≤u_*+(u−u_*)(B_m/W)^r,                                         (3)

provided B_m<W and there are r positive tests; fewer tests suffice if the excess vanishes. An existing observation can be retained. For a total ring-size budget Q, an existing ring's log size must then be subtracted from Q. No distributional independence of the output coordinates enters this selection.

At m=⌈Q/ln2⌉, Q large, we have B_m≤C'(HQ+d ln(2Q))≤C''HX ln(2X), since X≥C max(Q,d/H). Consequently B_m/W≤C'''ln(2X)/X. The number of positive tests is at least W/M≫X. In the slow-source range with fixed A, H≪h, d/Q≪h/ln(2+1/h) and M/Q small, one may take r=⌊Q/(2M)⌋. More generally cap r by the number of tests, in which case observing them all is faithful if W>B_m. At the fixed original width this single eligible smaller-ring observation has collision entropy at least

    min(E_native, E_start+r[ln X−ln ln(2X)−O(1)])−ln2 .                (4)

Here E_start=−ln u, and r is charged against any retained observation as in (3). In particular, with empty initial observation the scale guaranteed before the native entropy cap is ≫_A (ln Q)/(H+d/Q) when H+d/Q tends to zero. The measured word still has original width m; the natural width of its test quotient may be smaller. The guarantee does not recover a linear fraction of Q in every possible degree and height range.

## Measuring the smaller ring at its own natural width

Assume 0<M≤Q/4. For an explicit unconditional conclusion start with the empty observation, put m₀=⌈Q/(2 ln2)⌉, and run (3) at this physical width with r=⌊Q/(2M)⌋. The initial CRT log size is at most Q/2. If all tests are used before r steps, they already distinguish all native outputs since W>B_{m₀}; this case also satisfies the entropy lower bound below. The selected product can now be refined to an eligible quotient U with Q−M≤ln|U|<Q. To see this, choose a maximal ideal q of one selected factor, with generated residue field of log size σ≤M. If no test was required, start instead with any one available such residue. A selected q-primary ideal I contains a power of q, and arbitrarily deep q-primary quotients surject onto O/I. As in the composition-length argument in the primitive-residue theorem, for every k≥0 there is an ideal I'⊆I increasing the local log size by exactly kσ: take a sufficiently deep q-power contained in I and a composition series of the image of I modulo that power. Refine just this local factor and leave all other primary components in the product. Choose k maximal keeping the total log size <Q. The new ring still has the same eligible residue fields and still observes all the preexisting test data. Its natural width m_U=⌈ln|U|/ln2⌉ is at least m₀ because Q−M≥Q/2.

Let E_m(α) be the entropy at m=⌈Q/ln2⌉. Subadditivity gives E_m(α)≤2 E_{m₀}(α): two independent signed blocks both returning to zero guarantee their concatenated word returns, and m≤2m₀. Extending a fair word from width m₀ to m_U can only increase collision entropy. Thus for sufficiently large Q the single smaller eligible ring above satisfies

    E_{m_U}(U) ≥ min{E_m(α)/2, r[ln X−ln ln(2X)−O(1)]}−ln2.            (5)

This is a natural-width conclusion. It recovers as much of the native entropy as the signed-norm tests certify. In a transfer from the original prime mark that native entropy would itself already be available up to the comparison error.

## Optimizing the tests at individual primary layers

Split each V_t into its local rings. Index their distinct maximal ideals by q, let σ_q=ln|O/q|, and let a_q be the length of that local factor. A fixed composition series gives nested quotient tests of every length j=1,…,a_q, costing jσ_q. For a given nonzero native difference, the matches in one tower form an initial segment. Its length times σ_q is a lower bound for that ideal's contribution to the norm. Thus the exact conditional budget, for quantities defined as above, is

    Σ_q σ_q Σ_{j=1}^{a_q} a_{q,j} ≤ B_m,                               (6)

where a_{q,j} is the conditional probability of agreement in the jth quotient. In fact, if the current observation already retains level i_q, the remaining right side is B_m−Σ i_qσ_q, and the sums on the left start at i_q+1. Any λ>0 for which

    Σ_q σ_q Σ_{b=1}^{a_q−i_q} exp(−λ b σ_q) > B_m−Σ_q i_q σ_q

forces an upgrade with conditional excess shrinkage <exp(−λ bσ_q) for incremental log cost bσ_q. Taking only the b whose upgrades fit the remaining ring budget preserves the same implication. Initially this dominates the whole-period sufficient test: each of its weights w_t exp(−λ w_t) is replaced by the same total raw weight, with individual costs jσ_q≤w_t. Integrality of the prime-size profile is the remaining arithmetic input. For example, a family of sufficiently many inexpensive distinct residue fields makes the displayed sum large even with only their first layers. The estimates do not assert that all sources supply such a family at a prescribed single dyad.

## How much the whole-period cost profile can certify

Let m=⌈Q/ln2⌉ and A≥1 be fixed. At a fixed source every sufficiently large t satisfies ln R_t≥Hφ(t)/2 by the global exceptional-order estimate (1) of “Only unit-circle conjugates contribute a linear exceptional-order count”. The critical imprimitive orders are also finite at a fixed source: ℓ−1≤d and each maximal-order prime over these finitely many ℓ contributes at most one critical index. Away from them the imprimitive log mass at one order is at most dΣ_{ℓ|t}lnℓ≤d ln t. Thus every retained t has w_t≥AHQ/3 for sufficiently large Q. As W≤O(HX²) and B_m≥(m−1)H, the condition Σw_t exp(−λw_t)>B_m forces λ≪_{α,A}ln Q/Q, matching the order supplied by (1)–(2).

The obstruction extends to moving sources with d≤C₀Q and 0<H≤1. Dobrowolski and the positive bounded-degree floor give H≥Q^{−o(1)}, hence X≤Q^{1+o(1)}. Let I_t denote the imprimitive log mass. Across noncritical orders in this dyad,

    Σ I_t ≪ d√X+HX+d ln(2dX).                                         (7)

For ℓ≤√X, summing the noncritical valuation bound costs O(d√X) by Chebyshev. If ℓ>√X and t=t₀ℓ^a is imprimitive, then t₀≤2√X, and a given maximal-order prime ideal contributes at most twice. Its noncritical log mass at each occurrence is at most ef lnℓ. The term f lnℓ is paid by NΦ_{t₀}(α), because the ideal divides that value. Summing once per ideal and using the bounded-period index estimate Σ_{j≤L}ln R_j ≤ d ln(2L)+(4L²−1)H/3 at L=⌊2√X⌋ costs O(d ln(2X)+HX). The remaining (e−1)f lnℓ sums to at most ln|disc K| over all prime ideals by the local different exponent bound ≥e−1, where ln|disc K|≤d ln d+2(d−1)H. A factor of two covers the two possible occurrences. This proves (7).

The global exceptional-order estimate with tolerance 1/2 has O(d) exceptions uniformly, since √d ln⁴(3d)/(ln ln(3d))³=O(d). There are O(d) critical orders in this dyad as well. Outside these two sets, w_t<AHQ/4 for a retained t implies I_t≥AHQ/4. By (7) the total number of exceptions to w_t≥AHQ/4, including both sets, is at most O(d)+Q^{1/2+o(1)}. This is o(B_m), because B_m≥(m−1)H=Q^{1−o(1)} and d≤B_m/ln m. At any fixed λ>0 each exceptional term w_t exp(−λw_t) is at most 1/(eλ). The other terms contribute at most W exp(−λAHQ/4)=o(B_m). Consequently

    Σ_t w_t exp(−λw_t)=o(B_m)                  (Q→∞, d≤C₀Q).           (8)

This excludes a fixed positive cost rate from the sufficient whole-period Laplace test with its uniform signed-norm budget. It does not bound the true entropy gain or the individual-layer profile (6). Even for (2) with the exact conditional mean of ln s, conditioning on an event of probability exp(−o(m)) leaves s=(1/2+o(1))m with conditional probability 1−o(1) by the binomial Chernoff bound. Thus d ln m retains its leading order in this situation.

## A positive cost rate for inexpensive degree-one observations

Keep A fixed, H≤1 and d≤C₀Q. Put B_K=max(2,ln(|disc K|d^d)). Given 0<η<1/2, choose K₀≥C(B_K+ln(2Q))/η with C sufficiently large (and Q sufficiently large depending on A,C₀). In the dyad [exp(K₀),2exp(K₀)] the trivial-extension case of Thorner–Zaman, including its exceptional-zero lower bound as in “A nearby smaller eligible prime field for a marked unit”, supplies ≫exp(K₀−C'B_K)/(d K₀) distinct rational primes with at least one degree-one reduction, after discarding residue degree ≥2. Discard all primes for which some degree-one reduction has order t with φ(t)≤AQ. Such t≤2(AQ)², and their characteristics divide the nonzero product of N(α^t−1) over these t. Its logarithm is O_A(HQ⁴+dQ²). Increasing C leaves at least exp((1−η/3)K₀)/K₀ distinct eligible primes, using one degree-one reduction at each.

A nonzero native signed difference at width m agrees at no more than B_m/K₀ of these primes. Conditional on any outstanding native distinction as in (2), a uniform choice of prime therefore preserves it with probability at most B_m exp(−(1−η/3)K₀)≤exp(−(1−η/2)K₀). Each log cost is at most K₀+ln2, so a test of actual cost w≤K₀+ln2 contracts the excess by at least the factor exp(−(1−η)w) in the sense of an upper bound on the remaining excess. This also holds after previous successful tests. The result uses one pool of degree-one primes and does not require their primitive orders to lie in the particular dyad in (1). When B_K=o(Q), one can take fixed η and K₀=o(Q), apply this construction within a smaller-ring budget, and refine a previously chosen primary factor for natural-width padding as above. If native agreement has already been reached there is no gain. This is recovery of existing native entropy by a smaller modulus, not a lower bound for the native word.
