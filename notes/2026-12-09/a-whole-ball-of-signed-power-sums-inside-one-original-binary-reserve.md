# A whole ball of signed power sums inside one original binary reserve

Let 1,x,…,x^{n−1} be powers in a field, x≠0. Let b be the maximum size of a set of power sites with distinct binary subset sums. Suppose n/b→∞. There is a deterministic partition containing a set P of at least n/3 target sites and M≍n/b disjoint reserves R₁,…,R_M, each of size O(b). Unused sites may be discarded. For independent fair bits U on the reserves put Y=∑_{j∈R}U_jxʲ, where R is their union, and let S_R denote their ordinary binary sumset. With probability at least 1−exp(−cM) there is a set I⊂P with |P∖I|≤n exp(−cM) such that

    Y + {∑_{h=1}^t σ_h x^{i_h} : 0≤t≤⌊M/2⌋, i_h∈I, σ_h∈{−1,1}} ⊂ S_R.   (1)

The same center Y works for all signs and repetitions. Each letter uses one reserve and the reserves used for distinct letters are disjoint. One may forbid any ⌊M/8⌋ further reserve sites after choosing the word and requests. In any extension of U to the targets, an arbitrary set of at most M/2 flips on I can thus be made while preserving the full original endpoint and all other target bits. If M/ln n→∞, the stated event has I=P for all sufficiently large n.

Suppose also that x is complex nontorsion, or that x∈𝔽ₚ×, ordₚ(x)≥n and n≤C ln p. Then one can require that for every assigned request the fewest flips on its assigned reserve realizing its difference from the original reserve word exceed

    k = ⌊c_C (ln M / ln ln(3M))^{1/4}⌋.                                   (2)

A smallest such set has no nonempty vanishing subsum with its actual signs. In characteristic zero c_C is absolute. This applies at the original prime width and order >√p. The earlier private-erasure count gives signed representations without a common fair orientation. The preceding matching theorem allocates disjoint sets to predetermined requests at scale n/H, with H the full Shannon entropy. In (1) the requests may depend on the fair word and the scale is n/b. [Circuit counts](../../solved-conjectures/research/lehmer-mahler-measure/how-many-minimal-signed-relations-small-dissociation-forces.md) · [Earlier disjoint bit matchings, (9)](../../solved-conjectures/research/lehmer-mahler-measure/how-slow-binary-growth-can-pass-every-local-independence-test.md#disjoint-ways-to-change-prescribed-bits-while-keeping-the-endpoint)

## Information about each target in a sampled reserve

Put f(J)=H(∑_{j∈J}U_jxʲ) and F(J)=𝔼f(J∩T) for an independent Bernoulli θ mask T. Both functions are shift invariant and submodular. A marginal of f is the mutual information of the added bit with the enlarged endpoint, and independent convolution decreases this information. Averaging with the same mask proves submodularity for F. If i is any prescribed site and J is a θ-sample of the other sites, then

    𝔼_J[f(J∪{i})−f(J)] ≤ 2F([0,n))/(nθ)
                         ≤ (2b/(nθ))[1+ln(1+nθ/b)].                       (3)

For the first bound expose the sites in order a,…,n−1,a−1,…,0. All prefixes are intervals. If f_l is the value of F on an interval of length l, g_l=f_{l+1}−f_l decreases by submodularity. The sum of the charges to site i over all starts a is f_{i+1}+(n−1−i)g_{n−i−1}≤2f_n. Each charge is at least the marginal on removing i from the full interval, which equals θ times the left side of (3). For the second inequality the lexicographically least representatives of endpoints on J can shatter only dissociated masks. Sauer's bound gives ln|S_J|≤b[1+ln(1+|J|/b)], including |J|≤b. Take expectations by Jensen. [Interval ordering and sampled marginals, (7)–(9)](../../solved-conjectures/research/lehmer-mahler-measure/how-slow-binary-growth-can-pass-every-local-independence-test.md#disjoint-ways-to-change-prescribed-bits-while-keeping-the-endpoint)

Fix J and draw its binary endpoint Z. For a=xⁱ, if Z+a∉S_J and the added bit is one, the observed endpoint determines that bit. If Z−a∉S_J and the added bit is zero it is also determined. Losing ln 2 of conditional entropy on either pinned outcome gives

    Pr(Z+a∉S_J or Z−a∉S_J) ≤ 2[f(J∪{i})−f(J)]/ln 2.                     (4)

Thus both differences are available from one fair word with high probability.

## One partition for all targets

Take A=2^{20}, M=⌊n/(2Ab)⌋ and θ=1/(2M). Independently put each site in P with probability 1/2, or in each of M colors with probability θ. Draw the original reserve bits independently. Conditional on site i being a target, each color among all other sites has the mask law of (3). Since Ab≤nθ≤2Ab eventually, (3)–(4) bound the probability that either sign fails for one color by 4[1+ln(1+2A)]/(A ln 2)<2^{−12}.

Record, for each site j and color, whether it offers a positive or negative flip, according to the sign 1−2U_j. Failure of a color is decreasing in its oriented indicators, since additional available flips preserve every attainable difference. At one original site at most one oriented indicator is one, and these categorical indicators are negatively associated: for increasing functions on disjoint sets of indicators, their deviations from their respective values at zero cannot both be positive. Independent sites preserve the covariance inequality by successive conditioning. It applies also to two decreasing functions by negation. Products of the nonnegative failure indicators are decreasing, hence any j specified colors fail together with probability at most 2^{−12j}. The probability that at least M/8 colors fail is at most 2^M 2^{−12M/8}.

For (2) also call a color short for i if some available difference equal to ±xⁱ uses at most k flips. A shortest representation of a nonzero target has no vanishing subsum. The number of such nondegenerate signed representations on j sites is at most exp(C' j⁵ln(2j)) under the stated arithmetic hypotheses, uniformly in i and n. Each representation requires its j sites and their specified orientations in this color, of probability (θ/2)ʲ. Choose c_C small so the count, including both target signs, is at most M^{j/2} at 1≤j≤k. The shortness probability is O(M^{−1/2})<2^{−12} eventually. Shortness is increasing in its oriented indicators. Negative association and the same union bound show that at least M/8 short colors occur with probability ≤2^{−M/2}. [Uniform prescribed-target bound, (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

Summing the preceding failure probabilities over i, the expected number of targets failing either count is at most 2n 2^{−M/2}. By Markov, except with probability exp(−c₁M) over joint labels and words, there are ≤n exp(−c₁M) such targets for small c₁>0. The probability of |P|<n/3 is exp(−Ω(n)). Thus one can fix labels with |P|≥n/3 for which the conditional exceptional word probability is at most exp(−cM), decreasing c. Let I consist of the successful targets. Discard every color larger than 8n/M, retaining its index as an empty reserve. Fewer than M/8 colors are discarded; all retained sizes are O(b). The asserted success on retained bits is implied by the original full-word event, hence has the same probability lower bound.

For each i∈I at least 5M/8 colors remain good for both signs, and free of short representations when required. Further forbidden sites remove at most M/8 more colors. For a list of at most ⌊M/2⌋ letters choose unused valid colors greedily, allowing repeated indices. Each difference is made by flipping bits from their original values on its own reserve. Summing gives (1). Choosing the opposite changes to prescribed target flips preserves the full endpoint.

The number of signed requests encoded in (1) is at most (2n+1)^{⌊M/2⌋}. This common binary realization and its weight restriction leave the uniform positive lower bound for b/n open.

## How many minimal representations a typical signing contains

Draw fair bits U on all n sites. Under (2)'s arithmetic hypotheses, for each fixed i the following holds with probability at least 1−exp(−cM) over these signs alone. After deleting any set F of at most ⌊M/8⌋ sites other than i and choosing either sign σ, some integer k<j≤⌊8n/M⌋ satisfies

    #{B⊂[0,n)∖(F∪{i}): |B|=j, ∑_{h∈B}(1−2U_h)xʰ=σxⁱ,
                   with no nonempty vanishing subsum} ≥ (M/8)ʲ.            (5)

Both F and σ may depend on the entire signing. Without the arithmetic hypotheses take k=0. With failure probability exp(−c'M) the same signing works for all but n exp(−c'M) targets. For all but this many sites in the middle half one can obtain (5) separately on the earlier sites alone and on the later sites alone, using M=⌊n/(9Ab)⌋. Each prefix ending at such an i and suffix beginning there has length at least n/4 and rank at most b. Applying (3) on this interval at θ=1/(2M) gives the same small failure probability: its sampled mean divided by b is at least A, and [1+ln(1+z)]/z decreases in z. The maximum allowed color size is still at most 8n/M. Sum the failure probabilities over both directions and all these targets, then use Markov.

For (5) fix i as a target and give all other sites fresh random labels with the original color probabilities. On the joint good event for this i, after any F as above at least M/2 colors contain a representation of σxⁱ in the weight range of (5). Take a least-weight representation on each good color; it has no vanishing subsum. This event has joint probability at least 1−2 exp(−c₀M) before any choices of F and σ.

For a fixed failing signing select one witnessing F and σ deterministically. Conditional on the signing, any candidate support of size j survives in a given color with probability θʲ. The probability this color contains a representation in the required weight range is therefore at most ∑_{j≥1}(Mθ/8)ʲ=1/15. Its presence is increasing in that color's site indicators even with the signing frozen. Negative association bounds the chance that M/2 colors have a representation by 2^M(1/15)^{M/2}. Thus every failing signing makes the joint good event this unlikely. Comparing with its unconditional probability proves the stated exp(−cM) bound. Summation over targets and Markov give the common-signing assertion.
