# A sparse return inside a dense layout of injective binary blocks

Let x be an invertible scalar in a field. Suppose a polynomial W(T) of degree D, constant term nonzero and exactly s nonzero coefficients, all ±1, satisfies W(x)=0. Among positions 0,…,N−1 let M be occupied and G=N−M vacant. Partition the occupied sites in any manner into blocks whose individual binary subset sums are all distinct. Give each occupied site an independent fair bit. Write V for the tuple of individual endpoints and Z for their sum, with shifts at the actual occupied positions. Put

    m = ceil(max(0,N−D−sG)/[s(s−1)+1]).

Then the fair law obeys

    H(V|Z) ≥ m 2^(1−s) ln 2,     Pr(optimal recovery of V from Z) ≤ (1−2^(−s))^m,
    Σ_i E₂(block i)−E₂(Z) ≥ m ln(1+2^(1−s)).

Indeed the full window admits max(0,N−D) translates of the support of W. Each vacant position excludes at most s translates. A greedy choice among the rest yields at least m disjoint supports, since the difference set of the s nonzero positions has size at most s(s−1)+1. The two binary patterns on each such support that differ by the signed coefficients of W have identical scalar sums. Their union has probability 2^(1−s). Give the decoder all bits outside the selected supports, the event indicators and the patterns whenever an event fails. Each successful event leaves a separate fair choice and these choices give different V because all component maps are injective. The indicators are independent. Averaging their conditional entropy and the maximum posterior probability gives the first two bounds.

For collision entropy, take the difference of two independent fair words. The probability of the zero difference is 2^(−M). On each chosen support also allow either orientation of the translated W. Each has probability 2^(−s) relative to zero there. All the permitted differences have zero scalar sum, hence its collision probability is at least 2^(−M)(1+2^(1−s))^m. Every block is injective, so the sum of its collision entropies is M ln 2.

If each occupied site is independently retained with probability θ and the mask is revealed, the same statements hold conditionally on the mask with m replaced by the number of fully retained chosen supports, a Binomial(m,θ^s) variable. The averaged Shannon loss is therefore at least m θ^s 2^(1−s)ln 2, the averaged maximum success probability at most (1−(θ/2)^s)^m, and the averaged conditional collision-entropy loss at least m θ^s ln(1+2^(1−s)). Independent random placement is handled by conditioning on the layout.

For a six-term signed relation of span D and total holes G≤(1/6−η)N this gives order-N loss in each entropy as soon as D=o(N), with constants uniform in D at fixed η>0. It is an obstruction to lossless decoding from a dense layout of individually injective blocks. It is compatible with positive binary entropy per physical site.
