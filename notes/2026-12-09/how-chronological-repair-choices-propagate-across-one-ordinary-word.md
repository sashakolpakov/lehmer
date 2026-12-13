# How chronological repairs depend on earlier choices in one ordinary word

Write \(S_i=\{\sum_{j<i}b_j y^j:b_j\in\{0,1\}\}\), \(D_i=S_i-S_i\), and let \(c_n\) be the probability that two independent fair words have equal endpoints. These constructions work in a prime field or at an algebraic base. The following test recovers exponential decay of the ordinary collision probability using only the supports \(D_i\).

## A backwards process on the difference sets

Start at \(x_n=0\). At step \(i\), offer the four ordered bit pairs \((b,b')\) with digit \(\delta=b-b'\). Keep the pairs with \(x_i-\delta y^{i-1}\in D_{i-1}\), choose one of those pairs uniformly, and use that difference as the next residual \(x_{i-1}=x_i-\delta y^{i-1}\). There is always an available pair. Call this law \(Q\). Let \(q_i\) be the fraction of the four pairs available at this step and let \(M\) count the steps with \(q_i<1\). Then for every \(\eta>0\),
\[
  4^{-\eta n}Q(M\le\eta n)
       \ \le\ c_n=\mathbb E_Q\prod_{i=1}^n q_i
       \ \le\ Q(M\le\eta n)+(3/4)^{\eta n}.                         \tag{1}
\]
Indeed each colliding ordered word pair is a path of this process ending at \(x_0=0\), and conversely. Its unconditional probability under the original independent fair pairs equals its probability under \(Q\) times \(\prod_i q_i\). When a step loses a choice, \(1/4\le q_i\le3/4\). This proves both inequalities.

For a family of marks, uniform exponential collision decay is consequently equivalent to the existence of fixed \(\eta,\delta>0\) such that \(Q(M\le\eta n)\le e^{-\delta n}\) for all large widths in the family. In the forward implication, given \(c_n\le e^{-cn}\), take \(\eta<c/\ln4\). All four labels are available exactly when \(x_i,x_i+y^{i-1},x_i-y^{i-1}\) all lie in the preceding difference set. The required estimate is on paths sampled with the specified sequential law, so it concerns which residuals are actually visited together.

An estimate required on *every* path would already fail at \(y=\phi=(1+\sqrt5)/2\). Along the path keeping the residual zero, all four labels are available from \(i=3\) onwards, since \(\phi^{i-1}=\phi^{i-2}+\phi^{i-3}\). This path of residuals has probability \(2^{-(n-2)}\) for \(n\ge2\). As verified below, ordinary support grows exponentially here. The initial two powers on every other admissible reduction of \(\phi\) give the same path when equality partitions lift.

## The exact joint moment of forced bits

For a single fair word, expose the bits in decreasing order while keeping its endpoint fixed. At a position count a forced bit if the other choice cannot be completed by any earlier bits to that same endpoint. Write \(U\) for the number of forced bits. On every nonempty fiber \(F_x\) one has
\[
       \mathbb E[2^U\,1_{F_x}]=1,\qquad
       \mathbb E[2^U]=|S_n|,\qquad
       \mathbb E[2^{U(B)}\mid X(B)=X(B')]=1/c_n.                     \tag{2}
\]
The first formula sums the probabilities of leaves in the tree on the specified fiber which splits mass equally when both choices occur and preserves mass when a bit is forced. For a leaf the mass is \(2^{-(n-U)}\). Summing over endpoints proves the second formula. Multiplying each fiber's first identity by its unconditional probability and adding proves the third. The sitewise variables in (2) can have exponentially significant dependence, even at a single positive expanding algebraic base.

In fact at the golden ratio every *minimal* signed representation of \(\phi^i\) on the earlier sites has only positive terms and has lags
\[
                        1,3,\ldots,2k-1,2k,\qquad 2k\le i.           \tag{3}
\]
Here minimal means that the terms give a relation with the anchor having no nonempty proper vanishing subsum. Normalize by \(\phi^i\). The first lag must be used with positive sign, as the finite tail from lag 2 onwards has absolute sum less than 1. The remaining target is \(\phi^{-2}\). The coefficient at lag 2 cannot be negative: that would leave \(2\phi^{-2}\) to the later terms, whose combined absolute value is less than \(\phi^{-1}<2\phi^{-2}\). A positive coefficient ends the expansion by minimality. A zero skips that lag and gives precisely the same problem scaled by \(\phi^{-2}\). Each listed positive expansion has no proper vanishing subsum with or without its anchor.

Given the fair bit at position \(i\), the status of every earlier bit as equal or opposite to it is independently fair. A flip at \(i\) is possible exactly when all sites of some (3) are opposite to the anchor. For the smallest successful \(k\), the odd lags through \(2k-1\) must be opposite, the first \(k-1\) even lags must agree, and lag \(2k\) must be opposite. Consequently the probability of a forced bit at \(i\) is \(1-\sum_{k=1}^{\lfloor i/2\rfloor}4^{-k}\), tending to \(2/3\). Multiplication of the individual moments would give exponential rate \(\ln(5/3)\) in (2). The exact joint rate is \(\ln\phi<\ln(5/3)\).

To verify the joint rate, the sums lie in a real interval of length \(O(\phi^n)\). The other conjugate has modulus \(1/\phi\), so the conjugate of every difference is bounded by \(1/(1-\phi^{-1})\). The integer norm therefore separates distinct real sums by at least \(1-\phi^{-1}\). Conversely the sorted real sums have gaps at most one: the first two are 0 and 1, and adjoining the translate by \(\phi^i\) leaves a gap of at most one between the ranges since \(\sum_{j<i}\phi^j\ge\phi^i-1\). Thus \(|S_n|=\Theta(\phi^n)\). For collision decay one can independently take every other site: because \(\phi^2>2\), their sums are all distinct, and adding the remaining independent bits cannot increase the maximum point probability. Hence \(c_n\le2^{-\lceil n/2\rceil}\).

For primes \(p\) admitting a reduction \(y\) of \(\phi\), every native signed difference of width \(n=\lfloor\log_2p\rfloor\) has absolute norm at most \(n^2\phi^{n-1}<p\) for all sufficiently large \(p\). A nonzero such difference cannot reduce to zero, so the entire fiber calculation (2)–(3) carries over at that width. The equivalence (1) leaves open a uniform lower-tail bound for original high-order multipliers.
