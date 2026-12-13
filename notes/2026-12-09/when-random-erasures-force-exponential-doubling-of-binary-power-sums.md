# When random erasures force exponential doubling of binary power sums

Fix a nonzero algebraic integer \(\alpha\). Independently retain each of its first \(n\) power sites with probability \(0<\theta<1\), forming \(J_n\). Write \(S_J\) for the set of binary sums at the retained sites. For an integer \(k\ge1\), \(kS_J\) uses the digits \(0,\ldots,k\). Logarithms are natural.

## Fixed sources without unit-circle conjugates

Suppose no conjugate of \(\alpha\) has modulus one. Write \(d=\deg\alpha\), \(r_\sigma=|\sigma\alpha|\) and \(H=\sum_\sigma\ln^+r_\sigma>0\), counting conjugates individually. Choose an integer \(g\ge1\) with
\[
               2^d e^{-gH}\prod_\sigma |1-r_\sigma|^{-1}<1 .
\]
Almost surely,
\[
 \liminf_{n\to\infty}\frac1n\ln\frac{|2S_{J_n}|}{|S_{J_n}|}
 \ \ge\ \frac{\theta(1-\theta)^{2g}}{2g+1}\ln(3/2)>0.           \tag{1}
\]
At each \(n\) the probability of falling below any fixed smaller coefficient is exponentially small in \(n\). The same probability bound holds for a uniform mask of exactly \(\lfloor\theta n\rfloor\) sites.

Split the word at every run of at least \(g\) consecutive erased sites. For each of the two digit alphabets the distinct endpoints on the resulting blocks combine injectively. To see this, suppose two tuples have the same total and take their last block with different endpoints. It cannot be the first block. Normalize its difference by its starting power to obtain a polynomial \(W\) with coefficients of magnitude at most two and \(W(\alpha)\ne0\). At a conjugate of modulus \(r>1\), equality of the totals and the preceding gap bound \(|W(\sigma\alpha)|\) by \(2r^{-g}/(r-1)\), using every earlier site in the geometric series. At \(r<1\) the terms of the current block alone give \(2/(1-r)\). These upper bounds make the absolute norm of the nonzero algebraic integer \(W(\alpha)\) less than one. Consequently the full doubling ratio is the product of the individual ratios. This adapts the deterministic gap proof to the ternary alphabet. [Separation of consecutive power blocks](how-much-spacing-separates-actual-consecutive-binary-blocks.md)

In disjoint cells of \(2g+1\) consecutive sites, the event that only the center is retained has probability \(\theta(1-\theta)^{2g}\). It isolates one singleton block, contributing a factor \(3/2\). All other block ratios are at least one. The law of large numbers and the binomial lower tail prove (1) and its probability bound. Conditioning on the specified mask size costs at most \(O_\theta(\sqrt n)\) in a failure probability.

For example, at every real Pisot number \(1<\beta<2\) the full unthinned ratio stays bounded. The binary sums extend from zero to \((\beta^n-1)/(\beta-1)\) with successive gaps at most one. Indeed adjoining the next translate leaves a possible gap between the two ranges of at most \(\beta^n-(\beta^n-1)/(\beta-1)\le1\). The ternary sums number \(O_\beta(\beta^n)\), since their other embeddings stay bounded and the expanding coordinate has length \(O_\beta(\beta^n)\); unit boxes of sufficiently small diameter each contain at most one algebraic integer by the norm. Thus positive exponential doubling following erasure holds at the same source for every fixed \(\theta<1\).

## A finite test at a Salem source

Let \(\beta>1\) be a fixed Salem number and set \(H=\ln\beta\). For every fixed \(k\),
\[
 s_\theta(k)=\lim_{n\to\infty}n^{-1}\ln|kS_{J_n}|
             =\inf_{b\ge1} b^{-1}\mathbb E\ln|kS_{J_b}|           \tag{2}
\]
almost surely. Indeed the expectations are subadditive by the physical block split. Changing a single retention bit changes the logarithm by at most \(\ln(k+1)\), so bounded differences give exponentially small deviations on the linear scale. This also gives convergence in probability with exponentially small tails at each fixed tolerance for the fixed-size mask, by the same conditioning.

The rates satisfy
\[
 \sup_{k\ge1}s_\theta(k)=H,\qquad
 s_\theta(2)>s_\theta(1)\quad\Longleftrightarrow\quad
 \exists b\ge1:\ \frac{\mathbb E\ln|S_{J_b}|}{b}<H.              \tag{3}
\]
For the upper bound, all digit sums at fixed \(k\) have expanding coordinate of size \(O_{\beta,k}(\beta^n)\), bounded contracting coordinate, and neutral coordinates of size \(O_k(n)\). Counting small boxes by the integer norm gives \(|kS_{J_n}|\le C_{\beta,k}\beta^n n^{d-2}\) for every mask. For the reverse bound choose a large integer \(L\) and \(a=\lceil\sqrt L\rceil<L\). In each complete physical \(L\)-block select one site from its first \(a\) sites if possible. The fraction of successful blocks tends to \(1-(1-\theta)^a\). Successive selected exponents differ by at least \(L-a\). For \(k=\lfloor\beta^{L-a}\rfloor-1\), digits through \(k\) on these sites are injective: at the largest differing site the total absolute contribution of all preceding terms is strictly smaller than its power, by the finite geometric series. Thus \(s_\theta(k)\ge[1-(1-\theta)^a]\ln(k+1)/L\). Let \(L\) tend to infinity after applying (2) at each fixed \(k\).

For any finite set \(A\), Plünnecke's inequality gives \(|kA|\le |A|(|2A|/|A|)^k\). Applying it to each physical binary set \(A=S_{J_n}\) gives \(s_\theta(k)-s_\theta(1)\le k[s_\theta(2)-s_\theta(1)]\). Together with the supremum and (2) this proves (3). The right side can be checked using the minimal polynomial and the finite mask probabilities. Establishing that a passing width exists for every fixed density at an arbitrary Salem source remains open here.

For \(1<\beta<2\), the criterion gives positive exponential doubling throughout an interval extending strictly above \(\theta=H/\ln 2\). The full binary algebraic count \(O_\beta(\beta^n n^{d-2})<2^n\) at large \(n\) gives a signed return of some fixed width \(l\) and weight \(w\). When its support occurs inside an \(l\)-block, one pair of orientations on those \(w\) sites agrees, irrespective of the remaining digits. Therefore
\[
 s_\theta(1)\le\frac{\mathbb E\ln|S_{J_l}|}{l}
 \le\theta\ln2+\frac{\theta^w}{l}\ln(1-2^{-w}).                 \tag{4}
\]
This is strictly below \(H\) for \(0<\theta\le H/\ln2\) and, by continuity, for some larger \(\theta\). Both the extension and the positive doubling coefficient depend on the source. The proof of (3) uses only the expanding real conjugate and the polynomial prefactor in the full count, so it also applies to a real Pisot source.

At either kind of source with \(M(\alpha)<2\), both observed support sizes agree with their prime reductions simultaneously on every mask at \(n=\lceil\log_2p\rceil\), for every sufficiently large marked prime. In fact a difference polynomial for either digit alphabet has coefficients of magnitude at most two. A nonzero native value has absolute norm at most \((2n)^d M(\alpha)^{n-1}<p\), so it cannot vanish at a marked prime. The constants here are for one fixed source.

## Rare blocks and the number of neutral conjugates

Let \(u=d-2>0\) at a Salem source. There is a stronger finite test with a negative moment:
\[
 s_\theta(2)>s_\theta(1)
 \quad\Longleftrightarrow\quad
 \exists b\ge1:\quad
 -\frac{u}{b}\ln\mathbb E |S_{J_b}|^{-1/u}<H .                    \tag{5}
\]
In particular for \(0<H<\ln2\), doubling is positive at every density up to and including
\[
              \theta_*=\frac{1-e^{-H/u}}{1-2^{-1/u}},
\]
and on an open interval beyond \(\theta_*\) depending on the source. Strict concavity of \(1-e^{-z/u}\) gives \(\theta_*>H/\ln2\). The exponent \(u\) in (5) pays for every neutral coordinate in the native count.

Write \(P\) for the Bernoulli law on masks of length \(b\), \(U=\ln|S_{J_b}|\), and put \(dQ=e^{-U/u}\,dP/\mathbb E_P e^{-U/u}\). If the right side of (5) holds, there is a positive margin in
\[
              \mathbb E_Q U+u D(Q\|P)
                 =-u\ln\mathbb E_P e^{-U/u}<bH .
\]
Group \(m\) consecutive \(b\)-blocks into a length-\(g=mb\) block. Declare it selected if both its mean \(U\) and its mean \(\ln(dQ/dP)\) are at most their \(Q\)-expectations plus \(\epsilon\). Under \(Q^{\otimes m}\) its probability tends to one by the law of large numbers. Under the actual law its selection probability \(q\) is therefore at least \(\tfrac12 e^{-m(D(Q\|P)+\epsilon)}\) for all sufficiently large fixed \(m\). A selected block has log support at most \(m(\mathbb E_Q U+\epsilon)\).

Between successive selected blocks the intervening physical length is \(L=g(G-1)\), where \(G\) is geometric with success probability \(q\), supported on the positive integers. Selection is independent on disjoint length-\(g\) blocks. Even with every intervening digit available the log support costs at most \(HL+u\ln(1+L)+C_\beta\), by the embedding count used in (3). Compared with \(H\) times the entire cycle length \(L+g\), the mean saving is at least
\[
        Hg-m(\mathbb E_Q U+\epsilon)-C_\beta-u\ln(1+g/q).
\]
Here Jensen's inequality bounds the expected logarithmic cost. The last logarithm is at most \(m(D(Q\|P)+\epsilon)+O(\ln(2g))\). Choose \(\epsilon\) small relative to the margin, then \(m\) sufficiently large; the mean saving is strictly positive. Summing to the successive selection times and dividing by their physical lengths gives \(s_\theta(1)<H\), by the strong law for the independent geometric lengths and (2) along that subsequence. The reverse implication in (5) follows from (3) and Jensen's inequality.

At \(b=1\) the test reads \(-u\ln(1-\theta+\theta 2^{-1/u})<H\), giving every \(\theta<\theta_*\). At equality, use the width \(l\) of the return in (4). Always \(|S_{J_l}|\le2^{|J_l|}\), strictly on the positive-probability event that all its return sites are retained. Thus
\[
 \mathbb E |S_{J_l}|^{-1/u}>
       \mathbb E\,2^{-|J_l|/u}=(1-\theta+\theta 2^{-1/u})^l .
\]
This gives a strict finite test at \(\theta_*\) and, by continuity, just above it.

The same test restricts how the rate could reach \(H\) at a higher density. Suppose \(s_{\theta_0}(1)=H\) for some \(0<\theta_0<1\). For every \(0<\theta<1\),
\[
 0\le H-s_\theta(1)
 \le u\left[\theta\ln\frac{\theta}{\theta_0}
              +(1-\theta)\ln\frac{1-\theta}{1-\theta_0}\right].       \tag{6}
\]
Indeed the failure of (5) at \(\theta_0\) gives \(bH\le-u\ln\mathbb E_{\theta_0}e^{-U/u}\) at every width. Under the Bernoulli mask law at \(\theta\), apply Jensen's inequality to the exponential after changing measure from \(\theta_0\). This bounds the right side above by \(\mathbb E_\theta U+ubD(\operatorname{Bern}(\theta)\Vert\operatorname{Bern}(\theta_0))\). Divide by \(b\) and take the infimum in (2). Monotone coupling and the native upper bound give \(s_\theta(1)=H\) for every \(\theta\ge\theta_0\). On the other side, (6) bounds the deficit by \(u(\theta-\theta_0)^2/[2\theta_0(1-\theta_0)]+O_{\theta_0,u}(|\theta-\theta_0|^3)\). The existence of such an interior saturation density for a Salem number remains undecided by these estimates.
