# How many initial bits can be switched independently at a fair prime endpoint

Let \(x\ne0\) in \(\mathbb F_p\). For iid fair bits \(A_i\), write \(X_n=\sum_{i<n}A_ix^i\), \(h_n(x)=H(X_n)\), and \(E_n(x)=-\ln\sum_y\Pr(X_n=y)^2\). All entropies use natural logarithms. At a sampled endpoint we ask how many initial bits can be freely prescribed **together**, keeping the other initial bits fixed. We also count switches that preserve the ordinary fair measure exactly. The bounds hold at every prime, without a restriction on multiplicative order or on width.

## Independent choices inside the actual fiber

Fix \(1\le k\le n\), set \(z=x^k\), \(m=\lfloor n/k\rfloor\), and give lane \(r\) the sites \(r+kj<n\) of length \(m_r\in\{m,m+1\}\). Write \(g_j(z)=h_{j+1}(z)-h_j(z)\), \(h_0=0\). Given a lane endpoint \(Y_r\), let \(D_r\) indicate that its first bit is forced on its complete fiber. The \(D_r\) are independent Bernoulli variables, with parameters
\[
     d_r\le g_{m_r-1}(z)/\ln2 .
\]
At the actual endpoint \(X_n\) an axis-parallel subcube of the first \(k\) bits, containing the sampled prefix, has dimension at least \(k-\sum_rD_r\). Each free choice is realized by changing only its own lane. In particular if \(C_{n,k}\) is the set of endpoints allowing all \(2^k\) initial words, then
\[
 \Pr(X_n\in C_{n,k})\ge\prod_r(1-d_r),\qquad
 |C_{n,k}|\ge e^{E_n(x)}\prod_r(1-d_r)^2.                         \tag{1}
\]
The second conclusion uses Cauchy–Schwarz for the actual endpoint probabilities.

Indeed multiplication by \(z\) is invertible, so the first bit and its lane endpoint have mutual information \(g_{m_r-1}(z)\). The conditional entropy deficit of a forced bit is \(\ln2\), and the deficit is nonnegative at all other endpoints. At any unforced lane endpoint both bit values are realizable. These realizations may be combined independently within the same global fiber.

For a stronger conclusion, split each lane fiber by its first bit. Pair up the smaller side injectively with words on the larger side, and leave the surplus fixed. Each resulting involution preserves its endpoint and uniform word measure. The \(k\) involutions on the full tape commute because their sites are disjoint. Their orbit at the sampled tape has \(2^{k-\sum_r J_r}\) different words, where the independent Bernoulli variables \(J_r\) indicate that the sampled lane word was left unpaired. Given the orbit, the active prefix bits are independent fair coins and all other initial bits are fixed. This is also true given the orbit and the global endpoint, since the latter is determined by the orbit.

If \(\psi(t)=\ln2-h_2((1+t)/2)\), \(0\le t\le1\), with \(h_2\) the binary entropy, their parameters obey
\[
 j_r=\Pr(J_r=1)
   =\|\mathcal L(Y_r\mid A_r=0)-\mathcal L(Y_r\mid A_r=1)\|_{\rm TV}
   \le\psi^{-1}(g_{m_r-1}(z))\le\sqrt{2g_{m_r-1}(z)}.                \tag{2}
\]
In fact \(j_r\) is the expectation of the absolute conditional bit bias \(|2\Pr(A_r=1\mid Y_r)-1|\). Its image under the convex function \(\psi\) has mean \(g_{m_r-1}\), and \(\psi(t)\ge t^2/2\). In particular the common mass of the \(2^k\) conditional endpoint laws satisfies
\[
 \sum_y\min_{a\in\{0,1\}^k}\Pr(X_n=y\mid A_{<k}=a)\ge\prod_r(1-j_r).
\]
Each orbit with all lanes paired contributes its entire probability to this lower bound and has one fair representative of every initial string.

## The measured entropy at the original mark

Both the Shannon and the ordinary fair collision measurement bound every lane information gain. Specifically
\[
       g_{m_r-1}(z)\le u=\min\{\ln2,h_n(x)/m\},
       \qquad h_n(x)\le2E_n(x).                                     \tag{3}
\]
The gains \(g_i(z)\) decrease, since appending an independent digit can only lose information about the original first bit. Thus \(g_{m_r-1}\le h_{m_r}(z)/m_r\). Conditioning on all other lanes gives \(h_{m_r}(z)\le h_n(x)\). For the final inequality, the binary-fiber concentration theorem applied to \(F=-\ln\Pr(X_n=X_n^{\rm obs})\) gives \(\ln\mathbb E e^{\lambda F}\le\lambda h_n/(1-\lambda)\) for \(-1\le\lambda<1\). At \(\lambda=-1\) the left side equals \(-E_n\). [Single-bit entropy increments](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md) · [Concentration on a binary fiber](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md#concentration-on-a-binary-fiber) · [Earlier full-prefix existence by one signed return on a lane](when-one-binary-endpoint-realizes-every-initial-bit-string.md)

For example, under only \(kE_n(x)/n\to0\) one has \(u\le2E_n(x)/m=o(1)\). A proportion \(1-o(1)\) of all \(k\) bits can be changed independently at a typical fair endpoint, including by the measure-preserving involutions. More explicitly, the probability of losing at least \(t k\) coordinates is at most \(\exp[-kD_{\rm bin}(t\|a)]\) for \(a<t<1\), with \(a=u/\ln2\) for feasibility and \(a=\psi^{-1}(u)\) for fair involutions. Here \(D_{\rm bin}\) is binary relative entropy. This follows by the exponential moment bound for independent, possibly different, Bernoulli probabilities. Conversely, if a proportion at least \(\delta>0\) of ordinary fair tapes lack even a feasible subcube of dimension \((1-\epsilon)k\) containing their sampled prefix, then the expected number of forced lanes is at least \(\delta\epsilon k\). Consequently \(E_n(x)\ge(\delta\epsilon\ln2/2)\lfloor n/k\rfloor\) at every mark. An obstruction of this frequency to fair paired orbits gives \(E_n(x)\ge\tfrac12\psi(\delta\epsilon)\lfloor n/k\rfloor\), by (2). Neither conclusion requires lifting the prime partition.

For full flexibility, (1) gives the probability \((1-u/\ln2)^k\) as a lower bound whenever \(u<\ln2\). In particular at \(h_n(x)/n=v\to0\), \(k=o(\sqrt{1/v})\) yields all bits free with probability tending to one. When \(kv=o(1)\), even if \(k^2v\) is large, that probability is at least \(\exp[-(1+o(1))k h_n/(m\ln2)]\). The inverse scale for recovering almost every initial bit under the sole collision measurement is \(n/E_n(x)\); (3) does not require replacing it by the reciprocal of a larger bound on full Shannon entropy.

## When can the first bit of the observed word first be changed?

Along one infinite ordinary fair tape define \(\tau\) as the least width at which the first bit can be reversed by a word with the same endpoint. This is a stopping time. Once a matching word exists, appending the observed suffix works at every later width. The single-bit inequality gives at every positive integer \(M\)
\[
      \mathbb E\min(\tau-1,M)=\sum_{i=1}^M\Pr(\tau>i)
       \le h_M(x)/\ln2,\qquad \mathbb E\tau\le 1+\log_2p.           \tag{4}
\]
In particular the stopping time is finite almost surely. For \(x=2\) and odd \(p\), (4) is exact in its truncated form at \(M=\lceil\log_2p\rceil\). The word is uniform on the integers in \([0,2^M)\). Before this width every endpoint is unique. At width \(M\) each fiber is a singleton or consists of two integers differing by the odd number \(p\); the latter have opposite initial bits with equal weights. Thus \(\Pr(\tau>M)=2p/2^M-1\), and \(\tau\) is always either \(M\) or \(M+1\). In particular the logarithmic constant in the uniform expectation bound cannot be decreased, already at this single fixed integer multiplier.

## A genuine erasure channel on many initial sites

Let \(\phi=(1+\sqrt5)/2\), let \(k\) run through sufficiently large odd primes, and choose bit length \(n=3k\). On a fixed positive fraction of primes of every such bit length there is a multiplier \(x\) of order \(>\sqrt p\) at which, up to total variation error \((7/8)^{k+o(k)}\), the entire set of feasible prefixes of a fair endpoint has the following simple law. Independently for each of the \(k\) coordinates, with probability \(1/4\) both choices are allowed and otherwise a fair bit is fixed. All their combinations are feasible, with equal conditional probabilities. The same error bound applies to the law of the conditional prefix distribution itself.

To prove this take the full radical \(\alpha=\phi^{1/k}\). For all large prime \(k\) it has degree \(k\) over \(\mathbb Q(\phi)\). On the stated prime fraction choose a root \(z\) of the golden polynomial with order \(>\sqrt p\), discard \(p\equiv1\bmod k\), and set \(x=z^{k^{-1}\bmod(p-1)}\); it is a marked root of the radical polynomial. These prime quantifiers and the degree assertion are those of the positive-proportion radical construction. [High-order prime reductions and the full lane basis](how-close-the-first-return-laws-of-two-generators-with-different-binary-growth-can-be.md#a-fixed-set-of-prime-reductions)

Natively each lane consists of three bits at \(\phi\). Exactly two of its eight words form a common fiber, by \(1+\phi=\phi^2\), and all six other words have distinct endpoints. The initial bit is fair on the doubleton and fixed on each singleton. The \(k\) full-degree lanes are independent, so the displayed law is exact natively. The finite proof uses one representative of each of the \(7^k\) distinct native endpoints. Draw the actual fair word \(A\) and count a reduction as contaminated if its endpoint merges with the image of any distinct representative. For each such pair the nonzero integral norm at \(\alpha\) has logarithm \(O(k\ln(2k))\), by the embedding bound with degree \(2k\) and log measure \(\ln\phi\). Thus at most \(O(\ln(2k))\) rational primes of this bit length can divide the norm, even before choosing a root. Summing the probability of contamination over all primes, taking the worst reducing root at each one, costs \(O(7^k\ln(2k))\). There are \(\asymp 8^k/k\) primes in the bit interval. Markov's inequality, with threshold \((7/8)^k\exp(\sqrt k)\), deletes a vanishing proportion. Outside contamination the complete field fiber of the sampled word is exactly its native fiber, proving the assertions.

In particular the number of independently free bits in this example differs in law from \({\rm Binomial}(k,1/4)\) by exponentially small total variation, and the fair probability of all \(k\) being possible lies between \(4^{-k}\) and \(4^{-k}+(7/8)^{k+o(k)}\). The lower follows for every reduction from native witnesses. This example attains the individual forced-bit information inequality and the native product bound. Its normalized full entropy stays positive, so it does not provide a small-Mahler counterexample.

## One common cube for several independently sampled endpoints

Take \(R\ge2\) independent ordinary fair endpoints at the same mark and width. The lane construction gives a certificate that some initial string is feasible at all of them with probability at least
\[
       \prod_{r<k}\left[2(1-d_r/2)^R-(1-d_r)^R\right].                 \tag{5}
\]
Indeed among independently sampled words the two forced signs in lane \(r\) each have probability \(d_r/2\), by complementing every bit of that lane. The available first choices have empty intersection precisely if both forced signs occur. Inclusion-exclusion gives the factor, and disjoint lanes are independent. It is at least \(1-\binom R2 d_r^2/2\). Conditional on this entire certificate, the set of common feasible prefixes contains a product cube whose dimension is a sum of independent Bernoulli variables, of parameters \((1-d_r)^R/[2(1-d_r/2)^R-(1-d_r)^R]\) whenever the conditioning probability is positive. The golden three-site construction gives equality in (5) natively. For any fixed \(R\), the same finite-prime comparison as above applies to all \(R\) fibers at the published error times \(R\).

One can also prescribe a uniformly chosen common anchor independently of the endpoints and still realize a large cube through it. Write
\[
               \Delta=h_n(x)-h_{n-k}(x),\qquad
               \Delta\le k h_n(x)/(n-k+1).
\]
The inequality follows by adding the last \(k\) decreasing information gains. For comparison first plant one uniform initial string \(A\), attach \(R\) independent fair tails, and record only \(A\) and the \(R\) endpoints. The divergence of this law from a fresh independent uniform \(A\) and \(R\) independent ordinary endpoints is **exactly \(R\Delta\)**: condition on \(A\), use product additivity, and average the single-endpoint divergence. Fix any threshold dimension \(b\le k\). In the planted experiment the shared available cube through \(A\) has dimension at least a sum of independent Bernoulli variables with parameters \((1-d_r)^R\). Given the planted bit the force probability still equals \(d_r\) by complement symmetry, and the \(R\) tails are conditionally independent. For a common cube realized by the disjoint fair involutions one may instead take parameters \((1-j_r)^R\). Each lane pairing matches equal numbers of words with first bit zero and one, so its probability of pairing is the same at both planted signs. Here the observable event requires that in each fiber there be a word bearing the anchor, with the specified common coordinates active in its orbit.

Let \(a_b\) be the probability that the corresponding independent Bernoulli sum is at least \(b\). Under the **unplanted** experiment, the probability of the asserted common cube through the independently chosen anchor is at least
\[
 \max\left\{a_b-\sqrt{R\Delta/2},\
          \exp[-(R\Delta+h_2(a_b))/a_b]\right\},\qquad a_b>0.        \tag{6}
\]
For the first estimate use Pinsker's inequality. For the second one may lift the random construction to the unplanted law by sampling the auxiliary words with the planted conditional law wherever defined and arbitrarily elsewhere. This retains the same divergence. Equivalently thin the planted observable success event by a constant independent coin until its probability is exactly \(a_b\), appending the same coin to the reference space. Binary data processing gives \(R\Delta\ge a_b\ln(1/\Pr_{\rm ref}(\text{thinned success}))-h_2(a_b)\). Removing the extra thinning proves (6).

In particular, if \(Rk h_n/(n-k+1)\to0\) and \(R u\to0\), the \(R\) independent endpoints share a cube through the independently sampled anchor of dimension \(k-o(k)\) in probability. For the fair involutions replace \(R u\to0\) by \(R\psi^{-1}(u)\to0\). For fixed \(R\), both conclusions hold under only \(k=o(n/E_n)\), by (3). In particular the planting cost itself is bounded by \(R\Delta\le2RkE_n/(n-k+1)\). These are claims about entire coordinate subcubes simultaneously available at all sampled endpoints. Mere feasibility of one random common anchor already follows from the entropy \(\Delta\) by comparing with the planted experiment without demanding any switches.

## A square-root obstruction to extracting a full fair prefix

Let \(\Gamma_{n,k}=\sum_y\min_a\Pr(X_n=y\mid A_{<k}=a)\). This is exactly the largest probability weight in the joint law of the initial string and the endpoint that can be assigned to a uniform initial string independent of the endpoint. Indeed a component with endpoint subprobability \(\lambda\) is admissible precisely when each conditional endpoint law dominates \(\lambda\). Existence of a representation for every initial string at an endpoint imposes no such domination. At every prime the [whole-list reserve construction](how-many-prescribed-bits-can-all-be-changed-at-most-fair-endpoints.md) gives a stronger feasibility probability than (1) when only existence matters.

A finite-field example separates these quantities. At bit length \(n\), take \(d\) a power of two tending to infinity with \(d\ln(2n)=o(n)\), and a prime \(p\) of that bit length with \(p\equiv1\bmod 2d\). Such primes exist for every sufficiently large \(n\) by Siegel–Walfisz since \(2d\) is bounded by a fixed power of \(\ln p\). Let \(x\) have order \(2d\). These orders diverge but are \(o(\ln p)\); they do not satisfy superlogarithmic or power-of-\(p\) order cutoffs.

Use a primitive complex \(2d\)-th root \(\zeta\) with minimal polynomial \(T^d+1\). Each nonzero signed value through width \(n\) has nonzero integer norm at most \(n^d<p\), so every equality is the same before and after reduction. The first \(d\) powers are an integral basis, and subsequent powers in a given residue class mod \(d\) alternate between that basis element and its negative. Choosing two sites on the same lane repeats a singleton sum if their signs agree and repeats the empty sum if the signs are opposite. Therefore the maximum size of a dissociated subset is exactly \(d\).

Put \(m_r=\#\{j<n:j\equiv r\bmod d\}\). For \(1\le k\le d\), each of the \(k\) tested lanes has one initial bit. Complementing the negatively signed bits translates its sum to an ordinary binomial. In a lane of length \(m_r\), exactly its two extreme outcomes force the first bit. The two conditional endpoint laws are consecutive unit translates of a binomial on \(m_r-1\) fair trials. By unimodality their total variation is its largest atom. The full field endpoint determines all \(d\) lane coordinates by the norm comparison, and the lane laws are independent. Thus the exact identities at the prime mark are
\[
 \begin{split}
   \Pr(X_n\in C_{n,k})&=\prod_{r<k}(1-2^{1-m_r}),\\
   \Gamma_{n,k}&=\prod_{r<k}\left[
       1-2^{1-m_r}\binom{m_r-1}{\lfloor(m_r-1)/2\rfloor}\right].       \tag{7}
 \end{split}
\]
The minimum of the product law can be taken separately in every tested coordinate. If \(m=n/d\to\infty\), Stirling's formula gives \(\ln\Gamma_{n,k}=-(\sqrt{2/\pi}+o(1))k/\sqrt m\). For instance take \(d\asymp n^{2/3}\). For \(k=\lfloor c m\rfloor\) with fixed \(c>0\) the first probability tends to one with exponentially small error in \(m\) while \(\Gamma_{n,k}\) tends to zero exponentially in \(\sqrt m\). The scale \(m\) here is precisely width divided by dissociated rank.

At faithful reductions of nontorsion units there is a separate obstruction. Take any contracting conjugate \(z\), with \(\rho=|z|<1\). Choose a unit complex number \(u\) such that \(\sum_{j<k}|\Re(uz^j)|\ge(2/\pi)\sum_{j<k}\rho^j\), by averaging angles, and take the two prefixes maximizing and minimizing this real coordinate. Their conditional endpoint laws have means separated by that sum and share the same centered tail law. The common mass of the two laws is at most the sum of their probabilities on the opposite sides of the midpoint. Hoeffding's inequality for the real tail yields
\[
           \Gamma_{n,k}\le
             2\exp\left[-\frac{2}{\pi^2}\,
             \frac{1+\rho}{1-\rho}(\rho^{-k}-1)^2\right].             \tag{8}
\]
Indeed \(\sum_{j\ge k}|\Re(uz^j)|^2\le\rho^{2k}/(1-\rho^2)\). A real contraction permits \(1/2\) instead of \(2/\pi^2\), by using its entire width in that direction. Faithfulness of the binary partition identifies the conditional laws up to relabeling, which is enough for transfer. In particular on any hypothetical small Salem sequence with \(kH=o(1)\), \(k\sqrt H\to\infty\), the full fair common mass tends to zero although every prefix is feasible at a fair endpoint with probability tending to one in the successive prime-width and source limits. [Fair Salem prefix limit and its concentration](which-prefixes-can-reach-a-random-endpoint-at-a-salem-prime.md)
