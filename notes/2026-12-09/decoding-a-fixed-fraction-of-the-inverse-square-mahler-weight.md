# Decoding a fixed fraction of the inverse-square Mahler weight

Let \(\alpha\) run through nontorsion algebraic units with \(H=\ln M(\alpha)\to0\). Write \(d=[\mathbb Q(\alpha):\mathbb Q]\), fix \(R\ge1\) and \(c>0\), and take \(d\le N\le Rd\), \(J\subset[0,N)\) of size at least \(cN\), and arbitrary prescribed signs \(s_i=\pm1\). Record a uniform \(k\)-subset \(S\subset J\) by the single value \(Y_S=\sum_{i\in S}s_i\alpha^i\). Put \(Q=1/(RH)\). For each fixed integer \(L\ge1\) and every fixed \(a\) with
\[
               a<\frac{L}{2(L+1)e^2},\qquad k\le aQ^2,               \tag{1}
\]
there is a subset of proportion \(1-o(1)\) of the input layer on which each recorded value has at most \(L\) preimages. In particular the image of the entire layer has size at least \((1-o(1))\binom{|J|}{k}/L\). All errors are uniform over the indicated masks, signs and weights. At \(L=1\) a decoder observing only the endpoint recovers the uniform input with probability tending to one. These statements also hold for shorter widths \(N<d\) by linear independence.

The [earlier Frobenius decoder](../../solved-conjectures/research/lehmer-mahler-measure/recovering-random-binary-words-from-an-algebraic-unit.md) gave vanishing error for expected weight \(o(Q^2)\). The fixed constants in (1) use concentration of the input on a Hilbert ball and separation inside each endpoint fiber. The assertion is conditional on the indicated sequence of small units. No such sequence is known.

## Separation under powering

Fix a small constant \(0<\tau<1/2\) and use primes \(q\in[(1-\tau)Q,(1+\tau)Q]\). Their number \(m\asymp_\tau Q/\ln Q\). For each \(q\), let \(r_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]\) and \(B=\sum_q 1/r_q\). First suppose \(B\ge R\ln Q\). Assign weights \(w_q=(1/r_q)/B\). At each of the \(d\) embeddings \(\sigma\), put \(z_\sigma=(\sigma\alpha)^q\) and \(L_\sigma=\max(1,|z_\sigma|^N)\). Use columns
\[
 A_q(i)_\sigma=\frac{s_i z_\sigma^i}{\sqrt d L_\sigma},\qquad
 v_i=(\sqrt{w_q} A_q(i))_q .
\]
Extend the prescribed signs arbitrarily outside \(J\). These columns have Euclidean norm at most one.

If distinct subsets give the same endpoint, their signed difference polynomial \(W\) is nonzero and \(W(\alpha)=0\). Frobenius gives \(W(\alpha^q)\in q\mathcal O_{\mathbb Q(\alpha)}\). When the value is nonzero, its absolute norm is at least \(q^d\). By geometric–quadratic mean the norm of the difference of the two sped-up column sums is at least \(q\exp(-qNH/d)\). The other primes, for which \(W(\alpha^q)=0\), have total unnormalized weight at most \(N/d\): their minimal polynomials are distinct by their absolute heights \(qH/d>0\), and their product divides \(W\). Consequently the combined vectors for two distinct inputs in one fiber are separated by at least
\[
 \Delta=Q\sqrt{1-1/\ln Q}\min_{1-\tau\le t\le1+\tau}t e^{-t}.     \tag{2}
\]

## Concentration uniformly over the power directions

Uniformly over these primes, \(\|A_q\|_{\rm op}^2=o(N)\). In fact \(h(\alpha^q)\le(1+\tau)/(Rd)\to0\); the degrees of these nontorsion numbers tend uniformly to infinity by Northcott. Bilu's theorem therefore makes the angles of the conjugates of \(\alpha^q\) equidistribute around the circle along every such sequence. Enumerating the embeddings of \(\alpha\) repeats each angle with the same multiplicity. For each angular radius \(\epsilon>0\), a fixed finite mesh and weak convergence bound the largest mass of such an arc by \(O(\epsilon)+o_\epsilon(1)\). [Bilu, Limit distribution of small points on algebraic tori](https://doi.org/10.1215/S0012-7094-97-08921-3)

Before the normalization by \(d\), the scalar product of two rows is a geometric sum with radial weights monotone in the site index and at most one. Summation by parts bounds it by \(\min(N,C/\|\phi\|)\), where \(\phi\) is their angular separation in turns; the column signs cancel. The absolute row-sum bound for \(A_qA_q^*\), divided by \(N\), is at most \(O(\epsilon)+o_\epsilon(1)+O(1/(N\epsilon))\). Letting \(\epsilon\downarrow0\) proves the assertion. The matrix \(V=(v_i)\) therefore satisfies \(\|V\|_{\rm op}^2\le\sum w_q\|A_q\|_{\rm op}^2=o(N)\).

For a uniform random index in \(J\), let \(v\) be its column and \(u=v-\mathbb Ev\). Its covariance, treating the Hilbert space as real, has trace at most one and operator norm at most \(\|V\|_{\rm op}^2/|J|=o(1)\). For \(k\) independent draws,
\[
 \mathbb E\bigg\|\sum_{j=1}^k u_j\bigg\|^2\le k,\qquad
 \operatorname{Var}\bigg(\bigg\|\sum_{j=1}^k u_j\bigg\|^2\bigg)
                  =O(k)+o(k^2).
\]
Indeed \(\|u\|\le2\); distinct unordered cross terms are uncorrelated by centering, and each has second moment equal to the trace of the squared covariance. The draws contain a repeated index with probability \(O(k^2/|J|)=o(1)\), since Dobrowolski gives \(H^{-1}\ll(\ln(2d))^3\). Conditioning on no repeat gives the uniform layer. Thus for \(k\to\infty\) a proportion \(1-o(1)\) lies in the ball of radius \((1+\epsilon)\sqrt{k}\) about \(k\mathbb Ev\), for any fixed \(\epsilon>0\). Bounded \(k\) needs only the deterministic radius \(2k=o(Q)\). [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

If \(l\) vectors in a ball of radius \(r\) have mutual distances at least \(\Delta\), the sum of squared distances over unordered pairs is at least \(l(l-1)\Delta^2/2\) and at most \(l^2r^2\) by subtracting their mean. Taking \(l=L+1\), equations (1)–(2) exclude this configuration for sufficiently small fixed \(\tau,\epsilon\). This gives the claimed restriction on every fiber at once. In the uniform layer, the stronger assertion also holds that a proportion \(1-o(1)\) of inputs have at most \(L\) representatives in the *entire* layer. Each fiber meeting the exceptional set contains at most \(L\) retained inputs, so discarding all such fibers costs at most \(L+1\) times the number of exceptional inputs. The same counting applies to the retained set in the degree-drop case below.

## The alternative of many degree drops

If \(B<R\ln Q\), at least half the primes have \(r_q\ge m/(2R\ln Q)\). Choose eighteen of these all with \(r_q=q\), or all with \(r_q<q\). The [joint-conjugate construction and three-factor recovery](../../solved-conjectures/research/lehmer-mahler-measure/recovering-random-binary-words-from-an-algebraic-unit.md#when-many-powers-lose-degree) gives independent choices of the indicated phases at all eighteen primes. For full drops this follows from divisibility of the joint relative degree by all eighteen primes. For proper drops the affine Galois action has trivial translation subgroup, so the phase-changing maps commute and fix each other's phases. In both cases \(d\ge\prod_q r_q\).

Split them into three groups of six. Each group gives columns of root-of-unity phases of period \(b_I=\prod_{q\in I}q\) and dimension \(D_I=\prod_{q\in I}r_q\). Orthogonality on one complete period puts at most \(u b_I/D_I\) of its columns in a fixed \(u\)-dimensional subspace. Since \(N\ge d\ge[m/(2R\ln Q)]^{18}\gg b_I\), every residue occurs at most \(2N/b_I\) times in the full interval. Sampling without replacement from a subset of density at least \(c\) then puts the new column in the span of its \(u\) predecessors with probability at most \(4u/(cD_I)\) for \(k\le |J|/2\). The probability of any dependence in any of the three lists is \(O_c(k^2/\min_I D_I)=o(1)\), since \(k=O(Q^2)\) and \(\min_I D_I\gg_{R,\tau}(Q/\ln^2 Q)^6\).

For each successful input the three independent column lists determine its entire support among all words of weight at most \(k\). Indeed the endpoint gives the tensor of the three lists with coefficients \(s_i\alpha^i\) by the joint conjugations. Contracting its third factor gives a span of rank-one matrices with exactly the displayed rank-one lines. Their entries at the zero phases normalize them, and their recovered third-factor coefficients reveal the distinct values \(s_i\alpha^i\). Thus the construction applies with the prescribed signs on every eligible mask. It gives a typical proportion \(1-o(1)\) with a unique representative even in this alternative.

## Unknown weight and a prescribed reference word

The same list bound holds when each site is occupied independently with a possibly different probability \(p_i\), provided \(A=\sum p_i\le aQ^2\) and \(\max_i p_i\le C A/N\) for any fixed \(C\). Here the retained set has probability \(1-o(1)\) under the input law, and the decoder is not given the realized weight. Taking the prescribed signs from an arbitrary reference binary word gives the corresponding recovery statement for its random errors, uniformly over the reference. At fixed weight (1) similarly applies on the Hamming sphere about every reference.

In the separation case put \(Z=\sum (B_i-p_i)v_i\). Its covariance \(K\) has trace at most \(A\) and operator norm at most \(\max_i p_i\|V\|_{\rm op}^2=o(A)\). The diagonal terms in \(\|Z\|^2\) have total variance \(O(A)\), and the off-diagonal terms have total variance at most \(2\operatorname{tr}(K^2)=o(A^2)\), by independence and centering. Consequently the same ball works if \(A\to\infty\). If \(A\) stays bounded, Markov's inequality on the total number of occupied sites puts the centered vector inside radius \(o(Q)\) with probability tending to one.

For the tensor case, realize the Bernoulli variables as nonempty counts from independent Poisson variables of means \(u_i=-\ln(1-p_i)\). Any count above one costs probability \(O(\sum u_i^2)=O_C(A^2/N)=o(1)\). Given the total count, the sampled sites are independent with largest single-site mass \(O_C(1/N)\) when \(A>0\). The span-occupancy bound above gives probability \(O_C(j(j-1)/\min_I D_I)\) of a dependence at total count \(j\). Its expectation is \(O_C(A^2/\min_I D_I)=o(1)\). Each successful input is uniquely determined among all candidates of no greater weight. Two successful inputs of different weights with the same endpoint would contradict that property for the heavier input. This gives a single retained set for the full product law.

## Original prime measurements

If a prime reduction \(x\) preserves all signed zeros of weight at most \(2k\) on the interval, the layer has exactly its native partition and the conclusions hold at \(x\). There is also one uniform prime comparison. For dyads \(X<p\le2X\), put \(n=\lceil\log_2(2X)\rceil\) and take any cutoff \(h_X\to0\). Apart from \(X^{o(1)}\) primes, the same transfer holds for every nontorsion unit label with \(d\le n\), \(H\le h_X\), at all its field roots, on every interval of length \(N\le\min(Rd,n)\), and with every allowed mask and signing. The assertion includes shorter intervals with a nonzero starting power by translation of the exponents.

Indeed the number of such minimal polynomials is at most \(\exp[O(nh_X+\sqrt n+\ln n)]=X^{o(1)}\). The degree-wise bound is the [Dubickas–Konyagin catalogue estimate](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad). Dobrowolski bounds every permitted fixed weight \(k\) by \(O_R((\ln(2n))^6)\). For unknown weight retain also the event that it is at most \(\lceil 2A+\ln(2n)\rceil\); its complement has probability \(o(1)\) by the Bernoulli exponential moment. In either case twice the cutoff is at most \(K=O_R((\ln(2n))^6)\). There are only \(\exp[O_R((\ln(2n))^7)]=X^{o(1)}\) possible signed differences of weight at most \(K\). Each nonzero native difference on these sites has logarithmic absolute norm at most \(d\ln(K+1)+nH\), costing \(O_R(1+\ln(K+1))\) dyadic primes. Removing their union proves simultaneous agreement, with no order requirement on the reductions. This addresses sparse inputs on degree-sized windows; full-width uniform exponential binary growth remains open.

## Using the complex embedding coordinates

For unique decoding, the constant in (1) improves to \(a<1/(\pi e^2)\). Allowing a fixed list size depending on \(a\) gives recovery throughout
\[
                         a<\tfrac12 e^{-3/2}.                          \tag{3}
\]
The same improvements apply to the unknown-weight laws and to the indicated prime reductions. These are sufficient thresholds.

Use the separated case, since the tensor argument works throughout \(k=O(Q^2)\). Give each coordinate \(t=(q,\sigma)\) probability \(w_q/d\), denoted by \(\nu(t)\), and write the column at that coordinate without its square-root probability factor. Its modulus is at most one. Thus the original Hilbert norm is \(L^2(\nu)\). Center each word by the same expected input vector.

First take \(s=L+1\) distinct words in the same fiber in the typical Hilbert ball. Discard the primes on which at least one pair has equal powered endpoint. Their total weight is at most \(\binom{s}{2}/\ln Q=o(1)\). At every surviving prime and for every pair, the normalized norm bound gives a mean over embeddings of the logarithm of their distance at least \(\ln Q+\min_{|v-1|\le\tau}\ln(v e^{-v})\). Every pair difference at such a coordinate is nonzero.

For distinct complex numbers \(z_1,\ldots,z_s\), put \(m_s=s^{-1}\sum |z_i|^2\) and \(P_s=\binom s2\). Their Vandermonde determinant satisfies
\[
 \frac{1}{P_s}\sum_{i<j}\ln|z_i-z_j|
 \le \tfrac12\ln m_s+C_s,\qquad
 C_s=\tfrac12+\tfrac12\ln\frac{2}{s-1}
                  +\frac{1}{s(s-1)}\sum_{j=1}^{s-1}\ln(j!).           \tag{4}
\]
Indeed scale its column indexed by \(j=0,\ldots,s-1\) by \(\lambda^{j/2}/\sqrt{j!}\). The squared length of row \(i\) is at most \(e^{\lambda |z_i|^2}\). Apply Hadamard's inequality and take \(\lambda=(s-1)/(2m_s)\). Stirling's formula, or summing \(\sum_{i<s}(s-i)\ln i\), gives \(C_s\to\tfrac12\ln2-\tfrac14\).

Apply (4) to the centered coordinates of the words at each surviving embedding. Under the probability conditioned on surviving primes, the mean of \(m_s\) is at most \((1+\epsilon)^2 k/(1-o(1))\) by Hilbert concentration, or the same with \(A\) for unknown weight. Jensen's inequality bounds the mean of \(\ln m_s\) by the logarithm of that expression. Comparing with the mean lower bound on each pair excludes a list of size \(s\) whenever \(a<\exp(-2-2C_s)\), after first choosing \(s\) fixed and then taking \(\tau,\epsilon\) small. This proves (3).

For the unique decoder, one can instead use the \(L^1(\nu)\) radius of a typical word. Write \(Z_t\) for the centered coordinate divided by \(\sqrt k\) for independent uniform draws, or by \(\sqrt A\) for the product law. As before, bounded weights need only a deterministic radius for the layer or a Markov cutoff for the product law. At weights tending to infinity,
\[
                    \int |Z_t|\,d\nu(t)\le \sqrt\pi/2+o_{\mathbb P}(1) \tag{5}
\]
in the sense that the probability of exceeding any fixed larger number tends to zero.

Here are details of the concentration in (5). For each coordinate the trace of its real planar covariance is at most one. For two coordinates the joint vector is a sum of independent centered four-dimensional increments. The sum of their third absolute moments is \(O(k^{-1/2})\), or \(O(A^{-1/2})\) for Bernoulli inputs since \(\mathbb E|B_i-p_i|^3\le p_i\). Thus along any subsequence where the joint covariance converges, the joint law tends to the centered Gaussian of that covariance, including singular limits. This follows from the characteristic-function expansion, with the displayed third-moment remainder. Uniform fourth moment bounds follow by expanding the centered independent sum and using bounded single-site coordinates. Consequently expectations of the individual moduli and of their product also converge. At one coordinate the mean modulus of the Gaussian is at most \(\sqrt\pi/2\). For eigenvalues of the covariance with sum at most one, the expected square root of the weighted sum of two independent standard normal squares is symmetric and concave in those eigenvalues, so its maximum is attained at \((1/2,1/2)\).

The squared Hilbert–Schmidt norms of the real \(2\times2\) cross-covariance blocks, averaged over two independent coordinates \(t,t'\sim\nu\), sum under this average to the trace of the squared covariance operator of the normalized Hilbert vector. This is \(o(1)\) by its trace bound one and its operator norm \(o(1)\) proved above. Thus the cross-covariance tends to zero in probability over the coordinate pair. By compactness of the bounded planar covariance matrices and the joint Gaussian convergence just proved, the covariance of \(|Z_t|,|Z_{t'}|\) tends to zero on average: every limiting Gaussian pair with zero cross-covariance has independent components. The variance of the integral in (5) tends to zero, proving (5) first for independent draws and then for their uniform layer by the same birthday bound.

For any two distinct words in the same fiber, arithmetic–geometric mean over the embeddings at each surviving prime gives \(L^1(\nu)\) distance at least \((1-1/\ln Q)Q\min_{|v-1|\le\tau}v e^{-v}\), with zero contribution allowed at the other primes. Two words satisfying (5) have distance at most \((\sqrt\pi+2\epsilon)\sqrt k\), or the same with \(A\). Taking \(a<1/(\pi e^2)\) makes this impossible. The full-layer and prime comparisons follow as before.
