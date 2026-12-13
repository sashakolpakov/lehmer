# How many prime collisions can escape a prescribed algebraic factor?

Let \(P\) be a primitive irreducible integer polynomial with positive leading coefficient \(a\), degree \(d\) and nonzero roots \(\alpha_1,\dots,\alpha_d\). Let \(W(T)=\sum_{j\in J}D_jT^j\), where \(J\subset[0,n)\) is nonempty and each \(D_j\) is the difference of two independent fair bits, independently across sites. At finitely many distinct primes \(p\nmid a\) prescribe monic divisors \(A_p\mid \bar P\) of positive degree. Let \(B\) be the joint event \(A_p\mid\bar W\) at all these primes, let \(q_B=\Pr(B)\) and let \(q_P=\Pr(P\mid W)\). In particular a single linear divisor tests the original binary word at a specified prime multiplier. Put
\[
 D=\prod_p p^{\deg A_p},\qquad s_i^2=\sum_{j\in J}|\alpha_i|^{2j},\qquad
 V=a^{n-1}\prod_i s_i,\qquad v=(D/V)^{1/d}.
\]
For every such set of observations,
\[
 0\le\ln(q_B/q_P)\le d\ln(1+2\sqrt\pi/v)
 \le [\ln(V/D)]_+ +d\ln(1+2\sqrt\pi).                         \tag{1}
\]
The error is linear in the degree even at \(D=V\). There is also a relative bound when \(v>1\). Form the real positive semidefinite matrix on the site space
\[
 C_{jk}=\sum_{i=1}^d\Re(\alpha_i^j\bar\alpha_i^k)/s_i^2,
 \qquad R=d/\|C\|_{\rm op}\ge1.
\]
Then
\[
 1-q_P/q_B\ \le\ \exp\{-R(v^2-1-\ln v^2)/2\}.                  \tag{2}
\]
Thus a relative proportion at least \(\eta\) of genuinely nonlifting collisions at one specified root forces
\[
 \ln p\le\ln V+d\sqrt{\ln(1/\eta)/R}.
                                                                    \tag{3}
\]
Indeed \(e^{2t}-1-2t\ge 2t^2\) for \(t\ge0\). Writing \(H=\ln M(P)\) gives \(\ln V\le(n-1)H+(d/2)\ln |J|\). These estimates hold at every prime and every order, independently of how small the unconditional probability \(q_B\) is.

## The conditioned norm

Let \(L\) be any additive observation of the difference tape into a finite abelian group, or into a finitely generated free abelian group. Fourier inversion for \(L(W)=0\) and the one-site identity
\[
 |\mathbb E\exp((h+i\theta)D_j)|=\cos^2(\theta/2)+\sinh^2(h/2)
\]
give \(\mathbb E(e^{\langle u,W\rangle}\mid L(W)=0)\le\prod_j\cosh u_j\le e^{\|u\|_2^2/2}\). In the expansion, deleting a set of original Fourier factors costs at most \(2^{|I|}\) since those differences can all vanish. The identical calculation with an arbitrary Fourier character inserted gives \(\Pr(L(W)=z)\le\Pr(L(W)=0)e^{-t\ell(z)+t^2\sum_j\ell(L(T^j))^2/2}\) for each real functional \(\ell\) on the real span of a free output. These are the archived [conditional tilt](../../solved-conjectures/research/lehmer-mahler-measure/what-binary-collision-covariances-measure-at-one-multiplier.md) and [off-center atom estimate](propagating-one-measured-fair-collision-rate-to-the-mahler-time-at-every-prime.md).

On \(B\), if \(P\nmid W\), then \(D\) divides the nonzero integer \(a^{n-1}\prod_i W(\alpha_i)\). Indeed over \(\mathbb Z_p\) the leading coefficient is a unit, and the determinant of multiplication by \(W\) modulo \(P/a\) has mod-\(p\) nullity at least \(\deg A_p\), counting multiplicities. The padded integer is the ordinary resultant times \(a^{n-1-\deg W}\). Hence the geometric mean of \(|W(\alpha_i)|^2/s_i^2\) is at least \(v^2\), which forces \(W^tCW\ge dv^2\). For \(0<t<1/(2\|C\|)\), averaging the conditioned exponential bound against a standard real Gaussian gives
\[
 \mathbb E(e^{tW^tCW}\mid B)\le\det(I-2tC)^{-1/2}
       \le(1-2t\|C\|)^{-R/2}.
\]
The last step uses \({\rm tr}\,C=d\) and the chord bound for \(-\ln(1-2t\lambda)\). Optimizing Chernoff's inequality proves (2). The Gaussian integral is the usual [quadratic-form tail argument of Hsu, Kakade and Zhang](https://arxiv.org/abs/1110.2842).

## A volume bound without a degree logarithm

Embed a native value in \(\mathbb R^d\) by its real embeddings and the real and imaginary parts from one member of each complex pair, dividing the coordinates from embedding \(i\) by \(s_i\). Let \(F\) be the resulting real matrix on site coefficients, and \(\Sigma=FF^t\), whose diagonal entries are at most one. Optimizing the off-center atom estimate over all real functionals bounds the atom at \(z\) by \(q_P e^{-\|\Sigma^{+1/2}z\|^2/2}\) on the range of \(F\), where the inverse square root is taken on that range. Two distinct normalized outputs on \(B\) are separated in the coordinate maximum norm by at least \(s=v/\sqrt2\). Indeed their difference is the value of an integral polynomial of degree below \(n\) passing the same modular tests, and the preceding resultant divisibility applies to it.

Put \(E_r=\Sigma^{1/2}B_2(r)\). Disjoint open cubes of side \(s\) centered at the eligible points of \(E_r\) fit into \(E_r+[-s/2,s/2]^d\). Dividing this volume by \(s^d\) gives exactly
\[
 \sum_{I\subseteq[d]}s^{-|I|}\,\kappa_{|I|}r^{|I|}
         \sqrt{\det\Sigma_{I,I}},
\]
where \(\kappa_k=\pi^{k/2}/\Gamma(1+k/2)\). Adding one coordinate segment to a convex body increases its volume by the segment length times its orthogonal projection volume. Iterating this identity gives the sum over coordinate projections, also for a singular ellipsoid by continuity. The projected ellipsoid on \(I\) has shape \(\Sigma_{I,I}\). Integrate the count against \(r e^{-r^2/2}\,dr\) on the positive axis. Since \(\kappa_k\int_0^\infty r^{k+1}e^{-r^2/2}\,dr=(2\pi)^{k/2}\), the resulting Gaussian sum is bounded by
\[
 \sum_{I\subseteq[d]}(\sqrt{2\pi}/s)^{|I|}\sqrt{\det\Sigma_{I,I}}
       \le(1+2\sqrt\pi/v)^d .
\]
Hadamard's inequality gives the last step. Summing the native atoms proves (1).

For an algebraic integer the same argument applies across a cut between two independent native blocks. Normalize the later block to start at zero. For each embedding choose the block with the smaller square-sum scale and divide both real coordinates of that embedding by this scale. The product of the two off-center atoms at a common opposite pair is bounded, relative to their two zero atoms, by the Gaussian for the block-diagonal matrix of the selected coordinate rows, one group from each block. Its diagonal entries are at most one. Distinct shared values differ by an algebraic integer because they occur in the later block. The preceding cube count therefore applies with \(D=1\) and \(V\) the product of the smaller scales. In particular all the \(Cd\ln(2d)\) errors in the measured-block propagation inequalities (1) and (7) of the [one-block rate estimate](propagating-one-measured-fair-collision-rate-to-the-mahler-time-at-every-prime.md) can be replaced by \(Cd\) with an absolute \(C\).

## Growing degree and the prime count

At the original width \(n=\lceil\log_2p\rceil\), if \(d=o(n)\) and \(\ln V\le\ln p+o(n)\), (1) gives \(\ln q_n(x)=\ln q_n(\alpha)+o(n)\) uniformly along the sequence. In particular the standard [native fair atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md) gives \(-\ln q_n(x)\ge n I(H)-o(n)\) in this range for monic units, where \(I(H)=u\operatorname{arctanh}u-H\), \(u=\sqrt{1-e^{-2H}}\). A relatively large modular collision probability can therefore survive this test only when the native one already has the corresponding exponential rate. The complete signed partition has a separate [worst-word resultant estimate](../../solved-conjectures/research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md).

The effective rank in (2) can grow proportionally to the degree at radial lifts. Fix a nontorsion algebraic unit \(\beta\), take any \(b\) for which \(P_\beta(T^b)\) is irreducible, and take a full interval \(n\ge b\). For one conjugate \(\beta_i\), the \(b\) rows above it have phases separated by the \(b\)-th roots of unity. Fourier orthogonality splits their Gram operator on the sites by residue modulo \(b\), with at most one nonzero eigenvalue per residue. Those eigenvalues are \(bG_c/\sum_aG_a\), where \(G_c=\sum_{j<n,\,j\equiv c\bmod b}|\beta_i|^{2j/b}\). The lane lengths differ by at most one and are positive. The prefactors \(|\beta_i|^{2c/b}\) have bounded ratio and adding one term to any lane's geometric sum multiplies it by at most \(1+|\beta_i|^2\). Thus \(\|C\|=O_\beta(1)\), \(R\gg_\beta b\), and (2) gives \(\exp(-c_{\beta,\epsilon}b)\) relative error as soon as \(D\ge V e^{\epsilon d}\). No prime exceptions are removed. For degrees far beyond the root-mean-square norm threshold, (1)–(3) do not bound the number of primes carrying genuine small-measure factors. The [existing source catalogue and discriminant sieve](../../solved-conjectures/research/lehmer-mahler-measure/when-the-entire-binary-collision-bridge-lifts-at-the-original-width.md) gives the complementary dyadic estimate.

## Counting all the factors seen by the same samples

At a single marked prime take a full interval of \(n\) sites, write \(q=q_n(x)\), \(E=-\ln q\), and consider distinct monic irreducible unit polynomials \(P_i\) vanishing at \(x\) modulo \(p\). Their degrees and logarithmic Mahler measures are \(d_i,H_i\). Given a modular collision, factor its signed difference. Write \(s_i=q_{P_i}/q\) for the conditional probability that \(P_i\) occurs, including the identically zero difference. If \(\sum_i d_i\le n\), then
\[
 E\ \ge\ \sum_{s_i>2^{-d_i}}
     D_{\rm KL}\big({\rm Bern}(s_i)\,\|\,{\rm Bern}(2^{-d_i})\big).
                                                                    \tag{4}
\]
For any subset of the candidates, divisibility by their product has unconditional probability at most \(2^{-\sum d_i}\), with the sum restricted to that subset. Condition on the later sites. The first \(\sum d_i\) binary sites give distinct values modulo the product, and convolving with other bits leaves the largest atom at most \(2^{-\sum d_i}\). Thus for nonnegative \(t_i\) the unconditional exponential moment of \(\sum_i t_i\mathbf1_{P_i\mid W}\) is at most \(\prod_i[1+2^{-d_i}(e^{t_i}-1)]\), by expansion over subsets. Its conditional exponential moment is at least \(\exp(\sum_i t_i s_i)\) by Jensen and at most its unconditional moment divided by \(q\). Optimize each \(t_i\ge0\) to obtain (4).
 
If every \(s_i\ge1-\eta\), \(0\le\eta<1/2\), a second inequality, valid even before restricting the total degree, is
\[
 (1-\eta)nI\!\left(\sum_i H_i\right)
       \le E+\sum_i h_2(s_i),                                     \tag{5}
\]
where \(h_2\) is binary entropy in nats. Indeed let \(S\) record which candidates divide the tape. Its conditional entropy is at most \(\sum_i h_2(s_i)\). Its unconditional probability at any pattern is at most the probability that the product of the present factors divides the difference, in turn at most \(\exp[-n I(\sum_{i\in S}H_i)]\) by the native fair atom bound. Relative entropy cannot increase on passing from the conditioned tape, whose relative entropy is \(E\), to its pattern. Finally \(I(0)=0\) and \(I\) is concave: its derivative is \((1-u^2)\operatorname{arctanh}(u)/u\), decreasing from one to zero, as follows by differentiating and using \(\operatorname{arctanh}(u)\ge u\). The expected pattern measure is at least \((1-\eta)\sum_iH_i\). The chord bound for \(I\) on \([0,\sum_i H_i]\) proves (5).

As a result, suppose \(E=o(n)\) at the original prime width and take **every** such marked factor for which (2) at \(D=p\) supplies \(s_i\ge1-\eta\), with \(\eta=o(1)\). The total degree is at most \((1+o(1))E/\ln2\), and the sum of *all* their logarithmic Mahler measures is at most \((1+o(1))E/n\). To check the degree hypothesis of (4), the full-interval geometric mean bound gives \(V_i\ge n^{d_i/2}\) since \(\prod_\sigma|\sigma\alpha_i|=1\). Thus \(v_i>1\) forces each \(d_i=O(n/\ln n)\). If any finite candidate set had total degree above \(n\), a subset would have total degree between \(n-O(n/\ln n)\) and \(n\). Each summand in (4) is at least \((1-\eta)d_i\ln2-h_2(\eta)\), contradicting \(E=o(n)\). Apply the same inequality to bound the full total degree, and hence the number of candidates. Formula (5) and \(I(t)\sim t\) at zero yield the measure assertion. The proof applies to every finite subfamily and therefore to the whole collection; there is no catalogue counting factor. It also applies verbatim to empirically specified true conditional probabilities satisfying the displayed hypotheses, with the individual degree ceiling assumed when needed. For independent conditioned samples the occurrence indicators for an individual factor across tapes are independent Bernoulli variables of mean \(s_i\). The different factors within each tape may be arbitrarily dependent.
