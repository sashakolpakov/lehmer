# Which parts of a fair prime collision must have large arity?

Let \(W_i=B_i-B'_i\), \(0\le i<n\), for two independent fair binary tapes. Write \(T=\{i:W_i\ne0\}\). Observe the collision \(A=\{\sum W_i x^i=0\}\), put \(q=\Pr(A)=e^{-E}\), and assume \(n\le C\ln p\), \(\operatorname{ord}_p(x)\ge\kappa n\), at odd primes. The conclusions also apply to powers of a nontorsion complex number. A primitive part is a nonempty set of occupied sites summing to zero with their observed signs, having no proper nonempty zero subsum. A decomposition partitions \(T\) into such parts. Arity counts occupied sites, independently of their span.

## The probability of a decomposition using only small parts

Fix \(K\ge2\). At site \(i\) form the set \(N_i\) consisting of \(i\) and all sites sharing any primitive signed support of size at most \(K\) with \(i\), allowing every signing. Write \(D=\max_i|N_i|\). A site is called forced if it is occupied and belongs to no observed primitive of size at most \(K\). All forced sites belong to larger parts in every decomposition. For independent tapes, before imposing any collision,
\[
 \Pr\{\#\text{forced sites}\le t n\}
 \le \exp\{-n D_{\rm KL}({\rm Bern}(t)\|{\rm Bern}(s))/D\},
 \qquad 0\le t<s,\qquad s=2^{-D}.                                \tag{1}
\]
At \(p>(2K)^D\) one may use \(s=\tfrac12(3/4)^{D-1}\) instead. At a complex source this improved choice is always available. The conditional upper bounds are the right sides divided by \(q\). In particular if a fraction \(\gamma>0\) of the collision law admits a decomposition using only arities at most \(K\), then
\[
                  E\ge (n/D)\ln(1/(1-s))+\ln\gamma .               \tag{2}
\]
The [prescribed-sum bound, (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md) gives \(D\le\exp(C_{C,\kappa}K^5\ln(2K))\). Indeed fixing one site and its orientation leaves a nondegenerate sum to a nonzero target; when necessary split each exponent interval into \(O_\kappa(1)\) pieces of length at most the order. Thus for each fixed \(K\), the unconditional probability of such an all-small collision is exponentially small in \(n\), uniformly in the prime. For \(E=o(n)\), a positive fraction of the entire original tape is forced into large parts with conditional probability \(1-e^{-\Omega_{C,\kappa,K}(n)}\).

To prove (1), the probability that exactly site \(i\) is active in \(N_i\) is \(2^{-|N_i|}\). For the improved bound compress all \(x^j\), \(j\in N_i\), into the centered interval of radius \(p/(2K)\) by common multiplication by a nonzero scalar. Pigeonhole the \(p\) multiples of the tuple in \((2K)^{|N_i|}\) half-open boxes. Choose the favorable sign at every site to make all compressed representatives positive. If \(i\) is active and every other signed difference there is zero or has its favorable sign, no compatible return of arity at most \(K\) can contain \(i\). Allowing also the simultaneously reversed signs gives probability \(\frac12(3/4)^{|N_i|-1}\). In characteristic zero choose the signs using a real projection nonzero on the finitely many vectors. This uses the [local orientation argument for a single tape](how-many-parity-queries-recover-the-original-binary-endpoint.md).

Let \(Z_i\) indicate that \(i\) is forced. Each underlying independent coordinate is read by at most \(D\) of the indicators, by symmetry of the neighborhoods. Repeated Hölder on each input coordinate gives \(\mathbb E\prod f_i\le\prod(\mathbb E f_i^D)^{1/D}\) for nonnegative functions with these dependence sets: integrate one coordinate, apply Hölder to its at most \(D\) dependent functions with constant factors filling any vacancies, and continue on the remaining product. Thus \(\mathbb E e^{-u\sum Z_i}\le(1-s+s e^{-Du})^{n/D}\) for \(u\ge0\). Optimize the exponential Markov bound. No independence between overlapping candidate returns was assumed. At low order the hypothesis matters: for \(x=1\), \(n<p\), every fair collision pairs positive and negative terms separately in arity two, and \(q=4^{-n}\binom{2n}{n}\).

## The obstruction to forcing almost every occupied site

Let \(m_K\) be the smallest physical span, including both ends, of any primitive signed support of size at most \(K\) inside \([0,n)\); set \(h=n-m_K+1\) if one exists and \(h=0\) otherwise. Let \(M_K(W)\) be the maximum number of occupied sites in small parts of a single decomposition of a colliding tape. There is a constant \(U_K\le\exp(C_{C,\kappa}K^5\ln(2K))\) such that
\[
 M_K(W)\le K U_K h,\qquad
 \Pr\!\left\{M_K(W)<\frac{4^{-K}h}{K^2}\,\middle|\,A\right\}
 \le \exp\left(E-\frac{4^{-K}h}{4K^2}\right)\quad(h>0).            \tag{3}
\]
Indeed at most \(U_K\) signed templates can start at site zero by the same prescribed-sum bound. Every primitive translates to one of these templates and each has at most \(h\) placements. Conversely the shortest template has exactly \(h\) placements. Greedily keep at least \(h/K^2\) with disjoint supports, since an intersection constrains the difference of the two shifts to at most \(K^2\) choices. Each retained copy occurs with one of its two global orientations independently with probability at least \(2\cdot4^{-K}\). The lower binomial tail at half its mean is at most its exponential with exponent minus one eighth of the mean. On a collision the residual after all these compatible parts have been removed is another zero sum, so all those parts belong to one decomposition. This proves (3).

For fixed \(K\) and \(E=o(n)\), almost every occupied site must be in a part larger than \(K\) in **every** decomposition, in conditional probability, if and only if \(h=o(n)\). Indeed on a subsequence with \(h\ge\epsilon n\), (3) gives a decomposition using a positive fraction of sites in small parts. Throughout these regimes \(|T|=(1/2+o(1))n\) in conditional probability by the ordinary binomial tails and division by \(q\).

## How many unions of large parts the same collision supports

Fix \(b\) disjoint masks of size at most \(m\), from which a total of \(d_0\) original sites is absent. Suppose no single mask contains a primitive signed return of arity \(\le K\) under any signing. Permit arbitrary additional deletion of at most \(r\) sites after seeing the tapes. Put
\[
 J=E+\ln\!\sum_{j=0}^r\binom nj+t,\qquad L=4bE+2J .
\]
Except with conditional probability at most \(2e^{-t}\), simultaneously for all these deletions the observed difference has at least
\[
             \exp\big((|T|-d_0-r)\ln2-L\big)                         \tag{4}
\]
distinct subreturns which are unions of disjoint primitive parts of sizes in \((K,m]\), each inside a single retained mask. One such subreturn misses at most \(d_0+r+\sqrt{2n(L+J)}\) occupied sites. On the original collision its complement can also be decomposed into primitive parts.

Here is a proof retaining the true number of subreturns. First condition only on the activity set \(T\) and fix an additional deletion. On the remaining \(s\) occupied sites the signs are fair and independent. The vector of the \(b\) signed endpoints records a product cube fiber \(F_y\) of uniform mass \(\mu_y=e^{-I_y}\). Flipping any subset of signs staying in this fiber gives a distinct subreturn separately in every mask, and conversely, since doubling is injective. Thus their number is exactly \(2^s e^{-I_y}\). The entropy of each signed endpoint is at most the Shannon entropy of the full binary endpoint: on a fixed mask doubling and translation identify signed and binary laws, and adding independent binary digits can only increase entropy. The full entropy is at most \(2E\). The [fair information-content inequality, (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md), used at \(1/2\) on this product of independent masked endpoints, gives \(\mathbb E e^{I_y/2}\le e^{2bE}\). Thus \(I_y>L\) has probability at most \(e^{-J}\), uniformly in \(T\) and the fixed deletion.

For \(f\in F_y\), the minimum number of eligible sites omitted by such a subreturn equals the binary Hamming distance from \(f\) to \(-F_y\). A sign-cube fiber of mass \(e^{-I_y}\) gives conditional probability at most \(e^{I_y-z^2/(2s)}\) that this distance exceeds \(z\). Indeed the bad subset and \(-F_y\) are \(z\)-separated, the latter having at least the mass of the former. Bounded differences for distance to the bad set, applied to both tails, bounds its unconditioned mass by \(e^{-z^2/(2s)}\). This is the [antipodal estimate for one block](../../solved-conjectures/research/lehmer-mahler-measure/how-a-binary-collision-decomposes-into-short-returns.md#covering-almost-every-nonzero-site-of-the-collision), here used on the entire product fiber. The empty sign cube has zero omission. On \(I_y\le L\) use \(z=\sqrt{2n(L+J)}\), paying at most \(e^{-J}\) a second time. Sum over the candidate deletions and divide once by \(q\). This proves both claims for the actual collision.

For example let \(E=o(n)\), take \(m=o(n)\) with \(m/(E+1)\to\infty\), and \(r=o(n)\). The [random partition with short returns removed](how-many-independent-primitive-returns-one-fair-binary-word-can-flip.md) gives \(b=\lceil n/m\rceil\), \(d_0=o(n)\), and an increasing cutoff \(K=\lfloor c_{C,\kappa}(\ln(n/m)/\ln\ln(n/m))^{1/4}\rfloor\). To check the parameters, in a uniform permutation partition a specified \(k\)-site support falls inside one mask with probability at most \((m/n)^{k-1}\). The expected number of primitive supports in single bins of arities through \(K\) is at most \(n\sum_{k=2}^K(m/n)^{(k-1)/2}=o(n)\) by the prescribed-sum bound. Delete one site from each. Formula (4) with \(t\to\infty\), \(t=o(n)\), now supplies \(\exp((\ln2/2-o(1))n)\) distinct unions even after the adaptive deletions, and a union covering \((1/2-o(1))n\) sites. The upper count for all signed subreturns on the observed difference is \(2^{|T|}=\exp((\ln2/2+o(1))n)\). This quantifies how a near-maximal count in one sparse arity range can coexist with the short pieces detected in (3). The proof reuses the actual masked-fiber and antipodal estimates; it places no bound on the number of large primitive patterns over all tapes and does not yield a uniform positive rate without further control on those patterns.

## Two refinements independent of the collision rate

For the upper obstruction in (3), one can characterize convergence in probability without an entropy hypothesis. For a prescribed signed template on support \(S\) with \(|S|=k\le K\), its conditional probability of appearing in either orientation is exactly \(2\cdot4^{-k}q_{S^c}/q\). Here \(q_{S^c}\) is the fair collision probability on the complementary sites. Adding independent binary digits decreases the squared norm of an endpoint law, so \(q_{S^c}\ge q\). Take the disjoint translates from (3) and sum expectations. All the copies simultaneously realized can be completed to one decomposition. In particular
\[
        \mathbb E[M_K(W)\mid A]\ge 2\cdot4^{-K}h/K^2 .
\]
Since \(0\le M_K(W)\le n\), (3)'s deterministic upper and this lower imply that, for fixed \(C,\kappa,K\), \(M_K(W)/n\to0\) in bridge probability if and only if \(h/n\to0\), at every collision rate. The normalization here is by the original number of sites. The exponential conclusion of (3) still applies when \(E=o(h)\).

The local lower probability in (1) can also use the rank of the constraints. Let \(V_i\subset\mathbb Q^{N_i}\) be the row span of the oriented primitive signed rows of arity at most \(K\) through \(i\), and put \(r_i=\dim V_i\). At \(p>K^{D/2}\), no coordinate vector \(e_j\) of \(N_i\) belongs to \(V_i\): an integral basis minor has nonzero determinant of absolute value at most \(K^{r_i/2}\), so a rational inclusion would persist modulo \(p\), contradicting the nonzero value \(x^j\) annihilated by those rows. Over the complex numbers the same nonvanishing follows by evaluation. The real quotient by the row span therefore has a coordinate basis containing the image of \(e_i\). Reveal the differences on these \(|N_i|-r_i\) basis sites. Whenever \(i\) is occupied, some real linear functional gives strictly positive value on every signed active basis vector, by prescribing its values on the basis. Perturb it slightly so that it is nonzero also on every other coordinate vector. On each of the remaining \(r_i\) sites, zero or the favorable sign has independent probability \(3/4\). Among such realizations the functional is positive on every active signed term in \(N_i\), excluding any observed short primitive through \(i\). Thus (1) holds with
\[
                  s=\frac{1}{2n}\sum_i(3/4)^{r_i}.
\]
Indeed the read-\(D\) bound gives \(\prod_i(1-s_i+s_i e^{-Du})^{1/D}\) for \(s_i=(3/4)^{r_i}/2\), and concavity of the logarithm bounds this by \((1-s+s e^{-Du})^{n/D}\).
