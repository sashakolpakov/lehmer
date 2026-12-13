# The fair collision cost of many nonrepeating power bases

Place independent fair binary digits in any \(L\) disjoint intervals of \(d\) consecutive powers of a nontorsion algebraic unit of degree \(d\). Write \(E\) for minus the logarithm of the probability that two independent endpoints coincide, and let \(b_L=-\ln[4^{-L}\binom{2L}{L}]\). There are absolute constants \(c>0,L_0\) such that
\[
                   E\ge d b_L+c d  \qquad(L\ge L_0).                 \tag{1}
\]
This is a strict gain over the exact collision entropy of repeating the same basis \(L\) times. The offsets can be chosen adversarially. For consecutive intervals with \(L\to\infty\), the [many-prime grid](fair-binary-growth-from-several-prime-directions-at-common-precision.md) provides a stronger global lower bound. The measurements in (1) use just the specified intervals. The earlier [strict two-block fair bound](../../solved-conjectures/research/lehmer-mahler-measure/a-strict-collision-bound-for-two-consecutive-power-bases.md) and [arbitrarily many blocks for distinct support](../../solved-conjectures/research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md) concern different comparisons.

There is a finite-prime version requiring only collision preservation in one direction. Fix an odd prime \(p\), \(x\in\mathbb F_p^\times\), and the indicated intervals in \([0,N)\). Suppose there are \(d\) distinct \(y\in\overline{\mathbb F}_p^\times\) of orders greater than \(2N\) such that every signed difference on those sites vanishing at \(x\) vanishes at each \(y\). At every such prime with \(p>2L^2\),
\[
                  E(x)\ge d b_L+ c d/\ln(2L) \qquad(L\ge L_0).       \tag{2}
\]
In particular the hypotheses on \(p,L\) are compatible with the original logarithmic word. Adding other independent bits only improves the collision exponent. A faithful native comparison on the indicated intervals transfers the stronger (1).

## Observing extra variance in a projection

Write \(P_m(j)=4^{-m}\binom{2m}{m+j}\), zero outside \([-m,m]\), and write \(\pi_m(j)=P_m(j)^2/P_{2m}(0)\). Let \(v=m/4\) and \(t=1/4\). The following test is uniform in the integer coefficients. For integral \(r\times d\) matrices \(B\) with two disjoint nonsingular \(r\)-column minors, let \(X\) have independent coordinates with law \(\pi_m\), and \(Y\) have law \(\pi_m^{\otimes r}\). For the Hellinger affinity \(\mathcal A(\mu,\nu)=\sum_z\sqrt{\mu(z)\nu(z)}\),
\[
    \mathcal A(\mathcal L(Y),\mathcal L(BX))
         \le [(8/9)^{1/4}+o(1)]^r.                                   \tag{3}
\]
The same holds at \(p>2L^2,\ L=2m\), if the two minors are invertible over \(\mathbb F_p\) and all coefficients are in \(\mathbb F_p\).

Indeed put \(g(z)=\exp[-t z^2/(2v)]\), periodizing by \(p\mathbb Z\) in the finite case. Weighted Cauchy–Schwarz bounds the squared affinity by
\[
  [\mathbb E\, g(Y_1)^{-1}]^r\,
                          \mathbb E\prod_{i=1}^r g((BX)_i).
\]
The first one-site factor is at most \((1-t)^{-1/2}+o(1)\). For the second expectation, Fourier inversion on the circle, or the \(p\)-point grid with normalized counting measure, gives the bound
\[
 \left(\|\widehat g\|_{1+2t}
               \|\widehat\pi_m\|_{2+1/t}^{\,2}\right)^r .
\]
Here Fourier transforms of sequences are unnormalized. Discard the other columns using \(|\widehat\pi_m|\le1\). Each minor pulls back Haar measure to Haar measure in the integral, since a nonsingular integer matrix maps the torus onto itself, or permutes the finite torus in the finite case. Apply Hölder to the two minors and the transform of the test, which is nonnegative.

For completeness, Stirling's formula gives \(\sqrt v\,\pi_m(\lfloor\sqrt v\,u\rfloor)\to (2\pi)^{-1/2}e^{-u^2/2}\). The successive binomial ratios give \(P_m(j)/P_m(0)\le \exp[-j^2/(m+1/2)]\), which dominates the weighted first expectation. In the Fourier variable \(w=2\pi\sqrt v\,\xi\) the characteristic function tends to \(e^{-w^2/2}\). It is bounded by \(C e^{-c m\|\xi\|^2}\): the Fourier transform of \(P_m^2\) is the circle convolution of two copies of \(\cos^{2m}(\pi\xi)\), bounded by convolving Gaussian envelopes and dividing by \(P_{2m}(0)\asymp m^{-1/2}\). Poisson summation gives \(\widehat g(\xi)=\sqrt{2\pi v/t}\sum_{j\in\mathbb Z}\exp[-2\pi^2v(\xi-j)^2/t]\), on both character domains. Thus the product of the three norms tends to \((1+2t)^{-1/2}\): the Gaussian powers in all three norm integrals have the identical exponent \(-(2+1/t)w^2/2\). The mesh of the scaled prime grid tends uniformly to zero, and the same envelopes control its tails. Taking the square root and using \((1-t)(1+2t)=9/8\) proves (3).

If the coefficients are in a finite extension \(K/\mathbb F_p\), (3) still applies to the comparison with \(Y\) on the scalar coordinates. In each row independently choose an \(\mathbb F_p\)-linear map \(K\to\mathbb F_p\) fixing scalars. In a basis starting with 1 the remaining basis values of this map are free variables. The product of the two minor determinants is a nonzero polynomial in them: evaluating the free variables at the corresponding original basis elements over \(K\) returns the two original minors. Each variable has degree at most two. Since \(p>2\), some scalar choice leaves both minors nonzero. This projection fixes \(Y\); taking a joint image can only increase affinity.

## Pairing entire blocks

For even \(L=2m\) write \(F_i\) for the product of \(\cos^2(\pi\cdot)\) evaluated on the phases of block \(i\) on the character group. The fair collision probability is \(\int\prod_i F_i\). Hölder bounds it by the geometric mean over all unordered pairs of \(\int(F_iF_j)^m\), since each block belongs to \(L-1\) pairs. In either characteristic, in the first basis write \(B\) for the matrix of the second. Fourier inversion gives the exact pair integral
\[
          P_{2m}(0)^d\,
          \mathcal A(\pi_m^{\otimes d}, B_*\pi_m^{\otimes d}).
\]
Indeed the two unnormalized laws are products of \(P_m\) on the respective bases, and \(P_m\) is symmetric. The finite-characteristic basis coordinates are in the splitting field of the \(d\) marked residues. The joint evaluation on those residues has collision probability at least that at \(x\), which suffices.

We use the [two-minor and commutator lemmas](../../solved-conjectures/research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#a-quantitative-bound-for-two-bases). At rank distance \(k\) from the nearest monomial matrix over the coefficient field, \(B\) has two disjoint column minors on a common set of at least \(k/6\) rows, both invertible. Over the rationals, multiplication by a power separating the two intervals has distance greater than \(d/8\) from every rational monomial matrix: a positive power of a nontorsion algebraic unit cannot be rational. Apply (3) after observing those rows for a gain \(c d\) in each pair, proving (1) for even \(L\).

In the finite algebra the commutator lemma gives distance greater than \(d/8\) from every *signed* permutation: for a separation \(h\ge d\) and \(|u|<d\), every marked residue to the power \(h-u\) differs from both signs because \(0<h-u<N\). Minimize \(k=\mathrm{rank}(B-M)\) over monomial matrices over the finite splitting field. If \(k\ge c_0d/\ln(2L)\), (3) and the minor lemma give (2). Otherwise project modulo the image of \(B-M\), so the two laws now compare the identity and \(M\). Choose \(k\) pivot rows on that image. Quotient coordinates consist of the \(d-k\) remaining coordinates each corrected by a linear combination of those pivots. For each law condition on the \(k\) input digits feeding the pivots (after permuting the source coordinates for \(M\)). The two conditional laws are translated products in the surviving coordinates. Expanding square roots of mixtures by \(\sqrt{\sum a_i}\le\sum\sqrt{a_i}\) costs at most \((2m+1)^k\) in affinity, since each side has at most this many conditioning states and its square-root weights sum to at most \((2m+1)^{k/2}\).

There are more than \(d/8-2k\) surviving diagonal coefficients \(c_i\notin\{1,-1\}\) by the signed distance. For each such coordinate, uniformly in the translation, the scalar affinity of \(\pi_m\) and the translated \(c_i\pi_m\) (multiplicative pushforward) is at most \(\sqrt{2/5}+o(1)\). The maximum occurs at zero translation: the square roots of the masses are positive multiples of \(P_m\), whose additive Fourier transform on the scalar line, hence on the extension field, is nonnegative. At zero the contributing pairs in \([-m,m]^2\) with \(a=c_i b\) are on a single rational line. Any two have determinant divisible by \(p\) and absolute determinant at most \(2m^2<p\). If a nonzero pair exists, the primitive direction has two nonzero coordinates, one of size at least two since \(c_i\ne\pm1\). Unimodality now bounds its affinity by \(\sum_j P_m(j)P_m(2j)/P_{2m}(0)\to\sqrt{2/5}\) by the same Gaussian limit. If no pair exists the single zero term tends to zero. The remaining coordinates have affinity at most one. For small enough fixed \(c_0>0\) this gives an exponentially small pair affinity \(e^{-c d}\), even after paying the mixture cost. This completes the finite-prime argument for even \(L\). For odd \(L\) drop any one interval; the loss in the reference value is only \(d(b_L-b_{L-1})=O(d/L)\), absorbed into the stated corrections.

## A uniform degree-sized gain at the original prime

The logarithmic loss in (2) can be removed by counting which relative positions could produce the unfavorable scalar coefficients. Under exactly the hypotheses of (2),
\[
                        E(x)\ge d b_L+c' d                               \tag{4}
\]
with an absolute constant. The estimate in (2) was obtained from every pair of blocks individually. For (4) it is enough to control the geometric mean over pairs.

Call a nonzero scalar cheap if it is the residue of a rational number with numerator and denominator of absolute value at most \(T=\lfloor L^{1/4}\rfloor\). These scalars form a subset of \(\mathbb F_p^\times\) of size \(O(T^2)\), containing both signs. For a marked root \(y\) and a pair of starts separated by \(h>0\), call the root bad for the pair if \(y^{h-u}\) is cheap for some \(|u|<d\). Fix the earlier start. For each scalar there is at most one possible exponent \(h-u\in[1,N-1]\), by the order condition. The later starts lie at least \(d\) apart, so a given exponent allows at most two later starts. Thus a fixed root is bad on \(O(LT^2)\) unordered pairs. Summing over roots, all but \(O(T^2/L)\) of the pairs, as a fraction of their total number, have at most \(d/16\) bad roots.

For each such pair the distance of \(B\) from every monomial matrix with cheap entries is greater than \(d/16\). To see this, let \(k'\) be its distance from one such matrix and \(a\le d/16\) the number of bad roots. In the [commutator proof](../../solved-conjectures/research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#multiplication-by-a-separated-power) a class has a common displacement \(u\) and scalar \(c\). Its difference columns are the corresponding independent basis powers multiplied by an element with kernel dimension at most \(a\), since \(T^{h-u}-c\) is nonzero on all good roots in the squarefree evaluation algebra. The class size is at most \(k'+a\). The same commutator count therefore gives
\[
  \sum_{j\ge1}(d-4k'-2j)_+\le d(k'+a-1)/2 .
\]
If \(k'\le d/16\), putting \(v=d-4k'\) bounds the left side below by \((v^2-2v)/4\), contradicting the right side, even at \(d=1\).

Let \(k\) again be the least distance to *any* monomial matrix. If \(k>d/1024\), use (3). For \(k\le d/1024\), after quotienting there are more than \(d/16-2k\) remaining coefficients which are not cheap. Their single-coordinate affinity is now at most \(C(m^{-1/2}+1/T)\). Indeed, if any nonzero pair contributes on the rational line used above, one coordinate of its primitive direction has absolute value greater than \(T\). The estimate follows by summing \(C m^{-1/2}\exp(-c T^2 j^2/m)\) over \(j\in\mathbb Z\); the single-origin case obeys the same bound. Translation uniformity was proved above. Thus \((2m+1)^k[C(m^{-1/2}+1/T)]^{d/16-2k}\le \exp(-c d\ln L)\) for all sufficiently large even \(L\). The good pairs form at least half of all pairs, and every other affinity is at most one. Averaging proves (4), also for odd \(L\) by the same one-block deletion.
