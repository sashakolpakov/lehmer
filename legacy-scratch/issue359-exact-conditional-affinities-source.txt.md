## The loss after conditioning on the common lattice

At every degree-preserving step let «p_j=\pi_j(S_j)», where «\pi_j» is the normalized square of the native signed return law «\nu_j» at that step. Put «\pi_j^\circ=\pi_j(\,\cdot\mid S_j)» and let «a_j^\circ» be the Hellinger affinity of «\pi_j^\circ» and its pushforward by «\beta_j». The mass at zero is positive, so these conditional laws and logarithms are defined. The native law «\pi_j» and its pushforward meet only on «S_j» and both assign it mass «p_j», since multiplication by «\beta_j» preserves «S_j». Factoring this mass out of the Hellinger sum gives «a_j=p_j a_j^\circ». Thus the original entropy satisfies the exact identity

<MATH>
 E_M(\alpha)=T+A_R+I_R,\qquad
 A_R=\sum_{j\in\mathcal J}e_j(-\ln p_j),\qquad
 I_R=\sum_{j\in\mathcal J}e_j(-\ln a_j^\circ).                          \tag{8}
</MATH>

The membership cost obeys «-\ln p_j\le\ln|Q_j|». Indeed «\widehat\nu_j» is a product of nonnegative even powers of cosines on the native character torus. The Fourier coefficient «\widehat\pi_j(\chi)» is the convolution of «\widehat\nu_j» with itself, divided by the positive coefficient at zero, and hence is nonnegative for every character. Fourier inversion on the finite quotient in (1) gives «p_j=|Q_j|^{-1}\sum_\chi\widehat\pi_j(\chi)\ge1/|Q_j|», since the trivial term equals one. This is an upper bound on the exact loss from testing membership in the common parity lattice.

For the tail write «U_{r,\ell}(\beta)» for the probability that two independent sums of «r» fair length-«\ell» words have equal value at «\beta». The exact split gives «a_j=U_{r,2w_j}(\beta_j)/U_{2r,w_j}(\beta_j^2)» for «r=r_j». Its denominator is at most one. All «2w_j» raw stacked digits in two inputs agree with probability «\exp(-2w_j b(r))», so «-\ln a_j\le2w_j b(r)». Both terms «-\ln p_j» and «-\ln a_j^\circ» are nonnegative and bounded by this same loss. Applying (4) at the stopping time in (5), then summing the dyadic tail as in (6), gives for «1\le s\le R» dyadic

<MATH>
 \frac{A_R}{dR}\le\frac{g_0}{2R}+\frac{sH}{R}
                       +C\frac{\ln(2s)}{s},\qquad
 \frac1M\sum_{s\le r<R}e_j(-\ln a_j^\circ)
                       \le C\frac{\ln(2s)}{s}.                           \tag{9}
</MATH>

If «R\to\infty», «H» is bounded and «\max(g_0,0)=o(R)», the same choice of «s» as in (7) gives «A_R=o(M)». Since «T\le2d b(R)=o(M)», it follows that «E_M(\alpha)/M-I_R/M\to0». This also holds at every fixed algebraic unit as the width grows. For a fixed nontorsion unit the reflected native collision bound gives «E_M(\alpha)\ge M I(H)» with «I(H)>0». Thus in that case the conditional affinities carry a positive rate, and (9) shows that a positive proportion of it must occur at bounded effective strides. Neither the bound on common-lattice membership nor the tail estimate supplies a uniform lower bound on the conditional loss as the source varies. [Reflected native collision bound](../research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md#bounding-codimension-from-the-word-itself).
