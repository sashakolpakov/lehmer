# The squared affinity and the one-bit score of ordinary subset counts

At an odd prime \(p\) take \(x\in\mathbb F_p^\times\), \(n\) ordinary independent fair bits on the sites \(1,x,\ldots,x^{n-1}\), and \(1\le m\le n\). For a binary prefix \(w\) on the first \(m\) sites let \(\mu_w(y)\) be its conditional endpoint probability. It is an integer suffix count divided by \(2^{n-m}\). For two independent fair prefixes define
\[
 A(w,w')=\sum_y\sqrt{\mu_w(y)\mu_{w'}(y)},\qquad
 B^{(z)}_{n,m}=\mathbb E_{w,w'} A(w,w')^z\quad(z>0).
\]
For \(z=2\), use the same two candidate prefixes for both observations. Given the honest candidate, append two independent fair suffixes. The affinity between the resulting two joint laws, according to which candidate was honest, is exactly \(B^{(2)}_{n,m}\).

At every such prime and width the ordinary support obeys
\[
 |S_n(x)|\ \ge\ (B^{(2)}_{n,m})^{-n/(2m)}.                              \tag{1}
\]
Indeed \(\mathbb E A\le\sqrt{\mathbb E A^2}\) and the one-observation support inequality gives \(|S_n|\ge(\mathbb E A)^{-n/m}\). In particular \(B^{(2)}_{n,m}\le1/2\) certifies \(2^{n/(2m)}\) distinct sums. [The one-observation inequality](what-two-random-prefixes-reveal-in-the-ordinary-subset-counts.md)

## The same two prefixes across observations

Suppose \(x\) reduces an algebraic unit \(a\) of degree \(d\) and logarithmic Mahler measure \(H>0\), and put \(n=\lceil\log_2p\rceil\). In the simultaneous limit take \(H\to0\) and \(\varepsilon=d\ln(2n)/n=o(H)\). One can instead take the prime-width limit first at each fixed source with \(H<\ln2\), then let \(H\to0\). Both statements are uniform over its roots at the prime. They hold natively under the same width limits. For each fixed \(z>0\), if \(mH\to t\in(0,\infty)\), then
\[
 B^{(z)}_{n,m}=\det(I+zL/2)^{-1/2}+o(1),\qquad
 B^{(2)}_{n,m}=e^{-mH}+o(1).                                             \tag{2}
\]
Here \(v_i\) is the power-basis column of \(a^i\), \(C_j=\sum_{i=j}^{n-1}v_iv_i^{\mathsf T}\), and \(L=C_m^{-1/2}(C_0-C_m)C_m^{-1/2}\). In these regimes \(n-m>d\) eventually. Native fibers and their subdivisions by any prefix agree with the prime fibers, since a nonzero signed difference has positive integral absolute norm at most \((2n)^d e^{nH}<p\).

Use sign prefixes, an affine change of both the inputs and the observation. Put \(s_w=\sum_{i<m}w_i v_i\), \(h=C_m^{-1/2}(s_w-s_{w'})\). In fact the approximation holds before averaging over the two candidates:
\[
            \mathbb E_{w,w'}\left| A(w,w')-e^{-\|h\|^2/8}\right|=o(1).   \tag{3}
\]
To see this, multiply the joint affinity density of the two candidate experiments by an arbitrary real test \(F(w,w')\) with \(|F|\le1\). Given the observed endpoint \(Y=y\), approximate the honest prefix posterior by the probability proportional to \(2^{-m}\exp[-\|C_m^{-1/2}(y-s_w)\|^2/2]\). Its mean relative entropy error is \(r\le C m(\varepsilon+(H+\varepsilon)^2)\), by the finite Gaussian comparison. The joint laws \(P_0,P_1\) with either ordering then have comparison laws \(Q_0,Q_1\) at total variation distance \(\delta\le\sqrt{r/2}\). Cauchy–Schwarz bounds the integral of the absolute difference of their square-root products by \(O(\sqrt\delta)\), including the test \(F\). [Posterior bound and tail leverages](what-two-random-prefixes-reveal-in-the-ordinary-subset-counts.md#approximating-the-posterior-of-the-whole-prefix)

The square-root product of the comparison laws is their arithmetic mean times \(\operatorname{sech}(\ell/2)\), where \(\ell\) is the comparison log odds. Integrating the bounded test \(F\operatorname{sech}(\ell/2)\) back under the mean true law costs \(O(\delta)\). With \(w\) honest and the two prefixes fixed, its odds in favor of \(w\) are \(\ell=\|h\|^2/2+\|h\| Z\). For \(h\ne0\), \(Z\) is a sum of independent suffix signs of variance one whose largest coefficient has modulus \(O(\sqrt{H+\varepsilon})\). The scalar Berry–Esseen bound applies uniformly. The hyperbolic secant as a function of \(Z\) has total variation at most two, and is identically one if \(h=0\). For a standard Gaussian \(Z\), its expectation is \(e^{-\|h\|^2/8}\): the two equal-covariance Gaussian shifts have this affinity, and reflection interchanges the two honest cases. The same comparison holds with \(w'\) honest. Taking the supremum over \(F\) proves (3).

Raising numbers in \([0,1]\) to a fixed positive power preserves the vanishing mean error in (3). The Gaussian replacement of the prefix differences gives \(\mathbb E e^{-z\|h\|^2/8}=\det(I+zL/2)^{-1/2}+o(1)\). Indeed their covariance is \(2L\), their largest summand norm is \(O_t(\sqrt{H+\varepsilon})\), and the trace of \(L\) is bounded in terms of \(t\). The third directional derivatives of the Gaussian test are bounded uniformly in the dimension. For \(z=2\), \(\ln\det(I+L)=\ln(\det C_0/\det C_m)=2mH+O(m\varepsilon)\), which proves the second conclusion of (2).

The first \(m\) with \(B^{(2)}_{n,m}\le1/2\) satisfies \(mH\to\ln2\) in either order of limits. Squared affinity is separately concave in its two probability vectors: expanding the square leaves linear terms and nonnegative multiples of \(\sqrt{p_i p_j}\) in either vector. Refining the prefixes independently therefore decreases the mean squared affinity by two applications of Jensen's inequality. Test (2) at \(m=\lfloor(\ln2\pm\alpha)/H\rfloor\), then send \(\alpha\downarrow0\).

## The imbalance between two integer counts at one site

Write \(\mu_+,\mu_-\) for the endpoint laws with the first sign prescribed. Under the true endpoint law \(\bar\mu=(\mu_++\mu_-)/2\) form the observable
\[
 M(y)=\frac{\mu_+(y)-\mu_-(y)}{\mu_+(y)+\mu_-(y)}.
\]
In the original binary coordinates the numerator and denominator are the difference and the sum of the two suffix counts at \(x^{-1}(y-1)\) and \(x^{-1}y\). Only occupied endpoints are sampled. In the same simultaneous or iterated small-height regimes, with exactly one site prescribed,
\[
 \frac{M(Y)}{\sqrt{2H}}\ \Rightarrow\ {\cal N}(0,1),\qquad
 \|\mu_+-\mu_-\|_{\rm TV}\sim2\sqrt{H/\pi},\qquad
 1-\sum_y\sqrt{\mu_+(y)\mu_-(y)}\sim H.                                 \tag{4}
\]
The first absolute moment and second moment of the normalized score also converge. In particular the optimal rule in the two independent one-bit candidate experiment succeeds with probability \(1/2+\sqrt H/(2\sqrt\pi)+o(\sqrt H)\). The chance that the two candidates coincide is exactly \(1/2\).

In sign and power-basis coordinates the comparison posterior has mean \(\tanh J\), with \(J=v_0^{\mathsf T}C_1^{-1}Y\). Conditional Pinsker gives \(\mathbb E(M-\tanh J)^2\le2r=o(H)\) at \(m=1\). Set \(\lambda=v_0^{\mathsf T}C_1^{-1}v_0=\det C_0/\det C_1-1=2H+O(H^2+\varepsilon)\). Under the true word law \(J=\lambda\xi_0+\sqrt{\lambda} Z\), with \(\xi_0\) an independent fair sign and \(Z\) the standardized suffix projection above. Its Gaussian limit follows from Berry–Esseen, and its sub-Gaussian moment bounds hold at every width. The inequality \(|\tanh J-J|\le C|J|^3\) implies \(\mathbb E(\tanh J-J)^2=O(H^3)\). Thus the normalized score differs in mean square by \(o(1)\) from \(J/\sqrt{2H}\), which has bounded fourth moments and second moment tending to one.

It follows that \(M^2/H\) is uniformly integrable, as its difference in mean absolute value from \(J^2/H\) tends to zero. Now \(\|\mu_+-\mu_-\|_{\rm TV}=\mathbb E|M|\), and their affinity deficit is \(\mathbb E[M^2/(1+\sqrt{1-M^2})]\). Since \(M\to0\) in probability, the latter equals \(\tfrac12\mathbb E M^2+o(H)\). This proves (4) for the ordinary counts.
