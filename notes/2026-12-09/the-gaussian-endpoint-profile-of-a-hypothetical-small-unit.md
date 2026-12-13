# The Gaussian endpoint profile of a hypothetical small unit

Let \(P\) be the minimal polynomial of a nontorsion algebraic unit \(a\), \(H=\ln M(P)<\ln2\). At a root \(x\bmod p\), use \(n=\lceil\log_2p\rceil\) and sample \(h\bmod p\) with probability proportional to \(\prod_{i<n}(2-\cos(2\pi hx^i/p))^{-1}\). Write \(\theta_i=\arg\exp(2\pi i h x^i/p)\in[-\pi,\pi]\). For any hypothetical sequence of such units with \(H\downarrow0\), take the reducing-prime limit first at each fixed unit. Then
\[
 (\theta_0,\theta_{n-1})/\sqrt{2H}\quad\Longrightarrow\quad
                       (G_1,G_2),                                       \tag{1}
\]
where the limits on the right are independent standard normals. More precisely the limsup of the error against any fixed bounded continuous test over all reducing primes tends to zero with \(H\). Under the law reweighted by the endpoint deficit \(1-\cos\theta_0\), the first limiting coordinate instead has density \(y^2e^{-y^2/2}/\sqrt{2\pi}\), still independent of the second. Thus the frequencies responsible for the endpoint loss have angular scale \(\sqrt{2H}\).

There is an equivalent prediction for the actual integer counts at these marks. For any fixed real \(s,t\), take integers \(k,l\) nearest to \(s/\sqrt{2H},t/\sqrt{2H}\). In the same limit,
\[
 \frac{C_n(k+l x^{n-1})}{C_n(0)}
                       \longrightarrow e^{-(s^2+t^2)/2}.                \tag{2}
\]
The right side is strictly between zero and one whenever \((s,t)\ne(0,0)\). This provides a count test at the scale where an individual near-one endpoint ratio changes by an amount of order one.

## A directional derivative of the native Fourier density

First use Haar measure on the native torus dual to \(\mathbb Z[a]\), tilted by the same product at width \(N\). Write \(v_i\in\mathbb Z^d\) for the power \(a^i\) in its power basis, and \(G_N=\sum_{i<N}v_iv_i^{\mathsf T}\) for \(N\ge d\). Work in radian coordinates with \(\theta_i=v_i^{\mathsf T}z\bmod2\pi\). The endpoint leverage \(\ell_N=v_0^{\mathsf T}G_N^{-1}v_0\) decreases with \(N\). Deleting either endpoint gives the same Gram determinant, because multiplication by \(a\) is unimodular. Thus both endpoint leverages equal \(\ell_N=1-\det G_{N-1}/\det G_N\) for \(N>d\). In particular
\[
                       \ell_N\downarrow 1-e^{-2H}.                       \tag{3}
\]
Indeed \(N^{-1}\ln\det G_N\to2H\). In embedding coordinates the rows of the power matrix are \((1,\lambda,\ldots,\lambda^{N-1})\) for the distinct conjugates \(\lambda\). Divide each expanding row by \(\lambda^{N-1}\) and each neutral row by \(\sqrt N\). Their Hermitian Gram matrix tends to a positive definite block diagonal limit. The contracting and expanding blocks are the Gramians of the corresponding square-summable geometric sequences, read forwards and backwards respectively. The neutral block is the identity, by summing the geometric series for distinct unit-circle roots. Cross-block entries tend to zero by the same geometric sums. The embedding change of basis has a fixed nonzero determinant. Now take the Cesàro mean of the logarithms of the successive determinant ratios to get (3).

For either endpoint \(v\), take \(w=G_N^{-1}v/\ell_N\). It satisfies \(w^{\mathsf T}v=1\) and \(\sum_i(w^{\mathsf T}v_i)^2=1/\ell_N\). For the probability density \(\rho\) put \(S=\partial_w\ln\rho\). Periodic integration by parts gives
\[
 \mathbb E S^2=\mathbb E(-\partial_w^2\ln\rho)
 =\sum_i(w^{\mathsf T}v_i)^2\mathbb E V''(\theta_i)\le1/\ell_N,
 \quad V(\theta)=\ln(2-\cos\theta).
\]
Here \(V''=(2\cos\theta-1)/(2-\cos\theta)^2\le1\). For the endpoint angle \(\theta\) set \(e=1-\cos\theta\), \(D=\mathbb E e\). Both endpoints have \(D=e^{u_N}-1\to e^{g(P)}-1\le e^H-1\), and \(D/H\to1\) in the fixed-source-first small-height limit. [Last-increment identity](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md) · [Exponential approximation of \(g(P)\) by \(H\)](how-flat-the-resolvent-count-is-at-interior-powers.md)

Let \(Y=\sin\theta/\sqrt{2H}\). Integration by parts gives \(\mathbb E[S\sin\theta]=-\mathbb E\cos\theta\). Since \(\sin^2\theta=2e-e^2\), this gives two estimates with absolute implicit constants:
\[
 \begin{split}
 \mathbb E(\sqrt{2H}\,S+Y)^2
    &\le 2H/\ell_N-2(1-D)+D/H,\\
 \mathbb E e^2 &\le 2D-\ell_N(1-D)^2 .
 \end{split}                                                             \tag{4}
\]
For the second line use Cauchy–Schwarz on \(\mathbb E[S\sin\theta]\). Substituting (3) and \(D\le e^H-1+o_P(1)\) gives limsups \(O(H)\) and \(O(H^2)\), respectively. Since \(|\theta|^2\le C e\) and \(|\theta-\sin\theta|\le C|\theta|^3\), replacing \(Y\) by the rescaled principal angle costs \(O(H)\) in mean absolute distance after the width limit.

## Independence at the two ends

For \(N>d+1\), the squared cross term \((v_0^{\mathsf T}G_N^{-1}v_{N-1})^2\) equals \((1-\ell_N)(\ell_{N-1}-\ell_N)\). This follows by deleting \(v_{N-1}\) via the rank-one inverse formula and evaluating on \(v_0\). Thus at a fixed \(P\), either endpoint tangent acts on the opposite angle with derivative tending to zero.

For the vector of normalized sines write \(\phi_N(t)=\mathbb E e^{i t\cdot Y}\). Apply each endpoint derivative to the exponential in integration by parts. The first estimate in (4) replaces \(-\sqrt{2H}S_j\) by \(Y_j\) with \(O(\sqrt H)+o_P(1)\) error in expectation against an observable bounded by one. Differentiation of the exponential contributes \(i t_j\cos\theta_j\) on the same coordinate and a quantity tending to zero at fixed \(P,t\) on the other coordinate. Hence on every compact set of \(t\)
\[
 \nabla\phi_N(t)=-t\,\phi_N(t)+O_t(\sqrt H)+o_{P,t}(1).
\]
Integrating on the segment from zero gives the characteristic function of the pair within \(O_t(\sqrt H)+o_{P,t}(1)\) of \(e^{-|t|^2/2}\). This proves the native version of (1). For the endpoint reweighting, \(e/H-Y_1^2=e^2/(2H)\) tends to zero in mean. The second estimate in (4) bounds the fourth moment of \(Y_1\) uniformly, so multiplying by \(Y_1^2\) preserves convergence against bounded continuous tests after truncation. Division by \(D/H\to1\) proves the reweighted assertion.

At the prime width, the mixed Fourier coefficient at any fixed integer pair \((k,l)\) is the normalized geometric-tape probability of the offset \(k+l x^{n-1}\). Use the same offset \(k+l a^{n-1}\) natively. Truncate each geometric digit at \(A n\). A nonzero difference from the target has absolute norm at most \((C A n^2+|k|+|l|)^d e^{nH}<p\) eventually. An additive tail error \(O(n\alpha^{An})\), \(\alpha=2-\sqrt3\), is negligible relative to the lower return bound \(3^{-n/2}\) for sufficiently large \(A\). Thus each joint Fourier coefficient agrees up to \(o_P(1)\), uniformly over the roots at the prime. Trigonometric approximation transfers continuous torus tests, including the normalized sines at fixed \(H\) and the moment in (4). The principal-angle replacement uses that same moment bound, avoiding the cut at \(\pi\). Formula (2) follows by testing the joint law at those rounded frequencies. The integers \(k,l\) are fixed during the prime limit.

## How many sites can have an endpoint-sized deficit?

At depth \(j\) from the left, let \(\ell_{N,j}=v_j^{\mathsf T}G_N^{-1}v_j\). Deleting the first site and applying the rank-one inverse formula in the reverse direction gives at every remaining site
\[
 \ell_{N,j}\ge(1-\ell_N)\ell_{N-1,j-1}.
\]
Indeed \(G_N^{-1}\succeq(1-\ell_N)(G_N-v_0v_0^{\mathsf T})^{-1}\), and dilation identifies the shortened frame. Iterating gives \(\ell_{N,j}\ge\ell_{N-j}\det G_{N-j}/\det G_N\). The same proof from the right handles the opposite end. For \(R=\mathbb E\cos\theta_j\), the Fisher and integration-by-parts estimates give \(R^2\le\ell_{N,j}^{-1}\mathbb E\sin^2\theta_j\le\ell_{N,j}^{-1}(1-R^2)\). Therefore at every fixed \(j\), at all reducing primes in the limit,
\[
 \liminf_{p\to\infty}\left(1-\frac{C_n(x^j)}{C_n(0)}\right)
 \ge 1-\bigl(1+(1-e^{-2H})e^{-2Hj}\bigr)^{-1/2}.                       \tag{5}
\]
The same holds at \(n-1-j\). The transfer argument uses the target \(a^j\) or \(a^{n-1-j}\); the same norm bound applies. Deleting the preceding \(j\) sites can only increase the deficit by cosine correlation positivity, so its limsup is at most \(e^g-1\). In particular every depth \(j=o(1/H)\) has deficit asymptotic to \(H\) in the fixed-source-first limit.

The right side of (5) is at least \(c H e^{-2Hj}\) for small \(H\), with \(c>0\) absolute. The deep interior bound is \(O(\exp[-B(H)L/H])\) with \(B(H)L\to b_*=(5/\mathrm e)\ln((2+\sqrt3)/2)>0\). For any fixed \(0<a_0<b_*/2\), and depths \(j\le a_0/H^2\), the lower bound in (5) exceeds that deep interior scale by a factor tending to infinity as \(H\downarrow0\). Thus reaching the proven deep interior scale requires a boundary region of order at least \(H^{-2}\). The constants governing convergence in the prime at fixed \(P\) can depend on \(P\). [Deep interior estimate](how-flat-the-resolvent-count-is-at-interior-powers.md#exponential-accuracy-from-the-pressure-of-a-gaussian-sum)

## A single limit in which the degree may grow

There is also a conclusion at every reducing prime along a moving family. Suppose \(n=\lceil\log_2p\rceil\), \(H\to0\), and \(d\ln(2n)=o(nH)\). Form the native Gram matrix at this actual width and put
\[
 \gamma_n=\frac{v_0^{\mathsf T}G_n^{-1}v_{n-1}}{\ell_n}\in[-1,1].
\]
For every fixed \(T>0\) one has, uniformly for integers \(|k|+|l|\le T/\sqrt H\),
\[
 \frac{C_n(k+l x^{n-1})}{C_n(0)}
     =\exp[-H(k^2+2\gamma_n k l+l^2)]+o_T(1).                          \tag{6}
\]
In particular the single endpoint count has Gaussian profile in this simultaneous limit, with no requirement that a prime exceed a cutoff depending on the field. The formula retains the correlation between endpoints at the observed width.

To check this uniformly, write \(\varepsilon_n=C d\ln(2n)/n\). Decreasing native increments and the degree-explicit packing estimate give \(u_n\le-\ln Z_n/n\le H+\varepsilon_n\). Monotonicity and (3) give \(\ell_n\ge1-e^{-2H}\) without any rate of convergence in \(n\). Thus (4) bounds the squared score residual by \(O(H+\varepsilon_n/H)\) and \(\mathbb E e^2\) by \(O(H^2+\varepsilon_n)\), while \(\mathbb E e=O(H)\). The principal-angle replacement has error \(O(\sqrt{H^2+\varepsilon_n})\) in mean after scaling, by Cauchy–Schwarz on \(e^{3/2}\). In the joint characteristic-function calculation the two off-diagonal derivatives are exactly \(\gamma_n\). Therefore, uniformly on compact \(t\) sets, the native characteristic function approaches \(\exp[-(t_1^2+2\gamma_n t_1t_2+t_2^2)/2]\). Integration along rays gives this directly even for correlation approaching either endpoint of \([-1,1]\). Testing at \(t=\sqrt{2H}(k,l)\) gives the desired native ratio. [Degree-explicit packing bound](how-flat-the-resolvent-count-is-at-interior-powers.md)

The degree hypothesis gives \(1/\sqrt H\le n\) eventually. Truncate the actual two tapes at \(A n\) with a sufficiently large absolute \(A\). For the targets in (6) the logarithm of the norm of a nonzero difference is at most \(nH+d\ln(C A n^2+|k|+|l|)=o(n)<\ln p\). The tail-to-zero-atom ratio is exponentially small uniformly. Thus the native and field ratios differ by \(o(1)\) at all the indicated targets, completing the proof of (6).

At every moving width with \(d\ln(2n)=o(nH^2)\), one in fact has \(\gamma_n\to0\), so (6) factorizes. Hadamard's inequality on the embedding rows gives \(\det G_N\le N^d e^{2NH}/|\operatorname{disc} P|\le N^d e^{2NH}\). Also \(\det G_d=1\) in the power basis. The decreasing determinant increments \(-\ln(1-\ell_N)\) approach \(2H\) by (3). Bounding the last such increment by the average from \(d+1\) to \(n-1\) shows \(0\le\ell_{n-1}-(1-e^{-2H})\ll d\ln(2n)/n\) when \(n\ge2d+2\) and \(H\) is small. The cross-term identity then gives \(|\gamma_n|\ll\sqrt{d\ln(2n)/n}/H=o(1)\).
