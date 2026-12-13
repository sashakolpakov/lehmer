# The sharp cubic cost of predicting ordinary prefix bits

Let \(\alpha\) be a nontorsion algebraic unit of degree \(d\) and logarithmic Mahler measure \(H\). Observe the endpoint of \(n\) independent fair bits on \(1,\alpha,\ldots,\alpha^{n-1}\). Replace bits by fair signs \(\xi_j\) by the known affine change of the endpoint. Write \(v_j\) for the integral power-basis column of \(\alpha^j\). After revealing \(i\) signs, the remaining observed endpoint and its covariance are
\[
 Y_i=\sum_{j=i}^{n-1}\xi_jv_j,\qquad C_i=\sum_{j=i}^{n-1}v_jv_j^{\mathsf T}.
\]
At this residual use \(q=v_i^{\mathsf T}C_i^{-1}v_i\), \(z=v_i^{\mathsf T}C_i^{-1}Y_i\) and predict sign \(s=\pm1\) with probability
\[
 {\cal L}_i(s\mid Y_i)=\frac{\exp(sz/(1-q))}{2\cosh(z/(1-q))}.
\]
These are the posterior odds of one fair sign against a Gaussian with the covariance of its actual suffix. Running these predictions successively defines a probability \(Q_y\) on ordered prefixes at each observed endpoint. Its conditionals are specified even after a prefix that cannot occur at that endpoint. Let \(\pi_y\) be the true prefix posterior.

Put \(\epsilon=d\ln(2n)/n\). For \(m\le n/2\), \(n\ge 8d+8\) and \(H+\epsilon\) below an absolute constant,
\[
 \mathbb E_Y D_{\rm KL}(\pi_Y\|Q_Y)
       \le m\left[\frac23 H^3+C(H^4+\epsilon)\right].                 \tag{1}
\]
The constant is absolute. In particular the mean posterior variation distance tends to zero throughout \(m(H^3+\epsilon)\to0\) by Pinsker. At a fixed source one can first take \(n\to\infty\) for each \(m\), then take \(H\downarrow0\) with \(m=o(H^{-3})\). For every fixed Salem source of sufficiently small \(H\), the limiting relative entropy per predicted bit is \(\frac23 H^3+O(H^4)\), with an absolute error constant. Sharpness as \(H\to0\) through Salem numbers is conditional on such a sequence existing. [Ordinary prefix experiment and finite entropy estimates](what-two-random-prefixes-reveal-in-the-ordinary-subset-counts.md)

At an odd prime \(p\), set \(n=\lceil\log_2p\rceil\) and take any reducing root \(x\) of the fixed or moving minimal polynomial. The same conclusions hold for the actual ordinary endpoint and prefix counts whenever
\[
                            (2n)^d e^{(n-1)H}<p.                         \tag{2}
\]
Indeed a collision with different native sign endpoints would give a nonzero algebraic integer whose absolute norm is a positive multiple of \(p\) and is bounded by the left side of (2). The field observation therefore determines its native endpoint and every true residual. Formula (2) holds for all sufficiently large reducing primes at fixed \(H<\ln2\), and in particular for moving sources with \(H\to0\) and \(\epsilon\to0\). There is no order condition.

## The fourth-power correction at one bit

Write \(N=n-i\), \(I_i=I(\xi_i;Y_i)\), \(a_j=v_i^{\mathsf T}C_i^{-1}v_j\) for \(j\ge i\) and \(S_k=\sum_{j\ge i}a_j^k\) for even \(k\). The expected conditional relative entropy of this one prediction is exactly
\[
 D_i= I_i-\frac{q}{1-q}+\mathbb E\ln\cosh\frac{z}{1-q}
     =I_i+\tfrac12\ln(1-q)+\tfrac16 S_4+O((H+\epsilon)^4).            \tag{3}
\]
For the first equality, \(z=\sum_{j\ge i}a_j\xi_j\), \(a_i=q\) and \(\mathbb E[\xi_i z]=q\). The \(a_j\) form one row of the orthogonal projection onto the row space of the suffix power matrix, so \(\sum a_j^2=q\). Each diagonal of that projection is \(O(H+\epsilon)\). Indeed restrict to an interval with the given site as one endpoint and length at least \(N/2\). Its endpoint leverage is \(1-e^{-2H}+O(\epsilon)\) by the decreasing Gram determinant increments, their limit \(2H\) and the upper bound \(\det G_l\le l^d e^{2lH}\) for the length-\(l\) Gram matrix. Use the reversed unit at the other endpoint. Consequently \(\max_j|a_j|=O(H+\epsilon)\). The native endpoint entropy increments decrease by data processing, have upper bound \(H+O(\epsilon)\) at \(N\ge n/2\) by endpoint packing, and satisfy \(I_i=F_N-F_{N-1}\), where \(F_l\) is the entropy of the length-\(l\) endpoint. In particular \(I_i+\tfrac12\ln(1-q)\le C\epsilon\), using the lower Gram determinant increment \(2H\). [Endpoint Gram estimates](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md#a-single-limit-in-which-the-degree-may-grow) · [Endpoint entropy upper bound](what-two-random-prefixes-reveal-in-the-ordinary-subset-counts.md#approximating-the-posterior-of-the-whole-prefix)

The sign moments are \(\mathbb Ez^4=3q^2-2S_4\), \(\mathbb Ez^6=15q^3-30qS_4+16S_6\), and \(\mathbb Ez^8\le105q^4\), by expansion and comparison of the even moments with independent Gaussians. Taylor's formula \(\ln\cosh w=w^2/2-w^4/12+w^6/45+O(w^8)\) holds globally with an absolute remainder bound. Substitution gives (3). The chain rule gives the expected prefix relative entropy as \(\sum_{i<m}D_i\), since previous true signs leave exactly the displayed residual with independent remaining signs.

## A sharp bound on the fourth powers in an endpoint row

After applying the inverse power shift and relabelling \(j-i\) as \(j\), the suffix projection row is the left-end row \(a^{(N)}\) of the length-\(N\) recurrence space. Extend it by zero on indices \(j\ge N\). In \(\ell^2(\mathbb N_0)\) let \(a\) be the projection of the zeroth basis vector onto the span of the contracting conjugate rows \((\lambda^j)_{j\ge0}\), taking conjugate pairs together. This is the fixed-source limiting left projection: in embedding coordinates normalization at the far end for expanding rows and by \(N^{-1/2}\) for neutral rows gives a positive definite block diagonal limiting Gram matrix. Only the contracting rows have a nonzero limit on the left coordinates. In particular \(\|a\|_2^2=a_0=q_\infty=1-e^{-2H}\). The first \(N\) coordinates of \(a\) belong to the finite recurrence space, so the finite projection identity gives \(\langle a^{(N)},a\rangle=a_0\). As a result
\[
               \|a^{(N)}-a\|_2^2=q-q_\infty=O(\epsilon)               \tag{4}
\]
uniformly, using the same endpoint determinant bounds. [Limiting embedding Gram matrix and endpoint leverage](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md#a-directional-derivative-of-the-native-fourier-density)

Each tail \((a_{j+k})_{k\ge0}\) belongs to the same contracting recurrence space, by translation of the exponential rows. Evaluation at zero on that space has squared norm \(q_\infty\). Set \(e_j=|a_j|^2\), \(T_j=\sum_{k\ge j}e_k\). Then \(e_j\le q_\infty T_j\), and hence
\[
 e_j^2\le\frac{q_\infty}{2-q_\infty}(T_j^2-T_{j+1}^2),\qquad
 \sum_{j\ge0}|a_j|^4\le\frac{q_\infty^3}{2-q_\infty}.                 \tag{5}
\]
This argument gives \(\|a\|_\infty\le q_\infty\). Both rows in (4) have sup norm \(O(H+\epsilon)\) and squared \(\ell^2\) norm \(O(H+\epsilon)\). Factoring the difference of their fourth powers and applying Cauchy–Schwarz bounds its sum in absolute value by \(C(H+\epsilon)^{5/2}\sqrt\epsilon\), which is \(O(H^4+\epsilon)\) by Young's inequality. Since \(q_\infty^3/[6(2-q_\infty)]=\frac23 H^3+O(H^4)\), equations (3)–(5) give (1). For the observed one-bit posterior mean, binary Pinsker also gives \(\mathbb E|\mathbb E[\xi_i\mid Y_i]-\tanh(z/(1-q))|^2\le2D_i\).

At a fixed source, \(I_i\) tends to its Shannon entropy rate \(h\) as \(N\to\infty\). For small \(H\) one has \(H-CH e^{-c/H}\le h\le H\). For the lower bound replace signs by bits, which preserves entropy and collisions. Their native collision mass is the Haar integral of \(\prod_{j<N}\cos^2(\pi\theta_j)\). Each factor is at most \(\exp[-(1-\cos(2\pi\theta_j))/2]\). The native heat-pressure estimate at parameter \(1/2\) therefore bounds the collision entropy rate below by \(H-CH e^{-c/H}\); Shannon entropy dominates collision entropy. The packing estimate above gives the upper bound. Thus \(I_i+\frac12\ln(1-q)\to h-H\), exponentially small in \(1/H\). At a Salem unit the sole contracting row is the real geometric sequence of ratio \(e^{-H}\), so \(a_j=q_\infty e^{-jH}\). It attains equality in (5). The finite expected log-cosh term has a limit at that source because (4) gives mean-square convergence of the corresponding sign sums, and log-cosh is Lipschitz. Formula (3) now gives the stated limiting cost \(\frac23 H^3+O(H^4)\) per bit. [Native heat pressure, equation (6)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

Even optimizing the scalar coefficient in the log odds changes this limiting cost by only \(O(H^5)\). Write \(q=q_\infty\), \(z=\sum a_j\xi_j\), and \(F(b)=-bq+\mathbb E\ln\cosh(bz)\). The same sign moments and the Taylor expansion of \(\tanh\) give \(F'(1/(1-q))=2S_4/3+O(q^4)\). On \([1/2,2]\), \(F''(b)=\mathbb E[z^2\operatorname{sech}^2(bz)]=q+O(q^2)\). Convexity places the minimizing slope inside this interval for small \(q\), at distance \(O(q^2)\) from \(1/(1-q)\); integrating the derivative proves the claim.

The same heat bound gives a two-sided finite-width conclusion under the hypotheses of (1). Since \(I_i\) decreases to \(h\) as the residual width grows, it already lies between \(H-CH e^{-c/H}\) and \(H+C\epsilon\) at each retained step. Also \(\tfrac12\ln(1-q)=-H+O(\epsilon)\). Therefore for the entire prefix
\[
 \left|\frac1m\mathbb E_Y D_{\rm KL}(\pi_Y\|Q_Y)
           -\frac16\sum_{j\ge0}|a_j|^4\right|
                 \le C(H^4+\epsilon).                                 \tag{6}
\]
In particular at moving Salem sources with \(\epsilon=o(H^3)\), the true relative entropy per predicted bit is \((\frac23+o(1))H^3\), simultaneously for all \(1\le m\le n/2\) and every reducing root satisfying (2).
