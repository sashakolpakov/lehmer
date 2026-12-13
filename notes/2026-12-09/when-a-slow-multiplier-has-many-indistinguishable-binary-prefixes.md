# When a slow multiplier has many indistinguishable binary prefixes

For a unit \(a\), let \(H=\ln M(a)>0\), \(d=\deg a\), and let \(r\) count its contracting conjugates, counting a complex pair twice. Put \(L=1/(rH)\) and \(m=\lfloor1/H\rfloor\). There are absolute constants \(c,C,L_0>0\) with the following property as \(H\downarrow0\), for \(L\ge L_0\). Work at any reducing root \(x\bmod p\) of natural width \(n=\lceil\log_2p\rceil\). Assume
\[
             m\,d\ln(2n)/n\le e^{-C L},                                    \tag{1}
\]
or take the prime limit at each fixed source first. A set of at least \(e^{c/H}\) different ordinary binary prefixes of length \(m\) has the following properties.

* Every pair of its suffix endpoint distributions has Hellinger affinity at least \(1-e^{-cL}\).
* From one prefix in the set take differences \(D(x)\) to the others. At a fair endpoint \(Y\) of the original word, all but a proportion \(e^{-cL}\) of those differences satisfy \(Y+j D(x)\in S_n(x)\) for every integer \(|j|\le e^{cL}\), with probability at least \(1-e^{-cL}\). The successful differences span dimension at least \(c/H\) in the original coefficient space.
* One can instead specify \(e^{cL}\) different nonzero directions in advance whose progressions all succeed at that same endpoint with probability at least \(1-e^{-cL}\).

Constants may decrease in these conclusions. In particular the failure probability tends to zero if \(rH\to0\), including for unbounded \(r\) in that regime. For fixed sufficiently small \(rH\) the displayed bounds are numerical. The clique uses the actual finite counts and one unweighted binary alphabet. The proof uses the contracting coordinates to establish its existence. [One-dimensional case and the sharp overlap for prescribed prefix differences](many-short-prefix-differences-give-long-progressions-at-a-small-salem-mark.md)

## Fourier estimate in all contracting coordinates

Project the power columns to the real contracting subspace. Normalize its infinite controllability Gram matrix to the identity. It is positive definite by the Vandermonde rank of the embedding rows. The normalized first column \(u\), multiplication \(A\), and columns \(u_j=A^j u\) satisfy
\[
  \sum_{j\ge0}u_j u_j^{\mathsf T}=I,\qquad
  AA^{\mathsf T}=I-uu^{\mathsf T},\qquad
  |\det A|=e^{-H},\qquad b^2=\|u\|^2=1-e^{-2H}.
\]
In particular \(\|A\|\le1\), its least singular value is \(e^{-H}\), and every \(\|u_j\|\le b\). Let \(U=\sum_{j\ge0}u_j\xi_j\) with independent fair signs. All sums converge since the stable operator has spectral radius less than one. For an absolute small constant \(\beta>0\) put \(s=e^{-\beta/(rH)}\). If \(s^2I\preceq B\preceq e^2s^2 I\) and \(G_B\) is centered Gaussian of covariance \(B\), independent of \(U\), then its smoothed density \(f\) has **Fisher information matrix bounded above by \(C I\)**, with an absolute \(C\) for all \(rH\le1/L_0\). The bound is uniform in root separation.

Here is the proof. Under an exponential tilt \(v\), the log moment generating function is
\[
      K(v)=v^{\mathsf T}Bv/2+\sum_j\ln\cosh(v\cdot u_j).
\]
If \(b\|v\|\le c_0\) with \(c_0\) small, its Hessian \(V=B+\sum_j\operatorname{sech}^2(v\cdot u_j)u_j u_j^{\mathsf T}\) lies between \(0.9I\) and \((1+e^2s^2)I\). For any \(\|y\|\le c_0/(2b)\), minimizing \(K(v)-v\cdot y\) on the ball \(\|v\|\le c_0/b\) gives an interior minimizer with \(\nabla K(v)=y\) and \(\|v\|\le2\|y\|\). Indeed at the boundary the radial derivative is strictly positive by the lower Hessian bound.

Let \(\psi_v(t)\) be the centered characteristic function of this tilted law. Write \(\theta_j=v\cdot u_j\), \(z_j=t\cdot u_j\). For \(\|t\|\le c_1/b\) and small absolute \(c_1\),
\[
 |\psi_v(t)|\le e^{-t^{\mathsf T}Vt/2},\qquad
 |\psi_v(t)-e^{-t^{\mathsf T}Vt/2}|
 \le C e^{-t^{\mathsf T}Vt/2}\sum_j(|z_j|^4+|\theta_j|\,|z_j|^3).
\]
For one tilted sign its log modulus is \(\tfrac12\ln(1-g\sin^2 z)\), \(g=\operatorname{sech}^2\theta\ge0.9\). The fourth-order coefficient is \(g(2-3g)/12<0\), uniformly bounded away from zero, with a uniform sixth-order remainder. After centering, the cubic imaginary term is \(O(|\theta|\,|z|^3)\), and the higher remainder is \(O(|z|^4)\). The total logarithmic error has nonpositive real part, so \(|e^w-1|\le |w|\) applies to it. Relative to the integral of the matched Gaussian transform, the integrated error is at most
\[
                   C(b^2 r+b^2\sqrt r\,\|v\|).
\]
Indeed integrate under \(N(0,V^{-1})\) and use \(\sum\|u_j\|^4\le b^2r\), \(\sum\|u_j\|^6\le b^4r\) and \(\sum|\theta_j|^2=\|v\|^2\). This estimate is as small as desired on choosing \(1/L_0\) sufficiently small, since \(\|v\|\le c_0/b\).

At any \(\|t\|>c_1/b\), take the first \(l\) with \(\|(A^{\mathsf T})^l t\|\le c_1/b\). At this crossing the norm is still at least \(e^{-H}c_1/b\). All suffix angles have magnitude at most \(c_1\), and
\(\sum_{j\ge l}|t\cdot u_j|^2=\|(A^{\mathsf T})^l t\|^2\).
Thus \(|\psi_v(t)|\le e^{-c_2/H}e^{-s^2\|t\|^2/2}\), also for the tilted signs. Relative to the full matched Gaussian integral, the integral over these frequencies remains \(o(1)\) even after multiplication by \(1+|e\cdot t|^2\) for any unit vector \(e\): it is at most \(e^{-c_2/H}(C/s)^{r+2}\). First choose \(\beta\) sufficiently small, then \(1/L_0\) sufficiently small. The omitted matched Gaussian tail is \(O(e^{-c_3/H+Cr})\) by a Gaussian squared-norm bound. The constants are independent of the dimension.

Fourier inversion at the exact tilted mean now lower bounds the tilted density there by half the height at zero of its matched Gaussian. Its first two directional derivatives there are bounded in absolute value by a constant times that height, uniformly over unit vectors, by the same high-frequency estimate and the low-frequency Gaussian domination. Hence \(|\partial_e^2\ln f(y)|\le C\) throughout the chosen central ball because an exponential tilt adds only an affine function to the log density. Outside the ball, Gaussian smoothing gives \(-\partial_e^2\ln f\le s^{-2}\) by the conditional covariance formula for its Hessian. All scalar projections of \(U+G_B\) are sub-Gaussian with variance proxy at most \(1+e^2s^2\). A \(1/2\)-net of size \(5^r\) gives probability at most \(e^{-c_4/H+Cr}\) outside the central ball, absorbing even \(s^{-2}\) with the above choices of constants. Integration by parts, \(\int(\partial_e\ln f)^2 f=-\int(\partial_e^2\ln f)f\), proves the Fisher bound. It applies to these smooth Gaussian convolutions; at every fixed source the sign series is bounded.

## Recovering the finite prefix law

Given the native signed endpoint, project to the normalized stable coordinates. Add an independent \(A^n U'\), where \(U'\) has law \(U\), and independent noise of covariance \(s^2 I\). Call this observation \(Z\); it has law \(U+sG\). For \(W\) the first \(m\) signs, self-similarity gives
\[
 I(W;Z)=mH+h(U+sG)-h(U+sA^{-m}G).
\]
The enlarged noise has covariance \(B_1=s^2 A^{-m}A^{-m,\mathsf T}\) between \(s^2 I\) and \(e^2s^2 I\), since \(mH\le1\). Moreover \(\operatorname{tr}(B_1-s^2I)\le s^2(e^{2mH}-1)\), by the determinant and the fact that every eigenvalue of \(B_1/s^2\) is at least one. Differentiating differential entropy along the segment of covariances gives half the trace of the Fisher information times the covariance increment, by the Gaussian heat equation and integration by parts. Thus \(I(W;Z)\ge mH-Cs^2\). For the true native endpoint \(Y_s\), the ordinary entropy bound gives \(I(W;Y_s)\le m(H+C d\ln(2n)/n)\). Consequently the common reconstruction kernel \(\Pr(Y_s\in\cdot\mid Z)\), applied separately under each prefix observation, incurs mean squared square-root probability error at most \(Cm d\ln(2n)/n+Cs^2\). [Finite entropy and reconstruction argument](many-short-prefix-differences-give-long-progressions-at-a-small-salem-mark.md)

By Markov at least three quarters of all prefixes have individual square-root reconstruction error at most \(C s\) under (1). Their contraction centers \(z_w=\sum_{j<m}w_j u_j\) satisfy \(\mathbb E\|z_w\|^2\le m b^2\le2\), so a fixed-radius ball contains at least half of all prefixes with the individual error bound. Cover this ball by Euclidean balls of radius \(s^2/2\). At most \((C/s^2)^r\) suffice. Since \(2r\ln(1/s)=2\beta/H\) and \(rH\le1/L_0\), some ball contains at least \(e^{c_5/H}\) good prefixes. For every pair in that ball the scalar or vector observation laws are separated by a shift of norm at most \(s^2\) and include independent \(sG\) noise. Their square-root distance is at most \(s/2\). Contraction by the common reconstruction kernel and the two individual errors show that the ordinary conditional laws for every pair have affinity deficit at most \(C s^2\). Passing to the prime group only increases their affinity.

For small \(H\) one has \(m<d\), by the degree-dependent lower bound for Mahler measure, so distinct binary prefixes have distinct native values. For sufficiently large \(L_0,C\), (1) gives \(m^d e^{mH}<p\), proving distinctness at the natural prime width as well. Choose one prefix in the bin and compare to all others. The finite Dirichlet inequality for a missing site gives failure probability \(O(R^2 s^2)\) per direction for a complete progression of radius \(R=e^{c L}\). Restoring the honest first \(m\) bits only enlarges the support available at the translated endpoint. Averaging and Markov give the assertion about a fraction of the bin. The union bound gives the assertion about a smaller predetermined list. Removing a fixed fraction of an exponentially large bin leaves affine dimension at least \(c/H\) because a \(k\)-dimensional affine subspace contains at most \(2^k\) cube vertices. This proof also allows the prescribed smaller list to include \(c/H\) independent differences whenever the probability and list-size budgets allow that many. [Dirichlet inequality for actual runs](ordinary-binary-counts-along-consecutive-translates-of-one-power.md) · [Degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## A test using the actual spectral tail

The observation can keep arbitrary linear combinations of the contracting coordinates. This gives a criterion even when no small set of conjugates carries most of the measure. Let \(\kappa_i\) be the nonzero eigenvalues of \(I-A^m A^{m,\mathsf T}\) in decreasing order, and put
\[
          t_i=-\tfrac12\ln(1-\kappa_i),\qquad \sum_i t_i=mH.
\]
Pad with zero entries to length \(m\). These are the same modes that determine the small-height cycle moments of the prefix graph. For \(1\le k\le\min(r,m)\), the mean squared reconstruction error in the above argument can be bounded by
\[
 C\left(m\varepsilon+\sum_{i>k}t_i +kH+e^{-c/(kH)}\right)
                            \qquad(kH\le1/L_0).                            \tag{5}
\]
In particular, if \(\sum_{i>k}t_i\to0\) for some \(k=o(1/H)\), then a family of \(e^{c/H}\) distinct short prefixes has all pair affinities tending to one, at arbitrary total contracting rank and \(m\varepsilon\to0\). The same missing-site argument gives fully occupied progressions of diverging radius at a typical endpoint in all but a vanishing fraction of its directions. [Cycle moments and the spectral trace carried by small modes](the-spectrum-of-the-ordinary-prefix-and-endpoint-counts.md)

To prove this let \(P\) be the orthogonal coordinate map to the top \(k\) eigendirections, so \(PP^{\mathsf T}=I_k\). Any zero modes used to fill these coordinates contribute nothing to the sum. Put \(s=e^{-\beta/(kH)}\) for small absolute \(\beta>0\). The density \(f\) of \(PU+sG\) has relative entropy at most \(CkH+e^{-c/H}\) from its matched Gaussian \(\phi_\Sigma\), \(\Sigma=(1+s^2)I_k\). Indeed, on \(\|y\|\le c_0/(2b)\), tilt by \(v=\Sigma^{-1}y\). The log moment generating function for the projected sum satisfies \(K(v)-v\cdot y\le-y^{\mathsf T}\Sigma^{-1}y/2\). Its tilted covariance \(V\) obeys \(V\succeq0.9I\), and
\[
 \ln(\det\Sigma/\det V)\le C\operatorname{tr}(\Sigma-V)
 \le C\sum_j (v\cdot Pu_j)^2\|Pu_j\|^2\le C b^2\|v\|^2.
\]
The low-frequency Gaussian domination proved above uses columns \(Pu_j\) without change. On the high frequencies use the first crossing for the full frame vector \(P^{\mathsf T}t\). The tilt multiplies the squared sine in each modulus by at least \(0.9\). Fourier inversion therefore bounds the projected tilted density everywhere by \((2\pi)^{-k/2}(\det V)^{-1/2}(1+e^{-c/H})\), since the high-frequency relative error is at most \(e^{-c'/H}(C/s)^k\). Undoing the tilt gives \(\ln(f/\phi_\Sigma)(y)\le C H\|y\|^2+e^{-c/H}\). On the complement use the global upper bound \(Ck+k\ln(1/s)+C\|y\|^2\) for this log ratio, since the convolution density is at most \((2\pi s^2)^{-k/2}\). The sub-Gaussian net bound controls its integrated contribution by \(e^{-c/H}\) for \(kH\) sufficiently small. Integration over the central region costs \(O(kH)\), giving the relative entropy bound.

Thus \(h(PU+sG)\) is within \(O(kH+e^{-c/H})\) of its matched Gaussian entropy. Conditional on the prefix, the same observation has covariance \(P A^m A^{m,\mathsf T}P^{\mathsf T}+s^2I\). Its conditional entropy is at most the corresponding Gaussian entropy. The Gaussian log determinant ratio, divided by two, is at least \(\sum_{i\le k}t_i-Cs^2\), by \(\sum_i(e^{2t_i}-1)\le e^{2mH}-1\). Subtract this information bound from the true prefix information upper bound to prove (5). The fixed-ball argument in dimension \(k\) gives the stated bin, with radius \(s^2/2\), since the projected centers still have mean squared norm at most two.

There is an obstruction in the opposite spectral regime. Suppose some fixed \(c_0>0\) satisfies \(\#\{i:t_i<c_0 H\}=o(m)\), including the padded zero modes. Around **any one** prefix there are only \(e^{o(m)}\) prefixes with true pair affinity at least \(1-\delta\) if \(\delta\to0\). This applies at all native widths \(n\ge m\) and at primes preserving the complete binary partition. For signed prefix vectors the squared norm of the stationary suffix-whitened difference is
\[
    (w-w')^{\mathsf T}B_m(w-w'),\qquad
    B_m=(u_0,\ldots,u_{m-1})^{\mathsf T}
               (A^m A^{m,\mathsf T})^{-1}(u_0,\ldots,u_{m-1}).
\]
The eigenvalues of \(B_m\) are \(e^{2t_i}-1\). Complete the independent omitted stable tail and project onto the displacement direction after whitening. This gives two scalar laws of equal variance one with means separated by the displayed norm. One may convolve with arbitrarily small Gaussian noise before applying the mean/variance affinity inequality. Since this observation can only increase affinity, the squared displacement is at most \(4[(1-\delta)^{-2}-1]\). Hence all tested sign vertices are within distance \(O(\sqrt{\delta/H})=o(\sqrt m)\) of an affine plane of dimension \(l=o(m)\), from the small eigenspace. The relevant part of that plane lies in a ball of radius \(3\sqrt m\) about the reference vertex. Cover it by balls of radius \(a_m\sqrt m\) with \(a_m\to0\) slowly enough that \(l\ln(1/a_m)=o(m)\). This needs \(e^{o(m)}\) balls. The vertices near any one ball have pairwise Hamming distance \(o(m)\), because their squared Euclidean distance is four times their Hamming distance. Such a group has \(e^{o(m)}\) members by the binomial bound about any one member. This proves the claim. The two spectral criteria cover concentrated tails and sufficiently many large modes respectively; intermediate profiles remain possible.

## Gaussian entropy even for a dimension of order \(1/H\)

The \(kH\) in (5) can in fact be replaced by \(kH^2\). Under \(kH\le1/L_0\), the projected stationary law smoothed at \(s=e^{-\beta/(kH)}\) obeys
\[
 D(PU+sG\,\|\,N(0,(1+s^2)I))\ \le\ C kH^2+e^{-c/H}.                     \tag{6}
\]
Thus its distance in total variation to this matched Gaussian tends to zero even when \(kH\) stays at a fixed sufficiently small positive constant. The separate noise and spectral-tail terms in (5) still matter for reconstructing the prefix.

Whiten the \(k\)-dimensional observation to identity covariance, and call it \(Y\). Write \(a_j\) for its sign columns, \(q_j=\|a_j\|^2\le b^2\), and \(S_4=\sum q_j^2\). The covariance of the sign part is at most the identity. Tilt at \(y\) in the same central ball, choosing its radius sufficiently small that \(g_j=\operatorname{sech}^2(a_j\cdot y)\) is uniformly close to one. For \(z=a_j\cdot t\) in the low Fourier range the single-sign log modulus is at most
\[
       -g_j z^2/2-g_j(3g_j-2)z^4/12 .
\]
At \(g_j=1\) the sixth coefficient is \(-1/45\), and it remains strictly negative in a neighborhood of one, with uniform eighth-order remainder. Let \(V=I-B_y\) be the tilted covariance with \(B_y=\sum_j(1-g_j)a_j a_j^{\mathsf T}\). For \(T\sim N(0,V^{-1})\) set \(X=\sum_j g_j(3g_j-2)(a_j\cdot T)^4/12\). Fourier inversion bounds the tilted density by its matched Gaussian peak times \(\mathbb E_T e^{-X}+e^{-c/H}\), using the earlier high-frequency bound. Here \(X\ge0\), \(\mathbb E_T X\le C S_4\le C b^2 k\), and \(\operatorname{Var}_T X\le C\sum q_j^3\). For the last inequality apply Gaussian Poincaré to \(X\) and use \(\|\sum_j t_j a_j\|^2\le\sum_j t_j^2\) on its cubic gradient. Taylor's inequality for \(e^{-X}\) about its nonnegative mean gives \(\ln\mathbb E_T e^{-X}\le-\mathbb E_T X+C\sum q_j^3\). All central constants are absolute. Undoing the tilt, three terms bound the relative log density from above, in addition to \(O(kH^2+e^{-c/H})\).

* The Chernoff term \(K(y)-\|y\|^2/2\) averages to \(-S_4/4+O(kH^2)\). Use \(\ln\cosh z=z^2/2-z^4/12+O(|z|^6)\), the sub-Gaussian sixth moments, and \(\mathbb E(a_j\cdot Y)^4=3q_j^2-2\sum_i(a_i\cdot a_j)^4\). The double sum is at most \(b^4 k\), since \(|a_i\cdot a_j|\le b^2\) and \(\sum_{i,j}(a_i\cdot a_j)^2\le k\). Restricting the Chernoff term to the central ball costs exponentially little by \(|K(y)-\|y\|^2/2|\le\|y\|^2/2\).
* The covariance term \(-\tfrac12\ln\det V\) contributes at most \(S_4/2+O(kH^2)\) there. Expand to first order in \(B_y\), using \(\mathbb E\operatorname{tr}B_Y\le S_4\) and \(\mathbb E\operatorname{tr}(B_Y^2)\le C\sum_{i,j}q_iq_j(a_i\cdot a_j)^2\le C b^4 k\). The fourth-moment bound and \(1-g_j\le(a_j\cdot Y)^2\) give the latter estimate.
* The Fourier term \(-\mathbb E_T X\) contributes at most \(-S_4/4+O(kH^2+e^{-c/H})\). Indeed \(V^{-1}\succeq I\), \(g_j(3g_j-2)\ge1-C(a_j\cdot y)^2\) in the central ball, and \(\sum_j q_j^2\mathbb E(a_j\cdot Y)^2=\sum_j q_j^3\le b^4 k\).

The terms proportional to \(S_4\) cancel. The same sub-Gaussian tail and density bound as in (5) give (6). For the conditional sharpness example of full radicals of a small Salem unit, project onto \(k\) separate lanes in their orthonormal basis. Each stationary coordinate is an independent normalized geometric sign sum. Its sum of fourth powers of the coefficients is \((1-e^{-2H})/(1+e^{-2H})\sim H\). At frequency one the log-cosine expansion then separates its characteristic function from the matched Gaussian by at least \(cH\), even after the stated smoothing, with sixth-order error \(O(H^2)\). Variation and Pinsker give relative entropy at least \(cH^2\) per lane, and independence adds these costs.

## The same near-period in a full integral basis

At native widths satisfying (1), apply the argument at width \(\lfloor n/2\rfloor\) (increase the constant in (1) if necessary). Fix one nonzero difference \(D(a)\) from the bin. Place this entire block starting at each of \(i=0,\ldots,d-1\), restoring the other independent digits. Thus the full endpoint law has affinity deficit at most \(Cs^2\) in **each** direction \(a^iD(a)\). These directions are an integral basis of the sublattice \(D(a)\mathbb Z[a]\), regardless of its index. Write \(C_Y\) for the coset of this sublattice containing the native endpoint. Its ordinary conditional Shannon entropy satisfies
\[
                      H_{\rm Sh}(Y\mid C_Y)\ \ge\ d(\beta L-O(1)).         \tag{3}
\]
To verify (3), condition on a coset and use these \(d\) integer coordinates. Along a single coordinate line with normalized mass \(f^2\) the largest atom is at most \(2\|\Delta f\|_2\), by telescoping \(f(j)^2-f(j-1)^2\) from minus infinity and applying Cauchy–Schwarz. Therefore the entropy of that coordinate conditional on the coset and all other coordinates is at least \(-\ln2-\tfrac12\ln\mathbb E\|\Delta f\|_2^2\) after averaging over lines, by Jensen. The mean energy is twice the full affinity deficit in that direction. Sum over the coordinates and apply the chain rule. At a faithful prime the native coset label is a function of the ordinary endpoint, so the same conditional entropy can be read from its labelled counts. The fraction \(d/n\) in the finite-width hypothesis is uncontrolled for a general bad multiplier, and (3) does not supply a uniform linear-in-\(n\) entropy bound.

## Discarding weak contractions and testing a stride in the original word

The total number of contracting conjugates can be arbitrarily large. Take any conjugation-invariant subset of \(k\) of them whose negative log moduli sum to \(h\ge H/2\). Put \(\tau=1-h/H\). At width \(m=\lfloor1/H\rfloor\), if \(kh\) is sufficiently small the same proof gives a family of at least \(e^{c/H}\) distinct prefix sums with every pair affinity deficit at most
\[
               C\{\tau+m d\ln(2n)/n+e^{-c/(kh)}\}.                       \tag{4}
\]
Assume sufficient width to retain distinct prefix sums, for example the indicated width error tending to zero at the natural prime width. Indeed the projected subsystem on just these embeddings is again cyclic, with covariance the identity after normalization and determinant \(e^{-h}\). The Fisher proof applies verbatim with \(k,h\); the unaffected upper bound \(I(W;Y_s)\le m(H+C\varepsilon)\) loses \(m(H-h)\le\tau\) in the reconstruction step. The prefix centers still have mean squared norm at most \(m(1-e^{-2h})\le2\). The covering exponent is at most \(2\beta/h+O(k)\), which fits inside the binary prefix entropy since \(h\ge H/2\), after decreasing the absolute constants. This proves (4). In particular, retaining \(1-o(1)\) of the log measure on \(o(1/H)\) contracting conjugates suffices for a family of positive exponential size in \(m\) with vanishing pair deficits.

There is a further reduction using only an arithmetic progression of positions in the **same** finite prime word. Let \(s\ge1\) be a stride, \(a_s=a^s\), and \(e_s=[\mathbb Q(a):\mathbb Q(a_s)]\). Each conjugate of \(a_s\) occurs exactly \(e_s\) times among the \(s\)-th powers of the conjugates of \(a\). Therefore
\[
               H_s=sH/e_s,\qquad r_s=r/e_s,\qquad
               r_sH_s=(s/e_s^2)\,rH .
\]
Apply the theorem or (4) to the length \(\lfloor(n-1)/s\rfloor+1\) word on \(1,x^s,x^{2s},\ldots\), with the height, degree and available width of this shorter word. Retain its prescribed first bits and restore all other original sites independently. This convolves all conditional endpoint laws with the same probability law, so every lower affinity bound survives. The selected prefix values remain distinct whenever the shorter prefix passes the norm test; occupied progressions translate together when the remaining digits are restored. At fixed source and stride the shorter width tends to infinity with the prime. This recovers the positive-exponential prefix family on a strided set of positions even for arbitrarily large full radicals of a small Salem source. For such a radical the stride equal to its relative degree returns to the original Salem number.

If one only needs the best value of \(r_sH_s\) for a given source, the minimum over strides is finite to compute from the conjugates: let \(M\) be the least common multiple of the orders of the root-of-unity ratios between them, taking \(M=1\) when there are no nontrivial such ratios. Exactly the same pairs of conjugates coalesce at stride \(s\) as at stride \(\gcd(s,M)\). This preserves \(e_s\) and can only reduce the product in the last display. In particular full-radical examples alone cannot rule out using all strided prefix tests.

## Why counting different prefixes matters at high contracting rank

In the bin above the prefix sums themselves are all distinct. Repeated copies of the same residue would give affinity one without any new additive direction. The strength of the test at the opposite extreme can be computed. Take full radicals of any hypothetical small unit family, with relative degree at least \(m\), preserving its Mahler measure, and take the prime limit first at each source. At a faithful prime the \(m\) prefix positions belong to different independent lanes. Put \(mH\to t>0\). For any pair at Hamming distance \(j\), the negative log affinity is \(jH(1+o(1))\), uniformly over the pairs: it is the sum over the changed bits of the single-lane negative log affinity, and there are only two possible lane widths. Thus a family with every pair affinity \(1-o(1)\) has only \(e^{o(m)}\) members. In particular an exponential family with vanishing pair deficits cannot hold independently of the contracting rank in this generality.

More precisely, for fixed \(0<\theta<1\) let \(K_\theta\) count the largest family whose pair affinities are at least \(e^{-t\theta}\) in this regime. Then
\[
 \frac1m\ln K_\theta\longrightarrow
 -(\theta/2)\ln(\theta/2)-(1-\theta/2)\ln(1-\theta/2).
\]
Indeed the allowed Hamming diameter is bounded between \((\theta-o(1))m\) and \((\theta+o(1))m\) in the sense of inclusion of the pair graphs. The Hamming ball supplies the lower bound, and Kleitman's diameter theorem gives the same exponential rate for the upper. [Full radical lanes and prefix overlaps](what-two-random-prefixes-reveal-in-the-ordinary-subset-counts.md) · [Kleitman's diametric theorem](https://www.sciencedirect.com/science/article/pii/S0021980066800273)
