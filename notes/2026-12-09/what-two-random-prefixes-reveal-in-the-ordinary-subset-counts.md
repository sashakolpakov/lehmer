# What two random prefixes reveal in the ordinary subset counts

Fix an odd prime \(p\), a multiplier \(x\ne0\), a width \(n\), and a prefix length \(1\le m\le n\). Take two independent uniform binary prefixes \(w,w'\). Pick one fairly and append an independent uniform suffix to it. Observe the endpoint and the two candidates in their original order. Denote the best probability of identifying the chosen candidate by \(P_{n,m}\), with ties broken fairly. Write \(\mu_w(y)\) for the probability of endpoint \(y\) when using prefix \(w\), given by the ordinary integer suffix count divided by \(2^{n-m}\). Define their mean Hellinger affinity
\[
 B_{n,m}=\mathbb E_{w,w'}\sum_{y\bmod p}\sqrt{\mu_w(y)\mu_{w'}(y)}.
\]
The full ordinary subset support \(S_n(x)\) satisfies the following inequality at **every** prime and multiplier:
\[
                         |S_n(x)|\ge B_{n,m}^{-n/m}.                       \tag{1}
\]
Indeed the mutual information \(I(W;Y)\) of one prefix and its endpoint is \(F_n-F_{n-m}\), with \(F_j\) the ordinary endpoint Shannon entropy. Each entropy increment is the first-bit mutual information and decreases with the addition of independent noise. Thus \(F_n\ge(n/m)I(W;Y)\). The Hellinger affinity between their joint law and the product of the marginals is at most \(\sqrt{B_{n,m}}\) by Cauchy–Schwarz in \(y\). The inequality between relative entropy and minus twice the logarithm of affinity follows from Jensen. This proves (1). In particular a fixed \(m\) with \(B_{n,m}\le1/2\) gives at least \(2^{n/m}\) distinct sums.

There are sharp small-height predictions for these two finite counts. Put \(n=\lceil\log_2p\rceil\), \(P(x)=0\bmod p\), where \(P\) is the minimal polynomial of an algebraic unit \(a\) with \(H=\ln M(P)>0\) and degree \(d\). Suppose \(H\to0\), \(mH\to t\in(0,\infty)\), and \(d\ln(2n)=o(nH)\). Alternatively, take the prime limit at each fixed source with \(H<\ln2\) first and then let \(H\downarrow0\). Use \(v_i\) for the real power-basis column of \(a^i\), and put
\[
 C_i=\sum_{j=i}^{n-1}v_j v_j^{\mathsf T},\qquad
 L=C_m^{-1/2}(C_0-C_m)C_m^{-1/2}.
\]
Up to errors tending to zero uniformly in the simultaneous regime, the counts are
\[
 \begin{split}
 B_{n,m}&=\det(I+L/2)^{-1/2}+o(1),\\
 P_{n,m}&=\mathbb E_{G}\Phi\!\left(\sqrt{G^{\mathsf T}L G/2}\right)+o(1),
 \end{split}                                                              \tag{2}
\]
where \(G\) is a standard real Gaussian vector, and \(\Phi\) the standard normal distribution function. These quantities use the unweighted fair words throughout. One immediate degree-independent consequence is
\[
 \sqrt{\frac{2}{1+e^{2t}}}-o(1)\ \le B_{n,m}\le e^{-t/2}+o(1).           \tag{3}
\]

## Approximating the posterior of the whole prefix

Replace bits by independent uniform signs. This is a bijective affine change of the modular observation. Distinct native endpoints stay distinct modulo \(p\) in the stated regimes. A nonzero difference of two sign words has positive integral absolute norm at most \((2n)^d e^{nH}<p\) eventually. Thus actual prime fibers are native fibers, including their partition by any prefix. In what follows \(Y=\sum_{j<n}\xi_jv_j\), \(s_w=\sum_{i<m} w_i v_i\), and \(\phi_C\) is centered Gaussian density with positive definite covariance \(C\).

Let \(\pi_y(w)\) be the actual conditional probability of a sign prefix at endpoint \(y\). A probability computed with a Gaussian suffix is
\[
 q_y(w)=\frac{2^{-m}\phi_{C_m}(y-s_w)}
                    {\mathbb E_{w'}\phi_{C_m}(y-s_{w'})}.
\]
Put \(\varepsilon=d\ln(2n)/n\). Whenever \(n-m\ge n/2\ge 2d+2\) and \(H+\varepsilon\) is sufficiently small, there is an absolute bound
\[
 \mathbb E_Y D_{\rm KL}(\pi_Y\|q_Y)\le C m\big(\varepsilon+(H+\varepsilon)^2\big).       \tag{4}
\]
The finite-width statement is native and transfers whenever the binary partition does.

To prove it, the Gram determinant increments at widths \(l\ge n/2\) are \(2H+O(\varepsilon)\), with lower bound \(2H\). They decrease to \(2H\), and the upper bound follows from Hadamard applied to the embedding rows and \(\det C_0\le n^d e^{2nH}\). Removing one end leaves a unimodular image of the preceding frame. The squared whitened length \(q\) of its removed column in the full frame is \(1-\det C_{i+1}/\det C_i=O(H+\varepsilon)\). Similarly \(F_l-F_{l-1}\le F_l/l\le H+C\varepsilon\). For the entropy upper bound, all word values satisfy the embedding bounds \(l\max(1,|\sigma a|)^l\). In the real coordinates and the two coordinates of every complex pair, use boxes of side \(\max(1,|\sigma a|)^l e^{-lH/d}/4\). Two algebraic integers in a box have difference of absolute norm less than one. Counting boxes bounds the support by \(e^{lH}(C l)^d\). [Gram determinants and integer endpoint transfer](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md)

Adding one fair sign to a Gaussian suffix increases the density relative to the Gaussian of matched covariance by a factor of at most \(\exp(Cq^2)\), pointwise. After whitening the new full covariance only its rank-one defect direction matters. With \(s=q/(1-q)\), the logarithm of the density ratio has the form
\[
 \tfrac12\ln(1+s)-\tfrac12s-\frac{z^2}{2(1+s)}+\ln\cosh z .
\]
A nonzero maximum satisfies \(z=(1+s)\tanh z\), hence \(z^2=O(s)\) for small \(s\) by Taylor's theorem near zero and \(|\tanh z|<|z|\) elsewhere. Using \(\ln\cosh z\le z^2/2\) gives the claimed uniform upper bound. Applying the one-site comparison successively from index \(m-1\) down to zero proves
\[
 \mathbb E_w\phi_{C_m}(y-s_w)\le
                         e^{Cm(H+\varepsilon)^2}\phi_{C_0}(y).
\]
In the true sign law the covariance of \(Y\) is \(C_0\) and that of \(Y-s_W\) is \(C_m\). Consequently
\(\mathbb E\ln[\phi_{C_m}(Y-s_W)/\phi_{C_0}(Y)]=\tfrac12\ln(\det C_0/\det C_m)\).
Subtract the expected log likelihood \(\mathbb E\ln(2^m q_Y(W))\) from \(I(W;Y)\le m(H+C\varepsilon)\). Since \(\ln(\det C_0/\det C_m)\ge2mH\), (4) follows. In particular the average total variation error tends to zero when \(mH\) stays bounded in the stated regime.

## Counting the two candidate errors

In the true experiment draw \(Y\), its honest prefix from \(\pi_Y\), an independent uniform challenger, and an independent fair bit to order the candidates. Replacing \(\pi_Y\) by \(q_Y\) changes this joint experiment by at most \(\delta=\mathbb E_Y d_{\rm TV}(\pi_Y,q_Y)\). Its optimum decision then chooses the prefix with the shorter \(C_m^{-1}\)-distance from \(Y\). The success of this rule under the true experiment differs from the true optimum by at most \(2\delta\).

Given an honest \(w\) and challenger \(w'\), put \(h=C_m^{-1/2}(s_w-s_{w'})\). The log odds used by this rule in favor of \(w\) are
\[
                  \|h\|^2/2+\langle h,C_m^{-1/2}(Y-s_w)\rangle .
\]
For \(h\ne0\) the second term divided by \(\|h\|\) is a weighted sum of independent signs with variance one. Every coefficient is bounded in modulus by \(C\sqrt{H+\varepsilon}\). Indeed, each site of the tail has leverage at most its endpoint leverage on a subinterval of at least half the tail length, hence \(O(H+\varepsilon)\) by the same determinant bound. The scalar Berry–Esseen theorem gives a uniform distribution-function error \(O(\sqrt{H+\varepsilon})\) relative to a standard Gaussian. The same bound handles a tie under either threshold convention. If \(h=0\) both prefixes are equally likely. Therefore the success equals \(\mathbb E\Phi(\|h\|/2)+o(1)\).

The affinity of the two joint candidate experiments conditional on either position being honest is exactly \(B_{n,m}\). For two probability laws \(P_0,P_1\), their affinity equals the mean of \(\operatorname{sech}(\tfrac12\ln(dP_0/dP_1))\) under \((P_0+P_1)/2\), putting the integrand equal to zero for infinite odds. Replacing both honest-prefix laws by the comparison described above changes their affinity by \(O(\sqrt\delta)\) via Cauchy–Schwarz on their square-root densities. Transferring the bounded hyperbolic secant of the comparison log odds back to the true experiment costs \(O(\delta)\). Its expectation under a true honest draw is, by the scalar Berry–Esseen bound and bounded variation of the test, within \(O(\sqrt{H+\varepsilon})\) of the corresponding Gaussian value. For two Gaussian shifts of identity covariance separated by \(h\), this value is \(e^{-\|h\|^2/8}\) by completing the square, with the same value for either honest ordering by symmetry. Thus \(B_{n,m}=\mathbb E e^{-\|h\|^2/8}+o(1)\).

Finally \(h\) is a sum of independent differences of signs with covariance \(2L\). The trace of \(L\) is at most \(\det(I+L)-1=e^{2mH+O(m\varepsilon)}-1=O_t(1)\). The largest norm of a whitened prefix column \(C_m^{-1/2}v_i\) is \(O_t(\sqrt{H+\varepsilon})\). Indeed whitening by \(C_0\) instead gives the endpoint-subinterval bound on its leverage, and the change of norm is at most \(\det(I+L)^{1/2}\). Replacing the independent scalar differences by matched centered Gaussians in a Taylor expansion for \(z\mapsto e^{-b\|z\|^2}\) costs \(o(1)\) for each fixed \(b>0\). The third directional derivatives on unit vectors are bounded by a constant depending only on \(b\), and the sum of the cubed column norms is bounded by their maximum times their squared sum. At \(b=1/8\) the resulting Gaussian transform is \(\det(I+L/2)^{-1/2}\). The same replacement gives the second line of (2) by tightness of \(\|h\|^2\), the uniform trace bound and approximation of bounded continuous functions of this scalar using its Laplace transforms. For (3), with eigenvalues \(\lambda_j\ge0\), use
\[
  \sqrt{\det(I+L)}\le\prod_j(1+\lambda_j/2)
                     \le [1+\det(I+L)]/2 .
\]
The last inequality follows by expanding the product into elementary symmetric polynomials.

## How the signature enters the two counts

Write \(V=(v_0,\ldots,v_{m-1})\) and \(K_n=V^{\mathsf T}C_0^{-1}V\). The nonzero eigenvalues of \(L\) are those of \((I-K_n)^{-1}-I\), by the matrix inversion lemma. For each source and prefix let \(K_\infty\) denote the decreasing limit of \(K_N\) as the width \(N\) tends to infinity. The finite determinant ratios at fixed \(m\) show that \(\det(I-K_\infty)=e^{-2mH}\). Uniformly at our moving width, \(K_n\succeq K_\infty\) and
\[
 \operatorname{tr}(K_n-K_\infty)
 \le\ln\det(I-K_\infty)-\ln\det(I-K_n)=O(m\varepsilon).
\]
The inequality follows by integrating the derivative of the log determinant along the segment. Both resolvents \((I-K)^{-1}\) have operator norm at most \(e^{2mH+O(m\varepsilon)}\). Their difference is positive semidefinite and has trace norm \(O_t(m\varepsilon)\), by the resolvent identity. Thus the limiting prefix matrix for *each source* can be used in (2) even in the simultaneous regime. For the success formula one may couple both quadratic forms with the same Gaussian in prefix coordinates, since the expected absolute difference is bounded by this trace norm.

For a Salem number \(a>1\) the projection limit has entries \((1-e^{-2H})e^{-(i+j)H}\). To see this, view \(K_N\) as the compression, to the first \(m\) coordinates, of the orthogonal projection onto the embedding row space of width \(N\). The contracting row is \((1,e^{-H},e^{-2H},\ldots)\). Its squared norm tends to \(1/(1-e^{-2H})\). The expanding row, normalized by its norm, and each neutral row, normalized by \(\sqrt N\), vanish on the fixed prefix. Their Gram cross terms with the contracting row tend to zero. The limiting Gram matrix on the other rows is nonsingular, by the geometric-series formula for distinct neutral conjugates. Hence the only surviving eigenvalue of \(L\) tends to \(e^{2t}-1\). Equations (2) become
\[
 B_{n,m}\longrightarrow \sqrt{\frac2{1+e^{2t}}},\qquad
 P_{n,m}\longrightarrow\frac12+\frac1\pi
              \arctan\!\sqrt{\frac{e^{2t}-1}{2}}.                         \tag{5}
\]
The second identity follows by integrating \(\Phi(b|G|)\) against a standard normal, or using the polar angle of two independent Gaussian coordinates.

The opposite endpoint of (3) occurs on full radicals of *any* hypothetical small-height family. Given a nontorsion unit \(a\) and an arbitrarily large odd prime \(r\), apart from finitely many exceptions depending on \(a\), the composition \(P(T^r)\) is irreducible. Indeed \(a\) is not an \(r\)-th power in its number field for all sufficiently large primes \(r\), by the finitely generated unit group. The binomial irreducibility criterion over that field and the tower law give the assertion. Its root \(\gamma\), with \(\gamma^r=a\), has the same Mahler measure. Exponents in distinct residue classes modulo \(r\) lie in linearly independent copies of \(\mathbb Q(a)\) in the relative power basis for \(\gamma\). The Gram projections therefore split into \(r\) independent blocks. If \(r\ge m\), the first \(m\) sites each take just the first coordinate of a different block. Its infinite-width leverage is \(1-e^{-2H}\), by the one-site determinant ratio at \(a\). Thus \(K_\infty=(1-e^{-2H})I_m\). The comparison spectrum is \(e^{2H}-1\) with multiplicity \(m\). As \(mH\to t\), its Gaussian quadratic form tends in probability to \(2t\), and the affinity tends to \(e^{-t/2}\). The success tends to \(\Phi(\sqrt t)\). [Independent radical lanes](which-power-roots-inherit-a-small-last-resolvent-increment.md)

The affinity decreases with \(m\) at fixed width by concavity of the square root applied to the conditional endpoint probabilities. Thus the first prefix length at which \(B_{n,m}\le1/2\) lies, after multiplication by \(H\), between \(\tfrac12\ln7-o(1)\) and \(2\ln2+o(1)\) along any of these small-measure sequences. For a hypothetical small Salem family it tends to \(\tfrac12\ln7\). Taking radicals of degree \(r\gg1/H\) realizes the limit \(2\ln2\) whenever any small family exists. A bound on this prefix length by one absolute integer across the required high-order multipliers would imply exponential growth by (1).

The second moment of the same affinity removes the signature dependence. For \(mH\to t\), the mean squared affinity of a pair of prefixes tends to \(e^{-t}\). It can be computed using just two independent suffix observations per chosen prefix. [Squared affinity and the single-bit count imbalance](the-squared-affinity-and-the-one-bit-score-of-ordinary-subset-counts.md)
