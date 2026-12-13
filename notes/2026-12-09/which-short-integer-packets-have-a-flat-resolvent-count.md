# Which short integer packets have a flat resolvent count?

For a nontorsion algebraic unit \(a\), let \(P\) be its minimal polynomial, \(d=\deg P\), and \(H=\ln M(P)\). Give its contracting conjugates the angular probability measure
\[
 \nu_P=\frac1H\sum_{|\lambda|<1}(-\ln|\lambda|)\,\delta_{\arg\lambda}.
\]
Its mass is one by the unit norm, and it is symmetric under reflection. Let \(A(T)=\sum_{j=0}^J a_j T^j\) be any integer polynomial and \(M=\sum_j|a_j|\). At the natural width \(N=\lceil\log_2p\rceil\), write \(R_N(v)=C_N(v)/C_N(0)\) for the relative count with independent bilateral geometric digits, and take any root \(x\) of \(P\) modulo \(p\). Assume \(H\to0\), \(JH\to0\), and \(\epsilon_N=d\ln(2N)/N=o(H)\). Uniformly over the packets with \(\sqrt H M\le T\), for each fixed \(T\),
\[
 R_N(A(x))=\exp\!\left(-H\int|A(e^{it})|^2d\nu_P(t)\right)
            +O_T\!\left(\sqrt{(J+1)H+\epsilon_N/H}\right).            \tag{1}
\]
For arbitrary \(M\), a second bound retains the gain when \(A\) is small precisely on the contracting angles:
\[
 1-R_N(A(x))\ll H\int |A(e^{it})|^2d\nu_P(t)
                      +\big((J+1)H^2+\epsilon_N\big)M^2.               \tag{2}
\]
The same estimates hold natively. One may instead fix the unit first, take the upper limit over reducing primes or native widths, then decrease \(H\); in this order the terms involving \(\epsilon_N\) vanish. Equations (1)–(2) concern the low-degree end. For a packet \(x^{N-1}A(x^{-1})\) use the measure of the contracting conjugates of \(a^{-1}\).

## Angular covariance of the native power basis

Let \(v_i\) denote the columns of the powers in their integral basis, \(G_N=\sum_{i<N}v_iv_i^{\mathsf T}\), and \(K^{(N)}_{ij}=v_i^{\mathsf T}G_N^{-1}v_j\). For \(0\le i,j\le J\) with \((J+1)H\) small,
\[
 K^{(N)}_{ij}=2H\widehat\nu_P(i-j)+O\big((J+1)H^2+\epsilon_N\big).
                                                                    \tag{3}
\]
First fix \(P\) and pass to the limiting Gram projection \(K^{(\infty)}\). In the embedding basis the rows are \((\lambda^j)_{j<N}\). Scale the expanding rows by \(\lambda^{-(N-1)}\) and the neutral rows by \(N^{-1/2}\). Their Gram matrix tends to a positive definite block diagonal matrix on contracting, expanding and neutral rows; the latter two sets of normalized rows tend to zero on each fixed initial coordinate. Thus the entrywise left-hand limit is precisely the orthogonal projection onto the span of the square-summable contracting rows on the nonnegative integers. [Embedding Gram limit](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md#a-directional-derivative-of-the-native-fourier-density)

Identify square-summable sequences with Taylor coefficients in \(H^2\). Form the finite Blaschke product
\[
 B(z)=\prod_{|\lambda|<1}\frac{|\lambda|}{\lambda}
                             \frac{\lambda-z}{1-\bar\lambda z}
      =\sum_{j\ge0} b_j z^j .
\]
Multiplication by \(B\) is isometric by its unit circle modulus. Its range is the subspace of functions vanishing at all the contracting conjugates. For one factor this follows because \(I-\bar\lambda M_z\) is invertible and the adjoint of \(M_z-\lambda I\) has one-dimensional kernel, spanned by the evaluation vector at \(\lambda\). The product has codimension equal to the number of these distinct roots by iterating the isometries, and all their evaluations vanish there. Conjugation preserves the roots. Hence the required Gram projection is \(I-M_BM_B^*\), with entries
\[
 K^{(\infty)}_{ij}=\mathbf1_{i=j}
       -\sum_{s=0}^{\min(i,j)} b_{i-s}\overline{b_{j-s}} .
\]
The use of Blaschke factors for continuation between two full degree-length windows appears in the archive. Here the contracting factor gives the limiting covariance of specified sites at the left end. [Outer factors and adjacent recurrence windows](../../solved-conjectures/research/lehmer-mahler-measure/how-the-outer-factor-controls-adjacent-windows-of-the-original-recurrence.md)

One has \(b_0=e^{-H}\). With \(h_\lambda=-\ln|\lambda|\), the coefficient of \(z^k\) in the formal logarithm of \(B/b_0\) is
\[
 -2\sum_{|\lambda|<1}e^{-ik\arg\lambda}\frac{\sinh(kh_\lambda)}k
     =-2H\widehat\nu_P(k)+O(k^2H^3)\qquad(1\le k\le J).
\]
The error uses \(\sum h_\lambda=H\). On exponentiating, the contributions of products with at least two factors are bounded by \(\sum_{r=2}^k (C H)^r\binom{k-1}{r-1}/r!\ll kH^2\) for \(kH\) bounded. Thus \(b_k=-2H\widehat\nu_P(k)+O(kH^2)\). Substitution gives (3) without the \(\epsilon_N\) term for the limiting kernel, including on its diagonal.

To obtain the uniform finite error, on any fixed block \(K^{(N)}-K^{(\infty)}\) is positive semidefinite by monotonicity of \(G_N^{-1}\). Each finite diagonal on the first \(J+1\) sites is bounded by the endpoint leverage of an interval of length at least \(N-J\) starting there. The determinant bound in the cited Gram calculation makes this at most \(1-e^{-2H}+O(\epsilon_N)\) since \(J=o(N)\). The limiting diagonals already differ from \(2H\) by \(O((J+1)H^2)\). Cauchy–Schwarz on the positive semidefinite difference gives (3).

## Counts of integer offsets

In native radian coordinates write \(\theta_j=v_j^{\mathsf T}z\bmod 2\pi\) in the principal interval, and tilt Haar measure by \(\prod_{j<N}(2-\cos\theta_j)^{-1}\), giving density \(\rho\). Set \(\lambda_i=K^{(N)}_{ii}\), \(w_i=G_N^{-1}v_i/\lambda_i\), \(S_i=\partial_{w_i}\ln\rho\), and \(Y_i=\sin\theta_i/\sqrt{2H}\). Put \(\Delta=(J+1)H+\epsilon_N/H\). The endpoint score calculation applies at site \(i\) with its own leverage. Its deficit is at most \(e^{H+O(\epsilon_N)}-1\) by restricting to a long interval having \(i\) as an endpoint. Equation (3) gives \(\lambda_i=2H(1+O(\Delta))\). The two estimates in (4) of the endpoint calculation now give
\[
 \|\sqrt{2H}S_i+Y_i\|_2\ll\sqrt\Delta,\qquad
 \mathbb E(1-\cos\theta_i)^2\ll H\Delta,\qquad
 \|\theta_i-\sin\theta_i\|_2\ll\sqrt{H\Delta}.
\]
For the last assertion use \(|\theta-\sin\theta|^2\le C(1-\cos\theta)^2\) on the principal interval. [Score estimates by integration by parts](the-gaussian-endpoint-profile-of-a-hypothetical-small-unit.md#a-directional-derivative-of-the-native-fourier-density)

Set \(t_i=\sqrt{2H}a_i\), and differentiate \(\psi(s)=\mathbb E\exp(is\sum_i t_iY_i)\) for \(0\le s\le1\). Integration by parts in each \(w_i\) replaces \(Y_i\) by its score at cost \(O(\|t\|_1\sqrt\Delta)\). The resulting derivative factor on site \(j\) is \(K^{(N)}_{ij}\cos\theta_j/\lambda_i\). Replacing it by \(\widehat\nu_P(i-j)\) costs \(O_T(\Delta+H)\) after summation, by (3), the bound \(\|t\|_1\le T\), and \(\mathbb E(1-\cos\theta_j)\ll H\). The resulting differential equation is \(\psi'=-s(\sum_{ij}t_it_j\widehat\nu_P(i-j))\psi+O_T(\sqrt\Delta)\). Its solution at one, and the principal-angle replacement, give (1) natively. At the indicated primes truncate every geometric digit at magnitude \(C N\). A nonzero truncated sum minus the target has absolute norm at most \((C N^2+M)^d e^{NH}<p\) throughout the stated moving range or eventually at a fixed source with \(H<\ln2\). The omitted probability is exponentially small compared to the return floor \(3^{-N/2}\) for sufficiently large \(C\). This transfers (1) to the prime. [Mixed-target transfer](removing-a-critical-boundary-layer-from-the-resolvent.md#two-original-prime-counts-at-critical-depths)

For (2), the scalar score in any direction \(w\) has squared norm at most \(w^{\mathsf T}G_Nw\) by \((\ln(2-\cos\theta))''\le1\). Using (3),
\[
 \left\|2H\sum_i a_i S_i\right\|_2^2
 \le (2H)^2\sum_{ij}\frac{a_i a_j K^{(N)}_{ij}}{\lambda_i\lambda_j}
 \le 2H\int|A(e^{it})|^2 d\nu_P(t)+O(H\Delta M^2).
\]
Replacing the negative of this score by \(\sum_i a_i\theta_i\) costs at most \(C\sqrt{H\Delta}M\) in \(L^2\). The inequality \(1-\cos u\le u^2/2\) gives (2) natively, and pinning to the prime can only increase the mean cosine at this offset. [Cosine correlation for a pinned quotient](the-last-resolvent-increment-at-a-cyclotomic-factor.md#pinning-a-quotient)

## A distinction between Salem units and full radicals

At a Salem unit \(\nu_P\) is the unit atom at angle zero. Thus (1) depends on \(A(1)\) alone to leading order. If \(A(1)=0\), (2) gives asymptotically full relative count whenever
\[
          M\sqrt{(J+1)H^2+\epsilon_N}\longrightarrow0 .
\]
For instance, at a hypothetical sequence of Salem numbers tending to one, with the prime limit first, every \(k(x-1)\) with \(k=o(1/H)\) has count ratio tending to one. The ordinary endpoint shift \(k\) has a nontrivial Gaussian loss already for \(k\asymp1/\sqrt H\).

A field-independent improvement of this kind for the fixed packet \(T-1\) would fail under Lehmer failure. Given any fixed small unit \(a\), take an exponent \(r>J\) for which \(P(T^r)\) is irreducible. Such exponents exist arbitrarily far for each fixed seed by the binomial irreducibility criterion. The resulting unit has exactly the same log Mahler measure. Its contracting-angle measure is invariant under rotation by \(2\pi/r\), since all \(r\) roots above each contracting conjugate occur with equal weights. Therefore \(\int|A(e^{it})|^2d\nu_{P(T^r)}=\sum_{i=0}^J a_i^2\) for **every** packet on this interval. When \(k\sqrt H\to s>0\), the count at \(k(x-1)\) at such a radical tends to \(e^{-2s^2}\). More generally, the first any fixed number of principal angles divided by \(\sqrt{2H}\) converge jointly to independent standard normals on choosing \(r\) at least that number; the proof of (1) works for real characteristic arguments before transfer, and rounding to integer harmonics costs \(O(\sqrt H)\) per fixed test. In this construction each seed and exponent are fixed before the prime limit. A positive proportion of primes in every sufficiently large dyad admit a reducing mark of order \(>\sqrt p\), by the fixed-unit order estimate and complete splitting at the fixed polynomial. Thus the obstruction is present in the original high-order prime fields. [Admissible exponents and the fixed-source order estimate](the-mean-number-of-full-width-multipliers-from-one-algebraic-unit.md)
